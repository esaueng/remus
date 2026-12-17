// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Curve-specific edge splitting at 3D intersection points.

use remus_math::compact_sort::CompactSort;
use remus_math::vec::Point3;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::FaceSurface;

use super::super::pcurve_compute::{
    compute_pcurve_on_surface_in_domain, evaluate_edge_at_t, project_point_on_surface,
    shorter_arc_delta,
};
use super::super::plane_frame::PlaneFrame;
use super::super::split_types::OrientedPCurveEdge;
use super::sampling::normalize_angle_in_span;

/// Split boundary edges at 3D points where section edges start/end.
///
/// Handles Line, Circle, and Ellipse edges. For curved edges, projects
/// split points onto the curve via `Circle3D::project` / `Ellipse3D::project`
/// and checks distance from the curve. Creates sub-arc edges with pcurves
/// computed via sampling.
pub(super) fn split_boundary_edges_at_3d_points(
    edges: Vec<OrientedPCurveEdge>,
    split_pts_3d: &[Point3],
    frame: Option<&PlaneFrame>,
    surface: &FaceSurface,
    tol: f64,
) -> Result<Vec<OrientedPCurveEdge>, crate::error::AlgoError> {
    split_edges_at_3d_points(edges, split_pts_3d, frame, surface, tol, AnchorRule::Weld)
}

/// Split the edges of a planar face's HOLE at the section ends that lie on
/// them, each exactly where it is.
///
/// The ends are the vertices phase FF certified on the hole (see
/// `pave_filler::phase_ff::plane_section_certificate`), and the partner face
/// of each section carries the same vertices, so the hole must be split at
/// those points and no others. Unlike [`split_boundary_edges_at_3d_points`]
/// a straight edge takes an anchor only when the anchor is a point of it
/// ([`crate::section_tolerance::on_edge_band`]), and anchors are one split
/// only within the distance at which assembly welds two vertices anyway
/// ([`crate::section_tolerance::VERTEX_WELD_FACTOR`] linear tolerances): a
/// wider fit weld would merge two vertices phase FF kept apart.
///
/// # Errors
///
/// [`crate::error::AlgoError::FaceSplitFailed`] when two distinct anchors
/// on one edge, or an anchor and an end of its edge, are closer than the
/// weld the arrangement applies to the split loop
/// ([`crate::section_tolerance::split_weld`]): the arrangement would merge
/// them, and the hole and the sections ending on it would disagree. Phase
/// FF emits no such pair (its crossings are farther apart than
/// [`crate::section_tolerance::SectionTolerance::separate`]); this is the
/// same rule read from the other side.
pub(super) fn split_hole_edges_at_anchors(
    edges: Vec<OrientedPCurveEdge>,
    anchors: &[Point3],
    frame: &PlaneFrame,
    surface: &FaceSurface,
    tol: f64,
) -> Result<Vec<OrientedPCurveEdge>, crate::error::AlgoError> {
    split_edges_at_3d_points(edges, anchors, Some(frame), surface, tol, AnchorRule::Exact)
}

/// How a boundary edge takes the points offered to split it.
#[derive(Clone, Copy, PartialEq, Eq)]
enum AnchorRule {
    /// A point within the fit weld of a straight edge splits it at its
    /// foot, and points within that weld of one another are one split.
    Weld,
    /// Only a point of the edge splits it, where it is, and two distinct
    /// splits closer than the weld are an error.
    Exact,
}

/// The error for two split points of a hole edge closer than the weld the
/// face's arrangement applies (one of them may be an end of the edge).
fn anchors_too_close(close: crate::section_tolerance::CloseAnchors) -> crate::error::AlgoError {
    let crate::section_tolerance::CloseAnchors {
        first,
        second,
        weld,
    } = close;
    crate::error::AlgoError::FaceSplitFailed(format!(
        "two vertices of a hole of a planar face, {first:?} and {second:?}, would lie {:e} \
         apart, closer than {weld:e}, the weld the face's arrangement applies; the hole and \
         the sections ending on it would disagree",
        (first - second).length()
    ))
}

/// Refuse consecutive split points of `edge` (and its ends) closer than
/// `weld`; see [`split_hole_edges_at_anchors`].
fn check_anchor_spacing(
    edge: &OrientedPCurveEdge,
    splits: &[(f64, Point3)],
    weld: f64,
) -> Result<(), crate::error::AlgoError> {
    let mut previous = edge.start_3d;
    // A closed edge ends where it starts, at its seam vertex.
    let end = splits.last().map(|_| edge.end_3d);
    for point in splits.iter().map(|split| split.1).chain(end) {
        if (point - previous).length() < weld {
            return Err(anchors_too_close(crate::section_tolerance::CloseAnchors {
                first: previous,
                second: point,
                weld,
            }));
        }
        previous = point;
    }
    Ok(())
}

#[allow(clippy::too_many_lines)]
fn split_edges_at_3d_points(
    edges: Vec<OrientedPCurveEdge>,
    split_pts_3d: &[Point3],
    frame: Option<&PlaneFrame>,
    surface: &FaceSurface,
    tol: f64,
    rule: AnchorRule,
) -> Result<Vec<OrientedPCurveEdge>, crate::error::AlgoError> {
    let mut result = Vec::new();
    for edge in edges {
        let splits = match &edge.curve_3d {
            EdgeCurve::Circle(circle) => {
                let splits = find_splits_on_circle(circle, &edge, split_pts_3d, surface, tol);
                if rule == AnchorRule::Exact {
                    check_anchor_spacing(
                        &edge,
                        &splits,
                        super::local_weld_band(tol, f64::INFINITY),
                    )?;
                }
                splits
            }
            EdgeCurve::Ellipse(ellipse) => {
                find_splits_on_ellipse(ellipse, &edge, split_pts_3d, tol)
            }
            // A marched-NURBS boundary edge (a plane×cone conic minted by an
            // earlier boolean) must split where a neighbouring face's
            // partition anchors on it — the chord-based line fallback rejects
            // on-curve points by the sagitta, leaving the shared edge whole on
            // one face and split on the other (cross-face desync).
            EdgeCurve::NurbsCurve(_) => find_splits_on_nurbs_section(&edge, split_pts_3d, tol),
            EdgeCurve::Line if rule == AnchorRule::Exact => {
                find_exact_splits_on_line(&edge, split_pts_3d, tol)?
            }
            EdgeCurve::Line => find_splits_on_line(&edge, split_pts_3d, tol),
            // Unreachable: `gfa::reject_unsupported_curves` refuses these
            // curve types before the pipeline starts. A chord-based fallback
            // here would desync the split against the neighbouring face.
            EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::PerpendicularCylinderSection(_) => Vec::new(),
        };

        if splits.is_empty() {
            result.push(edge);
            continue;
        }

        let circle_iso_v_rim = matches!(edge.curve_3d, EdgeCurve::Circle(_))
            && circle_edge_is_iso_v_rim(&edge, surface, tol);
        // A CLOSED rim on a cylinder/cone spans a whole period in the edge's own
        // unwrapped u (`start_u` -> `start_u ± 2π`, signed by the traversal). A
        // raw principal-value projection of each split point would drop the
        // pieces back into `[0, 2π)`, so the interior joints lose phase
        // coherence with the neighbouring boundary edges and the ring stops
        // reading as a monotone walk across the cut-open strip. Interpolate in
        // the edge's own span instead — the closed-edge counterpart of the
        // `circle_iso_v_rim` branch, which covers only OPEN rims.
        let closed_ring_dir = (matches!(edge.curve_3d, EdgeCurve::Circle(_))
            && matches!(surface, FaceSurface::Cylinder(_) | FaceSurface::Cone(_))
            && (edge.start_3d - edge.end_3d).length() < tol)
            .then(|| {
                let stored_span = edge.end_uv.x() - edge.start_uv.x();
                let natural_dir = if stored_span.abs() > tol {
                    stored_span.signum()
                } else {
                    1.0
                };
                if edge.forward {
                    natural_dir
                } else {
                    -natural_dir
                }
            });
        let mut prev_uv = edge.start_uv;
        let mut prev_3d = edge.start_3d;
        let mut prev_t = 0.0;
        for &(t, pt) in &splits {
            // Circle splits carry the exact on-curve foot; re-evaluating via
            // `evaluate_edge_at_t` would re-apply the CCW-span convention
            // that iso-v rim splits deliberately bypass. NURBS splits carry
            // the CANDIDATE point itself (validated within `tol` of the
            // curve): it is the neighbouring face's anchor, and adopting it
            // verbatim gives both faces the identical split vertex.
            let split_3d = if matches!(
                edge.curve_3d,
                EdgeCurve::Circle(_) | EdgeCurve::NurbsCurve(_)
            ) {
                pt
            } else {
                evaluate_edge_at_t(
                    &edge.curve_3d,
                    edge.start_3d,
                    edge.end_3d,
                    edge.traversal_domain(),
                    t,
                )
            };
            let split_uv = if let Some(f) = frame {
                f.project(split_3d)
            } else if let Some(dir) = closed_ring_dir {
                remus_math::vec::Point2::new(
                    std::f64::consts::TAU.mul_add(dir * t, edge.start_uv.x()),
                    edge.start_uv.y(),
                )
            } else if circle_iso_v_rim {
                // Interpolate within the edge's own UV span: an iso-v rim's
                // pcurve is u-linear, and a raw principal-value projection
                // would break phase coherence with the neighbouring
                // boundary edges' unwrapped u.
                remus_math::vec::Point2::new(
                    (edge.end_uv.x() - edge.start_uv.x()).mul_add(t, edge.start_uv.x()),
                    edge.start_uv.y(),
                )
            } else {
                project_point_on_surface(split_3d, surface, &[], None)?
            };
            let child_domain = edge.sub_traversal_domain_fraction(prev_t, t);
            let pcurve = compute_pcurve_on_surface_in_domain(
                &edge.curve_3d,
                prev_3d,
                split_3d,
                child_domain,
                surface,
                &[],
                frame,
            )?;
            result.push(OrientedPCurveEdge {
                curve_3d: edge.curve_3d.clone(),
                trim: edge.sub_trim_fraction(prev_t, t),
                pcurve,
                start_uv: prev_uv,
                end_uv: split_uv,
                start_3d: prev_3d,
                end_3d: split_3d,
                forward: edge.forward,
                source_edge_idx: None,
                pave_block_id: None,
                source_topo_edge: edge.source_topo_edge,
            });
            prev_uv = split_uv;
            prev_3d = split_3d;
            prev_t = t;
        }
        let tail_domain = edge.sub_traversal_domain_fraction(prev_t, 1.0);
        let pcurve = compute_pcurve_on_surface_in_domain(
            &edge.curve_3d,
            prev_3d,
            edge.end_3d,
            tail_domain,
            surface,
            &[],
            frame,
        )?;
        // The stored `end_uv` of a closed rim follows the CURVE's direction
        // (`sample_edge_to_uv` ignores orientation), so a reverse-traversed ring
        // would close a period on the wrong side of its own start.
        let tail_end_uv = match closed_ring_dir {
            Some(dir) => remus_math::vec::Point2::new(
                std::f64::consts::TAU.mul_add(dir, edge.start_uv.x()),
                edge.start_uv.y(),
            ),
            None => edge.end_uv,
        };
        result.push(OrientedPCurveEdge {
            curve_3d: edge.curve_3d.clone(),
            trim: edge.sub_trim_fraction(prev_t, 1.0),
            pcurve,
            start_uv: prev_uv,
            end_uv: tail_end_uv,
            start_3d: prev_3d,
            end_3d: edge.end_3d,
            forward: edge.forward,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: edge.source_topo_edge,
        });
    }
    Ok(result)
}

/// Find split parameters on a line edge. Returns `(t, split_3d)` sorted by `t`.
pub(super) fn find_splits_on_line(
    edge: &OrientedPCurveEdge,
    split_pts_3d: &[Point3],
    tol: f64,
) -> Vec<(f64, Point3)> {
    let edge_dir = edge.end_3d - edge.start_3d;
    let edge_len_sq = edge_dir.dot(edge_dir);
    if edge_len_sq < tol * tol {
        return Vec::new();
    }
    let edge_length = edge_len_sq.sqrt();
    let endpoint_parameter_band = tol / edge_length;
    let weld = super::local_weld_band(tol, edge_length);
    let mut splits = Vec::new();
    for &sp in split_pts_3d {
        crate::perf::bump_face_split_probe();
        let to_pt = sp - edge.start_3d;
        let t = to_pt.dot(edge_dir) / edge_len_sq;
        if t <= endpoint_parameter_band || t >= 1.0 - endpoint_parameter_band {
            continue;
        }
        let closest = edge.start_3d + edge_dir * t;
        let dist = (sp - closest).length();
        // Weld-scale acceptance, not exact-tol: a plane-plane section
        // endpoint carries clip/trim rounding of a few tol — the kumiko
        // lattice chain ends measured 2.1e-7 and 2.3e-7 off their boundary
        // edges — and rejecting the anchor leaves the section chain a
        // pendant the arrangement rightly refuses, so the face under-splits
        // and the fuse aborts on an open growth shell. The split point uses
        // the foot on the line, so boundary pieces stay exact.
        if dist < weld {
            // Return the FOOT, not the raw candidate: the candidate may sit
            // anywhere in the weld band, and consumers thread the returned
            // point into wires (section T-junction splits use it verbatim).
            splits.push((t, closest));
        }
    }
    // hot: 16,384+ calls in one criterion --test + native perf pass.
    #[allow(clippy::disallowed_methods)]
    splits.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    // Fit-error copies of one junction must weld in model space. Comparing
    // normalized fractions with a length tolerance also merges distinct
    // anchors on long edges.
    splits.dedup_by(|a, b| (a.1 - b.1).length() < weld);
    splits
}

/// Split parameters on a straight HOLE edge: only the points that lie on
/// the edge, each at its own foot, sorted along it. The rule is
/// [`crate::section_tolerance::exact_line_splits`], which phase FF runs
/// too. See [`split_hole_edges_at_anchors`].
fn find_exact_splits_on_line(
    edge: &OrientedPCurveEdge,
    anchors: &[Point3],
    tol: f64,
) -> Result<Vec<(f64, Point3)>, crate::error::AlgoError> {
    for _ in anchors {
        crate::perf::bump_face_split_probe();
    }
    crate::section_tolerance::exact_line_splits(edge.start_3d, edge.end_3d, anchors, tol)
        .map_err(anchors_too_close)
}

// Angular fractions have no fixed conversion to length, especially on an
// ellipse. Endpoint coincidence uses the same model-space distance as vertices.
fn arc_split_is_interior(
    edge: &OrientedPCurveEdge,
    point: Point3,
    fraction: f64,
    linear: f64,
) -> bool {
    fraction > 0.0
        && fraction < 1.0
        && (point - edge.start_3d).length() > linear
        && (point - edge.end_3d).length() > linear
}

/// Find split parameters on a circle edge. Uses `Circle3D::project` for angular
/// projection, then normalizes into the edge's `[0, 1]` parameter range.
///
/// Note: `domain_with_endpoints` for full circles (start approx end) returns the
/// full `(-pi, pi]` domain. For true arcs, it uses endpoint projection -- this
/// is correct for the boundary edges produced by `make_cylinder`/`make_cone`.
pub(super) fn find_splits_on_circle(
    circle: &remus_math::curves::Circle3D,
    edge: &OrientedPCurveEdge,
    split_pts_3d: &[Point3],
    surface: &FaceSurface,
    tol: f64,
) -> Vec<(f64, Point3)> {
    let (t0, t1) = edge.domain();
    let span = t1 - t0;
    if span.abs() < 1e-14 {
        return Vec::new();
    }
    // `domain_with_endpoints` always returns the CCW span between the stored
    // endpoints, but an OPEN boundary arc traversed clockwise covers the
    // COMPLEMENT arc — a rim quarter-arc walked CW reads as its 270°
    // complement, so an on-arc split point normalizes outside [0,1] and the
    // split is dropped (the section dangles, the pendant filter removes it,
    // and the rim never splits at section endpoints — the A1-corner
    // doubled-dovetail nub). Where the edge is an iso-v rim on a
    // cylinder/cone, its own UV span IS the true arc (u varies linearly at
    // constant v), so test containment and parameterize directly in the
    // edge's unwrapped u-range instead of guessing between the CCW span and
    // its complement. Everywhere else — plane-face arcs (whose UV image is
    // an arc, not a segment) and closed circles — keep the original CCW
    // convention untouched; the d-series lip fuses are calibrated to it.
    let is_iso_v_rim = circle_edge_is_iso_v_rim(edge, surface, tol);
    // A CLOSED circle has no span between its endpoints, so
    // `domain_with_endpoints` hands back the circle's intrinsic full domain,
    // anchored at the circle's own angular origin instead of at the edge's
    // start point. The consumer chains the pieces from `start_3d` in ascending
    // `t`, so whenever those two anchors differ (a cylinder seam away from the
    // origin) the start point itself reads as an interior split and the pieces
    // neither tile the ring nor stay disjoint — the wedge between the origin
    // and the seam comes out covered twice, once inside the leading piece and
    // again as a trailing forward/reverse pair. Anchor at the edge's start
    // angle, signed by the traversal direction, so `t` is monotone along the
    // walk (a periodic rim is traversed CW on the top cap, CCW on the bottom).
    //
    // The mismatch is a property of the CLOSED edge, not of the surface under
    // it: a cylinder cap coplanar with a box face is a plane whose rim is a
    // closed circle seamed away from the circle's origin, and it fails exactly
    // the same way — the in-body wedge comes back twice (once as a piece
    // spanning the seam, once on its own) and the protruding crescent never
    // gets a face, leaving the fused shell open where the wall pokes out.
    // `split_boundary_edges_at_3d_points` consumes these `t` values through
    // its own UV-span branch for cylinder/cone rims and through the frame
    // projection for plane faces, so both anchor consistently.
    let closed_anchor =
        ((edge.start_3d - edge.end_3d).length() < tol).then(|| circle.project(edge.start_3d));
    let u_span = edge.end_uv.x() - edge.start_uv.x();
    let mut splits = Vec::new();
    for &sp in split_pts_3d {
        crate::perf::bump_face_split_probe();
        let angle = circle.project(sp);
        let closest = circle.evaluate(angle);
        if (sp - closest).length() > tol {
            continue;
        }
        let t_norm = if let Some(base) = closed_anchor {
            let delta = if edge.forward {
                angle - base
            } else {
                base - angle
            };
            delta.rem_euclid(std::f64::consts::TAU) / std::f64::consts::TAU
        } else if is_iso_v_rim {
            // Unwrap the surface u of the split point into the edge's own
            // u-range (shift by whole turns toward the range midpoint), then
            // parameterize linearly along the traversal.
            let Some((u_raw, _)) = surface.project_point(closest) else {
                continue;
            };
            let mid = f64::midpoint(edge.start_uv.x(), edge.end_uv.x());
            let turns = ((mid - u_raw) / std::f64::consts::TAU).round();
            let u = std::f64::consts::TAU.mul_add(turns, u_raw);
            (u - edge.start_uv.x()) / u_span
        } else if matches!(surface, FaceSurface::Plane { .. }) && !edge.forward {
            // A reversed-traversal plane arc covers ccw(end→start); the
            // ccw(start→end) span below is its COMPLEMENT, so on-arc points
            // would normalize outside [0,1] and drop (a bay ring absorbed
            // into the outer boundary is walked CW — its section crossings
            // never split it). Normalize in the physical span and map back
            // to traversal order.
            let (p0, p1) = edge.native_domain();
            let pspan = p1 - p0;
            if pspan.abs() < 1e-14 {
                continue;
            }
            1.0 - normalize_angle_in_span(angle, p0, pspan)
        } else {
            normalize_angle_in_span(angle, t0, span)
        };
        if !arc_split_is_interior(edge, closest, t_norm, tol) {
            continue;
        }
        splits.push((t_norm, closest));
    }
    splits.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    splits.dedup_by(|a, b| (a.1 - b.1).length() < tol);
    // Only once the rim is actually being cut. An UNSPLIT closed rim is a full
    // circle, which `domain_with_endpoints` recovers from the curve's own
    // domain with no ambiguity to resolve — subdividing it would split every
    // untouched rim in every boolean into two half-arcs.
    if !splits.is_empty()
        && let Some(base) = closed_anchor
    {
        subdivide_ambiguous_closed_rim_pieces(circle, base, edge.forward, &mut splits);
    }
    splits
}

/// Add split parameters that keep a closed rim unambiguous to the planar
/// chord arrangement.
///
/// The plane-face arrangement subdivides an arc by its CHORD, and a chord says
/// nothing about which side of itself the arc bulges to. Under a half turn that
/// is recoverable — every arc convention in the codebase agrees there. A MAJOR
/// piece breaks the tie: the same chord serves the piece and its complement, so
/// a cap cut into an in-body wedge and a protruding crescent can come back with
/// the wedge twice and no crescent at all, leaving the fused shell open where
/// the wall pokes out. Subdividing major pieces keeps every emitted arc inside
/// the range its chord determines.
///
/// Major pieces are divided at the rim's fixed quarter-turn stations (measured
/// from the seam vertex `base`) that fall inside them. A rim with four or more
/// crossings gets a station in every quadrant: that is the
/// multiple-disjoint-lobe regime, where individually minor arcs can still form
/// a chain whose chords step across a circle extremum and make the planar
/// arrangement classify the wrong cell.
///
/// The stations depend only on the closed rim edge — its circle and its seam
/// vertex — never on which crossings one face happens to see. That is what
/// keeps the cap and the wall split in step. Halving each major gap at its own
/// midpoint did not: the wall rim also carries the seam-antipodal split, so the
/// two faces see different gaps and pick different midpoints. A cylinder on a
/// box's corner edge, both based at z = 0, put a 225° vertex on the cap and a
/// 270° vertex on the wall, and the union of both survived into the result as
/// a degree-2 vertex between two arcs of one circle on the same two faces.
fn subdivide_ambiguous_closed_rim_pieces(
    circle: &remus_math::curves::Circle3D,
    base: f64,
    forward: bool,
    splits: &mut Vec<(f64, Point3)>,
) {
    // `t` runs over the full turn, so a half turn is half the range. An
    // EXACTLY half-turn piece is the worst case rather than the safe boundary
    // — its chord is a diameter, so the two arcs it could denote are mirror
    // images of equal length and nothing about the chord distinguishes them.
    // It arises whenever the cutting plane passes through the circle's centre
    // (a cylinder fused flush against a box face it is centred on), so split
    // it too.
    const MAX_PIECE: f64 = 0.5;
    const PIECE_EPS: f64 = 1e-9;
    const STATION_SNAP: f64 = 1.0 / 64.0;
    let dir = if forward { 1.0 } else { -1.0 };
    // Four or more boundary crossings can cut a disc into multiple disjoint
    // exterior lobes. The planar arrangement reasons about each circular arc
    // through its chord, so keep a fixed quarter-turn station in every
    // quadrant: no chord can then stand in for an arc that turns past a circle
    // extremum and changes which arrangement cell it bounds.
    if splits.len() >= 4 {
        for t in [0.25, 0.5, 0.75] {
            // A split already within 1/64 turn holds the extremum to that
            // angle. Adding the station anyway would put a vertex on the rim
            // that a coplanar partner face lacks (a gear tooth's tip land
            // straddling it), and the pair would no longer match.
            if splits.iter().all(|(s, _)| (*s - t).abs() >= STATION_SNAP) {
                let angle = std::f64::consts::TAU.mul_add(dir * t, base);
                splits.push((t, circle.evaluate(angle)));
            }
        }
        splits.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    }
    let mut bounds: Vec<f64> = Vec::with_capacity(splits.len() + 2);
    bounds.push(0.0);
    bounds.extend(splits.iter().map(|s| s.0));
    bounds.push(1.0);
    let mut added: Vec<(f64, Point3)> = Vec::new();
    for w in bounds.windows(2) {
        let gap = w[1] - w[0];
        if gap <= MAX_PIECE - PIECE_EPS {
            continue;
        }
        // Every quarter-turn station strictly inside the major piece, kept
        // clear of its ends by the same snap as above so no sliver arc is
        // emitted. The piece spans at least a half turn less PIECE_EPS, so the
        // window left after the snap is longer than a quarter turn and holds
        // at least one station; every emitted piece then spans at most a
        // quarter turn plus one snap — well under the half-turn ceiling.
        for t in [0.25, 0.5, 0.75] {
            if t >= w[0] + STATION_SNAP && t <= w[1] - STATION_SNAP {
                let angle = std::f64::consts::TAU.mul_add(dir * t, base);
                added.push((t, circle.evaluate(angle)));
            }
        }
    }
    if added.is_empty() {
        return;
    }
    splits.extend(added);
    splits.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
}

/// True when a circle boundary edge is an open iso-v rim on a cylinder/cone —
/// the gate under which `find_splits_on_circle` parameterizes splits in the
/// edge's own UV span (and the split consumer must interpolate UV the same
/// way to stay phase-coherent).
pub(super) fn circle_edge_is_iso_v_rim(
    edge: &OrientedPCurveEdge,
    surface: &FaceSurface,
    tol: f64,
) -> bool {
    let u_span = edge.end_uv.x() - edge.start_uv.x();
    (edge.start_3d - edge.end_3d).length() >= tol
        && matches!(surface, FaceSurface::Cylinder(_) | FaceSurface::Cone(_))
        && (edge.start_uv.y() - edge.end_uv.y()).abs() < 1e-9
        && u_span.abs() > 1e-9
        && u_span.abs() < std::f64::consts::TAU - 1e-9
}

/// Find split parameters on a marched-NURBS SECTION edge by sampled
/// point-to-curve projection.
///
/// The chord-based `find_splits_on_line` misses a junction point that lies on
/// the CURVE but off its chord (a plane×cone conic bulges millimetres past the
/// chord), so a section chain meeting the conic mid-span never splits it and
/// the weave breaks. Returned fractions follow the carried traversal domain,
/// matching the child-trim construction at both splitting call sites.
pub(super) fn find_splits_on_nurbs_section(
    edge: &OrientedPCurveEdge,
    split_pts_3d: &[Point3],
    tol: f64,
) -> Vec<(f64, Point3)> {
    let EdgeCurve::NurbsCurve(curve) = &edge.curve_3d else {
        return Vec::new();
    };
    let bounds = curve.aabb().expanded(tol);
    let n_samples = 64usize;
    // Hoist the carried domain: reconstructing it at every evaluation repeats
    // endpoint projections and loses the trim and reverse-twin orientation.
    let (dom0, dom1) = edge.traversal_domain();
    let dom_span = dom1 - dom0;
    let eval_at = |t: f64| -> Point3 {
        edge.curve_3d
            .evaluate_with_endpoints(t.mul_add(dom_span, dom0), edge.start_3d, edge.end_3d)
    };
    let samples: Vec<Point3> = (0..=n_samples)
        .map(|i| {
            #[allow(clippy::cast_precision_loss)]
            eval_at(i as f64 / n_samples as f64)
        })
        .collect();
    let mut splits: Vec<(f64, Point3)> = Vec::new();
    for &sp in split_pts_3d {
        crate::perf::bump_face_split_probe();
        // A distant sample cannot reject an on-curve point between samples;
        // only the conservative control-polygon bound supports early rejection.
        if !bounds.contains_point(sp) {
            continue;
        }
        // Nearest sample, then refine within its two neighbouring segments.
        let (mut best_i, mut best_d) = (0usize, f64::MAX);
        for (i, s) in samples.iter().enumerate() {
            let d = (*s - sp).length();
            if d < best_d {
                best_d = d;
                best_i = i;
            }
        }
        #[allow(clippy::cast_precision_loss)]
        let (mut lo, mut hi) = (
            best_i.saturating_sub(1) as f64 / n_samples as f64,
            (best_i + 1).min(n_samples) as f64 / n_samples as f64,
        );
        #[allow(clippy::cast_precision_loss)]
        let mut t = best_i as f64 / n_samples as f64;
        // Tangent projection usually resolves an on-curve anchor in a few
        // steps; keep it inside the sampled bracket and verify in model space.
        for _ in 0..12 {
            let residual = eval_at(t) - sp;
            if residual.length() <= tol * 0.1 {
                break;
            }
            let tangent = curve.derivatives(t.mul_add(dom_span, dom0), 1)[1] * dom_span;
            let speed_squared = tangent.dot(tangent);
            if !speed_squared.is_finite() || speed_squared <= f64::MIN_POSITIVE {
                break;
            }
            let candidate = (t - residual.dot(tangent) / speed_squared).clamp(lo, hi);
            if (candidate - t).abs() <= f64::EPSILON {
                break;
            }
            t = candidate;
        }
        if (eval_at(t) - sp).length() > tol {
            // Refine to floating-point resolution rather than a fixed parameter
            // accuracy that expands into a large model-space error.
            for _ in 0..96 {
                let m1 = lo + (hi - lo) / 3.0;
                let m2 = hi - (hi - lo) / 3.0;
                if m1 <= lo || m2 >= hi {
                    break;
                }
                if (eval_at(m1) - sp).length() < (eval_at(m2) - sp).length() {
                    hi = m2;
                } else {
                    lo = m1;
                }
            }
            t = f64::midpoint(lo, hi);
        }
        if (eval_at(t) - sp).length() > tol {
            continue;
        }
        if !arc_split_is_interior(edge, sp, t, tol) {
            continue;
        }
        splits.push((t, sp));
    }
    splits.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    splits.dedup_by(|a, b| (a.1 - b.1).length() < tol);
    splits
}

/// Find split parameters on an open CIRCLE SECTION edge, using the
/// SHORTER-arc convention that `evaluate_edge_at_t` uses.
///
/// Circle section arcs are ≤ π by construction (the FF closed-circle emitter
/// splits longer spans), and `split_face_2d` pushes each section as a
/// forward/reverse PAIR. `domain_with_endpoints` assumes CCW traversal, so for
/// the REVERSE twin it returns the LONG complement span (e.g. 315 deg for a
/// 45 deg corner arc) — under which a point on the circle but OUTSIDE the arc
/// normalizes to an interior `t`, and the split evaluator (shorter-arc) then
/// mints a phantom vertex on the true arc's interior, breaking partition
/// alignment between coincident caps. The shorter-arc parameterization here
/// matches the evaluator for both twins. Boundary-edge splitting keeps the
/// CCW-domain convention (`find_splits_on_circle`) — boundary arcs may
/// genuinely exceed π, as may ellipse sections (no π-split guarantee), so
/// both stay on the domain-based finders.
pub(super) fn find_splits_on_section_arc(
    edge: &OrientedPCurveEdge,
    split_pts_3d: &[Point3],
    tol: f64,
) -> Vec<(f64, Point3)> {
    let EdgeCurve::Circle(circle) = &edge.curve_3d else {
        return Vec::new();
    };
    let a0 = circle.project(edge.start_3d);
    let delta = shorter_arc_delta(circle.project(edge.end_3d) - a0);
    if delta.abs() < 1e-14 {
        return Vec::new();
    }
    let mut splits = Vec::new();
    for &sp in split_pts_3d {
        crate::perf::bump_face_split_probe();
        let angle = circle.project(sp);
        let closest = circle.evaluate(angle);
        if (sp - closest).length() > tol {
            continue;
        }
        let t_norm = shorter_arc_delta(angle - a0) / delta;
        if !arc_split_is_interior(edge, closest, t_norm, tol) {
            continue;
        }
        splits.push((t_norm, sp));
    }
    splits.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    splits.dedup_by(|a, b| (a.1 - b.1).length() < tol);
    splits
}

/// Find split parameters on an ELLIPSE SECTION edge — the ellipse twin of
/// [`find_splits_on_section_arc`].
///
/// Sections are pushed as forward/reverse pairs, and the CCW
/// `domain_with_endpoints` span for the reverse twin is the LONG complement.
/// A point on the ellipse but OUTSIDE the section's own arc — e.g. an
/// endpoint of ANOTHER window of the same multi-window ellipse (a socket
/// chamfer plane cutting a pad cylinder yields one closed ellipse with
/// several in-face windows) — then normalizes to an interior `t`, and the
/// shorter-arc split evaluator mints a phantom vertex inside the true arc.
/// Only the reverse twin is affected, so the pair desyncs: the wire builders
/// trace zero-area lens cells between the whole forward copy and the split
/// reverse pieces, the cells attach as degenerate out-and-back hole wires,
/// and the shell opens. The shorter-arc parameterization here matches
/// `evaluate_edge_at_t` for both twins; an ellipse section spanning > π is
/// already outside that evaluator's contract, so matching it is strictly
/// more consistent than the domain-based normalization.
pub(super) fn find_splits_on_section_ellipse(
    edge: &OrientedPCurveEdge,
    split_pts_3d: &[Point3],
    tol: f64,
) -> Vec<(f64, Point3)> {
    let EdgeCurve::Ellipse(ellipse) = &edge.curve_3d else {
        return Vec::new();
    };
    let a0 = ellipse.project(edge.start_3d);
    let delta = shorter_arc_delta(ellipse.project(edge.end_3d) - a0);
    if delta.abs() < 1e-14 {
        return Vec::new();
    }
    let mut splits = Vec::new();
    for &sp in split_pts_3d {
        crate::perf::bump_face_split_probe();
        let angle = ellipse.project(sp);
        let closest = ellipse.evaluate(angle);
        if (sp - closest).length() > tol {
            continue;
        }
        let t_norm = shorter_arc_delta(angle - a0) / delta;
        if !arc_split_is_interior(edge, closest, t_norm, tol) {
            continue;
        }
        splits.push((t_norm, sp));
    }
    splits.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    splits.dedup_by(|a, b| (a.1 - b.1).length() < tol);
    splits
}

/// Find split parameters on an ellipse edge.
pub(super) fn find_splits_on_ellipse(
    ellipse: &remus_math::curves::Ellipse3D,
    edge: &OrientedPCurveEdge,
    split_pts_3d: &[Point3],
    tol: f64,
) -> Vec<(f64, Point3)> {
    let (t0, t1) = edge.domain();
    let span = t1 - t0;
    if span.abs() < 1e-14 {
        return Vec::new();
    }
    let mut splits = Vec::new();
    for &sp in split_pts_3d {
        crate::perf::bump_face_split_probe();
        let angle = ellipse.project(sp);
        let closest = ellipse.evaluate(angle);
        if (sp - closest).length() > tol {
            continue;
        }
        let t_norm = normalize_angle_in_span(angle, t0, span);
        if !arc_split_is_interior(edge, closest, t_norm, tol) {
            continue;
        }
        splits.push((t_norm, sp));
    }
    splits.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    splits.dedup_by(|a, b| (a.1 - b.1).length() < tol);
    splits
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]
    use super::*;
    use remus_math::curves2d::{Curve2D, Line2D};
    use remus_math::nurbs::fitting::interpolate;
    use remus_math::vec::{Point2, Vec2};

    fn parabola_section_edge(reversed: bool) -> OrientedPCurveEdge {
        let pts: Vec<Point3> = (0..=8)
            .map(|k| {
                let x = -2.0 + 4.0 * f64::from(k) / 8.0;
                Point3::new(x, x * x, 0.0)
            })
            .collect();
        let nurbs = interpolate(&pts, 3).unwrap();
        let (start_3d, end_3d) = if reversed {
            (pts[8], pts[0])
        } else {
            (pts[0], pts[8])
        };
        let domain = nurbs.domain();
        OrientedPCurveEdge {
            curve_3d: EdgeCurve::NurbsCurve(nurbs),
            trim: Some(domain),
            pcurve: Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap()),
            start_uv: Point2::new(0.0, 0.0),
            end_uv: Point2::new(1.0, 0.0),
            start_3d,
            end_3d,
            forward: !reversed,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        }
    }

    #[test]
    fn nurbs_section_splits_ordered_along_forward_edge() {
        let edge = parabola_section_edge(false);
        let eval = |t: f64| {
            evaluate_edge_at_t(
                &edge.curve_3d,
                edge.start_3d,
                edge.end_3d,
                edge.traversal_domain(),
                t,
            )
        };
        let (sp_a, sp_b) = (eval(0.3), eval(0.7));
        let splits = find_splits_on_nurbs_section(&edge, &[sp_b, sp_a], 1e-3);
        assert_eq!(splits.len(), 2);
        assert!((splits[0].1 - sp_a).length() < 1e-6);
        assert!((splits[1].1 - sp_b).length() < 1e-6);
    }

    fn ellipse_section_edge(
        ellipse: &remus_math::curves::Ellipse3D,
        a0: f64,
        a1: f64,
        forward: bool,
    ) -> OrientedPCurveEdge {
        let (s, e) = if forward {
            (ellipse.evaluate(a0), ellipse.evaluate(a1))
        } else {
            (ellipse.evaluate(a1), ellipse.evaluate(a0))
        };
        OrientedPCurveEdge {
            curve_3d: EdgeCurve::Ellipse(ellipse.clone()),
            trim: Some((a0, a1)),
            pcurve: Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap()),
            start_uv: Point2::new(0.0, 0.0),
            end_uv: Point2::new(1.0, 0.0),
            start_3d: s,
            end_3d: e,
            forward,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        }
    }

    /// A multi-window ellipse (one closed cylinder×plane ellipse emitted as
    /// several in-face windows): a point from ANOTHER window lies on the
    /// ellipse but outside this section's own arc. The CCW-domain finder
    /// normalized it to an interior `t` on the REVERSE twin only (the long
    /// complement span), minting a phantom split that desynced the twins.
    #[test]
    fn ellipse_section_reverse_twin_ignores_other_window_points() {
        use remus_math::curves::Ellipse3D;
        use remus_math::vec::Vec3;

        let ellipse = Ellipse3D::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            2.0,
            1.0,
        )
        .unwrap();
        let other_window_pt = ellipse.evaluate(3.0);
        let junction = ellipse.evaluate(0.6);

        for forward in [true, false] {
            let edge = ellipse_section_edge(&ellipse, 0.2, 1.0, forward);
            let phantom = find_splits_on_section_ellipse(&edge, &[other_window_pt], 1e-7);
            assert!(
                phantom.is_empty(),
                "other-window point must not split the {} twin",
                if forward { "forward" } else { "reverse" }
            );

            let real = find_splits_on_section_ellipse(&edge, &[junction], 1e-7);
            assert_eq!(real.len(), 1);
            let minted = evaluate_edge_at_t(
                &edge.curve_3d,
                edge.start_3d,
                edge.end_3d,
                edge.traversal_domain(),
                real[0].0,
            );
            assert!(
                (minted - junction).length() < 1e-9,
                "split evaluator must mint the junction point on both twins"
            );
        }

        // The general boundary finder intentionally retains its structural
        // endpoint-domain convention; the section-specific finder above is
        // what makes the reverse twin safe.
        let rev = ellipse_section_edge(&ellipse, 0.2, 1.0, false);
        let old = find_splits_on_ellipse(&ellipse, &rev, &[other_window_pt], 1e-7);
        assert_eq!(old.len(), 1);
    }

    /// A CLOSED rim on a cylinder, seamed at 3pi/2 (i.e. NOT at the circle's
    /// own angular origin), with split points bracketing that seam.
    fn closed_rim_edge(forward: bool) -> (FaceSurface, OrientedPCurveEdge, Vec<Point3>) {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::CylindricalSurface;
        use remus_math::vec::Vec3;
        use std::f64::consts::TAU;

        let cyl =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 5.0)
                .unwrap();
        let surface = FaceSurface::Cylinder(cyl);
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            5.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();

        let seam_angle = 1.5 * std::f64::consts::PI;
        let seam = circle.evaluate(seam_angle);
        let (u_seam, _) = surface.project_point(seam).unwrap();
        // `sample_edge_to_uv` walks the CURVE, ignoring the traversal flag, so a
        // closed rim always reports its span as `u_seam -> u_seam + 2pi`.
        let edge = OrientedPCurveEdge {
            curve_3d: EdgeCurve::Circle(circle.clone()),
            trim: None,
            pcurve: Curve2D::Line(
                Line2D::new(Point2::new(u_seam, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
            ),
            start_uv: Point2::new(u_seam, 0.0),
            end_uv: Point2::new(u_seam + TAU, 0.0),
            start_3d: seam,
            end_3d: seam,
            forward,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        };
        // Two splits straddling the seam, plus the seam-antipodal one the
        // periodic path always contributes.
        let splits = vec![
            circle.evaluate(seam_angle - 0.3),
            circle.evaluate(seam_angle + 0.3),
            circle.evaluate(seam_angle + std::f64::consts::PI),
        ];
        (surface, edge, splits)
    }

    /// Total angular sweep of a chain of rim pieces, measured in the traversal
    /// direction. A correct partition of a full ring sweeps exactly 2pi.
    fn chain_sweep(pieces: &[OrientedPCurveEdge], surface: &FaceSurface, forward: bool) -> f64 {
        use std::f64::consts::TAU;
        pieces
            .iter()
            .map(|p| {
                let (u0, _) = surface.project_point(p.start_3d).unwrap();
                let (u1, _) = surface.project_point(p.end_3d).unwrap();
                let d = if forward { u1 - u0 } else { u0 - u1 };
                d.rem_euclid(TAU)
            })
            .sum()
    }

    #[test]
    fn closed_rim_splits_tile_the_ring_exactly_once() {
        use std::f64::consts::TAU;
        let (surface, edge, splits) = closed_rim_edge(true);
        let start_u = edge.start_uv.x();
        let pieces = split_boundary_edges_at_3d_points(vec![edge], &splits, None, &surface, 1e-7)
            .expect("valid rim projections");

        assert_eq!(pieces.len(), 4, "3 splits must yield 4 rim pieces");
        // The pieces must chain end-to-end and cover the ring exactly once.
        // Anchoring the split parameters at the circle's angular origin instead
        // of the edge's own start point double-covers the wedge between the two
        // anchors, which shows up here as a 4pi sweep.
        for w in pieces.windows(2) {
            assert!(
                (w[0].end_3d - w[1].start_3d).length() < 1e-9,
                "rim pieces must chain end-to-end"
            );
        }
        let sweep = chain_sweep(&pieces, &surface, true);
        assert!(
            (sweep - TAU).abs() < 1e-9,
            "rim pieces must sweep exactly 2pi, got {sweep}"
        );
        // Stored UV must walk one full period in the traversal direction with
        // shared joints — a raw principal-value projection would drop the
        // interior joints back into [0, 2pi) and break the monotone strip.
        assert!((pieces[0].start_uv.x() - start_u).abs() < 1e-9);
        assert!(
            (pieces[3].end_uv.x() - (start_u + TAU)).abs() < 1e-9,
            "forward rim must close a period ABOVE its start, got {}",
            pieces[3].end_uv.x()
        );
        for w in pieces.windows(2) {
            assert!((w[0].end_uv.x() - w[1].start_uv.x()).abs() < 1e-9);
            assert!(
                w[1].start_uv.x() > w[0].start_uv.x(),
                "forward rim UV must increase monotonically"
            );
        }
    }

    #[test]
    fn closed_rim_splits_tile_the_ring_on_a_reversed_traversal() {
        // The top rim of a cylinder is traversed CW (`forward = false`) while
        // its stored UV span still runs CCW, so the piece UVs must follow the
        // TRAVERSAL or the ring stops reading as a monotone walk across the
        // cut-open strip.
        use std::f64::consts::TAU;
        let (surface, edge, splits) = closed_rim_edge(false);
        let start_u = edge.start_uv.x();
        let pieces = split_boundary_edges_at_3d_points(vec![edge], &splits, None, &surface, 1e-7)
            .expect("valid reversed rim projections");

        assert_eq!(pieces.len(), 4, "3 splits must yield 4 rim pieces");
        let sweep = chain_sweep(&pieces, &surface, false);
        assert!(
            (sweep - TAU).abs() < 1e-9,
            "rim pieces must sweep exactly 2pi, got {sweep}"
        );
        // Stored UV walks one full period in the traversal direction, and each
        // joint is shared, so the strip is monotone decreasing.
        assert!((pieces[0].start_uv.x() - start_u).abs() < 1e-9);
        assert!(
            (pieces[3].end_uv.x() - (start_u - TAU)).abs() < 1e-9,
            "reversed rim must close a period BELOW its start, got {}",
            pieces[3].end_uv.x()
        );
        for w in pieces.windows(2) {
            assert!((w[0].end_uv.x() - w[1].start_uv.x()).abs() < 1e-9);
            assert!(
                w[1].start_uv.x() < w[0].start_uv.x(),
                "reversed rim UV must decrease monotonically"
            );
        }
    }

    /// The cap and the wall of one closed rim must be cut at the same points.
    ///
    /// A cylinder on a box's corner edge, both based at z = 0: the box face
    /// crosses the rim a quarter turn past the seam. The plane cap (walked
    /// clockwise) sees only that crossing; the wall (walked counter-clockwise)
    /// also carries the seam-antipodal split the periodic path always adds.
    /// Halving each face's major gap at its own midpoint cut the cap at 225°
    /// from the seam and the wall at 270°, and the union of both survived as a
    /// degree-2 vertex between two arcs of one circle. Quarter-turn stations
    /// depend only on the rim, so both faces land on the same three points.
    #[test]
    fn closed_rim_major_piece_splits_match_on_cap_and_wall() {
        use std::f64::consts::{FRAC_PI_2, PI, TAU};
        let (wall_surface, wall_edge, _) = closed_rim_edge(true);
        let EdgeCurve::Circle(circle) = wall_edge.curve_3d.clone() else {
            unreachable!("closed_rim_edge builds a circle")
        };
        let mut cap_edge = wall_edge.clone();
        cap_edge.forward = false;
        let cap_surface = FaceSurface::Plane {
            normal: remus_math::vec::Vec3::new(0.0, 0.0, -1.0),
            d: 0.0,
        };
        let seam = 1.5 * PI;
        let crossing = circle.evaluate(seam + FRAC_PI_2);
        let antipode = circle.evaluate(seam + PI);

        let angles = |splits: &[(f64, Point3)]| -> Vec<f64> {
            let mut a: Vec<f64> = splits
                .iter()
                .map(|(_, p)| (circle.project(*p) - seam).rem_euclid(TAU))
                .collect();
            a.compact_sort_by(f64::total_cmp);
            a
        };
        let cap = find_splits_on_circle(&circle, &cap_edge, &[crossing], &cap_surface, 1e-7);
        let wall = find_splits_on_circle(
            &circle,
            &wall_edge,
            &[crossing, antipode],
            &wall_surface,
            1e-7,
        );
        let expected = [FRAC_PI_2, PI, 1.5 * PI];
        for (label, got) in [("cap", angles(&cap)), ("wall", angles(&wall))] {
            assert_eq!(got.len(), 3, "{label} splits: {got:?}");
            for (g, e) in got.iter().zip(expected) {
                assert!(
                    (g - e).abs() < 1e-9,
                    "{label} rim split at {g} rad from the seam, expected {e}: {got:?}"
                );
            }
        }
    }

    /// Every piece a closed rim is cut into stays below a half turn, wherever
    /// the crossings fall and whichever way the rim is walked, and no piece is
    /// a sliver below the station snap.
    #[test]
    fn closed_rim_pieces_stay_below_a_half_turn() {
        use std::f64::consts::TAU;
        let (_, edge, _) = closed_rim_edge(true);
        let EdgeCurve::Circle(circle) = edge.curve_3d else {
            unreachable!("closed_rim_edge builds a circle")
        };
        let base = 1.5 * std::f64::consts::PI;
        for forward in [true, false] {
            let dir = if forward { 1.0 } else { -1.0 };
            for k in 1..64 {
                for width in [0.0, 0.004, 0.02, 0.1, 0.3] {
                    let t0 = f64::from(k) / 64.0;
                    let mut splits: Vec<(f64, Point3)> = [t0, t0 + width]
                        .into_iter()
                        .filter(|t| *t < 1.0)
                        .map(|t| (t, circle.evaluate(TAU.mul_add(dir * t, base))))
                        .collect();
                    splits.dedup_by(|a, b| (a.0 - b.0).abs() < 1e-12);
                    let crossings: Vec<f64> = splits.iter().map(|s| s.0).collect();
                    // Bit identity: a crossing is carried through unchanged.
                    let mut ends: Vec<u64> = crossings.iter().map(|t| t.to_bits()).collect();
                    ends.extend([0.0_f64.to_bits(), 1.0_f64.to_bits()]);
                    subdivide_ambiguous_closed_rim_pieces(&circle, base, forward, &mut splits);
                    let mut bounds = vec![0.0];
                    bounds.extend(splits.iter().map(|s| s.0));
                    bounds.push(1.0);
                    for w in bounds.windows(2) {
                        let piece = w[1] - w[0];
                        assert!(
                            piece < 0.5 - 1e-9,
                            "piece {w:?} reaches a half turn (forward={forward}, \
                             crossings {crossings:?})"
                        );
                        // Only the caller's own crossings may sit closer
                        // together than the snap; an added station never does.
                        let both_crossings =
                            [w[0], w[1]].iter().all(|t| ends.contains(&t.to_bits()));
                        assert!(
                            both_crossings || piece >= 1.0 / 64.0,
                            "station sliver {w:?} (forward={forward}, crossings {crossings:?})"
                        );
                    }
                    for (t, p) in &splits {
                        let expected = circle.evaluate(TAU.mul_add(dir * t, base));
                        assert!((*p - expected).length() < 1e-9, "split point off its t");
                    }
                }
            }
        }
    }

    #[test]
    fn nurbs_section_splits_ordered_along_reversed_twin() {
        // The reverse twin shares its native trim but traverses it backwards;
        // returned fractions must tile children from start to end.
        let edge = parabola_section_edge(true);
        let eval = |t: f64| {
            evaluate_edge_at_t(
                &edge.curve_3d,
                edge.start_3d,
                edge.end_3d,
                edge.traversal_domain(),
                t,
            )
        };
        let (sp_a, sp_b) = (eval(0.3), eval(0.7));
        let splits = find_splits_on_nurbs_section(&edge, &[sp_a, sp_b], 1e-3);
        assert_eq!(splits.len(), 2);
        assert!((splits[0].1 - sp_a).length() < 1e-6);
        assert!((splits[1].1 - sp_b).length() < 1e-6);
        let d0 = (splits[0].1 - edge.start_3d).length();
        let d1 = (splits[1].1 - edge.start_3d).length();
        assert!(d0 < d1, "splits must walk start_3d → end_3d");
    }

    #[test]
    fn line_split_accepts_weld_band_probe_and_returns_the_foot() {
        // A probe 5 tol off the line must still anchor (section endpoints
        // carry a few tol of clip rounding), and the returned point must be
        // the exact foot on the line so wires stay on-edge.
        let tol = 1e-7;
        let edge = OrientedPCurveEdge {
            curve_3d: EdgeCurve::Line,
            trim: None,
            pcurve: Curve2D::Line(Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap()),
            start_uv: Point2::new(0.0, 0.0),
            end_uv: Point2::new(10.0, 0.0),
            start_3d: Point3::new(0.0, 0.0, 0.0),
            end_3d: Point3::new(10.0, 0.0, 0.0),
            forward: true,
            source_edge_idx: None,
            pave_block_id: None,
            source_topo_edge: None,
        };
        let probe = Point3::new(4.0, 5.0 * tol, 0.0);
        let splits = find_splits_on_line(&edge, &[probe], tol);
        assert_eq!(splits.len(), 1, "weld-band probe must anchor");
        let (t, foot) = splits[0];
        assert!((t - 0.4).abs() < 1e-9);
        assert!(
            foot.y().abs() < 1e-15,
            "returned point must be the foot on the line, got y={}",
            foot.y()
        );
        // Beyond the weld band: rejected.
        let far = Point3::new(4.0, 200.0 * tol, 0.0);
        assert!(find_splits_on_line(&edge, &[far], tol).is_empty());
    }

    #[test]
    fn line_split_endpoint_and_dedup_bands_have_length_units() {
        let tol = 1e-7;
        for length in [1e-4, 1.0, 1e6] {
            let edge = OrientedPCurveEdge {
                curve_3d: EdgeCurve::Line,
                trim: None,
                pcurve: Curve2D::Line(
                    Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
                ),
                start_uv: Point2::new(0.0, 0.0),
                end_uv: Point2::new(length, 0.0),
                start_3d: Point3::new(0.0, 0.0, 0.0),
                end_3d: Point3::new(length, 0.0, 0.0),
                forward: true,
                source_edge_idx: None,
                pave_block_id: None,
                source_topo_edge: None,
            };
            let near_endpoints = [
                Point3::new(0.5 * tol, 0.0, 0.0),
                Point3::new(length - 0.5 * tol, 0.0, 0.0),
            ];
            assert!(
                find_splits_on_line(&edge, &near_endpoints, tol).is_empty(),
                "sub-tolerance endpoint pieces at length {length:e}"
            );
            let separation = 0.001_f64.min(length * 0.1);
            let probes = [
                Point3::new(separation, 0.0, 0.0),
                Point3::new(length * 0.5, 0.0, 0.0),
                Point3::new(length * 0.5 + separation, 0.0, 0.0),
                Point3::new(length - separation, 0.0, 0.0),
            ];
            let splits = find_splits_on_line(&edge, &probes, tol);
            assert_eq!(
                splits.len(),
                probes.len(),
                "distinct anchors at length {length:e}"
            );
            for ((_, foot), expected) in splits.iter().zip(probes) {
                assert!((*foot - expected).length() <= tol);
            }
        }
    }

    #[test]
    fn analytic_arc_split_bands_have_length_units() {
        use remus_math::{
            curves::{Circle3D, Ellipse3D},
            vec::Vec3,
        };
        let tol = 1e-7;
        let mut failures = Vec::new();
        for radius in [1e-4, 1.0, 1e6] {
            let center = Point3::new(0.0, 0.0, 0.0);
            let normal = Vec3::new(0.0, 0.0, 1.0);
            let circle = Circle3D::new(center, normal, radius).unwrap();
            let ellipse = Ellipse3D::new(center, normal, 2.0 * radius, radius).unwrap();
            for kind in [
                "circle-boundary",
                "circle-section",
                "ellipse-boundary",
                "ellipse-section",
            ] {
                for forward in [true, false] {
                    if kind.ends_with("boundary") && !forward {
                        continue;
                    }
                    let circular = kind.starts_with("circle");
                    let evaluate = |angle| {
                        if circular {
                            circle.evaluate(angle)
                        } else {
                            ellipse.evaluate(angle)
                        }
                    };
                    let mut edge = ellipse_section_edge(&ellipse, 0.2, 1.0, forward);
                    if circular {
                        edge.curve_3d = EdgeCurve::Circle(circle.clone());
                    }
                    edge.start_3d = evaluate(if forward { 0.2 } else { 1.0 });
                    edge.end_3d = evaluate(if forward { 1.0 } else { 0.2 });
                    let split = |points: &[Point3]| match kind {
                        "circle-boundary" => find_splits_on_circle(
                            &circle,
                            &edge,
                            points,
                            &FaceSurface::Plane { normal, d: 0.0 },
                            tol,
                        ),
                        "circle-section" => find_splits_on_section_arc(&edge, points, tol),
                        "ellipse-boundary" => find_splits_on_ellipse(&ellipse, &edge, points, tol),
                        _ => find_splits_on_section_ellipse(&edge, points, tol),
                    };
                    let near = 0.1 * tol / (2.0 * radius);
                    let endpoints = [evaluate(0.2 + near), evaluate(1.0 - near)];
                    if !split(&endpoints).is_empty() {
                        failures.push(format!(
                            "{kind} radius={radius:e}: retained sub-tolerance endpoint pieces"
                        ));
                    }
                    let duplicates = [evaluate(0.6), evaluate(0.6 + near)];
                    if split(&duplicates).len() != 1 {
                        failures.push(format!("{kind} radius={radius:e} forward={forward}: near-coincident anchors did not merge"));
                    }
                    let gap = 0.001_f64.min(radius * 0.05) / (2.0 * radius);
                    let probes = [
                        evaluate(0.2 + gap),
                        evaluate(0.6),
                        evaluate(0.6 + gap),
                        evaluate(1.0 - gap),
                    ];
                    let actual = split(&probes);
                    if probes.iter().any(|probe| {
                        actual
                            .iter()
                            .all(|(_, point)| (*point - *probe).length() > tol)
                    }) {
                        failures.push(format!(
                            "{kind} radius={radius:e} forward={forward}: missing geometric anchor"
                        ));
                    }
                    if actual.len() != probes.len() {
                        failures.push(format!(
                            "{kind} radius={radius:e}: {} anchors, expected {}",
                            actual.len(),
                            probes.len()
                        ));
                    }
                }
            }
        }
        assert!(failures.is_empty(), "{}", failures.join("\n"));
    }

    #[test]
    fn nurbs_sections_project_default_tolerance_anchors_in_traversal_order() {
        let mut failures = Vec::new();
        for scale in [1e-4, 1.0, 1e6] {
            let points: Vec<_> = (0..=8)
                .map(|i| {
                    let x = -2.0 + 0.5 * f64::from(i);
                    Point3::new(scale * x, scale * x * x, 0.0)
                })
                .collect();
            let curve = interpolate(&points, 3).unwrap();
            let domain = curve.domain();
            for trimmed in [false, true] {
                let interval = if trimmed {
                    (
                        domain.0 + 0.2 * (domain.1 - domain.0),
                        domain.0 + 0.8 * (domain.1 - domain.0),
                    )
                } else {
                    domain
                };
                for forward in [true, false] {
                    let mut edge = parabola_section_edge(false);
                    edge.curve_3d = EdgeCurve::NurbsCurve(curve.clone());
                    edge.trim = Some(interval);
                    edge.forward = forward;
                    edge.start_3d = curve.evaluate(if forward { interval.0 } else { interval.1 });
                    edge.end_3d = curve.evaluate(if forward { interval.1 } else { interval.0 });
                    let (u0, u1) = edge.traversal_domain();
                    let distinct_gap = (1e-4_f64 / scale).min(0.05);
                    let probes: Vec<_> = [0.123, 0.3, 0.3 + distinct_gap, 0.7, 0.876]
                        .into_iter()
                        .map(|f| curve.evaluate((u1 - u0).mul_add(f, u0)))
                        .collect();
                    let result = find_splits_on_nurbs_section(&edge, &probes, 1e-7);
                    let label = format!("scale={scale:e} trimmed={trimmed} forward={forward}");
                    if result.len() != probes.len() {
                        failures.push(format!(
                            "{label}: {} anchors vs {}",
                            result.len(),
                            probes.len()
                        ));
                    }
                    for (i, &(fraction, point)) in result.iter().enumerate() {
                        let evaluated = curve.evaluate((u1 - u0).mul_add(fraction, u0));
                        if (evaluated - point).length() > 1e-7
                            || (point - probes[i]).length() > 1e-7
                        {
                            failures.push(format!(
                                "{label}: anchor {i} parameter does not follow traversal"
                            ));
                        }
                    }
                    let off_curve = Point3::new(0.1 * scale, scale, 0.0);
                    if !find_splits_on_nurbs_section(&edge, &[off_curve], 1e-7).is_empty() {
                        failures.push(format!("{label}: accepted an off-curve point"));
                    }
                    let tiny_fraction = 1e-9 / scale;
                    let endpoint_probes = [tiny_fraction, 1.0 - tiny_fraction]
                        .map(|f| curve.evaluate((u1 - u0).mul_add(f, u0)));
                    if !find_splits_on_nurbs_section(&edge, &endpoint_probes, 1e-7).is_empty() {
                        failures.push(format!("{label}: retained sub-tolerance endpoint pieces"));
                    }
                    let duplicates = [0.3, 0.3 + tiny_fraction]
                        .map(|f| curve.evaluate((u1 - u0).mul_add(f, u0)));
                    if find_splits_on_nurbs_section(&edge, &duplicates, 1e-7).len() != 1 {
                        failures.push(format!("{label}: near-coincident anchors did not merge"));
                    }
                    if trimmed {
                        let outside = curve.evaluate(domain.0 + 0.05 * (domain.1 - domain.0));
                        if !find_splits_on_nurbs_section(&edge, &[outside], 1e-7).is_empty() {
                            failures.push(format!(
                                "{label}: accepted a point outside the carried trim"
                            ));
                        }
                    }
                }
            }
        }
        assert!(failures.is_empty(), "{}", failures.join("\n"));
    }
}
