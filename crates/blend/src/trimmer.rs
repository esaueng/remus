// Modified for Remus by Esau Engineering. See NOTICE for attribution.
// Walking engine infrastructure — used progressively as more blend paths are wired up.
#![allow(dead_code)]
//! Face trimming along contact curves.
//!
//! After computing a fillet or chamfer blend surface, the original adjacent
//! faces must be trimmed along the contact curves — the lines where the blend
//! surface meets the original geometry. This module splits planar faces along
//! straight contact lines, creating new edges, vertices, and wires for the
//! trimmed result.

use remus_math::compact_sort::CompactSort;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire, WireId};

use crate::BlendError;
use crate::body_edit::BodyEdit;

/// Which side of the contact curve to keep.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TrimSide {
    /// Keep the left side of the contact curve (relative to its direction).
    Left,
    /// Keep the right side of the contact curve (relative to its direction).
    Right,
}

/// How to choose the kept side of the contact curve.
///
/// `Side` is interpreted against the trimmer's internal hit order, which
/// follows the face's wire traversal; callers outside the trimmer cannot
/// predict that frame, so `AwayFrom` names a 3D point (typically a spine
/// point on the edge being blended) and the trimmer keeps the chain on the
/// opposite side, resolved in its own frame.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum TrimKeep {
    /// Keep an explicit side in the trimmer's own frame.
    Side(TrimSide),
    /// Keep the side of the contact curve away from this point.
    AwayFrom(Point3),
}

/// Result of trimming a face along a contact curve.
#[derive(Debug, Clone)]
pub struct TrimResult {
    /// The newly created trimmed face (or the original if untrimmed).
    pub trimmed_face: FaceId,
    /// New edges created during trimming (sub-edges from splits).
    pub new_edges: Vec<EdgeId>,
    /// New vertices created at contact curve / boundary intersections.
    pub new_vertices: Vec<VertexId>,
    /// The edge running along the contact curve between the two boundary
    /// intersection points. `None` when the face was returned untrimmed
    /// (e.g. non-planar surfaces).
    pub contact_edge: Option<EdgeId>,
}

/// Default vertex tolerance used when creating intersection vertices.
const VERTEX_TOL: f64 = 1e-7;

/// Tolerance for the 2D segment intersection parameter test.
const PARAM_TOL: f64 = 1e-10;

/// A point where the contact line crosses a face boundary edge.
struct BoundaryHit {
    /// Index into the wire's oriented-edge list.
    edge_idx: usize,
    /// Parameter along the oriented edge (0..1).
    t: f64,
    /// 3D intersection point.
    point_3d: Point3,
    /// Parameter on the contact curve at this boundary.
    contact_parameter: f64,
    /// Certified distance from the contact endpoint to the boundary carrier.
    tolerance: f64,
}

/// Trim a face along a contact curve, keeping the side away from the fillet.
///
/// For planar faces with straight contact lines (the plane-plane fillet case),
/// this finds where the contact line intersects the face boundary, splits
/// those boundary edges, and builds a new wire loop for the trimmed face.
///
/// Non-planar faces are returned untrimmed: the original face ID is placed in
/// `trimmed_face` and no new topology is created.
///
/// # Errors
///
/// Returns [`BlendError::TrimmingFailure`] if the contact curve does not
/// produce exactly two boundary intersections, or if topology lookups fail.
/// Returns [`BlendError::Topology`] on arena errors.
///
/// `avoid_edges` lists the blended (spine) edges: the material adjacent to
/// them is consumed by the blend surface, so whenever exactly one boundary
/// chain contains such an edge, the OTHER chain is kept regardless of
/// `keep_side`. The `keep_side` heuristic (normal · (center − contact)) is
/// constant per face orientation and cannot encode the in-plane side; it
/// remains only as a fallback when neither chain contains a spine edge.
///
/// Boundary edges are split through `edit`, so a neighbour face the input
/// body shares is copied rather than edited.
#[allow(clippy::too_many_lines)]
pub fn trim_face(
    topo: &mut Topology,
    face_id: FaceId,
    contact_3d: &[Point3],
    contact_uv: &[(f64, f64)],
    keep: TrimKeep,
    avoid_edges: &[EdgeId],
    edit: &mut BodyEdit<'_>,
) -> Result<TrimResult, BlendError> {
    let face = topo.face(face_id)?;
    if !face.surface().is_planar() {
        log::warn!(
            "trim_face: non-planar surface ({}) on face {face_id:?} — returning untrimmed",
            face.surface().type_tag(),
        );
        return Ok(TrimResult {
            trimmed_face: face_id,
            new_edges: Vec::new(),
            new_vertices: Vec::new(),
            contact_edge: None,
        });
    }

    let surface = face.surface().clone();
    let reversed = face.is_reversed();
    let outer_wire_id = face.outer_wire();
    let inner_wire_ids: Vec<WireId> = face.inner_wires().to_vec();

    let outer_wire = topo.wire(outer_wire_id)?;
    let oriented_edges: Vec<OrientedEdge> = outer_wire.edges().to_vec();

    if contact_uv.len() < 2 {
        return Err(BlendError::TrimmingFailure { face: face_id });
    }

    let uv_start = contact_uv[0];
    let uv_end = contact_uv[contact_uv.len() - 1];

    // For each oriented edge, record (oriented_edge, start_point, end_point)
    // where "start" / "end" follow the orientation.
    let mut edge_data: Vec<(OrientedEdge, Point3, Point3)> =
        Vec::with_capacity(oriented_edges.len());
    for &oe in &oriented_edges {
        let edge = topo.edge(oe.edge())?;
        let start_vid = oe.oriented_start(edge);
        let end_vid = oe.oriented_end(edge);
        let start_pt = topo.vertex(start_vid)?.point();
        let end_pt = topo.vertex(end_vid)?.point();
        edge_data.push((oe, start_pt, end_pt));
    }

    // For a planar face we use a local 2D coordinate system derived from
    // the first two edge directions.
    let (origin, u_axis, v_axis) = plane_local_frame(&surface, &edge_data, face_id)?;

    let project = |pt: Point3| -> (f64, f64) {
        let d = pt - origin;
        (u_axis.dot(d), v_axis.dot(d))
    };

    // Convert contact line endpoints from the caller-provided UV to our
    // local frame. If the caller's UV already matches the plane's local
    // frame we use them directly; otherwise we re-project the 3D points.
    let (line_a, line_b) = if contact_3d.len() >= 2 {
        (
            project(contact_3d[0]),
            project(contact_3d[contact_3d.len() - 1]),
        )
    } else {
        (uv_start, uv_end)
    };

    let mut hits: Vec<BoundaryHit> = Vec::new();

    for (idx, &(_, start_pt, end_pt)) in edge_data.iter().enumerate() {
        let a1 = project(start_pt);
        let a2 = project(end_pt);

        if let Some(t) = line_segment_intersect_2d(a1, a2, line_a, line_b) {
            let pt = Point3::new(
                start_pt.x() + (end_pt.x() - start_pt.x()) * t,
                start_pt.y() + (end_pt.y() - start_pt.y()) * t,
                start_pt.z() + (end_pt.z() - start_pt.z()) * t,
            );
            hits.push(BoundaryHit {
                edge_idx: idx,
                t,
                point_3d: pt,
                contact_parameter: 0.0,
                tolerance: VERTEX_TOL,
            });
        }
    }

    // We expect exactly 2 hits for a convex planar face.
    if hits.len() != 2 {
        return Err(BlendError::TrimmingFailure { face: face_id });
    }

    // Order hits so that hit_a comes first in wire traversal order.
    // They are already ordered by edge_idx from the iteration above,
    // but if both hits are on the same edge we order by parameter.
    if hits[0].edge_idx > hits[1].edge_idx
        || (hits[0].edge_idx == hits[1].edge_idx && hits[0].t > hits[1].t)
    {
        hits.swap(0, 1);
    }

    let hit_a = &hits[0];
    let hit_b = &hits[1];

    // Both hits on one edge would need an intermediate va→vb sub-edge along
    // the original curve; v1 only handles hits on different edges. The
    // EdgeId comparison also rejects two hits on distinct wire positions of
    // a repeated (seam-style) edge: the second split_edge_at would re-split
    // the original edge that the first propagate_split already rewrote out
    // of every wire, leaving the second sub-edge pair orphaned. Bail before
    // the splits so no wires are mutated on the failure path.
    if hit_a.edge_idx == hit_b.edge_idx
        || edge_data[hit_a.edge_idx].0.edge() == edge_data[hit_b.edge_idx].0.edge()
    {
        return Err(BlendError::TrimmingFailure { face: face_id });
    }

    let va_id = edit.find_or_add_vertex(topo, hit_a.point_3d, VERTEX_TOL);
    let vb_id = edit.find_or_add_vertex(topo, hit_b.point_3d, VERTEX_TOL);

    // Each hit splits one oriented edge into two sub-edges:
    //   original: oriented from S→E
    //   sub-edge 1: S → V_hit  (forward w.r.t. original orientation)
    //   sub-edge 2: V_hit → E
    let (sub_a1, sub_a2) = split_edge_at(
        topo,
        edit,
        Some(face_id),
        &edge_data[hit_a.edge_idx].0,
        va_id,
    )?;
    let (sub_b1, sub_b2) = split_edge_at(
        topo,
        edit,
        Some(face_id),
        &edge_data[hit_b.edge_idx].0,
        vb_id,
    )?;

    // The contact edge connects the two intersection vertices.
    // Its direction determines which side is "left" vs "right".
    let contact_edge_id = topo.add_edge(Edge::new(va_id, vb_id, EdgeCurve::Line));

    // The contact line divides the boundary edges into two chains:
    //   Chain 1: edges from hit_a to hit_b (in wire order)
    //   Chain 2: edges from hit_b to hit_a (wrapping around)
    // "Left" = chain 1 side, "Right" = chain 2 side (relative to
    // the contact direction va→vb and the face normal).

    let n_edges = edge_data.len();

    let mut chain1: Vec<OrientedEdge> = Vec::new();
    let mut chain2: Vec<OrientedEdge> = Vec::new();

    chain1.push(sub_a2);
    for i in (hit_a.edge_idx + 1)..hit_b.edge_idx {
        chain1.push(oriented_edges[i]);
    }
    chain1.push(sub_b1);

    chain2.push(sub_b2);
    for i in (hit_b.edge_idx + 1)..n_edges {
        chain2.push(oriented_edges[i]);
    }
    for i in 0..hit_a.edge_idx {
        chain2.push(oriented_edges[i]);
    }
    chain2.push(sub_a1);

    // Use the face plane normal and contact direction to determine left/right.
    let face_normal = match &surface {
        FaceSurface::Plane { normal, .. } => {
            if reversed {
                -*normal
            } else {
                *normal
            }
        }
        FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_)
        | FaceSurface::Nurbs(_) => return Err(BlendError::TrimmingFailure { face: face_id }),
    };

    let contact_dir = hit_b.point_3d - hit_a.point_3d;

    // Take a sample point from chain 1 to determine which side it is on.
    let sample_pt = edge_data
        .get(if hit_a.edge_idx + 1 < hit_b.edge_idx {
            hit_a.edge_idx + 1
        } else {
            hit_a.edge_idx
        })
        .map(|(_, s, _)| *s)
        .ok_or(BlendError::TrimmingFailure { face: face_id })?;

    let to_sample = sample_pt - hit_a.point_3d;
    let cross = contact_dir.cross(to_sample);
    let chain1_is_left = face_normal.dot(cross) > 0.0;

    let keep_side = match keep {
        TrimKeep::Side(side) => side,
        TrimKeep::AwayFrom(p) => {
            let p_is_left = face_normal.dot(contact_dir.cross(p - hit_a.point_3d)) > 0.0;
            if p_is_left {
                TrimSide::Right
            } else {
                TrimSide::Left
            }
        }
    };

    // chain1 runs va→…→vb, so the contact edge (va→vb) closes it REVERSED;
    // chain2 runs vb→…→va and closes with the contact edge forward.
    //
    // When exactly one chain contains a blended (spine) edge, keep the other
    // chain: the blend surface replaces the strip between the spine edge and
    // the contact curve, so the spine edge can never survive in the trimmed
    // face. This is exact; the keep_side fallback below is a heuristic.
    let in_chain = |chain: &[OrientedEdge]| chain.iter().any(|oe| avoid_edges.contains(&oe.edge()));
    let avoid1 = in_chain(&chain1);
    let avoid2 = in_chain(&chain2);
    let (kept_chain, contact_forward) = if avoid1 == avoid2 {
        match keep_side {
            TrimSide::Left => {
                if chain1_is_left {
                    (chain1, false)
                } else {
                    (chain2, true)
                }
            }
            TrimSide::Right => {
                if chain1_is_left {
                    (chain2, true)
                } else {
                    (chain1, false)
                }
            }
        }
    } else if avoid1 {
        (chain2, true)
    } else {
        (chain1, false)
    };

    let mut loop_edges = kept_chain;
    loop_edges.push(OrientedEdge::new(contact_edge_id, contact_forward));

    let trimmed_wire = Wire::new(loop_edges.clone(), true)
        .map_err(|_| BlendError::TrimmingFailure { face: face_id })?;
    let trimmed_wire_id = topo.add_wire(trimmed_wire);

    // Carry over the holes that fall on the side we kept. Handing the new
    // face an empty inner-wire list silently filled every hole in: trimming a
    // face that a bore passes through dropped the bore's boundary, so its
    // cylindrical wall lost one of its two faces, the shell opened, and the
    // volume grew by the bore. Holes on the discarded side are gone with it.
    let kept_inner: Vec<WireId> = {
        // Signed side of the contact line, in the face's local 2D frame.
        let side_of = |p: Point3| -> f64 {
            let (px, py) = project(p);
            (line_b.0 - line_a.0) * (py - line_a.1) - (line_b.1 - line_a.1) * (px - line_a.0)
        };

        // Which side survived? Read it off a kept-boundary vertex that sits
        // clearly off the contact line.
        let mut kept_sign = 0.0_f64;
        'sign: for oe in &loop_edges {
            if oe.edge() == contact_edge_id {
                continue;
            }
            let edge = topo.edge(oe.edge())?;
            for vid in [edge.start(), edge.end()] {
                let s = side_of(topo.vertex(vid)?.point());
                if s.abs() > PARAM_TOL {
                    kept_sign = s;
                    break 'sign;
                }
            }
        }

        let mut kept = Vec::new();
        for &wid in &inner_wire_ids {
            if kept_sign == 0.0 {
                // Undecidable (degenerate kept chain) — keeping the hole is
                // the conservative choice; dropping it opens the shell.
                kept.push(wid);
                continue;
            }
            let wire = topo.wire(wid)?;
            let mut sum = 0.0_f64;
            let mut count = 0_u32;
            for oe in wire.edges() {
                let edge = topo.edge(oe.edge())?;
                for vid in [edge.start(), edge.end()] {
                    sum += side_of(topo.vertex(vid)?.point());
                    count += 1;
                }
            }
            if count > 0 && sum / f64::from(count) * kept_sign > 0.0 {
                kept.push(wid);
            }
        }
        kept
    };

    let mut trimmed_face = Face::new(trimmed_wire_id, kept_inner, surface);
    if reversed {
        trimmed_face.set_reversed(true);
    }
    let trimmed_face_id = topo.add_face(trimmed_face);

    let new_edges = vec![sub_a1.edge(), sub_a2.edge(), sub_b1.edge(), sub_b2.edge()];

    Ok(TrimResult {
        trimmed_face: trimmed_face_id,
        new_edges,
        new_vertices: vec![va_id, vb_id],
        contact_edge: Some(contact_edge_id),
    })
}

/// Split an oriented boundary edge at a new vertex, producing two sub-edges.
///
/// `trimmed` is the face being trimmed along the split, if any: its trimmed
/// copy replaces it, so the split leaves it alone.
///
/// Returns `(before, after)` as [`OrientedEdge`] values following the same
/// traversal direction as the input.
fn split_edge_at(
    topo: &mut Topology,
    edit: &mut BodyEdit<'_>,
    trimmed: Option<FaceId>,
    oe: &OrientedEdge,
    split_vertex: VertexId,
) -> Result<(OrientedEdge, OrientedEdge), BlendError> {
    split_edge_at_with_parameter(topo, edit, trimmed, oe, split_vertex, None)
}

fn split_edge_at_with_parameter(
    topo: &mut Topology,
    edit: &mut BodyEdit<'_>,
    trimmed: Option<FaceId>,
    oe: &OrientedEdge,
    split_vertex: VertexId,
    parameter: Option<f64>,
) -> Result<(OrientedEdge, OrientedEdge), BlendError> {
    let edge = topo.edge(oe.edge())?;
    let start_vid = oe.oriented_start(edge);
    let end_vid = oe.oriented_end(edge);
    let curve = edge.curve().clone();
    let source_start = topo.vertex(edge.start())?;
    let source_end = topo.vertex(edge.end())?;
    let split = topo.vertex(split_vertex)?;
    for (label, tolerance) in [
        ("start vertex", source_start.tolerance()),
        ("end vertex", source_end.tolerance()),
        ("split vertex", split.tolerance()),
    ] {
        if !tolerance.is_finite() || tolerance.is_sign_negative() {
            return Err(invalid_split(format!(
                "edge {:?} has invalid {label} tolerance {tolerance}",
                oe.edge()
            )));
        }
    }
    if let Some(tolerance) = edge.tolerance()
        && (!tolerance.is_finite() || tolerance.is_sign_negative())
    {
        return Err(invalid_split(format!(
            "edge {:?} has invalid explicit tolerance {tolerance}",
            oe.edge()
        )));
    }
    let effective_tolerance = edge.effective_tolerance(
        source_start
            .tolerance()
            .max(source_end.tolerance())
            .max(split.tolerance()),
    );
    let (source_t0, source_t1) = edge
        .strict_domain()
        .map_err(|error| invalid_split(format!("edge {:?}: {error}", oe.edge())))?;
    let source_start_point = source_start.point();
    let source_end_point = source_end.point();
    for (label, parameter, expected) in [
        ("start", source_t0, source_start_point),
        ("end", source_t1, source_end_point),
    ] {
        let residual =
            (curve.evaluate_with_endpoints(parameter, source_start_point, source_end_point)
                - expected)
                .length();
        if !residual.is_finite() || residual > effective_tolerance {
            return Err(invalid_split(format!(
                "edge {:?} {label} parameter misses its vertex by {residual} (tolerance {effective_tolerance})",
                oe.edge()
            )));
        }
    }

    // Lines are endpoint-local and carry no parameter authority. Preserve the
    // established endpoint/near-endpoint split behavior exactly; the strict
    // projected-interior certification below is only needed for stored curved
    // domains, where choosing the wrong parameter changes the kept arc.
    if matches!(curve, EdgeCurve::Line) {
        let e1_id = topo.add_edge(Edge::new(start_vid, split_vertex, EdgeCurve::Line));
        let e2_id = topo.add_edge(Edge::new(split_vertex, end_vid, EdgeCurve::Line));
        propagate_split(
            topo,
            edit,
            trimmed,
            oe.edge(),
            oe.is_forward(),
            e1_id,
            e2_id,
        )?;
        return Ok((
            OrientedEdge::new(e1_id, true),
            OrientedEdge::new(e2_id, true),
        ));
    }
    let (oriented_t0, oriented_t1) = if oe.is_forward() {
        (source_t0, source_t1)
    } else {
        (source_t1, source_t0)
    };
    let split_parameter = if let Some(parameter) = parameter {
        validate_split_parameter(
            &curve,
            oriented_t0,
            oriented_t1,
            topo.vertex(start_vid)?.point(),
            topo.vertex(end_vid)?.point(),
            split.point(),
            effective_tolerance,
            parameter,
        )?
    } else {
        split_parameter_on_curve(
            &curve,
            oriented_t0,
            oriented_t1,
            topo.vertex(start_vid)?.point(),
            topo.vertex(end_vid)?.point(),
            split.point(),
            effective_tolerance,
        )?
    };

    // The sub-edges run the SOURCE edge's way, `edge.start() → V → edge.end()`
    // over `[t0, ts]` and `[ts, t1]`, whichever way this face traverses it. A
    // reversed use then reads them reversed. Building them in traversal order
    // instead stored a decreasing interval on each, and the faces bounded by
    // such an arc did not mesh as the arc: a fillet's end cap trimmed against
    // a reversed rim arc meshed hundreds of times its own area, and the body
    // measured thousands of cubic units short.
    let mut e1 = Edge::with_tolerance(
        edge.start(),
        split_vertex,
        curve.clone(),
        Some(effective_tolerance),
    );
    let mut e2 = Edge::with_tolerance(split_vertex, edge.end(), curve, Some(effective_tolerance));
    e1.set_trim(Some((source_t0, split_parameter)));
    e2.set_trim(Some((split_parameter, source_t1)));
    e1.strict_domain()
        .map_err(|error| invalid_split(error.to_string()))?;
    e2.strict_domain()
        .map_err(|error| invalid_split(error.to_string()))?;

    let e1_id = topo.add_edge(e1);
    let e2_id = topo.add_edge(e2);

    propagate_split(topo, edit, trimmed, oe.edge(), true, e1_id, e2_id)?;

    // In traversal order: `S → V` then `V → E`.
    Ok(if oe.is_forward() {
        (
            OrientedEdge::new(e1_id, true),
            OrientedEdge::new(e2_id, true),
        )
    } else {
        (
            OrientedEdge::new(e2_id, false),
            OrientedEdge::new(e1_id, false),
        )
    })
}

fn invalid_split(reason: String) -> BlendError {
    BlendError::InvalidInput { reason }
}

#[allow(clippy::too_many_arguments)]
fn split_parameter_on_curve(
    curve: &EdgeCurve,
    t0: f64,
    t1: f64,
    start: Point3,
    end: Point3,
    split: Point3,
    tolerance: f64,
) -> Result<f64, BlendError> {
    let parameter = match curve {
        EdgeCurve::Line => {
            let chord = end - start;
            let length_squared = chord.dot(chord);
            if !length_squared.is_finite() || length_squared <= 0.0 {
                return Err(invalid_split("cannot split a degenerate line edge".into()));
            }
            let fraction = (split - start).dot(chord) / length_squared;
            let residual = (start + chord * fraction - split).length();
            if !residual.is_finite() || residual > tolerance {
                return Err(invalid_split(format!(
                    "line split vertex misses the segment by {residual} (tolerance {tolerance})"
                )));
            }
            t0 + (t1 - t0) * fraction
        }
        EdgeCurve::Circle(circle) => periodic_split_parameter(circle.project(split), t0, t1)?,
        EdgeCurve::Ellipse(ellipse) => periodic_split_parameter(ellipse.project(split), t0, t1)?,
        EdgeCurve::Hyperbola(hyperbola) => hyperbola.project(split),
        EdgeCurve::Parabola(parabola) => parabola.project(split),
        EdgeCurve::NurbsCurve(nurbs) => {
            let projection = remus_math::nurbs::projection::project_point_to_curve(
                nurbs,
                split,
                tolerance.max(1e-12),
            )
            .map_err(|error| invalid_split(format!("NURBS split projection failed: {error}")))?;
            if !projection.distance.is_finite() || projection.distance > tolerance {
                return Err(invalid_split(format!(
                    "NURBS split vertex misses the curve by {} (tolerance {tolerance})",
                    projection.distance
                )));
            }
            projection.parameter
        }
    };

    validate_split_parameter(curve, t0, t1, start, end, split, tolerance, parameter)
}

#[allow(clippy::too_many_arguments)]
fn validate_split_parameter(
    curve: &EdgeCurve,
    t0: f64,
    t1: f64,
    start: Point3,
    end: Point3,
    split: Point3,
    tolerance: f64,
    parameter: f64,
) -> Result<f64, BlendError> {
    let scale = t0.abs().max(t1.abs()).max(1.0);
    let parameter_epsilon = 32.0 * f64::EPSILON * scale;
    let inside = if t0 < t1 {
        parameter > t0 + parameter_epsilon && parameter < t1 - parameter_epsilon
    } else {
        parameter < t0 - parameter_epsilon && parameter > t1 + parameter_epsilon
    };
    if !parameter.is_finite() || !inside {
        return Err(invalid_split(format!(
            "split parameter {parameter} is not strictly inside [{t0}, {t1}]"
        )));
    }

    let residual = (curve.evaluate_with_endpoints(parameter, start, end) - split).length();
    if !residual.is_finite() || residual > tolerance {
        return Err(invalid_split(format!(
            "split parameter misses its vertex by {residual} (tolerance {tolerance})"
        )));
    }
    Ok(parameter)
}

fn periodic_split_parameter(projected: f64, t0: f64, t1: f64) -> Result<f64, BlendError> {
    let low = t0.min(t1);
    let high = t0.max(t1);
    let mut matches = Vec::new();
    for turn in -2..=2 {
        let candidate = projected + f64::from(turn) * std::f64::consts::TAU;
        if candidate > low && candidate < high {
            matches.push(candidate);
        }
    }
    if matches.len() == 1 {
        Ok(matches[0])
    } else {
        Err(invalid_split(format!(
            "periodic split projection is ambiguous in [{t0}, {t1}]"
        )))
    }
}

/// Rewrite every boundary of the body under construction that references
/// the split edge to use its two sub-edges.
///
/// A boundary edge crossed by a contact curve is usually shared with a
/// neighbor face that is not itself trimmed (a cap or rim face). Rebuilding
/// only the trimmed face's wire would leave that neighbor referencing the
/// old unsplit edge: the kept sub-edge and the stale edge each end up used
/// by a single face, opening the shell along the shared span.
///
/// The rewrite goes through `edit`: a neighbor the input body still uses is
/// copied, and the copy takes its place in the result. `trimmed`, the face
/// being split, if any, is left alone because its trimmed copy replaces it.
///
/// `split_forward` is the traversal direction the sub-edges were built in:
/// `e1` runs oriented-start→vertex and `e2` vertex→oriented-end for an
/// occurrence with that orientation; an opposite occurrence traverses
/// `e2` then `e1`, both reversed.
fn propagate_split(
    topo: &mut Topology,
    edit: &mut BodyEdit<'_>,
    trimmed: Option<FaceId>,
    old_edge: EdgeId,
    split_forward: bool,
    e1: EdgeId,
    e2: EdgeId,
) -> Result<(), BlendError> {
    let rewritten = edit.rewrite_wires(topo, trimmed, |_, wire| {
        if !wire.edges().iter().any(|oe| oe.edge() == old_edge) {
            return Ok(None);
        }
        let mut new_edges: Vec<OrientedEdge> = Vec::with_capacity(wire.edges().len() + 1);
        for oe in wire.edges() {
            if oe.edge() == old_edge {
                if oe.is_forward() == split_forward {
                    new_edges.push(OrientedEdge::new(e1, true));
                    new_edges.push(OrientedEdge::new(e2, true));
                } else {
                    new_edges.push(OrientedEdge::new(e2, false));
                    new_edges.push(OrientedEdge::new(e1, false));
                }
            } else {
                new_edges.push(*oe);
            }
        }
        Ok(Some(Wire::new(new_edges, wire.is_closed())?))
    })?;
    // Drop registry pcurves keyed by the now-unreferenced edge so per-face
    // enumeration (pcurves_for_face) cannot pick up a stale full-span entry.
    // The sub-edges deliberately get none: downstream consumers regenerate
    // lazily (boolean assembly) or fall back to direct surface projection
    // (tessellation), matching every other edge the blend engine creates.
    let stale_uses: Vec<(FaceId, bool)> = topo
        .pcurves_for_edge(old_edge)
        .into_iter()
        .filter(|(fid, _, _)| rewritten.contains(fid))
        .map(|(fid, forward, _)| (fid, forward))
        .collect();
    for (fid, forward) in stale_uses {
        topo.remove_pcurve_oriented(old_edge, fid, forward)?;
    }
    Ok(())
}

/// Compute a local 2D coordinate frame for a planar face.
///
/// Returns `(origin, u_axis, v_axis)` where `origin` is the first vertex
/// position and `u_axis`, `v_axis` span the plane.
fn plane_local_frame(
    surface: &FaceSurface,
    edge_data: &[(OrientedEdge, Point3, Point3)],
    face_id: FaceId,
) -> Result<(Point3, remus_math::vec::Vec3, remus_math::vec::Vec3), BlendError> {
    use remus_math::vec::Vec3;

    let normal = match surface {
        FaceSurface::Plane { normal, .. } => *normal,
        FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_)
        | FaceSurface::Nurbs(_) => return Err(BlendError::TrimmingFailure { face: face_id }),
    };

    let origin = edge_data
        .first()
        .map(|(_, pt, _)| *pt)
        .ok_or(BlendError::TrimmingFailure { face: face_id })?;

    // U-axis: direction along first edge.
    let first_dir = edge_data[0].2 - edge_data[0].1;
    let u_axis = first_dir.normalize().unwrap_or(Vec3::new(1.0, 0.0, 0.0));

    // V-axis: normal × u to complete a right-handed frame.
    let v_axis = normal
        .cross(u_axis)
        .normalize()
        .unwrap_or(Vec3::new(0.0, 1.0, 0.0));

    Ok((origin, u_axis, v_axis))
}

/// Test if two 2D line segments intersect (both constrained to `[0,1]`).
///
/// Used only in tests; production code uses [`line_segment_intersect_2d`].
#[cfg(test)]
fn segment_intersect_2d(
    a1: (f64, f64),
    a2: (f64, f64),
    b1: (f64, f64),
    b2: (f64, f64),
) -> Option<f64> {
    let dx_a = a2.0 - a1.0;
    let dy_a = a2.1 - a1.1;
    let dx_b = b2.0 - b1.0;
    let dy_b = b2.1 - b1.1;

    let denom = dx_a * dy_b - dy_a * dx_b;

    // Parallel or degenerate segments.
    if denom.abs() < PARAM_TOL {
        return None;
    }

    let dx_ab = b1.0 - a1.0;
    let dy_ab = b1.1 - a1.1;

    let t = (dx_ab * dy_b - dy_ab * dx_b) / denom;
    let u = (dx_ab * dy_a - dy_ab * dx_a) / denom;

    // Both parameters must be in [0, 1] for a proper crossing.
    // Use a small tolerance to catch intersections at edge endpoints.
    let valid_range = -PARAM_TOL..=(1.0 + PARAM_TOL);
    if valid_range.contains(&t) && valid_range.contains(&u) {
        Some(t.clamp(0.0, 1.0))
    } else {
        None
    }
}

/// Intersect an infinite line through `(b1→b2)` with segment `(a1→a2)`.
///
/// The segment parameter `t` on `a` is constrained to `[0, 1]`, but the
/// line parameter `u` on `b` is unconstrained. This is needed for contact
/// line trimming where the contact line extends beyond the face boundary.
///
/// The parallel gate is scale-aware: the denominator is the signed area of
/// the direction parallelogram, so an absolute epsilon misreads a short
/// boundary edge crossing a nearly-parallel contact (a near-tangent ridge
/// fillet, whose contact runs ~1e-2 rad off the wall) as parallel and the
/// trim finds zero hits. Scaling by the direction magnitudes measures the
/// sine of the crossing angle instead. Returns `Some(t)` on segment `a` if
/// the crossing exists.
fn line_segment_intersect_2d(
    a1: (f64, f64),
    a2: (f64, f64),
    b1: (f64, f64),
    b2: (f64, f64),
) -> Option<f64> {
    let dx_a = a2.0 - a1.0;
    let dy_a = a2.1 - a1.1;
    let dx_b = b2.0 - b1.0;
    let dy_b = b2.1 - b1.1;

    let denom = dx_a * dy_b - dy_a * dx_b;
    let scale = (dx_a * dx_a + dy_a * dy_a).sqrt() * (dx_b * dx_b + dy_b * dy_b).sqrt();
    // Parallel or degenerate: the sine of the crossing angle is below the
    // parameter tolerance, or either direction has no length at all.
    if denom.abs() <= PARAM_TOL * scale {
        return None;
    }

    let dx_ab = b1.0 - a1.0;
    let dy_ab = b1.1 - a1.1;

    let t = (dx_ab * dy_b - dy_ab * dx_b) / denom;
    // u is unconstrained — the contact line extends infinitely.

    // Only constrain t (the segment parameter).
    let valid_range = -PARAM_TOL..=(1.0 + PARAM_TOL);
    if valid_range.contains(&t) {
        Some(t.clamp(0.0, 1.0))
    } else {
        None
    }
}

// ===========================================================================
// General trimmer (planar + non-planar)
// ===========================================================================

/// Closest point on an oriented edge to `target`, returned as a normalized
/// traversal parameter, the curve point, and the residual distance.
pub fn closest_on_oriented_edge(
    topo: &Topology,
    oriented: OrientedEdge,
    target: Point3,
) -> Result<(f64, Point3, f64), BlendError> {
    const SAMPLES: u32 = 128;

    let edge = topo.edge(oriented.edge())?;
    let start = topo.vertex(edge.start())?.point();
    let end = topo.vertex(edge.end())?.point();
    if matches!(edge.curve(), EdgeCurve::Line) {
        let (a, b) = if oriented.is_forward() {
            (start, end)
        } else {
            (end, start)
        };
        let direction = b - a;
        let denominator = direction.dot(direction);
        let fraction = if denominator > f64::EPSILON {
            (target - a).dot(direction) / denominator
        } else {
            0.0
        }
        .clamp(0.0, 1.0);
        let point = a + direction * fraction;
        return Ok((fraction, point, (point - target).length()));
    }

    let (source_t0, source_t1) = edge.strict_domain().map_err(crate::edge_domain_input)?;
    let (t0, t1) = if oriented.is_forward() {
        (source_t0, source_t1)
    } else {
        (source_t1, source_t0)
    };
    let evaluate = |fraction: f64| {
        let parameter = (t1 - t0).mul_add(fraction, t0);
        edge.curve().evaluate_with_endpoints(parameter, start, end)
    };
    if let EdgeCurve::Circle(circle) = edge.curve() {
        // The radial foot is exact for a circle. A fixed ternary search
        // otherwise leaves a scale-dependent residual even for a point
        // constructed on this very curve, making valid trim roots disappear.
        let projected = circle.project(target);
        let period = std::f64::consts::TAU;
        let base = projected + period * ((f64::midpoint(t0, t1) - projected) / period).round();
        let mut best = (0.0, evaluate(0.0), (evaluate(0.0) - target).length());
        for fraction in std::iter::once(1.0).chain((-1..=1).filter_map(|turn| {
            let parameter = base + f64::from(turn) * period;
            let fraction = (parameter - t0) / (t1 - t0);
            (fraction.is_finite() && (0.0..=1.0).contains(&fraction)).then_some(fraction)
        })) {
            let point = evaluate(fraction);
            let distance = (point - target).length();
            if distance < best.2 {
                best = (fraction, point, distance);
            }
        }
        return Ok(best);
    }
    let mut best_index = 0_u32;
    let mut best_point = evaluate(0.0);
    let mut best_distance = (best_point - target).length();
    for index in 1..=SAMPLES {
        let fraction = f64::from(index) / f64::from(SAMPLES);
        let point = evaluate(fraction);
        let distance = (point - target).length();
        if distance < best_distance {
            best_index = index;
            best_point = point;
            best_distance = distance;
        }
    }
    let mut low = f64::from(best_index.saturating_sub(1)) / f64::from(SAMPLES);
    let mut high = f64::from((best_index + 1).min(SAMPLES)) / f64::from(SAMPLES);
    for _ in 0..32 {
        let left = (2.0 * low + high) / 3.0;
        let right = (low + 2.0 * high) / 3.0;
        if (evaluate(left) - target).length() <= (evaluate(right) - target).length() {
            high = right;
        } else {
            low = left;
        }
    }
    let fraction = f64::midpoint(low, high);
    let point = evaluate(fraction);
    let distance = (point - target).length();
    if distance < best_distance {
        Ok((fraction, point, distance))
    } else {
        Ok((
            f64::from(best_index) / f64::from(SAMPLES),
            best_point,
            best_distance,
        ))
    }
}

/// Trim a face along a 3D contact curve, handling both planar and non-planar
/// surfaces.
///
/// For planar faces, delegates to [`trim_face`] using the plane's local frame
/// to compute UV coordinates. For non-planar surfaces, projects the contact
/// curve and boundary edges to the surface's UV space and performs 2D
/// intersection there.
///
/// Falls back to returning the face untrimmed if UV projection fails.
///
/// # Errors
///
/// Returns [`BlendError::TrimmingFailure`] on topology or intersection errors.
#[allow(clippy::too_many_lines)]
pub fn trim_face_general(
    topo: &mut Topology,
    face_id: FaceId,
    contact: &NurbsCurve,
    keep: TrimKeep,
    avoid_edges: &[EdgeId],
    edit: &mut BodyEdit<'_>,
) -> Result<TrimResult, BlendError> {
    let (contact_t0, contact_t1) = contact.domain();
    let contact_3d = [contact.evaluate(contact_t0), contact.evaluate(contact_t1)];

    let face = topo.face(face_id)?;
    let surface = face.surface().clone();

    // Only straight contacts may use the endpoint-line trimmer. A curved
    // planar contact must retain its complete carrier, just like a contact
    // on a curved support, or the cap closes along a different chord.
    let chord = contact_3d[1] - contact_3d[0];
    let chord_length = chord.length();
    let straight = chord_length > 0.0
        && contact.control_points().iter().all(|p| {
            ((*p - contact_3d[0]).cross(chord)).length()
                <= remus_math::tolerance::Tolerance::new().linear * chord_length
        });
    if let FaceSurface::Plane { normal, d } = &surface
        && straight
    {
        let arbitrary = if normal.x().abs() < 0.9 {
            remus_math::vec::Vec3::new(1.0, 0.0, 0.0)
        } else {
            remus_math::vec::Vec3::new(0.0, 1.0, 0.0)
        };
        let u_axis = normal.cross(arbitrary);
        let u_len = u_axis.length();
        if u_len < 1e-12 {
            return Ok(untrimmed_result(face_id));
        }
        let u_axis = u_axis * (1.0 / u_len);
        let v_axis = normal.cross(u_axis);

        // Origin: any point on the plane
        let origin = *normal * *d;

        let contact_uv: Vec<(f64, f64)> = contact_3d
            .iter()
            .map(|p| {
                let rel = remus_math::vec::Vec3::new(
                    p.x() - origin.x(),
                    p.y() - origin.y(),
                    p.z() - origin.z(),
                );
                (rel.dot(u_axis), rel.dot(v_axis))
            })
            .collect();

        return trim_face(
            topo,
            face_id,
            &contact_3d,
            &contact_uv,
            keep,
            avoid_edges,
            edit,
        );
    }

    // Non-planar path: a walking contact is bounded by the same end faces as
    // its spine, so its two endpoints must lie on two boundary carriers. Find
    // those carriers against their actual 3D curves; projecting only boundary
    // vertices to UV linearized circles/NURBS edges and missed valid contacts.
    let face = topo.face(face_id)?;
    let reversed = face.is_reversed();
    let outer_wire_id = face.outer_wire();
    let outer_wire = topo.wire(outer_wire_id)?;
    let oriented_edges: Vec<OrientedEdge> = outer_wire.edges().to_vec();

    let candidates = |target: Point3, parameter: f64| -> Result<Vec<BoundaryHit>, BlendError> {
        let mut hits = Vec::with_capacity(oriented_edges.len());
        for (edge_idx, oriented) in oriented_edges.iter().copied().enumerate() {
            if avoid_edges.contains(&oriented.edge()) {
                continue;
            }
            let (t, _boundary_point, distance) = closest_on_oriented_edge(topo, oriented, target)?;
            hits.push(BoundaryHit {
                edge_idx,
                t,
                point_3d: target,
                contact_parameter: parameter,
                tolerance: distance.max(VERTEX_TOL),
            });
        }
        hits.compact_sort_by(|left, right| left.tolerance.total_cmp(&right.tolerance));
        Ok(hits)
    };
    let start_hits = candidates(contact_3d[0], contact_t0)?;
    let end_hits = candidates(contact_3d[1], contact_t1)?;
    let mut selected = None;
    for start in &start_hits {
        for end in &end_hits {
            if start.edge_idx == end.edge_idx
                || oriented_edges[start.edge_idx].edge() == oriented_edges[end.edge_idx].edge()
            {
                continue;
            }
            let score = start.tolerance + end.tolerance;
            if selected
                .as_ref()
                .is_none_or(|(_, _, best): &(&BoundaryHit, &BoundaryHit, f64)| score < *best)
            {
                selected = Some((start, end, score));
            }
        }
    }
    let Some((start, end, _)) = selected else {
        log::warn!(
            "curved trim {face_id:?}: contact endpoints do not reach distinct boundary edges"
        );
        return Err(BlendError::TrimmingFailure { face: face_id });
    };
    let scale = (contact_3d[1] - contact_3d[0]).length().max(1.0);
    let fit_tolerance = 50.0 * remus_math::tolerance::Tolerance::new().linear * scale;
    // One end reaches the boundary and the other stops inside the face: the
    // fillet ends where an end face crosses this one part-way along it.
    if (start.tolerance > fit_tolerance) != (end.tolerance > fit_tolerance) {
        let (anchored, open_point, open_parameter) = if start.tolerance <= fit_tolerance {
            (&start_hits, contact_3d[1], contact_t1)
        } else {
            (&end_hits, contact_3d[0], contact_t0)
        };
        // Candidates are sorted by residual, so the first is the best fit.
        if let Some(anchored) = anchored.first()
            && anchored.tolerance <= fit_tolerance
            && let Some(result) = trim_with_section_closure(
                topo,
                edit,
                face_id,
                &SectionClosure {
                    surface: &surface,
                    reversed,
                    oriented_edges: &oriented_edges,
                    contact,
                    anchored,
                    open_point,
                    open_parameter,
                    avoid_edges,
                },
            )?
        {
            return Ok(result);
        }
    }
    if start.tolerance > fit_tolerance || end.tolerance > fit_tolerance {
        log::warn!(
            "curved trim {face_id:?}: endpoint residuals {} and {} exceed {fit_tolerance}",
            start.tolerance,
            end.tolerance
        );
        return Err(BlendError::TrimmingFailure { face: face_id });
    }
    let mut hits = [
        BoundaryHit {
            edge_idx: start.edge_idx,
            t: start.t,
            point_3d: start.point_3d,
            contact_parameter: start.contact_parameter,
            tolerance: start.tolerance,
        },
        BoundaryHit {
            edge_idx: end.edge_idx,
            t: end.t,
            point_3d: end.point_3d,
            contact_parameter: end.contact_parameter,
            tolerance: end.tolerance,
        },
    ];

    // Sort hits by edge index (to process in wire order)
    hits.compact_sort_by_key(|h| (h.edge_idx, (h.t * 1e10) as i64));

    let hit_a = &hits[0];
    let hit_b = &hits[1];

    // Build the trimmed wire loop: walk the boundary, replacing split edges,
    // inserting the contact edge at the appropriate point.
    let idx_a = hit_a.edge_idx;
    let idx_b = hit_b.edge_idx;

    let oe_a = oriented_edges[idx_a];
    let oe_b = oriented_edges[idx_b];

    // Same wire position, or two positions of a repeated (seam-style) edge:
    // the second split would re-split the edge the first propagate_split
    // already rewrote out of every wire. Bail before any mutation.
    if idx_a == idx_b || oe_a.edge() == oe_b.edge() {
        log::warn!("curved trim {face_id:?}: both endpoints land on one boundary carrier");
        return Err(BlendError::TrimmingFailure { face: face_id });
    }

    let va = topo.add_vertex(Vertex::new(hit_a.point_3d, hit_a.tolerance));
    let vb = topo.add_vertex(Vertex::new(hit_b.point_3d, hit_b.tolerance));
    let (sub_a1, sub_a2) = split_edge_at(topo, edit, Some(face_id), &oe_a, va)?;
    let (sub_b1, sub_b2) = split_edge_at(topo, edit, Some(face_id), &oe_b, vb)?;
    let (ea_pre, ea_post) = (sub_a1.edge(), sub_a2.edge());
    let (eb_pre, eb_post) = (sub_b1.edge(), sub_b2.edge());

    // The boundary may reach the contact's far end first. The edge is stored
    // over an increasing interval either way, and read in the direction the
    // wire needs.
    let contact_from_a = hit_a.contact_parameter < hit_b.contact_parameter;
    let (contact_start, contact_end) = if contact_from_a {
        ((va, hit_a.contact_parameter), (vb, hit_b.contact_parameter))
    } else {
        ((vb, hit_b.contact_parameter), (va, hit_a.contact_parameter))
    };
    let contact_eid = crate::builder_utils::add_certified_curve_edge(
        topo,
        contact_start.0,
        contact_end.0,
        EdgeCurve::NurbsCurve(contact.clone()),
        (contact_start.1, contact_end.1),
    )?;

    // Build "left" side wire: edges from idx_a..idx_b + contact edge. The
    // split sub-edges come back oriented in traversal order.
    let mut left_edges: Vec<OrientedEdge> = Vec::new();
    left_edges.push(sub_a2);
    for i in (idx_a + 1)..idx_b {
        left_edges.push(oriented_edges[i]);
    }
    left_edges.push(sub_b1);
    left_edges.push(OrientedEdge::new(contact_eid, !contact_from_a));

    let mut right_edges: Vec<OrientedEdge> = Vec::new();
    right_edges.push(sub_b2);
    let n = oriented_edges.len();
    for i in 1..(n - (idx_b - idx_a)) {
        let idx = (idx_b + i) % n;
        right_edges.push(oriented_edges[idx]);
    }
    right_edges.push(sub_a1);
    right_edges.push(OrientedEdge::new(contact_eid, contact_from_a));

    // Prefer the chain that excludes the blended (spine) edges — see
    // `trim_face` for the rationale. Fall back to `keep_side` when the
    // spine edge appears in both chains or neither.
    let avoid_left = left_edges.iter().any(|oe| avoid_edges.contains(&oe.edge()));
    let avoid_right = right_edges
        .iter()
        .any(|oe| avoid_edges.contains(&oe.edge()));
    let keep_edges = if avoid_left == avoid_right {
        let keep_side = match keep {
            TrimKeep::Side(side) => side,
            TrimKeep::AwayFrom(point) => {
                let (Some(a), Some(b), Some(p)) = (
                    surface.project_point(hit_a.point_3d),
                    surface.project_point(hit_b.point_3d),
                    surface.project_point(point),
                ) else {
                    log::warn!("curved trim {face_id:?}: fallback UV projection failed");
                    return Err(BlendError::TrimmingFailure { face: face_id });
                };
                let side = |q: (f64, f64)| (b.0 - a.0) * (q.1 - a.1) - (b.1 - a.1) * (q.0 - a.0);
                let left_sample = (idx_a..idx_b).rev().find_map(|index| {
                    let use_ = oriented_edges[index];
                    let edge = topo.edge(use_.edge()).ok()?;
                    let vertex = if use_.is_forward() {
                        edge.end()
                    } else {
                        edge.start()
                    };
                    let uv = surface.project_point(topo.vertex(vertex).ok()?.point())?;
                    let signed = side(uv);
                    (signed.abs() > PARAM_TOL).then_some(signed > 0.0)
                });
                let Some(left_chain_is_left) = left_sample else {
                    log::warn!("curved trim {face_id:?}: fallback side is indeterminate");
                    return Err(BlendError::TrimmingFailure { face: face_id });
                };
                if (side(p) > 0.0) == left_chain_is_left {
                    TrimSide::Right
                } else {
                    TrimSide::Left
                }
            }
        };
        match keep_side {
            TrimSide::Left => left_edges,
            TrimSide::Right => right_edges,
        }
    } else if avoid_left {
        right_edges
    } else {
        left_edges
    };

    if keep_edges.is_empty() {
        return Ok(untrimmed_result(face_id));
    }

    let new_wire = Wire::new(keep_edges, true)?;
    let new_wire_id = topo.add_wire(new_wire);

    // Preserve inner wires from the original face
    let face = topo.face(face_id)?;
    let inner_wires = face.inner_wires().to_vec();
    let mut new_face = Face::new(new_wire_id, inner_wires, surface);
    new_face.set_reversed(reversed);
    let new_face_id = topo.add_face(new_face);

    Ok(TrimResult {
        trimmed_face: new_face_id,
        new_edges: vec![ea_pre, ea_post, eb_pre, eb_post],
        new_vertices: vec![va, vb],
        contact_edge: Some(contact_eid),
    })
}

/// A curved trim whose contact stops inside the face at one end.
struct SectionClosure<'a> {
    surface: &'a FaceSurface,
    reversed: bool,
    oriented_edges: &'a [OrientedEdge],
    contact: &'a NurbsCurve,
    /// The end that reaches a boundary edge.
    anchored: &'a BoundaryHit,
    /// The other end: inside the face.
    open_point: Point3,
    open_parameter: f64,
    avoid_edges: &'a [EdgeId],
}

/// Trim a cylinder face along a contact that reaches its boundary at one end
/// only, closing the cut back to the spine's end vertex along the face.
///
/// This is a fillet whose end face crosses the support part-way along it: a
/// boss standing against a block and rising above it is filleted where it
/// meets the block's wall, and the fillet stops at the block's top face while
/// the boss carries on upward. The removed strip is then bounded by the
/// contact ruling and by the section of the boss in the end face's plane, an
/// arc from the contact's open end back to the spine's end vertex. The face
/// keeps everything else, including what rises past the end.
///
/// Topology decides the kept side: the spine edge lies on the removed side,
/// and the removed run between the anchored hit and the spine end may hold
/// nothing else. Returns `Ok(None)`, before any mutation, whenever the
/// configuration is not that one — another surface, a contact end off the
/// end vertex's section, or a boundary that does not run hit, spine, vertex.
#[allow(clippy::too_many_lines)]
fn trim_with_section_closure(
    topo: &mut Topology,
    edit: &mut BodyEdit<'_>,
    face_id: FaceId,
    closure: &SectionClosure<'_>,
) -> Result<Option<TrimResult>, BlendError> {
    use remus_math::curves::Circle3D;
    use std::f64::consts::{PI, TAU};

    let FaceSurface::Cylinder(cylinder) = closure.surface else {
        return Ok(None);
    };
    let edges = closure.oriented_edges;
    let n = edges.len();
    let anchored_idx = closure.anchored.edge_idx;
    if n < 3 || closure.avoid_edges.contains(&edges[anchored_idx].edge()) {
        return Ok(None);
    }

    // The spine end vertex nearest the open end, and the wire position of the
    // spine edge that reaches it.
    let mut spine_end: Option<(usize, VertexId, bool)> = None;
    let mut best = f64::INFINITY;
    for (position, oe) in edges.iter().enumerate() {
        if !closure.avoid_edges.contains(&oe.edge()) {
            continue;
        }
        let edge = topo.edge(oe.edge())?;
        for (vertex, ends_here) in [
            (oe.oriented_end(edge), true),
            (oe.oriented_start(edge), false),
        ] {
            let distance = (topo.vertex(vertex)?.point() - closure.open_point).length();
            if distance < best {
                best = distance;
                spine_end = Some((position, vertex, ends_here));
            }
        }
    }
    let Some((spine_pos, end_vertex, spine_ends_at_vertex)) = spine_end else {
        return Ok(None);
    };
    let end_point = topo.vertex(end_vertex)?.point();

    // The section: the circle of the cylinder through the end vertex,
    // perpendicular to the axis. The open end must lie on it.
    let axis = cylinder.axis();
    let origin = cylinder.origin();
    let radius = cylinder.radius();
    let height = axis.dot(end_point - origin);
    let tolerance = 1e-7 * radius.max(1.0);
    let open_height = axis.dot(closure.open_point - origin);
    let center = origin + axis * height;
    let off_axis = |p: Point3| {
        let d = p - center;
        (d - axis * axis.dot(d)).length()
    };
    if (open_height - height).abs() > tolerance
        || (off_axis(closure.open_point) - radius).abs() > tolerance
        || (off_axis(end_point) - radius).abs() > tolerance
    {
        return Ok(None);
    }
    let Ok(circle) = Circle3D::new(center, axis, radius) else {
        return Ok(None);
    };
    let t_open = circle.project(closure.open_point);
    let t_end = circle.project(end_point);
    // The removed strip is the short way round: a fillet's contact never sets
    // back half a turn.
    let delta = (t_end - t_open + PI).rem_euclid(TAU) - PI;
    if delta.abs() <= tolerance / radius {
        return Ok(None);
    }

    // Every position strictly between the anchored hit and the spine edge,
    // on the side being removed, must itself be a spine edge; the kept run
    // must hold none.
    let step = |position: usize, forward: bool| {
        if forward {
            (position + 1) % n
        } else {
            (position + n - 1) % n
        }
    };
    // Kept run: away from the spine edge, from the end vertex round to the
    // anchored edge.
    let kept_forward = spine_ends_at_vertex;
    let mut kept: Vec<usize> = Vec::new();
    let mut position = step(spine_pos, kept_forward);
    while position != anchored_idx {
        if position == spine_pos || closure.avoid_edges.contains(&edges[position].edge()) {
            return Ok(None);
        }
        kept.push(position);
        position = step(position, kept_forward);
    }
    let mut removed = step(anchored_idx, kept_forward);
    while removed != spine_pos {
        if !closure.avoid_edges.contains(&edges[removed].edge()) {
            return Ok(None);
        }
        removed = step(removed, kept_forward);
    }

    // --- Mutation starts here. ---
    let anchored_vertex = topo.add_vertex(Vertex::new(
        closure.anchored.point_3d,
        closure.anchored.tolerance,
    ));
    let open_vertex = topo.add_vertex(Vertex::new(closure.open_point, VERTEX_TOL));
    let (sub_before, sub_after) = split_edge_at(
        topo,
        edit,
        Some(face_id),
        &edges[anchored_idx],
        anchored_vertex,
    )?;

    // Store both new curves over increasing intervals and read them in the
    // direction the wire needs.
    let (contact_edge, contact_from_anchor) =
        if closure.anchored.contact_parameter < closure.open_parameter {
            (
                crate::builder_utils::add_certified_curve_edge(
                    topo,
                    anchored_vertex,
                    open_vertex,
                    EdgeCurve::NurbsCurve(closure.contact.clone()),
                    (closure.anchored.contact_parameter, closure.open_parameter),
                )?,
                true,
            )
        } else {
            (
                crate::builder_utils::add_certified_curve_edge(
                    topo,
                    open_vertex,
                    anchored_vertex,
                    EdgeCurve::NurbsCurve(closure.contact.clone()),
                    (closure.open_parameter, closure.anchored.contact_parameter),
                )?,
                false,
            )
        };
    let (section_edge, section_from_open) = if delta > 0.0 {
        (
            crate::builder_utils::add_certified_curve_edge(
                topo,
                open_vertex,
                end_vertex,
                EdgeCurve::Circle(circle),
                (t_open, t_open + delta),
            )?,
            true,
        )
    } else {
        (
            crate::builder_utils::add_certified_curve_edge(
                topo,
                end_vertex,
                open_vertex,
                EdgeCurve::Circle(circle),
                (t_open + delta, t_open),
            )?,
            false,
        )
    };

    // Forward kept run: end vertex → … → anchored edge's first half →
    // contact (anchor → open) → section (open → end vertex). Backward kept
    // run: the same loop read the other way.
    let mut loop_edges: Vec<OrientedEdge> = Vec::with_capacity(kept.len() + 3);
    if kept_forward {
        loop_edges.extend(kept.iter().map(|&position| edges[position]));
        loop_edges.push(sub_before);
        loop_edges.push(OrientedEdge::new(contact_edge, contact_from_anchor));
        loop_edges.push(OrientedEdge::new(section_edge, section_from_open));
    } else {
        loop_edges.push(OrientedEdge::new(section_edge, !section_from_open));
        loop_edges.push(OrientedEdge::new(contact_edge, !contact_from_anchor));
        loop_edges.push(sub_after);
        loop_edges.extend(kept.iter().rev().map(|&position| edges[position]));
    }
    let wire_id = topo.add_wire(Wire::new(loop_edges, true)?);
    let inner_wires = topo.face(face_id)?.inner_wires().to_vec();
    let mut face = Face::new(wire_id, inner_wires, closure.surface.clone());
    face.set_reversed(closure.reversed);
    let trimmed_face = topo.add_face(face);

    Ok(Some(TrimResult {
        trimmed_face,
        new_edges: vec![sub_before.edge(), sub_after.edge(), section_edge],
        new_vertices: vec![anchored_vertex, open_vertex],
        contact_edge: Some(contact_edge),
    }))
}

// ===========================================================================
// Cuts along a path of new edges
// ===========================================================================

/// The boundary vertex of the face's outer boundary `wire` at `point`.
///
/// An existing vertex within `tolerance` is reused: where two cuts meet on one
/// boundary edge (consecutive supports of one fillet band, say), the second
/// must end on the vertex the first one made rather than split the edge again
/// at its own end. Otherwise the nearest boundary edge that is not one of
/// `avoid_edges` is split there, every use of it in `wire` takes the two
/// halves, and so does every other face of the body through `edit`. Returns
/// `None`, before any mutation, when the point is on no boundary edge.
///
/// # Errors
///
/// Returns [`BlendError`] when the split cannot be certified or a topology
/// lookup fails.
pub fn boundary_vertex_at(
    topo: &mut Topology,
    edit: &mut BodyEdit<'_>,
    face_id: FaceId,
    wire: &mut Vec<OrientedEdge>,
    point: Point3,
    tolerance: f64,
    avoid_edges: &[EdgeId],
) -> Result<Option<VertexId>, BlendError> {
    let mut nearest_vertex: Option<(VertexId, f64)> = None;
    for oriented in wire.iter() {
        let vertex = oriented.oriented_start(topo.edge(oriented.edge())?);
        let distance = (topo.vertex(vertex)?.point() - point).length();
        if distance <= tolerance && nearest_vertex.is_none_or(|(_, best)| distance < best) {
            nearest_vertex = Some((vertex, distance));
        }
    }
    if let Some((vertex, _)) = nearest_vertex {
        return Ok(Some(vertex));
    }

    let mut nearest_edge: Option<(usize, f64)> = None;
    for (position, oriented) in wire.iter().enumerate() {
        if avoid_edges.contains(&oriented.edge()) {
            continue;
        }
        let (_, _, distance) = closest_on_oriented_edge(topo, *oriented, point)?;
        if distance <= tolerance && nearest_edge.is_none_or(|(_, best)| distance < best) {
            nearest_edge = Some((position, distance));
        }
    }
    let Some((position, distance)) = nearest_edge else {
        return Ok(None);
    };
    let split = wire[position];
    let vertex = topo.add_vertex(Vertex::new(point, distance.max(VERTEX_TOL)));
    let (before, after) = split_edge_at(topo, edit, Some(face_id), &split, vertex)?;
    // A seam edge is used twice, once each way: the other use reads the two
    // halves backwards.
    let mut rewritten = Vec::with_capacity(wire.len() + 2);
    for oriented in wire.iter() {
        if oriented.edge() != split.edge() {
            rewritten.push(*oriented);
        } else if oriented.is_forward() == split.is_forward() {
            rewritten.extend([before, after]);
        } else {
            rewritten.extend([
                OrientedEdge::new(after.edge(), !after.is_forward()),
                OrientedEdge::new(before.edge(), !before.is_forward()),
            ]);
        }
    }
    *wire = rewritten;
    Ok(Some(vertex))
}

/// The boundary vertex of `face_id`'s outer boundary at `point`, splitting
/// the body there when none exists yet.
///
/// Like [`boundary_vertex_at`], but the split is written into every face of
/// the body that uses the edge, `face_id` included, so a caller can make all
/// of a build's boundary vertices first and cut the faces afterwards from
/// their current wires. Returns `None`, before any mutation, when the point is
/// on no boundary edge.
///
/// # Errors
///
/// Returns [`BlendError`] when the split cannot be certified or a topology
/// lookup fails.
pub fn split_body_boundary_at(
    topo: &mut Topology,
    edit: &mut BodyEdit<'_>,
    face_id: FaceId,
    point: Point3,
    tolerance: f64,
) -> Result<Option<VertexId>, BlendError> {
    Ok(
        split_body_boundary_with_images(topo, edit, face_id, point, tolerance)?
            .map(|split| split.vertex),
    )
}

/// A certified boundary split and the new edges constructed from its source.
pub struct BoundarySplit {
    /// The existing or newly constructed boundary vertex.
    pub vertex: VertexId,
    /// Source and its two children; absent when an existing vertex was reused.
    pub edge_images: Option<(EdgeId, [EdgeId; 2])>,
}

/// [`split_body_boundary_at`] with construction-derived edge images.
///
/// # Errors
/// Returns the same certification and topology errors as the vertex-only API.
pub fn split_body_boundary_with_images(
    topo: &mut Topology,
    edit: &mut BodyEdit<'_>,
    face_id: FaceId,
    point: Point3,
    tolerance: f64,
) -> Result<Option<BoundarySplit>, BlendError> {
    split_body_boundary_reusing(topo, edit, face_id, point, tolerance, tolerance)
}

/// [`split_body_boundary_at`], reusing an existing boundary vertex only when
/// `point` lies within `reuse` of it or within the vertex's own tolerance.
///
/// A point farther from every vertex but within `tolerance` of a boundary
/// edge splits that edge at the point itself, so a caller whose point must
/// stay where it was computed (a contact on its ruling) is never moved onto
/// a nearby vertex by more than the vertex claims.
///
/// # Errors
/// Returns the same certification and topology errors as
/// [`split_body_boundary_at`].
pub fn split_body_boundary_at_reusing(
    topo: &mut Topology,
    edit: &mut BodyEdit<'_>,
    face_id: FaceId,
    point: Point3,
    reuse: f64,
    tolerance: f64,
) -> Result<Option<VertexId>, BlendError> {
    Ok(
        split_body_boundary_reusing(topo, edit, face_id, point, reuse, tolerance)?
            .map(|split| split.vertex),
    )
}

fn split_body_boundary_reusing(
    topo: &mut Topology,
    edit: &mut BodyEdit<'_>,
    face_id: FaceId,
    point: Point3,
    reuse: f64,
    tolerance: f64,
) -> Result<Option<BoundarySplit>, BlendError> {
    let wire = topo
        .wire(topo.face(face_id)?.outer_wire())?
        .edges()
        .to_vec();
    split_wire_reusing(topo, edit, &wire, point, reuse, tolerance)
}

/// [`split_body_boundary_at_reusing`] on `wire`, the uses of one wire of a
/// face of the body (an inner one, say), instead of a face's outer wire.
///
/// # Errors
/// As [`split_body_boundary_at`].
pub fn split_wire_at_reusing(
    topo: &mut Topology,
    edit: &mut BodyEdit<'_>,
    wire: &[OrientedEdge],
    point: Point3,
    reuse: f64,
    tolerance: f64,
) -> Result<Option<VertexId>, BlendError> {
    Ok(split_wire_reusing(topo, edit, wire, point, reuse, tolerance)?.map(|split| split.vertex))
}

fn split_wire_reusing(
    topo: &mut Topology,
    edit: &mut BodyEdit<'_>,
    wire: &[OrientedEdge],
    point: Point3,
    reuse: f64,
    tolerance: f64,
) -> Result<Option<BoundarySplit>, BlendError> {
    let mut nearest_vertex: Option<(VertexId, f64)> = None;
    for oriented in wire {
        let vertex = oriented.oriented_start(topo.edge(oriented.edge())?);
        let data = topo.vertex(vertex)?;
        let distance = (data.point() - point).length();
        if distance <= tolerance
            && (distance <= reuse || distance <= data.tolerance())
            && nearest_vertex.is_none_or(|(_, best)| distance < best)
        {
            nearest_vertex = Some((vertex, distance));
        }
    }
    if let Some((vertex, _)) = nearest_vertex {
        return Ok(Some(BoundarySplit {
            vertex,
            edge_images: None,
        }));
    }
    let mut nearest_edge: Option<(usize, f64)> = None;
    for (position, oriented) in wire.iter().enumerate() {
        let (_, _, distance) = closest_on_oriented_edge(topo, *oriented, point)?;
        if distance <= tolerance && nearest_edge.is_none_or(|(_, best)| distance < best) {
            nearest_edge = Some((position, distance));
        }
    }
    let Some((position, distance)) = nearest_edge else {
        return Ok(None);
    };
    let vertex = topo.add_vertex(Vertex::new(point, distance.max(VERTEX_TOL)));
    let (before, after) = split_edge_at(topo, edit, None, &wire[position], vertex)?;
    Ok(Some(BoundarySplit {
        vertex,
        edge_images: Some((wire[position].edge(), [before.edge(), after.edge()])),
    }))
}

/// Split one uniquely identified boundary edge at a supplied parameter witness.
///
/// The source edge, strict interior parameter, evaluated point, existing
/// endpoint certificates and propagated child domains are all checked. This
/// avoids repeating a nearest-point search after a contour solver already
/// identified its source curve. Like the other boundary APIs, callers own
/// the enclosing build transaction.
///
/// # Errors
/// Refuses an absent or repeated boundary use, an invalid parameter or a
/// point outside the existing certification tolerance, before rewriting it.
#[allow(clippy::too_many_arguments)]
pub fn split_body_boundary_at_parameter(
    topo: &mut Topology,
    edit: &mut BodyEdit<'_>,
    face_id: FaceId,
    edge: EdgeId,
    parameter: f64,
    point: Point3,
    tolerance: f64,
) -> Result<BoundarySplit, BlendError> {
    let uses: Vec<_> = topo
        .wire(topo.face(face_id)?.outer_wire())?
        .edges()
        .iter()
        .copied()
        .filter(|oe| oe.edge() == edge)
        .collect();
    let [use_] = uses.as_slice() else {
        return Err(invalid_split(
            "parameter witness has no unique boundary use".into(),
        ));
    };
    let data = topo.edge(edge)?;
    let (a, b) = data
        .strict_domain()
        .map_err(|error| invalid_split(error.to_string()))?;
    if !tolerance.is_finite() || tolerance < 0.0 {
        return Err(invalid_split(
            "parameter witness has an invalid tolerance".into(),
        ));
    }
    validate_split_parameter(
        data.curve(),
        a,
        b,
        topo.vertex(data.start())?.point(),
        topo.vertex(data.end())?.point(),
        point,
        tolerance,
        parameter,
    )?;
    let vertex = topo.add_vertex(Vertex::new(point, VERTEX_TOL));
    let (before, after) =
        split_edge_at_with_parameter(topo, edit, None, use_, vertex, Some(parameter))?;
    Ok(BoundarySplit {
        vertex,
        edge_images: Some((edge, [before.edge(), after.edge()])),
    })
}

/// The position in `wire` whose edge use starts at `vertex`, choosing among
/// repeated occurrences the one whose side of the face `toward` lies on.
///
/// A vertex on a periodic seam occurs twice in the boundary, once on each
/// side of the seam; a cut arriving at it from one side must join the
/// boundary on that side. Each occurrence's side is the direction into the
/// face's material there (the outward normal crossed with the effective
/// traversal of the edges through it), so the occurrence `toward` agrees with
/// most is the one. Returns `None` when `vertex` does not occur.
///
/// # Errors
///
/// Returns [`BlendError`] if a topology lookup fails.
pub fn vertex_occurrence(
    topo: &Topology,
    face_id: FaceId,
    wire: &[OrientedEdge],
    vertex: VertexId,
    toward: Point3,
) -> Result<Option<usize>, BlendError> {
    let mut occurrences = Vec::new();
    for (position, oriented) in wire.iter().enumerate() {
        if oriented.oriented_start(topo.edge(oriented.edge())?) == vertex {
            occurrences.push(position);
        }
    }
    if occurrences.len() <= 1 {
        return Ok(occurrences.first().copied());
    }
    let face = topo.face(face_id)?;
    let point = topo.vertex(vertex)?.point();
    let Some(outward) = outward_normal_at(face.surface(), face.is_reversed(), point) else {
        return Ok(None);
    };
    let offset = toward - point;
    let n = wire.len();
    let mut best: Option<(usize, f64)> = None;
    for position in occurrences {
        let outgoing = use_tangent(topo, wire[position], true)?;
        let incoming = use_tangent(topo, wire[(position + n - 1) % n], false)?;
        let mut score = 0.0;
        for along in [outgoing, incoming] {
            let along = if face.is_reversed() { -along } else { along };
            if let Ok(into) = outward.cross(along).normalize() {
                score += into.dot(offset);
            }
        }
        if best.is_none_or(|(_, top)| score > top) {
            best = Some((position, score));
        }
    }
    Ok(best.map(|(position, _)| position))
}

/// Unit outward normal of a face on `surface` at `point`.
fn outward_normal_at(
    surface: &FaceSurface,
    reversed: bool,
    point: Point3,
) -> Option<remus_math::vec::Vec3> {
    let raw = match surface {
        FaceSurface::Plane { normal, .. } => *normal,
        surface => {
            let (u, v) = surface.project_point(point)?;
            surface.normal(u, v)
        }
    };
    let raw = raw.normalize().ok()?;
    Some(if reversed { -raw } else { raw })
}

/// Tangent of an edge use in its traversal direction, at its oriented start
/// (`at_start`) or end.
fn use_tangent(
    topo: &Topology,
    oriented: OrientedEdge,
    at_start: bool,
) -> Result<remus_math::vec::Vec3, BlendError> {
    let edge = topo.edge(oriented.edge())?;
    let start = topo.vertex(edge.start())?.point();
    let end = topo.vertex(edge.end())?.point();
    let tangent = if matches!(edge.curve(), EdgeCurve::Line) {
        end - start
    } else {
        let (t0, t1) = edge.strict_domain().map_err(crate::edge_domain_input)?;
        let parameter = if at_start == oriented.is_forward() {
            t0
        } else {
            t1
        };
        edge.curve().tangent_with_endpoints(parameter, start, end)
    };
    Ok(if oriented.is_forward() {
        tangent
    } else {
        -tangent
    })
}

/// A run of new edges across a face, from the boundary vertex at wire
/// position `from` to the one at position `to`.
pub struct CutPiece {
    /// Wire position of the vertex the piece starts at.
    pub from: usize,
    /// Wire position of the vertex the piece ends at.
    pub to: usize,
    /// The piece's edges, chained from `from` to `to`.
    pub edges: Vec<OrientedEdge>,
}

/// The face on `face_id`'s surface bounded by what `pieces` keep of the outer
/// boundary `wire`.
///
/// The pieces' ends cut the boundary into arcs. An arc holding one of
/// `avoid_edges` (the blended edges) lies in the material the blend consumes
/// and is dropped; the others are kept, joined end to start by the pieces
/// between them. One piece between two arcs is an ordinary trim. Two pieces
/// meeting at a seam vertex's two occurrences cut a strip that crosses the
/// seam: the seam's far part, and whatever the boundary does beyond it, is
/// kept between them.
///
/// # Errors
///
/// Returns [`BlendError::TrimmingFailure`] when the pieces do not cut the
/// boundary into alternating kept and dropped arcs that close one loop.
pub fn cut_face(
    topo: &mut Topology,
    face_id: FaceId,
    wire: &[OrientedEdge],
    pieces: &[CutPiece],
    avoid_edges: &[EdgeId],
) -> Result<FaceId, BlendError> {
    let failure = || BlendError::TrimmingFailure { face: face_id };
    let n = wire.len();
    // Wire position -> (piece, whether the piece starts there).
    let mut ends: Vec<(usize, usize, bool)> = Vec::with_capacity(2 * pieces.len());
    for (index, piece) in pieces.iter().enumerate() {
        if piece.from >= n || piece.to >= n || piece.edges.is_empty() {
            return Err(failure());
        }
        ends.push((piece.from, index, true));
        ends.push((piece.to, index, false));
    }
    ends.compact_sort_by_key(|&(position, ..)| position);
    if ends.windows(2).any(|pair| pair[0].0 == pair[1].0) {
        return Err(failure());
    }
    // Arc `k` runs from cut `k` to cut `k + 1`, cyclically.
    let arcs: Vec<Vec<OrientedEdge>> = (0..ends.len())
        .map(|k| {
            let (start, end) = (ends[k].0, ends[(k + 1) % ends.len()].0);
            let mut arc = Vec::new();
            let mut position = start;
            loop {
                arc.push(wire[position]);
                position = (position + 1) % n;
                if position == end {
                    break arc;
                }
            }
        })
        .collect();
    let kept: Vec<bool> = arcs
        .iter()
        .map(|arc| !arc.iter().any(|oe| avoid_edges.contains(&oe.edge())))
        .collect();
    let Some(first) = kept.iter().position(|&keep| keep) else {
        return Err(failure());
    };
    if kept.iter().all(|&keep| keep) {
        return Err(failure());
    }

    let mut loop_edges: Vec<OrientedEdge> = Vec::new();
    let mut visited = vec![false; arcs.len()];
    let mut used = vec![false; pieces.len()];
    let mut arc = first;
    while !visited[arc] {
        if !kept[arc] {
            return Err(failure());
        }
        visited[arc] = true;
        loop_edges.extend_from_slice(&arcs[arc]);
        // The piece that starts or ends where this arc ends, then the arc
        // starting where that piece leaves the boundary.
        let (_, index, starts_here) = ends[(arc + 1) % ends.len()];
        if used[index] {
            return Err(failure());
        }
        used[index] = true;
        let piece = &pieces[index];
        let resume = if starts_here {
            loop_edges.extend_from_slice(&piece.edges);
            piece.to
        } else {
            loop_edges.extend(
                piece
                    .edges
                    .iter()
                    .rev()
                    .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward())),
            );
            piece.from
        };
        arc = ends
            .iter()
            .position(|&(position, ..)| position == resume)
            .ok_or_else(failure)?;
    }
    if arc != first
        || kept
            .iter()
            .zip(&visited)
            .any(|(&keep, &seen)| keep && !seen)
        || used.iter().any(|&u| !u)
    {
        return Err(failure());
    }

    let face = topo.face(face_id)?;
    let (surface, reversed, inner_wires) = (
        face.surface().clone(),
        face.is_reversed(),
        face.inner_wires().to_vec(),
    );
    let wire_id = topo.add_wire(Wire::new(loop_edges, true)?);
    let mut trimmed = Face::new(wire_id, inner_wires, surface);
    trimmed.set_reversed(reversed);
    Ok(topo.add_face(trimmed))
}

/// Create an untrimmed result (face returned as-is).
fn untrimmed_result(face_id: FaceId) -> TrimResult {
    TrimResult {
        trimmed_face: face_id,
        new_edges: Vec::new(),
        new_vertices: Vec::new(),
        contact_edge: None,
    }
}

// ===========================================================================
// Tests
// ===========================================================================

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use super::*;
    use crate::body_edit::EditScope;
    use remus_math::curves::Circle3D;
    use remus_math::det_hash::DetHashMap;
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::Topology;

    /// A scope whose input body is every face built so far.
    fn input_scope(topo: &Topology) -> EditScope {
        EditScope::new(topo, topo.faces().iter().map(|(id, _)| id)).unwrap()
    }

    #[test]
    fn circle_boundary_foot_preserves_exact_and_wrapped_parameter_witnesses() {
        use std::f64::consts::{FRAC_PI_2, TAU};
        for (lo, hi, parameter) in [
            (0.0, FRAC_PI_2, (3.25_f64 / 9.25).asin()),
            (TAU - 0.4, TAU + 0.7, TAU + 0.21),
        ] {
            let mut topo = Topology::new();
            let circle = Circle3D::new_with_ref(
                Point3::new(13.0, -7.0, 3.0),
                Vec3::new(0.0, 0.0, 1.0),
                9.25,
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let a = topo.add_vertex(Vertex::new(circle.evaluate(lo), VERTEX_TOL));
            let b = topo.add_vertex(Vertex::new(circle.evaluate(hi), VERTEX_TOL));
            let point = circle.evaluate(parameter);
            let mut edge = Edge::new(a, b, EdgeCurve::Circle(circle));
            edge.set_trim(Some((lo, hi)));
            let edge = topo.add_edge(edge);
            for forward in [true, false] {
                let (fraction, foot, distance) =
                    closest_on_oriented_edge(&topo, OrientedEdge::new(edge, forward), point)
                        .unwrap();
                let expected = (parameter - lo) / (hi - lo);
                let expected = if forward { expected } else { 1.0 - expected };
                assert!((fraction - expected).abs() < 1e-12);
                assert!(distance < 1e-12 && (foot - point).length() < 1e-12);
            }
        }
    }

    /// Helper: create a unit square face on the XY plane (z=0).
    ///
    /// Vertices:
    ///   v0 = (0,0,0), v1 = (1,0,0), v2 = (1,1,0), v3 = (0,1,0)
    ///
    /// Edges: v0→v1, v1→v2, v2→v3, v3→v0 (all Line, forward).
    fn make_square_face(topo: &mut Topology) -> (FaceId, [VertexId; 4], [EdgeId; 4]) {
        let v0 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), VERTEX_TOL));
        let v1 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), VERTEX_TOL));
        let v2 = topo.add_vertex(Vertex::new(Point3::new(1.0, 1.0, 0.0), VERTEX_TOL));
        let v3 = topo.add_vertex(Vertex::new(Point3::new(0.0, 1.0, 0.0), VERTEX_TOL));

        let e0 = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line)); // bottom
        let e1 = topo.add_edge(Edge::new(v1, v2, EdgeCurve::Line)); // right
        let e2 = topo.add_edge(Edge::new(v2, v3, EdgeCurve::Line)); // top
        let e3 = topo.add_edge(Edge::new(v3, v0, EdgeCurve::Line)); // left

        let wire = Wire::new(
            vec![
                OrientedEdge::new(e0, true),
                OrientedEdge::new(e1, true),
                OrientedEdge::new(e2, true),
                OrientedEdge::new(e3, true),
            ],
            true,
        )
        .unwrap();
        let wire_id = topo.add_wire(wire);

        let surface = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        };
        let face = Face::new(wire_id, Vec::new(), surface);
        let face_id = topo.add_face(face);

        (face_id, [v0, v1, v2, v3], [e0, e1, e2, e3])
    }

    #[test]
    fn trim_square_face_with_diagonal() {
        let mut topo = Topology::new();
        let (face_id, _verts, _edges) = make_square_face(&mut topo);

        // Contact line: from bottom edge midpoint (0.5, 0) to top edge midpoint (0.5, 1).
        // This is a vertical line splitting the square in half.
        let contact_3d = vec![Point3::new(0.5, 0.0, 0.0), Point3::new(0.5, 1.0, 0.0)];
        let contact_uv = vec![(0.5, 0.0), (0.5, 1.0)];

        let mut scope = input_scope(&topo);
        let mut replacements = DetHashMap::default();
        let result = trim_face(
            &mut topo,
            face_id,
            &contact_3d,
            &contact_uv,
            TrimKeep::Side(TrimSide::Left),
            &[],
            &mut scope.edit(&mut replacements),
        )
        .expect("trim should succeed");

        // The trimmed face should have a new wire.
        let trimmed_face = topo.face(result.trimmed_face).unwrap();
        let trimmed_wire = topo.wire(trimmed_face.outer_wire()).unwrap();

        // Expect 4 edges: bottom-half, right-full, top-half, contact-edge
        // (for the right side) or bottom-half, contact-edge, top-half, left-full
        // (for the left side).
        assert_eq!(
            trimmed_wire.edges().len(),
            4,
            "trimmed wire should have 4 edges"
        );

        // 2 new vertices at the intersection points.
        assert_eq!(result.new_vertices.len(), 2);

        // 4 new sub-edges from splitting 2 boundary edges.
        assert_eq!(result.new_edges.len(), 4);

        // Verify intersection vertex positions.
        let va = topo.vertex(result.new_vertices[0]).unwrap().point();
        let vb = topo.vertex(result.new_vertices[1]).unwrap().point();
        // One should be at (0.5, 0, 0) and the other at (0.5, 1, 0).
        let pts: Vec<(f64, f64, f64)> = vec![(va.x(), va.y(), va.z()), (vb.x(), vb.y(), vb.z())];
        assert!(
            pts.iter()
                .any(|p| (p.0 - 0.5).abs() < 1e-10 && p.1.abs() < 1e-10),
            "expected intersection at (0.5, 0, 0)"
        );
        assert!(
            pts.iter()
                .any(|p| (p.0 - 0.5).abs() < 1e-10 && (p.1 - 1.0).abs() < 1e-10),
            "expected intersection at (0.5, 1, 0)"
        );
    }

    /// Attach a neighbor square below the shared bottom edge `e0` of
    /// [`make_square_face`], in the y=0 plane. The neighbor traverses `e0`
    /// reversed (manifold convention).
    fn attach_neighbor_below(
        topo: &mut Topology,
        v0: VertexId,
        v1: VertexId,
        e0: EdgeId,
    ) -> FaceId {
        let v4 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, -1.0), VERTEX_TOL));
        let v5 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, -1.0), VERTEX_TOL));
        let e5 = topo.add_edge(Edge::new(v0, v5, EdgeCurve::Line));
        let e6 = topo.add_edge(Edge::new(v5, v4, EdgeCurve::Line));
        let e7 = topo.add_edge(Edge::new(v4, v1, EdgeCurve::Line));
        let wire = Wire::new(
            vec![
                OrientedEdge::new(e0, false),
                OrientedEdge::new(e5, true),
                OrientedEdge::new(e6, true),
                OrientedEdge::new(e7, true),
            ],
            true,
        )
        .unwrap();
        let wire_id = topo.add_wire(wire);
        let surface = FaceSurface::Plane {
            normal: Vec3::new(0.0, -1.0, 0.0),
            d: 0.0,
        };
        topo.add_face(Face::new(wire_id, Vec::new(), surface))
    }

    /// Verify each oriented edge's end vertex matches the next one's start.
    fn assert_wire_connected(topo: &Topology, face_id: FaceId) {
        let wire = topo.wire(topo.face(face_id).unwrap().outer_wire()).unwrap();
        let oes = wire.edges();
        for i in 0..oes.len() {
            let cur = topo.edge(oes[i].edge()).unwrap();
            let next_oe = oes[(i + 1) % oes.len()];
            let next = topo.edge(next_oe.edge()).unwrap();
            assert_eq!(
                oes[i].oriented_end(cur),
                next_oe.oriented_start(next),
                "wire of face {face_id:?} is disconnected at position {i}"
            );
        }
    }

    #[test]
    fn split_propagates_into_a_copy_of_the_input_neighbor() {
        let mut topo = Topology::new();
        let (face_id, verts, edges) = make_square_face(&mut topo);
        let neighbor = attach_neighbor_below(&mut topo, verts[0], verts[1], edges[0]);
        let neighbor_wire_before = topo.face(neighbor).unwrap().outer_wire();

        // Vertical contact line at x = 0.5 splits e0 (shared with the
        // neighbor) and e2 (unshared).
        let contact_3d = vec![Point3::new(0.5, 0.0, 0.0), Point3::new(0.5, 1.0, 0.0)];
        let contact_uv = vec![(0.5, 0.0), (0.5, 1.0)];
        let mut scope = input_scope(&topo);
        let mut replacements = DetHashMap::default();
        let result = trim_face(
            &mut topo,
            face_id,
            &contact_3d,
            &contact_uv,
            TrimKeep::Side(TrimSide::Left),
            &[],
            &mut scope.edit(&mut replacements),
        )
        .expect("trim should succeed");

        // The input neighbor is untouched; a copy takes the split. The
        // trimmed face itself is not copied: its trim replaces it.
        assert_eq!(
            topo.face(neighbor).unwrap().outer_wire(),
            neighbor_wire_before
        );
        let original_wire = topo.wire(neighbor_wire_before).unwrap();
        assert_eq!(original_wire.edges().len(), 4);
        assert!(original_wire.edges().iter().any(|oe| oe.edge() == edges[0]));
        assert_eq!(replacements.len(), 1);
        let copy = replacements[&neighbor];

        // The copy must no longer reference the stale unsplit edge.
        let neighbor_wire = topo.wire(topo.face(copy).unwrap().outer_wire()).unwrap();
        assert!(
            neighbor_wire.edges().iter().all(|oe| oe.edge() != edges[0]),
            "neighbor copy still references the split edge {:?}",
            edges[0]
        );
        assert_eq!(
            neighbor_wire.edges().len(),
            5,
            "neighbor wire should gain one edge from the split"
        );
        assert_wire_connected(&topo, copy);
        assert_wire_connected(&topo, result.trimmed_face);

        // The neighbor's replacement must traverse v1 -> split vertex -> v0
        // (it referenced e0 reversed), passing through the split point.
        let split_v = result
            .new_vertices
            .iter()
            .copied()
            .find(|&vid| {
                let p = topo.vertex(vid).unwrap().point();
                p.y().abs() < 1e-9
            })
            .expect("split vertex on the shared edge");
        assert!(
            neighbor_wire.edges().iter().any(|oe| {
                let e = topo.edge(oe.edge()).unwrap();
                oe.oriented_start(e) == split_v
            }),
            "neighbor wire should pass through the split vertex"
        );

        // Exactly one sub-edge of the shared split is used by both the
        // trimmed face and the neighbor (the kept side); the other is used
        // by the neighbor alone.
        let trimmed_wire = topo
            .wire(topo.face(result.trimmed_face).unwrap().outer_wire())
            .unwrap();
        let shared_subs: Vec<EdgeId> = neighbor_wire
            .edges()
            .iter()
            .map(OrientedEdge::edge)
            .filter(|eid| trimmed_wire.edges().iter().any(|toe| toe.edge() == *eid))
            .collect();
        assert_eq!(
            shared_subs.len(),
            1,
            "exactly one sub-edge should be shared between the trimmed face \
             and the neighbor, got {shared_subs:?}"
        );
    }

    #[test]
    fn split_rewrites_a_face_the_build_allocated_in_place() {
        let mut topo = Topology::new();
        let (face_id, verts, edges) = make_square_face(&mut topo);
        // The scope opens before the neighbor exists, so the neighbor is the
        // build's own face: rewritten, not copied.
        let mut scope = EditScope::new(&topo, [face_id]).unwrap();
        let neighbor = attach_neighbor_below(&mut topo, verts[0], verts[1], edges[0]);
        let neighbor_wire = topo.face(neighbor).unwrap().outer_wire();

        let contact_3d = vec![Point3::new(0.5, 0.0, 0.0), Point3::new(0.5, 1.0, 0.0)];
        let contact_uv = vec![(0.5, 0.0), (0.5, 1.0)];
        let mut replacements = DetHashMap::default();
        trim_face(
            &mut topo,
            face_id,
            &contact_3d,
            &contact_uv,
            TrimKeep::Side(TrimSide::Left),
            &[],
            &mut scope.edit(&mut replacements),
        )
        .expect("trim should succeed");

        assert!(replacements.is_empty());
        assert_eq!(topo.face(neighbor).unwrap().outer_wire(), neighbor_wire);
        let wire = topo.wire(neighbor_wire).unwrap();
        assert_eq!(wire.edges().len(), 5);
        assert!(wire.edges().iter().all(|oe| oe.edge() != edges[0]));
        assert_wire_connected(&topo, neighbor);
    }

    #[test]
    fn split_leaves_a_face_outside_the_body_alone() {
        let mut topo = Topology::new();
        let (face_id, verts, edges) = make_square_face(&mut topo);
        // Pre-existing but not part of the input body: another solid's face.
        let foreign = attach_neighbor_below(&mut topo, verts[0], verts[1], edges[0]);
        let foreign_wire = topo.face(foreign).unwrap().outer_wire();
        let mut scope = EditScope::new(&topo, [face_id]).unwrap();

        let contact_3d = vec![Point3::new(0.5, 0.0, 0.0), Point3::new(0.5, 1.0, 0.0)];
        let contact_uv = vec![(0.5, 0.0), (0.5, 1.0)];
        let mut replacements = DetHashMap::default();
        trim_face(
            &mut topo,
            face_id,
            &contact_3d,
            &contact_uv,
            TrimKeep::Side(TrimSide::Left),
            &[],
            &mut scope.edit(&mut replacements),
        )
        .expect("trim should succeed");

        assert!(replacements.is_empty());
        assert_eq!(topo.face(foreign).unwrap().outer_wire(), foreign_wire);
        let wire = topo.wire(foreign_wire).unwrap();
        assert_eq!(wire.edges().len(), 4);
        assert!(wire.edges().iter().any(|oe| oe.edge() == edges[0]));
    }

    #[test]
    fn seam_style_repeated_edge_bails_without_mutation() {
        let mut topo = Topology::new();

        // Slit face: one edge traversed forward then reversed, so the same
        // EdgeId occupies two wire positions — the seam configuration. A
        // crossing contact line hits both positions.
        let v0 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), VERTEX_TOL));
        let v1 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), VERTEX_TOL));
        let e_seam = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
        let wire = Wire::new(
            vec![
                OrientedEdge::new(e_seam, true),
                OrientedEdge::new(e_seam, false),
            ],
            true,
        )
        .unwrap();
        let wire_id = topo.add_wire(wire);
        let surface = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        };
        let face_id = topo.add_face(Face::new(wire_id, Vec::new(), surface));

        let n_vertices = topo.num_vertices();
        let n_edges = topo.num_edges();

        let contact_3d = vec![Point3::new(0.5, -1.0, 0.0), Point3::new(0.5, 1.0, 0.0)];
        let contact_uv = vec![(0.5, -1.0), (0.5, 1.0)];
        let mut scope = input_scope(&topo);
        let mut replacements = DetHashMap::default();
        let result = trim_face(
            &mut topo,
            face_id,
            &contact_3d,
            &contact_uv,
            TrimKeep::Side(TrimSide::Left),
            &[],
            &mut scope.edit(&mut replacements),
        );
        assert!(
            matches!(result, Err(BlendError::TrimmingFailure { .. })),
            "two hits on one repeated edge must be rejected"
        );

        // The failure path must not have mutated anything: no minted
        // vertices/edges and the wire still references the seam edge twice.
        assert_eq!(topo.num_vertices(), n_vertices);
        assert_eq!(topo.num_edges(), n_edges);
        let wire = topo.wire(wire_id).unwrap();
        assert_eq!(wire.edges().len(), 2);
        assert!(wire.edges().iter().all(|oe| oe.edge() == e_seam));
    }

    #[test]
    fn propagate_split_copies_pcurves_of_kept_uses_only() {
        use remus_math::curves2d::{Curve2D, Line2D};
        use remus_math::vec::{Point2, Vec2};
        use remus_topology::pcurve::PCurve;

        let mut topo = Topology::new();
        let (face_id, verts, edges) = make_square_face(&mut topo);
        let neighbor = attach_neighbor_below(&mut topo, verts[0], verts[1], edges[0]);
        let kept = topo
            .wire(topo.face(neighbor).unwrap().outer_wire())
            .unwrap()
            .edges()[1];

        let line = Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        let pcurve = PCurve::new(Curve2D::Line(line), 0.0, 1.0);
        topo.set_pcurve(edges[0], neighbor, pcurve.clone()).unwrap();
        topo.set_pcurve(kept.edge(), neighbor, pcurve).unwrap();

        let contact_3d = vec![Point3::new(0.5, 0.0, 0.0), Point3::new(0.5, 1.0, 0.0)];
        let contact_uv = vec![(0.5, 0.0), (0.5, 1.0)];
        let mut scope = input_scope(&topo);
        let mut replacements = DetHashMap::default();
        trim_face(
            &mut topo,
            face_id,
            &contact_3d,
            &contact_uv,
            TrimKeep::Side(TrimSide::Left),
            &[],
            &mut scope.edit(&mut replacements),
        )
        .expect("trim should succeed");

        // The input neighbor keeps both of its pcurves.
        assert!(topo.has_pcurve(edges[0], neighbor).unwrap());
        assert!(topo.has_pcurve(kept.edge(), neighbor).unwrap());
        // Its copy keeps the pcurve of the use it still makes and has no
        // stale entry for the replaced edge.
        let copy = replacements[&neighbor];
        assert!(!topo.has_pcurve(edges[0], copy).unwrap());
        assert!(
            topo.pcurve_oriented(kept.edge(), copy, kept.is_forward())
                .is_some()
        );
    }

    /// Two bodies that touch (or an in-place copy and its original) must not
    /// share the vertices a trim mints: the contact split may only reuse
    /// vertices of its own body, never a coincident vertex of another one.
    #[test]
    fn trim_does_not_reuse_coincident_vertices_of_unrelated_topology() {
        let mut topo = Topology::new();
        let (first, _, _) = make_square_face(&mut topo);
        let (second, second_verts, _) = make_square_face(&mut topo);

        let contact_3d = vec![Point3::new(0.5, 0.0, 0.0), Point3::new(0.5, 1.0, 0.0)];
        let contact_uv = vec![(0.5, 0.0), (0.5, 1.0)];
        // Each square is its own body, so each trim runs in its own build scope.
        let trim = |topo: &mut Topology, face| {
            let mut scope = EditScope::new(topo, [face]).unwrap();
            let mut replacements = DetHashMap::default();
            trim_face(
                topo,
                face,
                &contact_3d,
                &contact_uv,
                TrimKeep::Side(TrimSide::Left),
                &[],
                &mut scope.edit(&mut replacements),
            )
            .expect("trim should succeed")
        };
        let first_result = trim(&mut topo, first);
        let second_result = trim(&mut topo, second);

        for vid in &second_result.new_vertices {
            assert!(
                !first_result.new_vertices.contains(vid),
                "second trim reused {vid:?} minted for the unrelated first face"
            );
            assert!(
                !second_verts.contains(vid),
                "an interior contact split must mint its vertex, got corner {vid:?}"
            );
        }
        let second_wire = topo
            .wire(topo.face(second_result.trimmed_face).unwrap().outer_wire())
            .unwrap();
        for oe in second_wire.edges() {
            let edge = topo.edge(oe.edge()).unwrap();
            for vid in [edge.start(), edge.end()] {
                assert!(
                    !first_result.new_vertices.contains(&vid),
                    "second trimmed face references first face's vertex {vid:?}"
                );
            }
        }
    }

    #[test]
    fn trim_preserves_surface() {
        let mut topo = Topology::new();
        let (face_id, _verts, _edges) = make_square_face(&mut topo);

        let contact_3d = vec![Point3::new(0.5, 0.0, 0.0), Point3::new(0.5, 1.0, 0.0)];
        let contact_uv = vec![(0.5, 0.0), (0.5, 1.0)];

        let mut scope = input_scope(&topo);
        let mut replacements = DetHashMap::default();
        let result = trim_face(
            &mut topo,
            face_id,
            &contact_3d,
            &contact_uv,
            TrimKeep::Side(TrimSide::Right),
            &[],
            &mut scope.edit(&mut replacements),
        )
        .expect("trim should succeed");

        let original = topo.face(face_id).unwrap();
        let trimmed = topo.face(result.trimmed_face).unwrap();

        // Both should be Plane with the same normal.
        match (original.surface(), trimmed.surface()) {
            (
                FaceSurface::Plane {
                    normal: n1, d: d1, ..
                },
                FaceSurface::Plane {
                    normal: n2, d: d2, ..
                },
            ) => {
                assert!((n1.x() - n2.x()).abs() < 1e-14);
                assert!((n1.y() - n2.y()).abs() < 1e-14);
                assert!((n1.z() - n2.z()).abs() < 1e-14);
                assert!((d1 - d2).abs() < 1e-14);
            }
            _ => panic!("expected both faces to be Plane"),
        }
    }

    #[test]
    fn non_planar_face_returns_untrimmed() {
        use remus_math::surfaces::CylindricalSurface;

        let mut topo = Topology::new();

        // Create a minimal face with a cylindrical surface.
        let v0 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), VERTEX_TOL));
        let v1 = topo.add_vertex(Vertex::new(Point3::new(0.0, 1.0, 0.0), VERTEX_TOL));
        let e0 = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
        let e1 = topo.add_edge(Edge::new(v1, v0, EdgeCurve::Line));

        let wire = Wire::new(
            vec![OrientedEdge::new(e0, true), OrientedEdge::new(e1, true)],
            true,
        )
        .unwrap();
        let wire_id = topo.add_wire(wire);

        let cyl_surface =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                .unwrap();
        let surface = FaceSurface::Cylinder(cyl_surface);
        let face = Face::new(wire_id, Vec::new(), surface);
        let face_id = topo.add_face(face);

        let contact_3d = vec![Point3::new(0.5, 0.0, 0.0), Point3::new(0.5, 1.0, 0.0)];
        let contact_uv = vec![(0.5, 0.0), (0.5, 1.0)];

        let mut scope = input_scope(&topo);
        let mut replacements = DetHashMap::default();
        let result = trim_face(
            &mut topo,
            face_id,
            &contact_3d,
            &contact_uv,
            TrimKeep::Side(TrimSide::Left),
            &[],
            &mut scope.edit(&mut replacements),
        )
        .expect("should return untrimmed result");

        // Untrimmed: same face, no new topology.
        assert_eq!(result.trimmed_face, face_id);
        assert!(result.new_edges.is_empty());
        assert!(result.new_vertices.is_empty());
    }

    #[test]
    fn segment_intersect_2d_crossing() {
        // Two crossing segments.
        let t = segment_intersect_2d((0.0, 0.0), (1.0, 1.0), (0.0, 1.0), (1.0, 0.0));
        assert!(t.is_some());
        let t = t.unwrap();
        assert!((t - 0.5).abs() < 1e-10, "t={t}");
    }

    #[test]
    fn segment_intersect_2d_parallel() {
        // Parallel segments — no intersection.
        let t = segment_intersect_2d((0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0));
        assert!(t.is_none());
    }

    #[test]
    fn segment_intersect_2d_no_overlap() {
        // Non-parallel but non-overlapping segments.
        let t = segment_intersect_2d((0.0, 0.0), (1.0, 0.0), (2.0, -1.0), (2.0, 1.0));
        assert!(t.is_none());
    }

    #[test]
    fn line_contact_finds_a_near_parallel_wall_crossing() {
        // A near-tangent ridge fillet runs its contact ~1e-2 rad off the
        // wall it trims: the direction parallelogram's signed area is ~1e-4
        // of the direction magnitudes, far below the old absolute epsilon.
        // The crossing is genuine (the contact meets both short end edges)
        // and must be reported.
        let t =
            line_segment_intersect_2d((0.0, 0.0), (5.00025, 0.0), (5.00025, 0.0), (5.00025, -8.0));
        assert!(t.is_some(), "near-parallel wall crossing must be found");
        // A truly parallel contact still reports no crossing.
        let parallel =
            line_segment_intersect_2d((0.0, 0.0), (5.00025, 0.0), (0.0, 1e-6), (5.00025, 1e-6));
        assert!(
            parallel.is_none(),
            "a parallel contact must still report no crossing"
        );
        // Degenerate directions report no crossing rather than dividing by
        // a zero scale.
        assert!(
            line_segment_intersect_2d((1.0, 1.0), (1.0, 1.0), (0.0, 0.0), (2.0, 0.0)).is_none()
        );
        assert!(
            line_segment_intersect_2d((0.0, 0.0), (2.0, 0.0), (1.0, 1.0), (1.0, 1.0)).is_none()
        );
    }

    #[test]
    fn curved_split_subdivides_authoritative_domain_in_oriented_order() {
        let circle =
            Circle3D::new(Point3::new(2.0, -3.0, 1.0), Vec3::new(0.0, 0.0, 1.0), 5.0).unwrap();
        let mut topo = Topology::new();
        let start = topo.add_vertex(Vertex::new(circle.evaluate(0.0), VERTEX_TOL));
        let end = topo.add_vertex(Vertex::new(
            circle.evaluate(std::f64::consts::PI),
            VERTEX_TOL,
        ));
        let split = topo.add_vertex(Vertex::new(
            circle.evaluate(std::f64::consts::FRAC_PI_2),
            VERTEX_TOL,
        ));
        let mut source = Edge::new(start, end, EdgeCurve::Circle(circle));
        source.set_trim(Some((0.0, std::f64::consts::PI)));
        let source_id = topo.add_edge(source);

        let mut scope = input_scope(&topo);
        let mut replacements = DetHashMap::default();
        let (before, after) = split_edge_at(
            &mut topo,
            &mut scope.edit(&mut replacements),
            None,
            &OrientedEdge::new(source_id, false),
            split,
        )
        .unwrap();
        // Traversed reversed, so `before` is the source's far half read
        // backwards; both halves keep the source's increasing interval.
        assert!(!before.is_forward() && !after.is_forward());
        assert_eq!(
            topo.edge(before.edge()).unwrap().strict_domain().unwrap(),
            (std::f64::consts::FRAC_PI_2, std::f64::consts::PI)
        );
        assert_eq!(
            topo.edge(after.edge()).unwrap().strict_domain().unwrap(),
            (0.0, std::f64::consts::FRAC_PI_2)
        );
    }

    #[test]
    fn curved_split_refuses_missing_authority_before_allocating_edges() {
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        let mut topo = Topology::new();
        let start = topo.add_vertex(Vertex::new(circle.evaluate(0.0), VERTEX_TOL));
        let end = topo.add_vertex(Vertex::new(
            circle.evaluate(std::f64::consts::PI),
            VERTEX_TOL,
        ));
        let split = topo.add_vertex(Vertex::new(
            circle.evaluate(std::f64::consts::FRAC_PI_2),
            VERTEX_TOL,
        ));
        let source_id = topo.add_edge(Edge::new(start, end, EdgeCurve::Circle(circle)));
        let edge_count = topo.num_edges();

        let mut scope = input_scope(&topo);
        let mut replacements = DetHashMap::default();
        assert!(matches!(
            split_edge_at(
                &mut topo,
                &mut scope.edit(&mut replacements),
                None,
                &OrientedEdge::new(source_id, true),
                split,
            ),
            Err(BlendError::InvalidInput { .. })
        ));
        assert_eq!(topo.num_edges(), edge_count);
    }

    /// A point within the reach of a boundary vertex but outside the
    /// vertex's tolerance splits the edge at the point itself when reuse is
    /// held to that tolerance, and takes the vertex over when it is not
    /// (#2408: the seam band's contact foot beside a boss seam's foot).
    #[test]
    fn reuse_holds_a_split_point_off_a_nearby_vertex() {
        let point = Point3::new(8.8e-7, 0.0, 0.0);
        for (reuse, moved) in [(VERTEX_TOL, false), (1.2e-5, true)] {
            let mut topo = Topology::new();
            let (face, [v0, ..], _) = make_square_face(&mut topo);
            let mut scope = input_scope(&topo);
            let mut replacements = DetHashMap::default();
            let vertex = split_body_boundary_at_reusing(
                &mut topo,
                &mut scope.edit(&mut replacements),
                face,
                point,
                reuse,
                1.2e-5,
            )
            .unwrap()
            .unwrap();
            assert_eq!(vertex == v0, moved, "reuse {reuse}");
            if !moved {
                assert!((topo.vertex(vertex).unwrap().point() - point).length() < 1e-15);
                let wire = topo
                    .wire(
                        topo.face(replacements.get(&face).copied().unwrap_or(face))
                            .unwrap()
                            .outer_wire(),
                    )
                    .unwrap();
                assert_eq!(wire.edges().len(), 5, "the bottom edge split");
            }
        }
    }
}
