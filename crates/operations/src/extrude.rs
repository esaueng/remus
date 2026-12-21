// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Linear extrusion of faces along a direction vector.
//!
//! Supports both planar and NURBS profile faces. For NURBS faces, the
//! extrusion translates all control points, preserving the exact surface
//! representation for both caps.

use remus_math::compact_sort::CollectBTreeSet;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::tolerance::Tolerance;

/// Default tessellation deflection for splitting closed edges.
///
/// Used when the operation's public API does not expose a deflection parameter.
/// Matches `DEFAULT_BOOLEAN_DEFLECTION` in `boolean/types.rs`.
pub const DEFAULT_DEFLECTION: f64 = 0.1;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::WireId;
use remus_topology::wire::{OrientedEdge, Wire};

use crate::dot_normal_point;

mod preserve;
pub use preserve::extrude_preserving_curves;

#[derive(Clone, Copy, PartialEq, Eq)]
enum SplinePolicy {
    Recognize,
    Preserve,
}

/// One processed profile wire: the (possibly split) construction inputs and
/// outputs with their source identities.
///
/// `edge_ids`, `top_edge_ids` and `vertical_edge_ids` are parallel to
/// `oriented` (post-split positions). `source_edges` names the pre-split
/// profile edge each position came from — itself for passed-through edges,
/// the closed edge for chord-split pieces. `original_verts` are the raw
/// wire's corner vertices before splitting; a bottom vertex is shared with
/// the profile exactly when its id is in this set (id comparison, never
/// coordinates), otherwise it is a split-new vertex.
pub(crate) struct ExtrudedWire {
    positions: Vec<Point3>,
    oriented: Vec<OrientedEdge>,
    edge_ids: Vec<EdgeId>,
    /// Oriented-start vertices: the shared profile corners, except on
    /// chord-split wires where every position but the seam reuses the
    /// profile's start vertex and the rest are split-new.
    verts: Vec<VertexId>,
    top_verts: Vec<VertexId>,
    top_edge_ids: Vec<EdgeId>,
    vertical_edge_ids: Vec<EdgeId>,
    /// Pre-split profile edge each post-split position came from.
    source_edges: Vec<EdgeId>,
    /// Profile corner vertices before splitting (oriented starts of the raw wire).
    original_verts: Vec<VertexId>,
}

impl ExtrudedWire {
    /// The pre-split profile edge each post-split position came from.
    pub(crate) fn source_edges(&self) -> &[EdgeId] {
        &self.source_edges
    }

    /// The top edge at each post-split position.
    pub(crate) fn top_edge_ids(&self) -> &[EdgeId] {
        &self.top_edge_ids
    }

    /// The bottom (profile) edge at each post-split position.
    pub(crate) fn edge_ids(&self) -> &[EdgeId] {
        &self.edge_ids
    }

    /// The bottom vertex each post-split position's oriented edge starts at.
    pub(crate) fn verts(&self) -> &[VertexId] {
        &self.verts
    }

    /// The top vertex above each entry of [`Self::verts`].
    pub(crate) fn top_verts(&self) -> &[VertexId] {
        &self.top_verts
    }

    /// The vertical edge from each entry of [`Self::verts`] to its top vertex.
    pub(crate) fn vertical_edge_ids(&self) -> &[EdgeId] {
        &self.vertical_edge_ids
    }
}

/// Split closed single-edge wires (e.g. a full circle represented as one
/// NURBS edge with start==end) into multiple edges so that downstream
/// extrusion logic can create proper side faces.
///
/// The `deflection` parameter controls the maximum chord-height deviation
/// for circular/elliptical edges. For NURBS curves, the control polygon
/// bounding box is used to estimate the characteristic radius.
///
/// If no splitting is needed, returns the original edges unchanged.
///
/// # Errors
///
/// Returns an error if edge lookup fails.
pub fn maybe_split_closed_wire(
    topo: &mut Topology,
    oriented: &[OrientedEdge],
    tol: f64,
    deflection: f64,
) -> Result<Vec<OrientedEdge>, crate::OperationsError> {
    maybe_split_closed_wire_with(
        topo, oriented, tol, deflection, /*pass_through_circles=*/ false,
    )
}

/// Internal variant that lets the caller opt in to passing closed circle /
/// ellipse / NURBS-recognized-as-circle edges through unsplit. The basic
/// extrude path uses this so the side face can be built as a true analytic
/// cylinder (matching the exact π·r²·h), while sweep / complexExtrude /
/// twist still split — they apply per-edge profiles that don't work on a
/// single closed-curve edge.
pub(crate) fn maybe_split_closed_wire_with(
    topo: &mut Topology,
    oriented: &[OrientedEdge],
    tol: f64,
    deflection: f64,
    pass_through_circles: bool,
) -> Result<Vec<OrientedEdge>, crate::OperationsError> {
    maybe_split_closed_wire_with_sources(topo, oriented, tol, deflection, pass_through_circles)
        .map(|split| split.into_iter().map(|(edge, _)| edge).collect())
}

/// [`maybe_split_closed_wire_with`], additionally reporting the pre-split
/// profile edge each returned edge came from.
///
/// A passed-through edge reports itself; each chord-split piece reports the
/// closed edge it was cut from. The extrusion history builder uses this —
/// and nothing else — to attribute split pieces to their source edge, so a
/// closed profile's subdivision never depends on allocation order or
/// coordinate matching.
pub(crate) fn maybe_split_closed_wire_with_sources(
    topo: &mut Topology,
    oriented: &[OrientedEdge],
    tol: f64,
    deflection: f64,
    pass_through_circles: bool,
) -> Result<Vec<(OrientedEdge, EdgeId)>, crate::OperationsError> {
    let mut result = Vec::with_capacity(oriented.len() * 4);
    for oe in oriented {
        let edge = topo.edge(oe.edge())?;
        if edge.start() == edge.end()
            && !(pass_through_circles && curve_is_analytic_circle(edge.curve()))
        {
            let n = closed_edge_segments(edge.curve(), deflection);
            let split_edges = split_closed_edge(topo, oe.edge(), n, tol)?;
            for se in split_edges {
                result.push((OrientedEdge::new(se, oe.is_forward()), oe.edge()));
            }
        } else {
            result.push((*oe, oe.edge()));
        }
    }
    Ok(result)
}

/// Whether a closed edge's curve is a Circle, Ellipse, or a rational
/// NURBS recognized as one of those — i.e., something the extrude path
/// can convert into an exact analytic cylinder/NURBS-of-revolution side
/// face without polyline-ing.
fn curve_is_analytic_circle(curve: &EdgeCurve) -> bool {
    let tol = Tolerance::new().linear;
    match curve {
        // A hyperbola or parabola is unbounded and never closed, so it can
        // never be a closed analytic ring for the extrude side-wall path.
        EdgeCurve::Line | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => false,
        EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) => true,
        EdgeCurve::NurbsCurve(nc) => matches!(
            remus_geometry::convert::recognize_curve(nc, tol * 100.0),
            remus_geometry::convert::RecognizedCurve::Circle { .. }
                | remus_geometry::convert::RecognizedCurve::Ellipse { .. }
        ),
    }
}

/// Both full-turn and composite circular holes need the same cap winding.
/// Only a single closed circle also needs the unsplit wall path.
fn wire_has_circular_edge(
    topo: &Topology,
    wire: WireId,
    policy: SplinePolicy,
) -> Result<bool, crate::OperationsError> {
    let tol = Tolerance::new().linear;
    for oe in topo.wire(wire)?.edges() {
        let edge = topo.edge(oe.edge())?;
        let circular = match edge.curve() {
            EdgeCurve::Circle(_) => true,
            EdgeCurve::NurbsCurve(_) if policy == SplinePolicy::Preserve => false,
            EdgeCurve::NurbsCurve(nc) => matches!(
                remus_geometry::convert::recognize_curve(nc, tol * 100.0),
                remus_geometry::convert::RecognizedCurve::Circle { .. }
            ),
            EdgeCurve::Line
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::Hyperbola(_) => false,
        };
        if circular {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Compute the number of segments for splitting a closed edge based on
/// the chord-height deviation bound.
///
/// For circles, uses the exact radius. For ellipses, uses the semi-major
/// axis (conservative — highest curvature). For NURBS curves, estimates
/// a characteristic radius from the control polygon bounding box diagonal.
fn closed_edge_segments(curve: &EdgeCurve, deflection: f64) -> usize {
    use std::f64::consts::TAU;
    match curve {
        EdgeCurve::Circle(c) => {
            // Constant curvature: the chord formula is exact, so skip the
            // curvature floor that the convenience wrapper applies.
            remus_math::chord::segments_for_chord_deviation_with_angle(
                c.radius(),
                TAU,
                deflection,
                remus_math::chord::DEFAULT_ANGULAR_TOL,
                0.0,
                false,
            )
        }
        EdgeCurve::Ellipse(e) => {
            remus_math::chord::segments_for_chord_deviation(e.semi_major(), TAU, deflection)
        }
        EdgeCurve::NurbsCurve(nc) => {
            // Estimate characteristic radius from control polygon bounding box.
            let pts = nc.control_points();
            if pts.len() < 2 {
                return 8;
            }
            let (mut min_x, mut min_y, mut min_z) = (f64::MAX, f64::MAX, f64::MAX);
            let (mut max_x, mut max_y, mut max_z) = (f64::MIN, f64::MIN, f64::MIN);
            for p in pts {
                min_x = min_x.min(p.x());
                min_y = min_y.min(p.y());
                min_z = min_z.min(p.z());
                max_x = max_x.max(p.x());
                max_y = max_y.max(p.y());
                max_z = max_z.max(p.z());
            }
            let dx = max_x - min_x;
            let dy = max_y - min_y;
            let dz = max_z - min_z;
            let diag = (dx * dx + dy * dy + dz * dz).sqrt();
            // Use half the diagonal as a conservative radius estimate.
            let radius_est = diag / 2.0;
            remus_math::chord::segments_for_chord_deviation(radius_est, TAU, deflection)
        }
        // Lines can't be closed with start==end in a meaningful way;
        // split_closed_edge already returns early for them. The same is
        // true of the unbounded conics, which never close at all.
        EdgeCurve::Line | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => 8,
    }
}

/// Split a closed edge (start==end) into `n` sub-edges by evaluating the
/// curve at evenly-spaced parameter values and creating new vertices/edges.
///
/// # Errors
///
/// Returns an error if edge lookup fails.
pub fn split_closed_edge(
    topo: &mut Topology,
    edge_id: EdgeId,
    n: usize,
    tol: f64,
) -> Result<Vec<EdgeId>, crate::OperationsError> {
    let edge = topo.edge(edge_id)?;
    let start_vid = edge.start();
    let curve = edge.curve().clone();

    let (u0, u1) = match &curve {
        EdgeCurve::NurbsCurve(nc) => nc.domain(),
        EdgeCurve::Circle(_) => (0.0, std::f64::consts::TAU),
        EdgeCurve::Ellipse(_) => (0.0, std::f64::consts::TAU),
        // Lines can't be closed with start==end in a meaningful way, and an
        // unbounded conic branch never closes either — there is nothing to
        // split, so the edge is returned whole rather than being cut at
        // invented parameters.
        EdgeCurve::Line | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
            return Ok(vec![edge_id]);
        }
    };

    let evaluate = |u: f64| -> Point3 {
        match &curve {
            EdgeCurve::NurbsCurve(nc) => nc.evaluate(u),
            EdgeCurve::Circle(c) => c.evaluate(u),
            EdgeCurve::Ellipse(e) => e.evaluate(u),
            // Line and the unbounded conics were handled above (early
            // return), so these arms are unreachable.
            EdgeCurve::Line | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
                Point3::new(0.0, 0.0, 0.0)
            }
        }
    };

    let mut new_vids = Vec::with_capacity(n);
    new_vids.push(start_vid);
    for i in 1..n {
        #[allow(clippy::cast_precision_loss)]
        let u = u0 + (u1 - u0) * (i as f64) / (n as f64);
        let pt = evaluate(u);
        let vid = topo.add_vertex(Vertex::new(pt, tol));
        new_vids.push(vid);
    }

    // Create sub-edges, each as a Line between adjacent split vertices.
    // (The extrusion side faces only need vertex positions; the curve
    // representation for the side quad doesn't need to be exact.)
    let mut edge_ids = Vec::with_capacity(n);
    for i in 0..n {
        let v_start = new_vids[i];
        let v_end = new_vids[(i + 1) % n];
        // For the first segment start vertex, reuse the original.
        // For the last segment end vertex, wrap to the original start.
        let v_end_actual = if i == n - 1 { start_vid } else { v_end };
        let eid = topo.add_edge(Edge::new(v_start, v_end_actual, EdgeCurve::Line));
        edge_ids.push(eid);
    }

    Ok(edge_ids)
}

/// Sample points along a wire's oriented edges for winding detection.
///
/// Walking only the wire vertices is unreliable for wires with fewer than
/// three distinct vertices — notably a two-edge loop of one curved arc plus
/// one closing line (a half-ellipse or half-circle), whose two endpoints are
/// collinear and give the Newell normal zero signed area. Sampling the
/// interior of each curved edge (via its trimmed domain) yields a
/// non-degenerate polygon that captures the true winding, so the side-face
/// outward-normal heuristic in [`side_face_surface`] orients correctly.
fn winding_sample_points(
    topo: &Topology,
    oriented: &[OrientedEdge],
) -> Result<Vec<Point3>, crate::OperationsError> {
    let mut pts = Vec::with_capacity(oriented.len() * 3);
    for oe in oriented {
        let edge = topo.edge(oe.edge())?;
        let p_start = topo.vertex(edge.start())?.point();
        let p_end = topo.vertex(edge.end())?.point();
        let curve = edge.curve();
        // Sample fractions along the natural edge direction. Reverse them
        // when the edge is traversed backward so the polygon is walked in
        // wire order. Lines add only their endpoint; curved edges add
        // interior samples so the arc's bulge contributes signed area.
        let fracs: &[f64] = match curve {
            EdgeCurve::Line => &[0.0],
            _ => &[0.0, 0.25, 0.5, 0.75],
        };
        let (d0, d1) = crate::authoritative_edge_domain(edge, "extrude profile-winding sampling")?;
        for &f in fracs {
            let f = if oe.is_forward() { f } else { 1.0 - f };
            let t = d0 + (d1 - d0) * f;
            pts.push(curve.evaluate_with_endpoints(t, p_start, p_end));
        }
    }
    Ok(pts)
}

fn validated_edge_tolerance(
    topo: &Topology,
    edge: &Edge,
    label: &str,
) -> Result<f64, crate::OperationsError> {
    let start_tolerance = topo.vertex(edge.start())?.tolerance();
    let end_tolerance = topo.vertex(edge.end())?.tolerance();
    let edge_tolerance = edge.tolerance();
    if !start_tolerance.is_finite()
        || start_tolerance < 0.0
        || !end_tolerance.is_finite()
        || end_tolerance < 0.0
        || edge_tolerance.is_some_and(|value| !value.is_finite() || value < 0.0)
    {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!(
                "{label} has invalid tolerance authority (start {start_tolerance}, end \
                 {end_tolerance}, edge {edge_tolerance:?})"
            ),
        });
    }
    Ok(edge.effective_tolerance(start_tolerance.max(end_tolerance)))
}

/// Read authority after [`normalize_profile_wire_domains`] has established
/// the public raw-wire compatibility boundary.
fn source_curve_domain(edge: &Edge, label: &str) -> Result<(f64, f64), crate::OperationsError> {
    crate::authoritative_edge_domain(edge, label)
}

fn normalize_profile_wire_domains(
    topo: &mut Topology,
    wire_id: WireId,
) -> Result<(), crate::OperationsError> {
    let edge_ids: Vec<EdgeId> = topo
        .wire(wire_id)?
        .edges()
        .iter()
        .map(OrientedEdge::edge)
        .collect();
    for edge_id in edge_ids {
        crate::normalize_legacy_edge_domain(topo, edge_id, "extrude raw profile edge")?;
    }
    Ok(())
}

fn reversed_curve_trim(curve: &EdgeCurve, trim: (f64, f64)) -> (f64, f64) {
    match curve {
        EdgeCurve::NurbsCurve(nurbs) => {
            let knots = nurbs.knots();
            let span = knots[0] + knots[knots.len() - 1];
            (span - trim.1, span - trim.0)
        }
        EdgeCurve::Line => (0.0, 1.0),
        EdgeCurve::Circle(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => (-trim.1, -trim.0),
    }
}

fn certify_curve_authority(
    curve: &EdgeCurve,
    trim: (f64, f64),
    expected_start: Point3,
    expected_midpoint: Point3,
    expected_end: Point3,
    tolerance: f64,
    label: &str,
) -> Result<(), crate::OperationsError> {
    for (site, parameter, expected) in [
        ("start", trim.0, expected_start),
        ("midpoint", f64::midpoint(trim.0, trim.1), expected_midpoint),
        ("end", trim.1, expected_end),
    ] {
        let actual = curve.evaluate_with_endpoints(parameter, expected_start, expected_end);
        let residual = (actual - expected).length();
        if !residual.is_finite() || residual > tolerance {
            return Err(crate::OperationsError::InvalidInput {
                reason: format!(
                    "{label} {site} misses its parameter-authority oracle by {residual} \
                     (tolerance {tolerance})"
                ),
            });
        }
    }
    Ok(())
}

/// Extract vertices, create offset (top) vertices and edges for a wire.
///
/// Returns the processed wire with per-position source identities for the
/// extrusion history builder.
fn extrude_wire_vertices_with(
    topo: &mut Topology,
    wire_id: WireId,
    offset: Vec3,
    pass_through_circles: bool,
) -> Result<ExtrudedWire, crate::OperationsError> {
    let tol = Tolerance::new();
    let wire = topo.wire(wire_id)?;
    let original_oriented: Vec<_> = wire.edges().to_vec();

    // Check for closed single-edge wires (e.g. a full circle) and split them
    // into multiple edges so that the extrusion can create proper side faces.
    // Closed circles/ellipses (incl. NURBS-recognized ones) optionally pass
    // through unsplit when the caller can build analytic side faces: the outer
    // wire always does, and a single-circle inner (hole) wire does too (one
    // exact wall — see `wire_has_circular_edge`).
    let split = maybe_split_closed_wire_with_sources(
        topo,
        &original_oriented,
        tol.linear,
        DEFAULT_DEFLECTION,
        pass_through_circles,
    )?;
    let mut oriented = Vec::with_capacity(split.len());
    let mut source_edges = Vec::with_capacity(split.len());
    for (edge, source) in split {
        oriented.push(edge);
        source_edges.push(source);
    }
    let mut original_verts = Vec::with_capacity(original_oriented.len());
    for oe in &original_oriented {
        let edge = topo.edge(oe.edge())?;
        original_verts.push(oe.oriented_start(edge));
    }

    let mut verts: Vec<VertexId> = Vec::with_capacity(oriented.len());
    for oe in &oriented {
        let edge = topo.edge(oe.edge())?;
        let vid = oe.oriented_start(edge);
        verts.push(vid);
    }

    let n = verts.len();

    let vertex_data: Vec<(Point3, f64)> = verts
        .iter()
        .map(|&vid| {
            let vertex = topo.vertex(vid)?;
            let tolerance = vertex.tolerance();
            if !tolerance.is_finite() || tolerance < 0.0 {
                return Err(crate::OperationsError::InvalidInput {
                    reason: format!("extrude profile vertex has invalid tolerance {tolerance}"),
                });
            }
            Ok((vertex.point(), tolerance))
        })
        .collect::<Result<_, crate::OperationsError>>()?;
    let positions: Vec<Point3> = vertex_data.iter().map(|(point, _)| *point).collect();

    let edge_ids: Vec<EdgeId> = oriented
        .iter()
        .map(remus_topology::wire::OrientedEdge::edge)
        .collect();

    // Preflight every translated nonlinear edge before allocating any top
    // topology. Translation preserves the source parameterization; reversing
    // the curve for a backward wire use remaps the interval exactly.
    let mut top_plans = Vec::with_capacity(n);
    for i in 0..n {
        let next = (i + 1) % n;
        let bottom_edge = topo.edge(edge_ids[i])?;
        let bottom_curve = bottom_edge.curve().clone();
        let authority_tolerance = validated_edge_tolerance(topo, bottom_edge, "extrude edge")?;
        let source_trim = if matches!(bottom_curve, EdgeCurve::Line) {
            None
        } else {
            Some(source_curve_domain(bottom_edge, "extrude source edge")?)
        };
        let mut top_curve = translate_edge_curve(&bottom_curve, offset)?;
        // The top edge's stored vertices (top_verts[i], top_verts[next]) follow
        // wire-traversal order. For a reversed edge those are swapped relative
        // to the curve's parameterization, so a periodic curve (ellipse/circle)
        // would resolve to the complementary sub-arc — and a NURBS curve's
        // endpoints would not match the stored vertices. Reverse the
        // translated curve's parameterization so it stays consistent.
        let top_trim = if oriented[i].is_forward() {
            source_trim
        } else {
            top_curve = reverse_edge_curve(&top_curve)?;
            source_trim.map(|range| reversed_curve_trim(&bottom_curve, range))
        };
        if let (Some(source_range), Some(top_range)) = (source_trim, top_trim) {
            let source_midpoint = bottom_curve.evaluate_with_endpoints(
                f64::midpoint(source_range.0, source_range.1),
                topo.vertex(bottom_edge.start())?.point(),
                topo.vertex(bottom_edge.end())?.point(),
            );
            certify_curve_authority(
                &top_curve,
                top_range,
                positions[i] + offset,
                source_midpoint + offset,
                positions[next] + offset,
                authority_tolerance,
                "translated extrude edge",
            )?;
        }
        top_plans.push((top_curve, top_trim, bottom_edge.tolerance()));
    }

    let top_verts: Vec<VertexId> = vertex_data
        .iter()
        .map(|(point, tolerance)| topo.add_vertex(Vertex::new(*point + offset, *tolerance)))
        .collect();

    let mut top_edge_ids = Vec::with_capacity(n);
    for (i, (top_curve, top_trim, edge_tolerance)) in top_plans.into_iter().enumerate() {
        let next = (i + 1) % n;
        let mut top_edge =
            Edge::with_tolerance(top_verts[i], top_verts[next], top_curve, edge_tolerance);
        top_edge.set_trim(top_trim);
        top_edge
            .strict_domain()
            .map_err(|error| crate::OperationsError::InvalidInput {
                reason: format!("translated extrude edge has invalid parameter authority: {error}"),
            })?;
        let top_edge = topo.add_edge(top_edge);
        top_edge_ids.push(top_edge);
    }

    let mut vertical_edge_ids = Vec::with_capacity(n);
    for i in 0..n {
        let vert_edge = topo.add_edge(Edge::new(verts[i], top_verts[i], EdgeCurve::Line));
        vertical_edge_ids.push(vert_edge);
    }

    Ok(ExtrudedWire {
        positions,
        oriented,
        edge_ids,
        verts,
        top_verts,
        top_edge_ids,
        vertical_edge_ids,
        source_edges,
        original_verts,
    })
}

/// Build the appropriate `FaceSurface` for a side face created by extruding
/// the given edge curve along the offset direction.
///
/// - `Line` edges produce planar faces.
/// - Circles swept along their normal produce cylinders. Oblique sweeps
///   retain the exact circular section as a rational ruled surface.
/// - `NurbsCurve` and `Ellipse` edges produce ruled NURBS surfaces
///   interpolating between the bottom and translated-top curves.
///
/// Returns `(surface, is_reversed)` — `is_reversed` is `true` when the
/// surface's native normal points inward and the face needs flipping.
fn side_face_surface(
    topo: &Topology,
    edge_use: OrientedEdge,
    (p0, p1): (Point3, Point3),
    offset: Vec3,
    outer_is_cw: bool,
    plane_normal: Option<Vec3>,
    policy: SplinePolicy,
) -> Result<(FaceSurface, bool), crate::OperationsError> {
    let edge = topo.edge(edge_use.edge())?;
    let curve = edge.curve();
    let trim = edge.trim();
    match curve {
        EdgeCurve::Line => {
            let edge_dir = p1 - p0;
            let normal = if outer_is_cw {
                offset.cross(edge_dir)
            } else {
                edge_dir.cross(offset)
            }
            .normalize()
            .unwrap_or(Vec3::new(1.0, 0.0, 0.0));
            let d = dot_normal_point(normal, p0);
            Ok((FaceSurface::Plane { normal, d }, false))
        }
        EdgeCurve::Circle(c) => circular_side(
            topo,
            edge_use,
            (c.center(), c.normal(), c.radius()),
            offset,
            outer_is_cw,
            |start, end| Ok(remus_geometry::convert::circle_to_nurbs(c, start, end)?),
        ),
        EdgeCurve::NurbsCurve(nc) if policy == SplinePolicy::Preserve => {
            // S(u,v) = C(v) + u * offset. The surface normal is offset
            // cross tangent, opposite the outward normal for an increasing
            // CCW traversal. A secant may point against the local tangent.
            let (a, b) = source_curve_domain(edge, "extrude spline wall")?;
            let increasing = edge_use.is_forward() == (b > a);
            let surface = ruled_nurbs_surface(nc, offset)?;
            Ok((FaceSurface::Nurbs(surface), increasing != outer_is_cw))
        }
        EdgeCurve::NurbsCurve(nc) => {
            if let remus_geometry::convert::RecognizedCurve::Circle {
                center,
                normal,
                radius,
            } = remus_geometry::convert::recognize_curve(nc, Tolerance::new().linear * 100.0)
            {
                // Keep the original parameterization and exact trim of a spline
                // that wasn't normalized to an analytic circle.
                return circular_side(
                    topo,
                    edge_use,
                    // The fitted axis can tilt by more than the angular
                    // tolerance after placement. The cap plane owns both
                    // sweep clearance and axial classification.
                    (center, plane_normal.unwrap_or(normal), radius),
                    offset,
                    outer_is_cw,
                    |start, end| {
                        Ok(remus_math::surfaces::SweptCurve::Nurbs(nc.clone())
                            .to_nurbs(start, end)?)
                    },
                );
            }
            let surface = ruled_nurbs_surface(nc, offset)?;
            let reversed = nurbs_needs_reversal(&surface, p0, p1, offset, outer_is_cw);
            Ok((FaceSurface::Nurbs(surface), reversed))
        }
        // An unbounded conic sweeps an exact surface of extrusion. Until
        // `FaceSurface` carries that variant, build it from the arc's exact
        // rational-Bezier form (`{hyperbola,parabola}_to_nurbs` are the
        // 3-control-point conic constructions, not sampled fits) and rule
        // that along the offset. The geometry is exact, and — unlike a
        // chord fallback — the side face meets the caps at the same
        // boundary the trimmed arc has.
        c @ (EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_)) => {
            let (t_start, t_end) = trim.ok_or_else(|| crate::OperationsError::InvalidInput {
                reason: "extrude conic side construction requires an authoritative edge domain"
                    .into(),
            })?;
            let (lo, hi) = (t_start.min(t_end), t_start.max(t_end));
            let nc = open_conic_to_nurbs(c, lo, hi)?;
            let surface = ruled_nurbs_surface(&nc, offset)?;
            let reversed = nurbs_needs_reversal(&surface, p0, p1, offset, outer_is_cw);
            Ok((FaceSurface::Nurbs(surface), reversed))
        }
        EdgeCurve::Ellipse(ell) => {
            // Build the swept side from the edge's TRIMMED arc, not the full
            // ellipse. `ellipse_to_nurbs(full)` ignores the edge's start/end
            // trim, so a ruled surface over it sweeps the whole ellipse and
            // over-counts volume (#869). Recover the arc's angular domain from
            // the edge endpoints and build the rational-quadratic NURBS over
            // just that span (geometry's arc converter is exact at the arc
            // endpoints, so the side and planar cap share the boundary).
            let (t_start, t_end) = trim.ok_or_else(|| crate::OperationsError::InvalidInput {
                reason: "extrude ellipse side construction requires an authoritative edge domain"
                    .into(),
            })?;
            let nc =
                remus_geometry::convert::ellipse_to_nurbs(ell, t_start, t_end).map_err(|e| {
                    crate::OperationsError::InvalidInput {
                        reason: format!("ellipse_to_nurbs failed: {e}"),
                    }
                })?;
            let surface = ruled_nurbs_surface(&nc, offset)?;
            let reversed = nurbs_needs_reversal(&surface, p0, p1, offset, outer_is_cw);
            Ok((FaceSurface::Nurbs(surface), reversed))
        }
    }
}

/// A right circular cylinder contains the swept rims only for an axial
/// sweep. Compare the sine directly: the cosine rounds to one even for
/// resolvable tilts. Bound the departure across the rim in model units too.
fn circular_side(
    topo: &Topology,
    edge_use: OrientedEdge,
    (center, normal, radius): (Point3, Vec3, f64),
    offset: Vec3,
    outer_is_cw: bool,
    make_rim: impl FnOnce(f64, f64) -> Result<remus_math::nurbs::NurbsCurve, crate::OperationsError>,
) -> Result<(FaceSurface, bool), crate::OperationsError> {
    let tol = Tolerance::new();
    let axis = offset.normalize()?;
    let sine = normal.cross(axis).length();
    if sine <= tol.angular && radius * sine <= tol.linear {
        let cyl = remus_math::surfaces::CylindricalSurface::new(center, axis, radius)?;
        // The tangent follows the stored trim. A nonuniform rational arc's
        // parameter midpoint need not be its geometric midpoint.
        let (mid, tangent) = traced_span_frame(topo, edge_use.edge())?;
        let expected = if edge_use.is_forward() == outer_is_cw {
            offset.cross(tangent)
        } else {
            tangent.cross(offset)
        };
        let to_pt = mid - center;
        let radial = to_pt - cyl.axis() * cyl.axis().dot(to_pt);
        return Ok((FaceSurface::Cylinder(cyl), radial.dot(expected) < 0.0));
    }
    if normal.dot(offset).abs() <= tol.linear {
        return Err(crate::OperationsError::Unsupported {
            operation: "extrude",
            reason: "circular profile sweep must clear its plane".into(),
        });
    }
    let (start, end) = source_curve_domain(topo.edge(edge_use.edge())?, "extrude circular side")?;
    let rim = make_rim(start, end)?;
    let wall = ruled_nurbs_surface(&rim, offset)?;
    // The equal weight rows give S(u,v) = rim(v) + u * offset. Its
    // du × dv opposes tangent × offset for a forward CCW use. Either
    // reversal (edge use or material side) toggles that sign.
    Ok((
        FaceSurface::Nurbs(wall),
        edge_use.is_forward() != outer_is_cw,
    ))
}

/// The point and traversal tangent at the middle of an edge's parameter
/// span, from its start vertex to its end vertex. The caller then applies
/// the wire's oriented-edge direction. A profile edge without parameter authority (raw construction,
/// such as a primitive's rim) is read through the named reconstruction
/// adapter, the counter-clockwise span an untrimmed conic edge follows.
fn traced_span_frame(
    topo: &Topology,
    edge_id: EdgeId,
) -> Result<(Point3, Vec3), crate::OperationsError> {
    let edge = topo.edge(edge_id)?;
    let start = topo.vertex(edge.start())?.point();
    let end = topo.vertex(edge.end())?.point();
    let (t0, t1) = edge
        .strict_domain()
        .unwrap_or_else(|_| edge.curve().reconstruct_domain_from_endpoints(start, end));
    let midpoint = f64::midpoint(t0, t1);
    let point = edge.curve().evaluate_with_endpoints(midpoint, start, end);
    let tangent = edge.curve().tangent_with_endpoints(midpoint, start, end);
    let tangent = if t1 >= t0 { tangent } else { -tangent };
    Ok((point, tangent))
}

/// Check if the ruled NURBS surface's native normal disagrees with the
/// expected outward direction for this side face.
fn nurbs_needs_reversal(
    surface: &NurbsSurface,
    p0: Point3,
    p1: Point3,
    offset: Vec3,
    outer_is_cw: bool,
) -> bool {
    let (u_lo, u_hi) = surface.domain_u();
    let (v_lo, v_hi) = surface.domain_v();
    let u_mid = 0.5 * (u_lo + u_hi);
    let v_mid = 0.5 * (v_lo + v_hi);
    let Ok(native) = surface.normal(u_mid, v_mid) else {
        return false;
    };

    // For an open arc the original "edge_dir.cross(offset)" formula gives the
    // expected outward direction. For a closed loop p0 == p1 — edge_dir
    // collapses to zero, the cross product is zero, and the dot test below
    // becomes useless (always false). Sample the bottom curve at a second
    // point and use the secant as the local edge direction instead, so
    // closed ellipse / NURBS-circle extrusions get the correct outward
    // orientation.
    let edge_dir = p1 - p0;
    let edge_dir = if edge_dir.length_squared() > 1e-20 {
        edge_dir
    } else {
        // Sample two points on the bottom curve a short parameter apart
        // and take their difference as the tangent direction.
        let v_next = if v_mid + 0.01 * (v_hi - v_lo) < v_hi {
            v_mid + 0.01 * (v_hi - v_lo)
        } else {
            v_mid - 0.01 * (v_hi - v_lo)
        };
        let p_mid = surface.evaluate(u_lo, v_mid);
        let p_next = surface.evaluate(u_lo, v_next);
        p_next - p_mid
    };
    let expected = if outer_is_cw {
        offset.cross(edge_dir)
    } else {
        edge_dir.cross(offset)
    };
    if expected.length_squared() < 1e-20 {
        return false;
    }
    native.dot(expected) < 0.0
}

/// Build a ruled NURBS surface by linearly interpolating between a bottom
/// NURBS curve and its translated copy (top curve).
///
/// The result has degree `(1, curve_degree)`, with the original curve at
/// `u=0` and the translated curve at `u=1`.
fn ruled_nurbs_surface(
    nc: &remus_math::nurbs::curve::NurbsCurve,
    offset: Vec3,
) -> Result<NurbsSurface, crate::OperationsError> {
    let bottom_cps: Vec<Point3> = nc.control_points().to_vec();
    let top_cps: Vec<Point3> = bottom_cps.iter().map(|&p| p + offset).collect();
    let weights_row: Vec<f64> = nc.weights().to_vec();

    // Surface rows = u-direction (extrusion: 2 rows, degree 1)
    // Surface cols = v-direction (curve: n control points, original degree)
    NurbsSurface::new(
        1,                        // linear in extrusion direction (u = rows)
        nc.degree(),              // curve degree (v = columns)
        vec![0.0, 0.0, 1.0, 1.0], // clamped linear knot vector for 2 rows
        nc.knots().to_vec(),      // curve knot vector for columns
        vec![bottom_cps, top_cps],
        vec![weights_row.clone(), weights_row],
    )
    .map_err(crate::OperationsError::Math)
}

/// Recognize spline-encoded profile edges back to their analytic form,
/// in place.
///
/// 2D drawing pipelines ship corner-treated profiles as B-splines: a chamfer
/// segment and the corner-trimmed remainders of straight runs arrive as
/// degree-N NURBS even though they are exact lines, and fillet arcs can
/// arrive as rational splines. Extruding those emits ruled-NURBS side walls
/// for geometry that is exactly planar/cylindrical, and every downstream
/// boolean against the prism degrades (the snap-clip relief cut fell to a
/// mesh fallback purely because its clip walls were spline-encoded). The
/// caps' wires and the wall builder all read the same edges, so rewriting
/// the curve in place fixes every consumer at once.
fn normalize_profile_wire_curves(
    topo: &mut Topology,
    wire_id: WireId,
    tol: f64,
) -> Result<(), crate::OperationsError> {
    let edge_ids: Vec<remus_topology::edge::EdgeId> = topo
        .wire(wire_id)?
        .edges()
        .iter()
        .map(remus_topology::wire::OrientedEdge::edge)
        .collect();
    let mut replacements = Vec::new();
    for eid in edge_ids {
        let edge = topo.edge(eid)?;
        let EdgeCurve::NurbsCurve(nc) = edge.curve() else {
            continue;
        };
        let authority_tolerance = validated_edge_tolerance(topo, edge, "extrude profile edge")?;
        let s3 = topo.vertex(edge.start())?.point();
        let e3 = topo.vertex(edge.end())?.point();
        let source_range = source_curve_domain(edge, "extrude profile NURBS")?;
        let (d0, d1) = nc.domain();
        let a3 = nc.evaluate(d0);
        let b3 = nc.evaluate(d1);
        let mid3 = nc.evaluate(f64::midpoint(d0, d1));
        // Only convert when the spline's own endpoints coincide with the edge
        // vertices (either order) — anything else is a malformed profile this
        // pass must not reinterpret.
        let fwd = (a3 - s3).length() <= tol && (b3 - e3).length() <= tol;
        let rev = (a3 - e3).length() <= tol && (b3 - s3).length() <= tol;
        if !fwd && !rev {
            continue;
        }
        let new_curve = match remus_geometry::convert::recognize_curve(nc, tol * 100.0) {
            remus_geometry::convert::RecognizedCurve::Line { .. }
                if (s3 - e3).length() > tol && nurbs_control_polygon_is_linear(nc, a3, b3, tol) =>
            {
                Some(EdgeCurve::Line)
            }
            remus_geometry::convert::RecognizedCurve::Circle {
                center,
                normal,
                radius,
            } if nurbs_is_quadratic_circle(nc, center, normal, radius, tol) => {
                // Edges store arcs in the CCW convention: the span from the
                // START vertex to the END vertex runs counter-clockwise about
                // the curve normal. Pick the normal sign that puts the spline's
                // own midpoint on the CCW span from the start VERTEX (using the
                // curve-ordered endpoints, which lie exactly on the curve), or
                // an open arc would flip to its complement.
                let is_closed = (s3 - e3).length() <= tol;
                let n = if is_closed {
                    normal
                } else {
                    let (from, to) = if fwd { (a3, b3) } else { (b3, a3) };
                    let u = from - center;
                    let v = to - center;
                    let m = mid3 - center;
                    let ang = |w: Vec3| -> f64 {
                        u.cross(w)
                            .dot(normal)
                            .atan2(u.dot(w))
                            .rem_euclid(std::f64::consts::TAU)
                    };
                    let span = ang(v);
                    let mid_a = ang(m);
                    // Small buffer: for a near-full arc the midpoint's angle
                    // approaches the span itself and must not flip on rounding.
                    if span > 1e-12 && mid_a <= span + 1e-9 {
                        normal
                    } else {
                        -normal
                    }
                };
                remus_math::curves::Circle3D::new(center, n, radius)
                    .ok()
                    .map(EdgeCurve::Circle)
            }
            _ => None,
        };
        if let Some(c) = new_curve {
            let new_trim = match &c {
                EdgeCurve::Line => None,
                EdgeCurve::Circle(circle) => {
                    let source_midpoint =
                        nc.evaluate(f64::midpoint(source_range.0, source_range.1));
                    let start_parameter = circle.project(s3);
                    let range = if (s3 - e3).length() <= authority_tolerance {
                        let source_tangent = nc
                            .tangent(source_range.0)
                            .map_err(crate::OperationsError::Math)?;
                        let direction: f64 =
                            if circle.tangent(start_parameter).dot(source_tangent) >= 0.0 {
                                1.0
                            } else {
                                -1.0
                            };
                        (
                            start_parameter,
                            direction.mul_add(std::f64::consts::TAU, start_parameter),
                        )
                    } else {
                        let positive_span = (circle.project(e3) - start_parameter)
                            .rem_euclid(std::f64::consts::TAU);
                        let positive = (start_parameter, start_parameter + positive_span);
                        let negative = (
                            start_parameter,
                            (positive_span - std::f64::consts::TAU).mul_add(1.0, start_parameter),
                        );
                        let residual = |range: (f64, f64)| {
                            (circle.evaluate(f64::midpoint(range.0, range.1)) - source_midpoint)
                                .length()
                        };
                        if residual(positive) <= residual(negative) {
                            positive
                        } else {
                            negative
                        }
                    };
                    certify_curve_authority(
                        &c,
                        range,
                        s3,
                        source_midpoint,
                        e3,
                        authority_tolerance,
                        "recognized extrude circle",
                    )?;
                    Some(range)
                }
                EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_)
                | EdgeCurve::NurbsCurve(_) => {
                    return Err(crate::OperationsError::InvalidInput {
                        reason: "extrude profile recognition produced an unexpected curve type"
                            .into(),
                    });
                }
            };
            let mut probe =
                Edge::with_tolerance(edge.start(), edge.end(), c.clone(), edge.tolerance());
            probe.set_trim(new_trim);
            probe
                .strict_domain()
                .map_err(|error| crate::OperationsError::InvalidInput {
                    reason: format!(
                        "recognized extrude profile has invalid parameter authority: {error}"
                    ),
                })?;
            replacements.push((eid, c, new_trim));
        }
    }
    for (eid, curve, trim) in replacements {
        let edge = topo.edge_mut(eid)?;
        edge.set_curve(curve);
        edge.set_trim(trim);
    }
    Ok(())
}

/// Prove that the whole rational spline is confined to the candidate line.
///
/// NURBS weights are positive, so the curve lies in the convex hull of its
/// control points. Checking the control polygon therefore covers every
/// parameter value, unlike point sampling.
fn nurbs_control_polygon_is_linear(
    curve: &remus_math::nurbs::curve::NurbsCurve,
    start: Point3,
    end: Point3,
    tol: f64,
) -> bool {
    let Ok(direction) = (end - start).normalize() else {
        return false;
    };
    curve.control_points().iter().all(|&point| {
        let offset = point - start;
        (offset - direction * direction.dot(offset)).length() <= tol
    })
}

/// Conservatively verify the exact rational-quadratic form used for circles.
///
/// Circle NURBS are piecewise quadratic. On each knot span their squared
/// circle residual has degree at most four after clearing the positive
/// rational denominator. Nine checks per span overdetermine that polynomial
/// and, importantly, prevent a high-degree or heavily-knotted curve from
/// hiding excursions between the recognizer's sixteen global samples.
fn nurbs_is_quadratic_circle(
    curve: &remus_math::nurbs::curve::NurbsCurve,
    center: Point3,
    normal: Vec3,
    radius: f64,
    tol: f64,
) -> bool {
    if curve.degree() != 2 || !radius.is_finite() || radius <= tol {
        return false;
    }
    let knots = curve.knots();
    let verification_tol = tol * 10.0;
    knots
        .windows(2)
        .filter(|span| span[1] > span[0])
        .all(|span| {
            (0..=8).all(|i| {
                #[allow(clippy::cast_precision_loss)]
                let parameter = span[0] + (span[1] - span[0]) * (i as f64 / 8.0);
                let offset = curve.evaluate(parameter) - center;
                normal.dot(offset).abs() <= verification_tol
                    && (offset.length() - radius).abs() <= verification_tol
            })
        })
}

/// Extrude a planar face along a direction to produce a solid.
///
/// The extrusion creates a prism-like solid from the face. A reversed copy of
/// the original face becomes the bottom (outward normal pointing opposite to
/// the extrusion direction), an offset copy becomes the top, and rectangular
/// side faces connect them.
///
/// Inner wires alternate hole/island/hole by containment depth. Islands get
/// separate cap faces and outward-facing walls, as disjoint closed material
/// components of the aggregate outer shell (the same representation as a
/// disjoint fuse). They are never cavity shells. Multi-inner profiles use the
/// shared certified reader for line, conic and positive-weight NURBS trims.
/// Invalid or undecided nesting returns a typed unsupported error. Proven
/// boundary crossings, retraced circular arcs and holes outside the outline
/// detected after trim normalization return a typed invalid input error.
///
/// # Errors
///
/// Returns an error if the direction is zero-length, the face is not found,
/// the face surface is unsupported, or a planar profile's curved-boundary
/// winding cannot be qualified within its work budget.
#[allow(clippy::too_many_lines)]
pub fn extrude(
    topo: &mut Topology,
    face: FaceId,
    direction: Vec3,
    distance: f64,
) -> Result<SolidId, crate::OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        extrude_impl(topo, face, direction, distance).map(|(solid, _)| solid)
    })
}

/// The construction record of one extrusion: every result face, edge and
/// vertex traced to the profile entity it was built from.
///
/// The legacy [`extrude`] path builds this record and drops it, so both
/// routes share one allocation order and one geometry. The history routes
/// ([`extrude_with_entity_evolution`], `extrude_journaled`) translate it
/// into face and boundary claims without re-running or re-matching anything.
pub(crate) struct ExtrudeConstruction {
    /// The input profile face (survives the operation).
    pub(crate) profile: FaceId,
    /// Bottom cap: reversed profile at the input plane, sharing the
    /// profile's (possibly split) boundary edges.
    pub(crate) bottom: FaceId,
    /// Top cap: translated copy at the swept plane.
    pub(crate) top: FaceId,
    /// Additional bottom/top caps for disconnected material islands.
    pub(crate) island_caps: Vec<FaceId>,
    /// The processed outer wire with per-position source identities.
    pub(crate) outer: ExtrudedWire,
    /// Outer side faces, parallel to the outer wire's post-split positions.
    pub(crate) outer_sides: Vec<FaceId>,
    /// One entry per hole wire: the processed wire and its side faces
    /// (parallel to that wire's post-split positions).
    pub(crate) holes: Vec<ExtrudedHole>,
}

/// One processed hole wire and the side faces built from it.
pub(crate) struct ExtrudedHole {
    /// The processed hole wire with per-position source identities.
    pub(crate) inner: ExtrudedWire,
    /// Hole-wall side faces, parallel to the wire's post-split positions.
    pub(crate) sides: Vec<FaceId>,
}

pub(crate) fn extrude_impl(
    topo: &mut Topology,
    face: FaceId,
    direction: Vec3,
    distance: f64,
) -> Result<(SolidId, ExtrudeConstruction), crate::OperationsError> {
    extrude_with_policy(topo, face, direction, distance, SplinePolicy::Recognize)
}

#[allow(clippy::too_many_lines)]
fn extrude_with_policy(
    topo: &mut Topology,
    face: FaceId,
    direction: Vec3,
    distance: f64,
    policy: SplinePolicy,
) -> Result<(SolidId, ExtrudeConstruction), crate::OperationsError> {
    let tol = Tolerance::new();

    if !direction.length_squared().is_finite() {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!("extrusion direction must be finite, got {direction:?}"),
        });
    }
    if tol.approx_eq(direction.length_squared(), 0.0) {
        return Err(crate::OperationsError::InvalidInput {
            reason: "extrusion direction is zero-length".into(),
        });
    }

    if !distance.is_finite() {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!("extrusion distance must be finite, got {distance}"),
        });
    }
    if tol.approx_eq(distance, 0.0) {
        return Err(crate::OperationsError::InvalidInput {
            reason: "extrusion distance is zero".into(),
        });
    }

    let face_data = topo.face(face)?;
    let mut input_surface = face_data.surface().clone();
    let mut input_wire_id = face_data.outer_wire();
    let mut inner_wire_ids: Vec<WireId> = face_data.inner_wires().to_vec();
    if policy == SplinePolicy::Preserve {
        preserve::check_profile(topo, face_data, direction * distance)?;
    }
    // Region qualification can refuse before domain normalization. A
    // curve-preserving request can report a proven defect on those very
    // carriers. Keep the legacy nesting refusal for recognition sweeps.
    let regions = match profile_regions(topo, face) {
        Ok(regions) => regions,
        Err(error) if policy == SplinePolicy::Preserve => {
            // The preserving entry point runs inside a transaction. Read
            // the same reconstructed domains as the nesting preflight.
            for wire in std::iter::once(input_wire_id).chain(inner_wire_ids.iter().copied()) {
                normalize_profile_wire_domains(topo, wire)?;
            }
            return Err(nesting::containment_error(topo, face, tol.linear).unwrap_or(error));
        }
        Err(error) => return Err(error),
    };
    let nested = regions.depths.iter().any(|&depth| depth > 0);
    if let FaceSurface::Plane { normal, .. } = input_surface
        && normal.dot(direction * distance).abs() <= tol.linear
    {
        // Refuse before normalizing any source curves or allocating a cap.
        for wire in std::iter::once(input_wire_id).chain(inner_wire_ids.iter().copied()) {
            if nested || wire_has_circular_edge(topo, wire, policy)? {
                return Err(crate::OperationsError::Unsupported {
                    operation: "extrude",
                    reason: if nested {
                        "nested profile sweep must clear its plane"
                    } else {
                        "circular profile sweep must clear its plane"
                    }
                    .into(),
                });
            }
        }
    }

    for wire in std::iter::once(input_wire_id).chain(inner_wire_ids.iter().copied()) {
        normalize_profile_wire_domains(topo, wire)?;
        if policy == SplinePolicy::Recognize {
            normalize_profile_wire_curves(topo, wire, tol.linear)?;
        }
    }

    if let FaceSurface::Plane { normal, .. } = input_surface {
        nesting::check_boundaries(topo, face, normal, tol.linear)?;
    }

    let offset = Vec3::new(
        direction.x() * distance,
        direction.y() * distance,
        direction.z() * distance,
    );

    let plane_normal = if let FaceSurface::Plane { normal, .. } = input_surface {
        Some(normal)
    } else {
        None
    };
    // Read winding against the cap normal pointing along the sweep. A
    // fitted wire normal dotted directly with a long shallow displacement
    // can have the wrong sign.
    let winding_axis = plane_normal.map_or(offset, |n| if n.dot(offset) < 0. { -n } else { n });

    // For nested regions put material on the left when viewed along the
    // sweep, making cap and wall traversal agree both ways.
    if nested {
        input_wire_id = orient_profile_wire(topo, input_wire_id, winding_axis, false)?;
        for (index, wire) in inner_wire_ids.iter_mut().enumerate() {
            *wire = orient_profile_wire(
                topo,
                *wire,
                winding_axis,
                regions.depths[index].is_multiple_of(2),
            )?;
        }
    }

    let outer = extrude_wire_vertices_with(
        topo,
        input_wire_id,
        offset,
        /*pass_through_circles=*/ true,
    )?;
    let input_positions = &outer.positions;
    let input_oriented = &outer.oriented;
    let input_edge_ids = &outer.edge_ids;
    let top_edge_ids = &outer.top_edge_ids;
    let vertical_edge_ids = &outer.vertical_edge_ids;
    let n = outer.oriented.len();

    // Detect CW-wound outer wire (e.g. from brepjs polygon approximations).
    // CW winding makes `edge_dir.cross(offset)` point inward instead of outward;
    // the side-face surface builder uses this to flip side normals. Reuse
    // the qualified planar-wire winding, including each trimmed knot span;
    // sparse parameter samples can invert a nonuniform rational arc. General
    // nonplanar profiles keep their existing winding adapter.
    let outer_is_cw = match remus_topology::builder::wire_plane(topo, input_wire_id) {
        Ok((normal, _)) => normal.dot(winding_axis) < 0.0,
        Err(remus_topology::TopologyError::NotPlanar) => {
            let points = winding_sample_points(topo, input_oriented)?;
            crate::winding::is_cw_winding(&points, &offset)
        }
        Err(error) => return Err(error.into()),
    };

    // Orient the cap-deriving normal by the extrusion direction, NOT the wire
    // winding. The two caps are at the input plane F and the swept plane F+offset;
    // the cap at F must face away from the sweep (−offset side) and the cap at
    // F+offset must face along it, regardless of how the profile wire was wound.
    // `bottom_surface`/`top_surface` below build the F-cap as −normal and the
    // F+offset-cap as +normal, so set `normal` to −normal whenever the extrusion
    // runs opposite the face normal (`normal·offset < 0`). This makes both cap
    // normals point outward for any winding (a CW profile extruded down — common
    // for brepjs dovetail tongues — previously got inside-out caps that broke the
    // downstream fuse). The cap wires stay consistent with the chosen normals
    // because the F-cap wire is the reversed profile and the F+offset-cap wire
    // keeps the profile winding.
    if let FaceSurface::Plane {
        ref mut normal,
        ref mut d,
    } = input_surface
        && normal.dot(offset) < 0.0
    {
        *normal = -*normal;
        *d = -*d;
    }

    let mut all_faces = Vec::with_capacity(n + 2 + inner_wire_ids.len() * 4);

    // Use the (possibly-split) edges so the bottom cap shares vertices
    // with the side faces, keeping the shell manifold.
    let reversed_bottom_edges: Vec<OrientedEdge> = input_oriented
        .iter()
        .rev()
        .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
        .collect();
    let bottom_wire =
        Wire::new(reversed_bottom_edges, true).map_err(crate::OperationsError::Topology)?;
    let bottom_wire_id = topo.add_wire(bottom_wire);

    let mut bottom_inner_wire_ids = Vec::with_capacity(inner_wire_ids.len());
    let mut top_inner_wire_ids = Vec::with_capacity(inner_wire_ids.len());

    let mut inner_wire_data: Vec<ExtrudedWire> = Vec::new();

    for iw_id in &mut inner_wire_ids {
        let edges = topo.wire(*iw_id)?.edges();
        let circular = wire_has_circular_edge(topo, *iw_id, policy)?;
        let single_circle = circular && edges.len() == 1 && topo.edge(edges[0].edge())?.is_closed();
        // Orient before translating so both caps and all wall segments share
        // the same traversal, independently of the carrier selected below.
        if circular && !nested && plane_normal.is_some() {
            *iw_id = orient_profile_wire(topo, *iw_id, winding_axis, !outer_is_cw)?;
        }
        let inner = extrude_wire_vertices_with(topo, *iw_id, offset, single_circle)?;

        // Bottom inner wire: reversed winding (same as outer wire reversal).
        let reversed_inner_edges: Vec<OrientedEdge> = inner
            .oriented
            .iter()
            .rev()
            .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
            .collect();
        let bottom_inner_wire =
            Wire::new(reversed_inner_edges, true).map_err(crate::OperationsError::Topology)?;
        bottom_inner_wire_ids.push(topo.add_wire(bottom_inner_wire));

        // Top inner wire: same winding as bottom inner (reversed from original).
        let top_inner_edges: Vec<OrientedEdge> = inner
            .top_edge_ids
            .iter()
            .map(|&eid| OrientedEdge::new(eid, true))
            .collect();
        let top_inner_wire =
            Wire::new(top_inner_edges, true).map_err(crate::OperationsError::Topology)?;
        top_inner_wire_ids.push(topo.add_wire(top_inner_wire));

        inner_wire_data.push(inner);
    }

    let bottom_surface = match &input_surface {
        FaceSurface::Plane { normal, .. } => {
            let bottom_normal = -*normal;
            let bottom_d = dot_normal_point(bottom_normal, input_positions[0]);
            FaceSurface::Plane {
                normal: bottom_normal,
                d: bottom_d,
            }
        }
        FaceSurface::Nurbs(nurbs) => FaceSurface::Nurbs(nurbs.clone()),
        other => other.clone(),
    };
    let mut island_caps = Vec::new();
    let bottom_face = region_caps(
        topo,
        bottom_wire_id,
        &bottom_inner_wire_ids,
        &regions,
        &bottom_surface,
        &mut island_caps,
    );
    all_faces.extend_from_slice(&island_caps);
    all_faces.push(bottom_face);

    let mut outer_sides = Vec::with_capacity(n);
    for i in 0..n {
        let next = (i + 1) % n;

        let p0 = input_positions[i];
        let p1 = input_positions[next];
        let (surface, reversed) = side_face_surface(
            topo,
            input_oriented[i],
            (p0, p1),
            offset,
            outer_is_cw,
            plane_normal,
            policy,
        )?;

        // A reversed face flips every edge's effective traversal, so the wire
        // must be built with reversed winding too, or the face traverses its
        // shared edges in the same effective sense as its neighbours.
        let side_wire = if reversed {
            Wire::new(
                vec![
                    OrientedEdge::new(vertical_edge_ids[i], true),
                    OrientedEdge::new(top_edge_ids[i], true),
                    OrientedEdge::new(vertical_edge_ids[next], false),
                    OrientedEdge::new(input_edge_ids[i], !input_oriented[i].is_forward()),
                ],
                true,
            )
        } else {
            Wire::new(
                vec![
                    OrientedEdge::new(input_edge_ids[i], input_oriented[i].is_forward()),
                    OrientedEdge::new(vertical_edge_ids[next], true),
                    OrientedEdge::new(top_edge_ids[i], false),
                    OrientedEdge::new(vertical_edge_ids[i], false),
                ],
                true,
            )
        }
        .map_err(crate::OperationsError::Topology)?;

        let side_wire_id = topo.add_wire(side_wire);

        let side_face = if reversed {
            topo.add_face(Face::new_reversed(side_wire_id, vec![], surface))
        } else {
            topo.add_face(Face::new(side_wire_id, vec![], surface))
        };
        all_faces.push(side_face);
        outer_sides.push(side_face);
    }

    // --- Inner wire side faces ---
    let mut holes = Vec::with_capacity(inner_wire_data.len());
    for (index, (iwd, &inner_wire_id)) in
        inner_wire_data.into_iter().zip(&inner_wire_ids).enumerate()
    {
        let iw_n = iwd.positions.len();
        let mut hole_sides = Vec::with_capacity(iw_n);
        let iw_n = iwd.positions.len();

        // Detect inner wire winding direction relative to the face normal.
        // CW (negative signed area) is the standard B-Rep hole convention;
        // CCW (positive signed area) occurs when callers use math-convention
        // circle generation.  We support both.
        let is_cw = match remus_topology::builder::wire_plane(topo, inner_wire_id) {
            Ok((normal, _)) => normal.dot(winding_axis) < 0.0,
            Err(remus_topology::TopologyError::NotPlanar) => {
                crate::winding::inner_wire_is_cw(&iwd.positions, &offset)
            }
            Err(error) => return Err(error.into()),
        };

        for i in 0..iw_n {
            let next = (i + 1) % iw_n;

            let p0 = iwd.positions[i];
            let p1 = iwd.positions[next];
            // Holes face inward; odd-depth islands face out of their material.
            let island = regions.depths[index] % 2 == 1;
            let inner_is_cw = if island { is_cw } else { !is_cw };
            let (surface, reversed) = side_face_surface(
                topo,
                iwd.oriented[i],
                (p0, p1),
                offset,
                inner_is_cw,
                plane_normal,
                policy,
            )?;

            // For an axial sweep of a full circle, retain the explicit
            // cylinder hole-wall convention: it faces into the hole, opposite
            // the cylinder's natural radial normal, for either wire traversal.
            let reversed = reversed
                || (!island
                    && matches!(surface, FaceSurface::Cylinder(_))
                    && topo.edge(iwd.edge_ids[i])?.is_closed());

            // The two quad patterns below are each other's exact reversals.
            // The caps hold the input wires REVERSED (bottom) and forward
            // (top), so consistency requires the wall's EFFECTIVE bottom-edge
            // sense to equal the input orientation: pattern = CW exactly when
            // the face is reversed (effective = stored XOR is_reversed),
            // independent of the hole winding. The measured truth table: the
            // hollow box (rev=false) needs CCW where the old is_cw choice
            // gave CW (8 same-sense pairs), while the closed-circle wall
            // (forced rev=true) needs and had CW.
            let side_edges = if reversed {
                // "CW" pattern: traverse the quad up, across, down, back so a
                // rev=false face's normal points into the hole.
                vec![
                    OrientedEdge::new(iwd.vertical_edge_ids[i], true),
                    OrientedEdge::new(iwd.top_edge_ids[i], true),
                    OrientedEdge::new(iwd.vertical_edge_ids[next], false),
                    OrientedEdge::new(iwd.edge_ids[i], !iwd.oriented[i].is_forward()),
                ]
            } else {
                // "CCW" pattern: same winding as the outer side faces
                // (bottom-edge forward, right up, top back, left down).
                vec![
                    OrientedEdge::new(iwd.edge_ids[i], iwd.oriented[i].is_forward()),
                    OrientedEdge::new(iwd.vertical_edge_ids[next], true),
                    OrientedEdge::new(iwd.top_edge_ids[i], false),
                    OrientedEdge::new(iwd.vertical_edge_ids[i], false),
                ]
            };

            let side_wire =
                Wire::new(side_edges, true).map_err(crate::OperationsError::Topology)?;
            let side_wire_id = topo.add_wire(side_wire);

            let side_face = if reversed {
                topo.add_face(Face::new_reversed(side_wire_id, vec![], surface))
            } else {
                topo.add_face(Face::new(side_wire_id, vec![], surface))
            };
            all_faces.push(side_face);
            hole_sides.push(side_face);
        }
        holes.push(ExtrudedHole {
            inner: iwd,
            sides: hole_sides,
        });
    }

    // --- Top face ---
    // Always use the split top_edge_ids so that the top cap shares vertices
    // and edges with the side faces, ensuring a closed (manifold) shell.
    let top_wire = Wire::new(
        top_edge_ids
            .iter()
            .map(|&eid| OrientedEdge::new(eid, true))
            .collect(),
        true,
    )
    .map_err(crate::OperationsError::Topology)?;
    let top_wire_id = topo.add_wire(top_wire);

    let top_surface = match &input_surface {
        FaceSurface::Plane { normal, .. } => {
            let top_d = dot_normal_point(*normal, input_positions[0] + offset);
            FaceSurface::Plane {
                normal: *normal,
                d: top_d,
            }
        }
        FaceSurface::Nurbs(nurbs) => {
            let translated_cps: Vec<Vec<Point3>> = nurbs
                .control_points()
                .iter()
                .map(|row| row.iter().map(|&p| p + offset).collect())
                .collect();
            let translated_surface = remus_math::nurbs::surface::NurbsSurface::new(
                nurbs.degree_u(),
                nurbs.degree_v(),
                nurbs.knots_u().to_vec(),
                nurbs.knots_v().to_vec(),
                translated_cps,
                nurbs.weights().to_vec(),
            )
            .map_err(crate::OperationsError::Math)?;
            FaceSurface::Nurbs(translated_surface)
        }
        FaceSurface::Cylinder(cyl) => FaceSurface::Cylinder(cyl.translated(offset)),
        FaceSurface::Cone(cone) => FaceSurface::Cone(cone.translated(offset)),
        FaceSurface::Sphere(sph) => FaceSurface::Sphere(sph.translated(offset)),
        FaceSurface::Torus(tor) => FaceSurface::Torus(tor.translated(offset)),
    };
    let bottom_islands = island_caps.len();
    let top_face = region_caps(
        topo,
        top_wire_id,
        &top_inner_wire_ids,
        &regions,
        &top_surface,
        &mut island_caps,
    );
    all_faces.extend_from_slice(&island_caps[bottom_islands..]);
    all_faces.push(top_face);

    // Assemble shell and solid.
    let shell = Shell::new(all_faces).map_err(crate::OperationsError::Topology)?;
    let shell_id = topo.add_shell(shell);
    let solid = topo.add_solid(Solid::new(shell_id, vec![]));

    Ok((
        solid,
        ExtrudeConstruction {
            profile: face,
            bottom: bottom_face,
            top: top_face,
            island_caps,
            outer,
            outer_sides,
            holes,
        },
    ))
}

/// An extrusion with result-aware face, edge and vertex history (B18).
#[derive(Debug, Clone)]
pub struct ExtrudeEntityEvolution {
    /// The extruded solid.
    pub solid: SolidId,
    /// Construction-derived face map: the profile carried into both caps
    /// (`modified`, split into each material component's caps) and every
    /// side wall generated from it.
    pub faces: crate::evolution::EvolutionMap,
    /// Edge and vertex claims from the construction record.
    pub boundary: crate::boundary_evolution::BoundaryEvolution,
    /// `faces` and `boundary` compared against every result entity.
    pub completeness: crate::boundary_evolution::EntityCompletenessReport,
}

/// Extrude a profile face and return construction-derived face, edge and
/// vertex history, checked against the actual result entity sets.
///
/// The geometry is exactly [`extrude`]'s: both routes share one builder and
/// one allocation order, so the legacy route's volumes, censuses and STEP
/// bytes are unchanged. Every claim below comes from the builder's own
/// source identities recorded while allocating — never from allocation
/// order, traversal order, or coordinate matching:
///
/// - bottom and top caps (including island caps) are `modified` pieces of
///   the profile face: the bottom shares the profile plane and boundary,
///   the top is its translated copy;
/// - every side wall is `generated` from the profile face;
/// - a shared bottom edge or vertex (the same arena entity the profile
///   uses) is `modified` from itself; a chord-split piece is `modified`
///   from the closed edge it was cut from;
/// - a top edge or vertex is `modified` from the bottom edge or vertex it
///   was translated from;
/// - a longitudinal (vertical) edge, or a split-new bottom vertex, is new
///   geometry `generated` from the profile face.
///
/// # Errors
///
/// Returns the errors of [`extrude`], or
/// [`crate::OperationsError::InvalidInput`] if the history fails to account for
/// every result face, edge and vertex. Any failure rolls the topology back.
pub fn extrude_with_entity_evolution(
    topo: &mut Topology,
    face: FaceId,
    direction: Vec3,
    distance: f64,
) -> Result<ExtrudeEntityEvolution, crate::OperationsError> {
    use std::collections::BTreeSet;

    use crate::boundary_evolution::{
        BoundaryEvent, BoundaryEvolution, completeness_for_result_solids, require_accounted,
    };
    use crate::evolution::EvolutionMap;

    remus_topology::transaction::run_transacted(topo, |topo| {
        let (solid, construction) = extrude_impl(topo, face, direction, distance)?;
        let profile = construction.profile.index();
        let mut faces = EvolutionMap::exact();
        faces.add_modified(profile, construction.bottom.index());
        faces.add_modified(profile, construction.top.index());
        for &cap in &construction.island_caps {
            faces.add_modified(profile, cap.index());
        }
        let mut boundary = BoundaryEvolution::default();
        let mut record_wire = |wire: &ExtrudedWire, sides: &[FaceId]| {
            for &side in sides {
                faces.add_generated(profile, side.index());
            }
            let original: BTreeSet<usize> = wire
                .original_verts
                .iter()
                .map(|vert| vert.index())
                .collect_btree_set();
            for i in 0..wire.edge_ids.len() {
                let bottom = wire.edge_ids[i].index();
                boundary.edges.insert(
                    bottom,
                    BoundaryEvent::Modified {
                        from: wire.source_edges[i].index(),
                    },
                );
                boundary.edges.insert(
                    wire.top_edge_ids[i].index(),
                    BoundaryEvent::Modified { from: bottom },
                );
                boundary.edges.insert(
                    wire.vertical_edge_ids[i].index(),
                    BoundaryEvent::Generated {
                        faces: vec![profile],
                    },
                );
                let bottom_vert = wire.verts[i].index();
                if original.contains(&bottom_vert) {
                    boundary
                        .vertices
                        .insert(bottom_vert, BoundaryEvent::Modified { from: bottom_vert });
                } else {
                    boundary.vertices.insert(
                        bottom_vert,
                        BoundaryEvent::Generated {
                            faces: vec![profile],
                        },
                    );
                }
                boundary.vertices.insert(
                    wire.top_verts[i].index(),
                    BoundaryEvent::Modified { from: bottom_vert },
                );
            }
        };
        record_wire(&construction.outer, &construction.outer_sides);
        for hole in &construction.holes {
            record_wire(&hole.inner, &hole.sides);
        }
        let completeness = completeness_for_result_solids(topo, &faces, &boundary, &[solid])?;
        require_accounted("extrude", &completeness)?;
        Ok(ExtrudeEntityEvolution {
            solid,
            faces,
            boundary,
            completeness,
        })
    })
}

/// Exact rational-Bezier NURBS for an unbounded conic arc over `[t0, t1]`.
///
/// Thin wrapper over the heal crate's conic constructions so the extrude
/// path has one place to convert. Both constructions are exact 3-control-
/// point conic Beziers, not sampled fits.
fn open_conic_to_nurbs(
    curve: &EdgeCurve,
    t0: f64,
    t1: f64,
) -> Result<remus_math::nurbs::curve::NurbsCurve, crate::OperationsError> {
    use remus_heal::construct::convert_curve::{hyperbola_to_nurbs, parabola_to_nurbs};
    match curve {
        EdgeCurve::Hyperbola(h) => Ok(hyperbola_to_nurbs(h, t0, t1)?),
        EdgeCurve::Parabola(p) => Ok(parabola_to_nurbs(p, t0, t1)?),
        EdgeCurve::Line
        | EdgeCurve::Circle(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::NurbsCurve(_) => Err(crate::OperationsError::Unsupported {
            operation: "extrude",
            reason: format!(
                "open_conic_to_nurbs called with `{}`, which is not an \
                     unbounded conic",
                curve.type_tag()
            ),
        }),
    }
}

/// Translate an `EdgeCurve` by an offset vector.
///
/// # Errors
///
/// Returns an error if constructing the translated curve fails (should
/// never happen when translating a valid curve).
fn translate_edge_curve(
    curve: &EdgeCurve,
    offset: Vec3,
) -> Result<EdgeCurve, crate::OperationsError> {
    Ok(match curve {
        EdgeCurve::Line => EdgeCurve::Line,
        EdgeCurve::Circle(c) => {
            let new_center = c.center() + offset;
            EdgeCurve::Circle(
                remus_math::curves::Circle3D::with_axes(
                    new_center,
                    c.normal(),
                    c.radius(),
                    c.u_axis(),
                    c.v_axis(),
                )
                .map_err(crate::OperationsError::Math)?,
            )
        }
        EdgeCurve::Ellipse(e) => {
            let new_center = e.center() + offset;
            EdgeCurve::Ellipse(
                remus_math::curves::Ellipse3D::with_axes(
                    new_center,
                    e.normal(),
                    e.semi_major(),
                    e.semi_minor(),
                    e.u_axis(),
                    e.v_axis(),
                )
                .map_err(crate::OperationsError::Math)?,
            )
        }
        EdgeCurve::Hyperbola(h) => EdgeCurve::Hyperbola(
            remus_math::curves::Hyperbola3D::with_axes(
                h.center() + offset,
                h.normal(),
                h.u_axis(),
                h.semi_major(),
                h.semi_minor(),
            )
            .map_err(crate::OperationsError::Math)?,
        ),
        EdgeCurve::Parabola(pb) => EdgeCurve::Parabola(
            remus_math::curves::Parabola3D::with_axes(
                pb.vertex() + offset,
                pb.axis_dir(),
                pb.u_axis(),
                pb.focal_length(),
            )
            .map_err(crate::OperationsError::Math)?,
        ),
        EdgeCurve::NurbsCurve(nc) => {
            let translated_cps: Vec<Point3> =
                nc.control_points().iter().map(|&p| p + offset).collect();
            EdgeCurve::NurbsCurve(
                remus_math::nurbs::curve::NurbsCurve::new(
                    nc.degree(),
                    nc.knots().to_vec(),
                    translated_cps,
                    nc.weights().to_vec(),
                )
                .map_err(crate::OperationsError::Math)?,
            )
        }
    })
}

/// Reverse a curve's intrinsic parameterization while preserving its geometry
/// (same point set, opposite direction).
///
/// For a periodic analytic curve (circle/ellipse) the parameter direction is
/// set by the binormal frame, so negating `normal` and `v_axis` flips
/// `project` to `-θ`; for a NURBS curve the control net, weights, and (mirrored)
/// knot vector are reversed. Used when copying an edge whose wire-traversal
/// order is opposite its stored direction, so the copied edge's endpoints stay
/// consistent with its curve.
fn reverse_edge_curve(curve: &EdgeCurve) -> Result<EdgeCurve, crate::OperationsError> {
    Ok(match curve {
        EdgeCurve::Line => EdgeCurve::Line,
        EdgeCurve::Circle(c) => EdgeCurve::Circle(
            remus_math::curves::Circle3D::with_axes(
                c.center(),
                -c.normal(),
                c.radius(),
                c.u_axis(),
                -c.v_axis(),
            )
            .map_err(crate::OperationsError::Math)?,
        ),
        EdgeCurve::Ellipse(e) => EdgeCurve::Ellipse(
            remus_math::curves::Ellipse3D::with_axes(
                e.center(),
                -e.normal(),
                e.semi_major(),
                e.semi_minor(),
                e.u_axis(),
                -e.v_axis(),
            )
            .map_err(crate::OperationsError::Math)?,
        ),
        // Negating the in-plane axis that carries the `sinh` / linear term
        // maps `t` to `-t`, tracing the same point set backwards. For the
        // hyperbola that is `v_axis` (equivalently, flipping `normal`); for
        // the parabola it is `u_axis`. `semi_major`/`focal_length` and the
        // real axis are untouched, so the branch and the opening direction
        // are preserved.
        EdgeCurve::Hyperbola(h) => EdgeCurve::Hyperbola(
            remus_math::curves::Hyperbola3D::with_axes(
                h.center(),
                -h.normal(),
                h.u_axis(),
                h.semi_major(),
                h.semi_minor(),
            )
            .map_err(crate::OperationsError::Math)?,
        ),
        EdgeCurve::Parabola(pb) => EdgeCurve::Parabola(
            remus_math::curves::Parabola3D::with_axes(
                pb.vertex(),
                pb.axis_dir(),
                -pb.u_axis(),
                pb.focal_length(),
            )
            .map_err(crate::OperationsError::Math)?,
        ),
        EdgeCurve::NurbsCurve(nc) => {
            let knots = nc.knots();
            let span = knots[0] + knots[knots.len() - 1];
            let new_knots: Vec<f64> = knots.iter().rev().map(|&k| span - k).collect();
            let new_cps: Vec<Point3> = nc.control_points().iter().rev().copied().collect();
            let new_weights: Vec<f64> = nc.weights().iter().rev().copied().collect();
            EdgeCurve::NurbsCurve(
                remus_math::nurbs::curve::NurbsCurve::new(
                    nc.degree(),
                    new_knots,
                    new_cps,
                    new_weights,
                )
                .map_err(crate::OperationsError::Math)?,
            )
        }
    })
}

pub(crate) mod conical_twist;
pub(crate) mod nesting;
pub(crate) mod similar_twist;
use nesting::{orient_profile_wire, profile_regions, region_caps};
pub(crate) mod taper;
pub(crate) mod twist;

#[cfg(test)]
mod tests;

#[cfg(test)]
mod nesting_tests;

#[cfg(test)]
mod profile_compatibility_tests;
