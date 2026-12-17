// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Phase FF-Coplanar: coplanar face splitting.
//!
//! Handles the case where two faces from different solids lie on the same
//! plane and partially overlap. Phase FF skips these because parallel planes
//! have no intersection line. This phase runs after FF and creates section
//! edges by projecting one face's boundary edges into the other face's
//! interior.

use remus_math::aabb::Aabb3;
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;

use crate::ds::{GfaArena, Interference, IntersectionCurveDS, Pave, PaveBlock, PaveBlockId};
use crate::error::AlgoError;

use super::helpers::find_nearby_pave_vertex;

/// Detect coplanar face pairs between two solids and create section edges
/// for boundary edges of one face that lie inside the other.
///
/// # Errors
///
/// Returns [`AlgoError`] if any topology lookup fails.
pub fn perform(
    topo: &mut Topology,
    solid_a: SolidId,
    solid_b: SolidId,
    tol: Tolerance,
    arena: &mut GfaArena,
) -> Result<(), AlgoError> {
    perform_indexed(
        topo,
        solid_a,
        solid_b,
        tol,
        arena,
        &mut ArenaFaceIndex::default(),
    )
}

/// The faces each `arena.curves` entry names and the face pairs
/// `arena.interference.ff` records, for the coplanar phase's existence
/// checks.
///
/// Each check asks whether ANY curve (or FF record) of one face pair
/// qualifies, so visiting only that pair's entries, in any order, answers it
/// the same as scanning the whole arena; the scan grew with every pair
/// already intersected and ran per boundary segment. Both lists only grow by
/// push while this phase runs, so the index catches up by reading what was
/// appended since its last look. One index serves a whole N-way coplanar
/// pass, which nothing else writes while it runs.
#[derive(Default)]
pub(super) struct ArenaFaceIndex {
    curves_seen: usize,
    curves_by_face: DetHashMap<FaceId, Vec<usize>>,
    ff_seen: usize,
    ff_pairs: DetHashSet<(FaceId, FaceId)>,
}

impl ArenaFaceIndex {
    fn sync(&mut self, arena: &GfaArena) {
        debug_assert!(arena.curves.len() >= self.curves_seen);
        debug_assert!(arena.interference.ff.len() >= self.ff_seen);
        for (index, curve) in arena.curves.iter().enumerate().skip(self.curves_seen) {
            self.curves_by_face
                .entry(curve.face_a)
                .or_default()
                .push(index);
            if curve.face_b != curve.face_a {
                self.curves_by_face
                    .entry(curve.face_b)
                    .or_default()
                    .push(index);
            }
        }
        self.curves_seen = arena.curves.len();
        for interf in arena.interference.ff.iter().skip(self.ff_seen) {
            if let Interference::FF { f1, f2, .. } = *interf {
                self.ff_pairs.insert((f1.min(f2), f1.max(f2)));
            }
        }
        self.ff_seen = arena.interference.ff.len();
    }

    /// Every `arena.curves` entry naming `a` or `b`; one naming both comes
    /// twice, which an existence check does not mind.
    fn curves_of<'a>(
        &'a mut self,
        arena: &'a GfaArena,
        a: FaceId,
        b: FaceId,
    ) -> impl Iterator<Item = &'a IntersectionCurveDS> + 'a {
        self.sync(arena);
        let this = &*self;
        [a, b]
            .into_iter()
            .filter_map(move |face| this.curves_by_face.get(&face))
            .flatten()
            .map(move |&index| {
                crate::perf::bump_coplanar_section_probe();
                &arena.curves[index]
            })
    }

    /// Whether an FF interference records the pair `fa`, `fb` either way.
    fn has_ff_pair(&mut self, arena: &GfaArena, fa: FaceId, fb: FaceId) -> bool {
        self.sync(arena);
        self.ff_pairs.contains(&(fa.min(fb), fa.max(fb)))
    }
}

/// [`perform`] reading the arena's existing sections through `index`.
#[allow(clippy::too_many_lines)]
pub(super) fn perform_indexed(
    topo: &mut Topology,
    solid_a: SolidId,
    solid_b: SolidId,
    tol: Tolerance,
    arena: &mut GfaArena,
    index: &mut ArenaFaceIndex,
) -> Result<(), AlgoError> {
    let _phase = crate::perf::phase(crate::perf::PhaseKind::Coplanar);
    let faces_a = remus_topology::explorer::solid_faces(topo, solid_a)?;
    let faces_b = remus_topology::explorer::solid_faces(topo, solid_b)?;

    let qualified_splines = ruled_profile_edges(topo, faces_a.iter().chain(&faces_b).copied())?;
    let planes_a = collect_plane_faces(topo, &faces_a)?;
    let planes_b = collect_plane_faces(topo, &faces_b)?;

    if planes_a.is_empty() || planes_b.is_empty() {
        return Ok(());
    }

    let bboxes_a = compute_face_bboxes(topo, &planes_a)?;
    let bboxes_b = compute_face_bboxes(topo, &planes_b)?;

    log::debug!(
        "FF-coplanar: checking {} × {} plane face pairs",
        planes_a.len(),
        planes_b.len()
    );

    for (idx_a, &(fa, na, da)) in planes_a.iter().enumerate() {
        let bbox_a = &bboxes_a[idx_a];

        for (idx_b, &(fb, nb, db)) in planes_b.iter().enumerate() {
            let bbox_b = &bboxes_b[idx_b];

            let dot = na.dot(nb);
            if dot.abs() < 1.0 - tol.angular {
                continue;
            }

            // Coplanar test accounts for normal direction: anti-parallel
            // normals describe the same plane when da == -db.
            let sign = if dot > 0.0 { 1.0 } else { -1.0 };
            if (da - db * sign).abs() > tol.linear {
                continue;
            }

            if !bbox_a
                .expanded(tol.linear)
                .intersects(bbox_b.expanded(tol.linear))
            {
                continue;
            }

            if index.has_ff_pair(arena, fa, fb) {
                continue;
            }

            process_coplanar_pair(topo, fa, na, fb, tol, arena, &qualified_splines, index)?;
        }
    }

    Ok(())
}

/// Strict whole-span witnesses belong to the single-span Bezier ruled-profile cell.
/// Fitted edges from general surface intersections use the established dispatch.
#[allow(clippy::float_cmp)] // Degree, knot, weight and coefficient identities qualify the cell.
fn ruled_profile_edges(
    topo: &Topology,
    faces: impl Iterator<Item = FaceId>,
) -> Result<DetHashSet<remus_topology::edge::EdgeId>, AlgoError> {
    let mut qualified = DetHashSet::default();
    for fid in faces {
        let FaceSurface::Nurbs(surface) = topo.face(fid)?.surface() else {
            continue;
        };
        let points = surface.control_points();
        let weights = surface.weights();
        let knots = surface.knots_u();
        if surface.degree_u() != 1
            || points.len() != 2
            || points[0].len() != surface.degree_v() + 1
            || weights[0] != weights[1]
            || knots.len() != 4
            || knots[0] != knots[1]
            || knots[2] != knots[3]
        {
            continue;
        }
        for eid in remus_topology::explorer::face_edges(topo, fid)? {
            let EdgeCurve::NurbsCurve(curve) = topo.edge(eid)?.curve() else {
                continue;
            };
            let matches_row = |curve: &remus_math::nurbs::curve::NurbsCurve| {
                curve.degree() == surface.degree_v()
                    && curve.knots() == surface.knots_v()
                    && (0..2).any(|row| {
                        curve.control_points() == points[row] && curve.weights() == weights[row]
                    })
            };
            if matches_row(curve) || matches_row(&curve.reversed()) {
                qualified.insert(eid);
            }
        }
    }
    Ok(qualified)
}

/// Collect `(FaceId, normal, d)` for all plane faces in the list.
fn collect_plane_faces(
    topo: &Topology,
    faces: &[FaceId],
) -> Result<Vec<(FaceId, Vec3, f64)>, AlgoError> {
    let mut result = Vec::new();
    for &fid in faces {
        let face = topo.face(fid)?;
        if let FaceSurface::Plane { normal, d } = face.surface() {
            result.push((fid, *normal, *d));
        }
    }
    Ok(result)
}

/// Compute AABBs for plane faces by sampling boundary edges.
fn compute_face_bboxes(
    topo: &Topology,
    planes: &[(FaceId, Vec3, f64)],
) -> Result<Vec<Aabb3>, AlgoError> {
    let mut bboxes = Vec::with_capacity(planes.len());
    for &(fid, _, _) in planes {
        bboxes.push(compute_face_bbox(topo, fid)?);
    }
    Ok(bboxes)
}

/// Compute AABB for a face by sampling its boundary edges.
fn compute_face_bbox(topo: &Topology, face_id: FaceId) -> Result<Aabb3, AlgoError> {
    let edges = remus_topology::explorer::face_edges(topo, face_id)?;
    let mut points = Vec::new();

    for eid in edges {
        let edge = topo.edge(eid)?;
        let start_pos = topo.vertex(edge.start())?.point();
        let end_pos = topo.vertex(edge.end())?.point();
        let (t0, t1) =
            super::helpers::authoritative_edge_domain(edge, eid, "coplanar face bounding box")?;

        let n: usize = 8;
        for i in 0..=n {
            let t = t0 + (t1 - t0) * (i as f64 / n as f64);
            let pt = edge.curve().evaluate_with_endpoints(t, start_pos, end_pos);
            points.push(pt);
        }
    }

    if points.is_empty() {
        Ok(Aabb3 {
            min: Point3::new(0.0, 0.0, 0.0),
            max: Point3::new(0.0, 0.0, 0.0),
        })
    } else {
        Ok(Aabb3::from_points(points))
    }
}

/// Check if a section curve already exists at this position for either face.
///
/// Searches `sections` (the arena's curves, or just those naming either
/// face) for any existing intersection curve involving
/// `face_a` or `face_b` whose endpoints match `p_start`/`p_end` within
/// tolerance. This prevents the coplanar phase from creating duplicate
/// section edges that already exist from the regular FF phase.
fn has_existing_section_at<'s>(
    sections: impl Iterator<Item = &'s IntersectionCurveDS>,
    face_a: FaceId,
    face_b: FaceId,
    p_start: Point3,
    p_end: Point3,
    tol: Tolerance,
) -> bool {
    for curve in sections {
        if curve.face_a != face_a
            && curve.face_a != face_b
            && curve.face_b != face_a
            && curve.face_b != face_b
        {
            continue;
        }

        let edge_min = Point3::new(
            p_start.x().min(p_end.x()),
            p_start.y().min(p_end.y()),
            p_start.z().min(p_end.z()),
        );
        let edge_max = Point3::new(
            p_start.x().max(p_end.x()),
            p_start.y().max(p_end.y()),
            p_start.z().max(p_end.z()),
        );
        let expanded = curve.bbox.expanded(tol.linear);
        if edge_min.x() > expanded.max.x()
            || edge_max.x() < expanded.min.x()
            || edge_min.y() > expanded.max.y()
            || edge_max.y() < expanded.min.y()
            || edge_min.z() > expanded.max.z()
            || edge_max.z() < expanded.min.z()
        {
            continue;
        }

        // Check endpoint match: midpoint of proposed edge must be near the
        // existing curve's midpoint. Use midpoint instead of endpoint to
        // handle reversed-direction curves.
        let mid = Point3::new(
            (p_start.x() + p_end.x()) * 0.5,
            (p_start.y() + p_end.y()) * 0.5,
            (p_start.z() + p_end.z()) * 0.5,
        );
        let curve_mid = Point3::new(
            (curve.bbox.min.x() + curve.bbox.max.x()) * 0.5,
            (curve.bbox.min.y() + curve.bbox.max.y()) * 0.5,
            (curve.bbox.min.z() + curve.bbox.max.z()) * 0.5,
        );
        if (mid - curve_mid).length() < tol.linear * 10.0 {
            return true;
        }
    }
    false
}

/// Process a single coplanar face pair: project boundary edges of each face
/// into the other and create section edges for edges that lie inside.
#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
fn process_coplanar_pair(
    topo: &mut Topology,
    face_a: FaceId,
    normal: Vec3,
    face_b: FaceId,
    tol: Tolerance,
    arena: &mut GfaArena,
    qualified_splines: &DetHashSet<remus_topology::edge::EdgeId>,
    index: &mut ArenaFaceIndex,
) -> Result<(), AlgoError> {
    let origin = first_wire_vertex(topo, face_a)?;
    let frame = PlaneFrame2D::new(normal, origin);

    let poly_a = face_boundary_polygon_2d(topo, face_a, &frame)?;
    let poly_b = face_boundary_polygon_2d(topo, face_b, &frame)?;

    let edges_a = face_boundary_edges_2d(topo, face_a, &frame)?;
    let edges_b = face_boundary_edges_2d(topo, face_b, &frame)?;

    // For each boundary edge of face_b, create a section for the part inside
    // face_a. Clipping to face_a's polygon lands a straddling edge's endpoint
    // exactly on the boundary, so a faceted chain (e.g. a scoop ramp leaving the
    // cavity wall) reaches the wall edge and the wall partitions; a fully-inside
    // edge is kept whole. Skip true shared-boundary edges (both endpoints on the
    // same target edge) and edges already sectioned by the regular FF phase.
    //
    // A curved boundary edge projects here as its straight CHORD — wrong
    // geometry whenever the sagitta exceeds tolerance. When the true arc is
    // already present as a section (the barrel face sharing that arc meets
    // the coplanar partner plane in exactly this circle, so the regular FF
    // phase emits it split at the same operand vertices), emitting the chord
    // too would hand the splitter a co-endpoint chord/arc lens that the
    // endpoint-keyed edge merge cannot reconcile — the weave then routes the
    // face boundary along the chord and orphans the true arc (the rounded-
    // corner cap defect). Skip the chord when its exact arc section exists.
    // Spline matches require identical coefficients and parameter spans;
    // unresolved spline boundaries refuse instead of becoming chords.
    create_boundary_sections(
        topo,
        arena,
        (face_a, face_b),
        &edges_b,
        CoplanarTarget {
            face: face_a,
            edges: &edges_a,
            polygon: &poly_a,
        },
        tol,
        qualified_splines,
        index,
    )?;
    create_boundary_sections(
        topo,
        arena,
        (face_a, face_b),
        &edges_a,
        CoplanarTarget {
            face: face_b,
            edges: &edges_b,
            polygon: &poly_b,
        },
        tol,
        qualified_splines,
        index,
    )?;

    // For each boundary edge of face_b that coincides with a boundary edge
    // of face_a (both endpoints on the SAME target edge), create a CommonBlock
    // linking their PaveBlocks. This enables edge sharing for flush-face
    // (touching) booleans where the faces share a boundary segment.
    for &(b_eid, p2d_start, p2d_end, _, _) in &edges_b {
        let start_edge = which_boundary_edge(p2d_start, &edges_a, tol.linear);
        let end_edge = which_boundary_edge(p2d_end, &edges_a, tol.linear);
        if let (Some(si), Some(ei)) = (start_edge, end_edge)
            && si == ei
        {
            let a_eid = edges_a[si].0;
            if (!qualified_splines.contains(&a_eid) && !qualified_splines.contains(&b_eid))
                || spline_pair_compatible(topo, a_eid, b_eid)?
            {
                create_coplanar_common_block(arena, a_eid, b_eid);
            }
        }
    }

    Ok(())
}

/// Both directed coplanar passes share this code, keeping operand-B then
/// operand-A traversal and every exclusion/witness check in the same order.
struct CoplanarTarget<'a> {
    face: FaceId,
    edges: &'a [BoundaryEdge],
    polygon: &'a [Point2],
}

#[cfg_attr(target_arch = "wasm32", inline(never))]
#[allow(clippy::too_many_arguments)]
fn create_boundary_sections(
    topo: &mut Topology,
    arena: &mut GfaArena,
    faces: (FaceId, FaceId),
    edges: &[BoundaryEdge],
    target: CoplanarTarget<'_>,
    tol: Tolerance,
    qualified_splines: &DetHashSet<remus_topology::edge::EdgeId>,
    index: &mut ArenaFaceIndex,
) -> Result<(), AlgoError> {
    let (face_a, face_b) = faces;
    for &(eid, p2d_start, p2d_end, p3d_start, p3d_end) in edges {
        if shared_spline_boundary(topo, eid, target.face)?
            || spline_hull_disjoint_from_line_face(topo, eid, target.face, tol)?
            || matching_boundary_section_exists(
                topo,
                index.curves_of(arena, face_a, face_b),
                face_a,
                face_b,
                eid,
                tol,
                qualified_splines.contains(&eid),
            )?
            || arc_within_section_on_target(
                topo,
                index.curves_of(arena, face_a, face_b),
                target.face,
                eid,
                tol,
            )?
        {
            continue;
        }
        if !is_shared_boundary_edge(p2d_start, p2d_end, target.edges, tol.linear) {
            for (c_start, c_end) in clip_section_to_polygon(
                p2d_start,
                p2d_end,
                p3d_start,
                p3d_end,
                target.polygon,
                tol.linear,
            ) {
                if !has_existing_section_at(
                    index.curves_of(arena, face_a, face_b),
                    face_a,
                    face_b,
                    c_start,
                    c_end,
                    tol,
                ) {
                    create_section_edge(topo, arena, face_a, face_b, c_start, c_end, tol)?;
                }
            }
        }
    }
    Ok(())
}

/// Get the first vertex position of a face's outer wire.
fn first_wire_vertex(topo: &Topology, face_id: FaceId) -> Result<Point3, AlgoError> {
    let face = topo.face(face_id)?;
    let wire = topo.wire(face.outer_wire())?;
    if let Some(oe) = wire.edges().first() {
        let edge = topo.edge(oe.edge())?;
        Ok(topo.vertex(edge.start())?.point())
    } else {
        Ok(Point3::new(0.0, 0.0, 0.0))
    }
}

/// Collect the outer wire boundary as a 2D polygon.
fn face_boundary_polygon_2d(
    topo: &Topology,
    face_id: FaceId,
    frame: &PlaneFrame2D,
) -> Result<Vec<Point2>, AlgoError> {
    let face = topo.face(face_id)?;
    let wire = topo.wire(face.outer_wire())?;
    let mut polygon = Vec::new();

    for oe in wire.edges() {
        let edge = topo.edge(oe.edge())?;
        // Use oriented start to respect wire traversal direction.
        let vid = oe.oriented_start(edge);
        let pos = topo.vertex(vid)?.point();
        polygon.push(frame.project(pos));
    }

    Ok(polygon)
}

/// Boundary edge info: `(EdgeId, 2D start, 2D end, 3D start, 3D end)`.
type BoundaryEdge = (remus_topology::edge::EdgeId, Point2, Point2, Point3, Point3);

/// Collect boundary edges with 2D and 3D endpoint positions.
///
/// Respects oriented edge direction so start/end match wire traversal.
fn face_boundary_edges_2d(
    topo: &Topology,
    face_id: FaceId,
    frame: &PlaneFrame2D,
) -> Result<Vec<BoundaryEdge>, AlgoError> {
    let face = topo.face(face_id)?;
    let wire = topo.wire(face.outer_wire())?;
    let mut edges = Vec::new();

    for oe in wire.edges() {
        let edge = topo.edge(oe.edge())?;
        let (p3_start, p3_end) = if oe.is_forward() {
            (
                topo.vertex(edge.start())?.point(),
                topo.vertex(edge.end())?.point(),
            )
        } else {
            (
                topo.vertex(edge.end())?.point(),
                topo.vertex(edge.start())?.point(),
            )
        };
        let p2_start = frame.project(p3_start);
        let p2_end = frame.project(p3_end);
        edges.push((oe.edge(), p2_start, p2_end, p3_start, p3_end));
    }

    Ok(edges)
}

/// A shared spline seam is certified by both boundary carriers and spans.
fn shared_spline_boundary(
    topo: &Topology,
    eid: remus_topology::edge::EdgeId,
    target: FaceId,
) -> Result<bool, AlgoError> {
    if !matches!(topo.edge(eid)?.curve(), EdgeCurve::NurbsCurve(_)) {
        return Ok(false);
    }
    for other in remus_topology::explorer::face_edges(topo, target)? {
        if matches!(topo.edge(other)?.curve(), EdgeCurve::NurbsCurve(_))
            && spline_pair_compatible(topo, eid, other)?
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Endpoint matches alone must not join a spline to a chord or another lens.
fn spline_pair_compatible(
    topo: &Topology,
    a: remus_topology::edge::EdgeId,
    b: remus_topology::edge::EdgeId,
) -> Result<bool, AlgoError> {
    let a_edge = topo.edge(a)?;
    let b_edge = topo.edge(b)?;
    match (a_edge.curve(), b_edge.curve()) {
        (EdgeCurve::PerpendicularCylinderSection(_), _)
        | (_, EdgeCurve::PerpendicularCylinderSection(_)) => Ok(false),
        (EdgeCurve::NurbsCurve(a_curve), EdgeCurve::NurbsCurve(b_curve)) => {
            let a_span =
                super::helpers::authoritative_edge_domain(a_edge, a, "shared spline seam")?;
            let b_span =
                super::helpers::authoritative_edge_domain(b_edge, b, "shared spline seam")?;
            Ok(super::helpers::identical_nurbs_span(
                a_curve, a_span, b_curve, b_span,
            ))
        }
        (
            EdgeCurve::NurbsCurve(_),
            EdgeCurve::Line
            | EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_),
        )
        | (
            EdgeCurve::Line
            | EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_),
            EdgeCurve::NurbsCurve(_),
        ) => Ok(false),
        (
            EdgeCurve::Line
            | EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_),
            EdgeCurve::Line
            | EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_),
        ) => Ok(true),
    }
}

/// Exclude an entire positive-weight spline hull from a polygonal partner.
/// A distant spline needs no section witness. Endpoint chords cannot establish
/// this exclusion, and curved partner boundaries retain the refusing path.
fn spline_hull_disjoint_from_line_face(
    topo: &Topology,
    eid: remus_topology::edge::EdgeId,
    target: FaceId,
    tol: Tolerance,
) -> Result<bool, AlgoError> {
    let EdgeCurve::NurbsCurve(curve) = topo.edge(eid)?.curve() else {
        return Ok(false);
    };
    if curve.validate_weights().is_err() {
        return Ok(false);
    }
    let edges = remus_topology::explorer::face_edges(topo, target)?;
    let mut points = Vec::with_capacity(edges.len() * 2);
    for id in edges {
        let edge = topo.edge(id)?;
        if !matches!(edge.curve(), EdgeCurve::Line) {
            return Ok(false);
        }
        points.push(topo.vertex(edge.start())?.point());
        points.push(topo.vertex(edge.end())?.point());
    }
    if points.is_empty() {
        return Ok(false);
    }
    if !curve
        .aabb()
        .expanded(tol.linear)
        .intersects(Aabb3::from_points(points).expanded(tol.linear))
    {
        return Ok(true);
    }
    let FaceSurface::Plane { normal, .. } = topo.face(target)?.surface() else {
        return Ok(false);
    };
    let normal = normal.normalize()?;
    let frame = PlaneFrame2D::new(normal, curve.control_points()[0]);
    let mut min = Point2::new(f64::INFINITY, f64::INFINITY);
    let mut max = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
    for &p in curve.control_points() {
        let q = frame.project(p);
        min = Point2::new(min.x().min(q.x()), min.y().min(q.y()));
        max = Point2::new(max.x().max(q.x()), max.y().max(q.y()));
    }
    min = Point2::new(min.x() - tol.linear, min.y() - tol.linear);
    max = Point2::new(max.x() + tol.linear, max.y() + tol.linear);
    let face = topo.face(target)?;
    let mut polygons = Vec::new();
    for wire_id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        let wire = topo.wire(wire_id)?;
        let mut polygon = Vec::with_capacity(wire.edges().len());
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge())?;
            let a = frame.project(topo.vertex(oe.oriented_start(edge))?.point());
            let b = frame.project(topo.vertex(oe.oriented_end(edge))?.point());
            if segment_intersects_box(a, b, min, max) {
                return Ok(false);
            }
            polygon.push(a);
        }
        if polygon.len() < 3 {
            return Ok(false);
        }
        polygons.push(polygon);
    }
    // No boundary crosses the hull box, so its region membership is constant.
    let center = Point2::new(0.5 * (min.x() + max.x()), 0.5 * (min.y() + max.y()));
    Ok(!point_in_line_polygon_exact(center, &polygons[0])
        || polygons[1..]
            .iter()
            .any(|p| point_in_line_polygon_exact(center, p)))
}

/// Separating axes for a segment and the expanded convex hull box.
/// Exact orientation signs avoid rounded slab-division exclusions at corners.
fn segment_intersects_box(a: Point2, b: Point2, min: Point2, max: Point2) -> bool {
    if a.x().max(b.x()) < min.x()
        || a.x().min(b.x()) > max.x()
        || a.y().max(b.y()) < min.y()
        || a.y().min(b.y()) > max.y()
    {
        return false;
    }
    let corners = [
        min,
        Point2::new(max.x(), min.y()),
        max,
        Point2::new(min.x(), max.y()),
    ];
    let signs = corners.map(|p| remus_math::predicates::orient2d(a, b, p));
    !(signs.iter().all(|&s| s > 0.) || signs.iter().all(|&s| s < 0.))
}

fn point_in_line_polygon_exact(point: Point2, polygon: &[Point2]) -> bool {
    let mut inside = false;
    for i in 0..polygon.len() {
        let (a, b) = (polygon[i], polygon[(i + 1) % polygon.len()]);
        let sign = remus_math::predicates::orient2d(a, b, point);
        if (a.y() <= point.y() && b.y() > point.y() && sign > 0.)
            || (b.y() <= point.y() && a.y() > point.y() && sign < 0.)
        {
            inside = !inside;
        }
    }
    inside
}

/// True when a boundary's exact curve already exists as a section.
/// Spline identity requires equal coefficients and parameter spans; a missing
/// spline witness refuses because endpoint chords are not exact sections.
/// A Circle boundary edge matches its exact arc as
/// a section curve involving either face of the coplanar pair: same circle
/// (center + radius within tolerance) and same endpoints (either orientation).
///
/// Such an edge's chord projection must NOT become a section — the chord and
/// the true arc share both endpoints, and that lens breaks the downstream
/// wire weave (see the rounded-corner cap comment at the call sites). Line
/// boundary edges always return `false`; a co-endpoint line/arc pair can be a
/// genuine lens with material between the two (the in-tube torus-box case) and
/// must keep both curves.
fn matching_boundary_section_exists<'s>(
    topo: &Topology,
    mut sections: impl Iterator<Item = &'s IntersectionCurveDS>,
    face_a: FaceId,
    face_b: FaceId,
    eid: remus_topology::edge::EdgeId,
    tol: Tolerance,
    require_exact_witness: bool,
) -> Result<bool, AlgoError> {
    let edge = topo.edge(eid)?;
    if let EdgeCurve::NurbsCurve(boundary) = edge.curve() {
        let domain =
            super::helpers::authoritative_edge_domain(edge, eid, "coplanar spline section")?;
        let matched = sections.any(|section| {
            (section.face_a == face_a
                || section.face_a == face_b
                || section.face_b == face_a
                || section.face_b == face_b)
                && matches!(&section.curve, EdgeCurve::NurbsCurve(existing)
                    if super::helpers::identical_nurbs_span(existing, section.t_range, boundary, domain))
        });
        if !matched && require_exact_witness {
            return Err(AlgoError::IntersectionFailed(
                "coplanar spline boundary has no certified whole-span section".into(),
            ));
        }
        return Ok(matched);
    }
    let EdgeCurve::Circle(circle) = edge.curve() else {
        return Ok(false);
    };
    let (sv, ev) = (topo.vertex(edge.start())?, topo.vertex(edge.end())?);
    let (p_start, p_end) = (sv.point(), ev.point());
    // Arc midpoint of the boundary edge, so the COMPLEMENTARY arc between the
    // same two endpoints on the same circle does not count as a match (its
    // chord section would then be wrongly suppressed while the true span has
    // no section at all).
    let (d0, d1) =
        super::helpers::authoritative_edge_domain(edge, eid, "coplanar matching-arc check")?;
    let edge_mid = edge
        .curve()
        .evaluate_with_endpoints(0.5 * (d0 + d1), p_start, p_end);
    let close = |a: Point3, b: Point3| (a - b).length() < tol.linear * 10.0;
    Ok(sections.any(|c| {
        let EdgeCurve::Circle(existing) = &c.curve else {
            return false;
        };
        let shares_face =
            c.face_a == face_a || c.face_a == face_b || c.face_b == face_a || c.face_b == face_b;
        // Same geometric circle: center + radius + carrier plane (normals
        // parallel either way — cross-product test). Same-center same-radius
        // circles in DIFFERENT planes (two great circles of a sphere) can
        // still share two endpoints and must not match.
        if !shares_face
            || (existing.center() - circle.center()).length() > tol.linear * 10.0
            || (existing.radius() - circle.radius()).abs() > tol.linear * 10.0
            || existing.normal().cross(circle.normal()).length() > tol.angular.max(1e-9)
        {
            return false;
        }
        let s = existing.evaluate(c.t_range.0);
        let e = existing.evaluate(c.t_range.1);
        let m = existing.evaluate(0.5 * (c.t_range.0 + c.t_range.1));
        close(m, edge_mid)
            && ((close(s, p_start) && close(e, p_end)) || (close(s, p_end) && close(e, p_start)))
    }))
}

/// Whether a circular boundary edge lies whole within an existing section of
/// the target face with a face the edge bounds.
///
/// A coplanar pass projects a boundary edge into the target by its chord, and
/// a chord is not the arc: wherever the arc already runs as a section of the
/// target, the chord is a second, different curve between points of the same
/// circle, and the splitter cannot reconcile the two (a lens of chord and
/// arc). [`matching_boundary_section_exists`] skips the chord when one section
/// matches the edge end to end; a section phase FF clipped to the target is
/// often longer than the edge, which the operand splits at its own vertices.
///
/// The edge is skipped here only when, exactly:
///
/// - the circles' coordinate magnitude leaves a rounding bound (64 units of
///   `f64::EPSILON` at it) no more than a sixteenth of the linear
///   tolerance: farther out, the arithmetic cannot tell a short section from
///   a covering one, and the chord is kept as on `main`;
/// - a section of `target` with a face `X` lies on the edge's own circle:
///   centre, radius and normal equal to the edge's within a rounding bound
///   (each centre coordinate at its own magnitude or the radius, the
///   radius at itself, the arc's ends at the circles' coordinate
///   magnitude), so a concentric circle of another radius, or one moved off
///   the plane, however close, keeps the chord;
/// - the edge is an edge of `X`, so the section is `X`'s own trace along the
///   edge: no later pass drops a piece of it that runs along `X`'s boundary
///   (the section-pave pass drops a leaf only when it is certified strictly off
///   its face);
/// - the edge's whole arc, read from its two vertices in the section circle's
///   own angle (so a far frame or a large radius costs no precision beyond the
///   circle's), lies within the section's parameter range up to the rounding
///   of the angles computed and no further: a section short of either end of
///   the arc by more than that keeps the chord, and only a shortfall the arithmetic
///   cannot tell from a shared end is read as one (sections and arcs often
///   end at the same vertex); the vertices' sweep agrees with the edge's
///   domain within the bound; the arc the edge's own domain defines, its
///   ends evaluated on the edge's circle and read in the same angle (its
///   start beside the vertices' start, its end one domain sweep on, never
///   each end wrapped on its own), has each end within its vertex's
///   tolerance, and at most sixteen linear tolerances, of the vertices'
///   end, plus rounding, and lies within the section's range too (vertices
///   may sit anywhere within their tolerance of the arc's ends, so a
///   section that reaches only the vertices, short of the domain's end,
///   keeps the chord; a section is never read as a whole turn that holds
///   any arc), its range within two turns of zero (where lifting the arcs
///   by whole turns into it costs only rounding, the comparison's whole
///   allowance); and the edge's ends and midpoint lie on the circle within
///   ten linear tolerances.
///
/// The comparison of the arc's ends with the section's range allows only
/// the rounding of the two angles compared: `project` subtracts the circle's
/// centre from a point before `atan2`, so its error is half a unit in the
/// last place of the operands' magnitude per coordinate, divided by the
/// radius, plus a few units in the last place of the angle. A section short
/// of the arc by more than that keeps the chord (at a centre `1e5` out on a
/// unit circle, a gap of `1e-9` is twenty times that bound). The sweep and
/// end-reach checks allow the coarser rounding bound above, at most
/// `tol / 16` as a length on the circle.
///
/// The target then already carries the edge's exact trace, and the chord
/// would only add a wrong copy of it.
fn arc_within_section_on_target<'s>(
    topo: &Topology,
    sections: impl Iterator<Item = &'s IntersectionCurveDS>,
    target: FaceId,
    eid: remus_topology::edge::EdgeId,
    tol: Tolerance,
) -> Result<bool, AlgoError> {
    use std::f64::consts::TAU;
    let edge = topo.edge(eid)?;
    let EdgeCurve::Circle(circle) = edge.curve() else {
        return Ok(false);
    };
    let (d0, d1) =
        super::helpers::authoritative_edge_domain(edge, eid, "coplanar contained-arc check")?;
    let sweep = d1 - d0;
    if !(sweep > 0.0 && sweep < TAU) {
        return Ok(false);
    }
    let (p_start, p_end) = (
        topo.vertex(edge.start())?.point(),
        topo.vertex(edge.end())?.point(),
    );
    let p_mid = circle.evaluate(0.5 * (d0 + d1));
    let (p_d0, p_d1) = (circle.evaluate(d0), circle.evaluate(d1));
    let (start_tol, end_tol) = (
        topo.vertex(edge.start())?.tolerance(),
        topo.vertex(edge.end())?.tolerance(),
    );
    let near = 10.0 * tol.linear;
    let magnitude = |p: Point3| p.x().abs().max(p.y().abs()).max(p.z().abs());
    for section in sections {
        let other = if section.face_a == target {
            section.face_b
        } else if section.face_b == target {
            section.face_a
        } else {
            continue;
        };
        let EdgeCurve::Circle(existing) = &section.curve else {
            continue;
        };
        let radius = existing.radius();
        let scale = magnitude(existing.center())
            .max(magnitude(circle.center()))
            .max(radius)
            .max(circle.radius());
        let rounding = 64.0 * f64::EPSILON * scale;
        // Each centre coordinate is compared at its own magnitude, so a
        // large coordinate never hides a difference in a small one.
        let (a, b) = (existing.center(), circle.center());
        let centres_differ = [(a.x(), b.x()), (a.y(), b.y()), (a.z(), b.z())]
            .into_iter()
            .any(|(p, q)| (p - q).abs() > 64.0 * f64::EPSILON * p.abs().max(q.abs()).max(radius));
        if !(rounding.is_finite() && radius > near && rounding <= tol.linear / 16.0)
            || centres_differ
            || (radius - circle.radius()).abs() > 64.0 * f64::EPSILON * radius.max(circle.radius())
            || existing.normal().cross(circle.normal()).length() > 64.0 * f64::EPSILON
        {
            continue;
        }
        let on_circle = |point: Point3| {
            let offset = point - existing.center();
            let axial = offset.dot(existing.normal());
            let radial = (offset - existing.normal() * axial).length();
            axial.abs() <= near && (radial - radius).abs() <= near
        };
        if !(on_circle(p_start) && on_circle(p_end) && on_circle(p_mid)) {
            continue;
        }
        // The section's range is read beside the vertices' angles, which lie
        // within a turn of zero; a range farther out is lifted by arithmetic
        // whose rounding (and `TAU`'s own error per turn) no slack covers.
        let (s0, s1) = section.t_range;
        if !(s0.is_finite()
            && s1.is_finite()
            && s1 > s0
            && s1 - s0 <= TAU
            && s0.abs().max(s1.abs()) <= 2.0 * TAU)
        {
            continue;
        }
        // The edge's arc as an interval of the section circle's angle, from
        // its own two vertices: it turns with the section's angle when the
        // normals agree, against it otherwise.
        let along = existing.normal().dot(circle.normal()) > 0.0;
        let (from, to) = if along {
            (existing.project(p_start), existing.project(p_end))
        } else {
            (existing.project(p_end), existing.project(p_start))
        };
        let slack = rounding / radius;
        let arc = (to - from).rem_euclid(TAU);
        if (arc - sweep).abs() > 2.0 * slack {
            continue;
        }
        // The vertices may sit anywhere within their tolerance of the arc's
        // ends, so the arc the edge's own domain defines is read too. Its
        // start is read beside the vertices' start, and its end one domain
        // sweep on from its start, never each end on its own (an end wrapped
        // alone can land a period away); each end must lie within its
        // vertex's tolerance, at most sixteen linear tolerances, of the
        // vertices' end (as an angle, plus rounding), and the section must
        // hold both arcs.
        let (curve_from, curve_to) = if along {
            (existing.project(p_d0), existing.project(p_d1))
        } else {
            (existing.project(p_d1), existing.project(p_d0))
        };
        let (from_tol, to_tol) = if along {
            (start_tol, end_tol)
        } else {
            (end_tol, start_tol)
        };
        let reach = |vertex_tol: f64| vertex_tol.min(16.0 * tol.linear) / radius + slack;
        let turn =
            |angle: f64| (angle + std::f64::consts::PI).rem_euclid(TAU) - std::f64::consts::PI;
        let domain_from = from + turn(curve_from - from);
        let domain_to = domain_from + (curve_to - domain_from).rem_euclid(TAU);
        if !(domain_from.is_finite() && domain_to.is_finite())
            || (domain_from - from).abs() > reach(from_tol)
            || (domain_to - domain_from - sweep).abs() > 2.0 * slack
            || (domain_to - (from + arc)).abs() > reach(to_tol)
        {
            continue;
        }
        // The union of both arcs, lifted to start within the section's
        // range, must end within it. No section is read as a whole turn: a
        // section whose range falls short of a turn by more than rounding
        // keeps the chord unless it holds the arc itself. The ends are
        // compared with only the rounding of the angles computed: `project`
        // subtracts the centre (half a unit in the last place of the
        // operands' magnitude per coordinate, divided by the radius as an
        // angle), takes two dot products and `atan2` (a few units in the
        // last place of an angle within a turn), and `lift` bounds lifting
        // and adding at the range's magnitude. Any gap longer than that
        // keeps the chord.
        let lift = 8.0 * f64::EPSILON * (s0.abs().max(s1.abs()) + TAU);
        let rounding_angles = 4.0f64.mul_add(f64::EPSILON * (scale / radius + TAU), lift);
        let lower = from.min(domain_from);
        let upper = (from + arc).max(domain_to);
        let low = lower + TAU * ((s0 - rounding_angles - lower) / TAU).ceil();
        if !rounding_angles.is_finite() || low + (upper - lower) > s1 + rounding_angles {
            continue;
        }
        if remus_topology::explorer::face_edges(topo, other)?.contains(&eid) {
            log::debug!(
                "FF-coplanar: arc edge {eid:?} lies within section of {target:?} and {other:?}; no chord"
            );
            return Ok(true);
        }
    }
    Ok(false)
}

/// True when a boundary edge is a shared boundary segment of the target face:
/// both endpoints lie on the SAME target boundary edge (collinear with it).
/// Such an edge is the faces' common boundary, not a dividing section. An edge
/// whose endpoints sit on DIFFERENT target edges crosses the interior and is a
/// genuine section.
fn is_shared_boundary_edge(
    p2d_start: Point2,
    p2d_end: Point2,
    target_edges: &[BoundaryEdge],
    tol: f64,
) -> bool {
    let start_edge_idx = which_boundary_edge(p2d_start, target_edges, tol);
    let end_edge_idx = which_boundary_edge(p2d_end, target_edges, tol);
    matches!((start_edge_idx, end_edge_idx), (Some(si), Some(ei)) if si == ei)
}

/// Clip a coplanar section edge to the target face polygon, returning the
/// 3D endpoints of each connected sub-segment inside the polygon. Returns
/// an empty list when the whole segment is outside.
///
/// A face-b boundary edge that straddles the target boundary (one endpoint
/// inside the wall, the other outside, e.g. a faceted scoop ramp leaving the
/// cavity wall) would otherwise contribute a section that overshoots the wall
/// or — if its midpoint falls outside — none at all, leaving the section chain
/// dangling at an interior vertex so the wall never splits. Clipping at the
/// boundary crossing lands the chain endpoint exactly on the wall edge, so the
/// face partitions. A fully-inside edge is returned unchanged.
fn clip_section_to_polygon(
    p2d_start: Point2,
    p2d_end: Point2,
    p3d_start: Point3,
    p3d_end: Point3,
    polygon: &[Point2],
    tol: f64,
) -> Vec<(Point3, Point3)> {
    let inside = |p: Point2| point_in_polygon_2d(p, polygon);

    // Parameter(s) along the segment where it crosses a polygon edge.
    let d = Point2::new(p2d_end.x() - p2d_start.x(), p2d_end.y() - p2d_start.y());
    let seg_len = d.x().hypot(d.y());
    if seg_len < tol {
        return Vec::new();
    }
    let mut ts: Vec<f64> = Vec::new();
    let n = polygon.len();
    for i in 0..n {
        let a = polygon[i];
        let b = polygon[(i + 1) % n];
        let e = Point2::new(b.x() - a.x(), b.y() - a.y());
        let denom = d.x() * e.y() - d.y() * e.x();
        if denom.abs() < 1e-15 {
            continue;
        }
        let t = ((a.x() - p2d_start.x()) * e.y() - (a.y() - p2d_start.y()) * e.x()) / denom;
        let u = ((a.x() - p2d_start.x()) * d.y() - (a.y() - p2d_start.y()) * d.x()) / denom;
        if (-1e-9..=1.0 + 1e-9).contains(&t) && (-1e-9..=1.0 + 1e-9).contains(&u) {
            ts.push(t.clamp(0.0, 1.0));
        }
    }
    ts.push(0.0);
    ts.push(1.0);
    // hot: 32,768+ calls in one criterion --test + native perf pass.
    #[allow(clippy::disallowed_methods)]
    ts.sort_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
    ts.dedup_by(|x, y| (*x - *y).abs() < 1e-9);

    // Keep disconnected interior intervals separate. Even when both endpoints
    // are inside, the segment can cross the exterior of a concave face.
    let mut intervals: Vec<(f64, f64)> = Vec::new();
    for w in ts.windows(2) {
        let (ta, tb) = (w[0], w[1]);
        if tb - ta < 1e-9 {
            continue;
        }
        let tm = 0.5 * (ta + tb);
        let mid = Point2::new(p2d_start.x() + d.x() * tm, p2d_start.y() + d.y() * tm);
        if inside(mid) {
            if let Some(last) = intervals.last_mut()
                && (last.1 - ta).abs() < 1e-9
            {
                last.1 = tb;
            } else {
                intervals.push((ta, tb));
            }
        }
    }
    let lerp = |t: f64| -> Point3 {
        Point3::new(
            p3d_start.x() + (p3d_end.x() - p3d_start.x()) * t,
            p3d_start.y() + (p3d_end.y() - p3d_start.y()) * t,
            p3d_start.z() + (p3d_end.z() - p3d_start.z()) * t,
        )
    };
    intervals
        .into_iter()
        .filter(|(ta, tb)| (tb - ta) * seg_len >= tol)
        .map(|(ta, tb)| (lerp(ta), lerp(tb)))
        .collect()
}

/// Create a section edge and register it in the GFA arena.
/// Create a CommonBlock linking leaf PaveBlocks of two coincident boundary edges.
///
/// For flush-face (touching) booleans, A's boundary edge and B's boundary edge
/// overlap at the shared face boundary. Linking their PaveBlocks via a
/// CommonBlock ensures they share the same split edge, enabling
/// `merge_duplicate_edges` to recognize them as the same geometric edge.
fn create_coplanar_common_block(
    arena: &mut GfaArena,
    a_edge: remus_topology::edge::EdgeId,
    b_edge: remus_topology::edge::EdgeId,
) {
    let get_leaves = |edge: remus_topology::edge::EdgeId| -> Vec<PaveBlockId> {
        arena
            .edge_pave_blocks
            .get(&edge)
            .map(|pbs| {
                pbs.iter()
                    .copied()
                    .filter(|&pb_id| {
                        arena
                            .pave_blocks
                            .get(pb_id)
                            .is_some_and(|pb| pb.children.is_empty())
                    })
                    .collect()
            })
            .unwrap_or_default()
    };

    let a_leaves = get_leaves(a_edge);
    let b_leaves = get_leaves(b_edge);

    // For now, handle the simple case: both edges have exactly 1 leaf PB.
    // More complex cases (split edges with multiple children) need position
    // matching to pair the correct leaf PBs.
    if a_leaves.len() == 1 && b_leaves.len() == 1 {
        let a_pb = a_leaves[0];
        let b_pb = b_leaves[0];

        // Skip if both PBs are already in the same CB, or either
        // is in a different CB (merging CBs deferred to Phase 5).
        let a_cb = arena.pb_to_cb.get(&a_pb).copied();
        let b_cb = arena.pb_to_cb.get(&b_pb).copied();
        if (a_cb.is_some() && a_cb == b_cb) || a_cb.is_some() || b_cb.is_some() {
            return;
        }

        arena.create_common_block(vec![a_pb, b_pb]);

        log::debug!("coplanar CommonBlock: edge {a_edge:?} + {b_edge:?} (PBs {a_pb:?} + {b_pb:?})");
    }
}

#[allow(clippy::unnecessary_wraps)]
fn create_section_edge(
    topo: &mut Topology,
    arena: &mut GfaArena,
    face_a: FaceId,
    face_b: FaceId,
    p3d_start: Point3,
    p3d_end: Point3,
    tol: Tolerance,
) -> Result<(), AlgoError> {
    let edge_length = (p3d_end - p3d_start).length();
    if edge_length < tol.linear {
        // Degenerate edge, skip
        return Ok(());
    }

    let start_vid = find_or_create_vertex(topo, arena, p3d_start, tol);
    let end_vid = find_or_create_vertex(topo, arena, p3d_end, tol);

    let edge = Edge::new(start_vid, end_vid, EdgeCurve::Line);
    let edge_id = topo.add_edge(edge);

    // EdgeCurve::Line uses normalized parameter space [0, 1].
    let start_pave = Pave::new(start_vid, 0.0);
    let end_pave = Pave::new(end_vid, 1.0);
    let pb = PaveBlock::new(edge_id, start_pave, end_pave);
    let pb_id = arena.pave_blocks.alloc(pb);

    // Register in edge_pave_blocks so ForceInterfEE can detect overlaps
    // between this section PB and boundary-edge PBs with the same
    // endpoints. This creates CommonBlocks → shared split edges →
    // manifold shell connectivity between coplanar sub-faces.
    arena
        .edge_pave_blocks
        .entry(edge_id)
        .or_default()
        .push(pb_id);

    let bbox = Aabb3 {
        min: Point3::new(
            p3d_start.x().min(p3d_end.x()),
            p3d_start.y().min(p3d_end.y()),
            p3d_start.z().min(p3d_end.z()),
        ),
        max: Point3::new(
            p3d_start.x().max(p3d_end.x()),
            p3d_start.y().max(p3d_end.y()),
            p3d_start.z().max(p3d_end.z()),
        ),
    };

    let curve_index = arena.curves.len();
    arena.curves.push(IntersectionCurveDS {
        curve: EdgeCurve::Line,
        face_a,
        face_b,
        bbox,
        pave_blocks: vec![pb_id],
        t_range: (0.0, 1.0),
        paved: false,
    });

    arena.interference.ff.push(Interference::FF {
        f1: face_a,
        f2: face_b,
        curve_index,
    });

    log::debug!(
        "FF-coplanar: faces {face_a:?} and {face_b:?} section edge \
         (curve_index={curve_index}, edge={edge_id:?}, pb={pb_id:?})",
    );

    Ok(())
}

/// Find an existing vertex near the point, or create a new one.
fn find_or_create_vertex(
    topo: &mut Topology,
    arena: &GfaArena,
    point: Point3,
    tol: Tolerance,
) -> remus_topology::vertex::VertexId {
    if let Some(vid) = find_nearby_pave_vertex(topo, arena, point, tol) {
        return vid;
    }
    topo.add_vertex(Vertex::new(point, tol.linear))
}

// ---------------------------------------------------------------------------
// 2D geometry helpers
// ---------------------------------------------------------------------------

/// Minimal plane frame for 3D ↔ 2D projection (same logic as
/// `builder::plane_frame::PlaneFrame` but kept local to avoid coupling).
struct PlaneFrame2D {
    origin: Point3,
    u_axis: Vec3,
    v_axis: Vec3,
}

impl PlaneFrame2D {
    fn new(normal: Vec3, origin: Point3) -> Self {
        let seed = if normal.x().abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let u_raw = normal.cross(seed);
        let u_axis = u_raw.normalize().unwrap_or(Vec3::new(1.0, 0.0, 0.0));
        let v_axis = normal.cross(u_axis);
        Self {
            origin,
            u_axis,
            v_axis,
        }
    }

    fn project(&self, p: Point3) -> Point2 {
        let d = p - self.origin;
        Point2::new(d.dot(self.u_axis), d.dot(self.v_axis))
    }
}

/// Ray-casting point-in-polygon test.
///
/// Returns `true` if `pt` is strictly inside `polygon` (CCW or CW vertex order).
fn point_in_polygon_2d(pt: Point2, polygon: &[Point2]) -> bool {
    if polygon.len() < 3 {
        return false;
    }

    let mut inside = false;
    let n = polygon.len();
    let mut j = n - 1;

    for i in 0..n {
        let pi = polygon[i];
        let pj = polygon[j];

        let yi = pi.y();
        let yj = pj.y();
        let xi = pi.x();
        let xj = pj.x();

        if ((yi > pt.y()) != (yj > pt.y())) && (pt.x() < (xj - xi) * (pt.y() - yi) / (yj - yi) + xi)
        {
            inside = !inside;
        }

        j = i;
    }

    inside
}

/// Return the index of the boundary edge that the point lies on, if any.
fn which_boundary_edge(pt: Point2, edges: &[BoundaryEdge], tol: f64) -> Option<usize> {
    edges
        .iter()
        .position(|&(_, a, b, _, _)| point_on_segment_2d(pt, a, b, tol))
}

/// Check if a 2D point lies on a line segment within tolerance.
fn point_on_segment_2d(pt: Point2, a: Point2, b: Point2, tol: f64) -> bool {
    let ab = Point2::new(b.x() - a.x(), b.y() - a.y());
    let ap = Point2::new(pt.x() - a.x(), pt.y() - a.y());

    let ab_len_sq = ab.x() * ab.x() + ab.y() * ab.y();
    if ab_len_sq < tol * tol {
        // Degenerate segment — just check distance to endpoint
        return ap.x() * ap.x() + ap.y() * ap.y() <= tol * tol;
    }

    let t = (ap.x() * ab.x() + ap.y() * ab.y()) / ab_len_sq;
    if t < -tol || t > 1.0 + tol {
        return false;
    }

    let closest_x = a.x() + t.clamp(0.0, 1.0) * ab.x();
    let closest_y = a.y() + t.clamp(0.0, 1.0) * ab.y();
    let dx = pt.x() - closest_x;
    let dy = pt.y() - closest_y;

    dx * dx + dy * dy <= tol * tol
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]
    use super::*;
    use remus_math::curves::Circle3D;

    fn oracle_polygon(topo: &mut Topology, coordinates: &[(f64, f64)]) -> FaceId {
        use remus_topology::wire::{OrientedEdge, Wire};
        let vertices: Vec<_> = coordinates
            .iter()
            .map(|&(x, y)| topo.add_vertex(Vertex::new(Point3::new(x, y, 0.), 1e-7)))
            .collect();
        let edges = (0..vertices.len())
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
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        remus_topology::builder::make_planar_face_from_wire(topo, wire).unwrap()
    }

    fn oracle_spline(topo: &mut Topology, points: [Point3; 3]) -> remus_topology::edge::EdgeId {
        let a = topo.add_vertex(Vertex::new(points[0], 1e-7));
        let b = topo.add_vertex(Vertex::new(points[2], 1e-7));
        let curve = remus_math::nurbs::curve::NurbsCurve::new(
            2,
            vec![0., 0., 0., 1., 1., 1.],
            points.to_vec(),
            vec![1.; 3],
        )
        .unwrap();
        let mut edge = Edge::new(a, b, EdgeCurve::NurbsCurve(curve));
        edge.set_trim(Some((0., 1.)));
        topo.add_edge(edge)
    }

    #[test]
    fn concave_face_exclusion_never_uses_a_spline_chord() {
        let mut topo = Topology::new();
        let target = oracle_polygon(
            &mut topo,
            &[
                (0., 0.),
                (4., 0.),
                (4., 4.),
                (3., 4.),
                (3., 1.),
                (1., 1.),
                (1., 4.),
                (0., 4.),
            ],
        );
        let outside = oracle_spline(
            &mut topo,
            [
                Point3::new(1.5, 2., 0.),
                Point3::new(2., 3., 0.),
                Point3::new(2.5, 2., 0.),
            ],
        );
        let possible_crossing = oracle_spline(
            &mut topo,
            [
                Point3::new(1.5, 2., 0.),
                Point3::new(2., -1., 0.),
                Point3::new(2.5, 2., 0.),
            ],
        );
        assert!(
            spline_hull_disjoint_from_line_face(&topo, outside, target, Tolerance::new()).unwrap()
        );
        assert!(
            !spline_hull_disjoint_from_line_face(
                &topo,
                possible_crossing,
                target,
                Tolerance::new()
            )
            .unwrap()
        );
        let square = oracle_polygon(&mut topo, &[(0., 0.), (4., 0.), (4., 4.), (0., 4.)]);
        let hole = oracle_polygon(&mut topo, &[(1., 1.), (3., 1.), (3., 3.5), (1., 3.5)]);
        let inner = topo.face(hole).unwrap().outer_wire();
        let outer = topo.face(square).unwrap().outer_wire();
        topo.set_face_boundary_wires(square, outer, vec![inner])
            .unwrap();
        assert!(
            spline_hull_disjoint_from_line_face(&topo, outside, square, Tolerance::new()).unwrap()
        );
        assert!(
            !spline_hull_disjoint_from_line_face(
                &topo,
                possible_crossing,
                square,
                Tolerance::new()
            )
            .unwrap()
        );
    }

    #[test]
    fn shared_spline_caps_need_no_regular_ff_section_witness() {
        let mut topo = Topology::new();
        let face = oracle_polygon(&mut topo, &[(0., 0.), (2., 0.), (2., 2.), (0., 2.)]);
        let boundary = remus_topology::explorer::face_edges(&topo, face).unwrap()[0];
        let curved = oracle_spline(
            &mut topo,
            [
                Point3::new(0., 0., 0.),
                Point3::new(1., -1., 0.),
                Point3::new(2., 0., 0.),
            ],
        );
        let curve = topo.edge(curved).unwrap().curve().clone();
        topo.edge_mut(boundary).unwrap().set_curve(curve);
        topo.edge_mut(boundary).unwrap().set_trim(Some((0., 1.)));
        let partner = topo.add_face(topo.face(face).unwrap().clone());
        assert!(shared_spline_boundary(&topo, boundary, partner).unwrap());
        let mut arena = GfaArena::new();
        process_coplanar_pair(
            &mut topo,
            face,
            Vec3::new(0., 0., 1.),
            partner,
            Tolerance::new(),
            &mut arena,
            &DetHashSet::default(),
            &mut ArenaFaceIndex::default(),
        )
        .unwrap();
        let a = Point3::new(0., 0., 0.);
        let b = Point3::new(2., 0., 0.);
        assert!(
            arena.curves.iter().all(|section| {
                (section.bbox.min - a).length() > 1e-7 || (section.bbox.max - b).length() > 1e-7
            }),
            "a shared spline seam must not mint its chord"
        );
        let lens = oracle_spline(
            &mut topo,
            [
                Point3::new(0., 0., 0.),
                Point3::new(1., 1., 0.),
                Point3::new(2., 0., 0.),
            ],
        );
        assert!(!spline_pair_compatible(&topo, boundary, lens).unwrap());
        let line = topo.add_edge(Edge::new(
            topo.edge(boundary).unwrap().start(),
            topo.edge(boundary).unwrap().end(),
            EdgeCurve::Line,
        ));
        assert!(!spline_pair_compatible(&topo, boundary, line).unwrap());
    }

    #[test]
    fn spline_exclusion_uses_the_whole_hull_and_a_polygonal_partner() {
        use remus_math::nurbs::curve::NurbsCurve;
        let mut topo = Topology::new();
        let face = remus_topology::test_utils::make_unit_square_face(&mut topo);
        let mut edge = |middle_x| {
            let a = Point3::new(2.0, 0.0, 0.0);
            let b = Point3::new(2.0, 1.0, 0.0);
            let va = topo.add_vertex(Vertex::new(a, 1e-7));
            let vb = topo.add_vertex(Vertex::new(b, 1e-7));
            let curve = remus_topology::edge::EdgeCurve::NurbsCurve(
                NurbsCurve::new(
                    2,
                    vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                    vec![a, Point3::new(middle_x, 0.5, 0.0), b],
                    vec![1.0; 3],
                )
                .unwrap(),
            );
            topo.add_edge(Edge::new(va, vb, curve))
        };
        let outside = edge(3.0);
        let crossing = edge(-2.0);
        assert!(
            spline_hull_disjoint_from_line_face(&topo, outside, face, Tolerance::new()).unwrap()
        );
        assert!(
            !spline_hull_disjoint_from_line_face(&topo, crossing, face, Tolerance::new()).unwrap()
        );
        // An endpoint box cannot enclose this curved partner boundary.
        let boundary = remus_topology::explorer::face_edges(&topo, face).unwrap()[0];
        let replacement = topo.edge(crossing).unwrap().curve().clone();
        topo.edge_mut(boundary).unwrap().set_curve(replacement);
        assert!(
            !spline_hull_disjoint_from_line_face(&topo, outside, face, Tolerance::new()).unwrap()
        );
    }

    #[test]
    fn strict_profile_guard_qualifies_bezier_rows_but_not_fitted_multispans() {
        use remus_math::nurbs::{NurbsCurve, NurbsSurface};
        for (knots, count, expected) in [
            (vec![0., 0., 0., 0., 1., 1., 1., 1.], 4, true),
            (vec![0., 0., 0., 0., 0.5, 1., 1., 1., 1.], 5, false),
        ] {
            let mut topo = Topology::new();
            let face = remus_topology::test_utils::make_unit_square_face(&mut topo);
            let edge = remus_topology::explorer::face_edges(&topo, face).unwrap()[0];
            let row: Vec<_> = (0..count)
                .map(|i| Point3::new(f64::from(i), 0., 0.))
                .collect();
            let translated = row.iter().map(|&p| p + Vec3::new(0., 0., 2.)).collect();
            let curve =
                NurbsCurve::new(3, knots.clone(), row.clone(), vec![1.; row.len()]).unwrap();
            topo.edge_mut(edge)
                .unwrap()
                .set_curve(EdgeCurve::NurbsCurve(curve.clone()));
            let surface = NurbsSurface::new(
                1,
                3,
                vec![0., 0., 1., 1.],
                knots,
                vec![row, translated],
                vec![vec![1.; count as usize]; 2],
            )
            .unwrap();
            topo.face_mut(face)
                .unwrap()
                .set_surface(FaceSurface::Nurbs(surface));
            assert_eq!(
                ruled_profile_edges(&topo, std::iter::once(face))
                    .unwrap()
                    .contains(&edge),
                expected
            );
            topo.edge_mut(edge)
                .unwrap()
                .set_curve(EdgeCurve::NurbsCurve(curve.reversed()));
            assert_eq!(
                ruled_profile_edges(&topo, std::iter::once(face))
                    .unwrap()
                    .contains(&edge),
                expected
            );
            topo.edge_mut(edge).unwrap().set_trim(Some(curve.domain()));
            let no_sections = GfaArena::new();
            assert!(
                matching_boundary_section_exists(
                    &topo,
                    no_sections.curves.iter(),
                    face,
                    face,
                    edge,
                    Tolerance::new(),
                    expected
                )
                .is_err()
                    == expected
            );
        }
    }

    #[test]
    fn spline_chord_is_suppressed_only_with_a_whole_span_coefficient_witness() {
        use remus_math::nurbs::curve::NurbsCurve;
        use remus_topology::wire::{OrientedEdge, Wire};

        let mut topo = Topology::new();
        let points = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(2.0, 2.0, 0.0),
            Point3::new(0.0, 2.0, 0.0),
        ];
        let vertices = points.map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
        let spline = |y| {
            NurbsCurve::new(
                2,
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                vec![points[0], Point3::new(1.0, y, 0.0), points[1]],
                vec![1.0; 3],
            )
            .unwrap()
        };
        let boundary = spline(-1.0);
        let mut boundary_edge = Edge::new(
            vertices[0],
            vertices[1],
            EdgeCurve::NurbsCurve(boundary.clone()),
        );
        boundary_edge.set_trim(Some((0.0, 1.0)));
        let eid = topo.add_edge(boundary_edge);
        let mut edges = vec![OrientedEdge::new(eid, true)];
        for i in 1..4 {
            edges.push(OrientedEdge::new(
                topo.add_edge(Edge::new(
                    vertices[i],
                    vertices[(i + 1) % 4],
                    EdgeCurve::Line,
                )),
                true,
            ));
        }
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        let face = remus_topology::builder::make_planar_face_from_wire(&mut topo, wire).unwrap();
        let mut arena = GfaArena::new();
        assert!(
            matching_boundary_section_exists(
                &topo,
                arena.curves.iter(),
                face,
                face,
                eid,
                Tolerance::new(),
                true
            )
            .is_err()
        );
        arena.curves.push(IntersectionCurveDS {
            curve: EdgeCurve::NurbsCurve(spline(1.0)),
            face_a: face,
            face_b: face,
            bbox: boundary.aabb(),
            pave_blocks: vec![],
            t_range: (0.0, 1.0),
            paved: false,
        });
        assert!(
            matching_boundary_section_exists(
                &topo,
                arena.curves.iter(),
                face,
                face,
                eid,
                Tolerance::new(),
                true
            )
            .is_err(),
            "co-endpoint lens is a different curve"
        );
        arena.curves[0].curve = EdgeCurve::NurbsCurve(boundary.clone());
        arena.curves[0].t_range = (0.25, 0.75);
        assert!(
            matching_boundary_section_exists(
                &topo,
                arena.curves.iter(),
                face,
                face,
                eid,
                Tolerance::new(),
                true
            )
            .is_err(),
            "a subspan cannot replace the whole boundary"
        );
        arena.curves[0].t_range = (0.0, 1.0);
        assert!(
            matching_boundary_section_exists(
                &topo,
                arena.curves.iter(),
                face,
                face,
                eid,
                Tolerance::new(),
                true
            )
            .unwrap()
        );
        arena.curves[0].curve = EdgeCurve::NurbsCurve(boundary.reversed());
        assert!(
            matching_boundary_section_exists(
                &topo,
                arena.curves.iter(),
                face,
                face,
                eid,
                Tolerance::new(),
                true
            )
            .unwrap()
        );
        arena.curves[0].t_range = (0.75, 0.25);
        assert!(
            matching_boundary_section_exists(
                &topo,
                arena.curves.iter(),
                face,
                face,
                eid,
                Tolerance::new(),
                true
            )
            .is_err()
        );
    }

    #[test]
    fn concave_clipping_preserves_disconnected_intervals() {
        // U-shaped face: the horizontal section must never bridge its opening.
        let polygon = [
            (0.0, 0.0),
            (4.0, 0.0),
            (4.0, 4.0),
            (3.0, 4.0),
            (3.0, 1.0),
            (1.0, 1.0),
            (1.0, 4.0),
            (0.0, 4.0),
        ]
        .map(|(x, y)| Point2::new(x, y));
        for (start, end, expected) in [
            (-1.0, 5.0, [(0.0, 1.0), (3.0, 4.0)]),
            (0.5, 3.5, [(0.5, 1.0), (3.0, 3.5)]),
            (3.5, 0.5, [(3.5, 3.0), (1.0, 0.5)]),
        ] {
            let sections = clip_section_to_polygon(
                Point2::new(start, 2.0),
                Point2::new(end, 2.0),
                Point3::new(start, 2.0, 7.0),
                Point3::new(end, 2.0, 7.0),
                &polygon,
                1e-7,
            );
            assert_eq!(sections.len(), 2, "{sections:?}");
            for ((a, b), (x0, x1)) in sections.into_iter().zip(expected) {
                assert!((a.x() - x0).abs() < 1e-10);
                assert!((b.x() - x1).abs() < 1e-10);
                assert!((a.y() - 2.0).abs() < 1e-10 && (b.y() - 2.0).abs() < 1e-10);
                assert!((a.z() - 7.0).abs() < 1e-10 && (b.z() - 7.0).abs() < 1e-10);
            }
        }
    }

    #[test]
    fn point_in_unit_square() {
        let square = vec![
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(1.0, 1.0),
            Point2::new(0.0, 1.0),
        ];
        assert!(point_in_polygon_2d(Point2::new(0.5, 0.5), &square));
        assert!(!point_in_polygon_2d(Point2::new(2.0, 0.5), &square));
        assert!(!point_in_polygon_2d(Point2::new(-0.1, 0.5), &square));
    }

    #[test]
    fn point_on_segment() {
        let a = Point2::new(0.0, 0.0);
        let b = Point2::new(1.0, 0.0);
        assert!(point_on_segment_2d(Point2::new(0.5, 0.0), a, b, 1e-7));
        assert!(!point_on_segment_2d(Point2::new(0.5, 1.0), a, b, 1e-7));
        assert!(point_on_segment_2d(Point2::new(0.0, 0.0), a, b, 1e-7));
        assert!(point_on_segment_2d(Point2::new(1.0, 0.0), a, b, 1e-7));
    }

    /// A unit circle in the `z = 0` plane whose zero angle points along `x`.
    fn unit_circle() -> Circle3D {
        Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1.0,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    }

    /// A boundary edge on [`unit_circle`] trimmed to `trim`, in its order.
    fn unit_arc(topo: &mut Topology, trim: (f64, f64)) -> remus_topology::edge::EdgeId {
        let circle = unit_circle();
        let a = topo.add_vertex(Vertex::new(circle.evaluate(trim.0), 1e-7));
        let b = topo.add_vertex(Vertex::new(circle.evaluate(trim.1), 1e-7));
        let mut edge = Edge::new(a, b, EdgeCurve::Circle(circle));
        edge.set_trim(Some(trim));
        topo.add_edge(edge)
    }

    /// The section edges `create_boundary_sections` adds for the boundary
    /// circle edge `eid` (traversed from its start vertex to its end) against
    /// `target`, with `existing` circle sections of the unit circle already
    /// recorded between the source face and a third face.
    fn sections_added(
        topo: &mut Topology,
        target: FaceId,
        eid: remus_topology::edge::EdgeId,
        existing: &[(f64, f64)],
    ) -> usize {
        sections_added_on(topo, &unit_circle(), target, eid, existing)
    }

    /// [`sections_added`] with the existing sections on `circle`.
    fn sections_added_on(
        topo: &mut Topology,
        circle: &Circle3D,
        target: FaceId,
        eid: remus_topology::edge::EdgeId,
        existing: &[(f64, f64)],
    ) -> usize {
        sections_added_in(
            topo,
            circle,
            Point3::new(0.0, 0.0, 0.0),
            target,
            eid,
            existing,
        )
    }

    /// [`sections_added_on`] in a frame on `origin`, as the phase places it
    /// on a face's first vertex.
    fn sections_added_in(
        topo: &mut Topology,
        circle: &Circle3D,
        origin: Point3,
        target: FaceId,
        eid: remus_topology::edge::EdgeId,
        existing: &[(f64, f64)],
    ) -> usize {
        let source = oracle_polygon(topo, &[(5.0, 5.0), (6.0, 5.0), (6.0, 6.0)]);
        let third = oracle_polygon(topo, &[(7.0, 5.0), (8.0, 5.0), (8.0, 6.0)]);
        let frame = PlaneFrame2D::new(Vec3::new(0.0, 0.0, 1.0), origin);
        let edge = topo.edge(eid).unwrap();
        let (p0, p1) = (
            topo.vertex(edge.start()).unwrap().point(),
            topo.vertex(edge.end()).unwrap().point(),
        );
        let boundary = [(eid, frame.project(p0), frame.project(p1), p0, p1)];
        let target_edges = face_boundary_edges_2d(topo, target, &frame).unwrap();
        let polygon = face_boundary_polygon_2d(topo, target, &frame).unwrap();
        let mut arena = GfaArena::new();
        for &range in existing {
            let (c, r) = (circle.center(), circle.radius());
            arena.curves.push(IntersectionCurveDS {
                curve: EdgeCurve::Circle(circle.clone()),
                face_a: source,
                face_b: third,
                bbox: Aabb3::from_points([
                    Point3::new(c.x() - r, c.y() - r, 0.0),
                    Point3::new(c.x() + r, c.y() + r, 0.0),
                ]),
                pave_blocks: vec![],
                t_range: range,
                paved: false,
            });
        }
        let before = arena.curves.len();
        create_boundary_sections(
            topo,
            &mut arena,
            (target, source),
            &boundary,
            CoplanarTarget {
                face: target,
                edges: &target_edges,
                polygon: &polygon,
            },
            Tolerance::new(),
            &DetHashSet::default(),
            &mut ArenaFaceIndex::default(),
        )
        .unwrap();
        arena.curves.len() - before
    }

    /// A circle in the `z = 0` plane on `(x, y)` whose zero angle points
    /// along `x`.
    fn plane_circle(x: f64, y: f64, radius: f64) -> Circle3D {
        Circle3D::new_with_ref(
            Point3::new(x, y, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            radius,
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    }

    /// One edge of an [`oracle_loop`]: a line to the next corner, or an arc
    /// of a circle from parameter `.1` to `.2`.
    type LoopEdge = Option<(Circle3D, f64, f64)>;

    /// A planar face whose outer loop runs through `corners`, each joined to
    /// the next by its [`LoopEdge`].
    fn oracle_loop(topo: &mut Topology, corners: &[((f64, f64), LoopEdge)]) -> FaceId {
        use remus_topology::wire::{OrientedEdge, Wire};
        let vertices: Vec<_> = corners
            .iter()
            .map(|&((x, y), _)| topo.add_vertex(Vertex::new(Point3::new(x, y, 0.), 1e-7)))
            .collect();
        let edges = corners
            .iter()
            .enumerate()
            .map(|(i, (_, curve))| {
                let (a, b) = (vertices[i], vertices[(i + 1) % vertices.len()]);
                let edge = match curve {
                    None => Edge::new(a, b, EdgeCurve::Line),
                    Some((circle, t0, t1)) => {
                        let mut edge = Edge::new(a, b, EdgeCurve::Circle(circle.clone()));
                        edge.set_trim(Some((*t0, *t1)));
                        edge
                    }
                };
                OrientedEdge::new(topo.add_edge(edge), true)
            })
            .collect();
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        remus_topology::builder::make_planar_face_from_wire(topo, wire).unwrap()
    }

    /// A boundary edge on `circle` trimmed to `trim`, in its order.
    fn circle_arc(
        topo: &mut Topology,
        circle: &Circle3D,
        trim: (f64, f64),
    ) -> remus_topology::edge::EdgeId {
        let a = topo.add_vertex(Vertex::new(circle.evaluate(trim.0), 1e-7));
        let b = topo.add_vertex(Vertex::new(circle.evaluate(trim.1), 1e-7));
        let mut edge = Edge::new(a, b, EdgeCurve::Circle(circle.clone()));
        edge.set_trim(Some(trim));
        topo.add_edge(edge)
    }

    /// The side of `p` in a loop of [`LoopEdge`]s, by an even–odd count of
    /// its crossings with the ray towards `+x` (written apart from the
    /// kernel's classifier), or `None` within `band` of the loop.
    fn sampled_side(p: (f64, f64), corners: &[((f64, f64), LoopEdge)], band: f64) -> Option<bool> {
        use std::f64::consts::TAU;
        let mut crossings = 0;
        for (i, &((ax, ay), ref curve)) in corners.iter().enumerate() {
            let (bx, by) = corners[(i + 1) % corners.len()].0;
            match curve {
                None => {
                    let (dx, dy) = (bx - ax, by - ay);
                    let len2 = dx * dx + dy * dy;
                    let s = (((p.0 - ax) * dx + (p.1 - ay) * dy) / len2).clamp(0.0, 1.0);
                    if (ax + s * dx - p.0).hypot(ay + s * dy - p.1) <= band {
                        return None;
                    }
                    if (ay > p.1) != (by > p.1) {
                        let x = ax + (p.1 - ay) / dy * dx;
                        if x > p.0 {
                            crossings += 1;
                        }
                    }
                }
                Some((circle, t0, t1)) => {
                    let (c, r) = (circle.center(), circle.radius());
                    let (lo, span) = if t1 >= t0 {
                        (*t0, t1 - t0)
                    } else {
                        (*t1, t0 - t1)
                    };
                    let on_arc = |angle: f64| (angle - lo).rem_euclid(TAU) <= span;
                    let (ox, oy) = (p.0 - c.x(), p.1 - c.y());
                    let near = if on_arc(oy.atan2(ox)) {
                        (ox.hypot(oy) - r).abs()
                    } else {
                        ((ax - p.0).hypot(ay - p.1)).min((bx - p.0).hypot(by - p.1))
                    };
                    if near <= band {
                        return None;
                    }
                    if oy.abs() < r {
                        let w = (r * r - oy * oy).sqrt();
                        for x in [-w, w] {
                            if x > ox && on_arc(oy.atan2(x)) {
                                crossings += 1;
                            }
                        }
                    }
                }
            }
        }
        Some(crossings % 2 == 1)
    }

    /// A deterministic stream of numbers in `[0, 1)`.
    struct Stream(u64);

    impl Stream {
        fn next(&mut self) -> f64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            #[allow(clippy::cast_precision_loss)]
            let unit = (z >> 11) as f64 / (1u64 << 53) as f64;
            unit
        }

        fn range(&mut self, lo: f64, hi: f64) -> f64 {
            lo + (hi - lo) * self.next()
        }
    }

    /// Review of #2128: the coplanar phase sections a boundary circle edge
    /// by its chord whatever same-circle sections of the pair already
    /// carry. The PR tried skipping the chord where those sections covered
    /// the arc's stretch inside the target; four rounds of review found a
    /// hole in each proof of that coverage, so the skip was removed. These
    /// tests pin main's output on every input the reviews raised. The arc
    /// from 0.8 down to -0.8 crosses the rectangle `[0.6, 1.1] × [-0.6,
    /// -0.2]`; its chord is sectioned once whatever the sections cover,
    /// stored either way, in pieces or in another turn of the period.
    #[test]
    fn boundary_arc_chord_ignores_same_circle_sections() {
        use std::f64::consts::TAU;
        type Case = ((f64, f64), &'static [(f64, f64)]);
        let cases: [Case; 10] = [
            ((0.8, -0.8), &[]),
            ((0.8, -0.8), &[(0.55, 0.65)]),
            ((0.8, -0.8), &[(2.9, 3.4)]),
            ((0.8, -0.8), &[(-0.7, -0.3)]),
            ((0.8, -0.8), &[(-0.7, -0.15)]),
            ((-0.8, 0.8), &[(-0.15, -0.7)]),
            ((0.8, -0.8), &[(-0.7, -0.4), (-0.4, -0.15)]),
            ((0.8, -0.8), &[(TAU - 0.7, TAU - 0.15)]),
            ((TAU - 0.8, TAU + 0.8), &[(-0.7, -0.15)]),
            ((TAU - 0.8, TAU + 0.8), &[(0.55, 0.65)]),
        ];
        for (trim, existing) in cases {
            let mut topo = Topology::new();
            let target = oracle_polygon(
                &mut topo,
                &[(0.6, -0.6), (1.1, -0.6), (1.1, -0.2), (0.6, -0.2)],
            );
            let eid = unit_arc(&mut topo, trim);
            assert_eq!(
                sections_added(&mut topo, target, eid, existing),
                1,
                "edge {trim:?}, sections {existing:?}"
            );
        }
    }

    /// Review of #2128 (round 3): the target's edge on `x = 0.9999995`
    /// lies within the band of the unit circle's tangent and crosses it
    /// where the perpendicular's foot falls off the edge. Sections over the
    /// top stretch change nothing.
    #[test]
    fn boundary_arc_chord_beside_a_near_tangent_edge() {
        let target_corners = [
            (0.999_999_5, 0.0025),
            (0.999_999_5, 0.000_21),
            (1.2, 0.000_21),
            (1.2, 0.6),
            (0.7, 0.6),
            (0.7, 0.4),
            (1.0, 0.4),
            (1.0, 0.01),
        ];
        let added = |existing: &[(f64, f64)]| {
            let mut topo = Topology::new();
            let target = oracle_polygon(&mut topo, &target_corners);
            let eid = unit_arc(&mut topo, (-0.01, 0.7));
            sections_added(&mut topo, target, eid, existing)
        };
        let bare = added(&[]);
        assert!(bare > 0, "the chord crosses the box on top");
        assert_eq!(added(&[(0.35, 0.7)]), bare);
    }

    /// Review of #2128 (re-check of round 3), finding 1: a comb whose upper
    /// prong crosses the unit arc over `(0.2014, 0.4115)` and whose lower
    /// prong tapers to a tip `5e-5` past the circle, so the arc runs about
    /// `1e-6` through it. A section over the upper stretch leaves both
    /// chord pieces in place.
    #[test]
    fn boundary_arc_chord_across_a_prong_the_arc_barely_enters() {
        let tip = (0.968_295_836_551_854_3, -0.25);
        let half = 0.004_7;
        let corners = [
            (0.4, -0.3),
            (0.5, -0.3),
            (0.5, -0.25 - half),
            tip,
            (0.5, -0.25 + half),
            (0.5, 0.2),
            (1.2, 0.2),
            (1.2, 0.4),
            (0.4, 0.4),
        ];
        let added = |existing: &[(f64, f64)]| {
            let mut topo = Topology::new();
            let target = oracle_polygon(&mut topo, &corners);
            let eid = unit_arc(&mut topo, (-0.8, 0.8));
            sections_added(&mut topo, target, eid, existing)
        };
        assert_eq!(added(&[]), 2, "the chord crosses both prongs");
        assert_eq!(added(&[(0.15, 0.45)]), 2);
    }

    /// Review of #2128 (re-check of round 3), finding 2: two circles of
    /// radius `1e12` on centres one apart, which cross at `x = 0.5`
    /// (squaring the radii put it at `x = 8 388 608.5`). The boundary arc
    /// runs over `|x| <= 1e10` near the top of the first; the target is the
    /// inside of the second, bounded by four of its arcs and a floor far
    /// below. A section reaching just short of the misplaced crossing
    /// leaves the chord in place.
    #[test]
    fn boundary_arc_chord_on_circles_of_radius_1e12() {
        use std::f64::consts::FRAC_PI_2;
        let big = 1e12;
        let source = plane_circle(0.0, -big, big);
        let partner = plane_circle(1.0, -big, big);
        let at = |x: f64| FRAC_PI_2 - ((x - 1.0) / big).asin();
        let xs = [2e10, 1e10, 0.0, -1e10, -2e10];
        let point = |x: f64| {
            let p = partner.evaluate(at(x));
            (p.x(), p.y())
        };
        let mut corners: Vec<((f64, f64), LoopEdge)> = xs
            .windows(2)
            .map(|pair| {
                (
                    point(pair[0]),
                    Some((partner.clone(), at(pair[0]), at(pair[1]))),
                )
            })
            .collect();
        corners.push((point(-2e10), None));
        corners.push(((-2e10, -1e9), None));
        corners.push(((2e10, -1e9), None));
        let reach = (1e10 / big).asin();
        let added = |existing: &[(f64, f64)]| {
            let mut topo = Topology::new();
            let target = oracle_loop(&mut topo, &corners);
            let eid = circle_arc(&mut topo, &source, (FRAC_PI_2 + reach, FRAC_PI_2 - reach));
            sections_added_on(&mut topo, &source, target, eid, existing)
        };
        let bare = added(&[]);
        assert!(bare > 0, "the chord crosses the target");
        let short_of_the_misplaced_crossing = FRAC_PI_2 - (8e6 / big).asin();
        assert_eq!(
            added(&[(FRAC_PI_2 - reach - 1e-6, short_of_the_misplaced_crossing)]),
            bare
        );
    }

    /// Review of #2128 (round 4): two circles of radius `9.9e6` on centres
    /// `(0, 0)` and `(10.01, 0.3123456791)`; the boundary arc over
    /// `[0.3, 2.5]` of the first, the target the second disc bounded by
    /// three equal arcs from `-0.35`. Projecting the centres into a frame on
    /// a face's first vertex before subtracting them moved the exit crossing
    /// `1.73e-4` along the arc, so a section ending `1e-4` short of it
    /// counted as covering. The chord is sectioned once with that section
    /// stored either way, in a frame on either face's first vertex.
    #[test]
    fn boundary_arc_chord_beside_a_section_short_of_its_exit() {
        use std::f64::consts::TAU;
        let radius = 9.9e6;
        let (cx, cy) = (10.01, 0.312_345_679_1);
        let source = plane_circle(0.0, 0.0, radius);
        let partner = plane_circle(cx, cy, radius);
        let corners: Vec<((f64, f64), LoopEdge)> = (0..3)
            .map(|k| {
                let t0 = f64::from(k).mul_add(TAU / 3.0, -0.35);
                let p = partner.evaluate(t0);
                ((p.x(), p.y()), Some((partner.clone(), t0, t0 + TAU / 3.0)))
            })
            .collect();
        // Equal radii cross on the perpendicular bisector of the centres.
        let exit = cy.atan2(cx) + (cx.hypot(cy) / (2.0 * radius)).acos();
        let short = exit - 1e-4 / radius;
        // The phase's frame stands on a face's first vertex, `9.9e6` out.
        for origin in [source.evaluate(0.3), partner.evaluate(-0.35)] {
            let added = |existing: &[(f64, f64)]| {
                let mut topo = Topology::new();
                let target = oracle_loop(&mut topo, &corners);
                let eid = circle_arc(&mut topo, &source, (0.3, 2.5));
                sections_added_in(&mut topo, &source, origin, target, eid, existing)
            };
            assert_eq!(added(&[]), 1, "the chord crosses the target once");
            assert_eq!(added(&[(0.3 - 1e-3, short)]), 1, "origin {origin:?}");
            assert_eq!(added(&[(short, 0.3 - 1e-3)]), 1, "origin {origin:?}");
        }
    }

    /// Review of #2128 (re-check of round 3): over radii `1e-3` to `1e12`
    /// and centres up to `1e6` from the origin, random star-shaped targets
    /// of lines and arcs, and same-circle sections covering a dense
    /// sampler's inside stretches whole, short or all but one, the chord is
    /// sectioned exactly as with no sections, unless a section shares the
    /// arc's ends (main's matching-arc rule, which only drops the chord).
    /// The sampler classifies with its own even–odd count and leaves out
    /// samples within the band (and the coordinates' rounding) of the loop.
    #[test]
    #[allow(clippy::too_many_lines)]
    fn boundary_arc_chord_ignores_sections_at_every_scale() {
        use std::f64::consts::TAU;
        const SAMPLES: usize = 4_000;
        let eps = Tolerance::new().linear * 10.0;
        let mut stream = Stream(2128);
        let mut crossed = 0;
        let mut matched = 0;
        let mut compared = 0;
        for radius in [1e-3, 1.0, 1e3, 1e6, 1e9, 1e12] {
            for offset in [0.0, 1e3, 1e6] {
                for _ in 0..24 {
                    let circle = plane_circle(offset, -0.7 * offset, radius);
                    let lo = stream.range(0.0, TAU);
                    let hi = lo + stream.range(0.3, 2.5);
                    let trim = if stream.next() < 0.5 {
                        (lo, hi)
                    } else {
                        (hi, lo)
                    };
                    let middle = 0.5 * (lo + hi);
                    let centre = circle.evaluate(middle);
                    let count = 5 + (stream.next() * 4.0) as usize;
                    let corners: Vec<(f64, f64)> = (0..count)
                        .map(|i| {
                            #[allow(clippy::cast_precision_loss)]
                            let angle = TAU * (i as f64 + stream.range(0.1, 0.9)) / count as f64;
                            let reach = radius * stream.range(0.15, 0.6);
                            (
                                centre.x() + reach * angle.cos(),
                                centre.y() + reach * angle.sin(),
                            )
                        })
                        .collect();
                    let target_loop: Vec<((f64, f64), LoopEdge)> = (0..count)
                        .map(|i| {
                            let (a, b) = (corners[i], corners[(i + 1) % count]);
                            if stream.next() >= 0.35 {
                                return (a, None);
                            }
                            let (dx, dy) = (b.0 - a.0, b.1 - a.1);
                            let chord = dx.hypot(dy);
                            let sagitta = stream.range(0.02, 0.1)
                                * chord
                                * if stream.next() < 0.5 { 1.0 } else { -1.0 };
                            let r =
                                (chord * chord / 4.0 + sagitta * sagitta) / (2.0 * sagitta.abs());
                            // Left normal of the chord; the arc bulges by `sagitta` along it.
                            let (nx, ny) = (-dy / chord, dx / chord);
                            let back = (r - sagitta.abs()) * sagitta.signum();
                            let (cx, cy) =
                                (0.5 * (a.0 + b.0) - nx * back, 0.5 * (a.1 + b.1) - ny * back);
                            let t0 = (a.1 - cy).atan2(a.0 - cx);
                            let sweep = ((b.1 - cy).atan2(b.0 - cx) - t0 + std::f64::consts::PI)
                                .rem_euclid(TAU)
                                - std::f64::consts::PI;
                            (a, Some((plane_circle(cx, cy, r), t0, t0 + sweep)))
                        })
                        .collect();
                    // The sampler's inside stretches, as parameter ranges.
                    let scale = offset.abs() + 2.0 * radius;
                    let band = 4.0 * eps + 1e-12 * scale;
                    let step = (hi - lo) / SAMPLES as f64;
                    let mut sides = Vec::with_capacity(SAMPLES);
                    for k in 0..SAMPLES {
                        #[allow(clippy::cast_precision_loss)]
                        let t = lo + (k as f64 + 0.5) * step;
                        let p = circle.evaluate(t);
                        sides.push((t, sampled_side((p.x(), p.y()), &target_loop, band)));
                    }
                    let mut stretches: Vec<(f64, f64)> = Vec::new();
                    for &(t, side) in &sides {
                        if side == Some(true) {
                            match stretches.last_mut() {
                                Some(last) if t - last.1 <= 1.5 * step => last.1 = t,
                                _ => stretches.push((t, t)),
                            }
                        }
                    }
                    let whole: Vec<_> = stretches
                        .iter()
                        .map(|&(a, b)| (a - 2.0 * step, b + 2.0 * step))
                        .collect();
                    let short: Vec<_> = stretches
                        .iter()
                        .map(|&(a, b)| (a - 2.0 * step, b - 0.05 * (b - a) - 3.0 * step))
                        .collect();
                    let missing_one: Vec<_> = whole.iter().skip(1).copied().collect();
                    let variants: [&[(f64, f64)]; 3] = [&whole, &short, &missing_one];
                    let added = |existing: &[(f64, f64)]| {
                        let mut topo = Topology::new();
                        let target = oracle_loop(&mut topo, &target_loop);
                        let eid = circle_arc(&mut topo, &circle, trim);
                        sections_added_on(&mut topo, &circle, target, eid, existing)
                    };
                    let bare = added(&[]);
                    if !stretches.is_empty() {
                        crossed += 1;
                    }
                    let near = |t: f64, u: f64| {
                        (circle.evaluate(t) - circle.evaluate(u)).length()
                            < Tolerance::new().linear * 10.0
                    };
                    for existing in variants {
                        compared += 1;
                        let with = added(existing);
                        // Main's own skip: a section on the same arc with the
                        // same ends (`matching_boundary_section_exists`).
                        let same_ends = existing.iter().any(|&(u, v)| {
                            (near(u, lo) && near(v, hi)) || (near(u, hi) && near(v, lo))
                        });
                        if same_ends {
                            assert!(with <= bare);
                            matched += 1;
                            continue;
                        }
                        assert_eq!(
                            with, bare,
                            "r {radius}, offset {offset}, trim {trim:?}, sections {existing:?}"
                        );
                    }
                }
            }
        }
        assert!(
            compared > 3 * matched,
            "{matched} of {compared} matched the arc's ends"
        );
        assert!(crossed > 100, "only {crossed} arcs crossed their target");
    }

    /// The section edges `create_boundary_sections` adds for an arc of the
    /// circle of `radius` centred `(shift, 0)` from angle `trim.0` to
    /// `trim.1` against the rectangle `[0.6, 1.1] × [-0.6, -0.2]` (scaled by
    /// `radius`, moved by `shift`), which the arc's chord crosses, with one
    /// section of the rectangle on the arc's circle over `range`. The
    /// section's other face is the face whose loop the arc bounds (with
    /// `owned`), or a face of a separate copy of the arc. The section's
    /// circle has `section_radius` and its centre is moved by `lift`.
    fn owned_arc_sections(
        (radius, shift): (f64, f64),
        trim: (f64, f64),
        range: Option<(f64, f64)>,
        owned: bool,
        (section_radius, lift): (f64, Vec3),
    ) -> usize {
        let mut topo = Topology::new();
        let circle = plane_circle(shift, 0.0, radius);
        let at = |x: f64, y: f64| (shift + radius * x, radius * y);
        let corners = [at(0.6, -0.6), at(1.1, -0.6), at(1.1, -0.2), at(0.6, -0.2)];
        let target = oracle_polygon(&mut topo, &corners);
        let point = |t: f64| {
            let p = circle.evaluate(t);
            (p.x(), p.y())
        };
        let owner = oracle_loop(
            &mut topo,
            &[
                (point(trim.0), Some((circle.clone(), trim.0, trim.1))),
                (point(trim.1), None),
                ((shift, 0.0), None),
            ],
        );
        let eid = if owned {
            remus_topology::explorer::face_edges(&topo, owner)
                .unwrap()
                .into_iter()
                .find(|&edge| matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(_)))
                .unwrap()
        } else {
            circle_arc(&mut topo, &circle, trim)
        };
        let source = oracle_polygon(&mut topo, &[at(5.0, 5.0), at(6.0, 5.0), at(6.0, 6.0)]);
        let origin = Point3::new(corners[0].0, corners[0].1, 0.0);
        let frame = PlaneFrame2D::new(Vec3::new(0.0, 0.0, 1.0), origin);
        let edge = topo.edge(eid).unwrap();
        let (p0, p1) = (
            topo.vertex(edge.start()).unwrap().point(),
            topo.vertex(edge.end()).unwrap().point(),
        );
        let boundary = [(eid, frame.project(p0), frame.project(p1), p0, p1)];
        let target_edges = face_boundary_edges_2d(&topo, target, &frame).unwrap();
        let polygon = face_boundary_polygon_2d(&topo, target, &frame).unwrap();
        let mut arena = GfaArena::new();
        if let Some(range) = range {
            let c = circle.center() + lift;
            let section =
                Circle3D::new_with_ref(c, circle.normal(), section_radius, circle.u_axis())
                    .unwrap();
            arena.curves.push(IntersectionCurveDS {
                curve: EdgeCurve::Circle(section),
                face_a: target,
                face_b: owner,
                bbox: Aabb3::from_points([
                    Point3::new(c.x() - radius, c.y() - radius, 0.0),
                    Point3::new(c.x() + radius, c.y() + radius, 0.0),
                ]),
                pave_blocks: vec![],
                t_range: range,
                paved: false,
            });
        }
        let before = arena.curves.len();
        create_boundary_sections(
            &mut topo,
            &mut arena,
            (target, source),
            &boundary,
            CoplanarTarget {
                face: target,
                edges: &target_edges,
                polygon: &polygon,
            },
            Tolerance::new(),
            &DetHashSet::default(),
            &mut ArenaFaceIndex::default(),
        )
        .unwrap();
        arena.curves.len() - before
    }

    /// A boundary arc lying whole within a section of the target with the
    /// face the arc bounds, on the arc's own circle, adds no chord, also
    /// when the section ends where the arc does; a section short of either
    /// end of the arc by `1e-5` or `8e-7` radians (the review's shortfall,
    /// once within the old ten-tolerance slack), a concentric section of a
    /// radius `5e-7` or `1e-9` relatively larger, a section centred `5e-7`
    /// off the arc's plane, one of another face, or an arc stored
    /// descending keeps main's chord. At radii 1e-3 to 1e3, centred at the
    /// origin and 1e4 out (the phase's frame sits on the target's first
    /// vertex), and with the section stored a turn of the period away. At
    /// `1e6` and `1e9` out, or a radius of `1e6`, the rounding bound is over
    /// a sixteenth of the tolerance and every arc keeps its chord, the
    /// re-check's `8e-6` shortfall of an R1 arc `1e9` out among them.
    #[test]
    fn boundary_arc_within_its_own_face_section_adds_no_chord() {
        use std::f64::consts::TAU;
        let flat = Vec3::new(0.0, 0.0, 0.0);
        for placement in [
            (1e-3, 0.0),
            (1.0, 0.0),
            (1.0, 1e4),
            (1e3, 0.0),
            (1.0, 1e6),
            (1.0, 1e9),
            (1e6, 0.0),
            (1e6, 1e6),
        ] {
            let (radius, shift): (f64, f64) = placement;
            let skips = usize::from(radius.max(shift.abs()) <= 1e5);
            let trim = (-0.8, 0.8);
            let label = format!("placement {placement:?}");
            let sections = |trim: (f64, f64), range: Option<(f64, f64)>, owned: bool| {
                owned_arc_sections(placement, trim, range, owned, (radius, flat))
            };
            assert_eq!(sections(trim, None, true), 1, "{label}: bare");
            // A section matching the arc end to end is main's skip
            // (`matching_boundary_section_exists`), at every placement.
            assert_eq!(
                sections(trim, Some(trim), true),
                0,
                "{label}: matched end to end"
            );
            for range in [(-0.9, 0.9), (TAU - 0.9, TAU + 0.9), (-TAU - 0.9, 0.9 - TAU)] {
                assert_eq!(
                    sections(trim, Some(range), true),
                    1 - skips,
                    "{label}: covered by {range:?}"
                );
            }
            for short in [1e-5, 8e-6, 8e-7] {
                for range in [(-0.9, 0.8 - short), (-0.8 + short, 0.9)] {
                    assert_eq!(
                        sections(trim, Some(range), true),
                        1,
                        "{label}: short {range:?}"
                    );
                }
            }
            for grow in [5e-7, 1e-9] {
                assert_eq!(
                    owned_arc_sections(
                        placement,
                        trim,
                        Some((-0.9, 0.9)),
                        true,
                        (radius * (1.0 + grow), flat)
                    ),
                    1,
                    "{label}: a concentric section {grow:e} larger"
                );
            }
            assert_eq!(
                owned_arc_sections(
                    placement,
                    trim,
                    Some((-0.9, 0.9)),
                    true,
                    (radius, Vec3::new(0.0, 0.0, 5e-7))
                ),
                1,
                "{label}: a section centred off the arc's plane"
            );
            assert_eq!(
                sections(trim, Some((-0.9, 0.9)), false),
                1,
                "{label}: a section of another face"
            );
            assert_eq!(
                sections((0.8, -0.8), Some((-0.9, 0.9)), true),
                1,
                "{label}: a descending arc"
            );
        }
    }

    /// Whether the contained-arc guard skips the chord of an R1 arc at the
    /// origin with domain `trim`, owned by the face of its loop, its start
    /// and end vertices moved back along the circle by `back.0` and
    /// `back.1` radians with tolerance `tolerance`, against one section of
    /// the target with that face on the arc's circle over `range`.
    fn guard_skips(trim: (f64, f64), back: (f64, f64), tolerance: f64, range: (f64, f64)) -> bool {
        guard_skips_at(0.0, trim, back, tolerance, range)
    }

    /// [`guard_skips`] with the whole layout moved `x` along the x axis.
    fn guard_skips_at(
        x: f64,
        trim: (f64, f64),
        back: (f64, f64),
        tolerance: f64,
        range: (f64, f64),
    ) -> bool {
        let mut topo = Topology::new();
        let circle = plane_circle(x, 0.0, 1.0);
        let target = oracle_polygon(
            &mut topo,
            &[
                (x + 0.6, -0.6),
                (x + 1.1, -0.6),
                (x + 1.1, -0.2),
                (x + 0.6, -0.2),
            ],
        );
        let point = |t: f64| {
            let p = circle.evaluate(t);
            (p.x(), p.y())
        };
        let owner = oracle_loop(
            &mut topo,
            &[
                (point(trim.0), Some((circle.clone(), trim.0, trim.1))),
                (point(trim.1), None),
                ((x, 0.0), None),
            ],
        );
        let eid = remus_topology::explorer::face_edges(&topo, owner)
            .unwrap()
            .into_iter()
            .find(|&edge| matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(_)))
            .unwrap();
        let edge = topo.edge(eid).unwrap();
        let (start, end) = (edge.start(), edge.end());
        for (vertex, t) in [(start, trim.0 - back.0), (end, trim.1 - back.1)] {
            let vertex = topo.vertex_mut(vertex).unwrap();
            vertex.set_point(circle.evaluate(t));
            vertex.set_tolerance(tolerance).unwrap();
        }
        let section = IntersectionCurveDS {
            curve: EdgeCurve::Circle(circle.clone()),
            face_a: target,
            face_b: owner,
            bbox: Aabb3::from_points([Point3::new(-1.0, -1.0, 0.0), Point3::new(1.0, 1.0, 0.0)]),
            pave_blocks: vec![],
            t_range: range,
            paved: false,
        };
        arc_within_section_on_target(
            &topo,
            std::iter::once(&section),
            target,
            eid,
            Tolerance::new(),
        )
        .unwrap()
    }

    /// The re-check's repros, on an R1 arc with domain `[-0.8, 0.8]`:
    ///
    /// - both vertices `8e-6` back along the circle, within their `8.1e-6`
    ///   tolerance but farther than sixteen linear tolerances from the
    ///   domain's ends: every section keeps the chord, the one ending at
    ///   `0.799993` that leaves `7e-6` of the domain's arc uncovered among
    ///   them;
    /// - both vertices `5e-7` back, within `6e-7`: a section holding both
    ///   arcs skips the chord, and one ending between the vertices' end and
    ///   the domain's keeps it.
    #[test]
    fn a_section_short_of_the_domain_keeps_the_chord() {
        use std::f64::consts::TAU;
        let trim = (-0.8, 0.8);
        let far = |range| guard_skips(trim, (8e-6, 8e-6), 8.1e-6, range);
        assert!(!far((-0.9, 0.799_993)), "short of the domain");
        assert!(!far((-0.9, 0.9)), "vertices far from the domain's ends");
        assert!(
            !far((0.799_993 - TAU, 0.799_993)),
            "a whole turn, far vertices"
        );
        let near = |range| guard_skips(trim, (5e-7, 5e-7), 6e-7, range);
        assert!(near((-0.9, 0.9)), "holding both arcs");
        assert!(!near((-0.9, 0.799_999_75)), "short of the domain");
    }

    /// The re-checks' seam repros. A section whose range falls short of a
    /// whole turn is never read as one: a unit circle centred `1e5` from
    /// the origin (where the coarse rounding bound is about `1.4e-9`), an
    /// owned arc over `[0.5, 1.5]` and a section over `[1 + 2e-9, 1 + 2π]`,
    /// which leaves `[1, 1 + 2e-9]` of the arc uncovered, keeps the chord;
    /// so does a whole-turn section with its seam inside an R1 arc at the
    /// origin, wherever the vertices sit. A section holding the arc still
    /// skips it at either place.
    #[test]
    fn a_section_short_of_a_whole_turn_keeps_the_chord() {
        use std::f64::consts::TAU;
        let far = 1e5;
        assert!(!guard_skips_at(
            far,
            (0.5, 1.5),
            (0.0, 0.0),
            1e-7,
            (1.0 + 2e-9, 1.0 + TAU)
        ));
        assert!(guard_skips_at(
            far,
            (0.5, 1.5),
            (0.0, 0.0),
            1e-7,
            (0.4, 1.6)
        ));
        for seam in [0.0, 0.799_999_75, -0.800_000_2] {
            assert!(
                !guard_skips((-0.8, 0.8), (5e-7, 5e-7), 6e-7, (seam - TAU, seam)),
                "a whole turn with its seam at {seam}"
            );
        }
        assert!(guard_skips(
            (-0.8, 0.8),
            (5e-7, 5e-7),
            6e-7,
            (2.0 - TAU, 2.0)
        ));
    }

    /// The fifth re-check's repro: on the unit circle centred `1e5` out, an
    /// arc over `[0.5, 1 + 1e-9]` against a section over
    /// `[1 + 2e-9, 1 + 2π]` leaves `1e-9` of the arc uncovered, more than
    /// the rounding of the angles compared there (about `9e-11`), so the
    /// chord is kept. A section ending exactly at the arc's end, or at its
    /// start, still skips it.
    #[test]
    fn a_section_a_nanoradian_short_of_the_arc_keeps_the_chord() {
        use std::f64::consts::TAU;
        let far = 1e5;
        let trim = (0.5, 1.0 + 1e-9);
        assert!(!guard_skips_at(
            far,
            trim,
            (0.0, 0.0),
            1e-7,
            (1.0 + 2e-9, 1.0 + TAU)
        ));
        assert!(!guard_skips_at(far, trim, (0.0, 0.0), 1e-7, (0.5, 1.0)));
        assert!(guard_skips_at(far, trim, (0.0, 0.0), 1e-7, trim));
        assert!(guard_skips_at(
            far,
            trim,
            (0.0, 0.0),
            1e-7,
            (1.0 + 1e-9 - TAU, 1.0 + 1e-9)
        ));
        assert!(guard_skips_at(
            far,
            trim,
            (0.0, 0.0),
            1e-7,
            (0.5, 0.5 + TAU)
        ));
    }

    /// A section whose range lies `1e8` turns out: lifting the arc there
    /// costs `TAU`'s error per turn and the rounding at `6e8`, about
    /// `1e-7` (`s0 = 0.5 + 1e8 TAU` really starts at `0.49999992`, and
    /// `s0 + 1` ends `7.8e-8` short of the arc's end at `1.5`), so the chord
    /// is kept. The same section read within a turn skips it.
    #[test]
    fn a_section_far_out_in_its_parameter_keeps_the_chord() {
        use std::f64::consts::TAU;
        #[allow(clippy::suboptimal_flops)]
        let s0 = 0.5 + TAU * 1e8;
        let circle = plane_circle(0.0, 0.0, 1.0);
        assert!((circle.evaluate(s0 + 1.0) - circle.evaluate(1.5)).length() > 5e-8);
        assert!(!guard_skips((0.5, 1.5), (0.0, 0.0), 1e-7, (s0, s0 + 1.0)));
        assert!(guard_skips((0.5, 1.5), (0.0, 0.0), 1e-7, (0.5, 1.5)));
    }

    /// The re-check's branch-cut repro: an R1 arc with domain `[0, 1]` whose
    /// vertices sit half a turn away, at `-π + 4e-15` and `1 - π - 4e-15`,
    /// with tolerance `2.001`. A section over `[-π - 0.05, 1 - π + 0.05]`
    /// holds the vertices' arc and none of the domain's: the chord is kept.
    /// The same arc with its vertices on its ends still skips it.
    #[test]
    fn a_domain_half_a_turn_from_its_vertices_keeps_the_chord() {
        use std::f64::consts::PI;
        let back = (PI - 4e-15, PI + 4e-15);
        assert!(!guard_skips(
            (0.0, 1.0),
            back,
            2.001,
            (-PI - 0.05, 1.0 - PI + 0.05)
        ));
        assert!(!guard_skips((0.0, 1.0), back, 2.001, (-0.05, 1.05)));
        assert!(guard_skips((0.0, 1.0), (0.0, 0.0), 1e-7, (-0.05, 1.05)));
    }
}
