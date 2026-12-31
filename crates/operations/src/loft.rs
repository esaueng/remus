// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Loft operation: create a solid by interpolating between profile faces.
//!
//! [`loft()`] connects planar profiles with ruled surfaces. Native `loft_through`
//! interpolates parallel circular sections with smooth sides.

use remus_math::curves2d::{Curve2D, Line2D};
use remus_math::nurbs::fitting::interpolate_with_params;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeDomainError, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::pcurve::PCurve;
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

use crate::dot_normal_point;
use crate::polygon::loft_profile_polygons;
use crate::winding::ensure_ccw_profiles;

/// A repeated polygon junction has no line image to loft. Keep each exact
/// junction once, including the final-to-first closure, before correspondence
/// and allocation. Distinct points retain their geometry and tolerance.
fn canonical_polygon_junctions(points: Vec<Point3>) -> Vec<Point3> {
    let mut junctions = Vec::with_capacity(points.len());
    for point in points {
        if junctions.last() != Some(&point) {
            junctions.push(point);
        }
    }
    if junctions.len() > 1 && junctions.last() == junctions.first() {
        junctions.pop();
    }
    junctions
}

/// Which point of each section its correspondence starts from.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Starts {
    /// Where the section is least turned from the one before ([`starts`]).
    LeastTurn,
    /// The same, with a first or a last section that stands for a point and
    /// has no turn of its own.
    ToPoints { first: bool, last: bool },
    /// Where the caller's outline starts.
    AsGiven,
}

/// Outward cap normal from the corrected (CCW-relative-to-stack) profile
/// vertices.
///
/// The stored profile-face plane normal cannot be trusted: callers may build
/// profiles with an arbitrary normal (e.g. always +Z) regardless of vertex
/// winding. Newell on the post-correction vertices points along the stacking
/// direction by construction, so the start cap (`inward = true`) is its
/// negation and the end cap is the normal itself.
fn cap_normal_from_verts(verts: &[Point3], inward: bool) -> Result<Vec3, crate::OperationsError> {
    let unit = crate::winding::newell_normal(verts).normalize()?;
    Ok(if inward { unit * -1.0 } else { unit })
}

fn reject_holed_profiles(
    topo: &Topology,
    profiles: &[FaceId],
) -> Result<(), crate::OperationsError> {
    for &profile in profiles {
        if !topo.face(profile)?.inner_wires().is_empty() {
            return Err(crate::OperationsError::InvalidInput {
                reason:
                    "loft profiles with holes are unsupported; refusing to discard an inner wire"
                        .into(),
            });
        }
    }
    Ok(())
}

/// A straight-edged wall is planar only when all four corners agree with
/// its carrier. Otherwise its exact ruled image is one bilinear NURBS span.
fn ruled_quad_surface(corners: [Point3; 4]) -> Result<FaceSurface, crate::OperationsError> {
    let [p0, p1, p2, p3] = corners;
    let normal = (p1 - p0).cross(p3 - p0).normalize()?;
    let d = dot_normal_point(normal, p0);
    if corners
        .iter()
        .all(|point| (*point - p0).dot(normal).abs() <= Tolerance::new().linear)
    {
        return Ok(FaceSurface::Plane { normal, d });
    }
    // u follows the profile edge and v the connecting rail: the normal is
    // edge × rail, and every boundary iso-curve is its existing straight edge.
    Ok(FaceSurface::Nurbs(NurbsSurface::new(
        1,
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        vec![vec![p0, p3], vec![p1, p2]],
        vec![vec![1.0, 1.0], vec![1.0, 1.0]],
    )?))
}

/// Store the exact unit-square boundary chart in the wire's traversal order.
/// The caller constructs each 3D edge from the corresponding surface boundary.
fn set_rectangular_pcurves(
    topo: &mut Topology,
    face: FaceId,
) -> Result<(), crate::OperationsError> {
    let edges = topo.wire(topo.face(face)?.outer_wire())?.edges().to_vec();
    let corners = [
        Point2::new(0.0, 0.0),
        Point2::new(1.0, 0.0),
        Point2::new(1.0, 1.0),
        Point2::new(0.0, 1.0),
    ];
    for (index, edge) in edges.iter().enumerate() {
        let origin = corners[index];
        let direction = corners[(index + 1) % 4] - origin;
        let line = Line2D::new(origin, direction)?;
        topo.set_pcurve_oriented(
            edge.edge(),
            face,
            edge.is_forward(),
            PCurve::new(Curve2D::Line(line), 0.0, 1.0),
        )?;
    }
    Ok(())
}

fn validate_loft_result(topo: &Topology, solid: SolidId) -> Result<(), crate::OperationsError> {
    let report = crate::validate::validate_solid(topo, solid)?;
    if report.is_valid() {
        Ok(())
    } else {
        Err(crate::OperationsError::ExactOnlyUnattainable { cause: None })
    }
}

/// Loft a tapered post between explicit, already placed sections.
///
/// The caller supplies the top section scaled about its sketch origin and
/// translated along the sketch normal. The nominal scale and height must
/// be positive. The two section boundaries define the constructed shape,
/// with redundant subdivisions of straight sides removed. Curved sections
/// require complete circles or corresponding line and circular arc edges.
///
/// # Errors
/// Rejects nonpositive or nonfinite dimensions and sections with holes.
/// Refuses unmatched sections and dimensions inconsistent with the sections.
/// Propagates construction and validation errors from [`loft`].
pub fn loft_tapered(
    topo: &mut Topology,
    base: FaceId,
    top: FaceId,
    scale: f64,
    height: f64,
) -> Result<SolidId, crate::OperationsError> {
    if !scale.is_finite()
        || scale <= 0.0
        || !height.is_finite()
        || height <= 0.0
        || !topo.face(base)?.inner_wires().is_empty()
        || !topo.face(top)?.inner_wires().is_empty()
    {
        return Err(crate::OperationsError::InvalidInput {
            reason: "a tapered loft needs two single-loop sections and positive scale and height"
                .into(),
        });
    }
    let profiles = [base, top];
    remus_topology::transaction::run_validated(
        topo,
        |topo| {
            for id in profiles {
                let wire = topo.wire(topo.face(id)?.outer_wire())?;
                for oe in wire.edges() {
                    if !matches!(topo.edge(oe.edge())?.curve(), EdgeCurve::Line) {
                        // A tapered profile must keep its curved walls. A
                        // polygon sampled on those walls is not the profile.
                        return curved_taper(topo, profiles, scale, height);
                    }
                }
            }
            let mut rings = loft_profile_polygons(topo, &profiles)?;
            let [a, b] = rings.as_mut_slice() else {
                return Err(unmatched_taper());
            };
            strip_straight_splits(a);
            strip_straight_splits(b);
            align_taper(a, b, scale, height)?;
            loft_polygons(topo, &mut rings, Starts::AsGiven)
        },
        |topo, solid| validate_loft_result(topo, *solid),
    )
}

fn unmatched_taper() -> crate::OperationsError {
    crate::OperationsError::Unsupported {
        operation: "tapered loft",
        reason: "the supplied sections have no certified scaled correspondence".into(),
    }
}

fn curved_taper(
    topo: &mut Topology,
    profiles: [FaceId; 2],
    scale: f64,
    height: f64,
) -> Result<SolidId, crate::OperationsError> {
    let [base, top] = profiles;
    let tol = Tolerance::new();
    let valid_height = |v: Vec3, normal: Vec3| {
        let h = v.dot(normal).abs();
        h > tol.linear && (h - height).abs() <= tol.linear
    };
    if let [Some((a, n, r)), Some((b, m, s))] =
        profiles.map(|id| face_full_circle_section(topo, id))
    {
        if !valid_height(b - a, n)
            || n.cross(m).length() > tol.angular
            || (s - r * scale).abs() > tol.linear
        {
            return Err(unmatched_taper());
        }
        if let Some(s) = try_loft_coaxial_circle_stack(topo, &profiles)? {
            return Ok(s);
        }
        return try_loft_parallel_circle_stack(topo, &profiles)?.ok_or_else(unmatched_taper);
    }

    let a = profile_oriented_edges(topo, base)?.ok_or_else(unmatched_taper)?;
    let b = profile_oriented_edges(topo, top)?.ok_or_else(unmatched_taper)?;
    let FaceSurface::Plane { normal, .. } = topo.face(base)?.surface() else {
        return Err(unmatched_taper());
    };
    let n = normal.normalize()?;
    let p = a[0].start;
    let q = b[0].start;
    if a.len() != b.len() || !valid_height(q - p, n) {
        return Err(unmatched_taper());
    }
    let matches = |u: Point3, v: Point3| {
        (u - p).dot(n).abs() <= tol.linear && ((v - q) - (u - p) * scale).length() <= tol.linear
    };
    for (lo, hi) in a.iter().zip(&b) {
        if !matches(lo.start, hi.start) || !matches(lo.end, hi.end) {
            return Err(unmatched_taper());
        }
        if matches!((&lo.curve, &hi.curve), (EdgeCurve::Line, EdgeCurve::Line)) {
            continue;
        }
        let (EdgeCurve::Circle(c), EdgeCurve::Circle(d), Some((u, v)), Some((w, x))) =
            (&lo.curve, &hi.curve, lo.trim, hi.trim)
        else {
            return Err(unmatched_taper());
        };
        // Endpoints and radius alone cannot distinguish complementary arcs.
        if !matches(c.center(), d.center())
            || (c.radius() * scale - d.radius()).abs() > tol.linear
            || !matches(c.evaluate(u.midpoint(v)), d.evaluate(w.midpoint(x)))
        {
            return Err(unmatched_taper());
        }
    }
    try_loft_matching_curved_profiles(topo, &profiles, Starts::AsGiven)?.ok_or_else(unmatched_taper)
}

// Retain reversals and even very shallow corners. A point is redundant
// only when it lies strictly between its neighbours on their line in 3D.
fn strip_straight_splits(ring: &mut Vec<Point3>) {
    use remus_math::predicates::orient2d;
    let n = ring.len();
    if n <= 3 {
        return;
    }
    let project = |p: Point3| {
        [
            Point2::new(p.x(), p.y()),
            Point2::new(p.x(), p.z()),
            Point2::new(p.y(), p.z()),
        ]
    };
    let mut corners = Vec::with_capacity(n);
    for (i, &p) in ring.iter().enumerate() {
        let a = ring[(i + n - 1) % n];
        let b = ring[(i + 1) % n];
        let [u, v, w] = [a, p, b].map(project);
        if (p - a).dot(b - p) > 0.0 && (0..3).all(|k| orient2d(u[k], v[k], w[k]) == 0.0) {
            continue;
        }
        corners.push(p);
    }
    *ring = corners;
}

/// A positive scale preserves cyclic order. An outward-oriented bottom
/// face and top face have opposite winding, and can start at different
/// vertices. Match their centred corners before constructing any wall.
fn align_taper(
    a: &[Point3],
    b: &mut [Point3],
    scale: f64,
    height: f64,
) -> Result<(), crate::OperationsError> {
    use crate::winding::{newell_normal, polygon_centroid};
    if a.len() < 3 || a.len() != b.len() {
        return Err(unmatched_taper());
    }
    let ca = polygon_centroid(a);
    let cb = polygon_centroid(b);
    let normal = newell_normal(a).normalize()?;
    let tol = Tolerance::new().linear;
    let separation = (cb - ca).dot(normal).abs();
    if !separation.is_finite() || separation <= tol || (separation - height).abs() > tol {
        return Err(unmatched_taper());
    }
    if normal.dot(newell_normal(b)) < 0.0 {
        b.reverse();
    }
    // A short chamfer can put two plausible starting corners inside
    // the same tolerance ball. Compare whole cycles before rotating.
    let mut best = None;
    let mut least_error = f64::INFINITY;
    for first in 0..b.len() {
        let mut worst = 0.0_f64;
        for (i, &p) in a.iter().enumerate() {
            let q = b[(first + i) % b.len()];
            let error = ((q - cb) - (p - ca) * scale).length();
            if !error.is_finite() || error > tol || (p - ca).dot(normal).abs() > tol {
                worst = f64::INFINITY;
                break;
            }
            worst = worst.max(error);
        }
        if worst < least_error {
            least_error = worst;
            best = Some(first);
        }
    }
    b.rotate_left(best.ok_or_else(unmatched_taper)?);
    Ok(())
}

/// Loft two or more profiles into a solid.
///
/// Each profile is a face; its surface may be planar or curved — only the
/// profile's boundary is used, so a section sketched on a cylinder, sphere,
/// cone, torus, or NURBS surface is supported. The loft connects corresponding
/// boundary vertices between adjacent profiles with ruled surfaces and closes
/// the first and last sections as end caps: a planar section boundary gets an
/// exact `Plane` cap, while a non-planar boundary is filled by a bilinear patch
/// through its corners. A profile with fewer vertices than another gets more
/// along its sides and keeps all of its own, so the loft passes through every
/// section as it was drawn. Profiles with inner wires are refused rather than
/// silently emitting hole-free caps and walls.
///
/// Where an outline starts and which way it runs make no difference to the
/// shape. Each section is joined to its neighbour from the vertex that turns it
/// least: the one whose connecting lines have the least sum of squared lengths
/// once the two sections are centred on each other and laid parallel.
/// Where several are equally good, as for a square and the same square turned
/// by 45°, the caller's own order is kept if it is one of them, else the first
/// going round from it is taken. Sections with matching lines and arcs are
/// joined line to line and arc to arc. Use [`loft_with_connections`] to choose
/// the vertices, or to turn the loft on purpose.
///
/// # Errors
///
/// Returns an error if:
/// - Fewer than 2 profiles are provided
/// - A profile has an inner wire (unsupported loft correspondence)
/// - No profile has 3 vertices or more
/// - A section boundary is non-planar with more than 4 edges (unsupported cap)
/// - The constructed solid fails default validation; construction is rolled back
pub fn loft(topo: &mut Topology, profiles: &[FaceId]) -> Result<SolidId, crate::OperationsError> {
    remus_topology::transaction::run_validated(
        topo,
        |topo| loft_impl(topo, profiles, Starts::LeastTurn),
        |topo, solid| validate_loft_result(topo, *solid),
    )
}

#[allow(clippy::too_many_lines)]
fn loft_impl(
    topo: &mut Topology,
    profiles: &[FaceId],
    starts: Starts,
) -> Result<SolidId, crate::OperationsError> {
    if profiles.len() < 2 {
        return Err(crate::OperationsError::InvalidInput {
            reason: "loft requires at least 2 profiles".into(),
        });
    }
    reject_holed_profiles(topo, profiles)?;

    // Fast path: lofting a stack of coaxial circles (incl. NURBS-recognized
    // circles produced by brepjs `sketchCircle`) collapses to an exact
    // sequence of cylinder / cone / frustum bands. The general path
    // tessellates the circles into N line segments, losing 0.6-1% of the
    // true π·r²·h (or frustum) volume per band.
    if let Some(stack_solid) = try_loft_coaxial_circle_stack(topo, profiles)? {
        return Ok(stack_solid);
    }

    // Parallel circles whose centres are laterally offset (an oblique
    // frustum). Each band is the exact ruled surface joining equal angles of
    // its two rims: every section parallel to the profiles is an exact
    // circle, so the polygon path's chord facets (32 planes, −0.64 % volume on
    // the r25 → r10 case) are never needed.
    if let Some(oblique_solid) = try_loft_parallel_circle_stack(topo, profiles)? {
        return Ok(oblique_solid);
    }

    // Curve-preserving path: when all profiles share the same boundary edge
    // structure (same edge count and per-edge curve type) and wind CCW, build
    // ruled surfaces per corresponding edge pair so curved edges stay curved —
    // a rounded-rect loft becomes a true rounded-rect frustum (arc corners),
    // not an octagon. The general polygon path below handles everything else.
    if let Some(curved_solid) = try_loft_matching_curved_profiles(topo, profiles, starts)? {
        return Ok(curved_solid);
    }

    let mut profile_verts: Vec<_> = loft_profile_polygons(topo, profiles)?
        .into_iter()
        .map(canonical_polygon_junctions)
        .collect();

    loft_polygons(topo, &mut profile_verts, starts)
}

/// Bring every section to one point count, its correspondence and its winding,
/// and return the count.
fn match_rings(
    profile_verts: &mut [Vec<Point3>],
    starts: Starts,
) -> Result<usize, crate::OperationsError> {
    // Every profile gets as many points as the largest, so that lofting between
    // profiles of different counts (e.g. rectangle ↔ circle) works.
    let n = profile_verts.iter().map(Vec::len).max().unwrap_or(0);
    if n < 3 {
        return Err(crate::OperationsError::InvalidInput {
            reason: "loft profiles must have at least 3 vertices".into(),
        });
    }
    let points = match starts {
        Starts::ToPoints { first, last } => [first, last],
        Starts::LeastTurn | Starts::AsGiven => [false; 2],
    };
    starts::match_rings(profile_verts, n, starts != Starts::AsGiven, points);

    // Ensure profile vertex winding is CCW relative to the stacking direction.
    // The side normal formula `edge_dir.cross(connect_dir)` gives outward normals
    // only when vertices go CCW from the stacking direction.
    let _ = ensure_ccw_profiles(profile_verts);
    Ok(n)
}

fn loft_polygons(
    topo: &mut Topology,
    profile_verts: &mut [Vec<Point3>],
    starts: Starts,
) -> Result<SolidId, crate::OperationsError> {
    let tol = Tolerance::new();
    let n = match_rings(profile_verts, starts)?;
    let num_profiles = profile_verts.len();
    let num_sections = num_profiles - 1;

    let ring_verts: Vec<Vec<remus_topology::vertex::VertexId>> = profile_verts
        .iter()
        .map(|verts| {
            verts
                .iter()
                .map(|&p| topo.add_vertex(Vertex::new(p, tol.linear)))
                .collect()
        })
        .collect();

    let ring_edges: Vec<Vec<remus_topology::edge::EdgeId>> = ring_verts
        .iter()
        .map(|ring| {
            (0..n)
                .map(|i| {
                    let next = (i + 1) % n;
                    topo.add_edge(Edge::new(ring[i], ring[next], EdgeCurve::Line))
                })
                .collect()
        })
        .collect();

    let connect_edges: Vec<Vec<remus_topology::edge::EdgeId>> = (0..num_sections)
        .map(|s| {
            (0..n)
                .map(|i| {
                    topo.add_edge(Edge::new(
                        ring_verts[s][i],
                        ring_verts[s + 1][i],
                        EdgeCurve::Line,
                    ))
                })
                .collect()
        })
        .collect();

    let mut all_faces = Vec::new();

    // Start cap: reversed first profile (outward normal pointing away from loft).
    {
        let cap_normal = cap_normal_from_verts(&profile_verts[0], true)?;
        all_faces.push(crate::cap::build_cap_face(
            topo,
            &ring_edges[0],
            vec![],
            &profile_verts[0],
            cap_normal,
            true,
        )?);
    }

    // Side faces: one quad per profile-edge × section.
    for s in 0..num_sections {
        for i in 0..n {
            let next_i = (i + 1) % n;

            // Quad: ring[s][i] → ring[s][next_i] → ring[s+1][next_i] → ring[s+1][i]
            let p0 = profile_verts[s][i];
            let p1 = profile_verts[s][next_i];
            let p2 = profile_verts[s + 1][next_i];
            let p3 = profile_verts[s + 1][i];
            let surface = ruled_quad_surface([p0, p1, p2, p3])?;
            let needs_pcurves = matches!(surface, FaceSurface::Nurbs(_));

            let side_wire = Wire::new(
                vec![
                    OrientedEdge::new(ring_edges[s][i], true),
                    OrientedEdge::new(connect_edges[s][next_i], true),
                    OrientedEdge::new(ring_edges[s + 1][i], false),
                    OrientedEdge::new(connect_edges[s][i], false),
                ],
                true,
            )
            .map_err(crate::OperationsError::Topology)?;

            let side_wire_id = topo.add_wire(side_wire);
            let side_face = topo.add_face(Face::new(side_wire_id, vec![], surface));
            if needs_pcurves {
                set_rectangular_pcurves(topo, side_face)?;
            }
            all_faces.push(side_face);
        }
    }

    // End cap: last profile with forward orientation.
    {
        let last = num_profiles - 1;
        let cap_normal = cap_normal_from_verts(&profile_verts[last], false)?;
        all_faces.push(crate::cap::build_cap_face(
            topo,
            &ring_edges[last],
            vec![],
            &profile_verts[last],
            cap_normal,
            false,
        )?);
    }

    let shell = Shell::new(all_faces).map_err(crate::OperationsError::Topology)?;
    let shell_id = topo.add_shell(shell);
    Ok(topo.add_solid(Solid::new(shell_id, vec![])))
}

/// Detect "loft across a stack of coaxial circles" and produce an exact
/// chain of cylinder / cone / frustum bands. Returns `Ok(None)` when any
/// profile is not a recognized circle, when the circles don't share a
/// common axis, or when adjacent centers coincide — the general loft then
/// handles the case.
///
/// All circle centers must lie on one line whose direction is parallel to
/// every circle's plane normal, and consecutive centers must be ordered
/// monotonically along that line (no zero-height bands).
fn try_loft_coaxial_circle_stack(
    topo: &mut Topology,
    profiles: &[FaceId],
) -> Result<Option<SolidId>, crate::OperationsError> {
    let tol = Tolerance::new();

    let mut circles: Vec<(Point3, Vec3, f64)> = Vec::with_capacity(profiles.len());
    for &fid in profiles {
        match face_recognized_circle(topo, fid) {
            Some(c) => circles.push(c),
            None => return Ok(None),
        }
    }

    let (center_0, _, _) = circles[0];
    let (center_1, _, _) = circles[1];
    let axis = center_1 - center_0;
    let axis_len = axis.length();
    if axis_len < tol.linear {
        return Ok(None);
    }
    let axis_unit = axis * (1.0 / axis_len);

    // Every circle's normal must be parallel to the stacking axis, every
    // center must lie on the axis line, and the signed axial positions must
    // be strictly increasing (so each band has positive height).
    let mut axial = Vec::with_capacity(circles.len());
    let mut prev_t = f64::NEG_INFINITY;
    for &(center, normal, _) in &circles {
        if normal.dot(axis_unit).abs() <= 1.0 - tol.angular {
            return Ok(None);
        }
        let rel = center - center_0;
        let t = rel.dot(axis_unit);
        // Reject lateral offset from the axis line.
        let radial = rel - axis_unit * t;
        if radial.length() > tol.linear {
            return Ok(None);
        }
        if t <= prev_t + tol.linear {
            return Ok(None);
        }
        prev_t = t;
        axial.push(t);
    }

    let radii: Vec<f64> = circles.iter().map(|&(_, _, r)| r).collect();
    let solid = build_coaxial_band_stack(topo, &axial, &radii)?;

    let z_axis = Vec3::new(0.0, 0.0, 1.0);
    if (z_axis - axis_unit).length() > tol.linear {
        let rot_axis = z_axis.cross(axis_unit);
        let rot_axis_len = rot_axis.length();
        let mat = if rot_axis_len < tol.linear {
            remus_math::mat::Mat4::rotation_x(std::f64::consts::PI)
        } else {
            let angle = z_axis.dot(axis_unit).clamp(-1.0, 1.0).acos();
            rodrigues_rotation(rot_axis * (1.0 / rot_axis_len), angle)
        };
        crate::transform::transform_solid(topo, solid, &mat)?;
    }
    if center_0.x().abs() > tol.linear
        || center_0.y().abs() > tol.linear
        || center_0.z().abs() > tol.linear
    {
        let xform = remus_math::mat::Mat4::translation(center_0.x(), center_0.y(), center_0.z());
        crate::transform::transform_solid(topo, solid, &xform)?;
    }
    Ok(Some(solid))
}

/// Per-edge geometry of a profile's outer wire in traversal order: the curve
/// and its wire-oriented start/end points (so `start`→`end` follows the wire).
struct ProfileEdgeGeom {
    curve: EdgeCurve,
    start: Point3,
    end: Point3,
    trim: Option<(f64, f64)>,
    tolerance: f64,
}

fn circle_trim_through_point(
    circle: &remus_math::curves::Circle3D,
    start: Point3,
    through: Point3,
    end: Point3,
    prefer_positive: bool,
) -> Option<(f64, f64)> {
    let tau = std::f64::consts::TAU;
    let t0 = circle.project(start);
    let end_positive = (circle.project(end) - t0).rem_euclid(tau);
    let positive_span = if end_positive <= 1e-12 {
        tau
    } else {
        end_positive
    };
    let through_positive = (circle.project(through) - t0).rem_euclid(tau);
    let positive_contains = through_positive <= positive_span + 1e-10;
    let negative_span = positive_span - tau;
    let through_negative = -((t0 - circle.project(through)).rem_euclid(tau));
    let negative_contains = through_negative >= negative_span - 1e-10;
    match (positive_contains, negative_contains, prefer_positive) {
        (true, false, _) | (true, true, true) => Some((t0, t0 + positive_span)),
        (false, true, _) | (true, true, false) => Some((t0, t0 + negative_span)),
        (false, false, _) => None,
    }
}

fn profile_source_domain(
    edge: &Edge,
    start: Point3,
    end: Point3,
) -> Result<(f64, f64), crate::OperationsError> {
    match edge.strict_domain() {
        Ok(range) => Ok(range),
        Err(EdgeDomainError::Missing { .. }) => {
            let range = edge.curve().reconstruct_domain_from_endpoints(start, end);
            let mut probe = Edge::with_tolerance(
                edge.start(),
                edge.end(),
                edge.curve().clone(),
                edge.tolerance(),
            );
            probe.set_trim(Some(range));
            probe
                .strict_domain()
                .map_err(|error| crate::OperationsError::InvalidInput {
                    reason: format!(
                        "loft raw profile cannot establish parameter authority: {error}"
                    ),
                })?;
            Ok(range)
        }
        Err(error) => Err(crate::OperationsError::InvalidInput {
            reason: format!("loft profile has invalid stored parameter authority: {error}"),
        }),
    }
}

/// Merge consecutive arcs lying on the same circle into a single arc.
///
/// A 90° rounded-rect corner can arrive as one arc or as several co-circular
/// sub-arcs — drawn profiles (`drawRoundedRectangle`) split corners
/// inconsistently with size (e.g. one section's corner is one arc, another's is
/// two). Left as-is, the loft profiles get mismatched edge counts and the
/// curve-preserving path bails to the faceted polygon loft. Normalizing each
/// profile to canonical one-arc-per-corner lets split- and single-arc corners
/// align so multi-section lips/sockets keep analytic corners.
fn merge_cocircular_arcs(edges: Vec<ProfileEdgeGeom>) -> Vec<ProfileEdgeGeom> {
    use remus_math::curves::Circle3D;
    let tol = Tolerance::new();
    let same_circle = |c0: &Circle3D, c1: &Circle3D| -> bool {
        let (Ok(n0), Ok(n1)) = (c0.normal().normalize(), c1.normal().normalize()) else {
            return false;
        };
        n0.dot(n1).abs() >= 1.0 - tol.angular
            && (c0.center() - c1.center()).length() <= tol.linear
            && (c0.radius() - c1.radius()).abs() <= tol.linear
    };
    let mut out: Vec<ProfileEdgeGeom> = Vec::with_capacity(edges.len());
    for e in edges {
        let merge = matches!(&e.curve, EdgeCurve::Circle(_))
            && out.last().is_some_and(|last| {
                matches!(
                    (&last.curve, &e.curve),
                    (EdgeCurve::Circle(c0), EdgeCurve::Circle(c1)) if same_circle(c0, c1)
                )
            });
        if merge && let Some(last) = out.last_mut() {
            let EdgeCurve::Circle(circle) = &last.curve else {
                return out;
            };
            let prefer_positive = last.trim.is_some_and(|(start, end)| end > start);
            let Some(trim) =
                circle_trim_through_point(circle, last.start, e.start, e.end, prefer_positive)
            else {
                out.push(e);
                continue;
            };
            last.end = e.end;
            last.trim = Some(trim);
            last.tolerance = last.tolerance.max(e.tolerance);
        } else {
            out.push(e);
        }
    }
    // Wrap-around: a corner split across the closing seam (leading & trailing
    // arcs share a circle). Fold the trailing arc back into the leading one.
    if out.len() > 2 {
        let wrap = matches!(
            (&out[0].curve, &out[out.len() - 1].curve),
            (EdgeCurve::Circle(cf), EdgeCurve::Circle(cl)) if same_circle(cf, cl)
        );
        if wrap
            && let Some(last) = out.pop()
            && let Some(first) = out.first_mut()
        {
            let EdgeCurve::Circle(circle) = &first.curve else {
                return out;
            };
            let prefer_positive = first.trim.is_some_and(|(start, end)| end > start);
            if let Some(trim) = circle_trim_through_point(
                circle,
                last.start,
                first.start,
                first.end,
                prefer_positive,
            ) {
                first.start = last.start;
                first.trim = Some(trim);
                first.tolerance = first.tolerance.max(last.tolerance);
            } else {
                out.push(last);
            }
        }
    }
    out
}

/// Extract a planar profile's outer-wire edges in traversal order, each
/// oriented so `start`→`end` follows the wire. Returns `None` if the face is
/// not planar or has inner wires (holes).
///
/// NURBS edges are recognized back to their analytic form (a brepjs sketch
/// delivers rounded-rect corner arcs and even straight runs as NURBS): without
/// recognition the curve-preserving loft bails on every sketch-built profile
/// and the polygon path facets the corners — the gridfinity socket loses
/// ~1-2.5% of its volume to chord wedges and every downstream boolean sees
/// all-plane socket operands.
fn profile_oriented_edges(
    topo: &Topology,
    fid: FaceId,
) -> Result<Option<Vec<ProfileEdgeGeom>>, crate::OperationsError> {
    let face = topo.face(fid)?;
    if !matches!(face.surface(), FaceSurface::Plane { .. }) || !face.inner_wires().is_empty() {
        return Ok(None);
    }
    let wire = topo.wire(face.outer_wire())?;
    let oes = wire.edges();
    if oes.len() < 3 {
        return Ok(None);
    }
    let recog_tol = Tolerance::new().linear * 100.0;
    let mut out = Vec::with_capacity(oes.len());
    for oe in oes {
        let edge = topo.edge(oe.edge())?;
        let start_vertex = topo.vertex(edge.start())?;
        let end_vertex = topo.vertex(edge.end())?;
        let tolerances = [start_vertex.tolerance(), end_vertex.tolerance()];
        if tolerances
            .into_iter()
            .any(|value| !value.is_finite() || value < 0.0)
            || edge
                .tolerance()
                .is_some_and(|value| !value.is_finite() || value < 0.0)
        {
            return Err(crate::OperationsError::InvalidInput {
                reason: "loft profile edge has invalid tolerance authority".into(),
            });
        }
        let tolerance =
            edge.effective_tolerance(start_vertex.tolerance().max(end_vertex.tolerance()));
        let s = start_vertex.point();
        let e = end_vertex.point();
        let (start, end) = if oe.is_forward() { (s, e) } else { (e, s) };
        let source_trim = if matches!(edge.curve(), EdgeCurve::Line) {
            None
        } else {
            let range = profile_source_domain(edge, s, e)?;
            Some(if oe.is_forward() {
                range
            } else {
                (range.1, range.0)
            })
        };
        let (curve, trim) = match edge.curve() {
            EdgeCurve::NurbsCurve(nc) => {
                match remus_geometry::convert::recognize_curve(nc, recog_tol) {
                    remus_geometry::convert::RecognizedCurve::Circle {
                        center,
                        normal,
                        radius,
                    } => {
                        let circle = remus_math::curves::Circle3D::new(center, normal, radius)
                            .map_err(crate::OperationsError::Math)?;
                        let source_range =
                            source_trim.ok_or_else(|| crate::OperationsError::InvalidInput {
                                reason: "recognized loft circle lost its source trim".into(),
                            })?;
                        let source_midpoint = edge.curve().evaluate_with_endpoints(
                            f64::midpoint(source_range.0, source_range.1),
                            s,
                            e,
                        );
                        let trim = circle_trim_through_point(
                            &circle,
                            start,
                            source_midpoint,
                            end,
                            source_range.1 > source_range.0,
                        )
                        .ok_or_else(|| {
                            crate::OperationsError::InvalidInput {
                                reason: "recognized loft circle cannot retain its source branch"
                                    .into(),
                            }
                        })?;
                        for (label, parameter, expected) in [
                            ("start", trim.0, start),
                            ("midpoint", f64::midpoint(trim.0, trim.1), source_midpoint),
                            ("end", trim.1, end),
                        ] {
                            let residual = (circle.evaluate(parameter) - expected).length();
                            if !residual.is_finite() || residual > tolerance {
                                return Err(crate::OperationsError::InvalidInput {
                                    reason: format!(
                                        "recognized loft circle {label} changes source geometry \
                                         by {residual} (tolerance {tolerance})"
                                    ),
                                });
                            }
                        }
                        (EdgeCurve::Circle(circle), Some(trim))
                    }
                    remus_geometry::convert::RecognizedCurve::Line { .. } => {
                        (EdgeCurve::Line, None)
                    }
                    _ => (edge.curve().clone(), source_trim),
                }
            }
            c => (c.clone(), source_trim),
        };
        out.push(ProfileEdgeGeom {
            curve,
            start,
            end,
            trim,
            tolerance,
        });
    }
    Ok(Some(merge_cocircular_arcs(out)))
}

fn junctions(profile: &[ProfileEdgeGeom]) -> Vec<Point3> {
    profile.iter().map(|e| e.start).collect()
}

/// Whether edge `i` of `a` is the same type of curve as edge `i + shift` of
/// `b`, for every `i`.
fn same_kinds(a: &[ProfileEdgeGeom], b: &[ProfileEdgeGeom], shift: usize) -> bool {
    a.iter()
        .zip(b.iter().cycle().skip(shift))
        .all(|(a, b)| std::mem::discriminant(&a.curve) == std::mem::discriminant(&b.curve))
}

/// Whether a profile's first arc runs up its circle's parameter.
fn ascending(profile: &[ProfileEdgeGeom]) -> Option<bool> {
    profile.iter().find_map(|e| e.trim.map(|(a, b)| b > a))
}

/// Trace a profile the other way round from the same junction. Every arc then
/// runs up its circle's parameter, or down it, as `up` says; `None` keeps each
/// as it was. `false` when an arc cannot keep its span.
fn reverse_profile_edges(profile: &mut [ProfileEdgeGeom], up: Option<bool>) -> bool {
    profile.reverse();
    for e in profile {
        std::mem::swap(&mut e.start, &mut e.end);
        if let EdgeCurve::Circle(c) = &e.curve {
            let Some((from, to)) = e.trim else {
                return false;
            };
            if up.is_some_and(|up| up != (to > from)) {
                e.trim = Some((to, from));
                continue;
            }
            // Reversing an arc's endpoints alone selects the complementary
            // span (the natural circle direction now runs the long way
            // around); flip the circle normal so the same minor arc is traced
            // in the opposite direction.
            let middle = c.evaluate(f64::midpoint(from, to));
            let Ok(flipped) =
                remus_math::curves::Circle3D::new(c.center(), c.normal() * -1.0, c.radius())
            else {
                return false;
            };
            let Some(trim) = circle_trim_through_point(&flipped, e.start, middle, e.end, true)
            else {
                return false;
            };
            e.curve = EdgeCurve::Circle(flipped);
            e.trim = Some(trim);
        }
    }
    true
}

/// Start every profile at the edge that turns it least from the one before,
/// lines on lines and arcs on arcs, and trace it the same way round.
///
/// `false` when some profile's edges match its neighbour's from no start.
fn align_profile_edges(profiles: &mut [Vec<ProfileEdgeGeom>]) -> bool {
    let mut turned = 0;
    for k in 1..profiles.len() {
        let (before, rest) = profiles.split_at_mut(k);
        let (before, profile) = (&before[k - 1], &mut rest[0]);
        let from = junctions(before);
        // Neighbouring rims run the same way along their circles, as they do
        // when both are drawn alike.
        if starts::opposed(&from, &junctions(profile))
            && !reverse_profile_edges(profile, ascending(before))
        {
            return false;
        }
        profile.rotate_left(turned);
        let fits = |shift| same_kinds(before, profile, shift);
        let Some(shift) = starts::least_turn(&from, &junctions(profile), fits) else {
            return false;
        };
        profile.rotate_left(shift);
        turned = (turned + shift) % profile.len();
    }
    true
}

/// When two corner arcs are coaxial (same axis direction, centers differing
/// only along that axis), the ruled surface between them is an exact analytic
/// `Cylinder` (equal radii) or `Cone` (unequal radii) — which downstream
/// booleans handle far more robustly than a generic ruled NURBS. Mirrors the
/// reference `BRepFill_Generator`. Returns `None` for non-coaxial arcs (caller
/// falls back to a ruled NURBS).
fn coaxial_corner_surface(
    c0: &remus_math::curves::Circle3D,
    c1: &remus_math::curves::Circle3D,
    tol: Tolerance,
) -> Option<FaceSurface> {
    let n = c0.normal().normalize().ok()?;
    // Both arcs must share the same axis direction.
    if (c1.normal().normalize().ok()?.dot(n)).abs() < 1.0 - tol.angular {
        return None;
    }
    let (o0, o1) = (c0.center(), c1.center());
    let (r0, r1) = (c0.radius(), c1.radius());
    let d = o1 - o0;
    let height = d.dot(n);
    // Centers must be coaxial (no lateral offset) and the band non-degenerate.
    if (d - n * height).length() > tol.linear || height.abs() < tol.linear {
        return None;
    }
    if (r0 - r1).abs() < tol.linear {
        let cyl = remus_math::surfaces::CylindricalSurface::new(o0, n, r0).ok()?;
        return Some(FaceSurface::Cylinder(cyl));
    }
    // Cone: apex on the axis through the corner center where the generator
    // radius reaches zero (same construction as `build_coaxial_band_stack`,
    // offset to the corner center instead of the global axis).
    let s_apex = -r0 * height / (r1 - r0);
    let apex = o0 + n * s_apex;
    let (axis_sign, r_ref, axial_to_ref) = if r1 > r0 {
        (1.0_f64, r1, height - s_apex)
    } else {
        (-1.0_f64, r0, s_apex)
    };
    let half_angle = axial_to_ref.abs().atan2(r_ref);
    let cone = remus_math::surfaces::ConicalSurface::new(apex, n * axis_sign, half_angle).ok()?;
    Some(FaceSurface::Cone(cone))
}

/// Build a degree-(1, p) ruled NURBS surface between two circular arcs using
/// their exact stored parameter authority. Returns `None` if
/// the two arcs convert to incompatible NURBS (different degree or
/// control-point count) — the caller then falls back to the polygon loft.
fn ruled_arc_surface(
    c0: &remus_math::curves::Circle3D,
    range0: (f64, f64),
    c1: &remus_math::curves::Circle3D,
    range1: (f64, f64),
) -> Option<NurbsSurface> {
    let mut nc0 = remus_geometry::convert::circle_to_nurbs(c0, range0.0, range0.1).ok()?;
    let mut nc1 = remus_geometry::convert::circle_to_nurbs(c1, range1.0, range1.1).ok()?;
    if nc0.control_points().len() != nc1.control_points().len() {
        // Same-shape arcs can still segment differently when their spans sit
        // on opposite sides of the π/2-multiple ceil boundary (float jitter);
        // re-convert BOTH arcs at the larger segment count so the ruled
        // pairing survives. Splitting finer never violates the ≤ π/2
        // per-segment invariant; the conversion itself rejects a count too
        // small for either span.
        let segs = ((nc0.control_points().len() - 1) / 2).max((nc1.control_points().len() - 1) / 2);
        nc0 = remus_geometry::convert::circle_to_nurbs_with_segments(c0, range0.0, range0.1, segs)
            .ok()?;
        nc1 = remus_geometry::convert::circle_to_nurbs_with_segments(c1, range1.0, range1.1, segs)
            .ok()?;
    }
    if nc0.degree() != nc1.degree() || nc0.control_points().len() != nc1.control_points().len() {
        return None;
    }
    NurbsSurface::new(
        1,
        nc0.degree(),
        vec![0.0, 0.0, 1.0, 1.0],
        nc0.knots().to_vec(),
        vec![nc0.control_points().to_vec(), nc1.control_points().to_vec()],
        vec![nc0.weights().to_vec(), nc1.weights().to_vec()],
    )
    .ok()
}

/// Loft profiles that share the same boundary edge structure while preserving
/// curved edges (arcs stay arcs via ruled NURBS side faces) instead of
/// faceting them. Returns `None` (fall back to the polygon path) unless every
/// profile is planar, hole-free, winds CCW about the stacking direction, has
/// the same edge count, the i-th edge has the same curve type in every profile,
/// at least one edge is curved, and all edges are `Line`/`Circle`. With
/// [`Starts::LeastTurn`] the `i`-th edges are counted from where each profile
/// is least turned ([`align_profile_edges`]).
#[allow(clippy::too_many_lines)]
fn try_loft_matching_curved_profiles(
    topo: &mut Topology,
    profiles: &[FaceId],
    starts: Starts,
) -> Result<Option<SolidId>, crate::OperationsError> {
    let tol = Tolerance::new();
    let num_profiles = profiles.len();

    // Curve-preserve any chain of N >= 2 profiles. The section loops below
    // (steps 3b/4/6) already build one ruled band per adjacent profile pair, so
    // a multi-section gridfinity lip/socket keeps its arc corners analytic
    // (Cylinder/Cone/ruled-NURBS) instead of faceting to a polygon. An analytic
    // operand is exactly what the downstream cut/fuse needs to stay watertight —
    // a faceted multi-section lip is what drove the boolean to its non-manifold
    // mesh fallback. `loft()` already guarantees >= 2 profiles.
    if num_profiles < 2 {
        return Ok(None);
    }

    // 1. Extract every profile's ordered oriented edges.
    let mut profs: Vec<Vec<ProfileEdgeGeom>> = Vec::with_capacity(num_profiles);
    for &fid in profiles {
        match profile_oriented_edges(topo, fid)? {
            Some(edges) => profs.push(edges),
            None => return Ok(None),
        }
    }

    // 2. Only Line/Circle edges are handled, and only worth it if some edge is
    //    curved (an all-Line profile gives the identical polygon result).
    let all_line = profs[0].iter().all(|e| matches!(e.curve, EdgeCurve::Line));
    let unsupported = profs[0]
        .iter()
        .any(|e| !matches!(e.curve, EdgeCurve::Line | EdgeCurve::Circle(_)));
    if all_line || unsupported {
        return Ok(None);
    }
    // Same edge count + matching per-edge curve type across all profiles.
    let n = profs[0].len();
    if profs.iter().any(|p| p.len() != n)
        || (starts != Starts::AsGiven && !align_profile_edges(&mut profs))
        || profs.iter().any(|p| !same_kinds(&profs[0], p, 0))
    {
        return Ok(None);
    }

    // 3. Stacking direction + CCW gate. Each profile's junction points (edge
    //    starts) must wind CCW about the stacking axis so corner arcs stay
    //    convex and cap normals point outward.
    #[allow(clippy::cast_precision_loss)]
    let centroid = |pts: &[Point3]| -> Point3 {
        let (mut x, mut y, mut z) = (0.0, 0.0, 0.0);
        for p in pts {
            x += p.x();
            y += p.y();
            z += p.z();
        }
        let inv = 1.0 / pts.len() as f64;
        Point3::new(x * inv, y * inv, z * inv)
    };
    let axis = centroid(&junctions(&profs[num_profiles - 1])) - centroid(&junctions(&profs[0]));
    if axis.length() < tol.linear {
        return Ok(None);
    }
    // Profiles wound opposite the stacking axis are reversed, not rejected: a
    // loft stacked DOWNWARD from CCW-sketched sections (the gridfinity socket,
    // whose top face sits at z=0 and lofts to −height) winds every profile CW
    // about the axis. Bailing here sent every such loft to the faceting
    // polygon path even though its arcs were pristine. Mixed windings stay a
    // bail — that is degenerate input, not a convention difference.
    // Compare as a cosine (unit normal vs unit axis) so the reliability gate
    // is dimensionless — a raw Newell·axis dot is area-scaled and a machine-
    // epsilon test on it would pass geometrically meaningless windings on
    // near-degenerate profiles straight into the reversal below.
    let axis_unit = axis * (1.0 / axis.length());
    let windings: Vec<f64> = profs
        .iter()
        .map(|p| {
            let n = crate::winding::newell_normal(&junctions(p));
            let len = n.length();
            if len < tol.linear * tol.linear {
                0.0
            } else {
                n.dot(axis_unit) / len
            }
        })
        .collect();
    if windings.iter().any(|&w| w.abs() < 1e-6) {
        return Ok(None);
    }
    if windings.iter().all(|&w| w < 0.0) {
        if !profs.iter_mut().all(|p| reverse_profile_edges(p, None)) {
            return Ok(None);
        }
    } else if windings.iter().any(|&w| w < 0.0) {
        return Ok(None);
    }

    // Ring edges are allocated from each edge start and the following edge's
    // start. Prove and then canonicalize every junction before any result
    // allocation so the stored trim is certified against the exact vertex the
    // result edge will actually use, not merely against a nearby predecessor
    // endpoint from a disconnected raw wire.
    for (profile_index, profile) in profs.iter_mut().enumerate() {
        let canonical_ends: Vec<(Point3, f64)> = (0..profile.len())
            .map(|index| {
                let next = &profile[(index + 1) % profile.len()];
                (next.start, next.tolerance)
            })
            .collect();
        for (edge_index, (edge, (canonical_end, next_tolerance))) in
            profile.iter_mut().zip(canonical_ends).enumerate()
        {
            let junction_tolerance = edge.tolerance.max(next_tolerance);
            let gap = (edge.end - canonical_end).length();
            if !gap.is_finite() || gap > junction_tolerance {
                return Err(crate::OperationsError::InvalidInput {
                    reason: format!(
                        "loft profile {profile_index} junction after edge {edge_index} is \
                         disconnected by {gap} (tolerance {junction_tolerance})"
                    ),
                });
            }
            if let Some((_, end_parameter)) = edge.trim {
                let residual =
                    (edge
                        .curve
                        .evaluate_with_endpoints(end_parameter, edge.start, canonical_end)
                        - canonical_end)
                        .length();
                if !residual.is_finite() || residual > junction_tolerance {
                    return Err(crate::OperationsError::InvalidInput {
                        reason: format!(
                            "loft profile {profile_index} edge {edge_index} cannot use its \
                             canonical junction without changing authority by {residual} \
                             (tolerance {junction_tolerance})"
                        ),
                    });
                }
            }
            edge.end = canonical_end;
            edge.tolerance = junction_tolerance;
        }
    }

    // 3b. Pre-compute every side face's surface BEFORE mutating `topo`. A
    //     Circle-pair whose arcs convert to incompatible NURBS makes the whole
    //     loft fall back to the polygon path; doing it here means that `None`
    //     return leaves no orphaned vertices/edges/faces behind.
    let mut side_surfaces: Vec<(FaceSurface, bool)> = Vec::with_capacity((num_profiles - 1) * n);
    for s in 0..num_profiles - 1 {
        for i in 0..n {
            let (p0s, p0e) = (profs[s][i].start, profs[s][i].end);
            let p1s = profs[s + 1][i].start;
            let outward = (p0e - p0s).cross(p1s - p0s);
            let entry = match (&profs[s][i].curve, &profs[s + 1][i].curve) {
                (EdgeCurve::Line, EdgeCurve::Line) => (
                    ruled_quad_surface([p0s, p0e, profs[s + 1][i].end, p1s])?,
                    false,
                ),
                (EdgeCurve::Circle(c0), EdgeCurve::Circle(c1)) => {
                    let (Some(range0), Some(range1)) = (profs[s][i].trim, profs[s + 1][i].trim)
                    else {
                        return Err(crate::OperationsError::InvalidInput {
                            reason: "loft circle side lacks parameter authority".into(),
                        });
                    };
                    if let Some(surface) = coaxial_corner_surface(c0, c1, tol) {
                        // Radial-outward equals solid-outward only for a
                        // CONVEX corner arc (material inside the arc). A
                        // concave rounding puts the material outside the
                        // cylinder: the stored normal points into the solid
                        // and the face must be reversed (with the
                        // reversed-winding wire below), or every neighbour
                        // disagrees with it in the directed mesh while edge
                        // senses still pair. The chord-cross `outward` used
                        // by the other arms cannot discriminate here (a
                        // concave traversal flips the chord AND the radial
                        // normal together): profiles are CCW about the
                        // stacking direction, so material-outward is the
                        // TRAVERSAL TANGENT crossed with the connect
                        // direction, sampled at the arc midpoint.
                        let t_mid = f64::midpoint(range0.0, range0.1);
                        let mid = c0.evaluate(t_mid);
                        let tan = c0.tangent(t_mid);
                        // The connect direction along a COAXIAL band is the
                        // shared axis (the radial-difference part is
                        // orthogonal to the tested radial normal), so use
                        // the axis oriented from this profile to the next —
                        // exact at every arc parameter, no per-vertex
                        // connect vector needed.
                        let inward = c0
                            .normal()
                            .normalize()
                            .ok()
                            .and_then(|axis| {
                                let height = (c1.center() - c0.center()).dot(axis);
                                let up = axis * height.signum();
                                let outward_true = tan.cross(up);
                                surface
                                    .project_point(mid)
                                    .map(|(u, v)| surface.normal(u, v).dot(outward_true) < 0.0)
                            })
                            .unwrap_or(false);
                        (surface, inward)
                    } else {
                        let Some(surf) = ruled_arc_surface(c0, range0, c1, range1) else {
                            return Ok(None);
                        };
                        let inward = surf
                            .normal(0.5, 0.5)
                            .map(|nrm| nrm.dot(outward) < 0.0)
                            .unwrap_or(false);
                        if inward {
                            // Swapping the rails negates ∂S/∂u and flips the
                            // normal outward, so the face needs no reversal
                            // flag (and downstream consumers never see a
                            // reversed-wound loft wall). Fall back to the
                            // reversal flag if the swapped build fails.
                            match ruled_arc_surface(c1, range1, c0, range0) {
                                Some(flipped) => (FaceSurface::Nurbs(flipped), false),
                                None => (FaceSurface::Nurbs(surf), true),
                            }
                        } else {
                            (FaceSurface::Nurbs(surf), false)
                        }
                    }
                }
                _ => return Ok(None),
            };
            side_surfaces.push(entry);
        }
    }

    // 4. Ring vertices, ring edges (curve-preserving), connecting edges.
    for (profile_index, profile) in profs.iter().enumerate() {
        for (edge_index, edge) in profile.iter().enumerate() {
            if let Some(trim) = edge.trim {
                for (label, parameter, expected) in [
                    ("start", trim.0, edge.start),
                    (
                        "midpoint",
                        f64::midpoint(trim.0, trim.1),
                        edge.curve.evaluate_with_endpoints(
                            f64::midpoint(trim.0, trim.1),
                            edge.start,
                            edge.end,
                        ),
                    ),
                    ("end", trim.1, edge.end),
                ] {
                    let actual = edge
                        .curve
                        .evaluate_with_endpoints(parameter, edge.start, edge.end);
                    let residual = (actual - expected).length();
                    if !residual.is_finite() || residual > edge.tolerance {
                        return Err(crate::OperationsError::InvalidInput {
                            reason: format!(
                                "loft profile {profile_index} edge {edge_index} {label} misses \
                                 its authority by {residual} (tolerance {})",
                                edge.tolerance
                            ),
                        });
                    }
                }
            } else if !matches!(edge.curve, EdgeCurve::Line) {
                return Err(crate::OperationsError::InvalidInput {
                    reason: format!(
                        "loft profile {profile_index} edge {edge_index} lacks parameter authority"
                    ),
                });
            }
        }
    }
    let ring_vids: Vec<Vec<VertexId>> = profs
        .iter()
        .map(|p| {
            p.iter()
                .map(|e| topo.add_vertex(Vertex::new(e.start, e.tolerance)))
                .collect()
        })
        .collect();
    let ring_eids: Vec<Vec<EdgeId>> = (0..num_profiles)
        .map(|s| {
            (0..n)
                .map(|i| {
                    let mut edge = Edge::with_tolerance(
                        ring_vids[s][i],
                        ring_vids[s][(i + 1) % n],
                        profs[s][i].curve.clone(),
                        Some(profs[s][i].tolerance),
                    );
                    edge.set_trim(profs[s][i].trim);
                    edge.strict_domain()
                        .map_err(|error| crate::OperationsError::InvalidInput {
                            reason: format!(
                                "loft result ring has invalid parameter authority: {error}"
                            ),
                        })?;
                    Ok(topo.add_edge(edge))
                })
                .collect::<Result<Vec<_>, crate::OperationsError>>()
        })
        .collect::<Result<Vec<_>, crate::OperationsError>>()?;
    let conn_eids: Vec<Vec<EdgeId>> = (0..num_profiles - 1)
        .map(|s| {
            (0..n)
                .map(|i| {
                    topo.add_edge(Edge::new(
                        ring_vids[s][i],
                        ring_vids[s + 1][i],
                        EdgeCurve::Line,
                    ))
                })
                .collect()
        })
        .collect();

    let mut all_faces = Vec::new();

    // 5. Start cap (reversed first profile → outward normal away from stack).
    {
        let jn = junctions(&profs[0]);
        let cap_normal = cap_normal_from_verts(&jn, true)?;
        let edges: Vec<OrientedEdge> = (0..n)
            .rev()
            .map(|i| OrientedEdge::new(ring_eids[0][i], false))
            .collect();
        let wid = topo.add_wire(Wire::new(edges, true).map_err(crate::OperationsError::Topology)?);
        let cap_d = dot_normal_point(cap_normal, jn[0]);
        all_faces.push(topo.add_face(Face::new(
            wid,
            vec![],
            FaceSurface::Plane {
                normal: cap_normal,
                d: cap_d,
            },
        )));
    }

    // 6. Side faces: one per corresponding edge pair per section, using the
    //    surfaces pre-computed in step 3b.
    for s in 0..num_profiles - 1 {
        for i in 0..n {
            let next_i = (i + 1) % n;
            let (surface, reversed) = side_surfaces[s * n + i].clone();
            // A reversed face must carry the reversed-winding wire so the
            // effective edge senses (is_forward XOR is_reversed) still
            // oppose its neighbours'.
            let edges = if reversed {
                vec![
                    OrientedEdge::new(conn_eids[s][i], true),
                    OrientedEdge::new(ring_eids[s + 1][i], true),
                    OrientedEdge::new(conn_eids[s][next_i], false),
                    OrientedEdge::new(ring_eids[s][i], false),
                ]
            } else {
                vec![
                    OrientedEdge::new(ring_eids[s][i], true),
                    OrientedEdge::new(conn_eids[s][next_i], true),
                    OrientedEdge::new(ring_eids[s + 1][i], false),
                    OrientedEdge::new(conn_eids[s][i], false),
                ]
            };
            let side_wire_id =
                topo.add_wire(Wire::new(edges, true).map_err(crate::OperationsError::Topology)?);
            let mut face = Face::new(side_wire_id, vec![], surface);
            if reversed {
                face.set_reversed(true);
            }
            let face_id = topo.add_face(face);
            if matches!(profs[s][i].curve, EdgeCurve::Line)
                && matches!(topo.face(face_id)?.surface(), FaceSurface::Nurbs(_))
            {
                set_rectangular_pcurves(topo, face_id)?;
            }
            all_faces.push(face_id);
        }
    }

    // 7. End cap (last profile, forward).
    {
        let jn = junctions(&profs[num_profiles - 1]);
        let cap_normal = cap_normal_from_verts(&jn, false)?;
        let edges: Vec<OrientedEdge> = (0..n)
            .map(|i| OrientedEdge::new(ring_eids[num_profiles - 1][i], true))
            .collect();
        let wid = topo.add_wire(Wire::new(edges, true).map_err(crate::OperationsError::Topology)?);
        let cap_d = dot_normal_point(cap_normal, jn[0]);
        all_faces.push(topo.add_face(Face::new(
            wid,
            vec![],
            FaceSurface::Plane {
                normal: cap_normal,
                d: cap_d,
            },
        )));
    }

    // 8. Assemble.
    let shell = Shell::new(all_faces).map_err(crate::OperationsError::Topology)?;
    let shell_id = topo.add_shell(shell);
    Ok(Some(topo.add_solid(Solid::new(shell_id, vec![]))))
}

/// Rotation matrix around an arbitrary unit axis by `angle` radians
/// (Rodrigues' formula). Duplicates `pattern::rotation_matrix` so loft
/// stays self-contained.
fn rodrigues_rotation(axis: Vec3, angle: f64) -> remus_math::mat::Mat4 {
    let cos_a = angle.cos();
    let sin_a = angle.sin();
    let omc = 1.0 - cos_a;
    let (ax, ay, az) = (axis.x(), axis.y(), axis.z());
    remus_math::mat::Mat4([
        [
            omc.mul_add(ax * ax, cos_a),
            ax.mul_add(ay * omc, -(sin_a * az)),
            ax.mul_add(az * omc, sin_a * ay),
            0.0,
        ],
        [
            ax.mul_add(ay * omc, sin_a * az),
            omc.mul_add(ay * ay, cos_a),
            ay.mul_add(az * omc, -(sin_a * ax)),
            0.0,
        ],
        [
            ax.mul_add(az * omc, -(sin_a * ay)),
            ay.mul_add(az * omc, sin_a * ax),
            omc.mul_add(az * az, cos_a),
            0.0,
        ],
        [0.0, 0.0, 0.0, 1.0],
    ])
}

/// Mint one seam-anchored full-turn rim only after its curve authority agrees
/// with the exact seam and antipode oracles.
fn add_certified_coaxial_ring(
    topo: &mut Topology,
    center: Point3,
    axis: Vec3,
    radius: f64,
    tolerance: f64,
) -> Result<(VertexId, EdgeId), crate::OperationsError> {
    let circle = remus_math::curves::Circle3D::new(center, axis, radius)
        .map_err(crate::OperationsError::Math)?;
    let seam = Point3::new(center.x() + radius, center.y(), center.z());
    let range = (
        circle.project(seam),
        circle.project(seam) + std::f64::consts::TAU,
    );
    let antipode = center - (seam - center);
    for (label, parameter, expected) in [
        ("start seam", range.0, seam),
        ("antipode", f64::midpoint(range.0, range.1), antipode),
        ("end seam", range.1, seam),
    ] {
        let residual = (circle.evaluate(parameter) - expected).length();
        if !residual.is_finite() || residual > tolerance {
            return Err(crate::OperationsError::InvalidInput {
                reason: format!(
                    "coaxial loft ring {label} misses its exact oracle by {residual} mm"
                ),
            });
        }
    }

    let seam_vertex = topo.add_vertex(Vertex::new(seam, tolerance));
    let mut edge = Edge::with_tolerance(
        seam_vertex,
        seam_vertex,
        EdgeCurve::Circle(circle),
        Some(tolerance),
    );
    edge.set_trim(Some(range));
    edge.strict_domain()
        .map_err(|error| crate::OperationsError::InvalidInput {
            reason: format!("coaxial loft ring has no authoritative full-turn domain: {error}"),
        })?;
    Ok((seam_vertex, topo.add_edge(edge)))
}

/// Build a watertight stack of analytic cylinder/cone bands along +Z.
///
/// `axial[k]` is the z-height of ring `k`, `radii[k]` its circle radius.
/// Adjacent rings are connected by a cylindrical patch (equal radii) or a
/// conical patch (differing radii). Ring circle edges are shared between
/// neighbouring bands (and the two end caps) for watertight topology.
#[allow(clippy::too_many_lines)]
fn build_coaxial_band_stack(
    topo: &mut Topology,
    axial: &[f64],
    radii: &[f64],
) -> Result<SolidId, crate::OperationsError> {
    let tol = Tolerance::new();
    let z_axis = Vec3::new(0.0, 0.0, 1.0);

    if axial.len() != radii.len()
        || axial.len() < 2
        || axial.iter().any(|value| !value.is_finite())
        || radii
            .iter()
            .any(|radius| !radius.is_finite() || *radius <= 0.0)
    {
        return Err(crate::OperationsError::InvalidInput {
            reason: "coaxial loft stack requires at least two finite positive-radius rings".into(),
        });
    }

    // One shared circle edge per ring (degenerate seam vertex at angle 0).
    let mut ring_edges = Vec::with_capacity(axial.len());
    let mut ring_seam_verts = Vec::with_capacity(axial.len());
    for (&z, &r) in axial.iter().zip(radii.iter()) {
        let (seam_v, e) =
            add_certified_coaxial_ring(topo, Point3::new(0.0, 0.0, z), z_axis, r, tol.linear)?;
        ring_edges.push(e);
        ring_seam_verts.push(seam_v);
    }

    let mut faces = Vec::new();

    for band in 0..axial.len() - 1 {
        let (z0, z1) = (axial[band], axial[band + 1]);
        let (r0, r1) = (radii[band], radii[band + 1]);
        let height = z1 - z0;

        let seam = topo.add_edge(Edge::new(
            ring_seam_verts[band],
            ring_seam_verts[band + 1],
            EdgeCurve::Line,
        ));

        let surface = if (r0 - r1).abs() < tol.linear {
            let cyl = remus_math::surfaces::CylindricalSurface::new(
                Point3::new(0.0, 0.0, z0),
                z_axis,
                r0,
            )
            .map_err(crate::OperationsError::Math)?;
            FaceSurface::Cylinder(cyl)
        } else {
            // Virtual apex where the band's generator reaches radius zero.
            let z_apex = z0 - r0 * height / (r1 - r0);
            // Axis points apex → larger-radius end so the v>0 generator
            // sweeps outward; half-angle is measured from the radial plane.
            let (apex_z, axis_sign, r_ref, axial_to_ref) = if r1 > r0 {
                (z_apex, 1.0_f64, r1, z1 - z_apex)
            } else {
                (z_apex, -1.0_f64, r0, z_apex - z0)
            };
            let half_angle = axial_to_ref.abs().atan2(r_ref);
            let cone = remus_math::surfaces::ConicalSurface::new(
                Point3::new(0.0, 0.0, apex_z),
                Vec3::new(0.0, 0.0, axis_sign),
                half_angle,
            )
            .map_err(crate::OperationsError::Math)?;
            FaceSurface::Cone(cone)
        };

        let lateral_wire = Wire::new(
            vec![
                OrientedEdge::new(ring_edges[band], true),
                OrientedEdge::new(seam, true),
                OrientedEdge::new(ring_edges[band + 1], false),
                OrientedEdge::new(seam, false),
            ],
            true,
        )
        .map_err(crate::OperationsError::Topology)?;
        let lateral_wid = topo.add_wire(lateral_wire);
        faces.push(topo.add_face(Face::new(lateral_wid, vec![], surface)));
    }

    // Bottom cap (reversed first ring edge → outward normal -Z).
    let bot_wire = Wire::new(vec![OrientedEdge::new(ring_edges[0], false)], true)
        .map_err(crate::OperationsError::Topology)?;
    let bot_wid = topo.add_wire(bot_wire);
    faces.push(topo.add_face(Face::new(
        bot_wid,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, -1.0),
            d: -axial[0],
        },
    )));

    // Top cap (forward last ring edge → outward normal +Z).
    let last = axial.len() - 1;
    let top_wire = Wire::new(vec![OrientedEdge::new(ring_edges[last], true)], true)
        .map_err(crate::OperationsError::Topology)?;
    let top_wid = topo.add_wire(top_wire);
    faces.push(topo.add_face(Face::new(
        top_wid,
        vec![],
        FaceSurface::Plane {
            normal: z_axis,
            d: axial[last],
        },
    )));

    let shell = Shell::new(faces).map_err(crate::OperationsError::Topology)?;
    let shell_id = topo.add_shell(shell);
    Ok(topo.add_solid(Solid::new(shell_id, vec![])))
}

/// Bound the original rational curve's displacement from a full circle.
/// Equal positive weights and knots give the rational convex-hull bound:
/// no point can move farther than the largest control-point displacement.
/// The sampled recognizer supplies a candidate only, never this proof.
fn full_circle_nurbs_matches(
    curve: &remus_math::nurbs::curve::NurbsCurve,
    center: Point3,
    axis: Vec3,
    radius: f64,
    tolerance: f64,
) -> bool {
    let Some(&first) = curve.control_points().first() else {
        return false;
    };
    if curve.weights().iter().any(|&weight| weight <= 0.0) {
        return false;
    }
    for normal in [axis, axis * -1.0] {
        let Ok(circle) =
            remus_math::curves::Circle3D::new_with_ref(center, normal, radius, first - center)
        else {
            continue;
        };
        let Ok(expected) =
            remus_geometry::convert::circle_to_nurbs(&circle, 0.0, std::f64::consts::TAU)
        else {
            continue;
        };
        if curve.degree() == expected.degree()
            && curve.knots() == expected.knots()
            && curve.weights() == expected.weights()
            && curve.control_points().len() == expected.control_points().len()
            && curve
                .control_points()
                .iter()
                .zip(expected.control_points())
                .all(|(&source, &target)| (source - target).length() <= tolerance)
        {
            return true;
        }
    }
    false
}

/// A full-turn circular section whose own circle agrees with its profile
/// plane: centre, the circle's unit axis and radius.
///
/// [`face_recognized_circle`] reports the face's plane normal and never asks
/// whether the circle lies in that plane. The oblique stack builds its rims
/// and caps from the circles alone, so it also requires the curve's axis to
/// be parallel to the plane normal, the centre to lie in the plane and the
/// seam vertex to lie on the circle. Anything else stays on the legacy path.
fn face_full_circle_section(topo: &Topology, face_id: FaceId) -> Option<(Point3, Vec3, f64)> {
    let tol = Tolerance::new();
    let (center, _, radius) = face_recognized_circle(topo, face_id)?;
    let face = topo.face(face_id).ok()?;
    let FaceSurface::Plane { normal, d } = face.surface() else {
        return None;
    };
    let normal_length = normal.length();
    if !normal_length.is_finite() || normal_length <= f64::EPSILON {
        return None;
    }
    let plane_normal = *normal * (1.0 / normal_length);
    let plane_offset = ((dot_normal_point(*normal, center) - d) / normal_length).abs();
    if plane_offset > tol.linear {
        return None;
    }
    let use_ = *topo.wire(face.outer_wire()).ok()?.edges().first()?;
    let edge = topo.edge(use_.edge()).ok()?;
    let range = edge.strict_domain().ok()?;
    let axis = match edge.curve() {
        EdgeCurve::Circle(circle) => {
            let turn_error = ((range.1 - range.0).abs() - std::f64::consts::TAU).abs();
            if turn_error > tol.angular || radius * turn_error > tol.linear * 0.5 {
                return None;
            }
            circle.normal()
        }
        EdgeCurve::NurbsCurve(curve) => {
            let whole = curve.domain();
            if range.0.min(range.1).to_bits() != whole.0.to_bits()
                || range.0.max(range.1).to_bits() != whole.1.to_bits()
            {
                return None;
            }
            match remus_geometry::convert::recognize_curve(curve, tol.linear * 100.0) {
                remus_geometry::convert::RecognizedCurve::Circle { normal, .. }
                    if full_circle_nurbs_matches(
                        curve,
                        center,
                        normal,
                        radius,
                        tol.linear * 0.5,
                    ) =>
                {
                    normal
                }
                remus_geometry::convert::RecognizedCurve::Circle { .. }
                | remus_geometry::convert::RecognizedCurve::Line { .. }
                | remus_geometry::convert::RecognizedCurve::Ellipse { .. }
                | remus_geometry::convert::RecognizedCurve::Hyperbola { .. }
                | remus_geometry::convert::RecognizedCurve::Parabola { .. }
                | remus_geometry::convert::RecognizedCurve::NotRecognized => return None,
            }
        }
        EdgeCurve::Line
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => return None,
    }
    .normalize()
    .ok()?;
    let plane_axis_error = axis.cross(plane_normal).length();
    if plane_axis_error > tol.angular || plane_offset + radius * plane_axis_error > tol.linear * 0.5
    {
        return None;
    }
    let seam_vertex = topo.vertex(edge.start()).ok()?;
    let offset = seam_vertex.point() - center;
    let radial = (offset - axis * offset.dot(axis)).length();
    let seam_tolerance = tol.linear * 0.5;
    if !radial.is_finite()
        || (radial - radius).abs() > seam_tolerance
        || offset.dot(axis).abs() > seam_tolerance
    {
        return None;
    }
    Some((center, axis, radius))
}

/// Mint a full-turn rim at the circle's own `evaluate(0)` seam only after its
/// curve authority agrees with the exact seam and antipode oracles.
fn add_certified_full_turn_ring(
    topo: &mut Topology,
    circle: remus_math::curves::Circle3D,
    tolerance: f64,
) -> Result<(VertexId, EdgeId), crate::OperationsError> {
    let range = (0.0, std::f64::consts::TAU);
    let center = circle.center();
    let seam = center + circle.u_axis() * circle.radius();
    let antipode = center - circle.u_axis() * circle.radius();
    for (label, parameter, expected) in [
        ("start seam", range.0, seam),
        ("antipode", std::f64::consts::PI, antipode),
        ("end seam", range.1, seam),
    ] {
        let residual = (circle.evaluate(parameter) - expected).length();
        if !residual.is_finite() || residual > tolerance {
            return Err(crate::OperationsError::InvalidInput {
                reason: format!(
                    "oblique loft ring {label} misses its exact oracle by {residual} mm"
                ),
            });
        }
    }
    let seam_vertex = topo.add_vertex(Vertex::new(circle.evaluate(range.0), tolerance));
    let mut edge = Edge::with_tolerance(
        seam_vertex,
        seam_vertex,
        EdgeCurve::Circle(circle),
        Some(tolerance),
    );
    edge.set_trim(Some(range));
    edge.strict_domain()
        .map_err(|error| crate::OperationsError::InvalidInput {
            reason: format!("oblique loft ring has no authoritative full-turn domain: {error}"),
        })?;
    Ok((seam_vertex, topo.add_edge(edge)))
}

/// The exact ruled band between two parallel full circles that share an axis
/// direction and a reference direction, joining equal circle angles.
///
/// Both rims convert at the same angular span, so their rational quadratic
/// knots and weights are identical; a degree-1 rail between rows with equal
/// weights is then the affine blend of equal-parameter rim points. The
/// section at rail parameter `u` is therefore the exact circle whose centre
/// and radius blend linearly — an oblique circular cone (or cylinder when
/// the radii agree). That closed form, and the outward orientation, are
/// checked on a grid before the surface is accepted; `None` keeps the
/// legacy polygon path.
///
/// u runs from the upper rim to the lower rim and v around both rims, so
/// `∂u × ∂v` (rail down × counter-clockwise tangent) points out of the solid.
fn oblique_circle_band(
    lower: &remus_math::curves::Circle3D,
    upper: &remus_math::curves::Circle3D,
    axis: Vec3,
    tol: Tolerance,
) -> Result<Option<NurbsSurface>, crate::OperationsError> {
    const RAIL_SAMPLES: u32 = 8;
    const TURN_SAMPLES: u32 = 32;
    let turn = std::f64::consts::TAU;
    let (Ok(lower_rim), Ok(upper_rim)) = (
        remus_geometry::convert::circle_to_nurbs(lower, 0.0, turn),
        remus_geometry::convert::circle_to_nurbs(upper, 0.0, turn),
    ) else {
        return Ok(None);
    };
    if lower_rim.degree() != upper_rim.degree()
        || lower_rim.knots() != upper_rim.knots()
        || lower_rim.weights() != upper_rim.weights()
        || lower_rim.control_points().len() != upper_rim.control_points().len()
    {
        return Ok(None);
    }
    let surface = NurbsSurface::new(
        1,
        lower_rim.degree(),
        vec![0.0, 0.0, 1.0, 1.0],
        lower_rim.knots().to_vec(),
        vec![
            upper_rim.control_points().to_vec(),
            lower_rim.control_points().to_vec(),
        ],
        vec![upper_rim.weights().to_vec(), lower_rim.weights().to_vec()],
    )?;
    for rail in 0..=RAIL_SAMPLES {
        let u = f64::from(rail) / f64::from(RAIL_SAMPLES);
        let center = upper.center() + (lower.center() - upper.center()) * u;
        let radius = (lower.radius() - upper.radius()).mul_add(u, upper.radius());
        for around in 0..TURN_SAMPLES {
            let v = (f64::from(around) + 0.5) / f64::from(TURN_SAMPLES);
            let offset = surface.evaluate(u, v) - center;
            let axial = offset.dot(axis);
            let radial = (offset - axis * axial).length();
            if !radial.is_finite()
                || axial.abs() > tol.linear
                || (radial - radius).abs() > tol.linear
            {
                return Ok(None);
            }
            match surface.normal(u, v) {
                Ok(normal) if normal.dot(offset) > 0.0 => {}
                _ => return Ok(None),
            }
        }
    }
    Ok(Some(surface))
}

/// Loft a stack of parallel full circles whose centres are laterally offset.
///
/// Every circle's axis must be parallel to the first one, and the centres
/// must advance strictly along that axis (each band has positive height);
/// lateral offsets are free. The result keeps one exact full-turn circle per
/// section, one exact ruled band per adjacent pair (see
/// [`oblique_circle_band`]), and planar caps on the end circles. Returns
/// `Ok(None)` without mutating `topo` for anything else, so the general loft
/// keeps handling it.
fn try_loft_parallel_circle_stack(
    topo: &mut Topology,
    profiles: &[FaceId],
) -> Result<Option<SolidId>, crate::OperationsError> {
    let tol = Tolerance::new();
    let mut sections = Vec::with_capacity(profiles.len());
    for &fid in profiles {
        match face_full_circle_section(topo, fid) {
            Some(section) => sections.push(section),
            None => return Ok(None),
        }
    }
    if sections.len() < 2 {
        return Ok(None);
    }
    let (first_center, first_axis, first_radius) = sections[0];
    let rise = (sections[1].0 - first_center).dot(first_axis);
    if !rise.is_finite() || rise.abs() <= tol.linear {
        return Ok(None);
    }
    // Orient the shared axis from the first section toward the second so
    // the caps and band normals point out of the solid either way round.
    let axis = if rise > 0.0 {
        first_axis
    } else {
        first_axis * -1.0
    };
    let mut previous = f64::NEG_INFINITY;
    for &(center, section_axis, radius) in &sections {
        let height = (center - first_center).dot(axis);
        let axis_error = section_axis.cross(axis).length();
        if axis_error > tol.angular
            || radius * axis_error > tol.linear * 0.5
            || !radius.is_finite()
            || radius <= tol.linear
            || !height.is_finite()
            || height <= previous + tol.linear
        {
            return Ok(None);
        }
        previous = height;
    }

    // One reference direction for every rim, so equal parameters face the
    // same way and the seam is a straight generator of each band.
    let reference = remus_math::curves::Circle3D::new(first_center, axis, first_radius)
        .map_err(crate::OperationsError::Math)?
        .u_axis();
    let circles = sections
        .iter()
        .map(|&(center, _, radius)| {
            remus_math::curves::Circle3D::new_with_ref(center, axis, radius, reference)
        })
        .collect::<Result<Vec<_>, _>>()
        .map_err(crate::OperationsError::Math)?;

    // Certify every band before any allocation so a refusal leaves `topo`
    // untouched for the fallback path.
    let mut bands = Vec::with_capacity(circles.len() - 1);
    for pair in circles.windows(2) {
        match oblique_circle_band(&pair[0], &pair[1], axis, tol)? {
            Some(surface) => bands.push(surface),
            None => return Ok(None),
        }
    }

    let mut ring_vertices = Vec::with_capacity(circles.len());
    let mut ring_edges = Vec::with_capacity(circles.len());
    for circle in &circles {
        let (vertex, edge) = add_certified_full_turn_ring(topo, circle.clone(), tol.linear)?;
        ring_vertices.push(vertex);
        ring_edges.push(edge);
    }

    let mut faces = Vec::with_capacity(circles.len() + 1);
    let bottom_normal = axis * -1.0;
    let bottom_wire = topo.add_wire(Wire::new(
        vec![OrientedEdge::new(ring_edges[0], false)],
        true,
    )?);
    faces.push(topo.add_face(Face::new(
        bottom_wire,
        vec![],
        FaceSurface::Plane {
            normal: bottom_normal,
            d: dot_normal_point(bottom_normal, circles[0].center()),
        },
    )));
    for (band, surface) in bands.into_iter().enumerate() {
        // The seam joins the two rims' `evaluate(0)` points: the surface's
        // own v = 0 generator, since both rim rows start there with equal
        // weights.
        let seam = topo.add_edge(Edge::new(
            ring_vertices[band],
            ring_vertices[band + 1],
            EdgeCurve::Line,
        ));
        let wire = topo.add_wire(Wire::new(
            vec![
                OrientedEdge::new(ring_edges[band], true),
                OrientedEdge::new(seam, true),
                OrientedEdge::new(ring_edges[band + 1], false),
                OrientedEdge::new(seam, false),
            ],
            true,
        )?);
        faces.push(topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface))));
    }
    let last = circles.len() - 1;
    let top_wire = topo.add_wire(Wire::new(
        vec![OrientedEdge::new(ring_edges[last], true)],
        true,
    )?);
    faces.push(topo.add_face(Face::new(
        top_wire,
        vec![],
        FaceSurface::Plane {
            normal: axis,
            d: dot_normal_point(axis, circles[last].center()),
        },
    )));

    let shell = Shell::new(faces).map_err(crate::OperationsError::Topology)?;
    let shell_id = topo.add_shell(shell);
    Ok(Some(topo.add_solid(Solid::new(shell_id, vec![]))))
}

/// Recognize a planar face as a circle (center, plane normal, radius).
/// Returns `None` when the face's outer wire isn't a single closed
/// circular edge (or NURBS-recognized circular edge), or when the
/// surface isn't planar.
fn face_recognized_circle(topo: &Topology, face_id: FaceId) -> Option<(Point3, Vec3, f64)> {
    let face = topo.face(face_id).ok()?;
    if !face.inner_wires().is_empty() {
        return None;
    }
    let normal = match face.surface() {
        FaceSurface::Plane { normal, .. } => *normal,
        _ => return None,
    };
    let wire = topo.wire(face.outer_wire()).ok()?;
    let edges = wire.edges();
    if edges.len() != 1 {
        return None;
    }
    let edge = topo.edge(edges[0].edge()).ok()?;
    if edge.start() != edge.end() {
        return None; // not a closed-loop circle
    }
    match edge.curve() {
        remus_topology::edge::EdgeCurve::Circle(c) => Some((c.center(), normal, c.radius())),
        remus_topology::edge::EdgeCurve::NurbsCurve(nc) => {
            let tol = Tolerance::new().linear;
            match remus_geometry::convert::recognize_curve(nc, tol * 100.0) {
                remus_geometry::convert::RecognizedCurve::Circle { center, radius, .. } => {
                    Some((center, normal, radius))
                }
                _ => None,
            }
        }
        _ => None,
    }
}

/// Accumulated mean junction chord lengths give one profile parameter for
/// the complete ring, rather than unrelated per-wall interpolation parameters.
fn smooth_profile_parameters(profiles: &[Vec<Point3>]) -> Result<Vec<f64>, crate::OperationsError> {
    let mut parameters = vec![0.0];
    let mut total = 0.0;
    for pair in profiles.windows(2) {
        let distance: f64 = pair[0]
            .iter()
            .zip(&pair[1])
            .map(|(&a, &b)| (b - a).length())
            .sum();
        if !distance.is_finite() || distance <= Tolerance::new().linear {
            return Err(crate::OperationsError::InvalidInput {
                reason: "smooth loft requires distinct finite adjacent profiles".into(),
            });
        }
        total += distance;
        parameters.push(total);
    }
    if !total.is_finite() {
        return Err(crate::OperationsError::InvalidInput {
            reason: "smooth loft profile distances overflowed".into(),
        });
    }
    for parameter in &mut parameters {
        *parameter /= total;
    }
    Ok(parameters)
}

/// Loft profiles into a solid with smooth NURBS side surfaces.
///
/// Like [`loft`], but produces smooth NURBS surfaces for the side faces
/// instead of piecewise ruled walls. When 3+ profiles are provided,
/// the side surfaces interpolate smoothly through all profiles using
/// tensor-product surface fitting, giving C1+ continuity across sections.
///
/// For 2 profiles, the result is equivalent to the basic [`loft`] (ruled
/// surfaces). For 3+ profiles, the result is a smooth blend. Profiles may have
/// planar or curved surfaces (only the boundary is used); end caps are filled
/// like [`loft`]. Sections are joined as [`loft`] joins them: from the vertex
/// that turns each least, and through every vertex of every one.
///
/// # Errors
///
/// Returns an error if:
/// - Fewer than 2 profiles are provided
/// - A profile has an inner wire (unsupported loft correspondence)
/// - No profile has 3 vertices or more
/// - A section boundary is non-planar with more than 4 edges (unsupported cap)
/// - The constructed solid fails default validation; construction is rolled back
/// - Surface interpolation fails
pub fn loft_smooth(
    topo: &mut Topology,
    profiles: &[FaceId],
) -> Result<SolidId, crate::OperationsError> {
    remus_topology::transaction::run_validated(
        topo,
        |topo| loft_smooth_impl(topo, profiles, Starts::LeastTurn),
        |topo, solid| validate_loft_result(topo, *solid),
    )
}

#[allow(clippy::too_many_lines)]
fn loft_smooth_impl(
    topo: &mut Topology,
    profiles: &[FaceId],
    starts: Starts,
) -> Result<SolidId, crate::OperationsError> {
    if profiles.len() < 2 {
        return Err(crate::OperationsError::InvalidInput {
            reason: "loft requires at least 2 profiles".into(),
        });
    }
    reject_holed_profiles(topo, profiles)?;

    // For 2 profiles, delegate to the basic loft (ruled surfaces are optimal).
    if profiles.len() == 2 {
        return loft_impl(topo, profiles, starts);
    }

    let mut profile_verts: Vec<_> = loft_profile_polygons(topo, profiles)?
        .into_iter()
        .map(canonical_polygon_junctions)
        .collect();

    let n = match_rings(&mut profile_verts, starts)?;
    let num_profiles = profile_verts.len();
    let degree_u = (num_profiles - 1).min(3);
    let parameters = smooth_profile_parameters(&profile_verts)?;
    // One rail per junction, all fitted on the same parameter sequence. Each
    // neighbouring wall copies that same rail's controls, knots and weights.
    let rails = (0..n)
        .map(|index| {
            let points: Vec<Point3> = profile_verts.iter().map(|ring| ring[index]).collect();
            interpolate_with_params(&points, degree_u, &parameters)
                .map_err(crate::OperationsError::Math)
        })
        .collect::<Result<Vec<_>, _>>()?;
    build_rail_loft(topo, &profile_verts, &rails)
}

/// Loft from a point, to a point, or both, through `profiles` between them.
///
/// Like [`loft`], or [`loft_smooth`] with `smooth`. A point is built as a level
/// outline of radius 1e-6 with as many corners as the first profile,
/// counter-clockwise about +z. It has no turn, so its first corner stays with
/// the first corner of the section beside it, and the others follow in the
/// order they are drawn. A section that runs the other way round the line to
/// the point is followed backwards: the corners of a level square drawn
/// clockwise meet those of the point as `[0, 3, 2, 1]`.
///
/// # Errors
///
/// As [`loft`]; every error leaves the topology unchanged.
pub fn loft_to_points(
    topo: &mut Topology,
    profiles: &[FaceId],
    start: Option<Point3>,
    end: Option<Point3>,
    smooth: bool,
) -> Result<SolidId, crate::OperationsError> {
    let starts = Starts::ToPoints {
        first: start.is_some(),
        last: end.is_some(),
    };
    remus_topology::transaction::run_validated(
        topo,
        |topo| {
            let corners = match profiles.first() {
                Some(&face) => crate::polygon::face_polygon(topo, face)?.len().max(3),
                None => 3,
            };
            let mut sections = Vec::with_capacity(profiles.len() + 2);
            if let Some(point) = start {
                sections.push(point_face(topo, point, corners)?);
            }
            sections.extend_from_slice(profiles);
            if let Some(point) = end {
                sections.push(point_face(topo, point, corners)?);
            }
            if smooth {
                loft_smooth_impl(topo, &sections, starts)
            } else {
                loft_impl(topo, &sections, starts)
            }
        },
        |topo, solid| validate_loft_result(topo, *solid),
    )
}

/// The outline that stands for a point.
#[allow(clippy::cast_precision_loss)]
fn point_face(
    topo: &mut Topology,
    point: Point3,
    corners: usize,
) -> Result<FaceId, crate::OperationsError> {
    let ring: Vec<Point3> = (0..corners)
        .map(|i| {
            let angle = 2.0 * std::f64::consts::PI * (i as f64) / (corners as f64);
            point + Vec3::new(1e-6 * angle.cos(), 1e-6 * angle.sin(), 0.0)
        })
        .collect();
    let wire = remus_topology::builder::make_polygon_wire(topo, &ring, 1e-7)?;
    Ok(remus_topology::builder::make_face_from_wire(topo, wire)?)
}

/// Close the walls between consecutive junction rails into a solid.
///
/// `profile_verts` holds each section's corners, counter-clockwise about the
/// stacking direction, and `rails[i]` runs from corner `i` of the first
/// section to corner `i` of the last. Every rail shares one degree, knot
/// vector and weight vector on `[0, 1]`, so the wall between rails `i` and
/// `i + 1` is the exact degree-1 blend of the two, straight across `v`. The
/// ends are capped by the first and last sections' polygons.
fn build_rail_loft(
    topo: &mut Topology,
    profile_verts: &[Vec<Point3>],
    rails: &[remus_math::nurbs::NurbsCurve],
) -> Result<SolidId, crate::OperationsError> {
    let tol = Tolerance::new();
    let n = rails.len();
    let num_profiles = profile_verts.len();
    let endpoint_profiles = [&profile_verts[0], &profile_verts[num_profiles - 1]];
    let ring_verts: Vec<Vec<remus_topology::vertex::VertexId>> = endpoint_profiles
        .iter()
        .map(|verts| {
            verts
                .iter()
                .map(|&p| topo.add_vertex(Vertex::new(p, tol.linear)))
                .collect()
        })
        .collect();

    let ring_edges: Vec<Vec<remus_topology::edge::EdgeId>> = ring_verts
        .iter()
        .map(|ring| {
            (0..n)
                .map(|i| {
                    let next = (i + 1) % n;
                    topo.add_edge(Edge::new(ring[i], ring[next], EdgeCurve::Line))
                })
                .collect()
        })
        .collect();

    let rail_edges: Vec<EdgeId> = rails
        .iter()
        .enumerate()
        .map(|(index, rail)| {
            let mut edge = Edge::new(
                ring_verts[0][index],
                ring_verts[1][index],
                EdgeCurve::NurbsCurve(rail.clone()),
            );
            edge.set_trim(Some(rail.domain()));
            topo.add_edge(edge)
        })
        .collect();

    let mut all_faces = Vec::new();

    // Start cap: reversed first profile.
    {
        let cap_normal = cap_normal_from_verts(&profile_verts[0], true)?;
        all_faces.push(crate::cap::build_cap_face(
            topo,
            &ring_edges[0],
            vec![],
            &profile_verts[0],
            cap_normal,
            true,
        )?);
    }

    // u spans the profile sequence, and v spans a profile edge. The stored
    // surface normal is rail × edge, so reverse both the face and its wire to
    // keep the effective shell traversal opposed to its neighbours.
    for i in 0..n {
        let next_i = (i + 1) % n;
        let left = &rails[i];
        let right = &rails[next_i];
        let control_points = left
            .control_points()
            .iter()
            .zip(right.control_points())
            .map(|(&a, &b)| vec![a, b])
            .collect();
        let weights = left
            .weights()
            .iter()
            .zip(right.weights())
            .map(|(&a, &b)| vec![a, b])
            .collect();
        let surface = NurbsSurface::new(
            left.degree(),
            1,
            left.knots().to_vec(),
            vec![0.0, 0.0, 1.0, 1.0],
            control_points,
            weights,
        )?;
        let side_wire = Wire::new(
            vec![
                OrientedEdge::new(rail_edges[i], true),
                OrientedEdge::new(ring_edges[1][i], true),
                OrientedEdge::new(rail_edges[next_i], false),
                OrientedEdge::new(ring_edges[0][i], false),
            ],
            true,
        )?;
        let side_wire_id = topo.add_wire(side_wire);
        let mut face = Face::new(side_wire_id, vec![], FaceSurface::Nurbs(surface));
        face.set_reversed(true);
        let face_id = topo.add_face(face);
        set_rectangular_pcurves(topo, face_id)?;
        all_faces.push(face_id);
    }

    // End cap: last profile with forward orientation.
    {
        let last = num_profiles - 1;
        let cap_normal = cap_normal_from_verts(&profile_verts[last], false)?;
        all_faces.push(crate::cap::build_cap_face(
            topo,
            &ring_edges[1],
            vec![],
            &profile_verts[last],
            cap_normal,
            false,
        )?);
    }

    let shell = Shell::new(all_faces).map_err(crate::OperationsError::Topology)?;
    let shell_id = topo.add_shell(shell);
    Ok(topo.add_solid(Solid::new(shell_id, vec![])))
}

/// Loft `profiles` with each section's correspondence starting at a chosen
/// vertex.
///
/// `starts[k]` must be a vertex of section `k`'s outer loop: section `k`
/// is re-entered from that vertex (its outer loop rotated, nothing moved),
/// so vertex `starts[k]` connects to vertex `starts[k + 1]` and every edge
/// after it to the matching edge after the other. `smooth` lofts with
/// [`loft_smooth`], otherwise [`loft`].
///
/// # Errors
///
/// [`crate::OperationsError::InvalidInput`] when `starts` does not hold one
/// point per profile or a point is not within the tolerance of a vertex of
/// its section's outer loop; otherwise the chosen loft's errors. Every error
/// leaves the topology unchanged.
pub fn loft_with_connections(
    topo: &mut Topology,
    profiles: &[FaceId],
    starts: &[Point3],
    smooth: bool,
) -> Result<SolidId, crate::OperationsError> {
    if starts.len() != profiles.len() {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!(
                "loft connections need one point per section: {} sections, {} points",
                profiles.len(),
                starts.len()
            ),
        });
    }
    if smooth {
        return Err(crate::OperationsError::InvalidInput {
            reason: "loft connections apply to a ruled loft: a smooth loft through chosen \
                     vertices has no exact construction yet"
                .into(),
        });
    }
    if let Some(bad) = starts
        .iter()
        .position(|p| !p.0.iter().all(|c| c.is_finite()))
    {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!("loft connection point {bad} is not finite"),
        });
    }
    remus_topology::transaction::run_transacted(topo, |topo| {
        let mut entered = Vec::with_capacity(profiles.len());
        for (k, (&face, &start)) in profiles.iter().zip(starts).enumerate() {
            entered.push(enter_profile_at(topo, face, start, k)?);
        }
        // Every section straight-edged: the polygon loft is exact and keeps
        // each section's start.
        let mut all_lines = true;
        for &face in &entered {
            let wire = topo.wire(topo.face(face)?.outer_wire())?;
            for oe in wire.edges() {
                all_lines &= matches!(topo.edge(oe.edge())?.curve(), EdgeCurve::Line);
            }
        }
        if all_lines {
            let solid = loft_impl(topo, &entered, Starts::AsGiven)?;
            validate_loft_result(topo, solid)?;
            return Ok(solid);
        }
        // Curved sections must take the curve-preserving loft from the chosen
        // vertices, or nothing: the polygon fallback would chord their arcs.
        let refuse = |section: usize, why: &str| crate::OperationsError::InvalidInput {
            reason: format!(
                "loft connections on curved sections need matching edges from the connection \
                 vertices; section {section} {why}"
            ),
        };
        for (k, &face) in entered.iter().enumerate() {
            let Some(edges) = profile_oriented_edges(topo, face)? else {
                return Err(refuse(k, "is not a planar profile of three or more edges"));
            };
            let first = edges.first().ok_or_else(|| refuse(k, "has no edges"))?;
            if (first.start - starts[k]).length() > 10.0 * Tolerance::new().linear.max(1e-9) {
                return Err(refuse(
                    k,
                    "starts inside a corner arc split in pieces, which the loft rejoins",
                ));
            }
        }
        let Some(solid) = try_loft_matching_curved_profiles(topo, &entered, Starts::AsGiven)?
        else {
            return Err(refuse(
                0,
                "and the others do not have the same edges, in the same order, from them",
            ));
        };
        validate_loft_result(topo, solid)?;
        Ok(solid)
    })
}

/// A copy of `face` whose outer loop starts at its vertex at `start`.
fn enter_profile_at(
    topo: &mut Topology,
    face_id: FaceId,
    start: Point3,
    section: usize,
) -> Result<FaceId, crate::OperationsError> {
    let face = topo.face(face_id)?.clone();
    let edges = topo.wire(face.outer_wire())?.edges().to_vec();
    if edges.len() < 2 {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!(
                "loft section {section} is one closed curve: it has no corner to connect at"
            ),
        });
    }
    let mut best: Option<(usize, f64, f64)> = None;
    for (i, oe) in edges.iter().enumerate() {
        let edge = topo.edge(oe.edge())?;
        let vertex = topo.vertex(if oe.is_forward() {
            edge.start()
        } else {
            edge.end()
        })?;
        let distance = (vertex.point() - start).length();
        let tolerance = 10.0 * vertex.tolerance().max(Tolerance::new().linear);
        if best.is_none_or(|(_, d, _)| distance < d) {
            best = Some((i, distance, tolerance));
        }
    }
    let Some((first, distance, tolerance)) = best else {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!("loft section {section} has no boundary"),
        });
    };
    if distance > tolerance {
        return Err(crate::OperationsError::InvalidInput {
            reason: format!(
                "loft connection point ({:.6}, {:.6}, {:.6}) is not a vertex of section \
                 {section}: its nearest vertex is {distance:.6} away",
                start.x(),
                start.y(),
                start.z()
            ),
        });
    }
    if first == 0 {
        return Ok(face_id);
    }
    let mut rotated = edges[first..].to_vec();
    rotated.extend_from_slice(&edges[..first]);
    let wire = topo.add_wire(Wire::new(rotated, true)?);
    let mut entered = Face::new(wire, face.inner_wires().to_vec(), face.surface().clone());
    entered.set_reversed(face.is_reversed());
    Ok(topo.add_face(entered))
}

#[cfg(not(target_arch = "wasm32"))]
mod through;
#[cfg(not(target_arch = "wasm32"))]
pub use through::loft_through;

mod guide;
pub use guide::loft_with_guide;

mod starts;

#[cfg(test)]
mod tests;

#[cfg(test)]
mod connection_tests;

#[cfg(test)]
mod rounded_l_loft_tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]
    use super::*;
    use remus_math::curves::Circle3D;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::{Face, FaceId, FaceSurface};
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    fn rounded_l_face(topo: &mut Topology, inset: f64, r: f64, z: f64) -> FaceId {
        let i = inset;
        let vs = [
            (i, i, false),
            (126.0 - i, i, false),
            (126.0 - i, 42.0 - i, false),
            (42.0 - i, 42.0 - i, true),
            (42.0 - i, 126.0 - i, false),
            (i, 126.0 - i, false),
        ];
        let n = vs.len();
        let mut t_in = Vec::new();
        let mut t_out = Vec::new();
        let mut centers = Vec::new();
        let axis_sign = |value: f64| {
            if value > 0.0 {
                1.0
            } else if value < 0.0 {
                -1.0
            } else {
                0.0
            }
        };
        for k in 0..n {
            let (px, py, _) = vs[(k + n - 1) % n];
            let (vx, vy, concave) = vs[k];
            let (nx, ny, _) = vs[(k + 1) % n];
            let din = (axis_sign(vx - px), axis_sign(vy - py));
            let dout = (axis_sign(nx - vx), axis_sign(ny - vy));
            let ti = (vx - din.0 * r, vy - din.1 * r);
            let to = (vx + dout.0 * r, vy + dout.1 * r);
            let c = if concave {
                (
                    vx + dout.0.abs() * r + if din.0 == 0.0 { 0.0 } else { -din.0 * r },
                    vy + if din.1 == 0.0 { 0.0 } else { -din.1 * r } + dout.1.abs() * r,
                )
            } else {
                (ti.0 + (to.0 - vx), ti.1 + (to.1 - vy))
            };
            t_in.push(ti);
            t_out.push(to);
            centers.push(c);
        }
        let mut oes = Vec::new();
        let vid_at = |topo: &mut Topology, p: (f64, f64)| {
            topo.add_vertex(Vertex::new(Point3::new(p.0, p.1, z), 1e-7))
        };
        let mut prev_out = vid_at(topo, t_out[n - 1]);
        for k in 0..n {
            let in_vid = vid_at(topo, t_in[k]);
            let line = topo.add_edge(Edge::new(prev_out, in_vid, EdgeCurve::Line));
            oes.push(OrientedEdge::new(line, true));
            let out_vid = vid_at(topo, t_out[k]);
            let c = Circle3D::new(
                Point3::new(centers[k].0, centers[k].1, z),
                Vec3::new(0.0, 0.0, 1.0),
                r,
            )
            .unwrap();
            if vs[k].2 {
                let arc = topo.add_edge(Edge::new(out_vid, in_vid, EdgeCurve::Circle(c)));
                oes.push(OrientedEdge::new(arc, false));
            } else {
                let arc = topo.add_edge(Edge::new(in_vid, out_vid, EdgeCurve::Circle(c)));
                oes.push(OrientedEdge::new(arc, true));
            }
            prev_out = out_vid;
        }
        let wire = topo.add_wire(Wire::new(oes, true).unwrap());
        topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: z,
            },
        ))
    }

    /// A multi-section rounded-L loft (the gridfinity custom-shape lip
    /// frustum) must stay curve-preserving. The concave corner's arc centres
    /// drift with the inset, so its bands are ruled NURBS — and the two
    /// semicircle-span conversions used to segment differently on float
    /// jitter at the pi/2-multiple ceil boundary, failing the pairing and
    /// faceting the whole lip (the 22-scenario custom-shape export family).
    #[test]
    fn rounded_l_multi_section_loft_stays_curve_preserving() {
        let mut topo = Topology::new();
        let f0 = rounded_l_face(&mut topo, 2.15, 3.75 - 2.15, 0.0);
        let f1 = rounded_l_face(&mut topo, 1.6, 3.75 - 1.6, 0.7);
        let f2 = rounded_l_face(&mut topo, 1.0, 3.75 - 1.0, 4.4);
        let solid = loft(&mut topo, &[f0, f1, f2]).unwrap();
        let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
        let curved = faces
            .iter()
            .filter(|&&f| topo.face(f).unwrap().surface().type_tag() != "plane")
            .count();
        assert_eq!(
            curved,
            12,
            "6 corners x 2 bands must stay curved, got {curved} of {}",
            faces.len()
        );
    }
}
