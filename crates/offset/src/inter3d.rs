// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! 3D intersection of adjacent offset faces.

use remus_math::analytic_intersection::{
    AnalyticSurface, intersect_analytic_analytic, intersect_plane_analytic,
};
use remus_math::curves::Ellipse3D;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use crate::data::{FaceIntersection, OffsetData};
use crate::error::OffsetError;

type ExactEllipse = (Ellipse3D, (f64, f64));
type SurfaceSection = (Vec<Point3>, Option<ExactEllipse>);

/// Intersect pairs of adjacent offset faces in 3D to find new edge curves.
///
/// For each manifold edge shared by two offset faces, compute the 3D
/// intersection curve of their offset surfaces and store sampled points
/// in [`OffsetData::intersections`].
///
/// # Errors
///
/// Returns [`OffsetError::IntersectionFailed`] if a face pair cannot be intersected.
#[allow(clippy::too_many_lines)]
pub fn intersect_faces_3d(
    topo: &Topology,
    solid: SolidId,
    data: &mut OffsetData,
) -> Result<(), OffsetError> {
    let edge_face_map = remus_topology::explorer::edge_to_face_map(topo, solid)?;

    for (&edge_idx, face_ids) in &edge_face_map {
        // Only process manifold edges (shared by exactly 2 faces).
        if face_ids.len() != 2 {
            continue;
        }

        let face_a = face_ids[0];
        let face_b = face_ids[1];

        // Skip seam edges (same face on both sides). These are
        // reconstructed by the loops phase from circle edge vertices.
        if face_a == face_b {
            continue;
        }

        let (Some(off_a), Some(off_b)) = (
            data.offset_faces.get(&face_a),
            data.offset_faces.get(&face_b),
        ) else {
            continue;
        };

        // For edges between excluded and non-excluded faces, record the
        // boundary edge for the non-excluded face's wire builder.
        let a_excluded = data.excluded_faces.contains(&face_a);
        let b_excluded = data.excluded_faces.contains(&face_b);
        if a_excluded || b_excluded {
            if a_excluded && !b_excluded {
                let edge_id =
                    topo.edge_id_from_index(edge_idx)
                        .ok_or_else(|| OffsetError::InvalidInput {
                            reason: format!("edge index {edge_idx} not found"),
                        })?;
                data.boundary_edges.entry(face_b).or_default().push(edge_id);
            } else if b_excluded && !a_excluded {
                let edge_id =
                    topo.edge_id_from_index(edge_idx)
                        .ok_or_else(|| OffsetError::InvalidInput {
                            reason: format!("edge index {edge_idx} not found"),
                        })?;
                data.boundary_edges.entry(face_a).or_default().push(edge_id);
            }
            continue;
        }

        let edge_id =
            topo.edge_id_from_index(edge_idx)
                .ok_or_else(|| OffsetError::InvalidInput {
                    reason: format!("edge index {edge_idx} not found in arena"),
                })?;

        let surf_a = &off_a.surface;
        let surf_b = &off_b.surface;

        let (curve_points, exact_ellipse) = intersect_surface_pair(
            topo,
            edge_id,
            face_a,
            face_b,
            surf_a,
            surf_b,
            data.options.tolerance,
            data.distance,
        )?;

        data.intersections.push(FaceIntersection {
            original_edge: edge_id,
            face_a,
            face_b,
            curve_points,
            exact_ellipse,
            new_edges: Vec::new(),
        });
    }

    Ok(())
}

/// Grid resolution for analytic-analytic intersection marching.
const ANALYTIC_GRID_RES: usize = 32;

/// Roundoff band for a conical cap normal parallel to its axis. Cylindrical
/// caps use the quadratic carrier-distance bound directly.
const CAP_PERPENDICULAR_SLACK: f64 = 8.0 * f64::EPSILON;

/// Samples on a cap circle section, including the duplicate seam point that
/// closes the chain (`n + 1` points over one turn).
const N_CAP_CIRCLE_SAMPLES: usize = 64;
/// Absolute axial parameter window in the legacy plane/conic sampler.
const LEGACY_AXIAL_WINDOW: f64 = 100.0;

/// Dispatch intersection based on surface types.
#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
fn intersect_surface_pair(
    topo: &Topology,
    edge_id: remus_topology::edge::EdgeId,
    face_a: FaceId,
    face_b: FaceId,
    surf_a: &FaceSurface,
    surf_b: &FaceSurface,
    tol: remus_math::tolerance::Tolerance,
    offset_distance: f64,
) -> Result<SurfaceSection, OffsetError> {
    // Same-domain surfaces (e.g., sphere hemispheres with same center/radius):
    // project the specific edge's endpoints onto the offset surface.
    if surfaces_same_domain(surf_a, surf_b, tol) {
        return project_edge_onto_surface(topo, edge_id, surf_a).map(|points| (points, None));
    }

    // Plane-Plane: exact line intersection.
    if let (FaceSurface::Plane { normal: n1, d: d1 }, FaceSurface::Plane { normal: n2, d: d2 }) =
        (surf_a, surf_b)
    {
        return intersect_plane_plane(topo, face_a, face_b, *n1, *d1, *n2, *d2, offset_distance)
            .map(|points| (points, None));
    }

    // Plane-Analytic or Analytic-Plane.
    if let Some(pts) = try_plane_analytic(face_a, face_b, surf_a, surf_b, tol)? {
        return Ok(pts);
    }
    if let Some(pts) = try_plane_analytic(face_b, face_a, surf_b, surf_a, tol)? {
        return Ok(pts);
    }

    // Analytic-Analytic.
    if let (Some(a), Some(b)) = (to_analytic(surf_a), to_analytic(surf_b)) {
        let curves = intersect_analytic_analytic(a, b, ANALYTIC_GRID_RES).map_err(|e| {
            OffsetError::IntersectionFailed {
                face_a,
                face_b,
                reason: format!("analytic-analytic intersection: {e}"),
            }
        })?;
        return Ok((extract_points(&curves), None));
    }

    // NURBS fallback not yet implemented.
    Err(OffsetError::IntersectionFailed {
        face_a,
        face_b,
        reason: "NURBS surface intersection not yet implemented".to_string(),
    })
}

/// Try Plane-Analytic intersection. Returns Some if surf_a is a Plane
/// and surf_b is an analytic (non-plane, non-NURBS) surface.
fn try_plane_analytic(
    face_a: FaceId,
    face_b: FaceId,
    surf_a: &FaceSurface,
    surf_b: &FaceSurface,
    tol: Tolerance,
) -> Result<Option<SurfaceSection>, OffsetError> {
    let FaceSurface::Plane { normal, d } = surf_a else {
        return Ok(None);
    };
    let Some(analytic) = to_analytic(surf_b) else {
        return Ok(None);
    };
    if let Some(points) = try_perpendicular_cap_circle(*normal, *d, analytic, tol) {
        return Ok(Some((points, None)));
    }
    let curves = intersect_plane_analytic(analytic, *normal, *d).map_err(|e| {
        OffsetError::IntersectionFailed {
            face_a,
            face_b,
            reason: format!("plane-analytic intersection: {e}"),
        }
    })?;
    let points = extract_points(&curves);
    if points.is_empty()
        && section_beyond_sampling_window(analytic, *normal, *d)
        && let AnalyticSurface::Cylinder(cyl) = analytic
        && let Some(section) = sample_oblique_cylinder_section(cyl, *normal, *d, tol)
    {
        return Ok(Some((section.0, Some(section.1))));
    }
    if points.is_empty() && section_beyond_sampling_window(analytic, *normal, *d) {
        return Err(OffsetError::IntersectionFailed {
            face_a,
            face_b,
            reason: "plane-cylinder/cone section is outside the supported sampling window"
                .to_string(),
        });
    }
    Ok(Some((points, None)))
}

/// Sample a complete oblique cylinder section when the legacy sampler's
/// absolute axial window dropped every point. Each point lies on the exact
/// cylinder carrier and satisfies the plane equation; only the polyline
/// discretization is approximate. Near-axis-parallel planes stay with the
/// legacy empty/refusal path because their axial parameter is ill-conditioned.
#[allow(clippy::cast_precision_loss)]
fn sample_oblique_cylinder_section(
    cyl: &remus_math::surfaces::CylindricalSurface,
    normal: Vec3,
    d: f64,
    tol: Tolerance,
) -> Option<(Vec<Point3>, ExactEllipse)> {
    let axial_dot = normal.dot(cyl.axis());
    if !axial_dot.is_finite() || axial_dot.abs() < 1e-6 {
        return None;
    }
    let mut points = Vec::with_capacity(N_CAP_CIRCLE_SAMPLES + 1);
    for i in 0..=N_CAP_CIRCLE_SAMPLES {
        let u = std::f64::consts::TAU * (i as f64) / (N_CAP_CIRCLE_SAMPLES as f64);
        let base = cyl.evaluate(u, 0.0);
        let v = (d - dot_point_normal(normal, base)) / axial_dot;
        if !v.is_finite() {
            return None;
        }
        let point = cyl.evaluate(u, v);
        if !point.x().is_finite() || !point.y().is_finite() || !point.z().is_finite() {
            return None;
        }
        points.push(point);
    }
    let n = normal.normalize().ok()?;
    let d_unit = d / normal.length();
    let axial_unit = n.dot(cyl.axis());
    let center =
        cyl.origin() + cyl.axis() * ((d_unit - dot_point_normal(n, cyl.origin())) / axial_unit);
    let major_dir = (cyl.axis() - n * axial_unit).normalize().ok()?;
    let ellipse = Ellipse3D::new_with_ref(
        center,
        n,
        cyl.radius() / axial_unit.abs(),
        cyl.radius(),
        major_dir,
    )
    .ok()?;
    let start = ellipse.project(points[0]);
    let next = ellipse.project(points[1]);
    let forward = (next - start).rem_euclid(std::f64::consts::TAU) < std::f64::consts::PI;
    let span = if forward {
        std::f64::consts::TAU
    } else {
        -std::f64::consts::TAU
    };
    let limit = tol.linear.max(tol.relative * cyl.radius());
    if !start.is_finite()
        || points.iter().enumerate().any(|(i, point)| {
            let parameter = span.mul_add(i as f64 / N_CAP_CIRCLE_SAMPLES as f64, start);
            (ellipse.evaluate(parameter) - *point).length() > limit
        })
    {
        return None;
    }
    Some((points, (ellipse, (start, start + span))))
}

/// Distinguish a missed large section from an empty side-plane contact.
/// The legacy sampler permits empty intersections with axis-parallel planes;
/// only a section whose every sampled axial parameter exceeds its fixed
/// window can be refused as out of range here.
#[allow(clippy::cast_precision_loss)]
fn section_beyond_sampling_window(analytic: AnalyticSurface<'_>, normal: Vec3, d: f64) -> bool {
    match analytic {
        AnalyticSurface::Cylinder(cyl) => {
            let axial_dot = normal.dot(cyl.axis());
            if axial_dot.abs() < 1e-12 {
                return false;
            }
            (0..=N_CAP_CIRCLE_SAMPLES).all(|i| {
                let u = std::f64::consts::TAU * (i as f64) / (N_CAP_CIRCLE_SAMPLES as f64);
                let base = cyl.evaluate(u, 0.0);
                let v = (d - dot_point_normal(normal, base)) / axial_dot;
                v.is_finite() && v.abs() > LEGACY_AXIAL_WINDOW
            })
        }
        AnalyticSurface::Cone(cone) => {
            let apex = cone.apex();
            let numerator = d - dot_point_normal(normal, apex);
            let mut sampled = 0;
            for i in 0..N_CAP_CIRCLE_SAMPLES {
                let u = std::f64::consts::TAU * (i as f64) / (N_CAP_CIRCLE_SAMPLES as f64);
                let axial_dot = normal.dot(cone.evaluate(u, 1.0) - apex);
                if axial_dot.abs() < 1e-12 {
                    continue;
                }
                let v = numerator / axial_dot;
                if !v.is_finite() || v.abs() <= LEGACY_AXIAL_WINDOW {
                    return false;
                }
                sampled += 1;
            }
            sampled >= 2
        }
        AnalyticSurface::Sphere(_) | AnalyticSurface::Torus(_) | AnalyticSurface::Plane { .. } => {
            false
        }
    }
}

/// Sample the circle section of a cap plane perpendicular to a cylinder or
/// cone wall directly from the offset carriers, when the pair qualifies.
///
/// The sampled legacy entry point (`intersect_plane_analytic`) solves each
/// wall generatrix for its axial parameter and keeps only `|v| <= 100.0` —
/// an absolute window in model units. The offset cap of a larger body sits
/// past that window (cylinder cap at axial `v = h + d = 2.2r`, cone cap at
/// slant `|v| ≈ 2.7r`), so every sample is dropped and the faces reach loop
/// reconstruction with no edges (B55). The closed form here — axis/plane
/// intersection for the center, carrier radius at that station — carries
/// only scale-relative roundoff: 65 uniform points with a duplicate seam
/// sample, the same chain convention the legacy sampler emits.
///
/// Returns `None` when the pair is not a perpendicular cap section (oblique
/// or axis-parallel planes, the cone's degenerate or unreached nappe, or a
/// non-finite construction) so the caller tries the legacy sampled path.
/// If that path returns no cylinder/cone section, the caller refuses before
/// an empty curve reaches loop reconstruction.
fn try_perpendicular_cap_circle(
    normal: Vec3,
    d: f64,
    analytic: AnalyticSurface<'_>,
    tol: Tolerance,
) -> Option<Vec<Point3>> {
    // Work with a unit plane equation so the sampling frame is orthonormal.
    // Unit normals pass through bit-identical (`x / 1.0 == x`); anything
    // else takes the legacy path's own normalization.
    let len = normal.length();
    if !len.is_finite() || len <= 0.0 {
        return None;
    }
    let normal = normal * (1.0 / len);
    let d = d / len;
    let (center, radius, radial_reference) = match analytic {
        AnalyticSurface::Cylinder(cyl) => {
            let axis = cyl.axis();
            if !cap_circle_is_exact_enough(normal, axis, cyl.radius(), 0.0, tol) {
                return None;
            }
            let station = (d - dot_point_normal(normal, cyl.origin())) / normal.dot(axis);
            if !station.is_finite() {
                return None;
            }
            let center = Point3::new(
                cyl.origin().x() + station * axis.x(),
                cyl.origin().y() + station * axis.y(),
                cyl.origin().z() + station * axis.z(),
            );
            (center, cyl.radius(), cyl.x_axis())
        }
        AnalyticSurface::Cone(cone) => {
            let axis = cone.axis();
            // Signed axial distance from the apex to the plane. The wall is
            // a single nappe: a non-positive station is the degenerate apex
            // section or a plane wholly outside it.
            let station = (d - dot_point_normal(normal, cone.apex())) / normal.dot(axis);
            if !station.is_finite() || station <= 0.0 {
                return None;
            }
            let (sin_a, cos_a) = cone.half_angle().sin_cos();
            let radius = station * cos_a / sin_a;
            if !radius.is_finite()
                || radius <= 0.0
                || !cap_circle_is_exact_enough(normal, axis, radius, cos_a / sin_a, tol)
            {
                return None;
            }
            let center = Point3::new(
                cone.apex().x() + station * axis.x(),
                cone.apex().y() + station * axis.y(),
                cone.apex().z() + station * axis.z(),
            );
            (center, radius, cone.x_axis())
        }
        AnalyticSurface::Sphere(_) | AnalyticSurface::Torus(_) => return None,
        AnalyticSurface::Plane { .. } => return None,
    };
    sample_cap_circle(normal, center, radius, radial_reference)
}

/// A tilted plane cuts a cylinder in an ellipse, and a cone in a
/// non-circular section. Bound the carrier mismatch in model units before
/// using the circle shortcut. Cylindrical radial error is quadratic in the
/// angle; a cone's changing radius adds a first-order term.
fn cap_circle_is_exact_enough(
    normal: Vec3,
    axis: Vec3,
    radius: f64,
    radial_slope: f64,
    tol: Tolerance,
) -> bool {
    let dot = normal.dot(axis).abs();
    let angular_error = normal.cross(axis).length();
    let carrier_error = if radial_slope.abs() <= f64::EPSILON {
        radius * angular_error * angular_error / (dot * (1.0 + dot))
    } else {
        radius * angular_error * (1.0 + radial_slope.abs())
    };
    dot.is_finite()
        && angular_error.is_finite()
        && radius.is_finite()
        && radial_slope.is_finite()
        && (radial_slope.abs() <= f64::EPSILON || dot >= 1.0 - CAP_PERPENDICULAR_SLACK)
        && carrier_error <= tol.linear.max(radius * tol.relative) * 0.25
}

/// Anchor both cap seams to the carrier's radial reference, independent of
/// opposing plane normals, while keeping every sample on its cap plane.
fn sample_cap_circle(
    normal: Vec3,
    center: Point3,
    radius: f64,
    radial_reference: Vec3,
) -> Option<Vec<Point3>> {
    let unit = (radial_reference - normal * radial_reference.dot(normal))
        .normalize()
        .ok()?;
    let side = normal.cross(unit);
    Some(
        (0..=N_CAP_CIRCLE_SAMPLES)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let theta = std::f64::consts::TAU * (i as f64) / (N_CAP_CIRCLE_SAMPLES as f64);
                let (sin_t, cos_t) = theta.sin_cos();
                Point3::new(
                    center.x() + radius * (cos_t * unit.x() + sin_t * side.x()),
                    center.y() + radius * (cos_t * unit.y() + sin_t * side.y()),
                    center.z() + radius * (cos_t * unit.z() + sin_t * side.z()),
                )
            })
            .collect(),
    )
}

/// Dot product of a plane normal with a position vector.
fn dot_point_normal(normal: Vec3, point: Point3) -> f64 {
    normal.x() * point.x() + normal.y() * point.y() + normal.z() * point.z()
}

/// Convert a `FaceSurface` to an `AnalyticSurface` if applicable.
fn to_analytic(surf: &FaceSurface) -> Option<AnalyticSurface<'_>> {
    match surf {
        FaceSurface::Cylinder(c) => Some(AnalyticSurface::Cylinder(c)),
        FaceSurface::Cone(c) => Some(AnalyticSurface::Cone(c)),
        FaceSurface::Sphere(s) => Some(AnalyticSurface::Sphere(s)),
        FaceSurface::Torus(t) => Some(AnalyticSurface::Torus(t)),
        _ => None,
    }
}

/// Extract 3D points from intersection curve results.
fn extract_points(curves: &[remus_math::nurbs::intersection::IntersectionCurve]) -> Vec<Point3> {
    curves
        .iter()
        .flat_map(|c| c.points.iter().map(|p| p.point))
        .collect()
}

/// Intersect two planes and return exact endpoints of the intersection line
/// within the bounding region of the two faces.
///
/// Given planes `n1 · x = d1` and `n2 · x = d2`, the intersection line
/// direction is `dir = n1 × n2`. A point on the line is found by solving the
/// 2-equation system with one coordinate fixed to 0 (choosing the axis where
/// `dir` has the largest component for numerical stability).
///
/// For planar faces the intersection is an exact line, so we compute exact
/// endpoints from the face vertex projections with an offset-distance margin
/// (the offset shifts geometry by exactly this amount). This avoids the
/// imprecise percentage-based margin used for non-planar surfaces.
#[allow(clippy::similar_names, clippy::too_many_arguments)]
fn intersect_plane_plane(
    topo: &Topology,
    face_a: FaceId,
    face_b: FaceId,
    n1: Vec3,
    d1: f64,
    n2: Vec3,
    d2: f64,
    offset_distance: f64,
) -> Result<Vec<Point3>, OffsetError> {
    let dir = n1.cross(n2);
    let dir_len = dir.length();

    // Parallel or near-parallel planes — no intersection.
    if dir_len < 1e-10 {
        return Ok(Vec::new());
    }

    let dir_norm = Vec3::new(dir.x() / dir_len, dir.y() / dir_len, dir.z() / dir_len);

    // Find a point on the intersection line by setting the coordinate
    // corresponding to the largest component of `dir` to zero and solving
    // the remaining 2×2 system.
    let origin = find_point_on_line(n1, d1, n2, d2, &dir);

    // Compute exact endpoints by projecting face vertices onto the line.
    // For planar intersections the downstream wire builder clips edges at
    // exact line-line intersection corners, so the endpoints just need to
    // cover the full offset extent.  We use the offset-plane distance as
    // margin — this is the exact geometric shift applied to each face.
    let (t_min, t_max) =
        face_vertex_range_exact(topo, face_a, face_b, &origin, &dir_norm, offset_distance)?;

    // Two endpoints are sufficient for a line — no sampling needed.
    let p_start = Point3::new(
        origin.x() + t_min * dir_norm.x(),
        origin.y() + t_min * dir_norm.y(),
        origin.z() + t_min * dir_norm.z(),
    );
    let p_end = Point3::new(
        origin.x() + t_max * dir_norm.x(),
        origin.y() + t_max * dir_norm.y(),
        origin.z() + t_max * dir_norm.z(),
    );

    Ok(vec![p_start, p_end])
}

/// Find a point on the intersection of two planes by solving a 2×2 system.
///
/// We set the coordinate where `dir = n1 × n2` is largest to zero and solve
/// the remaining two equations.
fn find_point_on_line(n1: Vec3, d1: f64, n2: Vec3, d2: f64, dir: &Vec3) -> Point3 {
    let ax = dir.x().abs();
    let ay = dir.y().abs();
    let az = dir.z().abs();

    // Choose the axis with the largest |dir| component — set it to 0,
    // solve for the other two.
    if az >= ax && az >= ay {
        let det = n1.x() * n2.y() - n1.y() * n2.x();
        let x = (d1 * n2.y() - d2 * n1.y()) / det;
        let y = (n1.x() * d2 - n2.x() * d1) / det;
        Point3::new(x, y, 0.0)
    } else if ay >= ax {
        let det = n1.x() * n2.z() - n1.z() * n2.x();
        let x = (d1 * n2.z() - d2 * n1.z()) / det;
        let z = (n1.x() * d2 - n2.x() * d1) / det;
        Point3::new(x, 0.0, z)
    } else {
        let det = n1.y() * n2.z() - n1.z() * n2.y();
        let y = (d1 * n2.z() - d2 * n1.z()) / det;
        let z = (n1.y() * d2 - n2.y() * d1) / det;
        Point3::new(0.0, y, z)
    }
}

/// Compute the exact parameter range along a plane-plane intersection line.
///
/// Projects all vertices of both faces onto the line to get the base range,
/// then extends each end by `|offset_distance|`.  The offset shifts each
/// face plane by exactly `offset_distance` along its normal, so the
/// offset-solid corner at each edge endpoint moves by at most
/// `|offset_distance|` along the intersection line direction.  This gives
/// an exact geometric margin — no percentage-based approximation needed.
fn face_vertex_range_exact(
    topo: &Topology,
    face_a: FaceId,
    face_b: FaceId,
    origin: &Point3,
    dir: &Vec3,
    offset_distance: f64,
) -> Result<(f64, f64), OffsetError> {
    let mut t_min = f64::INFINITY;
    let mut t_max = f64::NEG_INFINITY;

    for &face_id in &[face_a, face_b] {
        let face = topo.face(face_id)?;
        let wire = topo.wire(face.outer_wire())?;
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge())?;
            let p = topo.vertex(edge.start())?.point();
            let t = project_onto_line(origin, dir, &p);
            if t < t_min {
                t_min = t;
            }
            if t > t_max {
                t_max = t;
            }
        }
    }

    // Each face is offset by `offset_distance` along its normal.  The
    // bounding plane at each edge endpoint (a third face not involved in
    // this intersection) shifts the corner by at most `|offset_distance|`
    // along the intersection line.  Use this as the exact margin.
    let margin = offset_distance.abs();
    Ok((t_min - margin, t_max + margin))
}

/// Project a point onto a line defined by `origin + t * dir`, returning `t`.
fn project_onto_line(origin: &Point3, dir: &Vec3, point: &Point3) -> f64 {
    let dx = point.x() - origin.x();
    let dy = point.y() - origin.y();
    let dz = point.z() - origin.z();
    dx * dir.x() + dy * dir.y() + dz * dir.z()
}

/// Check if two surfaces represent the same geometric domain.
pub fn surfaces_same_domain(
    a: &FaceSurface,
    b: &FaceSurface,
    tol: remus_math::tolerance::Tolerance,
) -> bool {
    match (a, b) {
        (FaceSurface::Plane { normal: na, d: da }, FaceSurface::Plane { normal: nb, d: db }) => {
            let dot = na.dot(*nb);
            if dot > 1.0 - tol.angular {
                (da - db).abs() < tol.linear
            } else if dot < -1.0 + tol.angular {
                (da + db).abs() < tol.linear
            } else {
                false
            }
        }
        (FaceSurface::Cylinder(ca), FaceSurface::Cylinder(cb)) => {
            (ca.radius() - cb.radius()).abs() < tol.linear
                && ca.axis().dot(cb.axis()).abs() > 1.0 - tol.angular
                && (ca.origin() - cb.origin()).length() < tol.linear
        }
        (FaceSurface::Sphere(sa), FaceSurface::Sphere(sb)) => {
            (sa.radius() - sb.radius()).abs() < tol.linear
                && (sa.center() - sb.center()).length() < tol.linear
        }
        _ => false,
    }
}

/// Project a specific edge's endpoints onto the offset surface.
fn project_edge_onto_surface(
    topo: &Topology,
    edge_id: remus_topology::edge::EdgeId,
    surface: &FaceSurface,
) -> Result<Vec<Point3>, OffsetError> {
    let edge = topo.edge(edge_id)?;
    let p0 = topo.vertex(edge.start())?.point();
    let p1 = topo.vertex(edge.end())?.point();
    let proj0 = project_point_onto_surface(p0, surface);
    let proj1 = project_point_onto_surface(p1, surface);
    Ok(vec![proj0, proj1])
}

/// Project a point onto a surface (radially for sphere/cylinder, normally for plane).
fn project_point_onto_surface(p: Point3, surface: &FaceSurface) -> Point3 {
    match surface {
        FaceSurface::Sphere(sph) => {
            let c = sph.center();
            let dx = p.x() - c.x();
            let dy = p.y() - c.y();
            let dz = p.z() - c.z();
            let dist = (dx.mul_add(dx, dy.mul_add(dy, dz * dz))).sqrt();
            if dist < 1e-15 {
                return p;
            }
            let scale = sph.radius() / dist;
            Point3::new(c.x() + dx * scale, c.y() + dy * scale, c.z() + dz * scale)
        }
        FaceSurface::Cylinder(cyl) => {
            let o = cyl.origin();
            let ax = cyl.axis();
            let dp = Vec3::new(p.x() - o.x(), p.y() - o.y(), p.z() - o.z());
            let along = dp.dot(ax);
            let radial = Vec3::new(
                dp.x() - along * ax.x(),
                dp.y() - along * ax.y(),
                dp.z() - along * ax.z(),
            );
            let rad_len = radial.length();
            if rad_len < 1e-15 {
                return p;
            }
            let scale = cyl.radius() / rad_len;
            Point3::new(
                o.x() + along * ax.x() + scale * radial.x(),
                o.y() + along * ax.y() + scale * radial.y(),
                o.z() + along * ax.z() + scale * radial.z(),
            )
        }
        FaceSurface::Plane { normal, d } => {
            let n_dot_p = normal.x() * p.x() + normal.y() * p.y() + normal.z() * p.z();
            let dist = d - n_dot_p;
            Point3::new(
                p.x() + dist * normal.x(),
                p.y() + dist * normal.y(),
                p.z() + dist * normal.z(),
            )
        }
        _ => p,
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]
    use super::*;
    use crate::data::{OffsetData, OffsetOptions};
    use remus_topology::Topology;

    fn run_phases_1_2_3(topo: &Topology, solid: SolidId, distance: f64) -> OffsetData {
        let mut data = OffsetData::new(distance, OffsetOptions::default(), vec![]);
        crate::analyse::analyse_edges(topo, solid, &mut data).unwrap();
        crate::offset::build_offset_faces(topo, solid, &mut data).unwrap();
        intersect_faces_3d(topo, solid, &mut data).unwrap();
        data
    }

    #[test]
    fn opposite_cap_normals_share_carrier_azimuth_for_lateral_seam() {
        let axis = Vec3::new(0.0, 0.0, 1.0);
        let opposite = Vec3::new(0.0, 0.0, -1.0);
        let origin = Point3::new(0.0, 0.0, 0.0);
        let cylinder = remus_math::surfaces::CylindricalSurface::new(origin, axis, 2.0).unwrap();
        let cone =
            remus_math::surfaces::ConicalSurface::new(origin, axis, std::f64::consts::FRAC_PI_4)
                .unwrap();

        for (surface, lower_z, upper_z) in [
            (AnalyticSurface::Cylinder(&cylinder), 0.0, 4.0),
            (AnalyticSurface::Cone(&cone), 2.0, 4.0),
        ] {
            let lower = try_perpendicular_cap_circle(opposite, -lower_z, surface, Tolerance::new())
                .unwrap();
            let upper =
                try_perpendicular_cap_circle(axis, upper_z, surface, Tolerance::new()).unwrap();
            let start_lower = lower[0];
            let start_upper = upper[0];
            assert!((start_lower.z() - lower_z).abs() < 1e-12);
            assert!((start_upper.z() - upper_z).abs() < 1e-12);

            for fraction in [0.0, 0.25, 0.5, 0.75, 1.0] {
                let x = start_lower.x() + fraction * (start_upper.x() - start_lower.x());
                let y = start_lower.y() + fraction * (start_upper.y() - start_lower.y());
                let z = lower_z + fraction * (upper_z - lower_z);
                let expected_radius = if matches!(surface, AnalyticSurface::Cylinder(_)) {
                    2.0
                } else {
                    z
                };
                assert!(
                    ((x * x + y * y).sqrt() - expected_radius).abs() < 1e-12,
                    "lateral seam at fraction {fraction} leaves its carrier"
                );
            }
        }
    }

    #[test]
    fn near_perpendicular_large_cap_preserves_oblique_cylinder_section() {
        let axis = Vec3::new(0.0, 0.0, 1.0);
        let tilted = Vec3::new(3.0e-5, 0.0, 1.0).normalize().unwrap();
        let cylinder = remus_math::surfaces::CylindricalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            axis,
            1_000.0,
        )
        .unwrap();
        let cone = remus_math::surfaces::ConicalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            axis,
            std::f64::consts::FRAC_PI_4,
        )
        .unwrap();
        assert!(
            try_perpendicular_cap_circle(
                tilted,
                1_000.0,
                AnalyticSurface::Cylinder(&cylinder),
                Tolerance::new(),
            )
            .is_none()
        );
        assert!(
            try_perpendicular_cap_circle(
                tilted,
                1_000.0,
                AnalyticSurface::Cone(&cone),
                Tolerance::new(),
            )
            .is_none()
        );
        assert!(
            try_perpendicular_cap_circle(
                axis,
                1_000.0,
                AnalyticSurface::Cylinder(&cylinder),
                Tolerance::new(),
            )
            .is_some()
        );
        assert!(
            try_perpendicular_cap_circle(
                axis,
                1_000.0,
                AnalyticSurface::Cone(&cone),
                Tolerance::new(),
            )
            .is_some()
        );

        let mut topo = Topology::new();
        let solid = remus_topology::test_utils::make_unit_cube_manifold(&mut topo);
        let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
        let plane = FaceSurface::Plane {
            normal: tilted,
            d: 1_000.0,
        };
        let wall = FaceSurface::Cylinder(cylinder.clone());
        let section = try_plane_analytic(faces[0], faces[1], &plane, &wall, Tolerance::new())
            .unwrap()
            .unwrap();
        assert_eq!(section.0.len(), N_CAP_CIRCLE_SAMPLES + 1);
        assert!(section.1.is_some());
        let (min_z, max_z) = section
            .0
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |range, p| {
                (range.0.min(p.z()), range.1.max(p.z()))
            });
        assert!(max_z - min_z > 0.04);
        for point in &section.0 {
            assert!((dot_point_normal(tilted, *point) - 1_000.0).abs() < 1e-8);
            assert!(
                ((point.x() * point.x() + point.y() * point.y()).sqrt() - 1_000.0).abs() < 1e-8
            );
        }
        let mut data = OffsetData::new(0.0, OffsetOptions::default(), vec![]);
        let source_edge = remus_topology::explorer::solid_edges(&topo, solid).unwrap()[0];
        data.intersections.push(FaceIntersection {
            original_edge: source_edge,
            face_a: faces[0],
            face_b: faces[1],
            curve_points: section.0.clone(),
            exact_ellipse: section.1,
            new_edges: Vec::new(),
        });
        crate::inter2d::intersect_pcurves_2d(&mut topo, solid, &mut data).unwrap();
        assert_eq!(data.intersections[0].new_edges.len(), 1);
        let edge = topo.edge(data.intersections[0].new_edges[0]).unwrap();
        assert!(matches!(
            edge.curve(),
            remus_topology::edge::EdgeCurve::Ellipse(_)
        ));
        assert!(edge.is_closed());
        assert!(
            ((edge.strict_domain().unwrap().1 - edge.strict_domain().unwrap().0).abs()
                - std::f64::consts::TAU)
                .abs()
                < 1e-12
        );
        data.offset_faces.insert(
            faces[0],
            crate::data::OffsetFace {
                original: faces[0],
                surface: plane.clone(),
                distance: 0.0,
                status: crate::data::OffsetStatus::Done,
            },
        );
        crate::loops::build_wire_loops(&mut topo, &mut data).unwrap();
        let cap_wires = &data.face_wires[&faces[0]];
        assert_eq!(cap_wires.len(), 1);
        assert_eq!(
            topo.wire(cap_wires[0]).unwrap().edges()[0].edge(),
            data.intersections[0].new_edges[0]
        );
        let side_plane = FaceSurface::Plane {
            normal: Vec3::new(1.0, 0.0, 0.0),
            d: 2_000.0,
        };
        assert!(
            try_plane_analytic(faces[0], faces[1], &side_plane, &wall, Tolerance::new())
                .unwrap()
                .unwrap()
                .0
                .is_empty()
        );

        let cone_wall = FaceSurface::Cone(cone.clone());
        let cone_error =
            try_plane_analytic(faces[0], faces[1], &plane, &cone_wall, Tolerance::new())
                .unwrap_err();
        assert!(matches!(cone_error, OffsetError::IntersectionFailed { .. }));

        let tighter = Tolerance {
            linear: 1.0e-10,
            relative: 1.0e-14,
            ..Tolerance::new()
        };
        let tiny_tilt = Vec3::new(1.0e-11, 0.0, 1.0).normalize().unwrap();
        assert!(
            try_perpendicular_cap_circle(
                tiny_tilt,
                1_000.0,
                AnalyticSurface::Cone(&cone),
                tighter,
            )
            .is_none()
        );

        let roundoff_tilt = Vec3::new(1.0e-16, 0.0, 1.0).normalize().unwrap();
        assert!(
            cap_circle_is_exact_enough(roundoff_tilt, axis, 1.0e9, 0.0, Tolerance::new()),
            "relative tolerance must admit scaled coordinate roundoff"
        );
        let tiny_cylinder_tilt = Vec3::new(1.0e-10, 0.0, 1.0).normalize().unwrap();
        assert!(
            try_perpendicular_cap_circle(
                tiny_cylinder_tilt,
                1_000.0,
                AnalyticSurface::Cylinder(&cylinder),
                Tolerance::new(),
            )
            .is_some(),
            "quadratic cylinder carrier error is within the configured tolerance"
        );
        let valid_cylinder_tilt = Vec3::new(1.0e-6, 0.0, 1.0).normalize().unwrap();
        assert!(
            try_perpendicular_cap_circle(
                valid_cylinder_tilt,
                1_000.0,
                AnalyticSurface::Cylinder(&cylinder),
                Tolerance::new(),
            )
            .is_some(),
            "the carrier-error bound must decide tolerance-valid cylinder tilts"
        );
        assert!(
            try_perpendicular_cap_circle(
                tiny_cylinder_tilt,
                1_000.0,
                AnalyticSurface::Cone(&cone),
                Tolerance::new(),
            )
            .is_none(),
            "cone radius drift remains first order"
        );
    }

    #[test]
    fn box_offset_produces_12_intersections() {
        let mut topo = Topology::new();
        let solid = remus_topology::test_utils::make_unit_cube_manifold(&mut topo);
        let data = run_phases_1_2_3(&topo, solid, 0.5);
        assert_eq!(
            data.intersections.len(),
            12,
            "box offset should produce 12 face-face intersections (one per edge)"
        );
    }

    #[test]
    fn box_intersection_curves_are_nonempty() {
        let mut topo = Topology::new();
        let solid = remus_topology::test_utils::make_unit_cube_manifold(&mut topo);
        let data = run_phases_1_2_3(&topo, solid, 0.5);
        for fi in &data.intersections {
            assert!(
                !fi.curve_points.is_empty(),
                "intersection for edge {:?} should have points",
                fi.original_edge
            );
        }
    }

    #[test]
    fn sphere_same_surface_produces_projected_points() {
        let mut topo = Topology::new();
        let solid = remus_operations::primitives::make_sphere(&mut topo, 3.0, 16).unwrap();
        let data = run_phases_1_2_3(&topo, solid, 0.5);
        assert!(
            !data.intersections.is_empty(),
            "sphere offset should have intersections"
        );
        for fi in &data.intersections {
            assert!(
                fi.curve_points.len() >= 2,
                "edge {:?} should have projected curve points, got {}",
                fi.original_edge,
                fi.curve_points.len()
            );
        }
    }
}
