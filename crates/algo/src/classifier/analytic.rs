// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Analytic O(1) point-in-solid classification (canonical implementation).
//!
//! For convex solids composed entirely of analytic surfaces (plane,
//! cylinder, cone, sphere), a point can be classified by testing
//! the signed distance to each face constraint. Originally ported from
//! the operations boolean's former classifier.

use remus_math::compact_sort::CompactSort;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;

use crate::builder::FaceClass;

// ---------------------------------------------------------------------------
// Analytic classifier enum
// ---------------------------------------------------------------------------

/// Analytic classifier for simple convex solids.
///
/// Instead of ray-casting against tessellated triangles, uses exact
/// geometric predicates to classify points inside/outside a solid.
pub enum AnalyticClassifier {
    /// Point-in-sphere: `|p - center| <= radius`.
    Sphere {
        /// Sphere center.
        center: Point3,
        /// Sphere radius.
        radius: f64,
    },
    /// Point-in-cylinder: radial distance from axis <= radius AND axial
    /// position within [z_min, z_max].
    Cylinder {
        /// Cylinder axis origin.
        origin: Point3,
        /// Cylinder axis direction (unit).
        axis: Vec3,
        /// Cylinder radius.
        radius: f64,
        /// Minimum axial position.
        z_min: f64,
        /// Maximum axial position.
        z_max: f64,
    },
    /// Point-in-cone-frustum: radial distance from axis <= interpolated radius
    /// AND axial position within [z_min, z_max].
    Cone {
        /// Cone apex (axis origin).
        origin: Point3,
        /// Cone axis direction (unit).
        axis: Vec3,
        /// Minimum axial position.
        z_min: f64,
        /// Maximum axial position.
        z_max: f64,
        /// Radius at `z_min`.
        r_at_z_min: f64,
        /// Radius at `z_max`.
        r_at_z_max: f64,
    },
    /// Point-in-torus: distance from `center`'s major circle (radius
    /// `major_radius` around `axis`) is less than `minor_radius`.
    Torus {
        /// Torus center.
        center: Point3,
        /// Torus axis direction (unit; perpendicular to the ring plane).
        axis: Vec3,
        /// Major radius (axis-to-tube-center distance).
        major_radius: f64,
        /// Minor radius (tube cross-section radius).
        minor_radius: f64,
    },
    /// Point-in-box: axis-aligned bounding box test.
    Box {
        /// Box minimum corner.
        min: Point3,
        /// Box maximum corner.
        max: Point3,
    },
    /// Point-in-convex-polyhedron: half-plane test against each face.
    ConvexPolyhedron {
        /// Outward-pointing normals and signed distances.
        planes: Vec<(Vec3, f64)>,
    },
    /// General convex analytic solid: intersection of half-planes, cylinders,
    /// and cone frustums.
    ConvexAnalytic {
        /// Half-plane constraints: `normal . p < d` means inside.
        planes: Vec<(Vec3, f64)>,
        /// Cylinder constraints: `(origin, axis, radius, z_min, z_max)`.
        cylinders: Vec<(Point3, Vec3, f64, f64, f64)>,
        /// Cone frustum constraints: `(origin, axis, z_min, z_max, r_min, r_max)`.
        cones: Vec<(Point3, Vec3, f64, f64, f64, f64)>,
    },
    /// Composite classifier for shelled/hollow solids.
    Composite {
        /// Outer boundary classifier.
        outer: std::boxed::Box<Self>,
        /// Inner cavity classifier.
        inner: std::boxed::Box<Self>,
    },
}

impl AnalyticClassifier {
    /// Classify a point as Inside, Outside, or On (within tolerance of the
    /// boundary).
    #[must_use]
    pub fn classify(&self, centroid: Point3, tol: Tolerance) -> Option<FaceClass> {
        match self {
            Self::Sphere { center, radius } => {
                let dx = centroid.x() - center.x();
                let dy = centroid.y() - center.y();
                let dz = centroid.z() - center.z();
                let dist_sq = dx.mul_add(dx, dy.mul_add(dy, dz * dz));
                if dist_sq < (radius - tol.linear) * (radius - tol.linear) {
                    Some(FaceClass::Inside)
                } else if dist_sq > (radius + tol.linear) * (radius + tol.linear) {
                    Some(FaceClass::Outside)
                } else {
                    None
                }
            }
            Self::Cylinder {
                origin,
                axis,
                radius,
                z_min,
                z_max,
            } => {
                // Decided only clear of the boundary by the tolerance plus
                // the reading's own rounding (#2056).
                let band =
                    tol.linear + pipe_rounding(centroid, *origin, *z_min, *z_max, *radius, 0.0);
                let diff = centroid - *origin;
                let axial = diff.dot(*axis);
                if axial < *z_min - band || axial > *z_max + band {
                    return Some(FaceClass::Outside);
                }
                let projected = *axis * axial;
                let radial_vec = diff - projected;
                let radial_dist_sq = radial_vec.x() * radial_vec.x()
                    + radial_vec.y() * radial_vec.y()
                    + radial_vec.z() * radial_vec.z();
                let inner = (radius - band).max(0.0);
                if radial_dist_sq < inner * inner && axial > *z_min + band && axial < *z_max - band
                {
                    Some(FaceClass::Inside)
                } else if radial_dist_sq > (radius + band) * (radius + band) {
                    Some(FaceClass::Outside)
                } else {
                    None
                }
            }
            Self::Cone {
                origin,
                axis,
                z_min,
                z_max,
                r_at_z_min,
                r_at_z_max,
            } => {
                let dz = z_max - z_min;
                let slope = if dz.abs() > tol.linear {
                    (r_at_z_max - r_at_z_min) / dz
                } else {
                    0.0
                };
                // Decided only clear of the boundary by the tolerance plus
                // the reading's own rounding, the radius's error included
                // (#2056).
                let band = tol.linear
                    + pipe_rounding(
                        centroid,
                        *origin,
                        *z_min,
                        *z_max,
                        r_at_z_min.abs().max(r_at_z_max.abs()),
                        slope,
                    );
                let diff = centroid - *origin;
                let axial = diff.dot(*axis);
                if axial < *z_min - band || axial > *z_max + band {
                    return Some(FaceClass::Outside);
                }
                let projected = *axis * axial;
                let radial_vec = diff - projected;
                let radial_dist_sq = radial_vec.x() * radial_vec.x()
                    + radial_vec.y() * radial_vec.y()
                    + radial_vec.z() * radial_vec.z();
                let t = if dz.abs() > tol.linear {
                    (axial - z_min) / dz
                } else {
                    0.5
                };
                let expected_r = r_at_z_min + t * (r_at_z_max - r_at_z_min);
                if radial_dist_sq < (expected_r - band).max(0.0).powi(2)
                    && axial > *z_min + band
                    && axial < *z_max - band
                {
                    Some(FaceClass::Inside)
                } else if radial_dist_sq > (expected_r + band) * (expected_r + band) {
                    Some(FaceClass::Outside)
                } else {
                    None
                }
            }
            Self::Torus {
                center,
                axis,
                major_radius,
                minor_radius,
            } => {
                let diff = centroid - *center;
                let axial = diff.dot(*axis);
                let radial_vec = diff - *axis * axial;
                let rho = radial_vec.length();
                let dr = rho - *major_radius;
                let tube_dist_sq = dr.mul_add(dr, axial * axial);
                let r_in = *minor_radius - tol.linear;
                let r_out = *minor_radius + tol.linear;
                if tube_dist_sq < r_in.max(0.0) * r_in.max(0.0) {
                    Some(FaceClass::Inside)
                } else if tube_dist_sq > r_out * r_out {
                    Some(FaceClass::Outside)
                } else {
                    None
                }
            }
            Self::Box { min, max } => {
                let tl = tol.linear;
                if centroid.x() > min.x() + tl
                    && centroid.x() < max.x() - tl
                    && centroid.y() > min.y() + tl
                    && centroid.y() < max.y() - tl
                    && centroid.z() > min.z() + tl
                    && centroid.z() < max.z() - tl
                {
                    Some(FaceClass::Inside)
                } else if centroid.x() < min.x() - tl
                    || centroid.x() > max.x() + tl
                    || centroid.y() < min.y() - tl
                    || centroid.y() > max.y() + tl
                    || centroid.z() < min.z() - tl
                    || centroid.z() > max.z() + tl
                {
                    Some(FaceClass::Outside)
                } else {
                    None
                }
            }
            Self::ConvexPolyhedron { planes } => {
                let tl = tol.linear;
                let mut max_signed_dist = f64::NEG_INFINITY;
                for &(normal, d) in planes {
                    let cv = Vec3::new(centroid.x(), centroid.y(), centroid.z());
                    let signed_dist = normal.dot(cv) - d;
                    max_signed_dist = max_signed_dist.max(signed_dist);
                }
                if max_signed_dist < -tl {
                    Some(FaceClass::Inside)
                } else if max_signed_dist > tl {
                    Some(FaceClass::Outside)
                } else {
                    None
                }
            }
            Self::ConvexAnalytic {
                planes,
                cylinders,
                cones,
            } => classify_convex_analytic(centroid, tol, planes, cylinders, cones),
            Self::Composite { outer, inner } => {
                let outer_class = outer.classify(centroid, tol);
                match outer_class {
                    Some(FaceClass::Outside) => Some(FaceClass::Outside),
                    Some(FaceClass::Inside) => {
                        let inner_class = inner.classify(centroid, tol);
                        match inner_class {
                            Some(FaceClass::Inside) => Some(FaceClass::Outside),
                            Some(FaceClass::Outside) => Some(FaceClass::Inside),
                            // Inner boundary → on the boundary of the composite
                            None => None,
                            _ => None,
                        }
                    }
                    // Outer boundary → on the boundary of the composite
                    None => None,
                    _ => None,
                }
            }
        }
    }
}

/// Classify against combined plane + cylinder + cone constraints.
/// The radius the convex model allows a cone constraint `axial` from its
/// apex: interpolated between its rims, or their midpoint on a cone shorter
/// than the linear tolerance. The containment proof reads the same law
/// ([`cone_round_law`]).
fn cone_expected_radius(
    axial: f64,
    z_min: f64,
    z_max: f64,
    r_min: f64,
    r_max: f64,
    tol: Tolerance,
) -> f64 {
    let dz = z_max - z_min;
    let t = if dz.abs() > tol.linear {
        (axial - z_min) / dz
    } else {
        0.5
    };
    r_min + t * (r_max - r_min)
}

fn classify_convex_analytic(
    centroid: Point3,
    tol: Tolerance,
    planes: &[(Vec3, f64)],
    cylinders: &[(Point3, Vec3, f64, f64, f64)],
    cones: &[(Point3, Vec3, f64, f64, f64, f64)],
) -> Option<FaceClass> {
    let tl = tol.linear;
    let cv = Vec3::new(centroid.x(), centroid.y(), centroid.z());
    // A point decides only clear of the bands by the reading's own rounding:
    // Inside or Outside past the tolerance plus it, On within the tolerance
    // less it, undecided between (#2056).
    let err = convex_rounding(centroid, planes, cylinders, cones, tol);

    let mut max_plane_dist = f64::NEG_INFINITY;
    for &(normal, d) in planes {
        let signed_dist = normal.dot(cv) - d;
        max_plane_dist = max_plane_dist.max(signed_dist);
    }

    let mut max_cyl_excess = f64::NEG_INFINITY;
    for &(origin, axis, radius, z_min, z_max) in cylinders {
        let diff = centroid - origin;
        let diff_v = Vec3::new(diff.x(), diff.y(), diff.z());
        let axial = diff_v.dot(axis);
        if axial < z_min - tl - err || axial > z_max + tl + err {
            return Some(FaceClass::Outside);
        }
        let projected = axis * axial;
        let radial_vec = diff_v - projected;
        let radial_dist = radial_vec.length();
        max_cyl_excess = max_cyl_excess.max(radial_dist - radius);
    }

    let mut max_cone_excess = f64::NEG_INFINITY;
    for &(origin, axis, z_min, z_max, r_min, r_max) in cones {
        let diff = centroid - origin;
        let diff_v = Vec3::new(diff.x(), diff.y(), diff.z());
        let axial = diff_v.dot(axis);
        if axial < z_min - tl - err || axial > z_max + tl + err {
            return Some(FaceClass::Outside);
        }
        let expected_r = cone_expected_radius(axial, z_min, z_max, r_min, r_max, tol);
        let projected = axis * axial;
        let radial_vec = diff_v - projected;
        let radial_dist = radial_vec.length();
        max_cone_excess = max_cone_excess.max(radial_dist - expected_r);
    }

    let max_excess = max_plane_dist.max(max_cyl_excess).max(max_cone_excess);
    if max_excess < -tl - err {
        Some(FaceClass::Inside)
    } else if max_excess > tl + err {
        Some(FaceClass::Outside)
    } else if max_excess.abs() <= tl - err {
        Some(FaceClass::On)
    } else {
        None
    }
}

/// The rounding allowance of the convex model's reading of `point`. Each
/// excess is a few correctly rounded operations on the point and one
/// constraint, so [`ROUNDING`] of four times the point's and the largest
/// constraint's magnitudes bounds the error of a distance. A cone's allowed
/// radius is read at the point's axial position, so that position's error
/// reaches the excess times the cone's slope (radius per height): the
/// allowance carries `1 + slope` of the steepest cone.
fn convex_rounding(
    point: Point3,
    planes: &[(Vec3, f64)],
    cylinders: &[(Point3, Vec3, f64, f64, f64)],
    cones: &[(Point3, Vec3, f64, f64, f64, f64)],
    tol: Tolerance,
) -> f64 {
    let norm = |p: Point3| Vec3::new(p.x(), p.y(), p.z()).length();
    let mut magnitude = 0.0_f64;
    let mut slope = 0.0_f64;
    for &(_, d) in planes {
        magnitude = magnitude.max(d.abs());
    }
    for &(origin, _, radius, z_min, z_max) in cylinders {
        magnitude = magnitude.max(norm(origin) + radius.abs() + z_min.abs().max(z_max.abs()));
    }
    for &(origin, _, z_min, z_max, r_min, r_max) in cones {
        magnitude = magnitude
            .max(norm(origin) + r_min.abs().max(r_max.abs()) + z_min.abs().max(z_max.abs()));
        slope = slope.max(cone_round_law(z_min, z_max, r_min, r_max, tol).slope.abs());
    }
    4.0 * ROUNDING * (norm(point) + magnitude) * (1.0 + slope)
}

// ---------------------------------------------------------------------------
// Public entry point
// ---------------------------------------------------------------------------

/// Try to classify a point using analytic geometry.
///
/// Returns `Some(FaceClass)` if the solid is a convex analytic solid
/// and the point can be classified without tessellation. Returns `None`
/// if the solid is not suitable for analytic classification.
#[must_use]
pub fn classify_analytic(topo: &Topology, solid: SolidId, point: Point3) -> Option<FaceClass> {
    classify_analytic_with_tolerance(topo, solid, point, Tolerance::default())
}

/// Try to classify a point using analytic geometry and the caller's tolerance.
#[must_use]
pub fn classify_analytic_with_tolerance(
    topo: &Topology,
    solid: SolidId,
    point: Point3,
    tol: Tolerance,
) -> Option<FaceClass> {
    let classifier = try_build_analytic_classifier_with_tolerance(topo, solid, tol)?;
    classifier.classify(point, tol)
}

// ---------------------------------------------------------------------------
// Analytic classifier construction
// ---------------------------------------------------------------------------

/// Try to build an analytic classifier for a solid.
///
/// Returns `Some` when the solid is a simple convex analytic shape
/// that supports O(1) point-in-solid tests. Falls back to `None` for
/// complex or non-analytic solids.
#[must_use]
#[allow(clippy::too_many_lines)]
pub fn try_build_analytic_classifier(
    topo: &Topology,
    solid: SolidId,
) -> Option<AnalyticClassifier> {
    try_build_analytic_classifier_with_tolerance(topo, solid, Tolerance::default())
}

/// Try to build an analytic classifier using the caller's tolerance.
#[must_use]
#[allow(clippy::too_many_lines)]
pub fn try_build_analytic_classifier_with_tolerance(
    topo: &Topology,
    solid: SolidId,
    tol: Tolerance,
) -> Option<AnalyticClassifier> {
    let s = topo.solid(solid).ok()?;
    // Separate inner shells represent cavities. None of the single-region
    // analytic classifiers below can subtract those voids, so defer to the
    // ray-cast path, which traverses every shell.
    if !s.inner_shells().is_empty() {
        return None;
    }
    let shell = topo.shell(s.outer_shell()).ok()?;
    if shell.faces().len() > 50 {
        return None;
    }

    // Detect shelled/hollow solids via reversed faces.
    let has_reversed = shell
        .faces()
        .iter()
        .any(|&fid| topo.face(fid).ok().is_some_and(Face::is_reversed));
    if has_reversed {
        return try_build_composite_classifier(topo, solid, tol);
    }

    let mut sphere_info: Option<(Point3, f64)> = None;
    let mut cylinder_info: Option<(Point3, Vec3, f64)> = None;
    let mut cone_info: Option<(Point3, Vec3, f64)> = None;
    let mut torus_info: Option<(Point3, Vec3, f64, f64)> = None;
    // Every round carrier, for the pipe models to require one carrier
    // exactly: the angular comparisons below cannot tell carriers apart
    // whose axes differ by less than `√(2·tol.angular)` (`1e-6` by default),
    // which a long, wide or far solid turns into a deviation far over the
    // linear tolerance (#2056).
    let mut cylinder_carriers: Vec<(Point3, Vec3, f64)> = Vec::new();
    let mut cone_carriers: Vec<(Point3, Vec3, f64)> = Vec::new();
    let mut has_planar = false;
    let mut has_sphere = false;
    let mut has_cylinder = false;
    let mut has_cone = false;
    let mut has_torus = false;

    for &fid in shell.faces() {
        let face = topo.face(fid).ok()?;
        match face.surface() {
            FaceSurface::Sphere(sph) => {
                has_sphere = true;
                if let Some((c, r)) = sphere_info {
                    let dc = (c - sph.center()).length();
                    if dc > tol.linear || (r - sph.radius()).abs() > tol.linear {
                        return None;
                    }
                } else {
                    sphere_info = Some((sph.center(), sph.radius()));
                }
            }
            FaceSurface::Cylinder(cyl) => {
                has_cylinder = true;
                cylinder_carriers.push((cyl.origin(), cyl.axis(), cyl.radius()));
                if let Some((o, a, r)) = cylinder_info {
                    let do_ = (o - cyl.origin()).length();
                    let da = 1.0 - a.dot(cyl.axis()).abs();
                    if do_ > tol.linear || da > tol.angular || (r - cyl.radius()).abs() > tol.linear
                    {
                        return None;
                    }
                } else {
                    cylinder_info = Some((cyl.origin(), cyl.axis(), cyl.radius()));
                }
            }
            FaceSurface::Cone(con) => {
                has_cone = true;
                cone_carriers.push((con.apex(), con.axis(), con.half_angle()));
                if let Some((a, ax, ha)) = cone_info {
                    let da = (a - con.apex()).length();
                    let dax = 1.0 - ax.dot(con.axis()).abs();
                    if da > tol.linear
                        || dax > tol.angular
                        || (ha - con.half_angle()).abs() > tol.angular
                    {
                        return None;
                    }
                } else {
                    cone_info = Some((con.apex(), con.axis(), con.half_angle()));
                }
            }
            FaceSurface::Plane { .. } => {
                has_planar = true;
            }
            FaceSurface::Torus(t) => {
                has_torus = true;
                if let Some((c, a, ma, mi)) = torus_info {
                    // One torus model holds only for faces of one carrier,
                    // so their parameters must be the same numbers: any
                    // tolerance on them is amplified by the torus's size
                    // and its distance from the origin (#2056).
                    if !(same_point(c, t.center())
                        && same_vector(a, t.z_axis())
                        && same_number(ma, t.major_radius())
                        && same_number(mi, t.minor_radius()))
                    {
                        return None;
                    }
                } else {
                    torus_info = Some((t.center(), t.z_axis(), t.major_radius(), t.minor_radius()));
                }
            }
            FaceSurface::Nurbs(_) => return None,
        }
    }

    // Pure torus (single-face full doughnut).
    if has_torus && !has_planar && !has_sphere && !has_cylinder && !has_cone {
        let (center, axis, major_radius, minor_radius) = torus_info?;
        return Some(AnalyticClassifier::Torus {
            center,
            axis,
            major_radius,
            minor_radius,
        });
    }
    if has_torus {
        // Torus combined with other surfaces — not yet supported.
        return None;
    }

    // Pure planar solid — try axis-aligned box or convex polyhedron.
    if has_planar && !has_sphere && !has_cylinder && !has_cone {
        return try_build_planar_classifier(topo, solid, shell.faces(), &tol);
    }

    // Pure sphere.
    if has_sphere && !has_planar && !has_cylinder && !has_cone {
        let (center, radius) = sphere_info?;
        return Some(AnalyticClassifier::Sphere { center, radius });
    }

    // Cylinder + plane caps.
    if has_cylinder
        && has_planar
        && !has_sphere
        && !has_cone
        && let Some(c) = try_build_cylinder_classifier(
            topo,
            shell.faces(),
            cylinder_info?,
            &cylinder_carriers,
            &tol,
        )
    {
        return Some(c);
    }

    // Cone + plane caps.
    if has_cone
        && has_planar
        && !has_sphere
        && !has_cylinder
        && let Some(c) =
            try_build_cone_classifier(topo, shell.faces(), cone_info?, &cone_carriers, &tol)
    {
        return Some(c);
    }

    // Mixed plane+cone/cylinder: try ConvexAnalytic.
    if has_planar && (has_cone || has_cylinder) && !has_sphere {
        return try_build_convex_analytic(topo, solid, tol);
    }

    None
}

// ---------------------------------------------------------------------------
// Sub-builders
// ---------------------------------------------------------------------------

/// Try to build a classifier for an all-planar solid.
#[allow(clippy::too_many_lines)]
fn try_build_planar_classifier(
    topo: &Topology,
    solid: SolidId,
    faces: &[remus_topology::face::FaceId],
    tol: &Tolerance,
) -> Option<AnalyticClassifier> {
    // Try axis-aligned box (exactly 6 faces).
    if faces.len() == 6
        && let Some(c) = try_build_box_classifier(topo, faces, tol)
    {
        return Some(c);
    }

    // Try convex polyhedron.
    let mut planes = Vec::with_capacity(faces.len());
    for &fid in faces {
        let face = topo.face(fid).ok()?;
        if let FaceSurface::Plane { normal, d } = face.surface() {
            let (n, dv) = if face.is_reversed() {
                (-*normal, -*d)
            } else {
                (*normal, *d)
            };
            planes.push((n, dv));
        } else {
            return None;
        }
    }

    // Convexity check: every vertex must be on the interior side of every plane.
    let mut all_verts: Vec<Vec3> = Vec::new();
    for &fid in faces {
        let face = topo.face(fid).ok()?;
        let wire = topo.wire(face.outer_wire()).ok()?;
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge()).ok()?;
            let v = topo.vertex(edge.start()).ok()?;
            let pv = Vec3::new(v.point().x(), v.point().y(), v.point().z());
            all_verts.push(pv);
        }
    }
    let convex_tol = tol.linear * 10.0;
    let is_convex = planes
        .iter()
        .all(|&(n, d)| all_verts.iter().all(|&v| n.dot(v) <= d + convex_tol));
    if is_convex {
        return Some(AnalyticClassifier::ConvexPolyhedron { planes });
    }

    // Non-convex all-planar solid — try composite.
    try_build_composite_classifier(topo, solid, *tol)
}

/// Try to build an axis-aligned box classifier from 6 plane faces.
fn try_build_box_classifier(
    topo: &Topology,
    faces: &[remus_topology::face::FaceId],
    tol: &Tolerance,
) -> Option<AnalyticClassifier> {
    let mut planes: Vec<(Vec3, f64)> = Vec::with_capacity(6);
    for &fid in faces {
        let face = topo.face(fid).ok()?;
        if let FaceSurface::Plane { normal, d } = face.surface() {
            let ax = normal.x().abs();
            let ay = normal.y().abs();
            let az = normal.z().abs();
            if (ax > 1.0 - tol.angular && ay < tol.angular && az < tol.angular)
                || (ay > 1.0 - tol.angular && ax < tol.angular && az < tol.angular)
                || (az > 1.0 - tol.angular && ax < tol.angular && ay < tol.angular)
            {
                planes.push((*normal, *d));
            } else {
                return None;
            }
        } else {
            return None;
        }
    }
    if planes.len() != 6 {
        return None;
    }

    let mut x_vals = Vec::new();
    let mut y_vals = Vec::new();
    let mut z_vals = Vec::new();
    for &(normal, d) in &planes {
        if normal.x().abs() > 0.5 {
            x_vals.push(d / normal.x());
        } else if normal.y().abs() > 0.5 {
            y_vals.push(d / normal.y());
        } else {
            z_vals.push(d / normal.z());
        }
    }
    if x_vals.len() != 2 || y_vals.len() != 2 || z_vals.len() != 2 {
        return None;
    }
    // hot: 65,536+ calls in one criterion --test + native perf pass.
    #[allow(clippy::disallowed_methods)]
    let sort =
        |v: &mut Vec<f64>| v.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    sort(&mut x_vals);
    sort(&mut y_vals);
    sort(&mut z_vals);
    Some(AnalyticClassifier::Box {
        min: Point3::new(x_vals[0], y_vals[0], z_vals[0]),
        max: Point3::new(x_vals[1], y_vals[1], z_vals[1]),
    })
}

/// Exact equality of two numbers (`0.0` equals `-0.0`; NaN equals nothing).
///
/// The single-carrier models compare carriers and cap normals exactly:
/// every tolerance on a direction or an origin is amplified by the solid's
/// size, its distance from the origin and the carrier's slope, and the
/// bounds derived for those terms kept missing one (#2056). Declining is
/// always sound: the convex model or ray casting takes the solid.
#[allow(clippy::float_cmp)]
fn same_number(a: f64, b: f64) -> bool {
    a == b
}

fn same_vector(a: Vec3, b: Vec3) -> bool {
    same_number(a.x(), b.x()) && same_number(a.y(), b.y()) && same_number(a.z(), b.z())
}

fn same_point(a: Point3, b: Point3) -> bool {
    same_number(a.x(), b.x()) && same_number(a.y(), b.y()) && same_number(a.z(), b.z())
}

/// Whether every carrier in `carriers` is `first`, number for number.
fn one_carrier(first: (Point3, Vec3, f64), carriers: &[(Point3, Vec3, f64)]) -> bool {
    carriers.iter().all(|&(point, axis, size)| {
        same_point(point, first.0) && same_vector(axis, first.1) && same_number(size, first.2)
    })
}

/// The largest normalized residue `|n × a| / (|n| |a|)` a cap normal may
/// leave against the axis off the exact-match path. A rigid transform of a
/// primitive leaves up to about 15 ε (a translation and a turn); 24 ε keeps
/// those and bounds the cap's tilt by `27 ε` (the residue plus the
/// rounding of the normalized cross product).
const CAP_RESIDUE_ULPS: f64 = 24.0;

/// The rounding allowance a pipe model's reading carries,
/// `CAP_MARGIN_ULPS · ε · L · (1 + slope)` ([`pipe_rounding`]), `L` the
/// magnitudes of the point and the model from the coordinate origin. A tilt of at most `27 ε` rises at most
/// `27 ε · L` across the cap, the axis-crossing height `(d − n·o) / (n·a)`
/// rounds by at most `4 ε · L` (its terms are at most `L` in size), and a
/// model radius read at that height moves by `slope` times the height's
/// error: at most `31 ε · L · (1 + slope)` in all. The classifier's own
/// reading of a point (its offset from the origin, axial and radial parts)
/// rounds by at most another `8 ε · L · (1 + slope)`. 128 covers their sum
/// three times over, so the cap is within the tolerance wherever the solid
/// reaches. It is charged on every reading, exactly aligned caps included. A
/// crude bound, deliberately: tight per-term bounds kept missing an
/// amplification (#2056).
const CAP_MARGIN_ULPS: f64 = 128.0;

/// The rounding allowance of a pipe model's reading of the point `p`: the
/// [`CAP_MARGIN_ULPS`] bound on the cap's tilt and height and the reading's
/// own rounding, over the magnitudes involved (the point's and the origin's
/// distances from the coordinate origin, the slab's farthest end and the
/// radius), times `1 + slope` for a cone's radius. A point closer to the
/// boundary than the tolerance plus this is left undecided: far from the
/// origin the model still decides points clear of its boundary, and never
/// misreads one near it (a cap `1.7e10` out reads `5e-7` off; re-check of
/// #2062).
fn pipe_rounding(
    p: Point3,
    origin: Point3,
    z_min: f64,
    z_max: f64,
    radius: f64,
    slope: f64,
) -> f64 {
    let norm = |q: Point3| Vec3::new(q.x(), q.y(), q.z()).length();
    let magnitude = norm(p) + norm(origin) + z_min.abs().max(z_max.abs()) + radius.abs();
    CAP_MARGIN_ULPS * f64::EPSILON * magnitude * (1.0 + slope.abs())
}

/// Whether the plane with `normal` is a cap normal to `axis`: its normal
/// the axis or its opposite exactly, or (for transformed primitives) within
/// [`CAP_RESIDUE_ULPS`]. The tilt that leaves, and the rounding of the cap's
/// height and of every reading, grow with the distance from the coordinate
/// origin; the model leaves points within that rounding of its boundary
/// undecided ([`pipe_rounding`]).
fn is_axial_cap(normal: Vec3, axis: Vec3) -> bool {
    same_vector(normal, axis)
        || same_vector(normal, -axis)
        || normal.cross(axis).length() / (normal.length() * axis.length())
            <= CAP_RESIDUE_ULPS * f64::EPSILON
}

/// The carrier a single-carrier pipe model is built on.
#[derive(Clone, Copy, PartialEq, Eq)]
enum PipeCarrier {
    Cylinder,
    Cone,
}

/// The axial positions of the caps of a single-carrier pipe model about the
/// axis through `origin`, or `None` when `faces` are not such a model's
/// boundary.
///
/// The `Cylinder` and `Cone` models are a round carrier clipped to the slab
/// between two planes normal to its axis, so they hold only for a solid
/// bounded by faces of the one carrier (`carrier`; the caller checks they
/// share it) and planes normal to the axis lying at the two ends of the
/// slab. A cone face on a cylinder (a chamfer), a plane along the axis (a
/// flat, or a half-round bar's diameter), an oblique cap (read where it
/// crosses the axis, wrong off it) or a plane between the ends (two pieces on
/// one carrier) each makes the model read points the solid does not hold;
/// those solids decline, and dispatch falls through to the proved convex
/// model or ray casting. With every plane normal to the axis the wall covers
/// the full turn: a partial wall's straight edges along the carrier could
/// only be shared with another face of the same carrier.
///
/// A plane is a cap only when its normal is the axis or its opposite
/// ([`is_axial_cap`]): any tilt rises across the cap by an amount that grows
/// with its radius, and its height read at the axis then differs from its
/// height off it (#2056). The height is read where the plane crosses the
/// model's own axis, `(d − n·origin) / (n·axis)`, so it holds however far
/// the axis lies from the coordinate origin; the model leaves points within
/// the rounding of that reading undecided ([`pipe_rounding`]).
///
/// Each cap is returned as `(axial position, face)`, sorted by position.
fn pipe_model_caps(
    topo: &Topology,
    faces: &[remus_topology::face::FaceId],
    origin: Point3,
    axis: Vec3,
    carrier: PipeCarrier,
    tol: &Tolerance,
) -> Option<Vec<(f64, remus_topology::face::FaceId)>> {
    let origin_vec = Vec3::new(origin.x(), origin.y(), origin.z());
    let mut caps = Vec::new();
    for &fid in faces {
        let face = topo.face(fid).ok()?;
        match face.surface() {
            FaceSurface::Plane { normal, d } => {
                if !is_axial_cap(*normal, axis) {
                    return None;
                }
                caps.push(((*d - normal.dot(origin_vec)) / normal.dot(axis), fid));
            }
            FaceSurface::Cylinder(_) => {
                if carrier != PipeCarrier::Cylinder {
                    return None;
                }
            }
            FaceSurface::Cone(_) => {
                if carrier != PipeCarrier::Cone {
                    return None;
                }
            }
            FaceSurface::Sphere(_) | FaceSurface::Torus(_) | FaceSurface::Nurbs(_) => return None,
        }
    }
    caps.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    let (z_min, z_max) = (caps.first()?.0, caps.last()?.0);
    if !(z_min.is_finite() && z_max.is_finite()) {
        return None;
    }
    if caps
        .iter()
        .any(|&(z, _)| (z - z_min).abs() > tol.linear && (z_max - z).abs() > tol.linear)
    {
        return None;
    }
    Some(caps)
}

/// Returns true if any outer-wire vertex of `faces` lies radially beyond the
/// classifier's pipe envelope by more than `tol.linear`. For a constant-radius
/// cylinder pass `r_lo == r_hi`. Radial distance is measured from the axis
/// through `origin`; the envelope radius is not axially-interpolated here
/// (cylinder envelope is constant), so callers needing a tapered envelope must
/// guard inline (see `try_build_cone_classifier`).
fn any_outer_vertex_beyond_radius(
    topo: &Topology,
    faces: &[remus_topology::face::FaceId],
    origin: Point3,
    axis: Vec3,
    r_lo: f64,
    r_hi: f64,
    tol: &Tolerance,
) -> bool {
    let r_env = r_lo.max(r_hi);
    for &fid in faces {
        let Ok(face) = topo.face(fid) else {
            return true;
        };
        let Ok(wire) = topo.wire(face.outer_wire()) else {
            return true;
        };
        for oe in wire.edges() {
            let Ok(edge) = topo.edge(oe.edge()) else {
                return true;
            };
            for vid in [edge.start(), edge.end()] {
                let Ok(v) = topo.vertex(vid) else {
                    return true;
                };
                let diff = v.point() - origin;
                let axial = axis * diff.dot(axis);
                let radial = (diff - axial).length();
                if radial > r_env + tol.linear {
                    return true;
                }
            }
        }
    }
    false
}

/// Try to build a cylinder classifier from cylinder + plane caps.
fn try_build_cylinder_classifier(
    topo: &Topology,
    faces: &[remus_topology::face::FaceId],
    (origin, axis, radius): (Point3, Vec3, f64),
    carriers: &[(Point3, Vec3, f64)],
    tol: &Tolerance,
) -> Option<AnalyticClassifier> {
    // Pipe-validity guard. A `Cylinder` classifier models an infinite pipe of
    // the given radius: every interior point must lie within `radius` of the
    // axis. When the cylinder face is a corner FILLET (an arc spanning < 90°,
    // not a full bore) the rest of the solid extends far beyond that radius, so
    // a pipe model would wrongly classify those points Outside. If ANY outer-
    // wire vertex of the solid lies beyond `radius + tol`, the pipe model is
    // invalid — bail to the geometrically-exact ray-cast classifier.
    if any_outer_vertex_beyond_radius(topo, faces, origin, axis, radius, radius, tol) {
        return None;
    }

    // Every wall face on the model's own cylinder, number for number, and
    // only caps normal to its axis at the slab's two ends (#2056): a chamfer
    // cone, a flat along the axis, an oblique cap or a second carrier is not
    // modelled.
    if !one_carrier((origin, axis, radius), carriers) {
        return None;
    }
    let caps = pipe_model_caps(topo, faces, origin, axis, PipeCarrier::Cylinder, tol)?;
    let (z_min, z_max) = (caps.first()?.0, caps.last()?.0);
    if z_min < z_max {
        Some(AnalyticClassifier::Cylinder {
            origin,
            axis,
            radius,
            z_min,
            z_max,
        })
    } else {
        None
    }
}

/// Try to build a cone classifier from cone + plane caps.
#[allow(clippy::too_many_lines)]
fn try_build_cone_classifier(
    topo: &Topology,
    faces: &[remus_topology::face::FaceId],
    (apex, axis, half_angle): (Point3, Vec3, f64),
    carriers: &[(Point3, Vec3, f64)],
    tol: &Tolerance,
) -> Option<AnalyticClassifier> {
    let origin = apex;

    // Every wall face on the model's own cone, number for number, and only
    // caps normal to its axis at the slab's two ends (#2056): a flat along
    // the axis, an oblique cap or a second carrier is not modelled.
    if !one_carrier((apex, axis, half_angle), carriers) {
        return None;
    }
    let cap_faces = pipe_model_caps(topo, faces, origin, axis, PipeCarrier::Cone, tol)?;
    // The radius is linear in the axial position only on one nappe: caps
    // either side of the apex would read the waist at the apex as the rims'
    // interpolated radius.
    if cap_faces.first()?.0 < -tol.linear && cap_faces.last()?.0 > tol.linear {
        return None;
    }

    let mut caps: Vec<(f64, f64)> = Vec::with_capacity(cap_faces.len());
    for &(z, fid) in &cap_faces {
        let face = topo.face(fid).ok()?;
        let wire = topo.wire(face.outer_wire()).ok()?;
        let mut max_r_sq = 0.0_f64;
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge()).ok()?;
            for vid in [edge.start(), edge.end()] {
                let v = topo.vertex(vid).ok()?;
                let diff = v.point() - origin;
                let axial_comp = axis * diff.dot(axis);
                let radial = diff - axial_comp;
                let r_sq =
                    radial.x() * radial.x() + radial.y() * radial.y() + radial.z() * radial.z();
                max_r_sq = max_r_sq.max(r_sq);
            }
        }
        caps.push((z, max_r_sq.sqrt()));
    }

    let (mut z_min, mut z_max) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut r_at_z_min, mut r_at_z_max) = (0.0, 0.0);
    for &(z, r) in &caps {
        if z < z_min {
            z_min = z;
            r_at_z_min = r;
        }
        if z > z_max {
            z_max = z;
            r_at_z_max = r;
        }
    }

    if !z_min.is_finite() {
        z_min = 0.0;
        r_at_z_min = 0.0;
    }
    if !z_max.is_finite() {
        z_max = 0.0;
        r_at_z_max = 0.0;
    }

    if (z_max - z_min).abs() <= tol.linear {
        return None;
    }

    // Pipe/cone-validity guard (mirror of the cylinder case). The `Cone`
    // classifier models a single linear-radius pipe; a corner FILLET cone (an
    // arc spanning < 90°) leaves the rest of the solid beyond that envelope and
    // would mis-classify those points Outside. If ANY outer-wire vertex lies
    // beyond the cone-interpolated radius by more than tolerance, bail to
    // ray-cast.
    {
        let dz = z_max - z_min;
        for &fid in faces {
            let Ok(face) = topo.face(fid) else {
                return None;
            };
            let Ok(wire) = topo.wire(face.outer_wire()) else {
                return None;
            };
            for oe in wire.edges() {
                let Ok(edge) = topo.edge(oe.edge()) else {
                    return None;
                };
                for vid in [edge.start(), edge.end()] {
                    let Ok(v) = topo.vertex(vid) else {
                        return None;
                    };
                    let diff = v.point() - origin;
                    let axial = diff.dot(axis);
                    let radial = (diff - axis * axial).length();
                    let t = if dz.abs() > tol.linear {
                        ((axial - z_min) / dz).clamp(0.0, 1.0)
                    } else {
                        0.5
                    };
                    let expected_r = r_at_z_min + t * (r_at_z_max - r_at_z_min);
                    if radial > expected_r + tol.linear {
                        return None;
                    }
                }
            }
        }
    }

    Some(AnalyticClassifier::Cone {
        origin,
        axis,
        z_min,
        z_max,
        r_at_z_min,
        r_at_z_max,
    })
}

/// Build a `ConvexAnalytic` classifier from a convex solid with mixed surface types.
#[allow(clippy::too_many_lines)]
fn try_build_convex_analytic(
    topo: &Topology,
    solid: SolidId,
    tol: Tolerance,
) -> Option<AnalyticClassifier> {
    let s = topo.solid(solid).ok()?;
    let shell = topo.shell(s.outer_shell()).ok()?;
    let mut planes: Vec<(Vec3, f64)> = Vec::new();
    let mut cylinders: Vec<(Point3, Vec3, f64, f64, f64)> = Vec::new();
    let mut cones: Vec<(Point3, Vec3, f64, f64, f64, f64)> = Vec::new();

    for &fid in shell.faces() {
        let face = topo.face(fid).ok()?;
        match face.surface() {
            FaceSurface::Plane { normal, d } => {
                let (n, dv) = if face.is_reversed() {
                    (-*normal, -*d)
                } else {
                    (*normal, *d)
                };
                planes.push((n, dv));
            }
            FaceSurface::Cylinder(cyl) => {
                let origin = cyl.origin();
                let axis = cyl.axis();
                let r = cyl.radius();
                let origin_v = Vec3::new(origin.x(), origin.y(), origin.z());
                let wire = topo.wire(face.outer_wire()).ok()?;
                let (z_min, z_max) = wire_axial_extent(topo, wire, origin_v, axis)?;
                cylinders.push((origin, axis, r, z_min, z_max));
            }
            FaceSurface::Cone(con) => {
                let apex = con.apex();
                let axis = con.axis();
                let apex_v = Vec3::new(apex.x(), apex.y(), apex.z());
                let wire = topo.wire(face.outer_wire()).ok()?;
                let (z_min, z_max, r_min, r_max) = wire_cone_extent(topo, wire, apex_v, axis)?;
                cones.push((apex, axis, z_min, z_max, r_min, r_max));
            }
            // Sphere, Torus, and NURBS faces are not supported by the
            // ConvexAnalytic classifier — bail out to ray-cast.
            FaceSurface::Sphere(_) | FaceSurface::Torus(_) | FaceSurface::Nurbs(_) => return None,
        }
    }

    if planes.is_empty() {
        return None;
    }

    // The constraints model the solid only when the solid lies inside every
    // one of them: its faces then lie on the boundary of their intersection,
    // which makes the intersection the solid itself. A reference point inside
    // them proves nothing: a block with a boss standing on one of its faces
    // has its vertex centroid inside both the block's half-planes and the
    // boss cylinder, and the block face's half-plane would then vote the
    // boss's interior Outside.
    if !solid_within_constraints(topo, shell.faces(), &planes, &cylinders, &cones, tol)? {
        return None;
    }

    Some(AnalyticClassifier::ConvexAnalytic {
        planes,
        cylinders,
        cones,
    })
}

// ---------------------------------------------------------------------------
// Composite classifier
// ---------------------------------------------------------------------------

/// Try to build a composite classifier for an all-planar shelled/hollow solid.
///
/// A reference point does not prove that finite curved patches form an outer
/// intersection minus one inner intersection. In particular, the reference
/// can lie radially inside a floor bore while lying above its axial trim; using
/// that bore as an outer constraint then excludes the entire cup wall (#984).
/// Decline curved composites until their finite CSG decomposition is certified,
/// so the caller uses the trimmed ray-cast classifier instead.
#[allow(clippy::too_many_lines)]
fn try_build_composite_classifier(
    topo: &Topology,
    solid: SolidId,
    tol: Tolerance,
) -> Option<AnalyticClassifier> {
    let s = topo.solid(solid).ok()?;
    let shell = topo.shell(s.outer_shell()).ok()?;
    for &fid in shell.faces() {
        match topo.face(fid).ok()?.surface() {
            FaceSurface::Plane { .. } => {}
            FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => return None,
        }
    }
    // Compute vertex centroid for inner/outer classification.
    let centroid = {
        let mut c = Vec3::new(0.0, 0.0, 0.0);
        let mut count = 0u32;
        for &fid in shell.faces() {
            let face = topo.face(fid).ok()?;
            let wire = topo.wire(face.outer_wire()).ok()?;
            for oe in wire.edges() {
                let e = topo.edge(oe.edge()).ok()?;
                let p = topo.vertex(e.start()).ok()?.point();
                c += Vec3::new(p.x(), p.y(), p.z());
                count += 1;
            }
        }
        if count == 0 {
            return None;
        }
        #[allow(clippy::cast_precision_loss)]
        let inv = 1.0 / count as f64;
        Point3::new(c.x() * inv, c.y() * inv, c.z() * inv)
    };

    let mut outer_planes: Vec<(Vec3, f64)> = Vec::new();
    let mut inner_planes: Vec<(Vec3, f64)> = Vec::new();
    for &fid in shell.faces() {
        let face = topo.face(fid).ok()?;
        match face.surface() {
            FaceSurface::Plane { normal, d } => {
                let (n, dv) = if face.is_reversed() {
                    (-*normal, -*d)
                } else {
                    (*normal, *d)
                };
                let cv = Vec3::new(centroid.x(), centroid.y(), centroid.z());
                let signed_dist = n.dot(cv) - dv;
                if signed_dist < 0.0 {
                    outer_planes.push((n, dv));
                } else {
                    inner_planes.push((n, dv));
                }
            }
            // Keep this match exhaustive even though the qualification above
            // has already excluded every curved surface.
            FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => return None,
        }
    }

    // A box model is only valid when the plane set actually IS a box:
    // every plane axis-aligned with at most 2 distinct offsets per axis.
    // Plane soups from solids with extra features (e.g. an oblique-walled
    // hole cut through a cavity wall) previously collapsed into a garbage
    // min/max box that confidently misclassified interior cavity points,
    // poisoning every subsequent boolean on the solid.
    let build_box = |planes: &[(Vec3, f64)]| -> Option<AnalyticClassifier> {
        if planes.len() < 4 {
            return None;
        }
        let axis_tol = 1e-9;
        let mut x_vals = Vec::new();
        let mut y_vals = Vec::new();
        let mut z_vals = Vec::new();
        for &(normal, d) in planes {
            if normal.x().abs() > 1.0 - axis_tol {
                x_vals.push(d / normal.x());
            } else if normal.y().abs() > 1.0 - axis_tol {
                y_vals.push(d / normal.y());
            } else if normal.z().abs() > 1.0 - axis_tol {
                z_vals.push(d / normal.z());
            } else {
                // Oblique plane — this is not a box.
                return None;
            }
        }
        if x_vals.is_empty() || y_vals.is_empty() || z_vals.is_empty() {
            return None;
        }
        // Sort and dedup within tolerance; more than 2 distinct offsets on
        // an axis means extra faces the box cannot represent.
        let sort_dedup = |v: &mut Vec<f64>| -> bool {
            v.compact_sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            v.dedup_by(|a, b| (*a - *b).abs() < tol.linear);
            v.len() <= 2
        };
        if !sort_dedup(&mut x_vals) || !sort_dedup(&mut y_vals) || !sort_dedup(&mut z_vals) {
            return None;
        }
        let x_min = *x_vals.first()?;
        let x_max = if x_vals.len() >= 2 {
            *x_vals.last()?
        } else {
            x_min + 1e6
        };
        let y_min = *y_vals.first()?;
        let y_max = if y_vals.len() >= 2 {
            *y_vals.last()?
        } else {
            y_min + 1e6
        };
        let z_min = *z_vals.first()?;
        let z_max = if z_vals.len() >= 2 {
            *z_vals.last()?
        } else {
            z_min + 1e6
        };
        Some(AnalyticClassifier::Box {
            min: Point3::new(x_min, y_min, z_min),
            max: Point3::new(x_max, y_max, z_max),
        })
    };

    let outer = build_box(&outer_planes)?;
    let inner = build_box(&inner_planes)?;

    // The vertex centroid only proposes an outer envelope; it does not prove
    // that the envelope contains the solid. Retain the boundary-vertex check
    // for planar composites: a contrary witness invalidates this shortcut,
    // so the ray classifier must use the full boundary.
    for &fid in shell.faces() {
        let face = topo.face(fid).ok()?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oe in topo.wire(wid).ok()?.edges() {
                let edge = topo.edge(oe.edge()).ok()?;
                for vid in [edge.start(), edge.end()] {
                    let point = topo.vertex(vid).ok()?.point();
                    if outer.classify(point, tol) == Some(FaceClass::Outside) {
                        return None;
                    }
                }
            }
        }
    }

    let composite = AnalyticClassifier::Composite {
        outer: std::boxed::Box::new(outer),
        inner: std::boxed::Box::new(inner),
    };
    if composite_matches_solid(topo, shell.faces(), &composite, tol) {
        Some(composite)
    } else {
        None
    }
}

/// Whether the `outer \ inner` box model is the planar solid itself.
///
/// The centroid plane split proposes the model; it does not prove it. A plate
/// with two flush tabs is non-convex with only two offsets per axis, so it
/// builds a model whose void (the region over the plate between and in front
/// of the tabs) is not one box, and votes Inside above the plate. Require every
/// boundary vertex and edge midpoint to lie on the model's boundary, and every
/// model face to be covered by solid faces on its plane: their areas must agree
/// within the linear tolerance swept along that face's own perimeter.
///
/// Area totals prove coverage only when that allowance cannot hide a real
/// mismatch. Every solid face lies on a model plane and every edge on two, so
/// a mismatch is a union of cells of the grid the model planes cut, each at
/// least `gap²` in area, where `gap` is the smallest spacing between distinct
/// offsets on an axis. The allowance must stay below half that; features near
/// the tolerance band leave the proof undecided. Anything else defers to the
/// ray classifier.
fn composite_matches_solid(
    topo: &Topology,
    faces: &[remus_topology::face::FaceId],
    composite: &AnalyticClassifier,
    tol: Tolerance,
) -> bool {
    let AnalyticClassifier::Composite { outer, inner } = composite else {
        return false;
    };
    let (
        AnalyticClassifier::Box {
            min: omin,
            max: omax,
        },
        AnalyticClassifier::Box {
            min: imin,
            max: imax,
        },
    ) = (outer.as_ref(), inner.as_ref())
    else {
        return false;
    };
    let model = composite_model_faces(*omin, *omax, *imin, *imax, tol.linear);
    let mut covered = vec![0.0; model.len()];

    for &fid in faces {
        let Ok(face) = topo.face(fid) else {
            return false;
        };
        let FaceSurface::Plane { normal, d } = face.surface() else {
            return false;
        };
        // `build_box` admitted only axis-aligned planes.
        let axis = (0..3)
            .max_by(|&a, &b| coord(*normal, a).abs().total_cmp(&coord(*normal, b).abs()))
            .unwrap_or(0);
        let n_axis = coord(*normal, axis);
        let positive = (n_axis > 0.0) != face.is_reversed();
        let offset = d / n_axis;
        let Some(slot) = model.iter().position(|m| {
            m.axis == axis && m.positive == positive && (m.offset - offset).abs() <= tol.linear
        }) else {
            return false;
        };

        let mut face_area = 0.0;
        for (k, wid) in std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .enumerate()
        {
            let Ok(wire) = topo.wire(wid) else {
                return false;
            };
            let mut loop_points = Vec::with_capacity(wire.edges().len());
            for oe in wire.edges() {
                let Ok(edge) = topo.edge(oe.edge()) else {
                    return false;
                };
                let (Ok(a), Ok(b)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
                    return false;
                };
                let (a, b) = (a.point(), b.point());
                let mid = Point3::new(
                    0.5 * (a.x() + b.x()),
                    0.5 * (a.y() + b.y()),
                    0.5 * (a.z() + b.z()),
                );
                for p in [a, mid] {
                    if composite.classify(p, tol).is_some() {
                        return false;
                    }
                }
                loop_points.push(if oe.is_forward() { a } else { b });
            }
            // Newell's vector area; its length is the loop's area whatever
            // the winding convention.
            let Some(&origin) = loop_points.first() else {
                return false;
            };
            let mut area = Vec3::new(0.0, 0.0, 0.0);
            for (i, &p) in loop_points.iter().enumerate() {
                let q = loop_points[(i + 1) % loop_points.len()];
                area += (p - origin).cross(q - origin);
            }
            let loop_area = 0.5 * area.length();
            face_area += if k == 0 { loop_area } else { -loop_area };
        }
        covered[slot] += face_area;
    }

    let gap = composite_min_gap(*omin, *omax, *imin, *imax, tol.linear);
    model.iter().zip(&covered).all(|(m, &area)| {
        let allowance = 10.0 * tol.linear * m.perimeter + 1e-12 * m.area;
        allowance < 0.5 * gap * gap && (area - m.area).abs() <= allowance
    })
}

/// Smallest spacing between distinct model plane offsets on any axis, counting
/// inner offsets only where they cut the outer box.
fn composite_min_gap(omin: Point3, omax: Point3, imin: Point3, imax: Point3, tl: f64) -> f64 {
    let mut gap = f64::INFINITY;
    for axis in 0..3 {
        let (o0, o1) = (coord_p(omin, axis), coord_p(omax, axis));
        let mut offsets = vec![o0, o1];
        offsets.extend(
            [coord_p(imin, axis), coord_p(imax, axis)]
                .into_iter()
                .filter(|&v| v > o0 + tl && v < o1 - tl),
        );
        offsets.compact_sort_by(f64::total_cmp);
        for pair in offsets.windows(2) {
            let d = pair[1] - pair[0];
            if d > tl {
                gap = gap.min(d);
            }
        }
    }
    gap
}

/// One boundary face of an `outer \ inner` box model: the plane
/// `x[axis] = offset`, its outward normal along `+axis` when `positive`.
struct CompositeModelFace {
    axis: usize,
    positive: bool,
    offset: f64,
    area: f64,
    /// Length of the face's boundary, which bounds its tolerance area error.
    perimeter: f64,
}

/// The boundary faces of `outer \ inner`: each outer box face less the
/// opening the inner box cuts through it, and each inner box face that lies
/// strictly inside the outer box, clipped to it.
fn composite_model_faces(
    omin: Point3,
    omax: Point3,
    imin: Point3,
    imax: Point3,
    tl: f64,
) -> Vec<CompositeModelFace> {
    let overlap = |a0: f64, a1: f64, b0: f64, b1: f64| (a1.min(b1) - a0.max(b0)).max(0.0);
    let mut faces = Vec::with_capacity(12);
    for axis in 0..3 {
        let (b, c) = ((axis + 1) % 3, (axis + 2) % 3);
        let (ob, oc) = (
            coord_p(omax, b) - coord_p(omin, b),
            coord_p(omax, c) - coord_p(omin, c),
        );
        let (hb, hc) = (
            overlap(
                coord_p(omin, b),
                coord_p(omax, b),
                coord_p(imin, b),
                coord_p(imax, b),
            ),
            overlap(
                coord_p(omin, c),
                coord_p(omax, c),
                coord_p(imin, c),
                coord_p(imax, c),
            ),
        );
        let (o0, o1) = (coord_p(omin, axis), coord_p(omax, axis));
        let (i0, i1) = (coord_p(imin, axis), coord_p(imax, axis));
        // The inner box opens an outer face when it reaches the face from
        // inside the outer box.
        for (offset, positive, opened) in [
            (o0, false, i0 < o0 + tl && i1 > o0 + tl),
            (o1, true, i1 > o1 - tl && i0 < o1 - tl),
        ] {
            let (hole, hole_perimeter) = if opened {
                (hb * hc, 2.0 * (hb + hc))
            } else {
                (0.0, 0.0)
            };
            faces.push(CompositeModelFace {
                axis,
                positive,
                offset,
                area: ob * oc - hole,
                perimeter: 2.0 * (ob + oc) + hole_perimeter,
            });
        }
        // An inner face's outward normal points into the void.
        for (offset, positive) in [(i0, true), (i1, false)] {
            if offset > o0 + tl && offset < o1 - tl {
                faces.push(CompositeModelFace {
                    axis,
                    positive,
                    offset,
                    area: hb * hc,
                    perimeter: 2.0 * (hb + hc),
                });
            }
        }
    }
    faces
}

fn coord(v: Vec3, axis: usize) -> f64 {
    match axis {
        0 => v.x(),
        1 => v.y(),
        _ => v.z(),
    }
}

fn coord_p(p: Point3, axis: usize) -> f64 {
    match axis {
        0 => p.x(),
        1 => p.y(),
        _ => p.z(),
    }
}

// ---------------------------------------------------------------------------
// Wire geometry helpers
// ---------------------------------------------------------------------------

/// Whether every face of `faces` lies inside every constraint of a
/// [`AnalyticClassifier::ConvexAnalytic`] model, within ten linear
/// tolerances. `None` when an edge cannot be read.
///
/// Each constraint's excess (a plane's signed distance, a cylinder's or
/// cone's axial and radial excess) is a convex function of the point. Every
/// face the model admits is a plane, cylinder or cone, so every point of a
/// face lies on a straight segment of that face (a ruling, or a chord of a
/// planar face) whose ends are on the face's boundary, and a convex function
/// along that segment is largest at an end. So each excess is largest over
/// the solid on an edge, and bounding it over every edge, inner wires
/// included, proves the solid inside the model.
///
/// Every bound is an upper bound in real arithmetic: a cylinder's or cone's
/// constraint is read in coordinates relative to its own origin, as the
/// classifier reads it (never through world-level sums such as `axis ·
/// origin + z_max`, which lose a far constraint's precision), and each
/// computed excess carries an explicit rounding allowance ([`ROUNDING`]).
/// A constraint is passed only when that bound stays within the slack; the
/// model is declined otherwise, and the ray caster decides.
fn solid_within_constraints(
    topo: &Topology,
    faces: &[remus_topology::face::FaceId],
    planes: &[(Vec3, f64)],
    cylinders: &[(Point3, Vec3, f64, f64, f64)],
    cones: &[(Point3, Vec3, f64, f64, f64, f64)],
    tol: Tolerance,
) -> Option<bool> {
    // The tolerance itself. The classifier reads Outside only an excess past
    // the tolerance plus its own rounding ([`classify_convex_analytic`]), so
    // a point of the solid, whose excess this proves at most the slack,
    // never reads Outside. A solid whose faces stand farther off a
    // constraint (two cylinder faces on carriers apart, a wall split by
    // axial ranges that do not cover it) declines to ray casting instead of
    // being read through the band (#2063). The slack was `10 · tol.linear`,
    // carried over from the planar polyhedron's vertex check, and read points
    // of the solid in that band Outside.
    let slack = tol.linear;
    let world = Point3::new(0.0, 0.0, 0.0);
    let mut seen = std::collections::BTreeSet::new();
    for &fid in faces {
        let face = topo.face(fid).ok()?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oe in topo.wire(wid).ok()?.edges() {
                if !seen.insert(oe.edge().index()) {
                    continue;
                }
                let edge = topo.edge(oe.edge()).ok()?;
                let span = EdgeSpan::read(topo, edge)?;
                for &(normal, d) in planes {
                    if !span.affine_within(world, normal, d, slack) {
                        return Some(false);
                    }
                }
                for &(origin, axis, radius, z_min, z_max) in cylinders {
                    let law = RoundLaw {
                        r_min: radius,
                        slope: 0.0,
                        z_min: 0.0,
                    };
                    if !span.affine_within(origin, axis, z_max, slack)
                        || !span.affine_within(origin, -axis, -z_min, slack)
                        || !span.within_round(origin, axis, law, slack)
                    {
                        return Some(false);
                    }
                }
                for &(origin, axis, z_min, z_max, r_min, r_max) in cones {
                    if !span.affine_within(origin, axis, z_max, slack)
                        || !span.affine_within(origin, -axis, -z_min, slack)
                    {
                        return Some(false);
                    }
                    // The cone's radius at a point `q` relative to its apex
                    // is `r_min + slope · (axis · q − z_min)`, affine in the
                    // point, as the classifier interpolates it. The excess
                    // is read against it point by point, never as the edge's
                    // largest radius less its least allowed one, which a
                    // generator running from one rim to the other would fail
                    // although it lies on the cone.
                    let law = cone_round_law(z_min, z_max, r_min, r_max, tol);
                    if !span.within_round(origin, axis, law, slack) {
                        return Some(false);
                    }
                }
            }
        }
    }
    Some(true)
}

/// The rounding allowance of every computed excess, relative to the
/// magnitudes it is computed from. Each excess is a chain of a few dozen
/// correctly rounded operations (differences, dot products, a square root,
/// `sin` and `cos` within an ulp or two), each of relative error at most
/// `ε / 2`, so `64 ε` of the sum of the magnitudes involved bounds it with
/// room to spare.
const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// An absolute allowance for underflow, added to every rounding allowance.
/// Below `1.5e-154` a square leaves the normal range and keeps only an
/// absolute accuracy of `2⁻¹⁰⁷⁴`, so a norm or a product of such values can
/// lose all its relative accuracy (a radius of `5e-163` squares to zero).
/// The absolute error that leaves in any quantity here stays below `1e-160`;
/// `1e-150` bounds it with room to spare and is far below any slack a
/// modelling tolerance gives, so it changes no decision at ordinary scales
/// and refuses every one a slack below it cannot support.
const UNDERFLOW: f64 = 1e-150;

/// The largest magnitude of any coordinate, radius, axial limit, offset or
/// semi-axis the containment bounds accept, and the inverse of the least
/// slack. Outside it a bound is not proven and the model is declined.
///
/// [`ROUNDING`] and [`UNDERFLOW`] are proven over this domain only. With
/// every magnitude at most `1e100`, a cone's slope at most [`MAX_SLOPE`] and
/// the slack at least `1e-100`, no product the bounds form overflows (none
/// exceeds `1e213`). An underflowed operation's absolute error,
/// `2⁻¹⁰⁷⁵`, is amplified at most by a slope and an allowed radius
/// (`1e6 · 1e107`), and by a square root to `1e-160`, so it stays below
/// `UNDERFLOW` and far below any slack the domain admits. A model never
/// comes near the edges: the default slack is `1e-6`, parts are smaller
/// than `1e9`, and a cone's half-angle is below 89.9999°.
const DOMAIN: f64 = 1e100;

/// The steepest cone slope (`tan` of the half-angle) the containment bounds
/// accept: about 89.99994°, beyond which a cone is a plane to every model.
const MAX_SLOPE: f64 = 1e6;

fn magnitude_in_domain(x: f64) -> bool {
    x.abs() <= DOMAIN
}

fn point_in_domain(p: Point3) -> bool {
    magnitude_in_domain(p.x()) && magnitude_in_domain(p.y()) && magnitude_in_domain(p.z())
}

fn vector_in_domain(v: Vec3) -> bool {
    magnitude_in_domain(v.x()) && magnitude_in_domain(v.y()) && magnitude_in_domain(v.z())
}

fn slack_in_domain(slack: f64) -> bool {
    (1.0 / DOMAIN..=DOMAIN).contains(&slack)
}

/// A round constraint's allowed radius at a point `q` relative to its origin:
/// `r_min + slope · (axis · q − z_min)` (a cylinder's `(R, 0, 0)`).
#[derive(Clone, Copy)]
struct RoundLaw {
    r_min: f64,
    slope: f64,
    z_min: f64,
}

/// The law the containment proof reads a cone constraint by: the model's
/// own radius ([`cone_expected_radius`]) as an affine function of the axial
/// coordinate. A cone shorter than the linear tolerance is read at its rims'
/// midpoint, as the model reads it, not at `r_min`; a non-finite rim radius
/// leaves the law outside [`DOMAIN`].
fn cone_round_law(z_min: f64, z_max: f64, r_min: f64, r_max: f64, tol: Tolerance) -> RoundLaw {
    let dz = z_max - z_min;
    if dz.abs() > tol.linear {
        RoundLaw {
            r_min,
            slope: (r_max - r_min) / dz,
            z_min,
        }
    } else {
        RoundLaw {
            r_min: r_min + 0.5 * (r_max - r_min),
            slope: 0.0,
            z_min,
        }
    }
}

impl RoundLaw {
    /// Whether the law lies in the domain [`DOMAIN`] proves the bounds for.
    fn in_domain(self) -> bool {
        magnitude_in_domain(self.r_min)
            && magnitude_in_domain(self.z_min)
            && self.slope.abs() <= MAX_SLOPE
    }

    fn at(self, axial: f64) -> f64 {
        self.slope.mul_add(axial - self.z_min, self.r_min)
    }

    /// The magnitudes `at(axial)` is computed from, for `|axial| ≤ reach`.
    fn magnitude(self, reach: f64) -> f64 {
        self.slope
            .abs()
            .mul_add(reach + self.z_min.abs(), self.r_min.abs())
    }
}

/// The distance of `q` from the line through the origin along `axis`, as
/// the classifier computes it, with the axial coordinate.
fn radial_and_axial(q: Vec3, axis: Vec3) -> (f64, f64) {
    let axial = q.dot(axis);
    ((q - axis * axial).length(), axial)
}

fn local(p: Point3, origin: Point3) -> Vec3 {
    let d = p - origin;
    Vec3::new(d.x(), d.y(), d.z())
}

/// An edge read for upper bounds of convex functions over it.
enum EdgeSpan {
    /// A segment, or a polygon whose convex hull holds the curve (a NURBS
    /// curve's control points with positive weights).
    Hull(Vec<Point3>),
    /// The arc `center + a·cos t·u + b·sin t·v` over `t ∈ [t0, t1]`.
    Conic {
        center: Point3,
        u: Vec3,
        v: Vec3,
        a: f64,
        b: f64,
        t0: f64,
        t1: f64,
    },
}

impl EdgeSpan {
    fn read(topo: &Topology, edge: &remus_topology::edge::Edge) -> Option<Self> {
        use remus_topology::edge::EdgeCurve;
        let start = topo.vertex(edge.start()).ok()?.point();
        let end = topo.vertex(edge.end()).ok()?.point();
        // The stored trim is the edge's parameter authority (RFC 0002); an
        // edge without one declines the model. Checked before ordering:
        // `min` and `max` drop a NaN.
        let (t0, t1) = edge.strict_domain().ok()?;
        if !(t0.is_finite() && t1.is_finite()) {
            return None;
        }
        let (t0, t1) = (t0.min(t1), t0.max(t1));
        Some(match edge.curve() {
            EdgeCurve::Line => Self::Hull(vec![start, end]),
            EdgeCurve::Circle(c) => Self::Conic {
                center: c.center(),
                u: c.u_axis(),
                v: c.v_axis(),
                a: c.radius(),
                b: c.radius(),
                t0,
                t1,
            },
            EdgeCurve::Ellipse(e) => Self::Conic {
                center: e.center(),
                u: e.u_axis(),
                v: e.v_axis(),
                a: e.semi_major(),
                b: e.semi_minor(),
                t0,
                t1,
            },
            EdgeCurve::NurbsCurve(nurbs) => {
                if !nurbs.weights().iter().all(|&w| w > 0.0) {
                    return None;
                }
                Self::Hull(nurbs.control_points().to_vec())
            }
            EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::PerpendicularCylinderSection(_) => return None,
        })
    }

    /// Whether the edge lies in the domain [`DOMAIN`] proves the bounds for.
    fn in_domain(&self) -> bool {
        match self {
            Self::Hull(points) => points.iter().all(|&p| point_in_domain(p)),
            Self::Conic {
                center,
                u,
                v,
                a,
                b,
                t0,
                t1,
            } => {
                point_in_domain(*center)
                    && vector_in_domain(*u)
                    && vector_in_domain(*v)
                    && magnitude_in_domain(*a)
                    && magnitude_in_domain(*b)
                    && t0.is_finite()
                    && t1.is_finite()
            }
        }
    }

    /// Whether `direction · (p − origin) − offset ≤ slack` over the edge,
    /// rounding included. A segment is read at its ends, a control polygon
    /// at its points (an upper bound: the excess is affine), a conic arc by
    /// the trigonometric maximum over its span.
    fn affine_within(&self, origin: Point3, direction: Vec3, offset: f64, slack: f64) -> bool {
        if !(slack_in_domain(slack)
            && point_in_domain(origin)
            && vector_in_domain(direction)
            && magnitude_in_domain(offset)
            && self.in_domain())
        {
            return false;
        }
        let scale = direction.length();
        match self {
            Self::Hull(points) => points.iter().all(|&p| {
                let q = local(p, origin);
                let value = direction.dot(q) - offset;
                ROUNDING.mul_add(scale.mul_add(q.length(), offset.abs()), value) + UNDERFLOW
                    <= slack
            }),
            Self::Conic {
                center,
                u,
                v,
                a,
                b,
                t0,
                t1,
            } => {
                let q0 = local(*center, origin);
                let peak = trig_affine_max(
                    direction.dot(q0) - offset,
                    a * direction.dot(*u),
                    b * direction.dot(*v),
                    *t0,
                    *t1,
                );
                let magnitude = scale.mul_add(q0.length() + a + b, offset.abs());
                ROUNDING.mul_add(magnitude, peak) + UNDERFLOW <= slack
            }
        }
    }

    /// Whether every point `p` of the edge lies within `slack` of the round
    /// constraint `law` about the axis through `origin` along the unit
    /// `axis`, rounding included: `|q − axis line| ≤ law(axis · q) + slack`
    /// for `q = p − origin`. `false` when that is not proven.
    ///
    /// The excess `|q − axis line| − law(axis · q)` is convex in `q`. On a
    /// hull it is largest at a hull point (exact for a segment, an upper
    /// bound for a control polygon). On a conic it is read by
    /// [`conic_within_round`].
    fn within_round(&self, origin: Point3, axis: Vec3, law: RoundLaw, slack: f64) -> bool {
        if !(slack_in_domain(slack)
            && point_in_domain(origin)
            && vector_in_domain(axis)
            && law.in_domain()
            && self.in_domain())
        {
            return false;
        }
        match self {
            Self::Hull(points) => points.iter().all(|&p| {
                let q = local(p, origin);
                let (radial, axial) = radial_and_axial(q, axis);
                let reach = q.length();
                let error = ROUNDING.mul_add(reach + law.magnitude(reach), UNDERFLOW);
                radial - law.at(axial) + error <= slack
            }),
            Self::Conic { .. } => conic_within_round(self, origin, axis, law, slack),
        }
    }
}

/// An upper bound of `base + alpha·cos t + beta·sin t` over `[t0, t1]`:
/// the amplitude's peak when a peak may lie in the span, else the larger
/// end.
///
/// The first peak at or after `t0` is placed in floating point, off by up
/// to a few roundings of `|t0| + |peak| + 2π` (and by `TAU`'s own error per
/// turn counted), and the turn count can round to its neighbour. So the
/// ends alone are read only when the placed peak lies clear of the span by
/// a margin over that error on both sides: past `t1`, and its previous turn
/// before `t0`. On an ordinary trim the margin is a few `1e-15`; on a trim
/// stored a quadrillion radians out it exceeds a turn, and the peak is
/// always taken (`2⁻⁵²·1.4e16 ≈ 3`: there the parameter cannot place it).
fn trig_affine_max(base: f64, alpha: f64, beta: f64, t0: f64, t1: f64) -> f64 {
    let at = |t: f64| base + alpha.mul_add(t.cos(), beta * t.sin());
    let peak = beta.atan2(alpha);
    let turn = std::f64::consts::TAU;
    let reached = peak + turn * ((t0 - peak) / turn).ceil();
    let margin = 16.0 * f64::EPSILON * (t0.abs() + t1.abs() + peak.abs() + turn);
    if reached <= t1 + margin || reached - turn >= t0 - margin {
        base + alpha.hypot(beta)
    } else {
        at(t0).max(at(t1))
    }
}

/// Grid intervals a conic's round test starts from, and the most samples it
/// takes, bisecting the intervals it cannot decide, before it leaves the
/// test unproven.
const ROUND_GRID: (usize, usize) = (16, 4096);

/// [`EdgeSpan::within_round`] on the conic arc `q(t) = q0 + a·cos t·u +
/// b·sin t·v` (`q0 = c − origin`), `t ∈ [t0, t1]`.
///
/// First a closed-form bound: with `x = a·⊥u` and `y = b·⊥v` (`⊥` the part
/// across the axis), `|⊥q(t)| ≤ |⊥q0| + σ`, `σ` the largest singular value
/// of `[x y]`, and the allowed radius is at least its value at `q0` less the
/// amplitude of its `cos t`, `sin t` part. An arc on its own constraint (a
/// rim on its cylinder, coaxial or oblique, or a circle normal to a cone's
/// axis) passes here.
///
/// Otherwise the arc is sampled. Each sample computes the excess
/// `f(t) = |⊥q(t)| − r(t)` from the point itself (never from an expanded
/// polynomial, whose coefficients cancel), within a rounding allowance `E`;
/// a sample with `f − E > slack` refuses outright. Between samples the test
/// reads `g(t) = |⊥q(t)|² − (r(t) + slack)²`, a trigonometric polynomial of
/// degree two, so `|g''| ≤ M = |C1| + |S1| + 4(|C2| + |S2|)`, the
/// coefficients' own rounding allowances added to `M`. An interval `h` wide
/// whose end samples bound `g` from above by `G` is proven when
/// `G + M h² / 8 ≤ 0` (linear interpolation's error); an undecided one is
/// bisected, within the sample budget of [`ROUND_GRID`], and the test is
/// refused when the budget runs out. `r + slack ≥ 0` is checked over the
/// arc first, so `g ≤ 0` is the excess test.
#[allow(clippy::many_single_char_names, clippy::too_many_lines)]
fn conic_within_round(
    span: &EdgeSpan,
    origin: Point3,
    axis: Vec3,
    law: RoundLaw,
    slack: f64,
) -> bool {
    let EdgeSpan::Conic {
        center,
        u,
        v,
        a,
        b,
        t0,
        t1,
    } = *span
    else {
        return false;
    };
    let perp = |w: Vec3| w - axis * w.dot(axis);
    let q0 = local(center, origin);
    let reach = q0.length() + a + b;
    let error = ROUNDING.mul_add(reach + law.magnitude(reach), UNDERFLOW);
    let (pc, x, y) = (perp(q0), perp(u) * a, perp(v) * b);
    let (xx, yy, xy) = (x.dot(x), y.dot(y), x.dot(y));
    let sigma = (0.5 * (xx + yy) + (0.5 * (xx - yy)).hypot(xy)).sqrt();
    // r(t) = r0 + k1 cos t + k2 sin t.
    let r0 = law.at(q0.dot(axis));
    let (k1, k2) = (law.slope * a * u.dot(axis), law.slope * b * v.dot(axis));
    if pc.length() + sigma - (r0 - k1.hypot(k2)) + error <= slack {
        return true;
    }
    // The allowed radius plus slack is non-negative over the arc.
    if -trig_affine_max(-r0, -k1, -k2, t0, t1) + slack - error < 0.0 {
        return false;
    }
    let big_r = r0 + slack;
    let c1 = 2.0 * (pc.dot(x) - big_r * k1);
    let s1 = 2.0 * (pc.dot(y) - big_r * k2);
    let c2 = 0.5 * ((xx - yy) - (k1 * k1 - k2 * k2));
    let s2 = xy - k1 * k2;
    let (pl, xl, yl) = (pc.length(), xx.sqrt(), yy.sqrt());
    let masses = 2.0 * (pl * xl + big_r.abs() * k1.abs())
        + 2.0 * (pl * yl + big_r.abs() * k2.abs())
        + 4.0 * (0.5 * (xx + yy + k1 * k1 + k2 * k2) + xl * yl + (k1 * k2).abs());
    let bound = ROUNDING.mul_add(
        masses + reach * reach,
        c1.abs() + s1.abs() + 4.0 * (c2.abs() + s2.abs()),
    ) + UNDERFLOW;
    // The excess at a sample, from the point itself, and an upper bound of
    // `g` there; `None` when the sample is certainly out.
    let sample = |t: f64| -> Option<f64> {
        let (sin, cos) = t.sin_cos();
        let q = q0 + u * (a * cos) + v * (b * sin);
        let (radial, axial) = radial_and_axial(q, axis);
        let r = law.at(axial);
        let excess = radial - r;
        if excess - error > slack {
            return None;
        }
        let over = excess + error - slack;
        let sum = radial + r + slack;
        let g = if over <= 0.0 {
            over * (sum - error).max(0.0)
        } else {
            over * (sum + error)
        };
        Some(4.0f64.mul_add(f64::EPSILON * g.abs(), g))
    };
    let (first, cap) = ROUND_GRID;
    #[allow(clippy::cast_precision_loss)]
    let h = (t1 - t0) / first as f64;
    let mut pending: Vec<(f64, f64, f64, f64)> = Vec::with_capacity(first);
    let Some(g0) = sample(t0) else {
        return false;
    };
    let mut previous = (t0, g0);
    for step in 1..=first {
        #[allow(clippy::cast_precision_loss)]
        let t = if step == first {
            t1
        } else {
            h.mul_add(step as f64, t0)
        };
        let Some(value) = sample(t) else {
            return false;
        };
        pending.push((previous.0, previous.1, t, value));
        previous = (t, value);
    }
    let mut evaluations = first + 1;
    while let Some((ta, ga, tb, gb)) = pending.pop() {
        let width = tb - ta;
        let curvature = bound * width * width / 8.0;
        if ga.max(gb) + 4.0f64.mul_add(f64::EPSILON * curvature, curvature) <= 0.0 {
            continue;
        }
        if evaluations >= cap {
            return false;
        }
        let tm = 0.5 * (ta + tb);
        let Some(gm) = sample(tm) else {
            return false;
        };
        evaluations += 1;
        pending.push((ta, ga, tm, gm));
        pending.push((tm, gm, tb, gb));
    }
    true
}

/// Compute axial extent (z_min, z_max) of a wire's vertices along an axis.
fn wire_axial_extent(
    topo: &Topology,
    wire: &remus_topology::wire::Wire,
    origin: Vec3,
    axis: Vec3,
) -> Option<(f64, f64)> {
    let mut z_min = f64::INFINITY;
    let mut z_max = f64::NEG_INFINITY;
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        for vid in [edge.start(), edge.end()] {
            let v = topo.vertex(vid).ok()?;
            let diff = v.point() - Point3::new(origin.x(), origin.y(), origin.z());
            let diff_v = Vec3::new(diff.x(), diff.y(), diff.z());
            let z = diff_v.dot(axis);
            z_min = z_min.min(z);
            z_max = z_max.max(z);
        }
    }
    if z_min.is_finite() && z_max.is_finite() {
        Some((z_min, z_max))
    } else {
        None
    }
}

/// Compute axial extent + radius range for a cone face's wire.
fn wire_cone_extent(
    topo: &Topology,
    wire: &remus_topology::wire::Wire,
    apex: Vec3,
    axis: Vec3,
) -> Option<(f64, f64, f64, f64)> {
    let mut z_min = f64::INFINITY;
    let mut z_max = f64::NEG_INFINITY;
    let mut r_at_zmin = 0.0_f64;
    let mut r_at_zmax = 0.0_f64;
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        for vid in [edge.start(), edge.end()] {
            let v = topo.vertex(vid).ok()?;
            let diff = v.point() - Point3::new(apex.x(), apex.y(), apex.z());
            let diff_v = Vec3::new(diff.x(), diff.y(), diff.z());
            let z = diff_v.dot(axis);
            let projected = axis * z;
            let radial = diff_v - projected;
            let r = radial.length();
            if z < z_min {
                z_min = z;
                r_at_zmin = r;
            }
            if z > z_max {
                z_max = z;
                r_at_zmax = r;
            }
        }
    }
    if z_min.is_finite() && z_max.is_finite() {
        Some((z_min, z_max, r_at_zmin, r_at_zmax))
    } else {
        None
    }
}

#[cfg(test)]
mod pipe_guard_tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use remus_math::curves::Circle3D;
    use remus_math::surfaces::CylindricalSurface;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::Face;
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    /// Build a single-corner solid: one cylinder lateral face (radius 4 at the
    /// origin, axis +Z, z in [0, 10]) plus top/bottom cap planes. When
    /// `far_corner` is true the cap wires also include a vertex at (80, 80)
    /// — far beyond the radius — modelling a corner FILLET (the cylinder is one
    /// rounded corner of a much larger prism, not a full bore). When false the
    /// cap wires stay within the radius (a genuine narrow pillar).
    fn make_corner_cyl_solid(topo: &mut Topology, far_corner: bool) -> SolidId {
        let r = 4.0;
        let z0 = 0.0;
        let z1 = 10.0;
        // Cylinder arc endpoints on the radius-r circle.
        let a_bot = topo.add_vertex(Vertex::new(Point3::new(r, 0.0, z0), 1e-7));
        let b_bot = topo.add_vertex(Vertex::new(Point3::new(0.0, r, z0), 1e-7));
        let a_top = topo.add_vertex(Vertex::new(Point3::new(r, 0.0, z1), 1e-7));
        let b_top = topo.add_vertex(Vertex::new(Point3::new(0.0, r, z1), 1e-7));
        // Optional far corner vertex (the rest of the prism).
        let far_bot = topo.add_vertex(Vertex::new(Point3::new(80.0, 80.0, z0), 1e-7));
        let far_top = topo.add_vertex(Vertex::new(Point3::new(80.0, 80.0, z1), 1e-7));

        let circ_bot =
            Circle3D::new(Point3::new(0.0, 0.0, z0), Vec3::new(0.0, 0.0, 1.0), r).unwrap();
        let circ_top =
            Circle3D::new(Point3::new(0.0, 0.0, z1), Vec3::new(0.0, 0.0, 1.0), r).unwrap();
        let arc_bot = topo.add_edge(Edge::new(a_bot, b_bot, EdgeCurve::Circle(circ_bot)));
        let arc_top = topo.add_edge(Edge::new(a_top, b_top, EdgeCurve::Circle(circ_top)));
        let seam_a = topo.add_edge(Edge::new(a_bot, a_top, EdgeCurve::Line));
        let seam_b = topo.add_edge(Edge::new(b_bot, b_top, EdgeCurve::Line));

        let cyl = CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), r)
            .unwrap();
        let cyl_wire = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(arc_bot, true),
                    OrientedEdge::new(seam_b, true),
                    OrientedEdge::new(arc_top, false),
                    OrientedEdge::new(seam_a, false),
                ],
                true,
            )
            .unwrap(),
        );
        let cyl_face = topo.add_face(Face::new(cyl_wire, vec![], FaceSurface::Cylinder(cyl)));

        // Cap planes perpendicular to the axis. The outer wires carry the arc
        // endpoints and (optionally) the far corner vertex.
        let cap_wire = |topo: &mut Topology, va, vb, vfar| {
            let e_arc = topo.add_edge(Edge::new(va, vb, EdgeCurve::Line));
            if far_corner {
                let e1 = topo.add_edge(Edge::new(vb, vfar, EdgeCurve::Line));
                let e2 = topo.add_edge(Edge::new(vfar, va, EdgeCurve::Line));
                topo.add_wire(
                    Wire::new(
                        vec![
                            OrientedEdge::new(e_arc, true),
                            OrientedEdge::new(e1, true),
                            OrientedEdge::new(e2, true),
                        ],
                        true,
                    )
                    .unwrap(),
                )
            } else {
                let e_back = topo.add_edge(Edge::new(vb, va, EdgeCurve::Line));
                topo.add_wire(
                    Wire::new(
                        vec![
                            OrientedEdge::new(e_arc, true),
                            OrientedEdge::new(e_back, true),
                        ],
                        true,
                    )
                    .unwrap(),
                )
            }
        };
        let w_bot = cap_wire(topo, a_bot, b_bot, far_bot);
        let w_top = cap_wire(topo, a_top, b_top, far_top);
        let f_bot = topo.add_face(Face::new(
            w_bot,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, -1.0),
                d: -z0,
            },
        ));
        let f_top = topo.add_face(Face::new(
            w_top,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: z1,
            },
        ));

        let shell = topo.add_shell(Shell::new(vec![cyl_face, f_bot, f_top]).unwrap());
        topo.add_solid(Solid::new(shell, vec![]))
    }

    #[test]
    fn fillet_corner_cylinder_rejects_pipe_classifier() {
        let mut topo = Topology::new();
        let solid = make_corner_cyl_solid(&mut topo, true);
        // The cap wires reach (80,80), far beyond the radius-4 cylinder. A
        // `Cylinder` (pipe) classifier would call those points Outside, so the
        // pipe-validity guard must reject it and force ray-cast fallback.
        let c = try_build_analytic_classifier(&topo, solid);
        assert!(
            !matches!(c, Some(AnalyticClassifier::Cylinder { .. })),
            "fillet-corner cylinder must NOT build a pipe Cylinder classifier"
        );
    }

    #[test]
    fn genuine_narrow_pillar_still_builds_cylinder_classifier() {
        let mut topo = Topology::new();
        let solid = make_corner_cyl_solid(&mut topo, false);
        // Every cap vertex lies on the radius-4 circle — the pipe model IS valid
        // here, so the guard must not over-fire.
        let c = try_build_analytic_classifier(&topo, solid);
        assert!(
            matches!(c, Some(AnalyticClassifier::Cylinder { .. })),
            "a genuine within-radius pillar should still build a Cylinder classifier; got {:?}",
            c.map(|_| "non-cylinder")
        );
    }
}

#[cfg(test)]
mod carrier_agreement_tests {
    //! Pipe models on walls split into two half turns on carriers that agree
    //! to the angular tolerance but not over the solid: a long cylinder and a
    //! frustum whose `+x` half lies on a carrier turned `10⁻⁶` about `y`
    //! (review of #2062). The `+x` half then bulges past the other carrier,
    //! and a point in the bulge, inside the solid, read Outside on the first
    //! carrier's model. With no turn the walls share one carrier and keep
    //! their pipe models. The re-check's cases, which the extent bounds of
    //! the first fix missed, are here too: a cylinder of radius `10⁶` whose
    //! tilted cross-section widens, a steep cone whose turn is read at a fixed
    //! height, and a flat cone whose oblique cap rises more than its rim
    //! vertex shows. Carriers now must be the same numbers and caps normal to
    //! the axis to within a few ulps.

    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use remus_math::curves::{Circle3D, Ellipse3D};
    use remus_math::surfaces::{ConicalSurface, CylindricalSurface};
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::Face;
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    const TURN: f64 = 1e-6;

    /// The `z` axis turned by `angle` about `y`, toward `+x`.
    fn turned_axis(angle: f64) -> Vec3 {
        Vec3::new(angle.sin(), 0.0, angle.cos())
    }

    /// A round wall between the rims of radius `r0` at `z0` and `r1` at
    /// `z1`, split at `y = ±r` into the `+x` half on `positive` and the `−x`
    /// half on `negative`, capped by the planes `z = z0` and `z = z1`. The
    /// `−x` half's face comes first, so a model built on the first carrier
    /// is `negative`'s and the `+x` half's bulge lies outside it.
    fn split_wall(
        topo: &mut Topology,
        (z0, r0): (f64, f64),
        (z1, r1): (f64, f64),
        positive: FaceSurface,
        negative: FaceSurface,
    ) -> SolidId {
        let point = |topo: &mut Topology, y: f64, z: f64| {
            topo.add_vertex(Vertex::new(Point3::new(0.0, y, z), 1e-7))
        };
        let (a0, b0) = (point(topo, -r0, z0), point(topo, r0, z0));
        let (a1, b1) = (point(topo, -r1, z1), point(topo, r1, z1));
        // A half rim from `from` round `+x` (reference `−y`) or `−x`
        // (reference `+y`) to `to`.
        let arc = |topo: &mut Topology, from, to, z: f64, r: f64, reference: f64| {
            let circle = Circle3D::new_with_ref(
                Point3::new(0.0, 0.0, z),
                Vec3::new(0.0, 0.0, 1.0),
                r,
                Vec3::new(0.0, reference, 0.0),
            )
            .unwrap();
            let mut edge = Edge::new(from, to, EdgeCurve::Circle(circle));
            edge.set_trim(Some((0.0, std::f64::consts::PI)));
            topo.add_edge(edge)
        };
        let pos_low = arc(topo, a0, b0, z0, r0, -1.0);
        let neg_low = arc(topo, b0, a0, z0, r0, 1.0);
        let pos_high = arc(topo, a1, b1, z1, r1, -1.0);
        let neg_high = arc(topo, b1, a1, z1, r1, 1.0);
        let seam_a = topo.add_edge(Edge::new(a0, a1, EdgeCurve::Line));
        let seam_b = topo.add_edge(Edge::new(b0, b1, EdgeCurve::Line));
        let wire = |topo: &mut Topology, edges: &[(remus_topology::edge::EdgeId, bool)]| {
            topo.add_wire(
                Wire::new(
                    edges
                        .iter()
                        .map(|&(edge, forward)| OrientedEdge::new(edge, forward))
                        .collect(),
                    true,
                )
                .unwrap(),
            )
        };
        let pos = wire(
            topo,
            &[
                (pos_low, true),
                (seam_b, true),
                (pos_high, false),
                (seam_a, false),
            ],
        );
        let neg = wire(
            topo,
            &[
                (neg_low, true),
                (seam_a, true),
                (neg_high, false),
                (seam_b, false),
            ],
        );
        let bottom = wire(topo, &[(pos_low, true), (neg_low, true)]);
        let top = wire(topo, &[(pos_high, true), (neg_high, true)]);
        let faces = vec![
            topo.add_face(Face::new(neg, vec![], negative)),
            topo.add_face(Face::new(pos, vec![], positive)),
            topo.add_face(Face::new(
                bottom,
                vec![],
                FaceSurface::Plane {
                    normal: Vec3::new(0.0, 0.0, -1.0),
                    d: -z0,
                },
            )),
            topo.add_face(Face::new(
                top,
                vec![],
                FaceSurface::Plane {
                    normal: Vec3::new(0.0, 0.0, 1.0),
                    d: z1,
                },
            )),
        ];
        let shell = topo.add_shell(Shell::new(faces).unwrap());
        topo.add_solid(Solid::new(shell, vec![]))
    }

    /// A cylinder of radius 2 from `z = 0` to `z = 100` (times `s`) whose
    /// `+x` half lies on the cylinder turned by `turn` about the origin.
    fn long_cylinder(topo: &mut Topology, s: f64, turn: f64) -> SolidId {
        let carrier = |axis| {
            FaceSurface::Cylinder(
                CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), axis, 2.0 * s).unwrap(),
            )
        };
        split_wall(
            topo,
            (0.0, 2.0 * s),
            (100.0 * s, 2.0 * s),
            carrier(turned_axis(turn)),
            carrier(turned_axis(0.0)),
        )
    }

    /// The 45° frustum `r = z` from `z = 10` to `z = 20` (times `s`) whose
    /// `+x` half lies on the cone turned by `turn` about its apex.
    fn frustum(topo: &mut Topology, s: f64, turn: f64) -> SolidId {
        sloped_frustum(topo, turn, 1.0, (10.0 * s, 20.0 * s))
    }

    /// The frustum `r = slope · z` between the heights `z0` and `z1` whose
    /// `+x` half lies on the cone turned by `turn` about its apex.
    fn sloped_frustum(topo: &mut Topology, turn: f64, slope: f64, (z0, z1): (f64, f64)) -> SolidId {
        // The half-angle is measured from the radial plane: `r = z / tan`.
        let carrier = |axis| {
            FaceSurface::Cone(
                ConicalSurface::new(Point3::new(0.0, 0.0, 0.0), axis, slope.recip().atan())
                    .unwrap(),
            )
        };
        split_wall(
            topo,
            (z0, slope * z0),
            (z1, slope * z1),
            carrier(turned_axis(turn)),
            carrier(turned_axis(0.0)),
        )
    }

    /// The turned half's surface at `z = 50 s` runs at `x = 2s + 50 s·10⁻⁶`;
    /// `(2s + 25 s·10⁻⁶, 0, 50 s)` is inside it, outside the first carrier.
    #[test]
    fn cylinder_halves_turned_apart_decline_the_pipe_model() {
        for s in [1.0, 10.0, 1e3] {
            let mut topo = Topology::new();
            let solid = long_cylinder(&mut topo, s, TURN);
            let model = try_build_analytic_classifier(&topo, solid);
            assert!(
                !matches!(model, Some(AnalyticClassifier::Cylinder { .. })),
                "scale {s}: the pipe model was built on one half's carrier"
            );
            let bulge = Point3::new(2.0 * s + 25e-6 * s, 0.0, 50.0 * s);
            assert_ne!(
                classify_analytic(&topo, solid, bulge),
                Some(FaceClass::Outside),
                "scale {s}"
            );
            let mut topo = Topology::new();
            let solid = long_cylinder(&mut topo, s, 0.0);
            assert!(
                matches!(
                    try_build_analytic_classifier(&topo, solid),
                    Some(AnalyticClassifier::Cylinder { .. })
                ),
                "scale {s}: one carrier must keep the pipe model"
            );
        }
    }

    /// Two cylinders of radius `10⁶` about axes `10⁻⁶` apart, walls joined
    /// between `z = 0.01` and `0.02`, the upright carrier first. The turned
    /// cylinder's horizontal section is an ellipse `r / cos 10⁻⁶` wide, so at
    /// `z = 0.015` its `+x` wall stands `5.15·10⁻⁷` out; the first fix's
    /// bound read `2·10⁻⁸` and the pipe model read `(10⁶ + 3·10⁻⁷, 0,
    /// 0.015)`, inside the turned half, Outside.
    #[test]
    fn wide_cylinder_halves_turned_apart_decline_the_pipe_model() {
        let mut topo = Topology::new();
        let carrier = |axis| {
            FaceSurface::Cylinder(
                CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), axis, 1e6).unwrap(),
            )
        };
        let solid = split_wall(
            &mut topo,
            (0.01, 1e6),
            (0.02, 1e6),
            carrier(turned_axis(TURN)),
            carrier(turned_axis(0.0)),
        );
        assert!(!matches!(
            try_build_analytic_classifier(&topo, solid),
            Some(AnalyticClassifier::Cylinder { .. })
        ));
        assert_ne!(
            classify_analytic(&topo, solid, Point3::new(1e6 + 3e-7, 0.0, 0.015)),
            Some(FaceClass::Outside)
        );
    }

    /// The cone `r = 10 z` between `z = 1` and `z = 2`, its `+x` half on the
    /// cone turned `3·10⁻⁹` about the apex. The turn moves the wall by
    /// `6·10⁻⁸` in space but `4.55·10⁻⁷` along the radius at a fixed height
    /// (the steep slope amplifies it); the first fix's bound read the former,
    /// and the frustum model read `(15.0000002, 0, 1.5)`, inside the turned
    /// half, Outside. The frustum model now declines. The convex model then
    /// took the solid, its rims within its old `10 · tol.linear` containment
    /// slack of both carriers, and read that point Outside (#2063) and the
    /// opposite half's `(−14.9999998, 0, 1.5)` too, outside the turned cone's
    /// constraint but inside the upright half. With the slack at the
    /// tolerance the convex model declines as well, and the point
    /// classifier's ray casting reads both Inside.
    #[test]
    fn steep_cone_halves_turned_apart_decline_the_frustum_model() {
        let mut topo = Topology::new();
        let solid = sloped_frustum(&mut topo, 3e-9, 10.0, (1.0, 2.0));
        let model = try_build_analytic_classifier(&topo, solid);
        assert!(model.is_none(), "neither the frustum nor the convex model");
        for x in [15.000_000_2, -14.999_999_8] {
            assert_eq!(
                crate::classifier::classify_point(&topo, solid, Point3::new(x, 0.0, 1.5)).unwrap(),
                FaceClass::Inside,
                "x = {x}"
            );
        }
    }

    /// A cylinder of radius 2 from `z = 0` to `z = 8·10⁻⁷`, its wall split at
    /// `z = 4·10⁻⁷` and the upper face's carrier origin `5·10⁻⁸` up its own
    /// axis (review of #2062). The carriers differ, so the pipe model
    /// declines; the convex model, whose old slack admitted both walls,
    /// read each face's axial range as a constraint and so read
    /// `(0, 0, 2·10⁻⁷)`, below the upper face's range, Outside. With the
    /// slack at the tolerance it declines and ray casting reads it Inside.
    #[test]
    fn split_wall_on_shifted_carriers_declines_the_convex_model() {
        let mut topo = Topology::new();
        let z = Vec3::new(0.0, 0.0, 1.0);
        let heights = [0.0, 4e-7, 8e-7];
        let vertices: Vec<_> = heights
            .iter()
            .map(|&h| topo.add_vertex(Vertex::new(Point3::new(2.0, 0.0, h), 1e-9)))
            .collect();
        let rims: Vec<_> = heights
            .iter()
            .zip(&vertices)
            .map(|(&h, &v)| {
                let circle = Circle3D::new_with_ref(
                    Point3::new(0.0, 0.0, h),
                    z,
                    2.0,
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap();
                let mut edge = Edge::new(v, v, EdgeCurve::Circle(circle));
                edge.set_trim(Some((0.0, std::f64::consts::TAU)));
                topo.add_edge(edge)
            })
            .collect();
        let seams = [
            topo.add_edge(Edge::new(vertices[0], vertices[1], EdgeCurve::Line)),
            topo.add_edge(Edge::new(vertices[1], vertices[2], EdgeCurve::Line)),
        ];
        let wire = |topo: &mut Topology, edges: &[(remus_topology::edge::EdgeId, bool)]| {
            topo.add_wire(
                Wire::new(
                    edges
                        .iter()
                        .map(|&(edge, forward)| OrientedEdge::new(edge, forward))
                        .collect(),
                    true,
                )
                .unwrap(),
            )
        };
        let mut faces = Vec::new();
        for (k, origin_z) in [(0, 0.0), (1, 5e-8)] {
            let w = wire(
                &mut topo,
                &[
                    (rims[k], true),
                    (seams[k], true),
                    (rims[k + 1], false),
                    (seams[k], false),
                ],
            );
            let carrier = CylindricalSurface::new(Point3::new(0.0, 0.0, origin_z), z, 2.0).unwrap();
            faces.push(topo.add_face(Face::new(w, vec![], FaceSurface::Cylinder(carrier))));
        }
        for (k, normal, d) in [(0, -1.0, 0.0), (2, 1.0, 8e-7)] {
            let w = wire(&mut topo, &[(rims[k], true)]);
            faces.push(topo.add_face(Face::new(
                w,
                vec![],
                FaceSurface::Plane {
                    normal: Vec3::new(0.0, 0.0, normal),
                    d,
                },
            )));
        }
        let shell = topo.add_shell(Shell::new(faces).unwrap());
        let solid = topo.add_solid(Solid::new(shell, vec![]));
        assert!(try_build_analytic_classifier(&topo, solid).is_none());
        assert_eq!(
            crate::classifier::classify_point(&topo, solid, Point3::new(0.0, 0.0, 2e-7)).unwrap(),
            FaceClass::Inside
        );
    }

    /// A cylinder of radius 2 about the axis through `(17179869182, 0, 0)`
    /// along `(1, 0, 1)`, capped exactly normal to it at `−1.5` and `+1`
    /// times `(1, 0, 1)` (re-check of #2062). The cap is aligned exactly,
    /// but its height read from world coordinates there rounds to
    /// `1.4142131805`, `2·10⁻⁷` short, and the model read
    /// `(17179869183, 0, 0.9999997)`, `2.12·10⁻⁷` inside the cap, Outside.
    /// The model now leaves points within its readings' rounding of the
    /// boundary undecided, and still decides points clear of it.
    #[test]
    fn far_exactly_aligned_cap_leaves_its_rounding_undecided() {
        let mut topo = Topology::new();
        let origin = Point3::new(17_179_869_182.0, 0.0, 0.0);
        let carrier = CylindricalSurface::new(origin, Vec3::new(1.0, 0.0, 1.0), 2.0).unwrap();
        let axis = carrier.axis();
        let step = Vec3::new(1.0, 0.0, 1.0);
        let up = Vec3::new(0.0, 1.0, 0.0);
        let centres = [origin + step * -1.5, origin + step];
        let vertices: Vec<_> = centres
            .iter()
            .map(|&c| topo.add_vertex(Vertex::new(c + up * 2.0, 1e-7)))
            .collect();
        let rims: Vec<_> = centres
            .iter()
            .zip(&vertices)
            .map(|(&c, &v)| {
                let circle = Circle3D::new_with_ref(c, axis, 2.0, up).unwrap();
                let mut edge = Edge::new(v, v, EdgeCurve::Circle(circle));
                edge.set_trim(Some((0.0, std::f64::consts::TAU)));
                topo.add_edge(edge)
            })
            .collect();
        let seam = topo.add_edge(Edge::new(vertices[0], vertices[1], EdgeCurve::Line));
        let wire = |topo: &mut Topology, edges: &[(remus_topology::edge::EdgeId, bool)]| {
            topo.add_wire(
                Wire::new(
                    edges
                        .iter()
                        .map(|&(edge, forward)| OrientedEdge::new(edge, forward))
                        .collect(),
                    true,
                )
                .unwrap(),
            )
        };
        let wall = wire(
            &mut topo,
            &[
                (rims[0], true),
                (seam, true),
                (rims[1], false),
                (seam, false),
            ],
        );
        let mut faces =
            vec![topo.add_face(Face::new(wall, vec![], FaceSurface::Cylinder(carrier)))];
        for (k, normal) in [(0, -axis), (1, axis)] {
            let w = wire(&mut topo, &[(rims[k], true)]);
            let c = centres[k];
            let d = normal.dot(Vec3::new(c.x(), c.y(), c.z()));
            faces.push(topo.add_face(Face::new(w, vec![], FaceSurface::Plane { normal, d })));
        }
        let shell = topo.add_shell(Shell::new(faces).unwrap());
        let solid = topo.add_solid(Solid::new(shell, vec![]));
        assert!(matches!(
            try_build_analytic_classifier(&topo, solid),
            Some(AnalyticClassifier::Cylinder { .. })
        ));
        assert_ne!(
            classify_analytic(
                &topo,
                solid,
                Point3::new(17_179_869_183.0, 0.0, 0.999_999_7)
            ),
            Some(FaceClass::Outside)
        );
        // Clear of the boundary, far points still decide.
        assert_eq!(
            classify_analytic(&topo, solid, origin + step * -0.25),
            Some(FaceClass::Inside)
        );
        assert_eq!(
            classify_analytic(&topo, solid, origin + step * 2.0),
            Some(FaceClass::Outside)
        );
        assert_eq!(
            classify_analytic(&topo, solid, origin + up * 3.0),
            Some(FaceClass::Outside)
        );
    }

    /// The flat cone `r = 10⁶ z` between the cap `z = 10⁻⁷` and the oblique
    /// cap `z = 3.6·10⁻⁷ + 2.5·10⁻⁷ x`, seamed along `+y` (its rim vertex at
    /// `x = 0`, radius 0.36). Read at that vertex the cap rises `9·10⁻⁸`,
    /// within the tolerance, but its elliptical rim reaches `x = 0.48`, where
    /// it rises `1.2·10⁻⁷`: the frustum model capped at `z = 3.6·10⁻⁷` read
    /// `(0.455, 0, 4.7·10⁻⁷)`, inside (the cap is at `4.7375·10⁻⁷` there and
    /// the cone's radius 0.47), Outside.
    #[test]
    fn flat_cone_under_an_oblique_cap_declines_the_frustum_model() {
        let (k, m, c, low) = (1e6_f64, 2.5e-7_f64, 3.6e-7_f64, 1e-7_f64);
        let mut topo = Topology::new();
        // The rim the plane `z − m x = c` cuts from `r = k z`: centred at
        // `x = k² m c / q`, `q = 1 − k² m²`, semi-axes `k c √(1 + m²) / q`
        // along `(1, 0, m)` and `k c / √q` along `y`.
        let q = 1.0 - (k * m).powi(2);
        let (xc, a, b) = (
            k * k * m * c / q,
            k * c * m.hypot(1.0) / q,
            k * c / q.sqrt(),
        );
        let ellipse = Ellipse3D::new_with_ref(
            Point3::new(xc, 0.0, c + m * xc),
            Vec3::new(-m, 0.0, 1.0),
            a,
            b,
            Vec3::new(1.0, 0.0, m),
        )
        .unwrap();
        // The rim's point on the seam `x = 0`, on the `+y` or `−y` side the
        // ellipse's frame puts at `t0`.
        let t0 = (k * c / b).atan2(-xc * m.hypot(1.0) / a);
        let top = ellipse.evaluate(t0);
        assert!(top.x().abs() < 1e-12 && (top.y().abs() - k * c).abs() < 1e-12);
        let side = top.y().signum();
        let top_vertex = topo.add_vertex(Vertex::new(top, 1e-9));
        let low_vertex = topo.add_vertex(Vertex::new(Point3::new(0.0, side * k * low, low), 1e-9));
        let circle = Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, low),
            Vec3::new(0.0, 0.0, 1.0),
            k * low,
            Vec3::new(0.0, side, 0.0),
        )
        .unwrap();
        let mut low_rim = Edge::new(low_vertex, low_vertex, EdgeCurve::Circle(circle));
        low_rim.set_trim(Some((0.0, std::f64::consts::TAU)));
        let low_rim = topo.add_edge(low_rim);
        let mut high_rim = Edge::new(top_vertex, top_vertex, EdgeCurve::Ellipse(ellipse));
        high_rim.set_trim(Some((t0, t0 + std::f64::consts::TAU)));
        let high_rim = topo.add_edge(high_rim);
        let seam = topo.add_edge(Edge::new(low_vertex, top_vertex, EdgeCurve::Line));
        let wire = |topo: &mut Topology, edges: &[(remus_topology::edge::EdgeId, bool)]| {
            topo.add_wire(
                Wire::new(
                    edges
                        .iter()
                        .map(|&(edge, forward)| OrientedEdge::new(edge, forward))
                        .collect(),
                    true,
                )
                .unwrap(),
            )
        };
        let side_wire = wire(
            &mut topo,
            &[
                (low_rim, true),
                (seam, true),
                (high_rim, false),
                (seam, false),
            ],
        );
        let cone = ConicalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            k.recip().atan(),
        )
        .unwrap();
        let wall = topo.add_face(Face::new(side_wire, vec![], FaceSurface::Cone(cone)));
        let bottom_wire = wire(&mut topo, &[(low_rim, true)]);
        let bottom = topo.add_face(Face::new(
            bottom_wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, -1.0),
                d: -low,
            },
        ));
        let top_wire = wire(&mut topo, &[(high_rim, true)]);
        let norm = m.hypot(1.0);
        let top_face = topo.add_face(Face::new(
            top_wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(-m / norm, 0.0, 1.0 / norm),
                d: c / norm,
            },
        ));
        let shell = topo.add_shell(Shell::new(vec![wall, bottom, top_face]).unwrap());
        let solid = topo.add_solid(Solid::new(shell, vec![]));
        assert!(!matches!(
            try_build_analytic_classifier(&topo, solid),
            Some(AnalyticClassifier::Cone { .. })
        ));
        assert_ne!(
            classify_analytic(&topo, solid, Point3::new(0.455, 0.0, 4.7e-7)),
            Some(FaceClass::Outside)
        );
    }

    /// The turned half's generator at `z = 15 s` runs at `x ≈ 15 s (1 + 2·10⁻⁶)`;
    /// `(15.000015 s, 0, 15 s)` is inside it, outside the first carrier.
    #[test]
    fn frustum_halves_turned_apart_decline_the_frustum_model() {
        for s in [1.0, 1e3] {
            let mut topo = Topology::new();
            let solid = frustum(&mut topo, s, TURN);
            let model = try_build_analytic_classifier(&topo, solid);
            assert!(
                !matches!(model, Some(AnalyticClassifier::Cone { .. })),
                "scale {s}: the frustum model was built on one half's carrier"
            );
            let bulge = Point3::new(15.000_015 * s, 0.0, 15.0 * s);
            assert_ne!(
                classify_analytic(&topo, solid, bulge),
                Some(FaceClass::Outside),
                "scale {s}"
            );
            let mut topo = Topology::new();
            let solid = frustum(&mut topo, s, 0.0);
            assert!(
                matches!(
                    try_build_analytic_classifier(&topo, solid),
                    Some(AnalyticClassifier::Cone { .. })
                ),
                "scale {s}: one carrier must keep the frustum model"
            );
        }
    }
}

#[cfg(test)]
mod convex_rounding_tests {
    //! The convex model's rounding allowance against the error a steep
    //! cone's reading can carry (re-check of #2062): the allowed radius is
    //! read at the point's axial position, so that position's rounding,
    //! about `ε` of the point's distance, is multiplied by the slope.

    use super::*;

    /// A cone constraint of slope `10⁴` (radius 10 to 20 over a height of
    /// `10⁻³`) read at a point `10³` out: the axial position rounds by up to
    /// `ε · 10³`, the radius by `10⁴` times that, which the allowance must
    /// cover. Without the slope factor it falls short. A shallow cone keeps
    /// the plain allowance.
    #[test]
    fn steep_cone_reading_is_covered() {
        let tol = Tolerance::default();
        let origin = Point3::new(1e3, 0.0, 0.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let point = Point3::new(1e3 + 15.0, 0.0, 5e-4);
        let norm = Vec3::new(point.x(), point.y(), point.z()).length();
        let steep = [(origin, z, 0.0, 1e-3, 10.0, 20.0)];
        let allowance = convex_rounding(point, &[], &[], &steep, tol);
        let radius_error = 1e4 * f64::EPSILON * (norm + 1e3);
        assert!(allowance >= radius_error, "{allowance} < {radius_error}");
        let without_slope = 4.0 * ROUNDING * (norm + 1e3 + 20.0 + 1e-3);
        assert!(without_slope < radius_error);
        let shallow = [(origin, z, 0.0, 10.0, 10.0, 20.0)];
        let plain = convex_rounding(point, &[], &[], &shallow, tol);
        assert!(plain <= 2.0 * 4.0 * ROUNDING * (norm + 1e3 + 20.0 + 10.0));
    }
}

#[cfg(test)]
mod round_bound_tests {
    //! The constraints' edge bounds against closed-form edges: a cone's seam
    //! generator running rim to rim, an oblique ellipse rim on a cylinder,
    //! circle arcs bulging past a cylinder (also between samples), at three
    //! scales; and the review's reproducers, which must never be accepted: a
    //! huge circle whose arc leaves the cylinder by more than the slack, and
    //! a cone far along its axis.

    use super::*;
    use std::f64::consts::{FRAC_PI_2, PI, TAU};

    const SLACK: f64 = 1e-6;
    const SCALES: [f64; 3] = [1e-3, 1.0, 1e3];

    fn z() -> Vec3 {
        Vec3::new(0.0, 0.0, 1.0)
    }

    fn origin() -> Point3 {
        Point3::new(0.0, 0.0, 0.0)
    }

    fn cylinder(radius: f64) -> RoundLaw {
        RoundLaw {
            r_min: radius,
            slope: 0.0,
            z_min: 0.0,
        }
    }

    fn circle(center: Point3, u: Vec3, v: Vec3, radius: f64, t0: f64, t1: f64) -> EdgeSpan {
        EdgeSpan::Conic {
            center,
            u,
            v,
            a: radius,
            b: radius,
            t0,
            t1,
        }
    }

    /// The generator of the cone `|q − z axis| = z / 4` from `z = 4` to
    /// `z = 8` lies on the cone: it passes, though its largest radius (2)
    /// exceeds the cone's least radius along it (1). Pushed out by a
    /// hundredth of its radius it fails.
    #[test]
    fn cone_seam_generator_passes_and_a_pushed_one_fails() {
        let cone = RoundLaw {
            r_min: 0.0,
            slope: 0.25,
            z_min: 0.0,
        };
        for s in SCALES {
            let on = EdgeSpan::Hull(vec![
                Point3::new(s, 0.0, 4.0 * s),
                Point3::new(2.0 * s, 0.0, 8.0 * s),
            ]);
            assert!(on.within_round(origin(), z(), cone, SLACK), "scale {s}");
            let off = EdgeSpan::Hull(vec![
                Point3::new(1.01 * s, 0.0, 4.0 * s),
                Point3::new(2.02 * s, 0.0, 8.0 * s),
            ]);
            assert!(!off.within_round(origin(), z(), cone, SLACK), "scale {s}");
        }
    }

    /// The rim the plane `z = 10 + 2x` cuts from the cylinder of radius 2
    /// about the z axis: semi-axes `2√5` (tilted) and 2. It lies on the
    /// cylinder, so it passes at radius 2 and fails at 1.9.
    #[test]
    fn oblique_ellipse_rim_on_its_cylinder() {
        for s in SCALES {
            let rim = EdgeSpan::Conic {
                center: Point3::new(0.0, 0.0, 10.0 * s),
                u: Vec3::new(1.0, 0.0, 2.0) * (1.0 / 5.0_f64.sqrt()),
                v: Vec3::new(0.0, 1.0, 0.0),
                a: 2.0 * 5.0_f64.sqrt() * s,
                b: 2.0 * s,
                t0: 0.0,
                t1: TAU,
            };
            assert!(
                rim.within_round(origin(), z(), cylinder(2.0 * s), SLACK),
                "scale {s}"
            );
            assert!(
                !rim.within_round(origin(), z(), cylinder(1.9 * s), SLACK),
                "scale {s}"
            );
        }
    }

    /// The circle of radius 1 about `(3, 0, 0)`: whole, it reaches radius 4
    /// from the z axis; its far half `t ∈ [π/2, 3π/2]` reaches only √10.
    /// Trimmed to `[−1/32, 31/32]`, its first grid samples all stay within
    /// radius 3.99964 while the arc reaches 4 at `t = 0`, between them: the
    /// interval bound must refuse it at 3.9998.
    #[test]
    fn circle_arcs_read_over_their_own_span() {
        for s in SCALES {
            let arc = |t0: f64, t1: f64| {
                circle(
                    Point3::new(3.0 * s, 0.0, 0.0),
                    Vec3::new(1.0, 0.0, 0.0),
                    Vec3::new(0.0, 1.0, 0.0),
                    s,
                    t0,
                    t1,
                )
            };
            let within = |span: &EdgeSpan, radius: f64| {
                span.within_round(origin(), z(), cylinder(radius * s), SLACK)
            };
            assert!(within(&arc(0.0, TAU), 4.0), "scale {s}");
            assert!(!within(&arc(0.0, TAU), 3.99), "scale {s}");
            let far = arc(FRAC_PI_2, 3.0 * FRAC_PI_2);
            assert!(within(&far, 10.0_f64.sqrt() + 1e-4), "scale {s}");
            assert!(!within(&far, 10.0_f64.sqrt() - 0.01), "scale {s}");
            // At 1e-3 the arc's excess over 3.9998 is within the slack.
            let between = arc(-1.0 / 32.0, 31.0 / 32.0);
            assert_eq!(within(&between, 3.9998), s < 1.0, "scale {s}");
            assert!(within(&between, 4.0 + 1e-5), "scale {s}");
            // The plane bound reads the same spans: the far half reaches
            // x = 3 at its ends, the half through t = 0 reaches x = 4.
            let x = Vec3::new(1.0, 0.0, 0.0);
            assert!(far.affine_within(origin(), x, 3.0 * s, SLACK), "scale {s}");
            assert!(
                !far.affine_within(origin(), x, 2.999 * s, SLACK),
                "scale {s}"
            );
            assert!(!arc(-FRAC_PI_2, FRAC_PI_2).affine_within(origin(), x, 3.999 * s, SLACK));
            assert!(
                arc(0.0, PI).affine_within(origin(), x, 4.0 * s, SLACK),
                "scale {s}"
            );
        }
    }

    /// Review reproducer: a circle of radius `1e10` in the XZ plane about
    /// `(9999998999.99999, 0, 0)`, trimmed to `π ± 5e-8`. Its ends lie at
    /// radius 999.999998093 from the z axis and its middle at 1000.000009537,
    /// past a radius-1000 cylinder by ten slacks. It must never pass.
    #[test]
    fn huge_circle_leaving_its_cylinder_is_never_passed() {
        let arc = circle(
            Point3::new(9_999_998_999.999_99, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            1e10,
            PI - 5e-8,
            PI + 5e-8,
        );
        assert!(!arc.within_round(origin(), z(), cylinder(1000.0), SLACK));
    }

    /// Review reproducer: a cone along the z axis with its apex at
    /// `z = 1e12`, axial limits 1000 and 2000 from it and radii 200 and 400
    /// there. At 1251 from the apex its radius is 250.2: a coaxial circle
    /// there of radius 250.20001 is out by ten slacks, as a circle and as a
    /// segment, and must not pass; one of radius 250.2 passes.
    #[test]
    fn far_cone_reads_its_radius_from_its_apex() {
        let apex = Point3::new(0.0, 0.0, 1e12);
        let cone = RoundLaw {
            r_min: 200.0,
            slope: 0.2,
            z_min: 1000.0,
        };
        let level = 1e12 + 1251.0;
        let ring = |radius: f64| {
            circle(
                Point3::new(0.0, 0.0, level),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                radius,
                0.0,
                TAU,
            )
        };
        assert!(!ring(250.200_01).within_round(apex, z(), cone, SLACK));
        assert!(ring(250.2).within_round(apex, z(), cone, SLACK));
        let chord = EdgeSpan::Hull(vec![
            Point3::new(250.200_01, 0.0, level),
            Point3::new(0.0, 250.200_01, level),
        ]);
        assert!(!chord.within_round(apex, z(), cone, SLACK));
        // Its axial limits are read from the apex too: the ring at 1251 is
        // inside [1000, 2000], and a ring 1e-3 past 2000 (as near as `f64`
        // places one 1e12 out, its spacing there being 1.2e-4) is not.
        let z_axis = z();
        assert!(ring(250.2).affine_within(apex, z_axis, 2000.0, SLACK));
        assert!(ring(250.2).affine_within(apex, -z_axis, -1000.0, SLACK));
        let high = circle(
            Point3::new(0.0, 0.0, 1e12 + 2000.001),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            400.0,
            0.0,
            TAU,
        );
        assert!(!high.affine_within(apex, z_axis, 2000.0, SLACK));
    }

    /// Re-check reproducer: against a cylinder of radius `5e-162` about the
    /// z axis with a slack of `1e-164`, a whole circle of radius `5e-163`
    /// about `(5e-162, 0, 0)` reaches radius `5.5e-162`. Its semi-axes square
    /// to zero, so the closed-form bound read `σ = 0`; the underflow
    /// allowance refuses it. A slack below what `f64` can resolve there
    /// proves nothing, and the ordinary slack still passes the same circle
    /// against a cylinder wider by more than its reach.
    #[test]
    fn underflowing_circle_is_never_passed() {
        let arc = circle(
            Point3::new(5e-162, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            5e-163,
            0.0,
            TAU,
        );
        assert!(!arc.within_round(origin(), z(), cylinder(5e-162), 1e-164));
        let point = EdgeSpan::Hull(vec![Point3::new(5.05e-162, 0.0, 0.0)]);
        assert!(!point.within_round(origin(), z(), cylinder(5e-162), 1e-164));
        assert!(arc.within_round(origin(), z(), cylinder(5e-162), SLACK));
    }

    /// Re-check reproducer: against a cone about `(0, 0.5, √3/2)` with
    /// `r_min = 1e-97`, `slope = 1e228` and a slack of `1e-98`, the point
    /// `(0, −2d, d)` (`d = 2⁻¹⁰⁷⁴`) reads axial 0 and radius `1e-97`, though
    /// its exact axial coordinate gives a radius of `−5.6e-97`: the slope
    /// amplifies the axial dot's underflow past every allowance. The bounds
    /// are proven only over [`DOMAIN`] (slopes to [`MAX_SLOPE`], slacks from
    /// `1e-100`), so the point, a circle of radius `d` about it and the same
    /// circle against a `1e308` slope are declined; the domain's own cone
    /// still reads the point.
    #[test]
    fn amplified_underflow_is_outside_the_domain() {
        let d = f64::from_bits(1);
        let axis = Vec3::new(0.0, 0.5, 3.0_f64.sqrt() / 2.0);
        let steep = |r_min: f64, slope: f64| RoundLaw {
            r_min,
            slope,
            z_min: 0.0,
        };
        let point = EdgeSpan::Hull(vec![Point3::new(0.0, -2.0 * d, d)]);
        assert!(!point.within_round(origin(), axis, steep(1e-97, 1e228), 1e-98));
        let ring = |center: Point3, t0: f64, t1: f64| EdgeSpan::Conic {
            center,
            u: Vec3::new(1.0, 0.0, 0.0),
            v: axis,
            a: d,
            b: d,
            t0,
            t1,
        };
        let tiny = ring(Point3::new(0.0, -2.0 * d, d), 0.0, 1e-24);
        assert!(!tiny.within_round(origin(), axis, steep(1e-97, 1e228), 1e-98));
        let mirrored = ring(Point3::new(0.0, 2.0 * d, -d), 1.5, 1.6);
        assert!(!mirrored.within_round(origin(), axis, steep(1e-17, 1e308), 1e-18));
        assert!(!tiny.affine_within(origin(), axis, 0.0, 1e-101));
        // Within the domain the same point reads as it should.
        assert!(point.within_round(origin(), axis, steep(1.0, 1.0), SLACK));
        assert!(!point.within_round(origin(), axis, steep(-1.0, 1.0), SLACK));
    }

    /// Re-check reproducer: a cone 2⁻¹² long, under a linear tolerance of
    /// 2⁻¹⁰, with rims of radius 256 and 128. The model reads a cone shorter
    /// than the tolerance at its rims' midpoint, 192; the proof read it at
    /// `r_min`, 256, and passed the generator from `(256, 0, −2⁻¹¹)` to
    /// `(128, 0, −2⁻¹²)`, 64 past the model's radius. The proof's law is the
    /// model's radius, on short cones bit for bit and on others to rounding.
    #[test]
    fn short_cone_is_read_at_the_models_radius() {
        let tol = Tolerance {
            linear: 2.0_f64.powi(-10),
            ..Tolerance::new()
        };
        let (z_min, z_max) = (-(2.0_f64.powi(-11)), -(2.0_f64.powi(-12)));
        let law = cone_round_law(z_min, z_max, 256.0, 128.0, tol);
        for axial in [z_min, 0.5 * (z_min + z_max), z_max] {
            let model = cone_expected_radius(axial, z_min, z_max, 256.0, 128.0, tol);
            assert!((law.at(axial) - model).abs() == 0.0, "axial {axial}");
        }
        let generator = EdgeSpan::Hull(vec![
            Point3::new(256.0, 0.0, z_min),
            Point3::new(128.0, 0.0, z_max),
        ]);
        assert!(!generator.within_round(origin(), z(), law, 10.0 * tol.linear));
        let tol = Tolerance::new();
        let law = cone_round_law(1000.0, 2000.0, 200.0, 400.0, tol);
        for axial in [1000.0, 1251.0, 2000.0] {
            let model = cone_expected_radius(axial, 1000.0, 2000.0, 200.0, 400.0, tol);
            assert!((law.at(axial) - model).abs() <= 1e-12, "axial {axial}");
        }
        assert!(!cone_round_law(0.0, 1.0, 1.0, f64::NAN, tol).in_domain());
        assert!(!cone_round_law(0.0, 1e-9, 1.0, f64::INFINITY, tol).in_domain());
    }

    /// Re-check reproducer: a unit circle about `(99999999995, 99999999995,
    /// 0)` stored on the trim `[-14087362844119284, -14087362844119282]`
    /// (two radians, at parameters whose spacing is 2). Along `(cos −1,
    /// sin −1, 0)` from `(1e11, 1e11, 0)` it reaches `1.5059 + 1`, past the
    /// limit `2.5043987278866253` by `0.00144`, at a peak inside the trim
    /// that floating point places past it. The bound must take the peak.
    #[test]
    fn far_trim_keeps_its_interior_peak() {
        let arc = circle(
            Point3::new(99_999_999_995.0, 99_999_999_995.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            1.0,
            -14_087_362_844_119_284.0,
            -14_087_362_844_119_282.0,
        );
        let direction = Vec3::new((-1.0_f64).cos(), (-1.0_f64).sin(), 0.0);
        let from = Point3::new(1e11, 1e11, 0.0);
        assert!(!arc.affine_within(from, direction, 2.504_398_727_886_625_3, SLACK));
        // On an ordinary trim clear of the peak the ends are still read:
        // `cos t` over `[π/2, 3π/2]` is at most `cos(π/2) ≈ 0`, not the peak 1.
        assert!(trig_affine_max(0.0, 1.0, 0.0, FRAC_PI_2, 3.0 * FRAC_PI_2) < 1e-15);
    }
}

#[cfg(test)]
mod oblique_cone_tests {
    //! The convex model on cones between oblique planes, built from exact
    //! topology (the boolean engine and the plane split cannot yet cut a
    //! cone along an ellipse): the cone `|p − z axis| ≤ z / 4`, with each
    //! elliptical rim split at its axial extrema and a seam generator at
    //! `+x` running from rim to rim (or from the apex). The seam's radius
    //! runs from one rim's to the other's; it lies on the cone, and the model
    //! must be built. At three scales.

    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use remus_math::curves::Ellipse3D;
    use remus_math::surfaces::ConicalSurface;
    use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
    use remus_topology::face::Face;
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;
    use remus_topology::vertex::{Vertex, VertexId};
    use remus_topology::wire::{OrientedEdge, Wire};

    const SCALES: [f64; 3] = [1e-3, 1.0, 1e3];

    /// The rim the plane `z − 2x = c` cuts from the cone, as its two halves
    /// between `t = 0` (`(c/2, 0, 2c)`, on the seam) and `t = π`.
    fn rim(topo: &mut Topology, s: f64, c: f64) -> (VertexId, [EdgeId; 2]) {
        sloped_rim(topo, s, 2.0, c)
    }

    /// The rim the plane `z − m·x = c` (`0 ≤ m < 4`) cuts from the cone: the
    /// ellipse between `(c/(4 − m), 0, 4c/(4 − m))` (`t = 0`, on the seam)
    /// and `(−c/(4 + m), 0, 4c/(4 + m))`, centred at
    /// `(cm, 0, 16c) / (16 − m²)`, with semi-axes `4c√(1 + m²) / (16 − m²)`
    /// along `(1, 0, m)` and `c / √(16 − m²)` along `y`.
    fn sloped_rim(topo: &mut Topology, s: f64, m: f64, c: f64) -> (VertexId, [EdgeId; 2]) {
        let q = 16.0 - m * m;
        let ellipse = Ellipse3D::new_with_ref(
            Point3::new(c * m / q * s, 0.0, 16.0 * c / q * s),
            Vec3::new(-m, 0.0, 1.0),
            4.0 * c * m.hypot(1.0) / q * s,
            c / q.sqrt() * s,
            Vec3::new(1.0, 0.0, m),
        )
        .unwrap();
        let top = topo.add_vertex(Vertex::new(ellipse.evaluate(0.0), 1e-7));
        let low = topo.add_vertex(Vertex::new(ellipse.evaluate(std::f64::consts::PI), 1e-7));
        // Each half carries its trim, the parameter authority the proof
        // reads (RFC 0002).
        let half = |start, end, t0: f64, t1: f64, curve: Ellipse3D| {
            let mut edge = Edge::new(start, end, EdgeCurve::Ellipse(curve));
            edge.set_trim(Some((t0, t1)));
            edge
        };
        let pi = std::f64::consts::PI;
        let first = topo.add_edge(half(top, low, 0.0, pi, ellipse.clone()));
        let second = topo.add_edge(half(low, top, pi, 2.0 * pi, ellipse));
        (top, [first, second])
    }

    fn wire(topo: &mut Topology, edges: &[(EdgeId, bool)]) -> remus_topology::wire::WireId {
        topo.add_wire(
            Wire::new(
                edges
                    .iter()
                    .map(|&(edge, forward)| OrientedEdge::new(edge, forward))
                    .collect(),
                true,
            )
            .unwrap(),
        )
    }

    fn cone_surface() -> FaceSurface {
        FaceSurface::Cone(
            ConicalSurface::new(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                4.0_f64.atan(),
            )
            .unwrap(),
        )
    }

    /// The cap on `z − 2x = c`, outward along `−(−2, 0, 1)` when `lower`.
    fn cap(
        topo: &mut Topology,
        s: f64,
        c: f64,
        lower: bool,
        edges: [EdgeId; 2],
    ) -> remus_topology::face::FaceId {
        sloped_cap(topo, s, 2.0, c, lower, edges)
    }

    /// The cap on `z − m·x = c`, outward along `−(−m, 0, 1)` when `lower`.
    fn sloped_cap(
        topo: &mut Topology,
        s: f64,
        m: f64,
        c: f64,
        lower: bool,
        edges: [EdgeId; 2],
    ) -> remus_topology::face::FaceId {
        let sign = if lower { -1.0 } else { 1.0 };
        let norm = m.hypot(1.0);
        let normal = Vec3::new(-m, 0.0, 1.0) * (sign / norm);
        let outer = wire(topo, &[(edges[0], true), (edges[1], true)]);
        topo.add_face(Face::new(
            outer,
            vec![],
            FaceSurface::Plane {
                normal,
                d: sign * c * s / norm,
            },
        ))
    }

    /// Between the planes `z − 2x = 2` and `z − 2x = 4` (the review's solid).
    fn frustum(topo: &mut Topology, s: f64) -> SolidId {
        sloped_frustum(topo, s, 2.0)
    }

    /// Between the planes `z − m·x = 2` and `z − m·x = 4`.
    fn sloped_frustum(topo: &mut Topology, s: f64, m: f64) -> SolidId {
        let (low_top, low) = sloped_rim(topo, s, m, 2.0);
        let (high_top, high) = sloped_rim(topo, s, m, 4.0);
        let seam = topo.add_edge(Edge::new(low_top, high_top, EdgeCurve::Line));
        let side = wire(
            topo,
            &[
                (low[0], true),
                (low[1], true),
                (seam, true),
                (high[0], true),
                (high[1], true),
                (seam, false),
            ],
        );
        let side = topo.add_face(Face::new(side, vec![], cone_surface()));
        let bottom = sloped_cap(topo, s, m, 2.0, true, low);
        let top = sloped_cap(topo, s, m, 4.0, false, high);
        let shell = topo.add_shell(Shell::new(vec![side, bottom, top]).unwrap());
        topo.add_solid(Solid::new(shell, vec![]))
    }

    /// From the apex up to the plane `z − 2x = 4`.
    fn pointed(topo: &mut Topology, s: f64) -> SolidId {
        let apex = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let (high_top, high) = rim(topo, s, 4.0);
        let seam = topo.add_edge(Edge::new(apex, high_top, EdgeCurve::Line));
        let side = wire(
            topo,
            &[
                (seam, true),
                (high[0], true),
                (high[1], true),
                (seam, false),
            ],
        );
        let side = topo.add_face(Face::new(side, vec![], cone_surface()));
        let top = cap(topo, s, 4.0, false, high);
        let shell = topo.add_shell(Shell::new(vec![side, top]).unwrap());
        topo.add_solid(Solid::new(shell, vec![]))
    }

    fn check(
        topo: &Topology,
        solid: SolidId,
        s: f64,
        probes: &[([f64; 3], FaceClass)],
        label: &str,
    ) {
        let model = try_build_analytic_classifier(topo, solid);
        assert!(
            matches!(model, Some(AnalyticClassifier::ConvexAnalytic { .. })),
            "{label} at scale {s}: the convex model must be built"
        );
        for &(p, want) in probes {
            let point = Point3::new(p[0] * s, p[1] * s, p[2] * s);
            assert_eq!(
                classify_analytic(topo, solid, point),
                Some(want),
                "{label} at scale {s}: {p:?}"
            );
        }
    }

    /// `(0.6, 0.05, 3)` is inside the cone but below the lower cap
    /// (`z − 2x = 1.8`): Outside, as on main.
    #[test]
    fn frustum_between_oblique_planes() {
        for s in SCALES {
            let mut topo = Topology::new();
            let solid = frustum(&mut topo, s);
            check(
                &topo,
                solid,
                s,
                &[
                    ([0.6, 0.05, 3.0], FaceClass::Outside),
                    ([0.5, 0.0, 4.0], FaceClass::Inside),
                    ([1.5, 0.0, 6.5], FaceClass::Inside),
                    ([0.0, 0.0, 1.0], FaceClass::Outside),
                    ([1.2, 0.0, 4.0], FaceClass::Outside),
                    ([0.0, 0.0, 5.0], FaceClass::Outside),
                ],
                "frustum",
            );
        }
    }

    /// Between the shallower planes `z − x/2 = 2` and `z − x/2 = 4`
    /// (`|n·z| ≈ 0.89`), which the frustum model once read as caps normal to
    /// the axis at `z = 2` and `z = 4`, with rim radii from their vertices
    /// (#2056). It then read `(0.8, 0, 3)`, outside the cone (radius 0.75),
    /// and `(−0.6, 0, 3.8)`, above the top cap, Inside, and `(1, 0, 4.2)`,
    /// inside the cone below the top cap (`z = 4.5` there), Outside. The
    /// convex model must take the solid.
    #[test]
    fn frustum_between_shallow_oblique_planes() {
        for s in SCALES {
            let mut topo = Topology::new();
            let solid = sloped_frustum(&mut topo, s, 0.5);
            check(
                &topo,
                solid,
                s,
                &[
                    ([0.8, 0.0, 3.0], FaceClass::Outside),
                    ([0.7, 0.0, 3.0], FaceClass::Inside),
                    ([-0.6, 0.0, 3.8], FaceClass::Outside),
                    ([-0.6, 0.0, 3.0], FaceClass::Inside),
                    ([1.0, 0.0, 4.2], FaceClass::Inside),
                    ([1.0, 0.0, 4.6], FaceClass::Outside),
                    ([0.0, 0.0, 1.9], FaceClass::Outside),
                ],
                "shallow frustum",
            );
        }
    }

    /// A half frustum of the cone between `z = 4` and `z = 8` (radii 1 and
    /// 2), kept on `x ≤ 0` by the plane `x = 0` through its axis: rims are
    /// half circles from `(0, r, z)` round `−x` to `(0, −r, z)`, the flat is
    /// bounded by two generators and the caps' diameters.
    fn half_frustum(topo: &mut Topology, s: f64) -> SolidId {
        use remus_math::curves::Circle3D;
        let point = |topo: &mut Topology, x: f64, y: f64, z: f64| {
            topo.add_vertex(Vertex::new(Point3::new(x * s, y * s, z * s), 1e-7))
        };
        let (a, b) = (point(topo, 0.0, -1.0, 4.0), point(topo, 0.0, 1.0, 4.0));
        let (c, d) = (point(topo, 0.0, -2.0, 8.0), point(topo, 0.0, 2.0, 8.0));
        let arc = |topo: &mut Topology, from, to, z: f64, r: f64| {
            let circle = Circle3D::new_with_ref(
                Point3::new(0.0, 0.0, z * s),
                Vec3::new(0.0, 0.0, 1.0),
                r * s,
                Vec3::new(0.0, 1.0, 0.0),
            )
            .unwrap();
            let mut edge = Edge::new(from, to, EdgeCurve::Circle(circle));
            edge.set_trim(Some((0.0, std::f64::consts::PI)));
            topo.add_edge(edge)
        };
        let low = arc(topo, b, a, 4.0, 1.0);
        let high = arc(topo, d, c, 8.0, 2.0);
        let line =
            |topo: &mut Topology, from, to| topo.add_edge(Edge::new(from, to, EdgeCurve::Line));
        let (ac, bd) = (line(topo, a, c), line(topo, b, d));
        let (ab, cd) = (line(topo, a, b), line(topo, c, d));
        let side = wire(topo, &[(low, true), (ac, true), (high, false), (bd, false)]);
        let side = topo.add_face(Face::new(side, vec![], cone_surface()));
        let flat = wire(topo, &[(ab, true), (bd, true), (cd, false), (ac, false)]);
        let plane = |normal: Vec3, d: f64| FaceSurface::Plane { normal, d };
        let flat = topo.add_face(Face::new(
            flat,
            vec![],
            plane(Vec3::new(1.0, 0.0, 0.0), 0.0),
        ));
        let bottom = wire(topo, &[(low, true), (ab, true)]);
        let bottom = topo.add_face(Face::new(
            bottom,
            vec![],
            plane(Vec3::new(0.0, 0.0, -1.0), -4.0 * s),
        ));
        let top = wire(topo, &[(high, true), (cd, true)]);
        let top = topo.add_face(Face::new(
            top,
            vec![],
            plane(Vec3::new(0.0, 0.0, 1.0), 8.0 * s),
        ));
        let shell = topo.add_shell(Shell::new(vec![side, flat, bottom, top]).unwrap());
        topo.add_solid(Solid::new(shell, vec![]))
    }

    /// The frustum model, an untrimmed frustum between the caps normal to its
    /// axis, once took the half frustum (every vertex lies on its rims) and
    /// read its missing half Inside (#2056). The convex model must take it.
    #[test]
    fn half_frustum_through_its_axis() {
        for s in SCALES {
            let mut topo = Topology::new();
            let solid = half_frustum(&mut topo, s);
            check(
                &topo,
                solid,
                s,
                &[
                    ([0.3, 0.0, 6.0], FaceClass::Outside),
                    ([0.2, 1.2, 7.0], FaceClass::Outside),
                    ([-0.3, 0.0, 6.0], FaceClass::Inside),
                    ([-1.4, 0.0, 6.0], FaceClass::Inside),
                    ([-1.6, 0.0, 6.0], FaceClass::Outside),
                    ([-0.5, 0.0, 8.5], FaceClass::Outside),
                ],
                "half frustum",
            );
        }
    }

    #[test]
    fn pointed_cone_under_an_oblique_plane() {
        for s in SCALES {
            let mut topo = Topology::new();
            let solid = pointed(&mut topo, s);
            check(
                &topo,
                solid,
                s,
                &[
                    ([0.0, 0.0, 1.0], FaceClass::Inside),
                    ([1.5, 0.0, 6.8], FaceClass::Inside),
                    ([0.3, 0.0, 1.0], FaceClass::Outside),
                    ([0.0, 0.0, 5.0], FaceClass::Outside),
                    ([1.2, 0.0, 7.0], FaceClass::Outside),
                    ([0.0, 0.0, -0.5], FaceClass::Outside),
                ],
                "pointed cone",
            );
        }
    }

    /// A seam pushed off the cone by a hundredth of its radius declines the
    /// model: the solid is then not the model's intersection.
    #[test]
    fn frustum_with_a_seam_off_the_cone_is_declined() {
        let mut topo = Topology::new();
        let (low_top, low) = rim(&mut topo, 1.0, 2.0);
        let (high_top, high) = rim(&mut topo, 1.0, 4.0);
        let bulge = topo.add_vertex(Vertex::new(Point3::new(1.53, 0.0, 6.0), 1e-7));
        let seam_a = topo.add_edge(Edge::new(low_top, bulge, EdgeCurve::Line));
        let seam_b = topo.add_edge(Edge::new(bulge, high_top, EdgeCurve::Line));
        let side = wire(
            &mut topo,
            &[
                (low[0], true),
                (low[1], true),
                (seam_a, true),
                (seam_b, true),
                (high[0], true),
                (high[1], true),
                (seam_b, false),
                (seam_a, false),
            ],
        );
        let side = topo.add_face(Face::new(side, vec![], cone_surface()));
        let bottom = cap(&mut topo, 1.0, 2.0, true, low);
        let top = cap(&mut topo, 1.0, 4.0, false, high);
        let shell = topo.add_shell(Shell::new(vec![side, bottom, top]).unwrap());
        let solid = topo.add_solid(Solid::new(shell, vec![]));
        assert!(try_build_analytic_classifier(&topo, solid).is_none());
    }
}
