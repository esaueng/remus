// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Face offset: create a new face offset from an existing face by a given
//! distance along its surface normal.
//!
//! Analytic faces (plane, cylinder, cone, sphere, torus) offset exactly by
//! the closed-form rule of their surface family. A NURBS face has no exact
//! offset in the kernel's surface vocabulary, so it is approximated by
//! sampling the surface normal field and refitting via surface
//! interpolation — that approximation is disclosed in the result type (see
//! [`FaceOffsetOutcome`]), never a bare handle or a log line.

use remus_math::compact_sort::CompactSort;
use remus_math::nurbs::surface_fitting::interpolate_surface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::{FaceId, FaceSurface};

use crate::OperationsError;

// Bound both curvature evaluation and the adaptively refined refit grid.
const MAX_OFFSET_SAMPLE_GRID_ITEMS: usize = 10_000;

fn validate_offset_grid(rows: usize, columns: usize) -> Result<(), OperationsError> {
    if rows
        .checked_mul(columns)
        .is_none_or(|work| work > MAX_OFFSET_SAMPLE_GRID_ITEMS)
    {
        return Err(OperationsError::InvalidInput {
            reason: format!(
                "offset sample grid must be at most {MAX_OFFSET_SAMPLE_GRID_ITEMS} points, got {rows} x {columns}"
            ),
        });
    }
    Ok(())
}

/// Create a new face that is offset from `face_id` by `distance` along
/// the outward surface normal.
///
/// Positive distance offsets outward (away from the solid interior),
/// negative distance offsets inward.
///
/// Analytic faces offset exactly by the closed-form rule of their surface
/// family. A NURBS face is approximated by sampling its normal field on a
/// `samples × samples` grid and refitting — that approximation is disclosed
/// by [`offset_face_with_quality`], which this delegates to.
///
/// # Errors
///
/// Returns an error if:
/// - The face lookup fails
/// - NURBS surface normal computation fails at any sample point
/// - Surface re-interpolation fails
#[deprecated(
    since = "0.9.0",
    note = "the `samples` discretization knob contradicts the exact-kernel contract; \
            use `offset_face_with_quality`, which discloses the NURBS approximation \
            in `FaceOffsetOutcome` instead of burying it in a caller-chosen grid"
)]
pub fn offset_face(
    topo: &mut Topology,
    face_id: FaceId,
    distance: f64,
    samples: usize,
) -> Result<FaceId, OperationsError> {
    Ok(offset_face_with_quality(topo, face_id, distance, Some(samples))?.face)
}

/// The result quality a quality-disclosing face offset reports.
///
/// Mirrors [`crate::boolean::BooleanQuality`]: the result type tells the
/// caller whether the offset face is exact analytic geometry or a sampled
/// refit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FaceOffsetQuality {
    /// The analytic rule of the face's surface family produced the result;
    /// the surface type is preserved.
    Exact,
    /// The NURBS face was offset by sampling its normal field on a
    /// `samples × samples` grid and refitting. The count is disclosed here
    /// so the caller can see what ran.
    Approximate {
        /// Grid resolution per parameter direction the refit ran at.
        samples: usize,
    },
}

/// A face-offset result with its disclosed quality.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FaceOffsetOutcome {
    /// The offset face.
    pub face: FaceId,
    /// How the face was produced. Never silently approximate: a sampled
    /// NURBS refit is visible here.
    pub quality: FaceOffsetQuality,
}

/// Create a new face offset from `face_id` by `distance`, disclosing whether
/// the result is exact or a sampled NURBS approximation.
///
/// This is [`offset_face`] without the discretization knob on the public
/// contract: analytic faces offset exactly, and a NURBS face takes an
/// explicit opt-in to approximation —
/// - `approximation: None` is the exact-only policy: a NURBS face fails with
///   [`OperationsError::Unsupported`] instead of degrading to a sampled
///   refit;
/// - `approximation: Some(samples)` permits the sampled refit at the given
///   grid resolution (clamped to a minimum of 4, as before), and the outcome
///   reports [`FaceOffsetQuality::Approximate`] with the count that ran.
///
/// # Errors
///
/// Returns the same errors as [`offset_face`], plus the exact-only refusal
/// for a NURBS face under `None`, and an invalid-input refusal if either
/// the coarse or refined NURBS sample grid exceeds 10,000 points.
pub fn offset_face_with_quality(
    topo: &mut Topology,
    face_id: FaceId,
    distance: f64,
    approximation: Option<usize>,
) -> Result<FaceOffsetOutcome, OperationsError> {
    let tol = Tolerance::new();
    if !distance.is_finite() {
        return Err(OperationsError::InvalidInput {
            reason: format!("offset distance must be finite, got {distance}"),
        });
    }
    let face = topo.face(face_id)?;
    let reversed = face.is_reversed();
    let surface = face.surface().clone();
    let outer_wire = face.outer_wire();
    let inner_wires: Vec<_> = face.inner_wires().to_vec();

    // Refuse malformed tolerance/domain authority before any result entity is
    // allocated, including malformed inner boundaries that would otherwise be
    // discovered only after the outer wire had already been copied.
    validate_wire_source(topo, outer_wire)?;
    for &inner_wire in &inner_wires {
        validate_wire_source(topo, inner_wire)?;
    }

    if distance.abs() < tol.linear {
        let face = crate::copy::copy_face(topo, face_id)?;
        return Ok(FaceOffsetOutcome {
            face,
            quality: FaceOffsetQuality::Exact,
        });
    }

    let exact = |face: FaceId| FaceOffsetOutcome {
        face,
        quality: FaceOffsetQuality::Exact,
    };

    // Carrier normals are parametric; a reversed face's outward normal is
    // their negation. Keep the same orientation on the new face.
    let distance = if reversed { -distance } else { distance };
    let outcome = match surface {
        FaceSurface::Plane { normal, d } => {
            offset_planar_face(topo, outer_wire, &inner_wires, normal, d, distance).map(exact)
        }
        FaceSurface::Nurbs(ref nurbs) => {
            let Some(samples) = approximation else {
                return Err(OperationsError::Unsupported {
                    operation: "offset_face",
                    reason: format!(
                        "face {} is a NURBS face with no exact offset; offset_face is \
                         exact-only — use offset_face_with_quality with a sample count to \
                         accept a sampled refit",
                        face_id.index()
                    ),
                });
            };
            let samples = samples.max(4);
            offset_nurbs_face(topo, face_id, nurbs, distance, samples).map(|face| {
                FaceOffsetOutcome {
                    face,
                    quality: FaceOffsetQuality::Approximate { samples },
                }
            })
        }
        FaceSurface::Cylinder(ref cyl) => {
            offset_cylinder_face(topo, outer_wire, &inner_wires, cyl, distance).map(exact)
        }
        FaceSurface::Cone(ref cone) => {
            offset_cone_face(topo, outer_wire, &inner_wires, cone, distance).map(exact)
        }
        FaceSurface::Sphere(ref sphere) => {
            offset_sphere_face(topo, outer_wire, &inner_wires, sphere, distance).map(exact)
        }
        FaceSurface::Torus(ref torus) => {
            offset_torus_face(topo, outer_wire, &inner_wires, torus, distance).map(exact)
        }
    }?;
    topo.face_mut(outcome.face)?.set_reversed(reversed);
    Ok(outcome)
}

/// Offset a planar face: shift plane along its normal.
fn offset_planar_face(
    topo: &mut Topology,
    outer_wire: remus_topology::wire::WireId,
    inner_wires: &[remus_topology::wire::WireId],
    normal: Vec3,
    d: f64,
    distance: f64,
) -> Result<FaceId, OperationsError> {
    let new_d = d + distance;

    let offset_vec = Vec3::new(
        normal.x() * distance,
        normal.y() * distance,
        normal.z() * distance,
    );

    let new_outer = offset_wire_vertices(topo, outer_wire, offset_vec)?;

    let mut new_inner = Vec::new();
    for &iw in inner_wires {
        let new_iw = offset_wire_vertices(topo, iw, offset_vec)?;
        new_inner.push(new_iw);
    }

    let new_surface = FaceSurface::Plane { normal, d: new_d };
    let face_id = topo.add_face(remus_topology::face::Face::new(
        new_outer,
        new_inner,
        new_surface,
    ));
    Ok(face_id)
}

/// Offset a NURBS face by sampling and refitting with adaptive refinement.
///
/// Uses a two-pass approach:
/// 1. Coarse grid sampling with curvature estimation at each point
/// 2. Adaptive refinement: regions where `curvature × |distance|` is large
///    (indicating potential cusps in the offset surface) get denser sampling
///
/// This prevents the previous uniform-grid approach from missing cusps
/// at high-curvature regions of the input surface.
#[allow(clippy::too_many_lines)]
fn offset_nurbs_face(
    topo: &mut Topology,
    face_id: FaceId,
    nurbs: &remus_math::nurbs::NurbsSurface,
    distance: f64,
    samples: usize,
) -> Result<FaceId, OperationsError> {
    let n = samples.max(4);
    validate_offset_grid(n, n)?;
    let tol = Tolerance::new();

    let coarse = n.max(4);
    let (u_min, u_max) = nurbs.domain_u();
    let (v_min, v_max) = nurbs.domain_v();
    #[allow(clippy::cast_precision_loss)]
    let coarse_div = (coarse - 1) as f64;
    let mut max_curvature = 0.0_f64;
    let mut curvatures: Vec<Vec<f64>> = Vec::with_capacity(coarse);

    #[allow(clippy::cast_precision_loss)]
    for i in 0..coarse {
        let u = (i as f64 / coarse_div).mul_add(u_max - u_min, u_min);
        let mut row = Vec::with_capacity(coarse);
        for j in 0..coarse {
            let v = (j as f64 / coarse_div).mul_add(v_max - v_min, v_min);
            let kappa = estimate_curvature(nurbs, u, v);
            max_curvature = max_curvature.max(kappa);
            row.push(kappa);
        }
        curvatures.push(row);
    }

    // Pre-check: if offset distance exceeds the minimum radius of curvature
    // (1/max_curvature), the offset surface will self-intersect. Log a warning
    // so callers know the result may be approximate.
    if max_curvature > 1e-12 {
        let min_radius_of_curvature = 1.0 / max_curvature;
        if distance.abs() > min_radius_of_curvature {
            log::warn!(
                "offset_face: offset distance ({:.6}) exceeds minimum radius of curvature \
                 ({:.6}); offset surface will self-intersect and be approximated",
                distance.abs(),
                min_radius_of_curvature,
            );
        }
    }

    // The 0.25 factor sets the refinement sensitivity: a cell is refined when
    // its local `curvature * |distance|` exceeds 25% of the surface-wide
    // maximum `max_curvature * |distance|`. This ensures at least the top
    // 75% of curvature variation gets additional samples while avoiding
    // over-refinement in nearly-flat regions.
    let threshold = max_curvature * distance.abs() * 0.25;
    let mut u_params: Vec<f64> = Vec::new();
    let mut v_params: Vec<f64> = Vec::new();

    #[allow(clippy::cast_precision_loss)]
    for i in 0..coarse {
        let u0 = i as f64 / coarse_div;
        u_params.push(u0);

        if i + 1 < coarse {
            let row_max = curvatures[i].iter().copied().fold(0.0_f64, f64::max);
            let cell_metric = row_max * distance.abs();
            if threshold > 1e-12 && cell_metric > threshold {
                let u1 = (i + 1) as f64 / coarse_div;
                let mid = 0.5 * (u0 + u1);
                u_params.push(mid);
                if cell_metric > threshold * 3.0 {
                    u_params.push(0.25_f64.mul_add(u1 - u0, u0));
                    u_params.push(0.75_f64.mul_add(u1 - u0, u0));
                }
            }
        }
    }
    if u_params.last().is_none_or(|&u| (u - 1.0).abs() > 1e-15) {
        u_params.push(1.0);
    }

    #[allow(clippy::cast_precision_loss)]
    for j in 0..coarse {
        let v0 = j as f64 / coarse_div;
        v_params.push(v0);

        if j + 1 < coarse {
            let col_max = curvatures.iter().map(|row| row[j]).fold(0.0_f64, f64::max);
            let cell_metric = col_max * distance.abs();
            if threshold > 1e-12 && cell_metric > threshold {
                let v1 = (j + 1) as f64 / coarse_div;
                let mid = 0.5 * (v0 + v1);
                v_params.push(mid);
                if cell_metric > threshold * 3.0 {
                    v_params.push(0.25_f64.mul_add(v1 - v0, v0));
                    v_params.push(0.75_f64.mul_add(v1 - v0, v0));
                }
            }
        }
    }
    if v_params.last().is_none_or(|&v| (v - 1.0).abs() > 1e-15) {
        v_params.push(1.0);
    }

    u_params.compact_sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    u_params.dedup_by(|a, b| (*a - *b).abs() < 1e-15);
    v_params.compact_sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    v_params.dedup_by(|a, b| (*a - *b).abs() < 1e-15);

    let nu = u_params.len();
    let nv = v_params.len();
    validate_offset_grid(nu, nv)?;
    let mut offset_grid: Vec<Vec<Point3>> = Vec::with_capacity(nu);

    for &u in &u_params {
        let u = u.mul_add(u_max - u_min, u_min);
        let mut row = Vec::with_capacity(nv);
        for &v in &v_params {
            let v = v.mul_add(v_max - v_min, v_min);
            let pt = nurbs.evaluate(u, v);
            let normal = nurbs
                .normal(u, v)
                .map_err(|e| OperationsError::InvalidInput {
                    reason: format!("NURBS normal computation failed at ({u}, {v}): {e}"),
                })?;

            let offset_pt = Point3::new(
                normal.x().mul_add(distance, pt.x()),
                normal.y().mul_add(distance, pt.y()),
                normal.z().mul_add(distance, pt.z()),
            );
            row.push(offset_pt);
        }
        offset_grid.push(row);
    }

    let degree = nurbs.degree_u().min(nurbs.degree_v()).min(3);
    let raw_offset = interpolate_surface(&offset_grid, degree, degree).map_err(|e| {
        OperationsError::InvalidInput {
            reason: format!("offset surface interpolation failed: {e}"),
        }
    })?;

    // Attempt self-intersection detection and trimming. If trimming fails,
    // fall back to the raw offset surface. This can happen when SSI detection
    // is inconclusive or the valid region is too small to refit. The raw
    // offset may contain self-intersections in high-curvature regions.
    let offset_surface = match crate::offset_trim::trim_offset_self_intersections(
        nurbs,
        &raw_offset,
        distance,
        tol.linear,
    ) {
        Ok(trimmed) => trimmed,
        Err(e) => {
            log::debug!(
                target: "remus_approx",
                "offset_face: raw-offset-surface fallback (SSI trim failed: {e})"
            );
            log::warn!(
                "offset_face: self-intersection trimming failed ({e}), \
                 using raw offset surface"
            );
            raw_offset
        }
    };

    let face = topo.face(face_id)?;
    let outer_wire = face.outer_wire();
    let inner_wires: Vec<_> = face.inner_wires().to_vec();

    let new_outer = offset_wire_along_nurbs(topo, outer_wire, nurbs, distance)?;

    let mut new_inner = Vec::new();
    for &iw in &inner_wires {
        let new_iw = offset_wire_along_nurbs(topo, iw, nurbs, distance)?;
        new_inner.push(new_iw);
    }

    let new_surface = FaceSurface::Nurbs(offset_surface);
    let face_id = topo.add_face(remus_topology::face::Face::new(
        new_outer,
        new_inner,
        new_surface,
    ));
    Ok(face_id)
}

/// Offset a cylindrical face: create a new cylinder with adjusted radius.
///
/// Cylinder offset: radius R → R + distance. The surface type is preserved.
fn offset_cylinder_face(
    topo: &mut Topology,
    outer_wire: remus_topology::wire::WireId,
    inner_wires: &[remus_topology::wire::WireId],
    cyl: &remus_math::surfaces::CylindricalSurface,
    distance: f64,
) -> Result<FaceId, OperationsError> {
    let new_radius = cyl.radius() + distance;
    if new_radius <= 0.0 {
        return Err(OperationsError::InvalidInput {
            reason: format!(
                "cylinder offset by {distance} would produce negative radius \
                 (original radius = {})",
                cyl.radius()
            ),
        });
    }

    let new_cyl =
        remus_math::surfaces::CylindricalSurface::new(cyl.origin(), cyl.axis(), new_radius)
            .map_err(OperationsError::Math)?;

    let radial_offset = |pt: Point3| -> Point3 {
        let to_axis = Vec3::new(
            pt.x() - cyl.origin().x(),
            pt.y() - cyl.origin().y(),
            pt.z() - cyl.origin().z(),
        );
        // Project out the axis component to get the radial direction.
        let along_axis = cyl.axis() * cyl.axis().dot(to_axis);
        let radial = to_axis - along_axis;
        if let Ok(dir) = radial.normalize() {
            pt + dir * distance
        } else {
            pt // Point is on the axis; can't determine radial direction.
        }
    };

    let new_outer = offset_wire_by_fn(topo, outer_wire, &radial_offset)?;
    let mut new_inner = Vec::new();
    for &iw in inner_wires {
        new_inner.push(offset_wire_by_fn(topo, iw, &radial_offset)?);
    }

    let face_id = topo.add_face(remus_topology::face::Face::new(
        new_outer,
        new_inner,
        FaceSurface::Cylinder(new_cyl),
    ));
    Ok(face_id)
}

/// Offset a spherical face: create a new sphere with adjusted radius.
///
/// Sphere offset: radius R → R + distance. The surface type is preserved.
fn offset_sphere_face(
    topo: &mut Topology,
    outer_wire: remus_topology::wire::WireId,
    inner_wires: &[remus_topology::wire::WireId],
    sphere: &remus_math::surfaces::SphericalSurface,
    distance: f64,
) -> Result<FaceId, OperationsError> {
    let new_radius = sphere.radius() + distance;
    if new_radius <= 0.0 {
        return Err(OperationsError::InvalidInput {
            reason: format!(
                "sphere offset by {distance} would produce negative radius \
                 (original radius = {})",
                sphere.radius()
            ),
        });
    }

    let new_sphere = remus_math::surfaces::SphericalSurface::new(sphere.center(), new_radius)
        .map_err(OperationsError::Math)?;

    let radial_offset = |pt: Point3| -> Point3 {
        let to_center = pt - sphere.center();
        if let Ok(dir) = to_center.normalize() {
            pt + dir * distance
        } else {
            pt
        }
    };

    let new_outer = offset_wire_by_fn(topo, outer_wire, &radial_offset)?;
    let mut new_inner = Vec::new();
    for &iw in inner_wires {
        new_inner.push(offset_wire_by_fn(topo, iw, &radial_offset)?);
    }

    let face_id = topo.add_face(remus_topology::face::Face::new(
        new_outer,
        new_inner,
        FaceSurface::Sphere(new_sphere),
    ));
    Ok(face_id)
}

/// Offset a conical face: shift apex along axis, preserve half-angle.
///
/// Cone offset: the apex moves along the axis by distance / sin(half_angle),
/// preserving the half-angle. The new cone has the same shape but is larger
/// (positive offset) or smaller (negative offset).
fn offset_cone_face(
    topo: &mut Topology,
    outer_wire: remus_topology::wire::WireId,
    inner_wires: &[remus_topology::wire::WireId],
    cone: &remus_math::surfaces::ConicalSurface,
    distance: f64,
) -> Result<FaceId, OperationsError> {
    // The offset of a cone is another cone with the same half-angle.
    // The apex shifts along the axis by d / sin(α).
    let tol = Tolerance::new();
    let sin_ha = cone.half_angle().sin();
    if sin_ha.abs() < tol.linear {
        return Err(OperationsError::InvalidInput {
            reason: "cone half-angle is degenerate (sin ≈ 0)".into(),
        });
    }

    let apex_shift = distance / sin_ha;
    let new_apex = cone.apex() + cone.axis() * apex_shift;

    let new_cone =
        remus_math::surfaces::ConicalSurface::new(new_apex, cone.axis(), cone.half_angle())
            .map_err(OperationsError::Math)?;

    let radial_offset = |pt: Point3| -> Point3 {
        let to_apex = Vec3::new(
            pt.x() - cone.apex().x(),
            pt.y() - cone.apex().y(),
            pt.z() - cone.apex().z(),
        );
        let along_axis = cone.axis() * cone.axis().dot(to_apex);
        let radial = to_apex - along_axis;
        if let Ok(dir) = radial.normalize() {
            pt + dir * distance
        } else {
            pt
        }
    };

    let new_outer = offset_wire_by_fn(topo, outer_wire, &radial_offset)?;
    let mut new_inner = Vec::new();
    for &iw in inner_wires {
        new_inner.push(offset_wire_by_fn(topo, iw, &radial_offset)?);
    }

    let face_id = topo.add_face(remus_topology::face::Face::new(
        new_outer,
        new_inner,
        FaceSurface::Cone(new_cone),
    ));
    Ok(face_id)
}

/// Offset a toroidal face: adjust the minor radius.
///
/// Torus offset: minor radius r → r + distance. Major radius unchanged.
fn offset_torus_face(
    topo: &mut Topology,
    outer_wire: remus_topology::wire::WireId,
    inner_wires: &[remus_topology::wire::WireId],
    torus: &remus_math::surfaces::ToroidalSurface,
    distance: f64,
) -> Result<FaceId, OperationsError> {
    let new_minor = torus.minor_radius() + distance;
    if new_minor <= 0.0 {
        return Err(OperationsError::InvalidInput {
            reason: format!(
                "torus offset by {distance} would produce negative minor radius \
                 (original minor = {})",
                torus.minor_radius()
            ),
        });
    }

    let new_torus = remus_math::surfaces::ToroidalSurface::with_axis_and_ref_dir(
        torus.center(),
        torus.major_radius(),
        new_minor,
        torus.z_axis(),
        torus.x_axis(),
    )
    .map_err(OperationsError::Math)?;

    let z_axis = torus.z_axis();
    let center = torus.center();
    let radial_offset = |pt: Point3| -> Point3 {
        let to_center = Vec3::new(
            pt.x() - center.x(),
            pt.y() - center.y(),
            pt.z() - center.z(),
        );
        // Project to the plane perpendicular to the torus axis.
        let in_plane = to_center - z_axis * z_axis.dot(to_center);
        // Direction from the tube center circle to the point.
        if let Ok(ring_dir) = in_plane.normalize() {
            let tube_center = center + ring_dir * torus.major_radius();
            let to_tube = Vec3::new(
                pt.x() - tube_center.x(),
                pt.y() - tube_center.y(),
                pt.z() - tube_center.z(),
            );
            if let Ok(tube_dir) = to_tube.normalize() {
                pt + tube_dir * distance
            } else {
                pt
            }
        } else {
            pt
        }
    };

    let new_outer = offset_wire_by_fn(topo, outer_wire, &radial_offset)?;
    let mut new_inner = Vec::new();
    for &iw in inner_wires {
        new_inner.push(offset_wire_by_fn(topo, iw, &radial_offset)?);
    }

    let face_id = topo.add_face(remus_topology::face::Face::new(
        new_outer,
        new_inner,
        FaceSurface::Torus(new_torus),
    ));
    Ok(face_id)
}

/// Estimate surface curvature at parameter (u, v) using second derivatives.
///
/// Returns the maximum absolute principal curvature. Uses the second
/// fundamental form eigenvalues: `κ = (L·N - M²) / (E·G - F²)` for
/// Gaussian curvature, and `(E·N - 2·F·M + G·L) / (2·(E·G - F²))` for
/// mean curvature. The max principal curvature is `|H| + sqrt(H² - K)`.
fn estimate_curvature(nurbs: &remus_math::nurbs::NurbsSurface, u: f64, v: f64) -> f64 {
    let d = nurbs.derivatives(u, v, 2);
    if d.len() < 3 || d[0].len() < 3 {
        return 0.0;
    }

    let su = d[1][0]; // ∂S/∂u
    let sv = d[0][1]; // ∂S/∂v
    let suu = d[2][0]; // ∂²S/∂u²
    let suv = d[1][1]; // ∂²S/∂u∂v
    let svv = d[0][2]; // ∂²S/∂v²

    let n_raw = su.cross(sv);
    let n_len = n_raw.length();
    if n_len < 1e-20 {
        return 0.0;
    }
    let n = n_raw * (1.0 / n_len);

    // First fundamental form coefficients.
    let e_coeff = su.dot(su);
    let f_coeff = su.dot(sv);
    let g_coeff = sv.dot(sv);

    // Second fundamental form coefficients.
    let l_coeff = suu.dot(n);
    let m_coeff = suv.dot(n);
    let n_coeff = svv.dot(n);

    let denom = e_coeff * g_coeff - f_coeff * f_coeff;
    if denom.abs() < 1e-30 {
        return 0.0;
    }

    // Mean curvature H and Gaussian curvature K.
    let h = (e_coeff * n_coeff - 2.0 * f_coeff * m_coeff + g_coeff * l_coeff) / (2.0 * denom);
    let k = (l_coeff * n_coeff - m_coeff * m_coeff) / denom;

    // Max principal curvature: |H| + sqrt(max(H² - K, 0))
    let disc = (h * h - k).max(0.0).sqrt();
    (h.abs() + disc).abs()
}

fn validate_wire_source(
    topo: &Topology,
    wire_id: remus_topology::wire::WireId,
) -> Result<(), OperationsError> {
    use remus_topology::edge::EdgeCurve;

    for oriented in topo.wire(wire_id)?.edges() {
        let edge = topo.edge(oriented.edge())?;
        let start = topo.vertex(edge.start())?;
        let end = topo.vertex(edge.end())?;
        let tolerances = [start.tolerance(), end.tolerance()];
        if tolerances
            .into_iter()
            .any(|value| !value.is_finite() || value < 0.0)
            || edge
                .tolerance()
                .is_some_and(|value| !value.is_finite() || value < 0.0)
        {
            return Err(OperationsError::InvalidInput {
                reason: format!(
                    "offset_face source edge has invalid tolerance authority (start {}, end {}, \
                     edge {:?})",
                    start.tolerance(),
                    end.tolerance(),
                    edge.tolerance()
                ),
            });
        }
        if !matches!(edge.curve(), EdgeCurve::Line) {
            let range = edge
                .strict_domain()
                .map_err(|error| OperationsError::InvalidInput {
                    reason: format!("offset_face source edge lacks parameter authority: {error}"),
                })?;
            let tolerance = edge.effective_tolerance(start.tolerance().max(end.tolerance()));
            for (label, parameter, expected) in [
                ("start", range.0, start.point()),
                (
                    "midpoint",
                    f64::midpoint(range.0, range.1),
                    edge.curve().evaluate_with_endpoints(
                        f64::midpoint(range.0, range.1),
                        start.point(),
                        end.point(),
                    ),
                ),
                ("end", range.1, end.point()),
            ] {
                let actual =
                    edge.curve()
                        .evaluate_with_endpoints(parameter, start.point(), end.point());
                let residual = (actual - expected).length();
                if !residual.is_finite() || residual > tolerance {
                    return Err(OperationsError::InvalidInput {
                        reason: format!(
                            "offset_face source edge {label} misses its authority by {residual} \
                             (tolerance {tolerance})"
                        ),
                    });
                }
            }
        }
    }
    Ok(())
}

fn translated_edge_curve(
    curve: &remus_topology::edge::EdgeCurve,
    offset: Vec3,
) -> Result<remus_topology::edge::EdgeCurve, OperationsError> {
    use remus_topology::edge::EdgeCurve;

    Ok(match curve {
        EdgeCurve::Line => EdgeCurve::Line,
        EdgeCurve::Circle(circle) => EdgeCurve::Circle(
            remus_math::curves::Circle3D::with_axes(
                circle.center() + offset,
                circle.normal(),
                circle.radius(),
                circle.u_axis(),
                circle.v_axis(),
            )
            .map_err(OperationsError::Math)?,
        ),
        EdgeCurve::Ellipse(ellipse) => EdgeCurve::Ellipse(
            remus_math::curves::Ellipse3D::with_axes(
                ellipse.center() + offset,
                ellipse.normal(),
                ellipse.semi_major(),
                ellipse.semi_minor(),
                ellipse.u_axis(),
                ellipse.v_axis(),
            )
            .map_err(OperationsError::Math)?,
        ),
        EdgeCurve::Hyperbola(hyperbola) => EdgeCurve::Hyperbola(
            remus_math::curves::Hyperbola3D::with_axes(
                hyperbola.center() + offset,
                hyperbola.normal(),
                hyperbola.u_axis(),
                hyperbola.semi_major(),
                hyperbola.semi_minor(),
            )
            .map_err(OperationsError::Math)?,
        ),
        EdgeCurve::Parabola(parabola) => EdgeCurve::Parabola(
            remus_math::curves::Parabola3D::with_axes(
                parabola.vertex() + offset,
                parabola.axis_dir(),
                parabola.u_axis(),
                parabola.focal_length(),
            )
            .map_err(OperationsError::Math)?,
        ),
        EdgeCurve::PerpendicularCylinderSection(section) => {
            EdgeCurve::PerpendicularCylinderSection(Box::new(
                section
                    .translated(offset)
                    .map_err(|e| crate::perpendicular_section_refusal("offset face", e))?,
            ))
        }
        EdgeCurve::NurbsCurve(nurbs) => {
            let control_points = nurbs
                .control_points()
                .iter()
                .map(|point| *point + offset)
                .collect();
            EdgeCurve::NurbsCurve(
                remus_math::nurbs::NurbsCurve::new(
                    nurbs.degree(),
                    nurbs.knots().to_vec(),
                    control_points,
                    nurbs.weights().to_vec(),
                )
                .map_err(OperationsError::Math)?,
            )
        }
    })
}

fn certify_remapped_curve(
    curve: &remus_topology::edge::EdgeCurve,
    trim: (f64, f64),
    expected_start: Point3,
    expected_midpoint: Point3,
    expected_end: Point3,
    tolerance: f64,
    label: &str,
) -> Result<(), OperationsError> {
    for (site, parameter, expected) in [
        ("start", trim.0, expected_start),
        ("midpoint", f64::midpoint(trim.0, trim.1), expected_midpoint),
        ("end", trim.1, expected_end),
    ] {
        let residual = (curve.evaluate_with_endpoints(parameter, expected_start, expected_end)
            - expected)
            .length();
        if !residual.is_finite() || residual > tolerance {
            return Err(OperationsError::InvalidInput {
                reason: format!(
                    "offset_face {label} {site} changed curve authority by {residual} \
                     (tolerance {tolerance})"
                ),
            });
        }
    }
    Ok(())
}

struct WireEdgeSnapshot {
    start_id: remus_topology::vertex::VertexId,
    start: Point3,
    start_tolerance: f64,
    end_id: remus_topology::vertex::VertexId,
    end: Point3,
    end_tolerance: f64,
    edge_tolerance: Option<f64>,
    curve: remus_topology::edge::EdgeCurve,
    trim: Option<(f64, f64)>,
    forward: bool,
}

/// Offset all vertices in a wire using a position-dependent function.
fn offset_wire_by_fn(
    topo: &mut Topology,
    wire_id: remus_topology::wire::WireId,
    offset_fn: &dyn Fn(Point3) -> Point3,
) -> Result<remus_topology::wire::WireId, OperationsError> {
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let wire = topo.wire(wire_id)?;
    let edges = wire.edges().to_vec();

    // Snapshot then allocate.
    let mut snaps = Vec::new();
    for oe in &edges {
        let edge = topo.edge(oe.edge())?;
        if !matches!(edge.curve(), EdgeCurve::Line) {
            return Err(OperationsError::Unsupported {
                operation: "offset_face",
                reason: format!(
                    "non-affine analytic-surface boundary remapping for `{}` edges is not exact",
                    edge.curve().type_tag()
                ),
            });
        }
        let start = topo.vertex(edge.start())?;
        let end = topo.vertex(edge.end())?;
        snaps.push(WireEdgeSnapshot {
            start_id: edge.start(),
            start: start.point(),
            start_tolerance: start.tolerance(),
            end_id: edge.end(),
            end: end.point(),
            end_tolerance: end.tolerance(),
            edge_tolerance: edge.tolerance(),
            curve: edge.curve().clone(),
            trim: None,
            forward: oe.is_forward(),
        });
    }

    let mut new_oriented = Vec::new();
    let mut vertex_map = std::collections::HashMap::new();
    for snapshot in snaps {
        let new_start = *vertex_map
            .entry(snapshot.start_id.index())
            .or_insert_with(|| {
                topo.add_vertex(Vertex::new(
                    offset_fn(snapshot.start),
                    snapshot.start_tolerance,
                ))
            });
        let new_end = *vertex_map
            .entry(snapshot.end_id.index())
            .or_insert_with(|| {
                topo.add_vertex(Vertex::new(offset_fn(snapshot.end), snapshot.end_tolerance))
            });
        let new_edge = topo.add_edge(Edge::with_tolerance(
            new_start,
            new_end,
            snapshot.curve,
            snapshot.edge_tolerance,
        ));
        new_oriented.push(OrientedEdge::new(new_edge, snapshot.forward));
    }

    let new_wire = topo.add_wire(Wire::new(new_oriented, true)?);
    Ok(new_wire)
}

/// Offset all vertices in a wire by a constant vector.
fn offset_wire_vertices(
    topo: &mut Topology,
    wire_id: remus_topology::wire::WireId,
    offset: Vec3,
) -> Result<remus_topology::wire::WireId, OperationsError> {
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let wire = topo.wire(wire_id)?;
    let edges = wire.edges().to_vec();

    // Snapshot then allocate.
    let mut edge_snaps = Vec::new();
    for oe in &edges {
        let edge = topo.edge(oe.edge())?;
        let start = topo.vertex(edge.start())?;
        let end = topo.vertex(edge.end())?;
        let trim = if matches!(edge.curve(), EdgeCurve::Line) {
            None
        } else {
            Some(
                edge.strict_domain()
                    .map_err(|error| OperationsError::InvalidInput {
                        reason: format!("planar offset edge lacks parameter authority: {error}"),
                    })?,
            )
        };
        let translated = translated_edge_curve(edge.curve(), offset)?;
        if let Some(range) = trim {
            let tolerance = edge.effective_tolerance(start.tolerance().max(end.tolerance()));
            let source_midpoint = edge.curve().evaluate_with_endpoints(
                f64::midpoint(range.0, range.1),
                start.point(),
                end.point(),
            );
            certify_remapped_curve(
                &translated,
                range,
                start.point() + offset,
                source_midpoint + offset,
                end.point() + offset,
                tolerance,
                "translated boundary",
            )?;
        }
        edge_snaps.push(WireEdgeSnapshot {
            start_id: edge.start(),
            start: start.point(),
            start_tolerance: start.tolerance(),
            end_id: edge.end(),
            end: end.point(),
            end_tolerance: end.tolerance(),
            edge_tolerance: edge.tolerance(),
            curve: translated,
            trim,
            forward: oe.is_forward(),
        });
    }

    let mut new_oriented = Vec::new();
    let mut vertex_map = std::collections::HashMap::new();
    for snapshot in edge_snaps {
        let new_start = *vertex_map
            .entry(snapshot.start_id.index())
            .or_insert_with(|| {
                topo.add_vertex(Vertex::new(
                    snapshot.start + offset,
                    snapshot.start_tolerance,
                ))
            });
        let new_end = *vertex_map
            .entry(snapshot.end_id.index())
            .or_insert_with(|| {
                topo.add_vertex(Vertex::new(snapshot.end + offset, snapshot.end_tolerance))
            });
        let mut edge =
            Edge::with_tolerance(new_start, new_end, snapshot.curve, snapshot.edge_tolerance);
        edge.set_trim(snapshot.trim);
        edge.strict_domain()
            .map_err(|error| OperationsError::InvalidInput {
                reason: format!("planar offset edge has invalid parameter authority: {error}"),
            })?;
        let new_edge = topo.add_edge(edge);
        new_oriented.push(OrientedEdge::new(new_edge, snapshot.forward));
    }

    let new_wire = topo.add_wire(Wire::new(new_oriented, true)?);
    Ok(new_wire)
}

/// Offset wire vertices along the NURBS surface normal at their closest
/// parametric position.
fn offset_wire_along_nurbs(
    topo: &mut Topology,
    wire_id: remus_topology::wire::WireId,
    nurbs: &remus_math::nurbs::NurbsSurface,
    distance: f64,
) -> Result<remus_topology::wire::WireId, OperationsError> {
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let wire = topo.wire(wire_id)?;
    let edges = wire.edges().to_vec();

    // Snapshot then compute offsets.
    let mut snaps = Vec::new();
    for oe in &edges {
        let edge = topo.edge(oe.edge())?;
        let start = topo.vertex(edge.start())?;
        let end = topo.vertex(edge.end())?;
        snaps.push((
            edge.start(),
            start.point(),
            start.tolerance(),
            edge.end(),
            end.point(),
            end.tolerance(),
            oe.is_forward(),
        ));
    }

    let mut new_oriented = Vec::new();
    let mut vertex_map = std::collections::HashMap::new();
    for (start_id, start_pt, start_tol, end_id, end_pt, end_tol, forward) in snaps {
        let new_start_pt = offset_point_on_surface(nurbs, start_pt, distance)?;
        let new_end_pt = offset_point_on_surface(nurbs, end_pt, distance)?;

        let new_start = *vertex_map
            .entry(start_id.index())
            .or_insert_with(|| topo.add_vertex(Vertex::new(new_start_pt, start_tol)));
        let new_end = *vertex_map
            .entry(end_id.index())
            .or_insert_with(|| topo.add_vertex(Vertex::new(new_end_pt, end_tol)));
        let new_edge = topo.add_edge(Edge::new(new_start, new_end, EdgeCurve::Line));
        new_oriented.push(OrientedEdge::new(new_edge, forward));
    }

    let new_wire = topo.add_wire(Wire::new(new_oriented, true)?);
    Ok(new_wire)
}

/// Offset a single point along the surface normal at its closest parametric
/// position on the NURBS surface.
fn offset_point_on_surface(
    nurbs: &remus_math::nurbs::NurbsSurface,
    point: Point3,
    distance: f64,
) -> Result<Point3, OperationsError> {
    use remus_math::nurbs::projection::project_point_to_surface;

    let tol = Tolerance::new();
    let proj = project_point_to_surface(nurbs, point, tol.linear).map_err(|e| {
        OperationsError::InvalidInput {
            reason: format!("surface projection failed: {e}"),
        }
    })?;
    let u = proj.u;
    let v = proj.v;
    let normal = nurbs
        .normal(u, v)
        .map_err(|e| OperationsError::InvalidInput {
            reason: format!("NURBS normal at ({u}, {v}) failed: {e}"),
        })?;

    Ok(Point3::new(
        normal.x().mul_add(distance, point.x()),
        normal.y().mul_add(distance, point.y()),
        normal.z().mul_add(distance, point.z()),
    ))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, deprecated)]

    use remus_topology::Topology;
    use remus_topology::test_utils::make_unit_square_face;

    use super::*;

    #[test]
    fn offset_planar_face_outward() {
        let mut topo = Topology::new();
        let face = make_unit_square_face(&mut topo);

        let offset = offset_face(&mut topo, face, 1.0, 10).unwrap();

        // The offset face should have a shifted plane.
        let offset_face = topo.face(offset).unwrap();
        match offset_face.surface() {
            FaceSurface::Plane { normal, d } => {
                // Unit square face is on z=0, normal=(0,0,1), d=0.
                // Offset by 1.0 should give d=1.0.
                assert!((normal.z() - 1.0).abs() < 1e-6);
                assert!((d - 1.0).abs() < 1e-6);
            }
            _ => panic!("expected planar surface"),
        }
    }

    #[test]
    fn offset_planar_face_inward() {
        let mut topo = Topology::new();
        let face = make_unit_square_face(&mut topo);

        let offset = offset_face(&mut topo, face, -0.5, 10).unwrap();

        let offset_face = topo.face(offset).unwrap();
        match offset_face.surface() {
            FaceSurface::Plane { d, .. } => {
                assert!((d - (-0.5)).abs() < 1e-6);
            }
            _ => panic!("expected planar surface"),
        }
    }

    #[test]
    fn offset_zero_returns_copy() {
        let mut topo = Topology::new();
        let face = make_unit_square_face(&mut topo);

        let offset = offset_face(&mut topo, face, 0.0, 10).unwrap();

        // Should return a different face ID (it's a copy).
        assert_ne!(face, offset);

        // But same surface properties.
        let original = topo.face(face).unwrap();
        let copied = topo.face(offset).unwrap();
        match (original.surface(), copied.surface()) {
            (
                FaceSurface::Plane { normal: n1, d: d1 },
                FaceSurface::Plane { normal: n2, d: d2 },
            ) => {
                assert!((n1.x() - n2.x()).abs() < 1e-10);
                assert!((n1.y() - n2.y()).abs() < 1e-10);
                assert!((n1.z() - n2.z()).abs() < 1e-10);
                assert!((d1 - d2).abs() < 1e-10);
            }
            _ => panic!("expected both planar"),
        }
    }

    #[test]
    fn offset_zero_preflights_all_inner_wires_atomically() {
        use remus_math::curves::Circle3D;
        use remus_topology::edge::{Edge, EdgeCurve};
        use remus_topology::face::Face;
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::{OrientedEdge, Wire};

        let mut topo = Topology::new();
        let base_face = make_unit_square_face(&mut topo);
        let outer = topo.face(base_face).unwrap().outer_wire();
        let circle =
            Circle3D::new(Point3::new(0.5, 0.5, 0.0), Vec3::new(0.0, 0.0, 1.0), 0.2).unwrap();
        let seam = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        let trimless = topo.add_edge(Edge::new(seam, seam, EdgeCurve::Circle(circle)));
        let inner =
            topo.add_wire(Wire::new(vec![OrientedEdge::new(trimless, true)], true).unwrap());
        let face = topo.add_face(Face::new(
            outer,
            vec![inner],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));
        let before = (
            topo.num_vertices(),
            topo.num_edges(),
            topo.num_wires(),
            topo.num_faces(),
        );

        let error = offset_face(&mut topo, face, 0.0, 8).unwrap_err();
        assert!(error.to_string().contains("parameter authority"));
        assert_eq!(
            before,
            (
                topo.num_vertices(),
                topo.num_edges(),
                topo.num_wires(),
                topo.num_faces(),
            )
        );
    }

    #[test]
    fn offset_face_preserves_vertex_count() {
        let mut topo = Topology::new();
        let face = make_unit_square_face(&mut topo);

        let offset = offset_face(&mut topo, face, 2.0, 10).unwrap();

        // Count vertices in original vs offset.
        let orig_face = topo.face(face).unwrap();
        let offset_face = topo.face(offset).unwrap();

        let orig_wire = topo.wire(orig_face.outer_wire()).unwrap();
        let off_wire = topo.wire(offset_face.outer_wire()).unwrap();

        assert_eq!(orig_wire.edges().len(), off_wire.edges().len());
    }

    #[test]
    fn offset_vertices_are_shifted() {
        let mut topo = Topology::new();
        let face = make_unit_square_face(&mut topo);

        let offset = offset_face(&mut topo, face, 3.0, 10).unwrap();

        // Get a vertex from the offset face and check it's shifted.
        let off_face = topo.face(offset).unwrap();
        let off_wire = topo.wire(off_face.outer_wire()).unwrap();
        let first_edge = off_wire.edges()[0];
        let edge = topo.edge(first_edge.edge()).unwrap();
        let vert = topo.vertex(edge.start()).unwrap();

        // Original unit square has vertices at z=0.
        // Offset of 3.0 along +Z normal should give z=3.0.
        assert!(
            (vert.point().z() - 3.0).abs() < 1e-6,
            "expected z=3.0, got z={}",
            vert.point().z()
        );
    }

    /// Build a flat bilinear NURBS face on the XY plane (z = `z_height`).
    ///
    /// Degree-1 in both u and v, 2×2 control points, clamped knot vectors.
    /// The wire has 4 line-edges forming a unit square at `z_height`.
    fn make_flat_nurbs_face(topo: &mut Topology, z_height: f64) -> FaceId {
        use remus_math::nurbs::NurbsSurface;
        use remus_math::vec::Point3 as P;
        use remus_topology::edge::{Edge, EdgeCurve};
        use remus_topology::face::Face;
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::{OrientedEdge, Wire};

        // 2×2 control-point grid spanning [0,1]×[0,1] at given z.
        let ctrl = vec![
            vec![P::new(0.0, 0.0, z_height), P::new(1.0, 0.0, z_height)],
            vec![P::new(0.0, 1.0, z_height), P::new(1.0, 1.0, z_height)],
        ];
        let weights = vec![vec![1.0_f64, 1.0], vec![1.0, 1.0]];
        // Clamped knot vector for degree 1, 2 control points: [0,0,1,1]
        let knots = vec![0.0, 0.0, 1.0, 1.0];
        let nurbs = NurbsSurface::new(1, 1, knots.clone(), knots, ctrl, weights).unwrap();

        // Wire: unit square in XY at z_height.
        let tol = 1e-7;
        let v0 = topo.add_vertex(Vertex::new(P::new(0.0, 0.0, z_height), tol));
        let v1 = topo.add_vertex(Vertex::new(P::new(1.0, 0.0, z_height), tol));
        let v2 = topo.add_vertex(Vertex::new(P::new(1.0, 1.0, z_height), tol));
        let v3 = topo.add_vertex(Vertex::new(P::new(0.0, 1.0, z_height), tol));

        let e0 = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
        let e1 = topo.add_edge(Edge::new(v1, v2, EdgeCurve::Line));
        let e2 = topo.add_edge(Edge::new(v2, v3, EdgeCurve::Line));
        let e3 = topo.add_edge(Edge::new(v3, v0, EdgeCurve::Line));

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
        let wid = topo.add_wire(wire);

        topo.add_face(Face::new(wid, vec![], FaceSurface::Nurbs(nurbs)))
    }

    #[test]
    fn offset_nurbs_face_outward_produces_nurbs_surface() {
        let mut topo = Topology::new();
        let face = make_flat_nurbs_face(&mut topo, 0.0);

        let offset_id = offset_face(&mut topo, face, 1.0, 6).unwrap();

        // The result must carry a NURBS surface.
        let off_face = topo.face(offset_id).unwrap();
        assert!(
            matches!(off_face.surface(), FaceSurface::Nurbs(_)),
            "expected NURBS surface after NURBS offset"
        );
    }

    #[test]
    fn nurbs_offset_rejects_excessive_grid_before_mutation() {
        let mut topo = Topology::new();
        let face = make_flat_nurbs_face(&mut topo, 0.0);
        let before = (topo.num_vertices(), topo.num_edges(), topo.num_faces());
        for samples in [101, 10_000, usize::MAX] {
            let error = offset_face_with_quality(&mut topo, face, 0.5, Some(samples)).unwrap_err();
            assert!(error.to_string().contains("sample grid"), "{error}");
            assert_eq!(
                (topo.num_vertices(), topo.num_edges(), topo.num_faces()),
                before
            );
        }
    }

    #[test]
    fn nurbs_offset_bounds_the_actual_refined_grid() {
        let mut topo = Topology::new();
        let face = make_flat_nurbs_face(&mut topo, 0.0);
        let original = topo.face(face).unwrap().clone();
        // A nearly uniform, gently curved patch refines each interval with
        // three extra points: 26 coarse rows become 101 refined rows.
        let points: Vec<Vec<_>> = (0..3)
            .map(|i| {
                (0..3)
                    .map(|j| {
                        let u = f64::from(i) / 2.0;
                        let v = f64::from(j) / 2.0;
                        Point3::new(u, v, 0.001 * (u * u + v * v))
                    })
                    .collect()
            })
            .collect();
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let surface = remus_math::nurbs::NurbsSurface::new(
            2,
            2,
            knots.clone(),
            knots,
            points,
            vec![vec![1.0; 3]; 3],
        )
        .unwrap();
        let curved = topo.add_face(remus_topology::face::Face::new(
            original.outer_wire(),
            vec![],
            FaceSurface::Nurbs(surface),
        ));
        let before = (topo.num_vertices(), topo.num_edges(), topo.num_faces());
        let error = offset_face_with_quality(&mut topo, curved, 0.5, Some(26)).unwrap_err();
        assert!(error.to_string().contains("101 x 101"), "{error}");
        assert_eq!(
            (topo.num_vertices(), topo.num_edges(), topo.num_faces()),
            before
        );
        assert!(validate_offset_grid(100, 100).is_ok());
        assert!(validate_offset_grid(101, 100).is_err());
        assert!(validate_offset_grid(usize::MAX, usize::MAX).is_err());
    }

    #[test]
    fn offset_nurbs_face_new_id_differs_from_original() {
        let mut topo = Topology::new();
        let face = make_flat_nurbs_face(&mut topo, 0.0);

        let offset_id = offset_face(&mut topo, face, 0.5, 6).unwrap();

        assert_ne!(face, offset_id, "offset should return a new face ID");
    }

    #[test]
    fn offset_nurbs_face_wire_has_same_edge_count() {
        let mut topo = Topology::new();
        let face = make_flat_nurbs_face(&mut topo, 0.0);

        let offset_id = offset_face(&mut topo, face, 1.0, 6).unwrap();

        let orig_wire = topo.wire(topo.face(face).unwrap().outer_wire()).unwrap();
        let off_wire = topo
            .wire(topo.face(offset_id).unwrap().outer_wire())
            .unwrap();
        assert_eq!(
            orig_wire.edges().len(),
            off_wire.edges().len(),
            "offset wire should have the same edge count as the original"
        );
    }

    #[test]
    fn offset_nurbs_face_negative_distance() {
        let mut topo = Topology::new();
        // Place the surface at z=2 so a negative offset moves it toward z=1.
        let face = make_flat_nurbs_face(&mut topo, 0.0);

        let offset_id = offset_face(&mut topo, face, -0.5, 6).unwrap();

        // Result is still a valid NURBS face.
        let off_face = topo.face(offset_id).unwrap();
        assert!(matches!(off_face.surface(), FaceSurface::Nurbs(_)));
    }

    #[test]
    fn offset_nurbs_face_very_small_distance() {
        let mut topo = Topology::new();
        let face = make_flat_nurbs_face(&mut topo, 0.0);

        // A distance well above the linear tolerance (1e-7) but very small.
        let offset_id = offset_face(&mut topo, face, 1e-4, 6).unwrap();

        let off_face = topo.face(offset_id).unwrap();
        assert!(matches!(off_face.surface(), FaceSurface::Nurbs(_)));
    }

    #[test]
    fn offset_nurbs_face_zero_returns_copy() {
        let mut topo = Topology::new();
        let face = make_flat_nurbs_face(&mut topo, 0.0);

        // Exactly zero: should go through the copy_face path, keeping NURBS.
        let copy_id = offset_face(&mut topo, face, 0.0, 6).unwrap();

        assert_ne!(face, copy_id);
        let copy_face = topo.face(copy_id).unwrap();
        assert!(
            matches!(copy_face.surface(), FaceSurface::Nurbs(_)),
            "zero offset of NURBS face should still be NURBS"
        );
    }

    #[test]
    fn offset_cylinder_face_preserves_type() {
        use remus_math::surfaces::CylindricalSurface;
        use remus_math::vec::{Point3 as P, Vec3};
        use remus_topology::edge::{Edge, EdgeCurve};
        use remus_topology::face::Face;
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::{OrientedEdge, Wire};

        let mut topo = Topology::new();

        let tol = 1e-7;
        let v0 = topo.add_vertex(Vertex::new(P::new(1.0, 0.0, 0.0), tol));
        let v1 = topo.add_vertex(Vertex::new(P::new(0.0, 1.0, 0.0), tol));
        let v2 = topo.add_vertex(Vertex::new(P::new(0.0, 1.0, 1.0), tol));
        let v3 = topo.add_vertex(Vertex::new(P::new(1.0, 0.0, 1.0), tol));
        let e0 = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
        let e1 = topo.add_edge(Edge::new(v1, v2, EdgeCurve::Line));
        let e2 = topo.add_edge(Edge::new(v2, v3, EdgeCurve::Line));
        let e3 = topo.add_edge(Edge::new(v3, v0, EdgeCurve::Line));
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
        let wid = topo.add_wire(wire);
        let cyl =
            CylindricalSurface::new(P::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        let face_id = topo.add_face(Face::new(wid, vec![], FaceSurface::Cylinder(cyl)));

        // Offset should succeed and produce a cylinder with larger radius.
        let result = offset_face(&mut topo, face_id, 0.5, 6).unwrap();
        let off_face = topo.face(result).unwrap();
        match off_face.surface() {
            FaceSurface::Cylinder(cyl) => {
                assert!(
                    (cyl.radius() - 1.5).abs() < 1e-10,
                    "offset cylinder radius should be 1.5, got {}",
                    cyl.radius()
                );
            }
            _ => panic!("expected cylinder surface after offset"),
        }
    }

    #[test]
    fn offset_cylinder_negative_radius_error() {
        use remus_math::surfaces::CylindricalSurface;
        use remus_math::vec::{Point3 as P, Vec3};
        use remus_topology::edge::{Edge, EdgeCurve};
        use remus_topology::face::Face;
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::{OrientedEdge, Wire};

        let mut topo = Topology::new();

        let tol = 1e-7;
        let v0 = topo.add_vertex(Vertex::new(P::new(0.5, 0.0, 0.0), tol));
        let v1 = topo.add_vertex(Vertex::new(P::new(0.0, 0.5, 0.0), tol));
        let e0 = topo.add_edge(Edge::new(v0, v1, EdgeCurve::Line));
        let e1 = topo.add_edge(Edge::new(v1, v0, EdgeCurve::Line));
        let wire = Wire::new(
            vec![OrientedEdge::new(e0, true), OrientedEdge::new(e1, true)],
            true,
        )
        .unwrap();
        let wid = topo.add_wire(wire);
        let cyl =
            CylindricalSurface::new(P::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 0.5).unwrap();
        let face_id = topo.add_face(Face::new(wid, vec![], FaceSurface::Cylinder(cyl)));

        // Offset by -0.6 would produce negative radius.
        let result = offset_face(&mut topo, face_id, -0.6, 6);
        assert!(
            result.is_err(),
            "negative-radius cylinder offset should fail"
        );
    }

    #[test]
    fn offset_nurbs_face_large_distance() {
        let mut topo = Topology::new();
        let face = make_flat_nurbs_face(&mut topo, 0.0);

        // A large positive offset should still succeed (the surface is flat so
        // normals are uniform and well-defined everywhere).
        let offset_id = offset_face(&mut topo, face, 100.0, 8).unwrap();

        let off_face = topo.face(offset_id).unwrap();
        assert!(matches!(off_face.surface(), FaceSurface::Nurbs(_)));
    }

    #[test]
    fn offset_nurbs_face_minimum_samples_clamped() {
        let mut topo = Topology::new();
        let face = make_flat_nurbs_face(&mut topo, 0.0);

        // Passing samples=1 should be clamped to 4 internally and still succeed.
        let offset_id = offset_face(&mut topo, face, 1.0, 1).unwrap();

        let off_face = topo.face(offset_id).unwrap();
        assert!(matches!(off_face.surface(), FaceSurface::Nurbs(_)));
    }
}
