// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Closed-form and semi-analytic intersections of analytic surfaces with planes.
//!
//! Provides specialized intersection algorithms for cylinder, cone, sphere,
//! and torus surfaces with planes, as well as a general marching approach
//! for analytic-analytic surface intersections.

use crate::compact_sort::CompactSort;
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, SQRT_2, TAU};

use crate::MathError;
use crate::curves::{Circle3D, Ellipse3D, Hyperbola3D};
use crate::fma::FusedMulAdd;
use crate::frame::Frame3;
use crate::intersect::ContactKind;
use crate::nurbs::fitting::interpolate;
use crate::nurbs::intersection::{IntersectionCurve, IntersectionPoint};
use crate::surfaces::{ConicalSurface, CylindricalSurface, SphericalSurface, ToroidalSurface};
use crate::tolerance::Tolerance;
use crate::vec::{Point3, Vec3};

mod line_torus;
pub use line_torus::LineTorusContact;
pub use perpendicular_cylinders::{
    PerpendicularCylinderSection, exact_perpendicular_cylinder_sections,
};

/// Tight arithmetic envelope for identities assembled from normalized carrier
/// axes. A wider band is left unresolved by qualified callers; it is never
/// promoted to a different exact section family.
pub(crate) const EXACT_SECTION_IDENTITY_EPS: f64 = 4.0 * f64::EPSILON;

/// Roundoff envelope used to make a deterministic orientation choice after an
/// exact special-section identity has already been proven.
const EXACT_SECTION_ANGULAR_EPS: f64 = 64.0 * f64::EPSILON;

/// Normalize a finite plane equation without changing the represented plane.
///
/// Public plane operands are intentionally accepted up to a non-zero scalar
/// multiple. Every closed-form routine below assumes a unit normal, so this is
/// the single boundary at which that invariant is established.
pub(crate) fn normalize_plane_equation(normal: Vec3, d: f64) -> Result<(Vec3, f64), MathError> {
    let finite_normal = normal.x().is_finite() && normal.y().is_finite() && normal.z().is_finite();
    if !finite_normal || !d.is_finite() {
        return Err(MathError::ParameterOutOfRange {
            value: if d.is_finite() { normal.length() } else { d },
            min: -f64::MAX,
            max: f64::MAX,
        });
    }

    // Analytic carriers and transformed placement axes are already normalized
    // to floating-point roundoff. Preserve their components verbatim so an
    // identity such as `plane_normal == carrier_axis` remains provable after
    // crossing this API boundary.
    let original_length = normal.length();
    if original_length.is_finite() && (original_length - 1.0).abs() <= 8.0 * f64::EPSILON {
        return Ok((normal, d));
    }

    // Scale first so a finite but very large normal does not overflow its
    // squared length. Dividing `d` in the same two stages preserves the plane.
    let scale = normal.x().abs().max(normal.y().abs()).max(normal.z().abs());
    if scale == 0.0 {
        return Err(MathError::ZeroVector);
    }
    let scaled = Vec3::new(normal.x() / scale, normal.y() / scale, normal.z() / scale);
    let scaled_length = scaled.length();
    if !scaled_length.is_finite() || scaled_length < f64::MIN_POSITIVE {
        return Err(MathError::ZeroVector);
    }
    let unit = scaled * (1.0 / scaled_length);
    let unit_d = (d / scale) / scaled_length;
    if !unit_d.is_finite() {
        return Err(MathError::ParameterOutOfRange {
            value: unit_d,
            min: -f64::MAX,
            max: f64::MAX,
        });
    }
    Ok((unit, unit_d))
}

fn normalize_analytic_plane(
    surface: AnalyticSurface<'_>,
) -> Result<AnalyticSurface<'_>, MathError> {
    if let AnalyticSurface::Plane { normal, d } = surface {
        let (normal, d) = normalize_plane_equation(normal, d)?;
        Ok(AnalyticSurface::Plane { normal, d })
    } else {
        Ok(surface)
    }
}

/// Exact curve type resulting from plane-analytic surface intersection.
#[derive(Debug, Clone)]
pub enum ExactIntersectionCurve {
    /// A circle (plane perpendicular to axis of cylinder/cone/sphere).
    Circle(Circle3D),
    /// An ellipse (plane oblique to cylinder/cone axis).
    Ellipse(Ellipse3D),
    /// A straight line (plane/plane intersection, or a plane parallel to a
    /// cylinder/cone axis): a point and a unit direction.
    Line {
        /// A point on the line.
        point: Point3,
        /// Unit direction along the line.
        direction: Vec3,
    },
    /// Fallback to sampled point chain (general torus and degenerate cases).
    Points(Vec<Point3>),
}

/// Contact classification for a proven exact plane-torus special section.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ExactSectionContact {
    /// The plane crosses the torus along every returned circle.
    Transversal,
    /// The plane is tangent to the torus along the returned circle.
    Tangential,
}

/// A plane-torus configuration whose complete intersection is known in
/// closed form.
pub(crate) struct ExactPlaneTorusSection {
    pub(crate) circles: Vec<Circle3D>,
    pub(crate) contact: ExactSectionContact,
}

/// Compute exact intersection curves between a plane and an analytic surface.
///
/// Returns exact circles, ellipses, or lines for the established legacy
/// surface families. Plane-torus intersections remain sampled here even for
/// special sections: boolean trimming currently depends on their sampled-chain
/// representation. Call [`crate::intersect::intersect_surfaces`] for qualified
/// exact axis-normal and meridian ring-torus sections.
///
/// The plane is defined by `dot(normal, p) = d`. Any finite non-zero scaling
/// of both `normal` and `d` is accepted and normalized before dispatch.
///
/// # Errors
///
/// Returns an error if the intersection computation fails.
pub fn exact_plane_analytic(
    surface: AnalyticSurface<'_>,
    plane_normal: Vec3,
    plane_d: f64,
) -> Result<Vec<ExactIntersectionCurve>, MathError> {
    exact_plane_analytic_bounded(surface, plane_normal, plane_d, None)
}

/// [`exact_plane_analytic`] with an optional trim-aware cone parameter bound.
///
/// Callers intersecting a finite conical face should supply the largest cone
/// generator parameter that can reach the face bounds. This keeps unbounded
/// parabola/hyperbola sampling finite without dropping a distant valid span.
///
/// # Errors
///
/// Returns an error when the supplied surface or plane cannot produce a
/// numerically valid analytic or sampled intersection.
pub fn exact_plane_analytic_bounded(
    surface: AnalyticSurface<'_>,
    plane_normal: Vec3,
    plane_d: f64,
    cone_v_max: Option<f64>,
) -> Result<Vec<ExactIntersectionCurve>, MathError> {
    let (plane_normal, plane_d) = normalize_plane_equation(plane_normal, plane_d)?;
    let surface = normalize_analytic_plane(surface)?;
    match surface {
        AnalyticSurface::Cylinder(cyl) => exact_plane_cylinder(cyl, plane_normal, plane_d),
        AnalyticSurface::Sphere(sphere) => exact_plane_sphere(sphere, plane_normal, plane_d),
        AnalyticSurface::Cone(cone) => exact_plane_cone(cone, plane_normal, plane_d, cone_v_max),
        AnalyticSurface::Torus(torus) => {
            let chains = sample_plane_torus(torus, plane_normal, plane_d)?;
            Ok(chains
                .into_iter()
                .map(ExactIntersectionCurve::Points)
                .collect())
        }
        AnalyticSurface::Plane { normal, d } => {
            // Plane × plane: the exact intersection line, or nothing when
            // the planes are parallel or coincident.
            Ok(
                crate::plane::plane_plane_intersection(normal, d, plane_normal, plane_d, 1e-12)
                    .into_iter()
                    .map(|(point, direction)| ExactIntersectionCurve::Line { point, direction })
                    .collect(),
            )
        }
    }
}

/// Exact plane-cylinder intersection.
///
/// - Plane perpendicular to axis → `Circle3D`
/// - Plane oblique to axis → `Ellipse3D`
/// - Plane parallel to axis → legacy sampled-point chains
fn exact_plane_cylinder(
    cyl: &CylindricalSurface,
    normal: Vec3,
    d: f64,
) -> Result<Vec<ExactIntersectionCurve>, MathError> {
    let axis = cyl.axis();
    let cos_theta = normal.dot(axis).abs();
    let r = cyl.radius();

    if cos_theta < 1e-10 {
        let chains = sample_plane_cylinder(cyl, normal, d)?;
        return Ok(chains
            .into_iter()
            .map(ExactIntersectionCurve::Points)
            .collect());
    }

    // Find where axis intersects the plane: axis_point + t*axis, dot(normal, P) = d
    // t = (d - dot(normal, origin)) / dot(normal, axis)
    let n_dot_axis = normal.dot(axis);
    let n_dot_origin = dot_np(normal, cyl.origin());
    let t = (d - n_dot_origin) / n_dot_axis;
    let center_on_axis = Point3::new(
        cyl.origin().x() + t * axis.x(),
        cyl.origin().y() + t * axis.y(),
        cyl.origin().z() + t * axis.z(),
    );

    if cos_theta > 1.0 - 1e-10 {
        // Plane perpendicular to axis → Circle
        let circle = Circle3D::new(center_on_axis, normal, r)?;
        Ok(vec![ExactIntersectionCurve::Circle(circle)])
    } else {
        // Oblique plane → Ellipse
        // Semi-minor = r (the cylinder radius, unchanged)
        // Semi-major = r / cos(θ) where θ = angle between plane normal and axis
        let semi_minor = r;
        let semi_major = r / cos_theta;

        // The major axis direction lies in the intersection of the plane
        // with the plane containing the axis and the plane normal.
        // It's the projection of the axis onto the cutting plane, normalized.
        let axis_proj = Vec3::new(
            axis.x() - n_dot_axis * normal.x(),
            axis.y() - n_dot_axis * normal.y(),
            axis.z() - n_dot_axis * normal.z(),
        );
        let u_axis = axis_proj.normalize()?;
        let v_axis = normal.cross(u_axis);

        let ellipse = Ellipse3D::with_axes(
            center_on_axis,
            normal,
            semi_major,
            semi_minor,
            u_axis,
            v_axis,
        )?;
        Ok(vec![ExactIntersectionCurve::Ellipse(ellipse)])
    }
}

/// Recognize the two complete, closed-form plane sections of a ring torus.
///
/// - A plane normal to the torus axis produces zero, one tangent, or two
///   concentric circles.
/// - A meridian plane containing the torus axis produces the two tube
///   circles.
///
/// `None` means the configuration is outside this deliberately bounded
/// support and must use the general degree-four fallback. `Some` with no
/// circles is a proven disjoint axis-normal section. Horn and spindle tori
/// are left to the fallback because their degenerate/overlapping special
/// sections need a richer result model than disjoint ring-torus circles.
pub(crate) fn exact_plane_torus_special(
    torus: &ToroidalSurface,
    normal: Vec3,
    d: f64,
) -> Result<Option<ExactPlaneTorusSection>, MathError> {
    let major = torus.major_radius();
    let minor = torus.minor_radius();
    if major <= minor {
        return Ok(None);
    }

    let axis = torus.z_axis();
    let center = torus.center();
    let n_dot_axis = normal.dot(axis);
    let center_signed = dot_np(normal, center) - d;
    let linear_eps =
        plane_section_roundoff(normal, d, center, major + minor) / n_dot_axis.abs().max(1.0);

    if normal.cross(axis).length() <= EXACT_SECTION_IDENTITY_EPS {
        let height = -center_signed / n_dot_axis;
        let abs_height = height.abs();
        if !height.is_finite() {
            return Ok(None);
        }

        // Topology may only collapse to one tangent circle when the computed
        // height is exactly the minor radius. A placement-sized roundoff band
        // must never merge a genuine pair of nearby circles. Values whose
        // inside/outside sign is not resolved by the arithmetic bound remain
        // explicitly unsupported.
        let gap = minor - abs_height;
        let local_tangent_eps = 8.0 * f64::EPSILON * minor.max(f64::MIN_POSITIVE);
        if abs_height.to_bits() == minor.to_bits() || gap.abs() <= local_tangent_eps {
            let section_center = center + axis * height;
            let circle = Circle3D::new_with_ref(section_center, axis, major, torus.x_axis())?;
            return Ok(Some(ExactPlaneTorusSection {
                circles: vec![circle],
                contact: ExactSectionContact::Tangential,
            }));
        }
        if gap.abs() <= linear_eps {
            return Ok(None);
        }
        if gap < 0.0 {
            return Ok(Some(ExactPlaneTorusSection {
                circles: vec![],
                contact: ExactSectionContact::Transversal,
            }));
        }

        let section_center = center + axis * height;
        let radial_offset = (minor.fma(minor, -(height * height))).sqrt();
        if !radial_offset.is_finite() || radial_offset == 0.0 {
            return Ok(None);
        }
        let inner =
            Circle3D::new_with_ref(section_center, axis, major - radial_offset, torus.x_axis())?;
        let outer =
            Circle3D::new_with_ref(section_center, axis, major + radial_offset, torus.x_axis())?;
        return Ok(Some(ExactPlaneTorusSection {
            circles: vec![inner, outer],
            contact: ExactSectionContact::Transversal,
        }));
    }

    if n_dot_axis.abs() <= EXACT_SECTION_IDENTITY_EPS && center_signed == 0.0 {
        let mut radial = normal.cross(axis).normalize()?;
        // Fix branch ordering against the torus placement rather than the
        // arbitrary sign of the plane equation.
        let x_component = radial.dot(torus.x_axis());
        let y_component = radial.dot(torus.y_axis());
        if x_component < -EXACT_SECTION_ANGULAR_EPS
            || (x_component.abs() <= EXACT_SECTION_ANGULAR_EPS && y_component < 0.0)
        {
            radial = -radial;
        }
        let positive = Circle3D::new_with_ref(center + radial * major, normal, minor, axis)?;
        let negative = Circle3D::new_with_ref(center - radial * major, normal, minor, axis)?;
        return Ok(Some(ExactPlaneTorusSection {
            circles: vec![positive, negative],
            contact: ExactSectionContact::Transversal,
        }));
    }

    Ok(None)
}

fn plane_section_roundoff(normal: Vec3, d: f64, point: Point3, feature_size: f64) -> f64 {
    let coordinate_scale = normal
        .x()
        .abs()
        .fma(point.x().abs(), normal.y().abs() * point.y().abs())
        + normal.z().abs() * point.z().abs();
    // Two fused multiply-adds plus the final subtraction need only a small
    // first-order envelope. Summing operand magnitudes retains cancellation
    // safety without the old 64-ulp placement allowance that could erase
    // resolvable feature topology after a large translation.
    8.0 * f64::EPSILON * (d.abs() + coordinate_scale + feature_size.abs()).max(f64::MIN_POSITIVE)
}

/// Exact plane-sphere intersection.
///
/// Always produces a `Circle3D` (or empty if no intersection).
fn exact_plane_sphere(
    sphere: &SphericalSurface,
    normal: Vec3,
    d: f64,
) -> Result<Vec<ExactIntersectionCurve>, MathError> {
    let h = dot_np(normal, sphere.center()) - d;
    let r = sphere.radius();

    if h.abs() > r - 1e-10 {
        return Ok(vec![]);
    }

    let circle_r = (r.fma(r, -(h * h))).sqrt();
    let circle_center = Point3::new(
        h.fma(-normal.x(), sphere.center().x()),
        h.fma(-normal.y(), sphere.center().y()),
        h.fma(-normal.z(), sphere.center().z()),
    );

    let circle = Circle3D::new(circle_center, normal, circle_r)?;
    Ok(vec![ExactIntersectionCurve::Circle(circle)])
}

/// Exact plane-cone intersection.
///
/// The conic type is set by the cone's half-opening angle from the axis
/// (`γ = π/2 − half_angle`) versus the plane-axis angle `ψ`:
/// - Plane perpendicular to axis (`ψ = π/2`) → `Circle3D`
/// - `ψ > γ` (ellipse) → closed-form `Ellipse3D`
/// - `ψ ≤ γ` (parabola/hyperbola) → bounded single-branch `Points` (one chain
///   per branch — a hyperbola's two nappes never share a chain)
fn exact_plane_cone(
    cone: &ConicalSurface,
    normal: Vec3,
    d: f64,
    v_max_hint: Option<f64>,
) -> Result<Vec<ExactIntersectionCurve>, MathError> {
    if let Some(curves) = exact_plane_cone_special(cone, normal, d)? {
        return Ok(curves);
    }

    // Parabola / hyperbola, an apex-only degeneracy, and the deliberately
    // unresolved near-parabolic margin stay on the bounded sampled path.
    let chains = sample_plane_cone(cone, normal, d, v_max_hint)?;
    Ok(chains
        .into_iter()
        .map(ExactIntersectionCurve::Points)
        .collect())
}

/// Return the complete exact circle/ellipse section of a single-nappe cone.
///
/// `Some([])` is reserved for a proven plane wholly outside the real nappe.
/// `None` covers unbounded parabola/hyperbola sections, the apex degeneracy,
/// the near-parabolic stability margin, and any non-finite construction; those
/// cases must remain explicitly unresolved in the qualified API.
pub(crate) fn exact_plane_cone_special(
    cone: &ConicalSurface,
    normal: Vec3,
    d: f64,
) -> Result<Option<Vec<ExactIntersectionCurve>>, MathError> {
    let axis = cone.axis();
    let half_angle = cone.half_angle();

    if normal.cross(axis).length() <= EXACT_SECTION_IDENTITY_EPS {
        // Plane perpendicular to axis → Circle
        // Find where axis meets the plane
        let n_dot_axis = normal.dot(axis);
        let n_dot_apex = dot_np(normal, cone.apex());
        let axial_offset = d - n_dot_apex;
        let linear_eps = plane_section_roundoff(normal, d, cone.apex(), 0.0);
        if axial_offset.abs() <= linear_eps {
            return Ok(None);
        }
        let t = axial_offset / n_dot_axis;

        // t is the signed distance from apex to plane along the axis.
        // The real cone is a single nappe; the perpendicular-plane section is a
        // circle whose radius follows from the positive axial offset `t`.
        // `t = 0` means the plane passes through the apex → degenerate point.
        if !t.is_finite() {
            return Ok(None);
        }
        if t < 0.0 {
            return Ok(Some(vec![]));
        }

        let center = Point3::new(
            cone.apex().x() + t * axis.x(),
            cone.apex().y() + t * axis.y(),
            cone.apex().z() + t * axis.z(),
        );
        // half_angle is the angle from the radial plane to the surface.
        // Axial distance t = v * sin(half_angle), so v = t / sin(half_angle).
        // Radius at v = v * cos(half_angle) = t * cos(half_angle) / sin(half_angle).
        let circle_r = t * half_angle.cos() / half_angle.sin();
        if !circle_r.is_finite() || circle_r <= 0.0 {
            return Ok(None);
        }

        let circle = Circle3D::new(center, normal, circle_r)?;
        return Ok(Some(vec![ExactIntersectionCurve::Circle(circle)]));
    }

    // Oblique plane. Classify the conic in the plane-aligned frame.
    //
    // Decompose the (unit) axis as a = c·n + p·e1, where c = n·a, e1 is the unit
    // in-plane projection of the axis, and p = |projection| = sqrt(1−c²). Write a
    // point Q on the plane as Q = apex + e·n + s·e1 + t·e2 (e = d − n·apex,
    // e2 = n×e1). The cone equation (w·a)² = cos²γ·(w·w) with k = cos²γ =
    // sin²(half_angle) reduces to (no s·t cross term, since e1/e2 align with the
    // conic axes):
    //     (p²−k)·s² + 2ecp·s + e²(c²−k) = k·t²
    // The s² coefficient A = p²−k = sin²θ − sin²(half_angle) sets the type:
    // A < 0 → ellipse, A = 0 → parabola, A > 0 → hyperbola.
    let c = normal.dot(axis);
    let p2 = (1.0 - c * c).max(0.0);
    let p = p2.sqrt();
    let k = half_angle.sin().powi(2);
    let a_coeff = p2 - k;

    // Build the plane-aligned frame e1 (in-plane axis projection), e2 = n×e1.
    let m = Vec3::new(
        axis.x() - c * normal.x(),
        axis.y() - c * normal.y(),
        axis.z() - c * normal.z(),
    );
    let m_len = m.length();
    if m_len < 1e-12 {
        return Ok(None);
    }
    let e1 = m * (1.0 / m_len);
    let e2 = normal.cross(e1);
    let apex = cone.apex();
    let e = d - dot_np(normal, apex);
    if e.abs() <= plane_section_roundoff(normal, d, apex, 0.0) {
        return Ok(None);
    }

    // Ellipse → closed form. A = p²−k < 0 with a margin to keep the
    // near-parabolic regime on the robust sampled path.
    if a_coeff < -1e-9 {
        let abs_a = -a_coeff; // = k − p² > 0
        // Real-nappe guard: in the ellipse regime n·g(u) keeps constant sign(c),
        // so v = e/(n·g) ≥ 0 only when e and c share a sign. When e·c < 0 the
        // plane is offset to the far side of the apex from the cone's opening —
        // the section lies entirely on the phantom nappe, so there is no real
        // curve (RHS below is positive regardless of sign, so it can't catch this).
        let nappe_side = e * c;
        if nappe_side < 0.0 {
            return Ok(Some(vec![]));
        }
        // |A|(s − s_c)² + k·t² = RHS, with s_c = ecp/|A| and
        // RHS = e²·k·(1−k)/|A| (always > 0 for a real ellipse).
        let s_c = e * c * p / abs_a;
        let rhs = e * e * k * (1.0 - k) / abs_a;
        if !rhs.is_finite() || rhs <= 0.0 {
            return Ok(None);
        }
        let semi_s = (rhs / abs_a).sqrt(); // extent along e1
        let semi_t = (rhs / k).sqrt(); // extent along e2
        if !semi_s.is_finite() || !semi_t.is_finite() || semi_s <= 0.0 || semi_t <= 0.0 {
            return Ok(None);
        }
        let center = apex + normal * e + e1 * s_c;
        let (semi_major, semi_minor, u_axis, v_axis) = if semi_s >= semi_t {
            (semi_s, semi_t, e1, e2)
        } else {
            (semi_t, semi_s, e2, e1)
        };
        let ellipse = Ellipse3D::with_axes(center, normal, semi_major, semi_minor, u_axis, v_axis)?;
        return Ok(Some(vec![ExactIntersectionCurve::Ellipse(ellipse)]));
    }

    Ok(None)
}

/// Reference to an analytic surface for intersection dispatch.
#[derive(Clone, Copy)]
pub enum AnalyticSurface<'a> {
    /// Cylindrical surface reference.
    Cylinder(&'a CylindricalSurface),
    /// Conical surface reference.
    Cone(&'a ConicalSurface),
    /// Spherical surface reference.
    Sphere(&'a SphericalSurface),
    /// Toroidal surface reference.
    Torus(&'a ToroidalSurface),
    /// A plane by unit normal and signed offset: `normal · p = d`. Carried by
    /// value (no heap-allocated plane type exists); the lifetime parameter is
    /// unused for this variant.
    Plane {
        /// Unit plane normal.
        normal: Vec3,
        /// Signed offset along the normal.
        d: f64,
    },
}

/// UV of a 3D point on a plane `normal . p = d`, in the deterministic
/// `Frame3::from_normal` frame shared with `surface_closures` and
/// `project_analytic` (`origin = normal * d`).
///
/// The frame axes are perpendicular to `normal`, so the normal component of
/// `point - origin` contributes nothing: this agrees with `project_analytic`'s
/// orthogonal projection for on-plane points (up to float rounding).
///
/// Returns an error instead of a fabricated `(0.0, 0.0)` when the plane frame
/// cannot be built (a zero plane normal).
///
/// # Errors
///
/// Returns [`MathError`] when the plane frame construction fails.
fn plane_uv(normal: Vec3, d: f64, point: Point3) -> Result<(f64, f64), MathError> {
    let origin = Point3::new(normal.x() * d, normal.y() * d, normal.z() * d);
    let frame = Frame3::from_normal(origin, normal)?;
    let dq = point - frame.origin;
    Ok((dq.dot(frame.x), dq.dot(frame.y)))
}

/// UV of a 3D point on one intersection support surface.
///
/// Quadrics use their native [`project_point`](CylindricalSurface::project_point)
/// (angular parameter wrapped to the canonical `[0, TAU)`); a plane uses the
/// deterministic [`plane_uv`] frame.
///
/// Returns an error instead of a fabricated `(0.0, 0.0)` when the plane frame
/// cannot be built (a zero plane normal); every other support projects
/// infallibly.
///
/// # Errors
///
/// Returns [`MathError`] when the plane frame construction fails.
fn support_uv(surface: &AnalyticSurface<'_>, point: Point3) -> Result<(f64, f64), MathError> {
    match surface {
        AnalyticSurface::Cylinder(cyl) => Ok(cyl.project_point(point)),
        AnalyticSurface::Cone(cone) => Ok(cone.project_point(point)),
        AnalyticSurface::Sphere(sphere) => Ok(sphere.project_point(point)),
        AnalyticSurface::Torus(torus) => Ok(torus.project_point(point)),
        AnalyticSurface::Plane { normal, d } => plane_uv(*normal, *d, point),
    }
}

/// Convert an exact plane/plane or plane/quadric result to the marcher's
/// sampled-curve type.
///
/// Every returned sample carries valid parameters on both supports:
/// `param1` is the UV on `a`, `param2` the UV on `b` (operand order of the
/// caller), each projecting back to the sample point. Circles and ellipses
/// are sampled densely and refit; a line is a degree-1 NURBS over the finite
/// segment `base ± direction * line_half_extent` — an unbounded carrier has
/// no finite extent of its own, so callers that need face-bounded pieces must
/// re-trim downstream (phase FF clips lines exactly; the plane-pair default
/// `±1.0` matches the marcher's `(-1, 1)` plane patch).
///
/// The refit NURBS remains an approximation between its samples — circle,
/// ellipse, and line samples are exact points of the closed-form carrier,
/// while `Points` chains are themselves sampled — so downstream the curve is
/// classified like any other marched curve, never as an exact carrier. The
/// exact `Circle`/`Ellipse`/`Line` variants stay available through
/// [`exact_plane_analytic_bounded`] for callers that need exact geometry.
fn exact_to_marched(
    exact: &ExactIntersectionCurve,
    a: &AnalyticSurface<'_>,
    b: &AnalyticSurface<'_>,
    line_half_extent: f64,
) -> Result<Option<IntersectionCurve>, MathError> {
    let locate = |pt: Point3| -> Result<IntersectionPoint, MathError> {
        Ok(IntersectionPoint {
            point: pt,
            param1: support_uv(a, pt)?,
            param2: support_uv(b, pt)?,
        })
    };
    match exact {
        ExactIntersectionCurve::Circle(circle) => {
            let n_samples = 33;
            let mut positions = Vec::with_capacity(n_samples);
            let mut points = Vec::with_capacity(n_samples);
            #[allow(clippy::cast_precision_loss)]
            for i in 0..n_samples {
                let theta = TAU * i as f64 / (n_samples - 1) as f64;
                let pt = crate::traits::ParametricCurve::evaluate(circle, theta);
                positions.push(pt);
                points.push(locate(pt)?);
            }
            let degree = 3.min(positions.len() - 1);
            let curve = interpolate(&positions, degree)?;
            Ok(Some(IntersectionCurve { curve, points }))
        }
        ExactIntersectionCurve::Ellipse(ellipse) => {
            let n_samples = 33;
            let mut positions = Vec::with_capacity(n_samples);
            let mut points = Vec::with_capacity(n_samples);
            #[allow(clippy::cast_precision_loss)]
            for i in 0..n_samples {
                let theta = TAU * i as f64 / (n_samples - 1) as f64;
                let pt = crate::traits::ParametricCurve::evaluate(ellipse, theta);
                positions.push(pt);
                points.push(locate(pt)?);
            }
            let degree = 3.min(positions.len() - 1);
            let curve = interpolate(&positions, degree)?;
            Ok(Some(IntersectionCurve { curve, points }))
        }
        ExactIntersectionCurve::Line { point, direction } => {
            let endpoints = [
                *point - *direction * line_half_extent,
                *point + *direction * line_half_extent,
            ];
            let points = endpoints
                .iter()
                .map(|&pt| locate(pt))
                .collect::<Result<Vec<_>, _>>()?;
            let curve = interpolate(&endpoints, 1)?;
            Ok(Some(IntersectionCurve { curve, points }))
        }
        ExactIntersectionCurve::Points(pts) => {
            // Sampled chains (plane × torus): refit to NURBS like the
            // boolean engine's Points arm — deduplicate first, since a
            // tangential contact can sample as one point repeated N times
            // and interpolation through duplicates is singular.
            let mut dedup: Vec<Point3> = Vec::with_capacity(pts.len());
            for &p in pts {
                if dedup.last().is_none_or(|&q| (p - q).length() > 1e-10) {
                    dedup.push(p);
                }
            }
            if dedup.len() < 3 {
                return Ok(None);
            }
            let curve = interpolate(&dedup, 3.min(dedup.len() - 1))?;
            let points = dedup
                .iter()
                .map(|&pt| locate(pt))
                .collect::<Result<Vec<_>, _>>()?;
            Ok(Some(IntersectionCurve { curve, points }))
        }
    }
}

/// Convert exact intersection results to the marcher's sampled-curve type.
/// Sampled-point chains are refit to NURBS (a tangential contact collapsing
/// to a point is dropped, matching the boolean engine's Points arm).
/// `a`/`b` are the two supporting surfaces in operand order: each sample's
/// `param1`/`param2` is its UV on `a`/`b`.
fn exacts_to_marched(
    exacts: &[ExactIntersectionCurve],
    a: &AnalyticSurface<'_>,
    b: &AnalyticSurface<'_>,
    line_half_extent: f64,
) -> Result<Vec<IntersectionCurve>, MathError> {
    let mut curves = Vec::new();
    for exact in exacts {
        if let Some(curve) = exact_to_marched(exact, a, b, line_half_extent)? {
            curves.push(curve);
        }
    }
    Ok(curves)
}

/// Compute `n . p` treating a `Point3` as a position vector.
fn dot_np(n: Vec3, p: Point3) -> f64 {
    n.dot(Vec3::new(p.x(), p.y(), p.z()))
}

/// Intersect a plane with an analytic surface.
///
/// The plane is defined by `dot(normal, p) = d`.
///
/// # Errors
///
/// Returns an error if the intersection computation fails.
pub fn intersect_plane_analytic(
    surface: AnalyticSurface<'_>,
    normal: Vec3,
    d: f64,
) -> Result<Vec<IntersectionCurve>, MathError> {
    match surface {
        AnalyticSurface::Cylinder(cyl) => intersect_plane_cylinder(cyl, normal, d),
        AnalyticSurface::Cone(cone) => intersect_plane_cone(cone, normal, d),
        AnalyticSurface::Sphere(sphere) => intersect_plane_sphere(sphere, normal, d),
        AnalyticSurface::Torus(torus) => intersect_plane_torus(torus, normal, d),
        AnalyticSurface::Plane {
            normal: plane_n,
            d: plane_d,
        } => {
            // Plane × plane: the exact line (nothing when parallel). The
            // segment spans ±1.0 along the line; consumers re-trim downstream.
            let exacts = exact_plane_analytic_bounded(
                AnalyticSurface::Plane {
                    normal: plane_n,
                    d: plane_d,
                },
                normal,
                d,
                None,
            )?;
            let other = AnalyticSurface::Plane { normal, d };
            exacts_to_marched(&exacts, &surface, &other, 1.0)
        }
    }
}

/// Sample points on the plane-analytic intersection without NURBS curve fitting.
///
/// Returns chains of ordered 3D sample points. Each chain is one connected
/// component of the intersection curve. This is much faster than
/// `intersect_plane_analytic` when only sample points are needed (e.g. for
/// boolean intersection segment generation).
///
/// # Errors
///
/// Returns an error if the intersection computation fails.
pub fn sample_plane_analytic(
    surface: AnalyticSurface<'_>,
    normal: Vec3,
    d: f64,
) -> Result<Vec<Vec<Point3>>, MathError> {
    match surface {
        AnalyticSurface::Cylinder(cyl) => sample_plane_cylinder(cyl, normal, d),
        AnalyticSurface::Cone(cone) => sample_plane_cone(cone, normal, d, None),
        AnalyticSurface::Sphere(sphere) => sample_plane_sphere(sphere, normal, d),
        AnalyticSurface::Torus(torus) => sample_plane_torus(torus, normal, d),
        AnalyticSurface::Plane {
            normal: plane_n,
            d: plane_d,
        } => {
            // Plane × plane: a two-point chain along the intersection line
            // (nothing when parallel).
            Ok(
                crate::plane::plane_plane_intersection(plane_n, plane_d, normal, d, 1e-12)
                    .into_iter()
                    .map(|(point, direction)| vec![point - direction, point + direction])
                    .collect(),
            )
        }
    }
}

/// Sample the plane-cylinder intersection as ordered 3D points.
#[allow(clippy::cast_precision_loss, clippy::unnecessary_wraps)]
fn sample_plane_cylinder(
    cyl: &CylindricalSurface,
    normal: Vec3,
    d: f64,
) -> Result<Vec<Vec<Point3>>, MathError> {
    let n_samples = 64_usize;
    let mut points = Vec::with_capacity(n_samples + 1);

    for i in 0..=n_samples {
        let u = TAU * (i as f64) / (n_samples as f64);
        let base = cyl.evaluate(u, 0.0);
        let n_dot_axis = normal.dot(cyl.axis());
        let n_dot_base = dot_np(normal, base);

        if n_dot_axis.abs() < 1e-12 {
            if (n_dot_base - d).abs() < 1e-6 {
                points.push(base);
            }
        } else {
            let v = (d - n_dot_base) / n_dot_axis;
            if v.abs() <= 100.0 {
                points.push(cyl.evaluate(u, v));
            }
        }
    }

    if points.len() < 2 {
        Ok(vec![])
    } else {
        Ok(vec![points])
    }
}

/// Sample the plane-sphere intersection as ordered 3D points.
#[allow(clippy::cast_precision_loss)]
fn sample_plane_sphere(
    sphere: &SphericalSurface,
    normal: Vec3,
    d: f64,
) -> Result<Vec<Vec<Point3>>, MathError> {
    let h = dot_np(normal, sphere.center()) - d;
    let r = sphere.radius();

    if h.abs() > r - 1e-10 {
        return Ok(vec![]);
    }

    let circle_r = (r.fma(r, -(h * h))).sqrt();
    let circle_center = Point3::new(
        h.fma(-normal.x(), sphere.center().x()),
        h.fma(-normal.y(), sphere.center().y()),
        h.fma(-normal.z(), sphere.center().z()),
    );

    let basis = Frame3::from_normal(circle_center, normal)?;
    let u_dir = basis.x;
    let v_dir = basis.y;

    let n_samples = 64_usize;
    let mut points = Vec::with_capacity(n_samples + 1);

    for i in 0..=n_samples {
        let theta = TAU * (i as f64) / (n_samples as f64);
        let (sin_t, cos_t) = theta.sin_cos();
        points.push(circle_center + u_dir * (circle_r * cos_t) + v_dir * (circle_r * sin_t));
    }

    Ok(vec![points])
}

/// Sample the plane-cone intersection as ordered 3D points.
///
/// The cone is the single real nappe `v >= 0` of `P(u,v) = apex + v·g(u)`.
/// Along each generator `g(u)` the plane `n·P = d` is linear in `v`, so
/// `v = (d − n·apex) / (n·g(u))`. We keep only `v >= 0` (the phantom `v < 0`
/// nappe is geometrically absent) and `v` below a finite bound (near an
/// asymptote `n·g(u) → 0` so `v → ∞` — those points run off the surface and
/// must be excluded). The angular samples that survive form one contiguous arc
/// (ellipse) or two (parabola/hyperbola, one per branch); each contiguous run
/// is returned as a separate ordered chain so the consumer never stitches two
/// disjoint branches into one curve.
#[allow(clippy::cast_precision_loss, clippy::unnecessary_wraps)]
fn sample_plane_cone(
    cone: &ConicalSurface,
    normal: Vec3,
    d: f64,
    v_max_hint: Option<f64>,
) -> Result<Vec<Vec<Point3>>, MathError> {
    let apex = cone.apex();
    let n_dot_apex = dot_np(normal, apex);
    let e = d - n_dot_apex;

    // Per-generator solve: along g(u) the plane is linear in v, v = e / (n·g(u)).
    // Sample u densely; keep only the real nappe (v >= 0) and skip near-asymptote
    // generators (n·g(u) ≈ 0 → v → ∞).
    let sample_generators = |n_samples: usize| {
        let mut vs: Vec<Option<f64>> = Vec::with_capacity(n_samples);
        let mut v_min = f64::INFINITY;
        for i in 0..n_samples {
            let u = TAU * (i as f64) / (n_samples as f64);
            let g = cone.evaluate(u, 1.0) - apex;
            let n_dot_g = normal.dot(Vec3::new(g.x(), g.y(), g.z()));
            if n_dot_g.abs() < 1e-12 {
                vs.push(None);
                continue;
            }
            let v = e / n_dot_g;
            if v >= -1e-12 {
                let v = v.max(0.0);
                v_min = v_min.min(v);
                vs.push(Some(v));
            } else {
                vs.push(None);
            }
        }
        (vs, v_min)
    };

    let base_samples = 512_usize;
    let (mut vs, v_min) = sample_generators(base_samples);

    if !v_min.is_finite() {
        return Ok(Vec::new());
    }

    // Bound the arc around the conic vertex (closest approach to the apex, at
    // v_min). An ellipse is naturally bounded; a parabola/hyperbola is not, so
    // cap the cone radius at a generous multiple of the vertex radius. This is
    // scale-invariant and centred on where any finite cone face's overlap lies;
    // the downstream consumer trims the fitted curve to the actual face AABB, so
    // over-coverage is harmless. The floor handles a vertex at the apex (v_min≈0).
    let local_bound = (8.0 * v_min).max(v_min + 4.0);
    let v_max = v_max_hint
        .filter(|value| value.is_finite() && *value >= v_min)
        .map_or(local_bound, |hint| hint.max(local_bound));

    // Approaching an asymptote, v grows much faster than u. Extending a
    // trim-aware bound while keeping the local 512-sample pitch can make the
    // fitted tail too coarse at the face window. Preserve approximately the
    // local angular resolution, with a hard availability cap.
    let extension = (v_max / local_bound.max(f64::MIN_POSITIVE)).max(1.0);
    #[allow(clippy::cast_possible_truncation)]
    let n_samples = ((base_samples as f64 * extension).ceil() as usize).min(8192);
    if n_samples > base_samples {
        vs = sample_generators(n_samples).0;
    }

    // Per-sample v within the cap; the raw values stay in `vs` for the
    // boundary solve below.
    let kept: Vec<Option<f64>> = vs.iter().map(|v| v.filter(|&v| v <= v_max)).collect();

    let point_at = |u: f64, v: f64| -> Point3 {
        let g = cone.evaluate(u, 1.0) - apex;
        apex + g * v
    };
    #[allow(clippy::cast_precision_loss)]
    let u_of = |i: usize| TAU * (i as f64) / (n_samples as f64);
    let n_dot_g_at = |u: f64| -> f64 {
        let g = cone.evaluate(u, 1.0) - apex;
        normal.dot(Vec3::new(g.x(), g.y(), g.z()))
    };

    if kept.iter().all(Option::is_some) {
        // Closed loop (ellipse regime): emit all points and repeat the first.
        let mut pts: Vec<Point3> = kept
            .iter()
            .enumerate()
            .filter_map(|(i, v)| v.map(|v| point_at(u_of(i), v)))
            .collect();
        if let Some(&first) = pts.first() {
            pts.push(first);
        }
        return Ok(vec![pts]);
    }

    // A hyperbola/parabola tail diverges as 1/(n·g), so between the last kept
    // sample and its dropped neighbour v can leap far past `v_max` in one
    // uniform-u pitch — and any finite face window inside that leap is lost
    // (a taper cone grazed 0.05 by a prism plane lost its entire 0.5-tall
    // section to exactly this aliasing). Extend each run end to the exact
    // `v_max` boundary: bisect u for `n·g(u) = e/v_max` inside the dropped
    // pitch (n·g is monotone there — its extrema sit at the conic vertex,
    // far from any asymptote), then fill the tail with uniform-u samples.
    let tail = |i_end: usize, forward: bool, kept: &[Option<f64>]| -> Vec<Point3> {
        let Some(v_end) = kept[i_end] else {
            return Vec::new();
        };
        let u_end = u_of(i_end);
        #[allow(clippy::cast_precision_loss)]
        let pitch = TAU / (n_samples as f64);
        let u_next = if forward {
            u_end + pitch
        } else {
            u_end - pitch
        };
        let target = e / v_max;
        let h_end = n_dot_g_at(u_end) - target;
        let h_next = n_dot_g_at(u_next) - target;
        if v_end >= v_max || h_end == 0.0 || h_end.signum() == h_next.signum() {
            return Vec::new();
        }
        let (mut lo, mut hi) = (u_end, u_next);
        for _ in 0..60 {
            let mid = f64::midpoint(lo, hi);
            if (n_dot_g_at(mid) - target).signum() == h_end.signum() {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let u_star = f64::midpoint(lo, hi);
        let tail_n = 8_usize;
        (1..=tail_n)
            .filter_map(|k| {
                #[allow(clippy::cast_precision_loss)]
                let u = u_end + (u_star - u_end) * (k as f64) / (tail_n as f64);
                let ng = n_dot_g_at(u);
                if ng.abs() < 1e-12 {
                    return None;
                }
                let v = e / ng;
                (v >= -1e-12 && v <= v_max * (1.0 + 1e-9)).then(|| point_at(u, v.max(0.0)))
            })
            .collect()
    };

    // Split into contiguous runs of kept samples, treating the array as
    // circular (rotate past a gap) so a branch straddling u=0 stays whole.
    let gap = kept.iter().position(Option::is_none).unwrap_or(0);
    let mut chains: Vec<Vec<Point3>> = Vec::new();
    let mut run: Vec<usize> = Vec::new();
    let flush = |run: &mut Vec<usize>, chains: &mut Vec<Vec<Point3>>| {
        if run.len() >= 2 {
            let first = run[0];
            let last = run[run.len() - 1];
            let mut pts: Vec<Point3> = tail(first, false, &kept);
            pts.reverse();
            pts.extend(
                run.iter()
                    .filter_map(|&i| kept[i].map(|v| point_at(u_of(i), v))),
            );
            pts.extend(tail(last, true, &kept));
            chains.push(pts);
        }
        run.clear();
    };
    for k in 0..n_samples {
        let idx = (gap + k) % n_samples;
        if kept[idx].is_some() {
            run.push(idx);
        } else {
            flush(&mut run, &mut chains);
        }
    }
    flush(&mut run, &mut chains);
    Ok(chains.into_iter().filter(|c| c.len() >= 2).collect())
}

/// Sample the plane-torus intersection as ordered 3D points.
///
/// Uses the same Newton-refined sampling grid as `intersect_plane_torus`
/// but skips NURBS curve fitting.
#[allow(clippy::cast_precision_loss)]
fn sample_plane_torus(
    torus: &ToroidalSurface,
    normal: Vec3,
    d: f64,
) -> Result<Vec<Vec<Point3>>, MathError> {
    let curves = intersect_plane_torus(torus, normal, d)?;
    Ok(curves
        .into_iter()
        .map(|c| c.points.into_iter().map(|p| p.point).collect())
        .collect())
}

/// Intersect a plane with a cylindrical surface.
///
/// For each `u` in `[0, 2pi)`, the cylinder point is linear in `v`,
/// so the plane equation `dot(normal, P(u,v)) = d` is linear in `v`
/// and can be solved directly.
///
/// # Errors
///
/// Returns an error if curve fitting fails or the plane frame cannot be
/// built (a zero plane normal).
#[allow(clippy::cast_precision_loss)]
pub fn intersect_plane_cylinder(
    cyl: &CylindricalSurface,
    normal: Vec3,
    d: f64,
) -> Result<Vec<IntersectionCurve>, MathError> {
    let n_samples = 64_usize;
    let mut points_3d = Vec::new();
    let mut ipoints = Vec::new();

    for i in 0..=n_samples {
        let u = TAU * (i as f64) / (n_samples as f64);
        // P(u, v) = origin + r*(cos(u)*x + sin(u)*y) + v*axis
        // dot(normal, P) = d  =>  dot(normal, base(u)) + v * dot(normal, axis) = d
        let base = cyl.evaluate(u, 0.0);
        let n_dot_axis = normal.dot(cyl.axis());
        let n_dot_base = dot_np(normal, base);

        if n_dot_axis.abs() < 1e-12 {
            // Plane parallel to axis -- check if base is on plane.
            if (n_dot_base - d).abs() < 1e-6 {
                let pt = base;
                points_3d.push(pt);
                ipoints.push(IntersectionPoint {
                    point: pt,
                    param1: (u, 0.0),
                    param2: plane_uv(normal, d, pt)?,
                });
            }
        } else {
            let v = (d - n_dot_base) / n_dot_axis;
            // Only keep points within a reasonable v range.
            if v.abs() <= 100.0 {
                let pt = cyl.evaluate(u, v);
                points_3d.push(pt);
                ipoints.push(IntersectionPoint {
                    point: pt,
                    param1: (u, v),
                    param2: plane_uv(normal, d, pt)?,
                });
            }
        }
    }

    build_curves_from_points(&points_3d, ipoints)
}

/// Intersect a plane with a spherical surface.
///
/// The intersection of a plane with a sphere is a circle (or empty/point).
/// Computes the circle center, radius, and samples points on it.
///
/// # Errors
///
/// Returns an error if curve fitting fails or the plane frame cannot be
/// built (a zero plane normal).
#[allow(clippy::cast_precision_loss)]
pub fn intersect_plane_sphere(
    sphere: &SphericalSurface,
    normal: Vec3,
    d: f64,
) -> Result<Vec<IntersectionCurve>, MathError> {
    let h = dot_np(normal, sphere.center()) - d;
    let r = sphere.radius();

    // No intersection if plane is too far from center.
    if h.abs() > r - 1e-10 {
        return Ok(vec![]);
    }

    let circle_r = (r.fma(r, -(h * h))).sqrt();
    let circle_center = Point3::new(
        h.fma(-normal.x(), sphere.center().x()),
        h.fma(-normal.y(), sphere.center().y()),
        h.fma(-normal.z(), sphere.center().z()),
    );

    // Build a local frame on the plane.
    let basis = Frame3::from_normal(circle_center, normal)?;
    let u_dir = basis.x;
    let v_dir = basis.y;

    let n_samples = 64_usize;
    let mut points_3d = Vec::new();
    let mut ipoints = Vec::new();

    for i in 0..=n_samples {
        let theta = TAU * (i as f64) / (n_samples as f64);
        let (sin_t, cos_t) = theta.sin_cos();
        let pt = circle_center + u_dir * (circle_r * cos_t) + v_dir * (circle_r * sin_t);
        points_3d.push(pt);
        ipoints.push(IntersectionPoint {
            point: pt,
            param1: (theta, 0.0),
            param2: plane_uv(normal, d, pt)?,
        });
    }

    build_curves_from_points(&points_3d, ipoints)
}

/// Intersect a plane with a conical surface.
///
/// Like a cylinder, the cone is linear along each generatrix, so the plane
/// equation is linear in `v` for each fixed `u`.
///
/// # Errors
///
/// Returns an error if curve fitting fails or the plane frame cannot be
/// built (a zero plane normal).
#[allow(clippy::cast_precision_loss)]
pub fn intersect_plane_cone(
    cone: &ConicalSurface,
    normal: Vec3,
    d: f64,
) -> Result<Vec<IntersectionCurve>, MathError> {
    let n_samples = 64_usize;
    let mut points_3d = Vec::new();
    let mut ipoints = Vec::new();

    for i in 0..n_samples {
        let u = TAU * (i as f64) / (n_samples as f64);
        // P(u, v) = apex + v * dir(u)
        // dot(normal, apex) + v * dot(normal, dir(u)) = d
        let apex = cone.apex();
        let n_dot_apex = dot_np(normal, apex);
        // dir(u) = P(u,1) - apex
        let p1 = cone.evaluate(u, 1.0);
        let dir = p1 - apex;
        let n_dot_dir = normal.dot(dir);

        if n_dot_dir.abs() < 1e-12 {
            continue;
        }

        let v = (d - n_dot_apex) / n_dot_dir;
        // Allow negative v — the cone surface extends in both directions from the apex.
        if v.abs() > 1e-10 && v.abs() < 100.0 {
            let pt = cone.evaluate(u, v);
            points_3d.push(pt);
            ipoints.push(IntersectionPoint {
                point: pt,
                param1: (u, v),
                param2: plane_uv(normal, d, pt)?,
            });
        }
    }

    build_curves_from_points(&points_3d, ipoints)
}

/// Intersect a plane with a toroidal surface.
///
/// The torus-plane intersection is a degree-4 curve with no simple closed form.
/// Uses grid sampling with sign-change detection and Newton refinement.
///
/// # Errors
///
/// Returns an error if curve fitting fails or the plane frame cannot be
/// built (a zero plane normal).
#[allow(clippy::too_many_lines, clippy::unnecessary_wraps)]
pub fn intersect_plane_torus(
    torus: &ToroidalSurface,
    normal: Vec3,
    d: f64,
) -> Result<Vec<IntersectionCurve>, MathError> {
    let crossing_pts = plane_torus_grid_crossings(torus, normal, d, true).crossings;

    if crossing_pts.is_empty() {
        return Ok(vec![]);
    }

    // Group nearby points into connected curves via greedy chaining.
    let mut curves = Vec::new();

    // The grid is angular: its physical spacing scales with the tube.
    // A fixed length joins separate small lobes and fragments large ones.
    for mut chain in greedy_chains(&crossing_pts, torus.minor_radius() / 3.0) {
        if chain.len() >= 4 {
            // The walk has no direction yet at its start. A grid corner the
            // curve passes close to yields two crossings (one per adjacent grid
            // edge) a small fraction of the spacing apart; when the second one
            // lies BEHIND the start, the nearest-neighbour step takes it first
            // and then doubles back past the start, so the fitted loop retraces
            // itself at its seam (B39: a cap-plane oval that came within 2e-6 of
            // itself and folded both meshes there). Mid-chain pairs are safe —
            // the incoming direction already orders them. Put the pair in walk
            // order.
            if (crossing_pts[chain[1]].2 - crossing_pts[chain[0]].2)
                .dot(crossing_pts[chain[2]].2 - crossing_pts[chain[1]].2)
                < 0.0
            {
                chain.swap(0, 1);
            }
            let mut pts: Vec<Point3> = chain.iter().map(|&i| crossing_pts[i].2).collect();
            let mut ipts: Vec<IntersectionPoint> = chain
                .iter()
                .map(|&i| {
                    Ok::<_, MathError>(IntersectionPoint {
                        point: crossing_pts[i].2,
                        param1: (crossing_pts[i].0, crossing_pts[i].1),
                        param2: plane_uv(normal, d, crossing_pts[i].2)?,
                    })
                })
                .collect::<Result<Vec<_>, _>>()?;

            // Plane × full torus is always a set of CLOSED loops, but the greedy
            // nearest-neighbour chaining stops one step short of closing: the
            // first point is already `used`, so the walk never re-adds it and the
            // last point sits ~one grid step from the start. Detect that wrap (the
            // end-to-start gap is comparable to the chain's own point spacing) and
            // append the exact start point, so the fitted NURBS closes
            // (`evaluate(0) == evaluate(1)`) and downstream consumers see a closed
            // section curve instead of a near-closed open one. A fragmented chain
            // (greedy walk broke a loop at a near-tangency) ends FAR from its
            // start (gap ≫ spacing) and is left open — it must not be force-closed
            // into a wrong loop.
            let closing_gap = (pts[pts.len() - 1] - pts[0]).length();
            let median_spacing = {
                let mut spac: Vec<f64> = pts.windows(2).map(|w| (w[1] - w[0]).length()).collect();
                // hot: n up to 149, ~18k n*log2(n) work in one criterion --test + native perf pass.
                #[allow(clippy::disallowed_methods)]
                spac.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                spac.get(spac.len() / 2).copied().unwrap_or(0.0)
            };
            // Wrap when the closing gap is within ~2 point-spacings (measured
            // ratio ≈ 1.0 for the census ovals) and not already coincident.
            let wrapped =
                closing_gap > 1e-9 && median_spacing > 1e-12 && closing_gap <= 2.0 * median_spacing;
            if wrapped {
                pts.push(pts[0]);
                ipts.push(ipts[0]);
            }

            if let Ok(curve) = interpolate(&pts, 3.min(pts.len() - 1)) {
                curves.push(IntersectionCurve {
                    curve,
                    points: ipts,
                });
            }
        }
    }

    Ok(curves)
}

/// Greedy nearest-neighbour chains over `pts`, every chain in start order.
///
/// Each point not yet used starts a chain, in index order. The chain then
/// keeps taking the unused point nearest its last one, if closer than
/// `radius`, with ties going to the lowest index.
fn greedy_chains(pts: &[(f64, f64, Point3)], radius: f64) -> Vec<Vec<usize>> {
    let mut used = vec![false; pts.len()];
    let mut chains = Vec::new();

    for start in 0..pts.len() {
        if used[start] {
            continue;
        }
        used[start] = true;
        let mut chain = vec![start];

        loop {
            let last = chain[chain.len() - 1];
            let last_pt = pts[last].2;
            let mut best_idx = None;
            let mut best_dist = radius;

            for (j, &is_used) in used.iter().enumerate() {
                if is_used {
                    continue;
                }
                let q = pts[j].2;
                // `length` rounds a sum of non-negative squares that is at
                // least the rounded square of the largest coordinate
                // difference `m` (rounding is monotone), then rounds its
                // root, so it is at least `m·(1 − eps)^1.5` while `m²` is
                // normal. Once `m` reaches the gate, `dist > best_dist` (or
                // is NaN) and the `<` below would reject `j` anyway. Below
                // `1e-140` the gate could let `m²` go subnormal, so it is
                // not applied.
                let gate = best_dist * (1.0 + 1e-12);
                if gate > 1e-140
                    && ((q.x() - last_pt.x()).abs() >= gate
                        || (q.y() - last_pt.y()).abs() >= gate
                        || (q.z() - last_pt.z()).abs() >= gate)
                {
                    continue;
                }
                let dist = (q - last_pt).length();
                if dist < best_dist {
                    best_dist = dist;
                    best_idx = Some(j);
                }
            }

            if let Some(j) = best_idx {
                used[j] = true;
                chain.push(j);
            } else {
                break;
            }
        }
        chains.push(chain);
    }
    chains
}

/// One end of a cell edge of the plane × torus scan grid, with its trig.
///
/// A cell spans `lo ..= lo + step`, and `lo + step` can differ by an ulp from
/// the next cell's `lo`, so both ends are tabulated: every sample sees
/// exactly the angle the per-cell scan computed.
#[derive(Clone, Copy)]
struct GridNode {
    angle: f64,
    sin: f64,
    cos: f64,
    /// [`ToroidalSurface::tube_terms`] of the angle taken as `v`.
    tube: (f64, f64),
    /// Sign every sample on the grid column `u = angle` is proven to have,
    /// `0` if none.
    col: i8,
    /// The same for the grid row `v = angle`.
    row: i8,
}

/// Sign certificates for whole lines of the plane × torus scan grid.
///
/// With `nx, ny, nz` the normal along the torus frame and
/// `k = n · centre − d`, a sample built from tabulated trig and tube terms
/// `(tube, height)` is, in real arithmetic, `k + tube·a + height·nz` with
/// `a = cos u·nx + sin u·ny`. On a column (fixed `u`, `tube ≈ R + r·cos v`,
/// `height ≈ r·sin v`) that lies within `k + R·a ± |r|·hypot(a, nz)`; on a row
/// (fixed `v`, the tabulated `tube` and `height` themselves) within
/// `k + height·nz ± |tube|·hypot(nx, ny)`. Both are Cauchy–Schwarz with
/// `sin² + cos² ≤ 1 + 1e-12`, which [`Self::new`] checks on the table.
///
/// Every rounding of a sample (tube terms, products, the point's sums, the
/// dot product, `− d`) and of a bound (`nx, ny, nz`, `k`, the `fma`s,
/// `hypot`'s ulp, the rounding of `tube` and `height` away from their real
/// values), carried through to the result, is at most `eps·S` with
/// `S = |d| + Σᵢ |nᵢ|·(|cᵢ| + (|R| + |r|)·(|xᵢ| + |yᵢ|) + |r|·|zᵢ|)`: fewer
/// than `100·eps·S` in all, plus `1e-12·S` for the trig norm. A line is
/// certified only when its bound clears zero by `slop = 1e-9·S`, so every
/// computed sample on it is nonzero with that sign. That holds only while
/// nothing overflows and an underflow's absolute error (`2⁻¹⁰⁷⁴`, scaled by
/// at most two later factors) stays far below `slop`, so every component of
/// the normal, centre and frame, both radii and `d` must be `0` or of
/// magnitude in `[1e-50, 1e50]`, and `S` must lie in `(1e-150, 1e150)`;
/// otherwise nothing is certified.
struct GridLineBounds {
    nx: f64,
    ny: f64,
    nz: f64,
    k: f64,
    major: f64,
    minor: f64,
    slop: f64,
}

impl GridLineBounds {
    fn new(
        torus: &ToroidalSurface,
        normal: Vec3,
        d: f64,
        nodes: &[(GridNode, GridNode)],
    ) -> Option<Self> {
        let (center, x, y, z) = (
            torus.center(),
            torus.x_axis(),
            torus.y_axis(),
            torus.z_axis(),
        );
        let (major, minor) = (torus.major_radius(), torus.minor_radius());
        let in_range = |v: &f64| *v == 0.0 || (1e-50..=1e50).contains(&v.abs());
        let inputs_in_range = [normal.0, center.0, x.0, y.0, z.0]
            .iter()
            .flatten()
            .chain(&[major, minor, d])
            .all(in_range);
        let unit_trig = nodes
            .iter()
            .flat_map(|(lo, hi)| [lo, hi])
            .all(|n| n.sin.fma(n.sin, n.cos * n.cos) <= 1.0 + 1e-12);
        if !(inputs_in_range && unit_trig) {
            return None;
        }

        let reach = major.abs() + minor.abs();
        let mut scale = d.abs();
        for i in 0..3 {
            let frame = x.0[i].abs() + y.0[i].abs();
            let coordinate = minor
                .abs()
                .fma(z.0[i].abs(), reach.fma(frame, center.0[i].abs()));
            scale = normal.0[i].abs().fma(coordinate, scale);
        }
        (1e-150..1e150).contains(&scale).then(|| Self {
            nx: normal.dot(x),
            ny: normal.dot(y),
            nz: normal.dot(z),
            k: dot_np(normal, center) - d,
            major,
            minor,
            slop: 1e-9 * scale,
        })
    }

    /// `±1` if every value within `mid ± amp` has that sign by more than
    /// the slop, else `0`.
    fn sign(&self, mid: f64, amp: f64) -> i8 {
        if !(mid.is_finite() && amp.is_finite()) {
            0
        } else if mid - amp > self.slop {
            1
        } else if mid + amp < -self.slop {
            -1
        } else {
            0
        }
    }

    /// Certified sign of the grid column `u = node.angle`.
    fn column(&self, node: &GridNode) -> i8 {
        let a = node.cos.fma(self.nx, node.sin * self.ny);
        self.sign(
            self.major.fma(a, self.k),
            self.minor.abs() * a.hypot(self.nz),
        )
    }

    /// Certified sign of the grid row `v = node.angle`.
    fn row(&self, node: &GridNode) -> i8 {
        let (tube, height) = node.tube;
        self.sign(
            height.fma(self.nz, self.k),
            tube.abs() * self.nx.hypot(self.ny),
        )
    }
}

/// Newton-refined zero crossings of `normal · P(u, v) − d` on the cell edges
/// of a 128 × 128 `(u, v)` grid, in scan order (`u`-major, each cell's `u`
/// edge before its `v` edge).
struct PlaneTorusGrid {
    crossings: Vec<(f64, f64, Point3)>,
    /// `sin_cos` calls made for the grid samples (Newton excluded).
    #[cfg_attr(not(test), allow(dead_code))]
    grid_sin_cos: usize,
    /// Cells whose three corners were sampled.
    #[cfg_attr(not(test), allow(dead_code))]
    sampled_cells: usize,
}

/// The `(lo, hi)` ends of the 128 cells of the plane × torus scan grid,
/// shared by `u` and `v` (the grid is square), with line signs certified by
/// [`GridLineBounds`] when `certify` holds and the bounds apply.
#[allow(clippy::cast_precision_loss)]
fn plane_torus_grid_nodes(
    torus: &ToroidalSurface,
    normal: Vec3,
    d: f64,
    certify: bool,
) -> Vec<(GridNode, GridNode)> {
    let n_grid = 128_usize;
    let step = TAU / (n_grid as f64);
    // Offset grid by half a cell to avoid landing exactly on zero crossings
    // (e.g. sin(0) = 0.0 exactly in IEEE 754, which defeats sign-change detection).
    let offset = step * 0.5;

    let node = |angle: f64| {
        let (sin, cos) = angle.sin_cos();
        GridNode {
            angle,
            sin,
            cos,
            tube: torus.tube_terms(sin, cos),
            col: 0,
            row: 0,
        }
    };
    let mut nodes: Vec<(GridNode, GridNode)> = (0..n_grid)
        .map(|i| {
            let lo = (i as f64).fma(step, offset);
            (node(lo), node(lo + step))
        })
        .collect();
    let bounds = if certify {
        GridLineBounds::new(torus, normal, d, &nodes)
    } else {
        None
    };
    if let Some(bounds) = bounds {
        for node in nodes.iter_mut().flat_map(|(lo, hi)| [lo, hi]) {
            node.col = bounds.column(node);
            node.row = bounds.row(node);
        }
    }
    nodes
}

/// The sampling scan of [`intersect_plane_torus`].
///
/// Each sample is `torus.evaluate(u, v)` bit for bit: the trig and
/// [`ToroidalSurface::tube_terms`] come from [`plane_torus_grid_nodes`]
/// instead of two `sin_cos` per sample. With `certify`, a cell is skipped
/// when its line signs prove both of its tested edges keep one sign, which
/// the scan's own sign test would have found too: the crossings are the
/// same either way.
fn plane_torus_grid_crossings(
    torus: &ToroidalSurface,
    normal: Vec3,
    d: f64,
    certify: bool,
) -> PlaneTorusGrid {
    let nodes = plane_torus_grid_nodes(torus, normal, d, certify);
    let grid_sin_cos = 2 * nodes.len();

    // Signed distance to plane for a torus point.
    let sdf = |u: &GridNode, v: &GridNode| -> f64 {
        dot_np(
            normal,
            torus.evaluate_tube(v.tube.0, v.tube.1, u.sin, u.cos),
        ) - d
    };

    // Collect zero-crossing points by scanning edges of a (u,v) grid.
    let mut crossings: Vec<(f64, f64, Point3)> = Vec::new();
    let mut sampled_cells = 0;
    for (u0_node, u1_node) in &nodes {
        // Both edges of every cell end on columns u0 and u1, proven to share
        // one sign: no crossing in the whole column of cells.
        if u0_node.col != 0 && u0_node.col == u1_node.col {
            continue;
        }
        for (v0_node, v1_node) in &nodes {
            // The u edge lies on row v0. The v edge lies on column u0 and
            // ends on rows v0 and v1. Skip when both keep a proven sign.
            if v0_node.row != 0 && (u0_node.col != 0 || v0_node.row == v1_node.row) {
                continue;
            }
            sampled_cells += 1;
            let f00 = sdf(u0_node, v0_node);
            let f10 = sdf(u1_node, v0_node);
            let f01 = sdf(u0_node, v1_node);
            let (u0, u1) = (u0_node.angle, u1_node.angle);
            let (v0, v1) = (v0_node.angle, v1_node.angle);

            // Check horizontal edge (u0,v0)-(u1,v0).
            if f00 * f10 < 0.0 {
                let t = f00 / (f00 - f10);
                let u = t.fma(u1 - u0, u0);
                let (u_r, v_r) = newton_refine_torus(torus, normal, d, u, v0);
                crossings.push((u_r, v_r, torus.evaluate(u_r, v_r)));
            }

            // Check vertical edge (u0,v0)-(u0,v1).
            if f00 * f01 < 0.0 {
                let t = f00 / (f00 - f01);
                let v = t.fma(v1 - v0, v0);
                let (u_r, v_r) = newton_refine_torus(torus, normal, d, u0, v);
                crossings.push((u_r, v_r, torus.evaluate(u_r, v_r)));
            }
        }
    }

    PlaneTorusGrid {
        crossings,
        grid_sin_cos,
        sampled_cells,
    }
}

/// Newton-refine a torus parameter to lie on the cutting plane.
fn newton_refine_torus(
    torus: &ToroidalSurface,
    normal: Vec3,
    d: f64,
    mut u: f64,
    mut v: f64,
) -> (f64, f64) {
    let eps = 1e-6;
    for _ in 0..10 {
        let f = dot_np(normal, torus.evaluate(u, v)) - d;
        if f.abs() < 1e-12 {
            break;
        }
        // Numerical gradient via central differences.
        let fu = (dot_np(normal, torus.evaluate(u + eps, v))
            - dot_np(normal, torus.evaluate(u - eps, v)))
            / (2.0 * eps);
        let fv = (dot_np(normal, torus.evaluate(u, v + eps))
            - dot_np(normal, torus.evaluate(u, v - eps)))
            / (2.0 * eps);

        let grad_sq = fu.fma(fu, fv * fv);
        if grad_sq < 1e-20 {
            break;
        }
        let step = f / grad_sq;
        u -= step * fu;
        v -= step * fv;
    }
    (u, v)
}

/// Real intersection parameters `t` of the line `origin + t·dir` with a torus.
///
/// A line meets a torus in up to four points (degree-4). Substituting the line
/// into the torus implicit `(a² + b² + c² + R² − r²)² = 4R²(a² + b²)` — where
/// `(a, b, c)` are the line point's coordinates in the torus frame — gives a
/// quartic in `t`. `dir` need not be unit length; `t` is in units of `dir`.
///
/// Returns the parameters of the contacts [`intersect_line_torus_contacts`]
/// reports, ascending and without repeats:
///
/// - each certified simple root, as the `f64` of its window nearest it;
/// - one point of each stretch the arithmetic could not resolve (an exact
///   tangency);
/// - for roots certified apart on the line that `t` cannot hold in separate
///   windows (see "The parameter's own limit" there), `f64` values of that
///   window such that every root has one within a unit in the last place
///   of `t`, and every value is that close to a root. Each is the nearest
///   `f64` to its root or that value's neighbour: where the roots sit
///   within a rounding step of the midpoint between two doubles, `t`
///   cannot say which side they fall. Such roots are closer together than
///   two units in the last place of `t`, so the values need not match the
///   roots one for one: a value may stand for two crossings, as an exact
///   tangency's does. The list alone does not say which values these are;
/// - for a line that could not be certified, the iterative solver's roots,
///   or one point of the line if it found none: the list is empty only for
///   a certified miss (or a zero or non-finite direction or origin).
///
/// Callers that must tell these apart, count crossings, or need a root's
/// enclosure use [`intersect_line_torus_contacts`].
#[must_use]
pub fn intersect_line_torus(torus: &ToroidalSurface, origin: Point3, dir: Vec3) -> Vec<f64> {
    let mut roots = Vec::new();
    line_torus_contacts(
        torus,
        origin,
        dir,
        line_torus::WIDE_WORK,
        &mut |_, points| roots.extend_from_slice(points),
    );
    roots
}

/// Every real contact of the line `origin + t·dir` with a torus, certified.
///
/// The line and the torus are taken as represented: their `f64` coordinates
/// are exact numbers, and the contacts are those of that line with that
/// torus. Contacts come back ascending in `t` (in units of `dir`, which need
/// not be unit length), each with a window `[t_lo, t_hi]`.
///
/// **The contract, in the caller's parameter.** The windows' ends are `f64`
/// values of `t`, taken as exact:
///
/// - the line–torus quartic (equivalently, off the axis of a ring torus, the
///   tube's implicit function: positive outside the tube, negative inside)
///   has a certified sign at both ends of every window;
/// - every root lies strictly inside a window, and the windows are pairwise
///   disjoint: each ends at an `f64` strictly below the one the next begins
///   at. Between them, and outside the first and last, there is no root;
/// - `resolved`: the window holds exactly one simple root, so the signs at
///   its two ends are opposite. `t` is that root to within the window: the
///   root's enclosure in the solver's own coordinates (at most 128 units in
///   the last place of `(R + r) / |dir|`, usually a few, never narrower
///   than `2^-60` of it), moved out by less than one unit in the last place
///   of `t` at either end. `roots` is 1. Its kind is
///   [`ContactKind::Transversal`], or [`ContactKind::Unclassified`] when
///   the line meets the surface within `1e-6` rad of tangency: still
///   exactly one crossing, at a known place;
/// - not `resolved`: the window holds what could not be told apart in `t`,
///   and `t` is a point of it, not a root. The signs at the ends give the
///   parity of the roots inside. Equal signs make the contact
///   [`ContactKind::Tangential`]: an even number of crossings, which cancel
///   in a crossing count. Different signs make it
///   [`ContactKind::Unclassified`]: an odd number. `roots` tells the two
///   causes apart:
///   - `roots == 0`: a stretch the arithmetic cannot separate. The quartic
///     is within its evaluation error of zero inside: a touch, two
///     crossings closer than that error resolves, or (for an even contact)
///     a near miss; an odd one is an inflectional contact along an
///     asymptotic direction of the inner tube;
///   - `roots >= 2`: that many simple roots, each certified on the line,
///     which `t` cannot hold in disjoint windows (below). An even contact
///     of this sort is known to be two crossings, not a touch.
///
/// **What is resolved.** Two limits apply, and nothing else:
///
/// 1. *The arithmetic.* Two roots are separated on the line whenever the
///    quartic between them clears the error of double-double arithmetic,
///    about `1e-30` of the magnitudes involved (see `line_torus.rs`). Only a
///    contact tangent to about that precision stays unresolved. Its window
///    is of the order of the square, cube or fourth root of that error: a
///    few `1e-14` of the torus's size for a double contact and a few `1e-7`
///    for a quadruple one (measured), about `1e-10` for a triple one
///    (estimated). This limit does not depend on where `origin` sits on the
///    line or on how far the torus is from the world origin.
/// 2. *The parameter's own limit.* Two roots certified apart on the line
///    are reported apart only if two disjoint windows with `f64` ends can
///    hold one each, which needs two `f64` values of `t` strictly between
///    them, the quartic's sign certified at both (it is, unless a root is
///    within the arithmetic's error of that very value). Roots three or
///    more units in the last place of `t` apart have two such values; roots
///    less than one apart never do. Otherwise the roots are fused into one
///    unresolved contact with `roots >= 2`, the true parity, and a window
///    that holds them all. This happens only when the
///    torus is far along the line relative to its features: once
///    `|t|·2^-52` approaches the distance between two crossings in units of
///    `dir` (a tube `1e-7` across, `1500` away; a unit torus `1e15` away).
///    Beyond that the windows stay correct but say less: a torus smaller
///    than one unit in the last place of `t` is a single even contact. The
///    remedy is the caller's: put `origin` near the torus.
///
/// **Accuracy and absolute coordinates.** The only operation on absolute
/// coordinates is `origin − centre`, computed without error, and the line is
/// re-based at its point nearest the centre in the same exact way. So neither
/// the centre's distance from the world origin nor the ray origin's distance
/// from the torus costs the isolation anything; only the windows' ends are
/// `f64` values of `t` and as coarse as those are. What the *inputs* can
/// express is another matter: a coordinate of magnitude `M` is itself only
/// given to `M·2^-53`, and a point evaluated as `origin + t·dir` is rounded
/// to that grid.
///
/// **Scale.** Lengths and the direction are scaled by exact powers of two
/// before anything else, so the result does not depend on the size of the
/// torus or of `dir`. (A window end comes back infinite if `t` itself
/// overflows there.)
///
/// **Uncertified lines.** A zero or non-finite direction, a non-finite
/// origin, a tube thinner than `2^-400` of the torus or an origin farther
/// than `2^400` torus sizes has no chart. Such a line is solved by the
/// iterative quartic solver about the caller's origin; its roots come back
/// unresolved and [`ContactKind::Unclassified`], in the window
/// `(-∞, +∞)`, with `roots == 0`, and nothing is certified about it, a miss
/// included. A line that has a chart but whose solve does not finish (its
/// root interval cannot be bounded, or the double-double solve exhausts its
/// work budget; no such line is known) is reported the same way and is
/// never returned empty: if the iterative solver finds nothing, one such
/// contact at the line's point nearest the torus's centre stands for it.
/// An empty result on a charted line is therefore a certified miss.
///
/// Used by the ray classifiers (through [`crate::ray::ray_torus`]) and by
/// the boolean section trimmer, which finds where a plane×torus oval leaves
/// a box face's straight boundary edge: the exact crossing shared by the two
/// adjacent faces, which is what makes the notch watertight.
#[must_use]
pub fn intersect_line_torus_contacts(
    torus: &ToroidalSurface,
    origin: Point3,
    dir: Vec3,
) -> Vec<LineTorusContact> {
    let mut contacts = Vec::new();
    line_torus_contacts(
        torus,
        origin,
        dir,
        line_torus::WIDE_WORK,
        &mut |contact, _| contacts.push(contact),
    );
    contacts
}

/// Passes every contact of the line with the torus to `sink`, ascending,
/// each with the parameters [`intersect_line_torus`] lists for it: the
/// certified ones, or what the iterative solver gives for a line that is not
/// certified. `wide_work` is the double-double solve's budget.
fn line_torus_contacts(
    torus: &ToroidalSurface,
    origin: Point3,
    dir: Vec3,
    wide_work: u32,
    sink: &mut dyn FnMut(LineTorusContact, &[f64]),
) {
    let outcome = line_torus::contacts_of_line(torus, origin, dir, wide_work, sink);
    if outcome != line_torus::Outcome::Settled {
        solve_iteratively(torus, origin, dir, outcome, sink);
    }
}

/// The iterative solve of a line that was not certified, reported by
/// [`report_unsettled`]. Out of line: certified lines never run it.
#[cold]
#[inline(never)]
fn solve_iteratively(
    torus: &ToroidalSurface,
    origin: Point3,
    dir: Vec3,
    outcome: line_torus::Outcome,
    sink: &mut dyn FnMut(LineTorusContact, &[f64]),
) {
    report_unsettled(outcome, &solve_line_torus(torus, origin, dir), sink);
}

/// What a line that was not certified reports: each of the iterative
/// solver's `roots` as an unresolved contact in the window `(-∞, +∞)`. A
/// charted line whose solve stopped is not known to miss, so if the
/// iterative solver found nothing, one such contact at the line's point
/// nearest the torus's centre stands for it.
fn report_unsettled(
    outcome: line_torus::Outcome,
    roots: &[(f64, usize)],
    sink: &mut dyn FnMut(LineTorusContact, &[f64]),
) {
    let whole_line = |t: f64| LineTorusContact {
        t,
        t_lo: f64::NEG_INFINITY,
        t_hi: f64::INFINITY,
        kind: ContactKind::Unclassified,
        resolved: false,
        roots: 0,
    };
    for &(t, _) in roots {
        sink(whole_line(t), &[t]);
    }
    if let (true, line_torus::Outcome::Stopped { at }) = (roots.is_empty(), outcome) {
        sink(whole_line(at), &[at]);
    }
}

/// The real roots of the line–torus quartic about `origin` in units of
/// `dir` by the iterative solver, each polished, sorted ascending, with the
/// number of the solver's candidates each absorbed (see
/// [`real_roots_quartic`]). Nothing about them is certified; only lines
/// [`intersect_line_torus_contacts`] has no chart for come here.
fn solve_line_torus(torus: &ToroidalSurface, origin: Point3, dir: Vec3) -> Vec<(f64, usize)> {
    let (frame, mut roots) = line_torus_quartic_roots(torus, origin, dir);
    for (t, _) in &mut roots {
        *t = polish_line_torus_root(&frame, *t);
    }
    roots.compact_sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    roots
}

/// A line in a torus's frame: `(a, b, c)(t) = p0 + p1 t` relative to the
/// centre, with the torus's radii.
struct LineInTorusFrame {
    p0: [f64; 3],
    p1: [f64; 3],
    big_r: f64,
    small_r: f64,
}

impl LineInTorusFrame {
    /// The torus's signed distance at `t` (negative inside the tube) and its
    /// exact derivative in `t`, or `None` on the axis or the tube's core
    /// circle, where the distance is not differentiable.
    fn distance_and_slope(&self, t: f64) -> Option<(f64, f64)> {
        let [a, b, c] = std::array::from_fn(|k| self.p1[k].fma(t, self.p0[k]));
        let rho = a.hypot(b);
        let w = rho - self.big_r;
        let core = w.hypot(c);
        if rho == 0.0 || core == 0.0 {
            return None;
        }
        let d_rho = a.fma(self.p1[0], b * self.p1[1]) / rho;
        let slope = w.fma(d_rho, c * self.p1[2]) / core;
        Some((core - self.small_r, slope))
    }
}

/// One Newton step on the torus's signed distance from a quartic root, kept
/// only when it lowers the distance's magnitude.
///
/// Near a tangency the slope vanishes, so an unguarded step can throw an
/// accurate root a long way off (a fixed finite-difference step made that
/// worse at small scale). The distance is exact along the line and needs no
/// step size.
fn polish_line_torus_root(frame: &LineInTorusFrame, t: f64) -> f64 {
    let Some((f, slope)) = frame.distance_and_slope(t) else {
        return t;
    };
    if f == 0.0 || slope == 0.0 {
        return t;
    }
    let next = t - f / slope;
    match frame.distance_and_slope(next) {
        Some((f_next, _)) if next.is_finite() && f_next.abs() < f.abs() => next,
        _ => t,
    }
}

/// The real roots of the line–torus quartic with their multiplicities, before
/// the Newton polish, together with the line in the torus frame.
fn line_torus_quartic_roots(
    torus: &ToroidalSurface,
    origin: Point3,
    dir: Vec3,
) -> (LineInTorusFrame, Vec<(f64, usize)>) {
    let c = torus.center();
    let (xa, ya, za) = (torus.x_axis(), torus.y_axis(), torus.z_axis());
    let big_r = torus.major_radius();
    let small_r = torus.minor_radius();

    // Line point in torus frame: a(t)=a0+a1 t, b(t)=b0+b1 t, c(t)=c0+c1 t.
    let o = Vec3::new(origin.x() - c.x(), origin.y() - c.y(), origin.z() - c.z());
    let (a0, a1) = (xa.dot(o), xa.dot(dir));
    let (b0, b1) = (ya.dot(o), ya.dot(dir));
    let (c0, c1) = (za.dot(o), za.dot(dir));

    // G(t) = a² + b² + c² + R² − r²  (quadratic: g2 t² + g1 t + g0)
    let g2 = a1.fma(a1, b1.fma(b1, c1 * c1));
    let g1 = 2.0 * a1.fma(a0, b1.fma(b0, c1 * c0));
    let g0 = a0.fma(
        a0,
        b0.fma(b0, c0.fma(c0, big_r.fma(big_r, -small_r * small_r))),
    );

    // H(t) = 4R² (a² + b²)  (quadratic: h2 t² + h1 t + h0)
    let four_rr = 4.0 * big_r * big_r;
    let h2 = four_rr * a1.fma(a1, b1 * b1);
    let h1 = four_rr * (2.0 * a1.fma(a0, b1 * b0));
    let h0 = four_rr * a0.fma(a0, b0 * b0);

    // Quartic G² − H = 0:  e4 t⁴ + e3 t³ + e2 t² + e1 t + e0.
    let e4 = g2 * g2;
    let e3 = 2.0 * g2 * g1;
    let e2 = g1.fma(g1, 2.0 * g2 * g0) - h2;
    let e1 = 2.0f64.fma(g1 * g0, -h1);
    let e0 = g0.fma(g0, -h0);

    let frame = LineInTorusFrame {
        p0: [a0, b0, c0],
        p1: [a1, b1, c1],
        big_r,
        small_r,
    };
    (frame, real_roots_quartic(e4, e3, e2, e1, e0))
}

/// Durand–Kerner sweep budget of [`real_roots_quartic`].
const DURAND_KERNER_SWEEPS: usize = 100;

/// Sweeps after which [`real_roots_quartic`] starts recording states for the
/// cycle jump. Solves that converge (most of them, in about a dozen sweeps)
/// never pay for the bookkeeping; a cycle that starts earlier is still found,
/// one period after the first recorded state.
const DURAND_KERNER_RECORD_FROM: usize = 16;

/// The four Durand–Kerner iterates as bit patterns: the solver's whole state.
type DurandKernerState = [u64; 8];

/// A cheap fingerprint of a state, compared before the full state.
fn durand_kerner_key(state: &DurandKernerState) -> u64 {
    state.iter().fold(0_u64, |key, &word| {
        (key.rotate_left(17) ^ word).wrapping_mul(0x9E37_79B9_7F4A_7C15)
    })
}

fn durand_kerner_state(r: &[Complex; 4]) -> DurandKernerState {
    let mut bits = [0_u64; 8];
    for (k, z) in r.iter().enumerate() {
        bits[2 * k] = z.re.to_bits();
        bits[2 * k + 1] = z.im.to_bits();
    }
    bits
}

fn durand_kerner_iterates(bits: &DurandKernerState) -> [Complex; 4] {
    std::array::from_fn(|k| {
        Complex::new(f64::from_bits(bits[2 * k]), f64::from_bits(bits[2 * k + 1]))
    })
}

/// Where the sweep budget ends on a cycle: the sweep count whose state the
/// budget ends on, for a sequence whose state after `updates` sweeps repeats
/// the state after `first`.
///
/// From `first` on the sequence is periodic with period `updates - first`
/// (each state is a pure function of the previous one), so the state after
/// the budget is the one after `first + (DURAND_KERNER_SWEEPS - first) %
/// period` sweeps, which lies in `first..updates`.
const fn durand_kerner_budget_end(first: usize, updates: usize) -> usize {
    first + (DURAND_KERNER_SWEEPS - first) % (updates - first)
}

/// Real roots of `c4 x⁴ + c3 x³ + c2 x² + c1 x + c0` via Durand–Kerner, falling
/// back to the lower-degree solvers when the leading coefficients vanish.
///
/// A sweep is a pure function of the iterates' bits (the coefficients are
/// fixed), and so is its convergence test. Once a sweep reproduces a state the
/// loop already passed through, every remaining sweep only repeats that cycle
/// — each of its sweeps already failed the convergence test — so the iterates
/// the sweep budget would end on are the cycle member at the same phase. The
/// loop jumps there, and the root filter sees exactly the iterates running out
/// the budget would have left.
///
/// Each root comes with its multiplicity: the number of accepted real
/// candidates the near-equal de-dup merged into it. The lower-degree
/// fallbacks report every root once.
fn real_roots_quartic(c4: f64, c3: f64, c2: f64, c1: f64, c0: f64) -> Vec<(f64, usize)> {
    // Degenerate leading coefficient → lower degree.
    if c4.abs() < 1e-14 {
        return real_roots_cubic(c3, c2, c1, c0)
            .into_iter()
            .map(|x| (x, 1))
            .collect();
    }
    // Monic: x⁴ + a x³ + b x² + c x + d.
    let (a, b, c, d) = (c3 / c4, c2 / c4, c1 / c4, c0 / c4);
    let eval = |z: Complex| -> Complex {
        // Horner, from the leading coefficient one.
        let mut acc = z.one_times() + Complex::new(a, 0.0);
        acc = acc * z + Complex::new(b, 0.0);
        acc = acc * z + Complex::new(c, 0.0);
        acc * z + Complex::new(d, 0.0)
    };
    // Durand–Kerner: four roots seeded on a circle, iterated to convergence.
    let seed = Complex::new(0.4, 0.9);
    let mut r = [
        Complex::new(1.0, 0.0),
        seed,
        seed * seed,
        seed * seed * seed,
    ];
    // `recorded[k]`: the iterates (and their key) after
    // `DURAND_KERNER_RECORD_FROM + k` sweeps.
    let mut recorded: Vec<(u64, DurandKernerState)> = Vec::new();
    for sweep in 0..DURAND_KERNER_SWEEPS {
        let mut converged = true;
        for i in 0..4 {
            let mut denom = Complex::new(1.0, 0.0);
            let mut first_factor = true;
            for j in 0..4 {
                if i != j {
                    let factor = r[i] - r[j];
                    denom = if first_factor {
                        factor.one_times()
                    } else {
                        denom * factor
                    };
                    first_factor = false;
                }
            }
            if denom.norm_below(1e-300) {
                continue;
            }
            let step = eval(r[i]) / denom;
            r[i] = r[i] - step;
            // The old maximum ignored NaN norms and was used only for the
            // convergence comparison. Once one step reaches the threshold,
            // later norms cannot restore convergence; still update every root.
            if converged && step.norm_at_least(1e-14) {
                converged = false;
            }
        }
        if converged {
            break;
        }
        let updates = sweep + 1;
        if updates < DURAND_KERNER_RECORD_FROM {
            continue;
        }
        let state = durand_kerner_state(&r);
        let key = durand_kerner_key(&state);
        if let Some(k) = recorded
            .iter()
            .position(|(seen_key, seen)| *seen_key == key && *seen == state)
        {
            let first = DURAND_KERNER_RECORD_FROM + k;
            let end = durand_kerner_budget_end(first, updates);
            r = durand_kerner_iterates(&recorded[end - DURAND_KERNER_RECORD_FROM].1);
            break;
        }
        if recorded.is_empty() {
            recorded.reserve_exact(DURAND_KERNER_SWEEPS + 1 - DURAND_KERNER_RECORD_FROM);
        }
        recorded.push((key, state));
    }
    // Keep roots with negligible imaginary part AND a small REAL-polynomial
    // residual — Durand–Kerner stops after a fixed iteration cap whether or not
    // it converged, so a non-converged iterate could otherwise be returned as a
    // spurious root. Evaluate the monic quartic at each candidate (real part) and
    // keep only |p(x)| below a magnitude-scaled tolerance; de-dup near-equal
    // roots (a double root converges to two near-identical iterates).
    let p_real = |x: f64| -> f64 { (((x + a) * x + b) * x + c) * x + d };
    let mut out: Vec<(f64, usize)> = Vec::new();
    for z in r {
        if z.im.abs() >= 1e-7 {
            continue;
        }
        let x = z.re;
        // Residual tolerance scales with the polynomial's coefficient magnitude
        // and |x|^4 so large-coefficient quartics are not over-rejected.
        let scale = 1.0 + a.abs() + b.abs() + c.abs() + d.abs() + x.abs().powi(4);
        if p_real(x).abs() > 1e-6 * scale {
            continue;
        }
        if let Some(merged) = out
            .iter_mut()
            .find(|(y, _)| (*y - x).abs() < 1e-9 * (1.0 + x.abs()))
        {
            merged.1 += 1;
            continue;
        }
        out.push((x, 1));
    }
    out
}

/// Real roots of `a x³ + b x² + c x + d` (Cardano), with quadratic fallback.
fn real_roots_cubic(a: f64, b: f64, c: f64, d: f64) -> Vec<f64> {
    if a.abs() < 1e-14 {
        return real_roots_quadratic(b, c, d);
    }
    // Depressed cubic t³ + p t + q via x = t − b/(3a).
    let (b, c, d) = (b / a, c / a, d / a);
    let p = c - b * b / 3.0;
    let q = 2.0 * b * b * b / 27.0 - b * c / 3.0 + d;
    let shift = -b / 3.0;
    let disc = q * q / 4.0 + p * p * p / 27.0;
    if disc > 1e-14 {
        let sq = disc.sqrt();
        let u = (-q / 2.0 + sq).cbrt();
        let v = (-q / 2.0 - sq).cbrt();
        vec![u + v + shift]
    } else if disc < -1e-14 {
        // Three real roots (trigonometric).
        let m = 2.0 * (-p / 3.0).sqrt();
        let theta = (3.0 * q / (p * m)).clamp(-1.0, 1.0).acos() / 3.0;
        (0..3)
            .map(|k| {
                m.fma(
                    (theta - 2.0 * std::f64::consts::PI * f64::from(k) / 3.0).cos(),
                    shift,
                )
            })
            .collect()
    } else {
        // Repeated roots.
        let u = (-q / 2.0).cbrt();
        vec![2.0 * u + shift, -u + shift]
    }
}

/// Real roots of `a x² + b x + c`, with linear fallback.
fn real_roots_quadratic(a: f64, b: f64, c: f64) -> Vec<f64> {
    if a.abs() < 1e-14 {
        if b.abs() < 1e-14 {
            return Vec::new();
        }
        return vec![-c / b];
    }
    let disc = b * b - 4.0 * a * c;
    if disc < 0.0 {
        Vec::new()
    } else {
        let sq = disc.sqrt();
        vec![(-b - sq) / (2.0 * a), (-b + sq) / (2.0 * a)]
    }
}

/// Minimal complex number for the quartic root finder.
#[derive(Clone, Copy)]
struct Complex {
    re: f64,
    im: f64,
}

impl Complex {
    const fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }
    fn norm(self) -> f64 {
        self.re.hypot(self.im)
    }

    /// Decide only norms well away from a positive normal threshold.
    /// For finite components, m <= hypot <= sqrt(2)*m, where m is the
    /// largest absolute component. The factor-two bands keep rounding away
    /// from the decision; the whole middle band uses the original hypot.
    /// No squares are formed, so tiny components cannot underflow the test.
    fn norm_below_bound(self, threshold: f64) -> Option<bool> {
        let half = threshold * 0.5;
        let twice = threshold * 2.0;
        if threshold <= 0.0
            || !half.is_normal()
            || !twice.is_finite()
            || !self.re.is_finite()
            || !self.im.is_finite()
        {
            return None;
        }
        let (a, b) = (self.re.abs(), self.im.abs());
        if a <= half && b <= half {
            Some(true)
        } else if a >= twice || b >= twice {
            Some(false)
        } else {
            None
        }
    }

    fn norm_below(self, threshold: f64) -> bool {
        self.norm_below_bound(threshold)
            .unwrap_or_else(|| self.norm() < threshold)
    }

    fn norm_at_least(self, threshold: f64) -> bool {
        // Do not negate `norm_below`: hypot(NaN, finite) must make BOTH
        // comparisons false, matching the old maximum's NaN suppression.
        self.norm_below_bound(threshold)
            .map_or_else(|| self.norm() >= threshold, |below| !below)
    }

    /// `Complex::new(1.0, 0.0) * self`, spelled out. The product's fused
    /// multiply-adds have the factor one, and `fma(1, x, y)` is exactly
    /// `x + y`: LLVM folds the intrinsic that way, but not the out-of-line
    /// `wasm32` [`fma`](crate::fma::fma), so the solver writes the sum itself.
    #[allow(clippy::suboptimal_flops)]
    fn one_times(self) -> Self {
        Self::new(self.re + -(0.0 * self.im), self.im + 0.0 * self.re)
    }
}

impl std::ops::Add for Complex {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Self::new(self.re + o.re, self.im + o.im)
    }
}

impl std::ops::Sub for Complex {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Self::new(self.re - o.re, self.im - o.im)
    }
}

impl std::ops::Mul for Complex {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        Self::new(
            self.re.fma(o.re, -(self.im * o.im)),
            self.re.fma(o.im, self.im * o.re),
        )
    }
}

impl std::ops::Div for Complex {
    type Output = Self;
    fn div(self, o: Self) -> Self {
        let den = o.re.fma(o.re, o.im * o.im);
        Self::new(
            self.re.fma(o.re, self.im * o.im) / den,
            self.im.fma(o.re, -(self.re * o.im)) / den,
        )
    }
}

/// Build intersection curves from a collection of ordered 3D points.
///
/// If there are enough points, fits a NURBS curve through them.
fn build_curves_from_points(
    points_3d: &[Point3],
    ipoints: Vec<IntersectionPoint>,
) -> Result<Vec<IntersectionCurve>, MathError> {
    if points_3d.len() < 2 {
        return Ok(vec![]);
    }

    let degree = 3.min(points_3d.len() - 1);
    let curve = interpolate(points_3d, degree)?;
    Ok(vec![IntersectionCurve {
        curve,
        points: ipoints,
    }])
}

// -- Analytic-Analytic Intersection -------------------------------------------

/// Intersect two analytic surfaces using a general marching approach.
///
/// Seeds intersection points by sampling both parameter spaces on a grid,
/// then marches along the intersection curve using the cross product of
/// the two surface normals as the tangent direction.
///
/// # Errors
///
/// Returns an error if curve fitting fails.
#[allow(
    clippy::cast_precision_loss,
    clippy::too_many_lines,
    clippy::similar_names,
    clippy::unnecessary_wraps,
    clippy::type_complexity
)]
pub fn intersect_analytic_analytic(
    a: AnalyticSurface<'_>,
    b: AnalyticSurface<'_>,
    grid_res: usize,
) -> Result<Vec<IntersectionCurve>, MathError> {
    intersect_analytic_analytic_bounded(a, b, grid_res, None, None)
}

/// Intersect two analytic surfaces with optional v-range overrides.
///
/// When `v_range_hint_a` or `v_range_hint_b` is `Some((min, max))`, the
/// marching algorithm searches that v-range instead of the hardcoded default.
/// This is essential for cylinders and cones whose default v-range is small
/// (-1..1 or 0.01..2) but whose actual face may extend much further.
///
/// # Errors
///
/// Returns `MathError` if algebraic intersection fails or marching diverges,
/// and [`MathError::ConvergenceFailure`] when a bounded cylinder pair's
/// marched section cannot be qualified (see
/// [`intersect_analytic_analytic_hinted`]).
pub fn intersect_analytic_analytic_bounded(
    a: AnalyticSurface<'_>,
    b: AnalyticSurface<'_>,
    grid_res: usize,
    v_range_hint_a: Option<(f64, f64)>,
    v_range_hint_b: Option<(f64, f64)>,
) -> Result<Vec<IntersectionCurve>, MathError> {
    intersect_analytic_analytic_hinted(
        a,
        b,
        grid_res,
        VRangeHint::from_width(v_range_hint_a),
        VRangeHint::from_width(v_range_hint_b),
    )
}

/// What a marching `v`-range hint proves about the minor-angle coverage of
/// the torus face it bounds. Only a torus reads it.
///
/// A torus face's band can be a whole turn for three different reasons: the
/// face provably meets every minor angle, its certified lifted band straddles
/// the projection's `0 = 2π` wrap (one `[v0, v1]` in `[0, 2π)` cannot hold
/// it), or nothing about it could be certified. Only the first lets a trace
/// leave the torus solely through its partner wall's band, so only the first
/// may land exits exactly on that rim (see [`intersect_analytic_analytic_hinted`]).
/// A proper sub-band can carry a proof of its own: a full-turn band bounded
/// only by its two rim circles ([`BandCoverage::Rims`]) lands exits on those
/// rims instead.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum BandCoverage {
    /// Infer whole-tube coverage from the hint's width, as
    /// [`intersect_analytic_analytic_bounded`] always has: a torus hint of a
    /// whole turn, or no hint, counts as the whole tube.
    #[default]
    FromWidth,
    /// The face provably meets every minor angle of its torus (a boundary
    /// loop winding in `v`, or one whose attained `v` sweep is a whole turn).
    WholeTube,
    /// The hint only bounds the face conservatively. It proves nothing about
    /// coverage, whatever its width: a wrap-straddling certified band, or an
    /// uncertified face, marched over the whole period.
    Bounded,
    /// The face is the whole band of its torus, cylinder or cone between the
    /// two parallels at the ends of the hint's range: every major angle,
    /// bounded by those two rim circles all the way round and by nothing
    /// else but a seam (a round on a boss's rim, a frustum, a cylinder
    /// side). A trace leaving the range leaves the face through a rim,
    /// inside a boundary edge, never at a patch corner.
    Rims,
}

/// A marching `v`-range hint and what it proves; see [`BandCoverage`].
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct VRangeHint {
    /// The `v` range to march in (`None`: the carrier's default range).
    pub range: Option<(f64, f64)>,
    /// What `range` proves about the face's minor-angle coverage.
    pub coverage: BandCoverage,
}

impl VRangeHint {
    /// A hint whose whole-tube coverage is inferred from its width (the
    /// [`intersect_analytic_analytic_bounded`] contract).
    #[must_use]
    pub const fn from_width(range: Option<(f64, f64)>) -> Self {
        Self {
            range,
            coverage: BandCoverage::FromWidth,
        }
    }

    /// A hint with explicit coverage provenance.
    #[must_use]
    pub const fn new(range: Option<(f64, f64)>, coverage: BandCoverage) -> Self {
        Self { range, coverage }
    }
}

/// Smallest initial march step of the general analytic marcher: ten times
/// its adaptive minimum step, so the curvature halving keeps room to work.
const MIN_SEED_MARCH_STEP: f64 = 1e-5;

/// Distance off each carrier at which [`correct_to_intersection`] stops.
const CORRECTOR_STOP: f64 = 1e-11;

/// Carrier size under which the general marcher scales its step, seed-merge
/// radius and fit residual down with the pair.
const SUB_UNIT_SIZE: f64 = 0.25;

/// Longest adaptive step of [`march_analytic_intersection`], in initial steps.
const MAX_STEP_RATIO: f64 = 4.0;

/// Whether the step from `current` to `next` returns a closed trace to its
/// `seed`: the seed lies on the step, past `current` and up to `next`, off
/// its chord by under a quarter of its length (two points of one curve a
/// step apart bound its arc to well within that), and the step runs the
/// way the trace left the seed (`departure`). Leaving the seed, the seed is
/// behind every step; any other pass near it runs across or against the
/// departure.
fn passes_seed(
    current: Point3,
    next: Point3,
    seed: Point3,
    direction: Vec3,
    departure: Vec3,
) -> bool {
    let chord = next - current;
    let length_sq = chord.dot(chord);
    if length_sq <= 0.0 || direction.dot(departure) <= 0.0 {
        return false;
    }
    let t = (seed - current).dot(chord) / length_sq;
    if t <= 0.0 || t > 1.0 {
        return false;
    }
    let foot = Point3::new(
        t.fma(chord.x(), current.x()),
        t.fma(chord.y(), current.y()),
        t.fma(chord.z(), current.z()),
    );
    (seed - foot).length() < 0.25 * length_sq.sqrt()
}

/// The carriers' unit normals and the section's unit tangent `na x nb` at a
/// section point, or `None` where the carriers are tangent there.
fn seed_frame(na: Vec3, nb: Vec3) -> Option<[Vec3; 3]> {
    let (la, lb) = (na.length(), nb.length());
    if la <= 0.0 || lb <= 0.0 {
        return None;
    }
    let (na, nb) = (na * (1.0 / la), nb * (1.0 / lb));
    let t = na.cross(nb);
    let lt = t.length();
    (lt > 1e-10).then(|| [na, nb, t * (1.0 / lt)])
}

/// Whether two nearby section points can be one branch: each carrier's
/// normal, and the section's oriented tangent, within 20 degrees at both.
/// Two distinct branches close together differ in one of them: the top and
/// bottom of a thin torus tube face opposite ways, and the facing arcs of
/// two loops that nearly touch run opposite ways (the difference of the
/// carriers changes sign across the gap between them). Two points where the
/// carriers are tangent (no frame) merge, as all seeds a step apart did
/// before branches were told apart: coincident carriers are tangent at every
/// seed, and keeping each one marched the whole grid. A tangent point and a
/// transverse one never merge.
fn compatible_frames(kept: Option<[Vec3; 3]>, seed: Option<[Vec3; 3]>) -> bool {
    match (kept, seed) {
        (Some(kept), Some(seed)) => {
            let near = 20.0_f64.to_radians().cos();
            kept.iter().zip(&seed).all(|(x, y)| x.dot(*y) >= near)
        }
        (None, None) => true,
        _ => false,
    }
}

/// Distance from `seed` to an accepted fitted section curve, searched near
/// the fit sample closest to it: over the spans either side of that sample
/// (and, on a closed curve, either side of the seam its first and last
/// samples share), by golden-section search, a bounded 48 evaluations a span
/// pair. The fit holds the spline on both carriers to its residual across
/// every span, so a seed on this branch lies on it to that residual over the
/// sine of the carriers' angle, however coarse the samples.
fn distance_to_fit(
    curve: &crate::nurbs::NurbsCurve,
    params: &[f64],
    points: &[Point3],
    seed: Point3,
) -> f64 {
    let Some(nearest) = points
        .iter()
        .enumerate()
        .map(|(k, p)| (k, (*p - seed).length()))
        .min_by(|x, y| x.1.total_cmp(&y.1))
    else {
        return f64::INFINITY;
    };
    let last = points.len() - 1;
    let mut centres = vec![nearest.0];
    if points[0] == points[last] && (nearest.0 == 0 || nearest.0 == last) {
        centres.push(if nearest.0 == 0 { last } else { 0 });
    }
    let gap = |t: f64| (curve.evaluate(t) - seed).length();
    let mut best = nearest.1;
    let ratio = 0.5 * (5.0_f64.sqrt() - 1.0);
    for centre in centres {
        let (mut lo, mut hi) = (
            params[centre.saturating_sub(1)],
            params[(centre + 1).min(last)],
        );
        let mut x1 = (hi - lo).mul_add(-ratio, hi);
        let mut x2 = (hi - lo).mul_add(ratio, lo);
        let (mut g1, mut g2) = (gap(x1), gap(x2));
        for _ in 0..48 {
            if g1 < g2 {
                hi = x2;
                x2 = x1;
                g2 = g1;
                x1 = (hi - lo).mul_add(-ratio, hi);
                g1 = gap(x1);
            } else {
                lo = x1;
                x1 = x2;
                g1 = g2;
                x2 = (hi - lo).mul_add(ratio, lo);
                g2 = gap(x2);
            }
        }
        best = best.min(g1).min(g2);
    }
    best
}

/// Whether `to` lies on the section branch through `from`, both section
/// points: a bounded walk along the section from `from` towards `to`, in
/// rounds. Each round steps a sixteenth of the remaining gap along the
/// section's tangent (`na x nb`, turned towards `to`), corrects every step
/// onto both carriers, and stops at the closest approach; a step that lands
/// more than half a step across its prediction, falls back, or turns the
/// tangent by over 45 degrees has left the branch. On the branch the
/// closest approach halves the gap many times over each round; on another
/// branch the walk cannot come nearer than the branches' separation, and a
/// round that fails to halve the gap ends the walk. At most six rounds of 24
/// corrected steps, whatever the step of the march.
#[allow(clippy::too_many_arguments)]
fn walk_section(
    a: &AnalyticSurface<'_>,
    b: &AnalyticSurface<'_>,
    surf_a: &dyn Fn(f64, f64) -> Point3,
    norm_a: &dyn Fn(f64, f64) -> Vec3,
    surf_b: &dyn Fn(f64, f64) -> Point3,
    norm_b: &dyn Fn(f64, f64) -> Vec3,
    from: Point3,
    to: Point3,
    u_range_a: (f64, f64),
    v_range_a: (f64, f64),
    u_range_b: (f64, f64),
    v_range_b: (f64, f64),
    tolerance: f64,
) -> bool {
    let tangent_at = |p: Point3| -> Option<Vec3> {
        let (ua, va) = project_analytic(a, p, u_range_a, v_range_a);
        let (ub, vb) = project_analytic(b, p, u_range_b, v_range_b);
        let t = norm_a(ua, va).cross(norm_b(ub, vb));
        let length = t.length();
        (length > 1e-10).then(|| t * (1.0 / length))
    };
    let mut p = from;
    for _ in 0..6 {
        let gap = (to - p).length();
        if gap <= tolerance {
            return true;
        }
        let Some(mut t) = tangent_at(p) else {
            return false;
        };
        if t.dot(to - p) < 0.0 {
            t = -t;
        }
        let h = gap / 16.0;
        let (mut q, mut best, mut best_gap) = (p, p, gap);
        for _ in 0..24 {
            let next = Point3::new(
                h.fma(t.x(), q.x()),
                h.fma(t.y(), q.y()),
                h.fma(t.z(), q.z()),
            );
            let r = correct_to_intersection(
                a, b, surf_a, norm_a, surf_b, norm_b, next, u_range_a, v_range_a, u_range_b,
                v_range_b, 20,
            );
            let miss = r - next;
            let across = (miss - t * miss.dot(t)).length();
            if across > 0.5 * h || (r - q).dot(t) <= 0.0 {
                break;
            }
            let r_gap = (to - r).length();
            if r_gap >= best_gap {
                break;
            }
            best = r;
            best_gap = r_gap;
            let Some(mut onward) = tangent_at(r) else {
                break;
            };
            if onward.dot(t) < 0.0 {
                onward = -onward;
            }
            if onward.dot(t) < FRAC_1_SQRT_2 {
                break;
            }
            t = onward;
            q = r;
        }
        if best_gap > 0.5 * gap {
            return false;
        }
        p = best;
    }
    (to - p).length() <= tolerance
}

/// Physical size of a marched carrier over its parameter ranges: the corner
/// diagonal, widened by the carrier's breadth across its axis where a full
/// period closes the corners onto one meridian (a narrow band of a unit
/// cylinder has corners one band height apart). A torus closes both periods
/// and uses its diameter.
fn marched_carrier_size(
    surface: &AnalyticSurface<'_>,
    eval: &dyn Fn(f64, f64) -> Point3,
    u_range: (f64, f64),
    v_range: (f64, f64),
) -> f64 {
    if let AnalyticSurface::Torus(torus) = surface {
        return 2.0 * (torus.major_radius() + torus.minor_radius());
    }
    let corner = (eval(u_range.0, v_range.0) - eval(u_range.1, v_range.1)).length();
    if !is_u_periodic(surface) {
        return corner;
    }
    let half_turn = u_range.0 + std::f64::consts::PI;
    let breadth = [v_range.0, v_range.1]
        .into_iter()
        .map(|v| (eval(u_range.0, v) - eval(half_turn, v)).length())
        .fold(0.0_f64, f64::max);
    corner.hypot(breadth)
}

/// [`intersect_analytic_analytic_bounded`] with explicit band provenance.
///
/// Identical except for one decision: a marched torus × cone/cylinder-wall
/// trace lands its band exits exactly on the band edge (B39) only when the
/// torus side is a whole tube, and here that must be PROVED
/// ([`BandCoverage::WholeTube`]) instead of read off the hint's width. A
/// whole-turn hint marked [`BandCoverage::Bounded`] marches the same range
/// but keeps the step-short ends every partial torus patch keeps.
///
/// # Errors
///
/// Returns `MathError` if algebraic intersection fails or marching diverges,
/// and [`MathError::ConvergenceFailure`] when a bounded cylinder pair that
/// both algebraic readings refused marches a section it cannot qualify
/// against the actual section: samples within the fit target of the
/// section's transverse field, open traces ending at a band edge, and every
/// section point within both bands traced.
pub fn intersect_analytic_analytic_hinted(
    a: AnalyticSurface<'_>,
    b: AnalyticSurface<'_>,
    grid_res: usize,
    hint_a: VRangeHint,
    hint_b: VRangeHint,
) -> Result<Vec<IntersectionCurve>, MathError> {
    let v_range_hint_a = hint_a.range;
    let v_range_hint_b = hint_b.range;
    let a = normalize_analytic_plane(a)?;
    let b = normalize_analytic_plane(b)?;
    // Try algebraic specialization for known surface pairs before falling
    // back to the general marching approach.
    if let Some(result) = try_algebraic_intersection(&a, &b, v_range_hint_a, v_range_hint_b)? {
        return Ok(result);
    }
    let marched = march_analytic_section(&a, &b, grid_res, hint_a, hint_b)?;
    // A cylinder pair reaches the marcher with bands only after both of its
    // algebraic readings refused; its fits are qualified by wall residuals,
    // which near tangency say nothing of the section. Only axes parallel to
    // rounding are left to the marcher as they always were: their section
    // is rulings (or the whole wall), which the crossing-axes field does not
    // read. Axes at a sine of `1e-6` are no such pair, and an empty march
    // there can hide a section.
    if let (AnalyticSurface::Cylinder(c1), AnalyticSurface::Cylinder(c2)) = (&a, &b)
        && (v_range_hint_a.is_some() || v_range_hint_b.is_some())
        && c1.axis().cross(c2.axis()).length() > PARALLEL_AXES_SINE
    {
        // A band left out bounds nothing on that wall: the marcher's default
        // range is no face's, and coverage proved over it proves nothing of
        // the section beyond it. Read such a wall over the section's whole
        // extent along its axis instead, so a section the march did not
        // reach is refused, never certified away.
        // Where that extent cannot be read (an origin so far out that the
        // closest points do not round to finite values), no band bounds the
        // wall and the reading is refused.
        let extent = cylinder_section_extent(c1, c2);
        let range = |hint: Option<(f64, f64)>, marched: (f64, f64), side: usize| match hint {
            Some(_) => Some(marched),
            None => extent.map(|e| e[side]),
        };
        let (Some(range_a), Some(range_b)) = (
            range(v_range_hint_a, marched.v_range_a, 0),
            range(v_range_hint_b, marched.v_range_b, 1),
        ) else {
            return Err(MathError::ConvergenceFailure { iterations: 0 });
        };
        qualify_bounded_cylinder_section(c1, c2, &marched.curves, range_a, range_b, marched.reach)?;
    }
    Ok(marched.curves)
}

/// Sine between two cylinder axes at or below which they are parallel to
/// rounding: a few dozen ulps of unit vectors.
const PARALLEL_AXES_SINE: f64 = 64.0 * f64::EPSILON;

/// The general marcher's section and what it was marched over.
struct MarchedSection {
    curves: Vec<IntersectionCurve>,
    /// The `v` ranges marched on `a` and `b`.
    v_range_a: (f64, f64),
    v_range_b: (f64, f64),
    /// The longest step a trace takes ([`MAX_STEP_RATIO`] initial steps):
    /// an open trace stops within it of the band edge it leaves.
    reach: f64,
}

/// The general marching path of [`intersect_analytic_analytic_hinted`], for
/// pairs no algebraic reading answers.
#[allow(clippy::too_many_lines)]
fn march_analytic_section(
    a: &AnalyticSurface<'_>,
    b: &AnalyticSurface<'_>,
    grid_res: usize,
    hint_a: VRangeHint,
    hint_b: VRangeHint,
) -> Result<MarchedSection, MathError> {
    let (a, b) = (*a, *b);
    let v_range_hint_a = hint_a.range;
    let v_range_hint_b = hint_b.range;
    let (surf_a, norm_a, u_range_a, default_v_a) = surface_closures(&a);
    let (surf_b, norm_b, u_range_b, default_v_b) = surface_closures(&b);
    let v_range_a = v_range_hint_a.unwrap_or(default_v_a);
    let v_range_b = v_range_hint_b.unwrap_or(default_v_b);
    let bisect_exits = exits_land_on_rims(&a, v_range_a, hint_a.coverage, &b)
        || exits_land_on_rims(&b, v_range_b, hint_b.coverage, &a);

    // Compute characteristic surface dimensions for adaptive parameters.
    // (These corner diagonals keep driving the unit-scale step exactly as
    // before; `sub_unit` below reads the carriers' physical size.)
    let diag_a = if let AnalyticSurface::Torus(torus) = a {
        // Both parameter periods close at the same point, so their corner
        // diagonal is zero even for a large torus. Use its physical diameter.
        2.0 * (torus.major_radius() + torus.minor_radius())
    } else {
        let p00 = surf_a(u_range_a.0, v_range_a.0);
        let p11 = surf_a(u_range_a.1, v_range_a.1);
        (p00 - p11).length()
    };
    let diag_b = if let AnalyticSurface::Torus(torus) = b {
        2.0 * (torus.major_radius() + torus.minor_radius())
    } else {
        let p00 = surf_b(u_range_b.0, v_range_b.0);
        let p11 = surf_b(u_range_b.1, v_range_b.1);
        (p00 - p11).length()
    };
    let char_size = diag_a.min(diag_b).max(0.1);
    // A pair whose smaller carrier is under `SUB_UNIT_SIZE` across marches
    // as the same pair scaled up to that size, then scaled back: step,
    // seed-merge radius and fit residual all shrink with it. The unit
    // floors (a 0.1 size, a 0.005 step, a 1e-9 residual) marched a sub-unit
    // pair as unit geometry: at 1e-3 the seed-merge radius outgrew the
    // whole sphere, so seed 1146's two sphere-torus loops collapsed into one
    // and the second was never marched, and the fitted loops sat up to
    // 7e-10 off a sphere of radius 8e-3, outside the 1.8e-10 the
    // holed-hemisphere mesher allows (B38). The size is physical
    // (`marched_carrier_size`), so a narrow band of a large carrier is not
    // small. A pair at least that size, or of degenerate size, keeps every
    // unit value bit for bit, and no value is ever coarser than unit.
    let physical = marched_carrier_size(&a, surf_a.as_ref(), u_range_a, v_range_a).min(
        marched_carrier_size(&b, surf_b.as_ref(), u_range_b, v_range_b),
    );
    let sub_unit = if physical.is_finite() && physical > 0.0 {
        (physical / SUB_UNIT_SIZE).min(1.0)
    } else {
        1.0
    };

    // Sample surface A on a grid. For each grid point, project it
    // analytically onto surface B to find the closest point, then check
    // if the distance is below threshold (indicating near-intersection).
    #[allow(clippy::type_complexity)]
    let mut seeds: Vec<(Point3, (f64, f64), (f64, f64))> = Vec::new();
    // Coarse threshold scales with the surface size — the distance from
    // a grid point on A to its projection on B can be large even near
    // the intersection (e.g., sphere R=2 and cylinder R=1 → gap ≈ 1).
    let seed_threshold = diag_a.max(diag_b).max(1.0) * 0.5;

    #[allow(clippy::cast_precision_loss)]
    for ia in 0..grid_res {
        for ja in 0..grid_res {
            let ua =
                u_range_a.0 + (u_range_a.1 - u_range_a.0) * (ia as f64 + 0.5) / (grid_res as f64);
            let va =
                v_range_a.0 + (v_range_a.1 - v_range_a.0) * (ja as f64 + 0.5) / (grid_res as f64);

            let pa = surf_a(ua, va);

            // Analytically project onto surface B.
            let (ub, vb) = project_analytic(&b, pa, u_range_b, v_range_b);
            let pb = surf_b(ub, vb);
            let dist = (pa - pb).length();

            if dist < seed_threshold {
                // Seed collection is deliberately coarse; correction before
                // deduplication puts different guesses onto the same seam.
                let mid = Point3::new(
                    (pa.x() + pb.x()) * 0.5,
                    (pa.y() + pb.y()) * 0.5,
                    (pa.z() + pb.z()) * 0.5,
                );
                seeds.push((mid, (ua, va), (ub, vb)));
            }
        }
    }

    // The unit step of the pair scaled up by `1 / sub_unit`, scaled back;
    // the floor only guards the marcher's own minimum step (`h_min`).
    let march_step = if sub_unit < 1.0 {
        let scaled_size = (diag_a.min(diag_b) / sub_unit).max(0.1);
        ((scaled_size * 0.02).clamp(0.005, 0.5) * sub_unit).max(MIN_SEED_MARCH_STEP)
    } else {
        (char_size * 0.02).clamp(0.005, 0.5)
    };
    if seeds.is_empty() {
        return Ok(MarchedSection {
            curves: Vec::new(),
            v_range_a,
            v_range_b,
            reach: MAX_STEP_RATIO * march_step,
        });
    }
    // Which branch a section point is on is no matter of step-sized
    // distance: a cylinder through a torus's spine cuts the tube in two loops
    // one tube diameter apart, and a merge radius of ten steps (0.05 at unit
    // size) swallowed one loop of a 0.014 tube, a radius of one step (4e-3)
    // one of a 1.25e-3 tube's. Two section points are one branch when a
    // bounded walk along the section joins them (`walk_section`, run only
    // from an open end, after a fit) or, after a fit, when one lies on the
    // other's fitted curve (`distance_to_fit`),
    // each to `branch_tolerance`: a thousandth of a step, never under ten
    // times the linear tolerance seeds are corrected to. Before marching,
    // corrected seeds a step apart or closer are one seed only when both
    // carriers' normals and the section's oriented tangent agree at both
    // (`compatible_frames`): no walk, so merging costs no corrections. That
    // only thins the march list; a seed it keeps that lies on a loop already
    // fitted is retired after that fit, before it would be marched.
    let branch_tolerance = (1e-3 * march_step).max(10.0 * Tolerance::new().linear);
    let same_branch = |from: Point3, to: Point3| {
        walk_section(
            &a,
            &b,
            surf_a.as_ref(),
            norm_a.as_ref(),
            surf_b.as_ref(),
            norm_b.as_ref(),
            from,
            to,
            u_range_a,
            v_range_a,
            u_range_b,
            v_range_b,
            branch_tolerance,
        )
    };
    let mut unique_seeds = Vec::new();
    let mut seed_frames: Vec<Option<[Vec3; 3]>> = Vec::new();
    for coarse in &seeds {
        let point = correct_to_intersection(
            &a,
            &b,
            surf_a.as_ref(),
            norm_a.as_ref(),
            surf_b.as_ref(),
            norm_b.as_ref(),
            coarse.0,
            u_range_a,
            v_range_a,
            u_range_b,
            v_range_b,
            20,
        );
        let pa = project_analytic(&a, point, u_range_a, v_range_a);
        let pb = project_analytic(&b, point, u_range_b, v_range_b);
        let tolerance = Tolerance::new().linear;
        if (point - surf_a(pa.0, pa.1)).length() > tolerance
            || (point - surf_b(pb.0, pb.1)).length() > tolerance
        {
            continue;
        }
        let seed = &(point, pa, pb);
        let frame = seed_frame(norm_a(pa.0, pa.1), norm_b(pb.0, pb.1));
        let dominated =
            unique_seeds
                .iter()
                .zip(&seed_frames)
                .any(|(s, kept): (&(Point3, _, _), &_)| {
                    (s.0 - seed.0).length() <= march_step && compatible_frames(*kept, frame)
                });
        if !dominated {
            unique_seeds.push(*seed);
            seed_frames.push(frame);
        }
    }

    // March from each seed.
    let mut curves = Vec::new();
    let mut used_seeds = vec![false; unique_seeds.len()];

    for si in 0..unique_seeds.len() {
        if used_seeds[si] {
            continue;
        }
        used_seeds[si] = true;

        let march_result = march_analytic_intersection(
            &a,
            &b,
            surf_a.as_ref(),
            norm_a.as_ref(),
            surf_b.as_ref(),
            norm_b.as_ref(),
            unique_seeds[si].0,
            u_range_a,
            v_range_a,
            u_range_b,
            v_range_b,
            march_step,
            is_u_periodic(&a),
            is_u_periodic(&b),
            bisect_exits,
        )?;

        if march_result.len() >= 2 {
            // The unit residual (1e-9) scaled with the pair, but never under
            // what the corrector delivers (it stops `CORRECTOR_STOP` off each
            // carrier; the 0.25 refinement margin keeps twice that) nor under
            // a reserve for the trace's own coordinate rounding, and never
            // over the unit residual: a small pair far from the origin fits
            // as loosely as unit geometry did, no looser.
            let magnitude = march_result
                .iter()
                .map(|p| p.x().abs().max(p.y().abs()).max(p.z().abs()))
                .fold(0.0_f64, f64::max);
            let fit_tolerance = (1e-9 * sub_unit)
                .max(8.0 * CORRECTOR_STOP)
                .max(256.0 * f64::EPSILON * magnitude)
                .min(1e-9);
            let ends = (march_result.first() != march_result.last())
                .then(|| {
                    march_result
                        .first()
                        .copied()
                        .zip(march_result.last().copied())
                })
                .flatten();

            // Interpolating on-carrier samples does not keep the spline on
            // either carrier between them. Refine offending spans to a tighter
            // residual than topology welding, so trimming and tessellation use
            // the same geometric seam. Refuse the whole intersection if the
            // bounded refinement cannot qualify every branch.
            let mut fit_points = march_result;
            let mut fitted = false;
            let mut fitted_curve: Option<(crate::nurbs::NurbsCurve, Vec<f64>, Vec<Point3>)> = None;
            for _ in 0..12 {
                let mut max_residual = 0.0_f64;
                let curve = interpolate(&fit_points, 3.min(fit_points.len() - 1))?;
                let params = crate::nurbs::fitting::chord_length_params(&fit_points);
                let mut splits = Vec::with_capacity(params.len() - 1);
                let mut hard_splits = Vec::with_capacity(params.len() - 1);
                for ts in params.windows(2) {
                    let mut bad = false;
                    let mut hard_bad = false;
                    for fraction in [0.25, 0.5, 0.75] {
                        let p = curve.evaluate((ts[1] - ts[0]).fma(fraction, ts[0]));
                        let (ua, va) = project_analytic(&a, p, u_range_a, v_range_a);
                        let (ub, vb) = project_analytic(&b, p, u_range_b, v_range_b);
                        let residual = (p - surf_a(ua, va))
                            .length()
                            .max((p - surf_b(ub, vb)).length());
                        max_residual = max_residual.max(residual);
                        // Leave margin for interpolation changes in adjacent spans.
                        bad |= residual > 0.25 * fit_tolerance;
                        hard_bad |= residual > fit_tolerance;
                    }
                    splits.push(bad);
                    hard_splits.push(hard_bad);
                }
                let accepted = max_residual <= fit_tolerance;
                if accepted {
                    fitted_curve = Some((curve.clone(), params.clone(), fit_points.clone()));
                    let points = fit_points
                        .iter()
                        .map(|&point| IntersectionPoint {
                            point,
                            param1: (0.0, 0.0),
                            param2: (0.0, 0.0),
                        })
                        .collect();
                    curves.push(IntersectionCurve { curve, points });
                    fitted = true;
                    break;
                }
                let neighborhood_count = |mask: &[bool]| {
                    (0..mask.len())
                        .filter(|&i| {
                            mask[i]
                                || (i > 0 && mask[i - 1])
                                || mask.get(i + 1).copied().unwrap_or(false)
                        })
                        .count()
                };
                // Near the point budget, reserve refinement for spans that
                // actually fail support rather than consuming it on margin.
                if fit_points.len() + neighborhood_count(&splits) > 2048 {
                    splits = hard_splits;
                }
                let mut refined = Vec::with_capacity(fit_points.len());
                for (i, ts) in params.windows(2).enumerate() {
                    refined.push(fit_points[i]);
                    // A new interpolation sample changes neighboring spline
                    // spans too. Refining that neighborhood avoids repeatedly
                    // moving a just-over-tolerance error to the next span.
                    if splits[i]
                        || (i > 0 && splits[i - 1])
                        || splits.get(i + 1).copied().unwrap_or(false)
                    {
                        let p = curve.evaluate(f64::midpoint(ts[0], ts[1]));
                        refined.push(correct_to_intersection(
                            &a,
                            &b,
                            surf_a.as_ref(),
                            norm_a.as_ref(),
                            surf_b.as_ref(),
                            norm_b.as_ref(),
                            p,
                            u_range_a,
                            v_range_a,
                            u_range_b,
                            v_range_b,
                            20,
                        ));
                    }
                }
                if refined.len() + 1 > 2048 {
                    break;
                }
                if let Some(last) = fit_points.last() {
                    refined.push(*last);
                }
                fit_points = refined;
            }
            if !fitted {
                return Err(MathError::ConvergenceFailure { iterations: 12 });
            }
            // A seed on the branch just fitted is this loop's, and marching it
            // again would duplicate the loop, or close a partial one that the
            // fit then refuses. The coarse trace is no measure of that: its
            // chords cut corners (a seed sat 0.095 off a 0.07 closing chord
            // of a 0.31 loop round a 0.05 tube, when loops closed within five
            // steps of their seed). Nor is a radius about the trace: ten
            // steps merged distinct loops 0.028 apart, a quarter step would
            // merge those round a 1.25e-5 tube. A seed is this loop's when it
            // lies on the fitted curve, or, past an open end (the trace stops
            // up to one longest step short of the band edge it leaves, beyond
            // the fit), when the walk from that end reaches it.
            if let Some((curve, params, points)) = &fitted_curve {
                let reach = MAX_STEP_RATIO * march_step;
                for (sj, other) in unique_seeds.iter().enumerate() {
                    if used_seeds[sj] {
                        continue;
                    }
                    let seed = other.0;
                    let on_curve = distance_to_fit(curve, params, points, seed) <= branch_tolerance;
                    let past_end = ends.is_some_and(|(first, last)| {
                        [first, last]
                            .into_iter()
                            .any(|end| (seed - end).length() <= reach && same_branch(end, seed))
                    });
                    if on_curve || past_end {
                        used_seeds[sj] = true;
                    }
                }
            }
        }
    }

    Ok(MarchedSection {
        curves,
        v_range_a,
        v_range_b,
        reach: MAX_STEP_RATIO * march_step,
    })
}

/// Try algebraic (closed-form or semi-algebraic) intersection for known
/// surface pairs before falling back to general marching.
///
/// Returns `Some(curves)` if a specialized method exists, `None` otherwise.
///
/// Currently handles:
/// - **Sphere-sphere**: intersection is a circle (plane through the two centers)
/// - **Coaxial cylinders**: same axis → circle(s) or empty
/// - **Cylinder-cylinder**: quadratic in `v`; the equal-radius perpendicular
///   crossing degenerates to two exact ellipses ([`exact_cylinder_cylinder`])
/// - **Sphere-cylinder**: reduce to quadratic in one parameter
#[allow(clippy::too_many_lines)]
fn try_algebraic_intersection(
    a: &AnalyticSurface<'_>,
    b: &AnalyticSurface<'_>,
    v_range_a: Option<(f64, f64)>,
    v_range_b: Option<(f64, f64)>,
) -> Result<Option<Vec<IntersectionCurve>>, MathError> {
    match (a, b) {
        (AnalyticSurface::Cone(cone), AnalyticSurface::Cylinder(cyl)) => {
            algebraic_parallel_cone_cylinder(cone, cyl, v_range_a, v_range_b)
        }
        (AnalyticSurface::Cylinder(cyl), AnalyticSurface::Cone(cone)) => {
            algebraic_parallel_cone_cylinder(cone, cyl, v_range_b, v_range_a)
        }
        (AnalyticSurface::Sphere(s1), AnalyticSurface::Sphere(s2)) => {
            algebraic_sphere_sphere(s1, s2).map(Some)
        }
        (AnalyticSurface::Cylinder(c1), AnalyticSurface::Cylinder(c2)) => {
            let axis_dot = c1.axis().dot(c2.axis()).abs();
            if axis_dot > 1.0 - 1e-10 {
                // Axes are parallel — check if they're the same line.
                let delta = c2.origin() - c1.origin();
                let delta_vec = Vec3::new(delta.x(), delta.y(), delta.z());
                let along = delta_vec.dot(c1.axis());
                let perp = (delta_vec - c1.axis() * along).length();
                if perp < 1e-8 {
                    // Coaxial: same axis, different radii → no intersection
                    // (unless equal radius → degenerate overlap, skip)
                    if (c1.radius() - c2.radius()).abs() < 1e-8 {
                        return Ok(None); // Overlapping — let marcher handle
                    }
                    return Ok(Some(vec![])); // Coaxial, different radii
                }
            }
            // Non-coaxial: algebraic quadratic in v. Each order samples a
            // different cylinder's angle; where one refuses (its roots or fit
            // miss the target: nearly parallel axes put the roots of the
            // wider cylinder's sweep at `|v| ~ 1/sin`), the other is tried.
            // The direct form goes first in both orders, so every section it
            // qualifies reads exactly as before; the stable form only takes a
            // pair it refuses.
            if let Some(curves) = equal_radius_crossing_ellipses(c1, c2)? {
                return Ok(Some(curves));
            }
            // Pairs near an equal-radius crossing (the band a tolerance-based
            // crossing test once accepted) have walls nearly tangent where
            // their loops pass closest; there a fit within the target of both
            // walls can still round the section by 1e-3. Their sampled
            // sections must lie on the section itself, or are refused.
            let near_crossing = near_equal_radius_crossing(c1, c2);
            let qualified = |curves: &[IntersectionCurve]| {
                !near_crossing || on_cylinder_section(c1, c2, curves)
            };
            // A bounded call's bands, for a reading the sampler forms about
            // the axes' closest points (see `cylinder_section_anchor`).
            let bands =
                (v_range_a.is_some() || v_range_b.is_some()).then_some([v_range_a, v_range_b]);
            let swapped = bands.map(|[a, b]| [b, a]);
            for fit in [CylCylFit::Direct, CylCylFit::Stable] {
                if let Some(curves) = sample_cylinder_cylinder(c1, c2, fit, bands)?
                    && qualified(&curves)
                {
                    return Ok(Some(curves));
                }
                if let Some(mut curves) = sample_cylinder_cylinder(c2, c1, fit, swapped)?
                    && qualified(&curves)
                {
                    for curve in &mut curves {
                        for point in &mut curve.points {
                            std::mem::swap(&mut point.param1, &mut point.param2);
                        }
                    }
                    return Ok(Some(curves));
                }
            }
            // Both orders refused a section of non-parallel axes. Without a
            // v range the marcher searches `|v| <= 1` only, so an empty
            // result there is no reading of the section: refuse explicitly.
            let parallel = c1.axis().cross(c2.axis()).length_squared() < 1e-12;
            if !parallel && v_range_a.is_none() && v_range_b.is_none() {
                return Err(MathError::ResourceLimitExceeded {
                    resource: "cylinder-cylinder section fit samples",
                    limit: CYL_CYL_MAX_SAMPLES,
                    actual: 2 * CYL_CYL_MAX_SAMPLES,
                });
            }
            Ok(None)
        }
        // Sphere-cylinder (both orderings).
        (AnalyticSurface::Sphere(s), AnalyticSurface::Cylinder(c))
        | (AnalyticSurface::Cylinder(c), AnalyticSurface::Sphere(s)) => {
            algebraic_sphere_cylinder(s, c)
        }
        // Coaxial torus-cylinder (both orderings): exact circles; the
        // quartic marcher only runs for the non-coaxial configurations.
        (AnalyticSurface::Torus(t), AnalyticSurface::Cylinder(c))
        | (AnalyticSurface::Cylinder(c), AnalyticSurface::Torus(t)) => {
            algebraic_torus_cylinder(t, c)
        }
        // Axis-centred torus-sphere (both orderings): exact circles.
        (AnalyticSurface::Torus(t), AnalyticSurface::Sphere(s))
        | (AnalyticSurface::Sphere(s), AnalyticSurface::Torus(t)) => algebraic_torus_sphere(t, s),
        (AnalyticSurface::Cone(c1), AnalyticSurface::Cone(c2)) => algebraic_cone_cone(c1, c2),
        // Coaxial torus-torus, torus-cone, and cone-sphere: exact rings via
        // the meridian circle-circle / line-circle reduction (issue #260);
        // non-coaxial configurations defer to the marcher (`None`).
        (AnalyticSurface::Torus(t1), AnalyticSurface::Torus(t2)) => algebraic_torus_torus(t1, t2),
        (AnalyticSurface::Torus(t), AnalyticSurface::Cone(c))
        | (AnalyticSurface::Cone(c), AnalyticSurface::Torus(t)) => algebraic_torus_cone(t, c),
        (AnalyticSurface::Cone(c), AnalyticSurface::Sphere(s)) => {
            algebraic_cone_sphere(c, s, v_range_a)
        }
        (AnalyticSurface::Sphere(s), AnalyticSurface::Cone(c)) => {
            algebraic_cone_sphere(c, s, v_range_b)
        }
        // Plane pairs: exact closed forms, never the marcher.
        (
            AnalyticSurface::Plane { normal: n1, d: d1 },
            AnalyticSurface::Plane { normal: n2, d: d2 },
        ) => {
            let exacts = exact_plane_analytic_bounded(
                AnalyticSurface::Plane {
                    normal: *n1,
                    d: *d1,
                },
                *n2,
                *d2,
                None,
            )?;
            Ok(Some(exacts_to_marched(&exacts, a, b, 1.0)?))
        }
        (AnalyticSurface::Plane { normal, d }, other)
        | (other, AnalyticSurface::Plane { normal, d }) => {
            // Plane × quadric: the exact conic routes. A line (plane parallel
            // to a cylinder/cone axis) spans the partner's v extent; the
            // marcher-API convention re-trims downstream anyway.
            let v_extent = match other {
                AnalyticSurface::Cylinder(_) | AnalyticSurface::Cone(_) => v_range_a
                    .or(v_range_b)
                    .map_or(2.0, |(lo, hi)| (hi - lo).abs().max(1.0)),
                _ => 1.0,
            };
            let exacts = exact_plane_analytic_bounded(*other, *normal, *d, None)?;
            Ok(Some(exacts_to_marched(&exacts, a, b, v_extent / 2.0)?))
        } // Every pair of the five variants has an arm above; a future variant
          // is flagged here by the compiler instead of silently marching.
    }
}

/// Exact positive-nappe hyperbola for structurally identical parallel cones.
///
/// Stored axes and angles must match exactly: nearby carriers keep the general
/// path. With `m = cot(angle)`, apex displacement `delta`, `h = axis·delta`,
/// and perpendicular length `d`, subtracting the two cone equations gives the
/// radical plane `(delta - axis*(1+m*m)*h)·(p-midpoint) = 0`. For a resolved
/// transverse separation `d > m*abs(h)`, its restriction is one hyperbola on
/// both positive nappes. The other branch is on both negative nappes.
///
/// `None` leaves coincident, unequal, nonparallel and unresolved/degenerate
/// configurations on their existing path. Tolerance only rejects a section;
/// it never promotes unequal carrier parameters to this family.
///
/// # Errors
/// Returns a math error if the qualified finite hyperbola frame is invalid.
pub fn exact_equal_parallel_cone_hyperbola(
    first: &ConicalSurface,
    second: &ConicalSurface,
    tolerance: Tolerance,
) -> Result<Option<Hyperbola3D>, MathError> {
    let axis = first.axis();
    let axis_bits = |v: Vec3| [v.x().to_bits(), v.y().to_bits(), v.z().to_bits()];
    if axis_bits(axis) != axis_bits(second.axis())
        || first.half_angle().to_bits() != second.half_angle().to_bits()
        || !tolerance.linear.is_finite()
        || tolerance.linear <= 0.0
    {
        return Ok(None);
    }
    let (sin, cos) = first.half_angle().sin_cos();
    let slope = cos / sin;
    let slope2 = slope * slope;
    if !slope2.is_finite() || sin <= 0.0 || cos <= 0.0 {
        return Ok(None);
    }
    let delta = second.apex() - first.apex();
    let along = delta.dot(axis);
    let perpendicular = delta - axis * along;
    let distance = perpendicular.length();
    let gap = distance - slope * along.abs();
    let sum = distance + slope * along.abs();
    if ![distance, along, gap, sum].into_iter().all(f64::is_finite) || gap <= tolerance.linear {
        return Ok(None);
    }
    let normal = perpendicular - axis * (slope2 * along);
    let normal_length = normal.length();
    let major = 0.5 * (normal_length / slope);
    let minor = 0.5 * (gap * sum).sqrt();
    if ![normal_length, major, minor]
        .into_iter()
        .all(f64::is_finite)
        || major <= tolerance.linear
        || minor <= tolerance.linear
    {
        return Ok(None);
    }
    let normal = normal * normal_length.recip();
    let real_axis = axis - normal * normal.dot(axis);
    let center = first.apex() + delta * 0.5;
    Ok(Some(Hyperbola3D::with_axes(
        center, normal, real_axis, major, minor,
    )?))
}

/// Exact coaxial cone-cone intersection: returns the shared circle.
///
/// Two cones that share an axis are concentric circles at every axial
/// station, so they meet only where their radii are equal. Each cone's
/// radius is linear in the axial coordinate `t` (measured along the shared
/// axis from cone 1's apex): `r1 = m1·t` and `r2 = m2·σ·(t − d2)`, where
/// `m_i = cot(half_angle_i)`, `σ = sign(axis2·axis1)`, and `d2` is cone 2's
/// apex position in that coordinate. Equating gives a single crossing `t*`
/// → one circle (the shared rim). The general marcher mishandles this case:
/// at the radii-crossing the surfaces are nearly tangent, so a grid-seeded
/// march fragments the clean circle into dozens of degenerate micro-curves.
///
/// Returns `Some(vec![circle])` for a genuine crossing, `Some(vec![])` when
/// the cones do not meet (parallel radius lines or a crossing on the wrong
/// nappe), and `None` for the identical-cone overlap or a degenerate
/// (near-flat) cone — both of which fall through to the general path.
///
/// # Errors
///
/// Returns [`MathError`] if the shared-rim `Circle3D` cannot be constructed
/// (e.g. a non-finite center or radius from a malformed cone).
pub fn exact_cone_cone(
    c1: &ConicalSurface,
    c2: &ConicalSurface,
) -> Result<Option<Vec<ExactIntersectionCurve>>, MathError> {
    let axis = c1.axis();
    let axis2 = c2.axis();

    // Coaxial check: parallel axes and the second apex lies on the first axis.
    if axis.dot(axis2).abs() < 1.0 - 1e-10 {
        return Ok(None); // Non-coaxial: quartic curve, let the marcher handle.
    }
    let apex1 = c1.apex();
    let apex2 = c2.apex();
    let delta = apex2 - apex1;
    let delta_v = Vec3::new(delta.x(), delta.y(), delta.z());
    let along = delta_v.dot(axis);
    if (delta_v - axis * along).length() > 1e-8 {
        return Ok(None); // Parallel but offset axes — not coaxial.
    }

    let (s1, s2) = (c1.half_angle().sin(), c2.half_angle().sin());
    if s1.abs() < 1e-12 || s2.abs() < 1e-12 {
        return Ok(None); // Degenerate (near-flat) cone.
    }
    let m1 = c1.half_angle().cos() / s1;
    let m2 = c2.half_angle().cos() / s2;
    let sigma = if axis.dot(axis2) >= 0.0 { 1.0 } else { -1.0 };
    let d2 = along; // apex2 position along `axis`, measured from apex1.

    let denom = m1 - m2 * sigma;
    if denom.abs() < 1e-12 {
        // Parallel radius lines: identical cones (coincident apex, same opening)
        // overlap — defer to the general/same-domain path; otherwise no meeting.
        if sigma > 0.0 && d2.abs() < 1e-9 {
            return Ok(None);
        }
        return Ok(Some(vec![]));
    }

    let t_star = (-m2 * sigma * d2) / denom;
    let radius = m1 * t_star;
    if radius < 1e-12 {
        return Ok(Some(vec![])); // Crossing on the wrong nappe / no real circle.
    }

    let center = Point3::new(
        apex1.x() + axis.x() * t_star,
        apex1.y() + axis.y() * t_star,
        apex1.z() + axis.z() * t_star,
    );
    let circle = Circle3D::new(center, axis, radius)?;
    Ok(Some(vec![ExactIntersectionCurve::Circle(circle)]))
}

/// Exact coaxial cone-cylinder intersection: returns the shared circle.
///
/// A cone and a cylinder sharing an axis are concentric circles at every
/// axial station, so they meet only where the cone's radius equals the
/// cylinder's. The cone radius is linear in the axial coordinate `t` from its
/// apex (`r = m·t`, `m = cot(half_angle)`), the cylinder radius is the
/// constant `R`, so `m·t = R` gives a single crossing `t*` → one circle. This
/// is the gridfinity lip's top knife edge (inner tapered corner = cone, outer
/// corner = cylinder, concentric, radii matching at `Z_PEAK`); the general
/// marcher fragments that near-tangent contact into dozens of degenerate
/// micro-curves.
///
/// Returns `Some(vec![circle])` for a genuine crossing, `Some(vec![])` when
/// the crossing degenerates to the apex, and `None` (defer to the marcher)
/// when the surfaces are not coaxial or the cone is near-flat / near-axial.
///
/// # Errors
///
/// Returns [`MathError`] if the shared `Circle3D` cannot be constructed.
pub fn exact_cone_cylinder(
    cone: &ConicalSurface,
    cyl: &CylindricalSurface,
) -> Result<Option<Vec<ExactIntersectionCurve>>, MathError> {
    let axis = cone.axis();
    let cyl_axis = cyl.axis();

    // Coaxial check: parallel axes and the cone apex on the cylinder's axis.
    if axis.dot(cyl_axis).abs() < 1.0 - 1e-10 {
        return Ok(None);
    }
    let apex = cone.apex();
    let delta = apex - cyl.origin();
    let delta_v = Vec3::new(delta.x(), delta.y(), delta.z());
    let along = delta_v.dot(cyl_axis);
    if (delta_v - cyl_axis * along).length() > 1e-8 {
        return Ok(None);
    }

    let s = cone.half_angle().sin();
    if s.abs() < 1e-12 {
        return Ok(None); // near-flat cone.
    }
    let m = cone.half_angle().cos() / s; // dr/dt along the cone axis.
    if m.abs() < 1e-12 {
        return Ok(None); // near-axial cone: radius ~constant.
    }

    let t_star = cyl.radius() / m; // where the cone radius m·t equals R.
    if t_star.abs() < 1e-12 {
        return Ok(Some(vec![])); // crossing at the apex — no real circle.
    }
    let center = Point3::new(
        apex.x() + axis.x() * t_star,
        apex.y() + axis.y() * t_star,
        apex.z() + axis.z() * t_star,
    );
    let circle = Circle3D::new(center, axis, cyl.radius())?;
    Ok(Some(vec![ExactIntersectionCurve::Circle(circle)]))
}

/// Algebraic coaxial cone-cone intersection (NURBS form for the general
/// bounded path). Delegates to [`exact_cone_cone`] and samples each exact
/// circle into an interpolated NURBS `IntersectionCurve`, mirroring the
/// sphere-cylinder algebraic path. phase FF prefers the exact circle form
/// directly (so the section edge links to the coincident boundary), but a
/// caller of `intersect_analytic_analytic_bounded` still gets one clean
/// curve instead of the marcher's fragments.
fn algebraic_cone_cone(
    c1: &ConicalSurface,
    c2: &ConicalSurface,
) -> Result<Option<Vec<IntersectionCurve>>, MathError> {
    let Some(exacts) = exact_cone_cone(c1, c2)? else {
        return Ok(None);
    };
    let mut curves = Vec::new();
    for exact in exacts {
        let ExactIntersectionCurve::Circle(circle) = exact else {
            continue;
        };
        let n_samples = 33;
        let mut positions = Vec::with_capacity(n_samples);
        let mut points = Vec::with_capacity(n_samples);
        #[allow(clippy::cast_precision_loss)]
        for i in 0..n_samples {
            let theta = TAU * i as f64 / (n_samples - 1) as f64;
            let pt = crate::traits::ParametricCurve::evaluate(&circle, theta);
            positions.push(pt);
            points.push(IntersectionPoint {
                point: pt,
                param1: (0.0, 0.0),
                param2: (0.0, 0.0),
            });
        }
        let degree = 3.min(positions.len() - 1);
        let curve = interpolate(&positions, degree)?;
        curves.push(IntersectionCurve { curve, points });
    }
    Ok(Some(curves))
}

/// Exact coaxial sphere-cylinder intersection: returns the shared circle(s).
///
/// A sphere of radius `R` centered at `C` and a cylinder of radius `r` whose
/// axis passes through `C` meet in concentric circles of radius `r` at the
/// axial stations where `sqrt(R² − z²) = r`, i.e. `z = ±sqrt(R² − r²)`
/// measured from `C` along the axis. A proper crossing yields two circles; a
/// tangent contact (`r = R`) yields one; a cylinder wider than the sphere, or
/// a non-coaxial configuration (quartic curve), yields none/defers.
///
/// Mirrors [`exact_cone_cylinder`] so phase FF can emit the section as an
/// exact `Circle3D` (which the closed-circle split + seam adoption recognise)
/// rather than the marcher's NURBS fragments.
///
/// Returns `Some(vec![..])` (0, 1, or 2 circles) for the coaxial case, and
/// `None` (defer to the general marcher) when the axes are not coaxial.
///
/// # Errors
///
/// Returns [`MathError`] if a shared `Circle3D` cannot be constructed.
pub fn exact_sphere_cylinder(
    sphere: &SphericalSurface,
    cyl: &CylindricalSurface,
) -> Result<Option<Vec<ExactIntersectionCurve>>, MathError> {
    let sc = sphere.center();
    let r_sphere = sphere.radius();
    let co = cyl.origin();
    let axis = cyl.axis();
    let r_cyl = cyl.radius();

    // Project sphere center onto the cylinder axis.
    let delta = sc - co;
    let delta_vec = Vec3::new(delta.x(), delta.y(), delta.z());
    let along = delta_vec.dot(axis);
    let perp_vec = delta_vec - axis * along;
    let d_perp = perp_vec.length();

    // Non-coaxial sphere-cylinder intersections produce quartic curves;
    // defer those to the general marcher.
    if d_perp > 1e-7 {
        return Ok(None);
    }

    // Coaxial: the sphere center lies on the cylinder axis. No real circle
    // when the cylinder is wider than the sphere or they are tangent-internal.
    if r_cyl > r_sphere + 1e-10 {
        return Ok(Some(vec![]));
    }
    let z_sq = r_sphere * r_sphere - r_cyl * r_cyl;
    if z_sq < 0.0 {
        return Ok(Some(vec![]));
    }
    let z = z_sq.sqrt();

    // The sphere center projected onto the axis is the midpoint of the two
    // section circles, each offset by ±z along the axis with radius `r_cyl`.
    let center_axis_pt = Point3::new(
        co.x() + axis.x() * along,
        co.y() + axis.y() * along,
        co.z() + axis.z() * along,
    );

    let mut circles = Vec::new();
    let offsets: &[f64] = if z < 1e-10 { &[0.0] } else { &[z, -z] };
    for &z_offset in offsets {
        let center = Point3::new(
            center_axis_pt.x() + axis.x() * z_offset,
            center_axis_pt.y() + axis.y() * z_offset,
            center_axis_pt.z() + axis.z() * z_offset,
        );
        let circle = Circle3D::new(center, axis, r_cyl)?;
        circles.push(ExactIntersectionCurve::Circle(circle));
    }
    Ok(Some(circles))
}

/// Exact transversal sphere-sphere intersection.
///
/// Two distinct spheres meet in the radical plane perpendicular to the line
/// between their centres.  A proper crossing is therefore an exact circle;
/// separated or strictly-contained spheres have no section.  Coincident and
/// tangential configurations return `None` so callers can route those contact
/// classes through their dedicated same-domain/tangency handling instead of
/// pretending that a zero-radius circle is a section curve.
///
/// # Errors
///
/// Returns [`MathError`] if the radical-plane circle cannot be constructed.
pub fn exact_sphere_sphere(
    s1: &SphericalSurface,
    s2: &SphericalSurface,
) -> Result<Option<Vec<ExactIntersectionCurve>>, MathError> {
    let c1 = s1.center();
    let c2 = s2.center();
    let r1 = s1.radius();
    let r2 = s2.radius();
    let delta = c2 - c1;
    let distance = delta.length();
    let scale = r1.max(r2).max(distance);
    let linear_tol = scale * 1e-10;

    if distance <= linear_tol {
        return if (r1 - r2).abs() <= linear_tol {
            Ok(None)
        } else {
            Ok(Some(Vec::new()))
        };
    }

    let radius_sum = r1 + r2;
    let radius_difference = (r1 - r2).abs();
    if distance > radius_sum + linear_tol || distance < radius_difference - linear_tol {
        return Ok(Some(Vec::new()));
    }

    let axis = delta.normalize()?;
    let plane_offset = (distance * distance + (r1 - r2) * (r1 + r2)) / (2.0 * distance);
    let circle_radius_sq = (r1 - plane_offset) * (r1 + plane_offset);
    if circle_radius_sq <= linear_tol * scale {
        return Ok(None);
    }

    let center = c1 + axis * plane_offset;
    let circle = Circle3D::new(center, axis, circle_radius_sq.sqrt())?;
    Ok(Some(vec![ExactIntersectionCurve::Circle(circle)]))
}

/// Algebraic sphere-cylinder intersection (NURBS form for the general bounded
/// path). Delegates to [`exact_sphere_cylinder`] and samples each exact circle
/// into an interpolated NURBS `IntersectionCurve`. phase FF prefers the exact
/// circle form directly (so the section edge links to the coincident boundary
/// and the closed-circle splitter can carve the spherical band), but a caller
/// of `intersect_analytic_analytic_bounded` still gets clean curves instead of
/// the marcher's fragments.
fn algebraic_sphere_cylinder(
    sphere: &SphericalSurface,
    cyl: &CylindricalSurface,
) -> Result<Option<Vec<IntersectionCurve>>, MathError> {
    let Some(exacts) = exact_sphere_cylinder(sphere, cyl)? else {
        return Ok(None);
    };

    let mut curves = Vec::new();
    for exact in exacts {
        let ExactIntersectionCurve::Circle(circle) = exact else {
            continue;
        };
        let n_samples = 33;
        let mut points = Vec::with_capacity(n_samples);
        let mut positions = Vec::with_capacity(n_samples);
        #[allow(clippy::cast_precision_loss)]
        for i in 0..n_samples {
            let theta = TAU * i as f64 / (n_samples - 1) as f64;
            let pt = crate::traits::ParametricCurve::evaluate(&circle, theta);
            positions.push(pt);
            points.push(IntersectionPoint {
                point: pt,
                param1: (0.0, 0.0),
                param2: (0.0, 0.0),
            });
        }
        let degree = 3.min(positions.len() - 1);
        let curve = interpolate(&positions, degree)?;
        curves.push(IntersectionCurve { curve, points });
    }

    Ok(Some(curves))
}

/// Exact coaxial torus-cylinder intersection: the shared circle(s).
///
/// A torus (major `R`, minor `r_t`) and a cylinder of radius `r_c` on the
/// same axis meet where the tube cross-section `(ρ − R)² + z² = r_t²` has
/// `ρ = r_c`: at `z = ±sqrt(r_t² − (r_c − R)²)` from the torus centre
/// plane, each a full circle of radius `r_c` about the shared axis. A
/// proper crossing yields two circles, tangency (`|r_c − R| = r_t`) one,
/// and a cylinder outside the tube's radial reach none — all exact, so the
/// quartic marcher (and its NURBS fits) never runs for this configuration.
/// Perpendicular pairs with disjoint or merely touching axial slabs have no
/// intersection curves. Other non-coaxial pairs defer (`None`).
///
/// # Errors
///
/// Returns [`MathError`] if a shared `Circle3D` cannot be constructed.
pub fn exact_torus_cylinder(
    torus: &ToroidalSurface,
    cyl: &CylindricalSurface,
) -> Result<Option<Vec<ExactIntersectionCurve>>, MathError> {
    let axis_t = torus.z_axis();
    let axis_c = cyl.axis();
    // With perpendicular axes, both carriers lie in bounded slabs along
    // the torus axis. Disjoint slabs have no intersection; touching slabs
    // meet at isolated tangent points (a cylinder generator against the
    // torus's extreme latitude circle), never a one-dimensional curve.
    // Do not march a near-tangent cloud into a spurious fitted loop.
    let slab_separation = (torus.center() - cyl.origin()).dot(axis_t).abs();
    if axis_t.dot(axis_c) == 0.0 && slab_separation >= torus.minor_radius() + cyl.radius() {
        return Ok(Some(vec![]));
    }
    if axis_t.dot(axis_c).abs() < 1.0 - 1e-10 {
        return Ok(None);
    }
    let delta = torus.center() - cyl.origin();
    let delta_vec = Vec3::new(delta.x(), delta.y(), delta.z());
    let along = delta_vec.dot(axis_c);
    if (delta_vec - axis_c * along).length() > 1e-7 {
        return Ok(None);
    }

    let dr = cyl.radius() - torus.major_radius();
    let h_sq = torus.minor_radius().fma(torus.minor_radius(), -(dr * dr));
    if h_sq < -1e-12 {
        // The cylinder misses the tube entirely — exactly no intersection.
        return Ok(Some(vec![]));
    }
    let h = h_sq.max(0.0).sqrt();

    let c0 = torus.center();
    let offsets: &[f64] = if h < 1e-10 { &[0.0] } else { &[h, -h] };
    let mut circles = Vec::new();
    for &z in offsets {
        let center = Point3::new(
            axis_t.x().fma(z, c0.x()),
            axis_t.y().fma(z, c0.y()),
            axis_t.z().fma(z, c0.z()),
        );
        circles.push(ExactIntersectionCurve::Circle(Circle3D::new(
            center,
            axis_c,
            cyl.radius(),
        )?));
    }
    Ok(Some(circles))
}

/// Exact axis-centred sphere-torus intersection: the shared circle(s).
///
/// For a sphere whose centre lies on the torus axis at signed offset `d`
/// from the torus centre plane, substituting the tube parameterization
/// `ρ = R + r·cos v`, `z = r·sin v` into the sphere equation gives
/// `A·cos v + B·sin v = C` with `A = 2Rr`, `B = −2dr`,
/// `C = R_s² − R² − r² − d²` — zero, one (tangent), or two tube angles,
/// each an exact circle of radius `R + r·cos v` about the shared axis.
/// A sphere centred off the axis defers (`None`).
///
/// # Errors
///
/// Returns [`MathError`] if a shared `Circle3D` cannot be constructed.
pub fn exact_torus_sphere(
    torus: &ToroidalSurface,
    sphere: &SphericalSurface,
) -> Result<Option<Vec<ExactIntersectionCurve>>, MathError> {
    let axis = torus.z_axis();
    let origin = torus.center();
    let delta = sphere.center() - origin;
    let d = delta.dot(axis);
    // An almost axial sphere need not meet the torus in rings at all.
    // Require each component of the cross product to vanish as stored,
    // including the subtraction residual of the two centres.
    if (delta - axis * d).length() > EXACT_SECTION_ANGULAR_EPS * d.abs()
        || ![
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ]
        .into_iter()
        .all(|e| axes_coplanarity(origin, axis, sphere.center(), e) == Some(true))
    {
        return Ok(None);
    }

    let big_r = torus.major_radius();
    let r = torus.minor_radius();
    let s = sphere.radius();
    let Some((near, far, chord)) = meridian_gaps(torus, sphere) else {
        return Ok(None);
    };
    if near < 0.0 || far < 0.0 {
        return Ok(Some(Vec::new()));
    }
    // The meridian circles are L apart. The chord midpoint measured
    // from the tube centre has signed offset (s² − r² − L²)/(2L).
    // At inner contact this is −r, the opposite of the outer contact.
    // Factoring the chord height keeps distinct roots even when taking
    // acos of the rounded cosine would collapse them.
    let length = big_r.hypot(d);
    let (ux, uz) = (big_r / length, -d / length);
    let offset = 0.5 * (chord / length);
    let height = 0.5 * (near.sqrt() / length) * far.sqrt();
    let mid = (offset.fma(ux, big_r), offset * uz);
    let mut circles = Vec::new();
    let count = if near > 0.0 && far > 0.0 { 2 } else { 1 };
    for h in [height, -height].into_iter().take(count) {
        let radius = h.fma(-uz, mid.0);
        let z = h.fma(ux, mid.1);
        if radius <= 0.0 || !radius.is_finite() || !z.is_finite() {
            return Ok(None);
        }
        let center = Point3::new(
            axis.x().fma(z, origin.x()),
            axis.y().fma(z, origin.y()),
            axis.z().fma(z, origin.z()),
        );
        // Re-read the stored centre. A distant placement can round away
        // the offset, even when the local meridian solve is well resolved.
        let realized = center - origin;
        let axial = realized.dot(axis);
        let drift = (realized - axis * axial).length();
        let error = (radius - big_r).hypot(axial) - r;
        let sphere_error = radius.hypot(axial - d) - s;
        let limit = (64.0 * f64::EPSILON * length.max(r).max(s)).min(Tolerance::new().linear);
        if !drift.is_finite() || drift + error.abs().max(sphere_error.abs()) > limit {
            return Ok(None);
        }
        if let Some(ExactIntersectionCurve::Circle(first)) = circles.first()
            && first.center() == center
            && first.radius().to_bits() == radius.to_bits()
        {
            return Ok(None);
        }
        circles.push(ExactIntersectionCurve::Circle(Circle3D::new(
            center, axis, radius,
        )?));
    }
    Ok(Some(circles))
}

/// Exact signs for the meridian intersection. With L² = R² + |delta|²,
/// the first two numbers are (s+r)² − L² and L² − (s−r)². The third
/// is the signed chord numerator s² − r² − L². Keep the low parts of
/// the coordinates before squaring, even at a translated contact.
fn meridian_gaps(torus: &ToroidalSurface, sphere: &SphericalSurface) -> Option<(f64, f64, f64)> {
    let (major, r, s) = (torus.major_radius(), torus.minor_radius(), sphere.radius());
    let mut chord = AxisExpansion::default();
    chord.add_product(s, s)?;
    chord.add_product(-r, r)?;
    chord.add_product(-major, major)?;
    for (x, y) in sphere.center().0.into_iter().zip(torus.center().0) {
        let hi = x - y;
        let b = x - hi;
        let lo = (x - (hi + b)) + (b - y);
        if !hi.is_finite() || !lo.is_finite() {
            return None;
        }
        chord.add_product(-hi, hi)?;
        chord.add_product(-2.0 * hi, lo)?;
        chord.add_product(-lo, lo)?;
    }
    let numerator = chord.0.iter().sum();
    chord.add_product(2.0 * r, r)?;
    chord.add_product(2.0 * r, s)?;
    let near = chord.0.iter().sum();
    chord.add_product(-4.0 * r, s)?;
    let far = -chord.0.iter().sum::<f64>();
    Some((near, far, numerator))
}

/// Shared coaxiality test for the exact ring routes: the axes must be
/// parallel and `point_b` must lie on the axis line through `point_a` (the
/// surfaces may still be offset ALONG the shared axis). Returns the common
/// unit axis when coaxial.
fn coaxial_axis(axis_a: Vec3, point_a: Point3, axis_b: Vec3, point_b: Point3) -> Option<Vec3> {
    if axis_a.dot(axis_b).abs() < 1.0 - 1e-10 {
        return None;
    }
    let delta = point_b - point_a;
    let along = delta.dot(axis_a);
    if (delta - axis_a * along).length() > 1e-8 {
        return None;
    }
    Some(axis_a)
}

/// Exact coaxial torus–torus intersection: the shared ring(s).
///
/// Two tori sharing an axis meet where their meridian circles cross. In the
/// (ρ, z) meridian half-plane — ρ the radial distance from the shared axis,
/// z the axial coordinate measured from the first torus's centre — each
/// torus is the circle `(ρ − Rᵢ)² + (z − zᵢ)² = rᵢ²`, and the two circles
/// cross in zero, one (tangent), or two points. Each crossing with ρ > 0 is
/// a ring around the axis, an exact [`Circle3D`]. A crossing with ρ ≈ 0 is a
/// pole contact (a point, not a curve) and one with ρ < 0 lies off the
/// physical tube; both are dropped.
///
/// Returns `None` (defer to the marcher) for non-coaxial tori and for the
/// coincident-torus overlap.
///
/// # Errors
///
/// Returns [`MathError`] if a shared `Circle3D` cannot be constructed.
pub fn exact_torus_torus(
    t1: &ToroidalSurface,
    t2: &ToroidalSurface,
) -> Result<Option<Vec<ExactIntersectionCurve>>, MathError> {
    let Some(axis) = coaxial_axis(t1.z_axis(), t1.center(), t2.z_axis(), t2.center()) else {
        return Ok(None);
    };
    let d = (t2.center() - t1.center()).dot(axis);
    let (big_r1, r1) = (t1.major_radius(), t1.minor_radius());
    let (big_r2, r2) = (t2.major_radius(), t2.minor_radius());

    // Meridian circles: A centred (R1, 0) with radius r1, B at (R2, d) with
    // radius r2 — a 2D circle-circle crossing.
    let (dx, dz) = (big_r2 - big_r1, d);
    let dd = dx.hypot(dz);
    if dd < 1e-12 {
        // Concentric meridian circles: coincident tori (defer to the
        // same-domain handling) or a contact-free concentric pair.
        return Ok(None);
    }
    if dd > r1 + r2 + 1e-12 || dd < (r1 - r2).abs() - 1e-12 {
        return Ok(Some(vec![])); // separate or contained tubes — no contact
    }
    // Distance from A's centre to the radical chord, along A→B.
    let a = (dd.fma(dd, r1.fma(r1, -(r2 * r2)))) / (2.0 * dd);
    let h_sq = r1.fma(r1, -(a * a));
    let h = h_sq.max(0.0).sqrt();
    let (ux, uz) = (dx / dd, dz / dd);
    let (mx, mz) = (a.fma(ux, big_r1), a * uz);
    let mut circles = Vec::new();
    let c0 = t1.center();
    let mut emit = |rho: f64, z: f64| -> Result<(), MathError> {
        if rho > 1e-9 {
            circles.push(ExactIntersectionCurve::Circle(Circle3D::new(
                Point3::new(
                    axis.x().fma(z, c0.x()),
                    axis.y().fma(z, c0.y()),
                    axis.z().fma(z, c0.z()),
                ),
                axis,
                rho,
            )?));
        }
        Ok(())
    };
    if h < 1e-10 {
        emit(mx, mz)?; // tangent tubes — one shared ring
    } else {
        emit(h.fma(-uz, mx), h.fma(ux, mz))?;
        emit(h.fma(uz, mx), h.fma(-ux, mz))?;
    }
    Ok(Some(circles))
}

/// Exact coaxial torus–cone intersection: the shared ring(s).
///
/// With the cone's apex as the origin of the axial coordinate `t` along the
/// shared axis, the cone's meridian line is `ρ = m·t` with
/// `m = cot(half_angle)`, and the torus's meridian circle is
/// `(ρ − R)² + (t − t₀)² = r²` with `t₀` the torus centre's axial offset.
/// Substituting the line into the circle gives one quadratic in `t`; each
/// root with `m·t > 0` (a real ring on the cone's own nappe) is an exact
/// [`Circle3D`].
///
/// Returns `None` (defer to the marcher) for non-coaxial axes or a
/// near-flat / near-axial cone.
///
/// # Errors
///
/// Returns [`MathError`] if a shared `Circle3D` cannot be constructed.
pub fn exact_torus_cone(
    torus: &ToroidalSurface,
    cone: &ConicalSurface,
) -> Result<Option<Vec<ExactIntersectionCurve>>, MathError> {
    let Some(axis) = coaxial_axis(cone.axis(), cone.apex(), torus.z_axis(), torus.center()) else {
        return Ok(None);
    };
    let s = cone.half_angle().sin();
    if s.abs() < 1e-12 {
        return Ok(None); // near-flat cone
    }
    let m = cone.half_angle().cos() / s;
    if m.abs() < 1e-12 {
        return Ok(None); // near-axial cone: radius ~constant
    }
    let t0 = (torus.center() - cone.apex()).dot(axis);
    let big_r = torus.major_radius();
    let r = torus.minor_radius();

    // (m·t − R)² + (t − t₀)² = r²  →  (m²+1)·t² − 2(mR + t₀)·t + (R² + t₀² − r²) = 0
    let qa = m.fma(m, 1.0);
    let qb = -2.0 * m.fma(big_r, t0);
    let qc = big_r.fma(big_r, t0.fma(t0, -(r * r)));
    let disc = qb.fma(qb, -4.0 * qa * qc);
    if disc < -1e-12 {
        return Ok(Some(vec![])); // the cone misses the tube entirely
    }
    let apex = cone.apex();
    let mut circles = Vec::new();
    let mut emit = |t: f64| -> Result<(), MathError> {
        let rho = m * t;
        if rho > 1e-9 {
            circles.push(ExactIntersectionCurve::Circle(Circle3D::new(
                Point3::new(
                    axis.x().fma(t, apex.x()),
                    axis.y().fma(t, apex.y()),
                    axis.z().fma(t, apex.z()),
                ),
                axis,
                rho,
            )?));
        }
        Ok(())
    };
    if disc <= 0.0 {
        emit(-qb / (2.0 * qa))?; // tangent cone — one shared ring
    } else {
        let root = disc.sqrt();
        emit((-qb + root) / (2.0 * qa))?;
        emit((-qb - root) / (2.0 * qa))?;
    }
    Ok(Some(circles))
}

/// Exact cone–sphere intersection for a sphere centred on the cone's axis:
/// the shared ring(s).
///
/// With the cone's apex as the origin of the axial coordinate `t`, the cone
/// is `ρ = m·t` (`m = cot(half_angle)`) and the sphere is
/// `ρ² + (t − tₛ)² = rₛ²` with `tₛ` the sphere centre's axial offset.
/// Substituting gives one quadratic in `t`; each root with `m·t > 0` is an
/// exact [`Circle3D`] ring.
///
/// Returns `None` (defer to the marcher) when the sphere centre lies off the
/// cone's axis or the cone is near-flat / near-axial.
///
/// # Errors
///
/// Returns [`MathError`] if a shared `Circle3D` cannot be constructed.
pub fn exact_cone_sphere(
    cone: &ConicalSurface,
    sphere: &SphericalSurface,
) -> Result<Option<Vec<ExactIntersectionCurve>>, MathError> {
    let axis = cone.axis();
    // A sphere has no axis of its own: coaxial means its centre lies on the
    // cone's axis line.
    let delta = sphere.center() - cone.apex();
    let along = delta.dot(axis);
    if (delta - axis * along).length() > 1e-8 {
        return Ok(None);
    }
    let s = cone.half_angle().sin();
    if s.abs() < 1e-12 {
        return Ok(None); // near-flat cone
    }
    let m = cone.half_angle().cos() / s;
    if m.abs() < 1e-12 {
        return Ok(None); // near-axial cone
    }
    let ts = along;
    let r_s = sphere.radius();

    // m²t² + (t − tₛ)² = rₛ²  →  (m²+1)·t² − 2·tₛ·t + (tₛ² − rₛ²) = 0
    let qa = m.fma(m, 1.0);
    let qb = -2.0 * ts;
    let qc = ts.fma(ts, -(r_s * r_s));
    let disc = qb.fma(qb, -4.0 * qa * qc);
    if disc < -1e-12 {
        return Ok(Some(vec![])); // the sphere misses the cone entirely
    }
    let apex = cone.apex();
    let mut circles = Vec::new();
    let mut emit = |t: f64| -> Result<(), MathError> {
        let rho = m * t;
        if rho > 1e-9 {
            circles.push(ExactIntersectionCurve::Circle(Circle3D::new(
                Point3::new(
                    axis.x().fma(t, apex.x()),
                    axis.y().fma(t, apex.y()),
                    axis.z().fma(t, apex.z()),
                ),
                axis,
                rho,
            )?));
        }
        Ok(())
    };
    if disc <= 0.0 {
        emit(-qb / (2.0 * qa))?; // tangent — one shared ring
    } else {
        let root = disc.sqrt();
        emit((-qb + root) / (2.0 * qa))?;
        emit((-qb - root) / (2.0 * qa))?;
    }
    Ok(Some(circles))
}

/// Algebraic axis-centred torus-sphere intersection (NURBS form for the
/// general bounded path). Delegates to [`exact_torus_sphere`]; phase FF
/// prefers the exact circle form directly.
fn algebraic_torus_sphere(
    torus: &ToroidalSurface,
    sphere: &SphericalSurface,
) -> Result<Option<Vec<IntersectionCurve>>, MathError> {
    let Some(exacts) = exact_torus_sphere(torus, sphere)? else {
        return Ok(None);
    };
    let mut curves = Vec::new();
    for exact in exacts {
        let ExactIntersectionCurve::Circle(circle) = exact else {
            continue;
        };
        let n_samples = 33;
        let mut points = Vec::with_capacity(n_samples);
        let mut positions = Vec::with_capacity(n_samples);
        #[allow(clippy::cast_precision_loss)]
        for i in 0..n_samples {
            let theta = TAU * i as f64 / (n_samples - 1) as f64;
            let pt = crate::traits::ParametricCurve::evaluate(&circle, theta);
            positions.push(pt);
            points.push(IntersectionPoint {
                point: pt,
                param1: (0.0, 0.0),
                param2: (0.0, 0.0),
            });
        }
        let degree = 3.min(positions.len() - 1);
        let curve = interpolate(&positions, degree)?;
        curves.push(IntersectionCurve { curve, points });
    }
    Ok(Some(curves))
}

/// Sample exact ring circles into interpolated NURBS `IntersectionCurve`s
/// for the general bounded path; phase FF prefers the exact circle form
/// directly.
fn exact_rings_to_marched(
    exacts: &[ExactIntersectionCurve],
) -> Result<Vec<IntersectionCurve>, MathError> {
    let mut curves = Vec::new();
    for exact in exacts {
        let ExactIntersectionCurve::Circle(circle) = exact else {
            continue;
        };
        let n_samples = 33;
        let mut points = Vec::with_capacity(n_samples);
        let mut positions = Vec::with_capacity(n_samples);
        #[allow(clippy::cast_precision_loss)]
        for i in 0..n_samples {
            let theta = TAU * i as f64 / (n_samples - 1) as f64;
            let pt = crate::traits::ParametricCurve::evaluate(circle, theta);
            positions.push(pt);
            points.push(IntersectionPoint {
                point: pt,
                param1: (0.0, 0.0),
                param2: (0.0, 0.0),
            });
        }
        let degree = 3.min(positions.len() - 1);
        let curve = interpolate(&positions, degree)?;
        curves.push(IntersectionCurve { curve, points });
    }
    Ok(curves)
}

/// Algebraic coaxial torus-torus intersection (NURBS form for the general
/// bounded path). Delegates to [`exact_torus_torus`].
fn algebraic_torus_torus(
    t1: &ToroidalSurface,
    t2: &ToroidalSurface,
) -> Result<Option<Vec<IntersectionCurve>>, MathError> {
    let Some(exacts) = exact_torus_torus(t1, t2)? else {
        return Ok(None);
    };
    Ok(Some(exact_rings_to_marched(&exacts)?))
}

/// Algebraic coaxial torus-cone intersection (NURBS form for the general
/// bounded path). Delegates to [`exact_torus_cone`].
fn algebraic_torus_cone(
    torus: &ToroidalSurface,
    cone: &ConicalSurface,
) -> Result<Option<Vec<IntersectionCurve>>, MathError> {
    let Some(exacts) = exact_torus_cone(torus, cone)? else {
        return Ok(None);
    };
    Ok(Some(exact_rings_to_marched(&exacts)?))
}

/// A bounded cone starting at its apex can touch the sphere at that
/// single point. Marching through the singularity can fit a tiny closed
/// curve there, spuriously splitting a hemisphere. Otherwise retain the
/// axis-centred rings or defer to the marcher.
fn algebraic_cone_sphere(
    cone: &ConicalSurface,
    sphere: &SphericalSurface,
    band: Option<(f64, f64)>,
) -> Result<Option<Vec<IntersectionCurve>>, MathError> {
    if let Some((0.0, hi)) = band
        && hi.is_finite()
        && hi > 0.0
        && let Some(power) = sphere_power_at(
            cone.apex(),
            sphere.center(),
            Vec3::new(0.0, 0.0, 0.0),
            sphere.radius(),
        )
    {
        // With d = apex - centre and unit ruling g, sphere power along
        // a ruling is power(apex) + 2v d·g + v². Bound d·g over all
        // longitudes, reserving rounding in the unit frame, projection
        // and trig. The opposite nappe need not be clear.
        let d = cone.apex() - sphere.center();
        let (sin, cos) = cone.half_angle().sin_cos();
        let axial = d.dot(cone.axis()) * sin;
        let spread = d.cross(cone.axis()).length() * cos + EXACT_SECTION_ANGULAR_EPS * d.length();
        let lower = axial - spread;
        if lower > 0.0 {
            if power >= 0.0 {
                return Ok(Some(Vec::new()));
            }
            // A real crossing wholly inside the corrector's stopping
            // distance from the apex cannot be certified as a point.
            if -power <= 2.0 * lower * CORRECTOR_STOP {
                // Every ruling starts inside and moves outwards. Even
                // the fastest one can still be inside at the trim end.
                // Round the power gain up and reserve for the rounded
                // magnitude of the expansion at the apex.
                let upper = (axial + spread).next_up();
                let gain = (hi * (2.0 * upper + hi).next_up()).next_up();
                if gain < (-power * (1.0 - EXACT_SECTION_ANGULAR_EPS)).next_down() {
                    return Ok(Some(Vec::new()));
                }
                return Err(MathError::ConvergenceFailure { iterations: 0 });
            }
        } else if power == 0.0 && axial + spread >= 0.0 {
            // The second root -2 d·g can meet the singular apex. A
            // march there cannot distinguish a point from a crossing.
            // If all rulings enter the ball, the other root stays away
            // from the apex and the ordinary section path still applies.
            return Err(MathError::ConvergenceFailure { iterations: 0 });
        }
    }
    let Some(exacts) = exact_cone_sphere(cone, sphere)? else {
        return Ok(None);
    };
    Ok(Some(exact_rings_to_marched(&exacts)?))
}

/// Algebraic coaxial torus-cylinder intersection (NURBS form for the
/// general bounded path). Delegates to [`exact_torus_cylinder`] and samples
/// each exact circle into an interpolated NURBS `IntersectionCurve`,
/// mirroring the sphere-cylinder algebraic path. phase FF prefers the exact
/// circle form directly.
fn algebraic_torus_cylinder(
    torus: &ToroidalSurface,
    cyl: &CylindricalSurface,
) -> Result<Option<Vec<IntersectionCurve>>, MathError> {
    let Some(exacts) = exact_torus_cylinder(torus, cyl)? else {
        return Ok(None);
    };
    let mut curves = Vec::new();
    for exact in exacts {
        let ExactIntersectionCurve::Circle(circle) = exact else {
            continue;
        };
        let n_samples = 33;
        let mut points = Vec::with_capacity(n_samples);
        let mut positions = Vec::with_capacity(n_samples);
        #[allow(clippy::cast_precision_loss)]
        for i in 0..n_samples {
            let theta = TAU * i as f64 / (n_samples - 1) as f64;
            let pt = crate::traits::ParametricCurve::evaluate(&circle, theta);
            positions.push(pt);
            points.push(IntersectionPoint {
                point: pt,
                param1: (0.0, 0.0),
                param2: (0.0, 0.0),
            });
        }
        let degree = 3.min(positions.len() - 1);
        let curve = interpolate(&positions, degree)?;
        curves.push(IntersectionCurve { curve, points });
    }
    Ok(Some(curves))
}

/// Exact equal-radius perpendicular cylinder-cylinder intersection: the two
/// Steinmetz ellipses.
///
/// Two cylinders of equal radius `r` whose axes are perpendicular and cross
/// at a point `p0` degenerate the usual quartic seam into two planar
/// ellipses. In the frame where axis 1 is `z` and axis 2 is `x` (both
/// through `p0`, radius `r`) the surfaces are `x² + y² = r²` and
/// `y² + z² = r²`; subtracting leaves `x² = z²`, i.e. the two bisector
/// planes `z = ±x`. Each plane cuts cylinder 1 at 45°, giving an ellipse
/// with semi-minor `r` (across the common perpendicular `a₁×a₂`) and
/// semi-major `r/cos45° = r√2` (the diagonal), centred where the cylinder's
/// axis meets the plane — the crossing point `p0` itself:
///
/// - `E₁`: plane normal `(a₂ − a₁)/√2`, major direction `(a₁ + a₂)/√2`
/// - `E₂`: plane normal `(a₁ + a₂)/√2`, major direction `(a₁ − a₂)/√2`
///
/// The minor direction of both is the common perpendicular `a₁ × a₂`. The
/// two ellipses touch at the antipodal pinch points `p0 ± r·(a₁ × a₂)` —
/// the figure-eight seam — so each ellipse alone is closed but NOT simple.
/// Phase FF splits both carriers at the pinch points before weaving them.
///
/// Returns `Some(vec![E₁, E₂])` for the gated case and `None` for every
/// other configuration (parallel or oblique axes, unequal radii, skew axes
/// whose lines do not cross), which defers to the sampled quadratic path in
/// `algebraic_cylinder_cylinder`. Phase FF calls this directly and mints exact
/// `EdgeCurve::Ellipse` section edges, as it already does for the
/// plane-analytic ellipse arm.
///
/// # Errors
///
/// Returns [`MathError`] if an `Ellipse3D` cannot be constructed.
#[allow(clippy::too_many_lines)]
pub fn exact_cylinder_cylinder(
    c1: &CylindricalSurface,
    c2: &CylindricalSurface,
) -> Result<Option<Vec<ExactIntersectionCurve>>, MathError> {
    let a1 = c1.axis();
    let a2 = c2.axis();
    let cross = a1.cross(a2);
    let cross_len = cross.length();

    // Parallel axes are coaxial/overlap territory — never this arm.
    if cross_len < 1e-9 {
        return Ok(None);
    }
    // Perpendicular gate: |a1·a2| is first-order in the angular error near
    // 90°, so this demands genuine orthogonality.
    if a1.dot(a2).abs() > 1e-9 {
        return Ok(None);
    }

    let r1 = c1.radius();
    let r2 = c2.radius();
    // Equal-radius gate (relative — the seam is two ellipses only for equal
    // radii; anything else is a genuine quartic pair).
    if (r1 - r2).abs() > 1e-9 * r1.max(r2) {
        return Ok(None);
    }

    // The axis LINES must actually cross: for skew perpendicular cylinders the
    // subtracted equations keep a linear `y` term and the seam is non-planar.
    let delta = c1.origin() - c2.origin();
    let delta_vec = Vec3::new(delta.x(), delta.y(), delta.z());
    if delta_vec.dot(cross).abs() / cross_len > 1e-9 * r1 {
        return Ok(None);
    }

    // Crossing point: closest point on axis 1 to axis 2 (zero-distance
    // limit). With b = a1·a2 ≈ 0 the denominator is safely away from zero.
    let b = a1.dot(a2);
    let sc = (b * delta_vec.dot(a2) - delta_vec.dot(a1)) / (1.0 - b * b);
    let p0 = c1.origin() + a1 * sc;

    let [e1, e2] = perpendicular_ellipses(p0, a1, a2, r1)?;
    Ok(Some(vec![
        ExactIntersectionCurve::Ellipse(e1),
        ExactIntersectionCurve::Ellipse(e2),
    ]))
}

fn perpendicular_ellipses(
    p0: Point3,
    a1: Vec3,
    a2: Vec3,
    r1: f64,
) -> Result<[Ellipse3D; 2], MathError> {
    // Both ellipses: centre p0, semi-minor r along the common perpendicular,
    // semi-major r√2 along the in-plane diagonal.
    let semi_major = r1 * SQRT_2;
    let n1 = (a2 - a1) * FRAC_1_SQRT_2;
    let u1 = (a1 + a2) * FRAC_1_SQRT_2;
    let n2 = (a1 + a2) * FRAC_1_SQRT_2;
    let u2 = (a1 - a2) * FRAC_1_SQRT_2;

    let e1 = Ellipse3D::with_axes(p0, n1, semi_major, r1, u1, n1.cross(u1))?;
    let e2 = Ellipse3D::with_axes(p0, n2, semi_major, r1, u2, n2.cross(u2))?;
    Ok([e1, e2])
}

mod perpendicular_cylinders {
    //! Closed-form sections of cylinders whose axes meet at a right angle.

    use super::{
        AxisExpansion, EXACT_SECTION_IDENTITY_EPS, coplanar_delta, perpendicular_ellipses,
    };
    use crate::MathError;
    use crate::curves::Ellipse3D;
    use crate::surfaces::CylindricalSurface;
    use crate::traits::ParametricCurve;
    use crate::vec::{Point3, Vec3};
    use std::f64::consts::{FRAC_PI_2, TAU};

    /// One closed carrier of a perpendicular cylinder intersection.
    ///
    /// The full period is independent of the optional upper trim. Parameters are
    /// angles in radians, increasing in the direction of the tangent. Reversing
    /// a use traverses the same interval backwards, without changing carriers.
    #[derive(Debug, Clone)]
    pub struct PerpendicularCylinderSection {
        carrier: Carrier,
        upper: Option<(f64, f64)>,
    }

    #[derive(Debug, Clone)]
    enum Carrier {
        Ellipse(Ellipse3D),
        Quartic {
            center: Point3,
            // Right-handed radial frame of the smaller cylinder, scaled by r.
            u: Vec3,
            v: Vec3,
            // Signed smaller-cylinder axis, independent of the radial frame.
            side: Vec3,
            radius: f64,
            gap: f64,
        },
    }

    impl PerpendicularCylinderSection {
        /// Portion on or above the plane through the crossing normal to the
        /// **second** cylinder's positive axis. This does not infer which end
        /// of a finite cylinder is exposed. A seam-crossing interval is given
        /// unwrapped (its start can be negative). No other clipping is applied.
        #[must_use]
        pub const fn upper_domain(&self) -> Option<(f64, f64)> {
            self.upper
        }

        /// The exact conic for an equal-radius pair, in the section's parameterization.
        #[must_use]
        pub const fn ellipse(&self) -> Option<&Ellipse3D> {
            match &self.carrier {
                Carrier::Ellipse(e) => Some(e),
                Carrier::Quartic { .. } => None,
            }
        }
    }

    impl ParametricCurve for PerpendicularCylinderSection {
        fn domain(&self) -> (f64, f64) {
            (0.0, TAU)
        }

        fn evaluate(&self, t: f64) -> Point3 {
            match &self.carrier {
                Carrier::Ellipse(e) => e.evaluate(t),
                Carrier::Quartic {
                    center,
                    u,
                    v,
                    side,
                    radius,
                    gap,
                } => {
                    let (s, c) = t.sin_cos();
                    *center + *u * c + *v * s + *side * gap.hypot(radius * c)
                }
            }
        }

        fn tangent(&self, t: f64) -> Vec3 {
            match &self.carrier {
                Carrier::Ellipse(e) => e.tangent(t),
                Carrier::Quartic {
                    u,
                    v,
                    side,
                    radius,
                    gap,
                    ..
                } => {
                    let (s, c) = t.sin_cos();
                    let x = radius * c;
                    let dh = -radius * s * (x / gap.hypot(x));
                    *v * c - *u * s + *side * dh
                }
            }
        }

        fn derivative_pair(&self, t: f64) -> Option<(Vec3, Vec3)> {
            match &self.carrier {
                Carrier::Ellipse(e) => e.derivative_pair(t),
                Carrier::Quartic {
                    u,
                    v,
                    side,
                    radius,
                    gap,
                    ..
                } => {
                    let (s, c) = t.sin_cos();
                    let x = radius * c;
                    let h = gap.hypot(x);
                    // h = hypot(gap, x), h'' = (x/h)x'' + (gap/h)^2 x'^2/h.
                    let transverse = radius * s * (gap / h);
                    let ddh = transverse * (transverse / h) - x * (x / h);
                    let dh = -radius * s * (x / h);
                    Some((*v * c - *u * s + *side * dh, *side * ddh - *u * c - *v * s))
                }
            }
        }
    }

    // Give each unoriented line one direction before ordering the pair by
    // its minor. Keep the caller's signed axes for the carriers and trims.
    fn line_direction(axis: Vec3) -> Vec3 {
        if axis.0.iter().find(|&&x| x != 0.0).is_some_and(|&x| x < 0.0) {
            -axis
        } else {
            axis
        }
    }

    // Round down to a normal power of two for an exact change of units.
    fn binary_unit(magnitude: f64) -> f64 {
        f64::from_bits(magnitude.max(f64::MIN_POSITIVE).to_bits() & 0x7ff0_0000_0000_0000)
    }

    // Solve in a coordinate plane where the axes have a well-conditioned
    // minor. At least one has magnitude >= 1/sqrt(3) for orthonormal axes.
    // Round both products alike (no fused cross product) so swapping the
    // axes negates the minor exactly. Choose the same positive orientation
    // for the entire computation, including all expansion range checks.
    fn crossing(o: Point3, a: Vec3, p: Point3, b: Vec3, limit: f64) -> Option<Point3> {
        if !o.0.iter().chain(&p.0).all(|x| x.is_finite()) {
            return None;
        }
        let (a, b) = (line_direction(a), line_direction(b));
        let mut dot = AxisExpansion::default();
        for i in 0..3 {
            dot.add_product(a.0[i], b.0[i])?;
        }
        if !dot.0.is_empty() {
            return None;
        }
        if o == p {
            return Some(o);
        }

        let (i, j, det) = [(0, 1), (1, 2), (2, 0)].into_iter().find_map(|(i, j)| {
            let det = a.0[i] * b.0[j] - a.0[j] * b.0[i];
            (det.abs() >= 0.5).then_some((i, j, det))
        })?;
        let (o, a, p, b) = if det > 0.0 {
            (o, a, p, b)
        } else {
            (p, b, o, a)
        };
        let mut denominator = AxisExpansion::default();
        denominator.add_product(a.0[i], b.0[j])?;
        denominator.add_product(-a.0[j], b.0[i])?;

        // Try the stored units first. A distant origin can cancel completely,
        // and scaling it down can lose a product at the other end of the range.
        let solve = |unit: f64| {
            // Keep the two stored origins separate even when p - o rounds.
            let delta = std::array::from_fn(|k| [p.0[k] / unit, -o.0[k] / unit]);
            if !coplanar_delta(delta, a, b)? {
                return None;
            }

            // C = o + a * (delta_i b_j - delta_j b_i) / D. Accumulate
            // C_k D before dividing so distant origins cancel exactly.
            let mut center = o;
            for k in 0..3 {
                if a.0[k] == 0.0 {
                    continue;
                }
                if b.0[k] == 0.0 {
                    center.0[k] = p.0[k];
                    continue;
                }
                let mut numerator = AxisExpansion::default();
                for &term in &denominator.0 {
                    numerator.add_product(term, o.0[k] / unit)?;
                }
                for (row, factor) in [(i, b.0[j]), (j, -b.0[i])] {
                    for d in delta[row] {
                        if d != 0.0 {
                            numerator.add_triple(a.0[k], factor, d)?;
                        }
                    }
                }
                center.0[k] = coordinate(numerator, &denominator, limit / unit)? * unit;
            }
            Some(center)
        };
        if let Some(center) = solve(1.0) {
            return Some(center);
        }
        let coords = o.0.into_iter().chain(p.0).map(f64::abs);
        let largest = coords.clone().fold(0.0, f64::max);
        if largest < 1.0 {
            return solve(binary_unit(largest));
        }

        // With |D| >= 1/2 the crossing is bounded by 9 times the largest
        // component. Only extreme origins can need overflow headroom. Try
        // one bit at a time there: even one extra bit can lose a low product.
        // Stop before rounding any input (even a subnormal skew offset) or
        // moving the inclusive limit into the subnormal range.
        for shift in 1..=f64::MAX_EXP - 995 {
            let unit = 2.0_f64.powi(shift);
            if largest / unit < 2.0_f64.powi(995)
                || limit / unit < f64::MIN_POSITIVE
                || coords
                    .clone()
                    .any(|x| ((x / unit) * unit).to_bits() != x.to_bits())
            {
                break;
            }
            if let Some(center) = solve(unit) {
                return Some(center);
            }
        }
        None
    }

    // Correct the rounded quotient with its exact residual. If the result
    // lands on the inclusive scale limit, compare N against ±limit D before
    // rounding: a crossing just outside can round onto the boundary.
    fn coordinate(
        mut numerator: AxisExpansion,
        denominator: &AxisExpansion,
        limit: f64,
    ) -> Option<f64> {
        // After cancellation the numerator can be tiny even for enormous
        // origins. Scale it up independently before multiplying the quotient
        // by the low terms of D. Every expansion component scales exactly.
        let Some(leading) = numerator.0.last() else {
            return Some(0.0);
        };
        let unit = binary_unit(leading.abs().min(1.0));
        for term in &mut numerator.0 {
            *term /= unit;
        }
        let d = denominator.0.iter().sum::<f64>();
        let q = numerator.0.iter().sum::<f64>() / d;
        for &term in &denominator.0 {
            numerator.add_product(-q, term)?;
        }
        let value = q + numerator.0.iter().sum::<f64>() / d;
        if value.abs().to_bits() == (limit / unit).to_bits() {
            for &term in &denominator.0 {
                numerator.add_product(q - value, term)?;
            }
            if numerator
                .0
                .last()
                .is_some_and(|e| e.is_sign_positive() == value.is_sign_positive())
            {
                return None;
            }
        }
        Some(value * unit)
    }

    /// Returns both exact sections of two infinite cylinders with perpendicular,
    /// intersecting axes.
    ///
    /// Returns `None` unless the stored directions are exactly orthogonal
    /// and the axis lines exactly coplanar. Also declines unresolved scales,
    /// including when the larger radius or crossing coordinates exceed the
    /// smaller radius by a factor greater than 2²⁶.
    ///
    /// For unequal radii let `r < R`, `a` be the small axis and `b` the large
    /// axis. In the frame `(b, a × b, a)` at the crossing, the equations are
    /// `x² + y² = r²` and `y² + z² = R²`. Set `(x,y) = r (cos t, sin t)`.
    /// The returned sections have `z = ±sqrt((R-r)(R+r) + x²)`, positive first.
    /// If the branch is smaller, only the first loop is upper. If larger, both
    /// loops contribute the half with `cos t >= 0`.
    ///
    /// Exactly equal radii give the two smooth ellipses in the planes
    /// `branch_height = ±run_height`, positive slope first. Each upper arc
    /// connects the two shared pinch points.
    ///
    /// # Errors
    ///
    /// Returns [`MathError`] if construction of the equal-radius ellipses fails.
    pub fn exact_perpendicular_cylinder_sections(
        run: &CylindricalSurface,
        branch: &CylindricalSurface,
    ) -> Result<Option<[PerpendicularCylinderSection; 2]>, MathError> {
        let (a, b) = (run.axis(), branch.axis());
        let (r, big) = (
            run.radius().min(branch.radius()),
            run.radius().max(branch.radius()),
        );
        if !run.radius().is_finite()
            || !branch.radius().is_finite()
            || r < f64::MIN_POSITIVE
            || big > f64::MAX / 4.0
            || ![a, b]
                .iter()
                .all(|axis| (axis.length() - 1.0).abs() <= EXACT_SECTION_IDENTITY_EPS)
        {
            return Ok(None);
        }

        // Leave headroom for the three frame offsets, even for a shared
        // origin (which needs no expansion products to establish).
        let limit = (r / f64::EPSILON.sqrt()).min(f64::MAX / 4.0);
        let Some(center) = crossing(run.origin(), a, branch.origin(), b, limit) else {
            return Ok(None);
        };
        // Both the world translation and the offset along the smaller
        // axis can erase the loop. Reserve half the significand for its
        // radial motion: one ulp at either scale must be <= sqrt(eps) r.
        let scale = center.0.iter().fold(big, |s, x| s.max(x.abs()));
        if scale > limit {
            return Ok(None);
        }

        let front = (-FRAC_PI_2, FRAC_PI_2);
        if r.to_bits() == big.to_bits() {
            let [first, second] = perpendicular_ellipses(center, a, b, r)?;
            return Ok(Some([
                PerpendicularCylinderSection {
                    carrier: Carrier::Ellipse(first),
                    upper: Some(front),
                },
                PerpendicularCylinderSection {
                    carrier: Carrier::Ellipse(second),
                    upper: Some((FRAC_PI_2, 3.0 * FRAC_PI_2)),
                },
            ]));
        }

        let branch_smaller = branch.radius() < run.radius();
        let (small, large) = if branch_smaller { (b, a) } else { (a, b) };
        // Factor before scaling: preserve even a one-ulp radius difference at
        // the two closest approaches, without forming either squared radius.
        let gap = big * (((big - r) / big) * (1.0 + r / big)).sqrt();
        // At the closest approach the second derivative contains r² / gap.
        // Leave room for rounding the frame products and three vector
        // additions on both sides: require 16 ulps of clearance at scale.
        if !(r * (r / gap)).is_finite() || gap <= 16.0 * f64::EPSILON * scale {
            return Ok(None);
        }
        let section = |side, upper| PerpendicularCylinderSection {
            carrier: Carrier::Quartic {
                center,
                u: large * r,
                v: small.cross(large) * r,
                side,
                radius: r,
                gap,
            },
            upper,
        };
        let trims = if branch_smaller {
            [Some((0.0, TAU)), None]
        } else {
            [Some(front); 2]
        };
        Ok(Some([section(small, trims[0]), section(-small, trims[1])]))
    }

    #[cfg(test)]
    mod tests;
}

#[cfg(test)]
/// Distance from `point` to a fitted curve: the nearest of 64 probes per
/// knot span, refined by golden-section search over the probes either side.
fn curve_distance(curve: &crate::nurbs::curve::NurbsCurve, point: Point3) -> f64 {
    use crate::traits::ParametricCurve;
    let (t0, t1) = ParametricCurve::domain(curve);
    let spans = curve
        .knots()
        .len()
        .saturating_sub(2 * curve.degree() + 1)
        .max(1);
    let probes = 64 * spans;
    #[allow(clippy::cast_precision_loss)]
    let at = |i: usize| (t1 - t0).mul_add(i as f64 / probes as f64, t0);
    let dist = |t: f64| (ParametricCurve::evaluate(curve, t) - point).length();
    let nearest = (0..=probes)
        .min_by(|&i, &j| dist(at(i)).total_cmp(&dist(at(j))))
        .unwrap_or(0);
    let (mut lo, mut hi) = (at(nearest.saturating_sub(1)), at((nearest + 1).min(probes)));
    let ratio = 0.5 * (5.0_f64.sqrt() - 1.0);
    for _ in 0..80 {
        let left = (hi - lo).mul_add(-ratio, hi);
        let right = (hi - lo).mul_add(ratio, lo);
        if dist(left) < dist(right) {
            hi = right;
        } else {
            lo = left;
        }
    }
    dist(f64::midpoint(lo, hi)).min(dist(at(nearest)))
}

/// Whether `c1` and `c2` lie near an equal-radius crossing: non-parallel
/// axes, radii within `1e-9` relative and axes within `1e-9·r` of meeting,
/// the band the crossing shortcut once took by tolerance. Only selects pairs
/// whose sampled sections are checked against the section itself
/// ([`on_cylinder_section`]); it never decides a crossing.
fn near_equal_radius_crossing(c1: &CylindricalSurface, c2: &CylindricalSurface) -> bool {
    let cross = c1.axis().cross(c2.axis());
    let cross_sq = cross.length_squared();
    let r = c1.radius().max(c2.radius());
    if cross_sq < 1e-12 || (c1.radius() - c2.radius()).abs() > 1e-9 * r {
        return false;
    }
    let delta = c2.origin() - c1.origin();
    let delta = Vec3::new(delta.x(), delta.y(), delta.z());
    delta.dot(cross).abs() / cross_sq.sqrt() <= 1e-9 * r
}

/// Distance from `p` to a point of the section of `c1` and `c2` reached by
/// minimum-norm Gauss-Newton steps on both wall residuals, an upper bound
/// on the distance to the section. `None` when the steps do not settle on
/// both walls (walls tangent or nearly so along the way).
fn distance_to_cylinder_section(
    c1: &CylindricalSurface,
    c2: &CylindricalSurface,
    p: Point3,
) -> Option<f64> {
    let wall = |c: &CylindricalSurface, x: Point3| {
        let q = x - c.origin();
        let radial = q - c.axis() * q.dot(c.axis());
        let len = radial.length();
        (len - c.radius(), radial * (1.0 / len))
    };
    let settled = 1e-12 * c1.radius().max(c2.radius());
    let mut x = p;
    for _ in 0..64 {
        let ((g1, n1), (g2, n2)) = (wall(c1, x), wall(c2, x));
        if g1.abs().max(g2.abs()) <= settled {
            return Some((x - p).length());
        }
        let c = n1.dot(n2);
        let det = c.mul_add(-c, 1.0);
        if det.is_nan() || det <= 1e-24 {
            return None;
        }
        let alpha = c.mul_add(g2, -g1) / det;
        let beta = c.mul_add(g1, -g2) / det;
        x = x + n1 * alpha + n2 * beta;
    }
    None
}

/// An upper bound on the distance from `p` to the section of `c1` and `c2`,
/// for a section read by its wall residuals: minimum-norm Gauss-Newton
/// steps on both residuals, as in [`distance_to_cylinder_section`], settled
/// once the residuals reach the rounding of the points they are measured
/// at, plus how far the settled point may still lie from the section
/// across both walls, `(|g₁| + |g₂|) / sin θ` to first order (`θ` the angle
/// between the walls' normals there): near tangency a residual of `1e-15`
/// is no point of the section. `None` when the steps do not settle or the
/// walls are tangent to rounding.
fn cylinder_section_distance_bound(
    c1: &CylindricalSurface,
    c2: &CylindricalSurface,
    p: Point3,
) -> Option<f64> {
    let wall = |c: &CylindricalSurface, x: Point3| {
        let q = x - c.origin();
        let q = Vec3::new(q.x(), q.y(), q.z());
        let radial = q - c.axis() * q.dot(c.axis());
        let len = radial.length();
        (len - c.radius(), radial * (1.0 / len), q.length())
    };
    let floor = 1e-12 * c1.radius().max(c2.radius());
    let mut x = p;
    for _ in 0..64 {
        let ((g1, n1, l1), (g2, n2, l2)) = (wall(c1, x), wall(c2, x));
        let c = n1.dot(n2);
        let det = c.mul_add(-c, 1.0);
        if det.is_nan() || det <= 1e-24 {
            return None;
        }
        // A residual is rounded at the size of `x − oᵢ`, not of the radius:
        // far along an axis it cannot settle below that.
        let settled = floor.max(8.0 * f64::EPSILON * (l1 + l2));
        if g1.abs().max(g2.abs()) <= settled {
            let across = (g1.abs() + g2.abs()) / det.sqrt();
            return Some((x - p).length() + across);
        }
        let alpha = c.mul_add(g2, -g1) / det;
        let beta = c.mul_add(g1, -g2) / det;
        x = x + n1 * alpha + n2 * beta;
    }
    None
}

/// Whether every point of `curves` (its samples and 8 evaluations per
/// sample along the curve) lies within [`CYL_CYL_FIT_TARGET`] of the actual
/// section of `c1` and `c2`, not merely of both walls: near tangency of the
/// walls a fit can keep under the target from each while rounding the
/// section by far more.
fn on_cylinder_section(
    c1: &CylindricalSurface,
    c2: &CylindricalSurface,
    curves: &[IntersectionCurve],
) -> bool {
    use crate::traits::ParametricCurve;
    curves.iter().all(|c| {
        let (t0, t1) = c.curve.domain();
        let n = 8 * c.points.len().max(16);
        #[allow(clippy::cast_precision_loss)]
        let along = (0..=n).map(|i| {
            ParametricCurve::evaluate(&c.curve, (t1 - t0).mul_add(i as f64 / n as f64, t0))
        });
        c.points.iter().map(|ip| ip.point).chain(along).all(|p| {
            distance_to_cylinder_section(c1, c2, p).is_some_and(|d| d <= CYL_CYL_FIT_TARGET)
        })
    })
}

/// The section of two cylinders read as one curve on the first: the zero set
/// on `c1` of `D = F₁ − F₂`, `Fᵢ` the squared distance from axis `i` less
/// `rᵢ²`. Relative to `c1`'s origin, with `q = p − o₁`, `e = o₂ − o₁` and
/// `e⊥ = e − (e·a₂)a₂`,
///
/// `D(q) = (q·(a₂ − a₁))(q·(a₂ + a₁)) + 2q·e⊥ − |e⊥|² + (r₂ − r₁)(r₂ + r₁)`,
///
/// the difference of the squared axial terms factored and the radii's
/// difference taken first, so nothing cancels where the walls are nearly
/// tangent. There both wall residuals of a point off the section are tiny (a
/// point `8e-6` off the section of radius-5 cylinders at sine `1e-4` misses
/// each wall by under `1e-9`), while the gradient of `D` along `c1` stays
/// transverse to the section, so `|D|` over that gradient measures the
/// distance itself.
///
/// `D` is a quadratic polynomial whose Hessian `2(a₂a₂ᵀ − a₁a₁ᵀ)` has norm
/// `2 sin θ` (`θ` the angle between the axes), so `D` is known exactly about
/// any point to within `|∇D| ρ + sin θ ρ²` over a ball of radius `ρ`; along
/// `c1` the wall's curvature adds at most `|∇D| / r₁` to the Hessian.
///
/// Any point of an axis serves as its origin, and the rounding of `D` grows
/// with the distance from it: `c1`'s is taken at the middle of its band and
/// `c2`'s at the foot of that point on its axis, so where a stored origin
/// lies along its axis (30 000 out, say) widens nothing. Placing them
/// rounds; how far each lands off its axis is found exactly (error-free
/// transformations) and charged to the rounding bound, nothing at all for
/// axes along a coordinate direction.
struct CylinderSectionField {
    o1: Point3,
    a1: Vec3,
    r1: f64,
    d: Vec3,
    m: Vec3,
    e_len: f64,
    e_perp: Vec3,
    e_perp_sq: f64,
    delta: f64,
    sine: f64,
    /// How far the chosen origins lie off `c1`'s and `c2`'s axes.
    offsets: [f64; 2],
}

/// `o + a t`, rounded, and the exact length of what the rounding left out
/// (each coordinate's product and sum errors, by error-free transformation).
fn along_axis(o: Point3, a: Vec3, t: f64) -> (Point3, f64) {
    let shift = |o: f64, a: f64| {
        let p = a * t;
        let product_error = a.mul_add(t, -p);
        let s = o + p;
        let bb = s - o;
        let sum_error = (o - (s - bb)) + (p - bb);
        (s, product_error + sum_error)
    };
    let (x, ex) = shift(o.x(), a.x());
    let (y, ey) = shift(o.y(), a.y());
    let (z, ez) = shift(o.z(), a.z());
    // The errors' own sum and norm round at a relative 2⁻⁵¹; charge it.
    let err = ex.hypot(ey).hypot(ez) * (1.0 + 4.0 * f64::EPSILON);
    (Point3::new(x, y, z), err)
}

/// A point of the section reached from a query point
/// ([`CylinderSectionField::foot`]).
#[derive(Clone, Copy)]
struct SectionFoot {
    /// The section point.
    point: Point3,
    /// Its distance from the query point: an upper bound on the query
    /// point's distance to the section.
    distance: f64,
    /// Radius about `point` within which the section is this one arc. Over
    /// `ρ = |∇D along c1| / (3(2 sin θ + |∇D| / r₁))` the gradient along the
    /// (developable) wall turns by under 27 degrees, so `D` is monotone along
    /// its direction there and its zero set is a single graph through
    /// `point`, alone within `0.89 ρ` along the wall; `0.8 ρ` covers the gap
    /// between chord and geodesic. `ρ` is capped at `r₁`, short of wrapping
    /// the cylinder.
    separation: f64,
}

impl CylinderSectionField {
    /// The field of `c1` and `c2`, its origins placed at `c1`'s axial
    /// coordinate `anchor` (the middle of its band) and that point's foot on
    /// `c2`'s axis.
    fn new(c1: &CylindricalSurface, c2: &CylindricalSurface, anchor: f64) -> Self {
        let (a1, a2) = (c1.axis(), c2.axis());
        let (o1, off1) = along_axis(c1.origin(), a1, anchor);
        let back = o1 - c2.origin();
        let t2 = Vec3::new(back.x(), back.y(), back.z()).dot(a2);
        let (o2, off2) = along_axis(c2.origin(), a2, t2);
        let e = o2 - o1;
        let e = Vec3::new(e.x(), e.y(), e.z());
        let e_perp = e - a2 * e.dot(a2);
        Self {
            offsets: [off1, off2],
            o1,
            a1,
            r1: c1.radius(),
            d: a2 - a1,
            m: a2 + a1,
            e_len: e.length(),
            e_perp,
            e_perp_sq: e_perp.dot(e_perp),
            delta: (c2.radius() - c1.radius()) * (c2.radius() + c1.radius()),
            sine: a1.cross(a2).length(),
        }
    }

    /// `D` at `x`, its gradient, and a bound on the value's rounding: a
    /// running error over the formula's terms, the rounding of its inputs'
    /// differences included, taken eight times over. A conservative
    /// estimate, not a certified interval.
    fn evaluate(&self, x: Point3) -> (f64, Vec3, f64) {
        let q = x - self.o1;
        let q = Vec3::new(q.x(), q.y(), q.z());
        let (qd, qm, qe) = (q.dot(self.d), q.dot(self.m), q.dot(self.e_perp));
        let value = qd.mul_add(qm, 2.0f64.mul_add(qe, -self.e_perp_sq) + self.delta);
        let gradient = self.d * qm + self.m * qd + self.e_perp * 2.0;
        let q_len = q.length();
        let eps = f64::EPSILON;
        let product = 8.0 * eps * q_len * (qm.abs() + qd.abs());
        let offset = 16.0 * eps * self.e_len * 2.0f64.mul_add(q_len, self.e_perp.length());
        let sum = 4.0 * eps * (2.0f64.mul_add(qe.abs(), (qd * qm).abs()) + self.e_perp_sq);
        // The origins' offsets from the axes move `F₁` by at most twice the
        // distance from its axis times the offset (and its square), `F₂` the
        // same with the distance from its own axis.
        let [off1, off2] = self.offsets;
        let shifted = 2.0f64.mul_add(
            off1.mul_add(q_len, off2 * (q_len + self.e_len)),
            off1.mul_add(off1, off2 * off2),
        );
        let bound = 8.0 * (product + offset + sum + shifted + 6.0 * eps * self.delta.abs());
        (value, gradient, bound)
    }

    /// `x` moved radially onto `c1`, with the wall's normal there, or `None`
    /// on its axis.
    fn onto_wall(&self, x: Point3) -> Option<(Point3, Vec3)> {
        let q = x - self.o1;
        let q = Vec3::new(q.x(), q.y(), q.z());
        let along = q.dot(self.a1);
        let radial = q - self.a1 * along;
        let len = radial.length();
        (len > 0.0 && len.is_finite()).then(|| {
            let n = radial * (1.0 / len);
            (self.o1 + self.a1 * along + n * self.r1, n)
        })
    }

    /// The section point Newton's method on `D` along `c1` reaches from `p`
    /// (moved radially onto `c1` first), or `None` where the field cannot
    /// resolve the section: the gradient along `c1` vanishes, `D`'s rounding
    /// bound exceeds a sixteenth of `resolution` times that gradient, or 32
    /// steps do not settle within a thousandth of `resolution`.
    fn foot(&self, p: Point3, resolution: f64) -> Option<SectionFoot> {
        let (mut x, mut n) = self.onto_wall(p)?;
        for _ in 0..32 {
            let (value, gradient, bound) = self.evaluate(x);
            let along = gradient - n * n.dot(gradient);
            let slope = along.length();
            if !(slope > 0.0 && slope.is_finite()) || bound > resolution / 16.0 * slope {
                return None;
            }
            let step = value / slope;
            if step.abs() <= 1e-3 * resolution {
                let curvature = 2.0f64.mul_add(self.sine, gradient.length() / self.r1);
                let reach = if curvature > 0.0 {
                    (slope / (3.0 * curvature)).min(self.r1)
                } else {
                    self.r1
                };
                return Some(SectionFoot {
                    point: x,
                    distance: (x - p).length(),
                    separation: 0.8 * reach,
                });
            }
            (x, n) = self.onto_wall(x - along * (step / slope))?;
        }
        None
    }

    /// The unit tangent of the section through `x` (moved onto `c1`): along
    /// the wall, square to `D`'s gradient along it. `None` where that
    /// gradient vanishes or `x` lies on the axis.
    fn tangent(&self, x: Point3) -> Option<Vec3> {
        let (x, n) = self.onto_wall(x)?;
        let (_, gradient, _) = self.evaluate(x);
        let along = gradient - n * n.dot(gradient);
        let t = n.cross(along);
        let len = t.length();
        (len > 0.0 && len.is_finite()).then(|| t * (1.0 / len))
    }

    /// Whether no point of `c1` within the ball of radius `rho` about `c` can
    /// resolve a section foot ([`CylinderSectionField::foot`]): even the
    /// largest slope of `D` along the wall over the ball, times a sixteenth
    /// of the fit target, stays under `D`'s rounding bound. Only near a
    /// tangency of the walls, where that slope vanishes, is a ball of any
    /// size this fogged; there the section's position is not known to the
    /// fit target from `f64` evaluation. The rounding bound is read at the
    /// centre (it moves with the coordinates' magnitude, not at this scale).
    fn fogged(&self, c: Point3, rho: f64) -> bool {
        let Some((c, n)) = self.onto_wall(c) else {
            return false;
        };
        let (_, gradient, bound) = self.evaluate(c);
        let slope = (gradient - n * n.dot(gradient)).length();
        let curvature = 2.0f64.mul_add(self.sine, gradient.length() / self.r1);
        curvature.mul_add(rho, slope) * (CYL_CYL_FIT_TARGET / 16.0) < bound
    }

    /// Whether `D` is proved nonzero on `c1` within the ball of radius `rho`
    /// about `c` (a point of `c1`): its value there exceeds the exact
    /// quadratic remainder and the rounding bound. A point of the wall a
    /// chord `s` from `c` leaves the tangent plane there by exactly
    /// `s² / (2 r₁)`, so along the wall `D` moves by at most
    /// `|∇D along c1| ρ + (|∂D/∂n| / (2 r₁) + sin θ) ρ²`: near a tangency of
    /// the walls the gradient is almost all normal to `c1`, and reading it
    /// whole would shrink the cells it proves by its ratio to the slope.
    fn clear(&self, c: Point3, rho: f64) -> bool {
        let Some((c, n)) = self.onto_wall(c) else {
            return false;
        };
        let (value, gradient, bound) = self.evaluate(c);
        let normal = n.dot(gradient);
        let slope = (gradient - n * normal).length();
        let quadratic = normal.abs().mul_add(0.5 / self.r1, self.sine);
        value.abs() > slope.mul_add(rho, quadratic * rho * rho) + bound
    }
}

/// Cells of `c1`'s band examined before [`covers_bounded_section`] gives up.
const SECTION_COVER_CELLS: usize = 1 << 15;

/// Distance within which two section points stand for each other: half the
/// fit target, so a section point this close to a traced one, through
/// another this close, lies within the target of the traced section.
const SECTION_NEAR: f64 = 0.5 * CYL_CYL_FIT_TARGET;

/// Single-arc radii about the foot where a walked stub met a tangency's fog
/// within which fogged cells count as that branch's unresolved stretch. At
/// the fog's edge the single-arc radius is about a sixteenth of the
/// distance to the tangency, and the fog about as wide as that distance.
const FOG_REACH: f64 = 32.0;

/// Steps of one walked stub ([`walk_stub`]).
const STUB_STEPS: usize = 4096;

/// The section walked from `start`, the foot of an open trace's end, along
/// its own branch and away from the trace (`away`), until it leaves the
/// bands (`in_bands`), runs `length`, or comes within [`SECTION_NEAR`] of a
/// point where no single arc is resolved. Each step is half the single-arc
/// radius at its start and ends, on its foot, within that radius about both
/// feet and forward along the tangent, so every foot is on the trace's own
/// arc: a branch the marcher missed is never reached. The marcher stops a
/// trace short of a band edge by up to one step; these feet cover that
/// stretch, and nothing else. Where no step resolves, the walk returns the
/// foot it stopped at (the edge of a tangency's fog, or a failure).
fn walk_stub(
    field: &CylinderSectionField,
    start: SectionFoot,
    away: Vec3,
    in_bands: &dyn Fn(Point3) -> bool,
    length: f64,
) -> (Vec<SectionFoot>, Option<SectionFoot>) {
    let mut feet = Vec::new();
    let Some(mut t) = field.tangent(start.point) else {
        return (feet, None);
    };
    if t.dot(away) < 0.0 {
        t = t * -1.0;
    }
    let (mut x, mut walked) = (start, 0.0);
    for _ in 0..STUB_STEPS {
        if !in_bands(x.point) || x.separation < SECTION_NEAR / 8.0 || walked > length {
            break;
        }
        let mut h = 0.5 * x.separation;
        let mut next = None;
        for _ in 0..8 {
            if let Some(f) = field.foot(x.point + t * h, CYL_CYL_FIT_TARGET) {
                let d = f.point - x.point;
                if d.length() < x.separation.min(f.separation) && d.dot(t) > 0.0 {
                    next = Some(f);
                    break;
                }
            }
            h *= 0.5;
        }
        let Some(f) = next else {
            // No step resolved: the walk has reached the fog of a tangency
            // (or failed); the caller reads which.
            return (feet, Some(x));
        };
        let Some(tn) = field.tangent(f.point) else {
            break;
        };
        walked += (f.point - x.point).length();
        t = if tn.dot(t) < 0.0 { tn * -1.0 } else { tn };
        feet.push(f);
        x = f;
    }
    (feet, None)
}

/// Whether every point of the section of `c1` and `c2` within both bands
/// lies on an arc the qualified `feet` vouch for. `c1`'s band (every angle,
/// `v_range_1` along the axis) is cut into cells, each bounded by the ball
/// of its half diagonal in the developed wall about its centre, and halved
/// along its longer side until each cell is proved
///
/// - off `c2`'s band (`v_range_2`), the axial coordinate being 1-Lipschitz;
/// - free of the section, `D` nonzero over the ball
///   ([`CylinderSectionField::clear`]); or
/// - within a foot's separation radius, so any section point in it lies on
///   that foot's arc, which a qualified curve (or its walked stub) traces;
///   or
/// - within [`SECTION_NEAR`] of a foot, so any section point in it lies
///   within the fit target of a traced section point: where the field
///   resolves no single arc (a tangency of the walls, where `D` and its
///   gradient vanish together), the traced section must come that close.
///
/// - fogged ([`CylinderSectionField::fogged`]) and within [`FOG_REACH`]
///   single-arc radii of a foot where a walked stub stopped at the fog: the
///   stretch of that branch where no foot resolves, at a tangency of the
///   walls. Any branch with a resolvable stretch must still be traced there.
///
/// An inverted band is empty; a band of zero width is a circle of cells.
/// `false` once [`SECTION_COVER_CELLS`] cells are spent, a cell falls
/// under an eighth of [`SECTION_NEAR`] (or a millionth of the radius), or a
/// cell's midpoint rounds onto one of its ends. Each ball is sized from the
/// rounded midpoint and widened by the rounding of the cell's centre.
fn covers_bounded_section(
    field: &CylinderSectionField,
    c1: &CylindricalSurface,
    c2: &CylindricalSurface,
    [v_range_1, v_range_2]: [(f64, f64); 2],
    feet: &[SectionFoot],
    fog_ends: &[SectionFoot],
    bucket: f64,
) -> bool {
    use std::collections::BTreeMap;
    #[allow(clippy::cast_possible_truncation)]
    let key =
        |p: Point3| [p.x(), p.y(), p.z()].map(|c| (c / bucket).floor().clamp(-1e15, 1e15) as i64);
    let mut buckets: BTreeMap<[i64; 3], Vec<usize>> = BTreeMap::new();
    for (i, foot) in feet.iter().enumerate() {
        buckets.entry(key(foot.point)).or_default().push(i);
    }
    let covered = |c: Point3, rho: f64| {
        let [x, y, z] = key(c);
        (-1..=1).any(|i| {
            (-1..=1).any(|j| {
                (-1..=1).any(|k| {
                    buckets.get(&[x + i, y + j, z + k]).is_some_and(|ids| {
                        ids.iter().any(|&f| {
                            (c - feet[f].point).length() + rho
                                <= feet[f].separation.max(SECTION_NEAR)
                        })
                    })
                })
            })
        })
    };
    let r1 = c1.radius();
    let (lo, hi) = v_range_1;
    if hi < lo || v_range_2.1 < v_range_2.0 {
        return true;
    }
    // Cells are read about the field's origin, `c1`'s axis point at the
    // band's middle, by their offset `w = v − mid` from it: about the stored
    // origin a far band's parameters, and every cell's midpoint, round to a
    // grid coarser than the section (half a unit at `2⁵²`), and a ball sized
    // for an exact midpoint misses what the rounding moved out of it. What
    // is left is charged to each ball: the field origin's own offset from
    // the axis (exact), the rounding of the band's offsets from its middle
    // and of the cell's centre, and `v₂`'s rounding in the band test.
    let eps = f64::EPSILON;
    let mid = f64::midpoint(lo, hi);
    let (w_lo, w_hi) = (lo - mid, hi - mid);
    let (o1, a1, x1, y1) = (field.o1, c1.axis(), c1.x_axis(), c1.y_axis());
    let o1_len = Vec3::new(o1.x(), o1.y(), o1.z()).length();
    let o2 = c2.origin();
    let o2_len = Vec3::new(o2.x(), o2.y(), o2.z()).length();
    let slack = field.offsets[0] + 2.0 * eps * w_lo.abs().max(w_hi.abs());
    #[allow(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        clippy::cast_precision_loss
    )]
    let rows = ((w_hi - w_lo) / (TAU * r1 / 32.0)).ceil().clamp(1.0, 256.0) as usize;
    let mut cells: Vec<[f64; 4]> = Vec::with_capacity(32 * rows);
    for i in 0..32_u32 {
        for j in 0..rows {
            #[allow(clippy::cast_precision_loss)]
            let (j0, j1) = (j as f64 / rows as f64, (j + 1) as f64 / rows as f64);
            cells.push([
                TAU * f64::from(i) / 32.0,
                TAU * f64::from(i + 1) / 32.0,
                (w_hi - w_lo).mul_add(j0, w_lo),
                (w_hi - w_lo).mul_add(j1, w_lo),
            ]);
        }
    }
    let floor = (1e-6 * r1).min(SECTION_NEAR / 8.0);
    let mut spent = 0;
    while let Some([u0, u1, v0, v1]) = cells.pop() {
        spent += 1;
        if spent > SECTION_COVER_CELLS {
            return false;
        }
        let (um, vm) = (f64::midpoint(u0, u1), f64::midpoint(v0, v1));
        let (du, dv) = (r1 * (u1 - u0), v1 - v0);
        // The half diagonal from the rounded midpoint, not half the cell's.
        let half = (r1 * (u1 - um).max(um - u0)).hypot((v1 - vm).max(vm - v0));
        let (sin_u, cos_u) = um.sin_cos();
        let c = o1 + x1 * (r1 * cos_u) + y1 * (r1 * sin_u) + a1 * vm;
        let rounding = 8.0 * eps * (o1_len + r1 + vm.abs()) + slack;
        let rho = half.mul_add(1.0 + 4.0 * eps, rounding);
        let c_len = Vec3::new(c.x(), c.y(), c.z()).length();
        let v2 = (c - o2).dot(c2.axis());
        let v2_reach = (8.0 * eps).mul_add(c_len + o2_len, rho);
        if v2 + v2_reach < v_range_2.0 || v2 - v2_reach > v_range_2.1 {
            continue;
        }
        // A fogged ball beside a walk that stopped at the fog: the stretch
        // of its own branch no foot resolves.
        let fog = || {
            field.fogged(c, rho)
                && fog_ends
                    .iter()
                    .any(|e| (c - e.point).length() + rho <= FOG_REACH * e.separation)
        };
        if field.clear(c, rho) || covered(c, rho) || fog() {
            continue;
        }
        // A cell under the floor is refused, as is one whose halving would
        // not shrink it (its midpoint rounded onto an end): no subdivision
        // that makes no progress.
        if half < floor {
            return false;
        }
        if du >= dv {
            if !(u0 < um && um < u1) {
                return false;
            }
            cells.push([u0, um, v0, v1]);
            cells.push([um, u1, v0, v1]);
        } else {
            if !(v0 < vm && vm < v1) {
                return false;
            }
            cells.push([u0, u1, v0, vm]);
            cells.push([u0, u1, vm, v1]);
        }
    }
    true
}

/// Qualify the marched section of two cylinders whose algebraic readings
/// both refused, over the bands it was marched in (`v_range_1` on `c1`,
/// `v_range_2` on `c2`). The marcher qualifies its fits by wall residuals
/// alone, and where the walls are nearly tangent a point well off the
/// section misses both walls by less than the fit residual: radius-5
/// cylinders whose axes cross at sine `1e-4`, radii one ulp apart, marched
/// two half loops that stalled at the near-crossings (the walls' normals
/// parallel to `1e-10`), up to `8e-6` off the section, and silently dropped
/// the branches that run on from there to the band edges; slightly skew
/// pairs marched nothing at all, as did axes at a sine of `1e-6` whose
/// section crosses the bands. The curves are accepted only when
///
/// - each sample and eight evaluations per sample lie within
///   [`CYL_CYL_FIT_TARGET`] of the section, read by its transverse field
///   ([`CylinderSectionField`]), not by wall residuals;
/// - each step between consecutive evaluations, halved where needed, ends
///   within the radius about both its ends' section points over which the
///   section is one arc, so the curve never crosses onto another branch
///   (the curve's own steps, not the longest one the marcher allows);
/// - no sample of one curve lies within that radius of another curve's
///   sample, which would be one branch traced twice;
/// - each end of an open curve lies within `reach` of a band edge of either
///   cylinder, so no trace stopped inside the bands at a tangency;
/// - every section point within both bands lies on an arc they trace
///   ([`covers_bounded_section`]), so no branch or loop is missing, an empty
///   result or a band of zero width included. The stretch an open trace
///   leaves before a band edge (up to one march step) counts only where a
///   walk along that trace's own branch from its end ([`walk_stub`], at
///   most twice `reach`) covers it, so a trace's end never vouches for
///   another branch.
///
/// Where the walls are tangent at a point (two branches meeting, as a hole
/// whose rim touches a fillet's crest on a face's trim), the slope of `D`
/// along the wall vanishes and, within a small disc, no foot resolves to
/// the fit target in `f64`. Only there is anything let through unproved:
/// an unresolved sample or evaluation within the fit target of a resolved
/// neighbour, and fogged cells ([`CylinderSectionField::fogged`]) beside
/// the foot where a walk along a traced branch reached the fog. A branch
/// with any resolvable stretch must be traced, and with no trace there is
/// no walk, so an empty result over a section is never accepted.
///
/// Otherwise the section is refused whole with
/// [`MathError::ConvergenceFailure`], as the marcher refuses a fit it cannot
/// qualify. Accepted curves are returned unchanged.
fn qualify_bounded_cylinder_section(
    c1: &CylindricalSurface,
    c2: &CylindricalSurface,
    curves: &[IntersectionCurve],
    v_range_1: (f64, f64),
    v_range_2: (f64, f64),
    reach: f64,
) -> Result<(), MathError> {
    use crate::traits::ParametricCurve;
    let refuse = Err(MathError::ConvergenceFailure { iterations: 0 });
    let field = CylinderSectionField::new(c1, c2, f64::midpoint(v_range_1.0, v_range_1.1));
    let bands = [(c1, v_range_1), (c2, v_range_2)];
    let height = |c: &CylindricalSurface, p: Point3| (p - c.origin()).dot(c.axis());
    // Each open trace must end within one march step of a band edge.
    let on_band_edge = |p: Point3| {
        bands.iter().any(|&(c, (lo, hi))| {
            let v = height(c, p);
            (v - lo).abs().min((hi - v).abs()) <= reach
        })
    };
    for c in curves {
        let (Some(first), Some(last)) = (c.points.first(), c.points.last()) else {
            return refuse;
        };
        if first.point != last.point && !(on_band_edge(first.point) && on_band_edge(last.point)) {
            return refuse;
        }
    }
    // A point's section foot: `Ok(None)` where the field resolves none, and
    // an error where the point lies off the section by more than the target.
    let qualify = |p: Point3| -> Result<Option<SectionFoot>, ()> {
        match field.foot(p, CYL_CYL_FIT_TARGET) {
            Some(foot) if foot.distance <= CYL_CYL_FIT_TARGET => Ok(Some(foot)),
            Some(_) => Err(()),
            None => Ok(None),
        }
    };
    // An unresolved point is let through only within the fit target of a
    // resolved section point next to it (a trace's last samples at a
    // tangency of the walls); otherwise nothing bounds its distance.
    let near = |p: Point3, q: Option<SectionFoot>| {
        q.is_some_and(|f| (p - f.point).length() <= CYL_CYL_FIT_TARGET)
    };
    let mut feet = Vec::new();
    let mut sample_feet = Vec::with_capacity(curves.len());
    for c in curves {
        let mut own: Vec<Option<SectionFoot>> = Vec::with_capacity(c.points.len());
        for ip in &c.points {
            match qualify(ip.point) {
                Ok(Some(foot)) => {
                    feet.push(foot);
                    own.push(Some(foot));
                }
                Ok(None) if near(ip.point, own.iter().rev().flatten().next().copied()) => {
                    own.push(None);
                }
                _ => return refuse,
            }
        }
        // The curve itself, in parameter order: each step between
        // evaluations must end within the single-arc radius about both of
        // its ends' section points, so it cannot cross onto another branch,
        // or within [`SECTION_NEAR`] of the last, where a crossing could
        // move nothing past the target. A longer step is halved at its
        // midpoint, to a depth of ten.
        let (t0, t1) = c.curve.domain();
        let n = 8 * c.points.len().max(16);
        let mut previous: Option<(f64, SectionFoot)> = None;
        for i in 0..=n {
            #[allow(clippy::cast_precision_loss)]
            let t = (t1 - t0).mul_add(i as f64 / n as f64, t0);
            let p = ParametricCurve::evaluate(&c.curve, t);
            let foot = match qualify(p) {
                Ok(Some(foot)) => foot,
                Ok(None) if near(p, previous.map(|(_, f)| f)) => continue,
                _ => return refuse,
            };
            feet.push(foot);
            if let Some(start) = previous {
                let mut stack = vec![(start, (t, foot), 0_u32)];
                while let Some(((ta, fa), (tb, fb), depth)) = stack.pop() {
                    let step = (fb.point - fa.point).length();
                    if step < fa.separation.min(fb.separation) || step <= SECTION_NEAR {
                        continue;
                    }
                    if depth == 10 {
                        return refuse;
                    }
                    let tm = f64::midpoint(ta, tb);
                    let pm = ParametricCurve::evaluate(&c.curve, tm);
                    match qualify(pm) {
                        Ok(Some(fm)) => {
                            feet.push(fm);
                            stack.push(((ta, fa), (tm, fm), depth + 1));
                            stack.push(((tm, fm), (tb, fb), depth + 1));
                        }
                        Ok(None) if near(pm, Some(fa)) && near(pm, Some(fb)) => {}
                        _ => return refuse,
                    }
                }
            }
            previous = Some((t, foot));
        }
        sample_feet.push(own);
    }
    // Two curves on one arc: a sample of one within the single-arc radius
    // about another curve's sample, both resolved.
    for (i, own) in sample_feet.iter().enumerate() {
        for other in &sample_feet[i + 1..] {
            let near = own.iter().flatten().any(|fa| {
                other
                    .iter()
                    .flatten()
                    .any(|fb| (fa.point - fb.point).length() < fa.separation.min(fb.separation))
            });
            if near {
                return refuse;
            }
        }
    }
    // Each open trace's untraced stretch to the band edge, walked along its
    // own branch from both ends, for at most twice the march step.
    let in_bands = |p: Point3| {
        bands
            .iter()
            .all(|&(c, (lo, hi))| (lo..=hi).contains(&height(c, p)))
    };
    let mut fog_ends = Vec::new();
    for (c, own) in curves.iter().zip(&sample_feet) {
        let k = c.points.len();
        if k < 2 || c.points[0].point == c.points[k - 1].point {
            continue;
        }
        for (end, inner) in [(0, 1), (k - 1, k - 2)] {
            if let Some(start) = own[end] {
                let away = c.points[end].point - c.points[inner].point;
                let (walked, stop) = walk_stub(&field, start, away, &in_bands, 2.0 * reach);
                feet.extend(walked);
                fog_ends.extend(stop);
            }
        }
    }
    if !covers_bounded_section(
        &field,
        c1,
        c2,
        [v_range_1, v_range_2],
        &feet,
        &fog_ends,
        reach,
    ) {
        return refuse;
    }
    Ok(())
}

/// `a·b` as the exact pair `(product, rounding error)`.
fn two_product(a: f64, b: f64) -> [f64; 2] {
    let p = a * b;
    [p, a.mul_add(b, -p)]
}

/// Nonoverlapping terms for exact axis predicates and projections.
#[derive(Default)]
struct AxisExpansion(Vec<f64>);

impl AxisExpansion {
    // Retain both parts of each product. Outside this range the residual
    // may underflow or a sum of up to 48 terms may overflow.
    fn product(a: f64, b: f64) -> Option<[f64; 2]> {
        let [p, e] = two_product(a, b);
        let zero = a.abs() <= 0.0 || b.abs() <= 0.0;
        (zero || (p.abs() >= 2.0_f64.powi(-960) && p.abs() <= 2.0_f64.powi(1000))).then_some([p, e])
    }

    fn add_product(&mut self, a: f64, b: f64) -> Option<()> {
        for mut q in Self::product(a, b)? {
            // Grow the expansion in place, discarding zero residuals.
            let mut n = 0;
            for i in 0..self.0.len() {
                let e = self.0[i];
                let sum = q + e;
                let bv = sum - q;
                let err = (q - (sum - bv)) + (e - bv);
                q = sum;
                if err != 0.0 {
                    self.0[n] = err;
                    n += 1;
                }
            }
            self.0.truncate(n);
            if q != 0.0 {
                self.0.push(q);
            }
        }
        Some(())
    }

    fn add_triple(&mut self, a: f64, b: f64, c: f64) -> Option<()> {
        for part in Self::product(a, b)? {
            self.add_product(part, c)?;
        }
        Some(())
    }
}

/// Signed sphere power `|point - center - offset|² - radius²` with an
/// exact sign for stored inputs. The offset remains a separate addend so a
/// displaced centre need not be representable. Returns `None` outside the
/// expansion's product range. The magnitude is rounded to a single float.
#[doc(hidden)]
#[must_use]
pub fn sphere_power_at(point: Point3, center: Point3, offset: Vec3, radius: f64) -> Option<f64> {
    if !radius.is_finite() || radius <= 0.0 {
        return None;
    }
    let mut power = AxisExpansion::default();
    power.add_product(-radius, radius)?;
    for ((x, y), shift) in point.0.into_iter().zip(center.0).zip(offset.0) {
        let hi = x - y;
        let b = x - hi;
        let lo = (x - (hi + b)) + (b - y);
        let terms = [hi, lo, -shift];
        if !terms.iter().all(|v| v.is_finite()) {
            return None;
        }
        for term in terms {
            for other in terms {
                power.add_product(term, other)?;
            }
        }
    }
    Some(power.0.iter().sum())
}

/// True only when the stored point is proved to lie on the line, using
/// the three exact components of the cross product with its direction.
#[doc(hidden)]
#[must_use]
pub fn certified_on_axis(point: Point3, origin: Point3, direction: Vec3) -> bool {
    direction.0.iter().all(|x| x.is_finite())
        && direction.0.iter().any(|x| *x != 0.0)
        && [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ]
        .into_iter()
        .all(|unit| axes_coplanarity(origin, direction, point, unit) == Some(true))
}

/// Whether the stored axis lines `o₁ + t·a₁` and `o₂ + t·a₂` lie in one
/// plane: the scalar triple product `(o₂ − o₁)·(a₁ × a₂)` is exactly zero.
///
/// Every step is exact: the origin difference is kept as the pair
/// `(difference, subtraction error)`, each product as `(product, error)`,
/// and the 48 resulting terms are summed into a nonoverlapping expansion
/// (Shewchuk's grow-expansion with zero elimination), which is zero only if
/// all its components are. No tolerance stands in for equality: coordinates
/// far from the origin cannot hide a resolved offset, and a rounding-level
/// skew counts as skew.
///
/// A product is exact only while its rounding error stays representable.
/// Terms whose origin difference is zero are skipped as exactly zero;
/// otherwise the result is `None` (undecided) when any product of nonzero
/// factors falls below `2⁻⁹⁶⁰` or above `2¹⁰⁰⁰`, or an origin difference
/// overflows, so an underflowed offset is never read as zero.
fn axes_coplanarity(o1: Point3, a1: Vec3, o2: Point3, a2: Vec3) -> Option<bool> {
    let two_diff = |x: f64, y: f64| {
        let d = x - y;
        let (xv, yv) = (d + y, d - x);
        [d, (x - xv) - (y + yv)]
    };
    let delta = [
        two_diff(o2.x(), o1.x()),
        two_diff(o2.y(), o1.y()),
        two_diff(o2.z(), o1.z()),
    ];
    if delta.iter().flatten().any(|d| !d.is_finite()) {
        return None;
    }
    coplanar_delta(delta, a1, a2)
}

/// Test the scalar triple product with the offset supplied as two addends
/// per coordinate, so the offset itself never needs rounding.
fn coplanar_delta(delta: [[f64; 2]; 3], a1: Vec3, a2: Vec3) -> Option<bool> {
    let (u, v) = (a1.0, a2.0);
    let mut expansion = AxisExpansion::default();
    for i in 0..3 {
        // A zero origin difference (both parts) makes this term exactly
        // zero, whatever its direction products; skipping it keeps their
        // range check from refusing a provably zero product.
        if delta[i].iter().all(|d| d.abs() <= 0.0) {
            continue;
        }
        // `(a₁ × a₂)ᵢ = u_j·v_k − u_k·v_j` for the cyclic `(i, j, k)`.
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        for (sign, x, y) in [(1.0, u[j], v[k]), (-1.0, u[k], v[j])] {
            for d in delta[i] {
                expansion.add_triple(x, y, sign * d)?;
            }
        }
    }
    Some(expansion.0.is_empty())
}

/// Equal-radius cylinders whose axes cross, at any angle: the section is the
/// two plane ellipses `p·(a₁ − a₂) = 0` and `p·(a₁ + a₂) = 0` through the
/// crossing point (subtracting the cylinder equations leaves
/// `(p·a₁)² = (p·a₂)²`). They meet at the two crossings `p0 ± r·ŵ`,
/// `ŵ = a₁ × a₂ / |a₁ × a₂|`, which are their minor-axis ends. The ordered
/// roots of the sampled quadratic swap branches there, so the sampled path
/// cannot carry them; each ellipse is returned whole and exact as a rational
/// quadratic NURBS.
///
/// Only true crossings take this arm: bit-equal radii, axis lines decided
/// exactly coplanar as stored ([`axes_coplanarity`]), and every sample
/// within [`CYL_CYL_FIT_TARGET`] of both walls. Nearly equal radii or skew axes
/// split the crossings into separate loops, which the sampled path answers
/// or refuses. The crossing point is anchored on the origin nearer to it,
/// with cross-product line parameters, and each semi-major is `r / sin` of
/// the angle between its major axis (a half-angle bisector of the axes) and
/// the axes, read as a cross-product length, so neither cancels at small
/// angles or far origins. `None` otherwise.
/// The public [`exact_cylinder_cylinder`] arm stays perpendicular-only.
fn equal_radius_crossing_ellipses(
    c1: &CylindricalSurface,
    c2: &CylindricalSurface,
) -> Result<Option<Vec<IntersectionCurve>>, MathError> {
    let (a1, a2) = (c1.axis(), c2.axis());
    let cross = a1.cross(a2);
    let cross_sq = cross.length_squared();
    let r = c1.radius();
    // Equal radii and meeting axes are decided exactly: any difference,
    // however small, splits the crossings into separate loops.
    if cross_sq < 1e-12 || r.total_cmp(&c2.radius()).is_ne() {
        return Ok(None);
    }
    let (o1, o2) = (c1.origin(), c2.origin());
    if axes_coplanarity(o1, a1, o2, a2) != Some(true) {
        return Ok(None);
    }
    let cross_len = cross_sq.sqrt();
    let w = cross * (1.0 / cross_len);
    let delta = o2 - o1;
    let delta = Vec3::new(delta.x(), delta.y(), delta.z());
    // Crossing point, from whichever origin lies nearer to it: the line
    // parameters `((o₂ − o₁) × a₂)·(a₁ × a₂) / |a₁ × a₂|²` and its mirror
    // carry no `1 − (a₁·a₂)²` cancellation.
    let t1 = delta.cross(a2).dot(cross) / cross_sq;
    let t2 = delta.cross(a1).dot(cross) / cross_sq;
    let p0 = if t1.abs() <= t2.abs() {
        o1 + a1 * t1
    } else {
        o2 + a2 * t2
    };
    let off = |c: &CylindricalSurface, p: Point3| {
        let q = p - c.origin();
        ((q - c.axis() * q.dot(c.axis())).length() - c.radius()).abs()
    };
    let mut curves = Vec::with_capacity(2);
    // Plane normal `a₁ − a₂` has major axis along `a₁ + a₂`, and vice versa;
    // signs keep the orientation `n̂ × ŵ` of each plane.
    for (sum, sign) in [(a1 + a2, -1.0), (a1 - a2, 1.0)] {
        let major = sum * (sign / sum.length());
        // `sin` of the half-angle between this bisector and the axes.
        let sine = 0.5 * (major.cross(a1).length() + major.cross(a2).length());
        let (ma, mb) = (major * (r / sine), w * r);
        let control_points = vec![
            p0 + ma,
            p0 + ma + mb,
            p0 + mb,
            p0 - ma + mb,
            p0 - ma,
            p0 - ma - mb,
            p0 - mb,
            p0 + ma - mb,
            p0 + ma,
        ];
        let weights = (0..9)
            .map(|i| if i % 2 == 0 { 1.0 } else { FRAC_1_SQRT_2 })
            .collect();
        let knots = vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ];
        let curve = crate::nurbs::curve::NurbsCurve::new(2, knots, control_points, weights)?;
        let mut points = Vec::with_capacity(129);
        for k in 0..=128_u32 {
            // Quarter turns are exact, so the crossings `p0 ± r·ŵ` are
            // sample points even where the semi-major dwarfs `r`.
            let theta = TAU * f64::from(k % 32) / 128.0;
            let (cos, sin) = match k / 32 % 4 {
                0 => (theta.cos(), theta.sin()),
                1 => (-theta.sin(), theta.cos()),
                2 => (-theta.cos(), -theta.sin()),
                _ => (theta.sin(), -theta.cos()),
            };
            let p = p0 + ma * cos + mb * sin;
            if off(c1, p).max(off(c2, p)) > CYL_CYL_FIT_TARGET {
                return Ok(None);
            }
            points.push(IntersectionPoint {
                point: p,
                param1: c1.project_point(p),
                param2: c2.project_point(p),
            });
        }
        curves.push(IntersectionCurve { curve, points });
    }
    Ok(Some(curves))
}

/// Largest distance a sampled cylinder-cylinder section may keep from either
/// cylinder. Sections must stay well inside the weld band (`100 · tol`) that
/// pave attachment reads them by; ten times the linear tolerance leaves an
/// order of magnitude.
const CYL_CYL_FIT_TARGET: f64 = 1e-6;

/// Sample-count ceiling of one cylinder-cylinder branch or oval.
const CYL_CYL_MAX_SAMPLES: usize = 4096;

/// Relative band, of `r₁ + r₂`, within which two cylinders are read as
/// tangent: the boolean's tangent-contact gate's own (its `TANGENT_BAND`).
/// A gap between the walls wider than this is geometry the engine resolves,
/// so the sampler keeps the two windows either side of it apart, whatever
/// the scale (see [`sample_cylinder_cylinder`]'s hidden dips).
const CYL_CYL_TANGENT_BAND: f64 = 1e-9;

/// Algebraic cylinder-cylinder intersection for non-coaxial cylinders.
///
/// For two cylinders with axes that are NOT parallel, the intersection
/// consists of up to two closed space curves. These are found by
/// parameterizing one cylinder's angular coordinate `u ∈ [0, 2π]` and
/// solving a quadratic in the axial parameter `v` to find where each
/// "ring" of cylinder A sits on cylinder B.
///
/// The quadratic is:
///   `v²·(1 - α²) + 2v·(q·a₁ - α·q·a₂) + (|q|² - (q·a₂)² - r₂²) = 0`
/// where `α = a₁·a₂`, `q(u)` is the radial point on cylinder 1 minus
/// cylinder 2's origin, `a₁`/`a₂` are the cylinder axes, and `r₂` is
/// cylinder 2's radius.
///
/// Every branch or oval is interpolated through exact roots, densified until
/// the interpolant stays within [`CYL_CYL_FIT_TARGET`] of both cylinders (up to
/// [`CYL_CYL_MAX_SAMPLES`] points).
///
/// This is the [`CylCylFit::Direct`] formulation, the one every qualified
/// section is read with first.
#[cfg(test)]
fn algebraic_cylinder_cylinder(
    c1: &CylindricalSurface,
    c2: &CylindricalSurface,
) -> Result<Option<Vec<IntersectionCurve>>, MathError> {
    sample_cylinder_cylinder(c1, c2, CylCylFit::Direct, None)
}

/// How [`sample_cylinder_cylinder`] forms the quadratic and fits the
/// all-angle branches.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum CylCylFit {
    /// `1 − α²`, `q·a₁ − α q·a₂` and `|q|² − (q·a₂)²` as written, and
    /// chord-length parameters on the all-angle branches. Every section this
    /// qualifies is kept exactly as it reads.
    Direct,
    /// The same coefficients read off cross products, and uniform angle
    /// parameters on the all-angle branches. Only for a pair the direct form
    /// refuses in both orders: nearly parallel axes, where `1 − α²` loses
    /// every digit `α` shares with 1 (2e-8 relative at sine 1e-4) and `disc`
    /// cancels to a few parts in a thousand of `b²`, which put roots at
    /// `|v| ~ 2e5` 0.04 off; and where a branch climbs `r / sine` per radian
    /// with stationary axial extrema, so chord lengths spanning four orders
    /// of magnitude left the fit 1e-5 off at the sample ceiling.
    Stable,
}

/// A conservative range along each axis (`c1`'s then `c2`'s, read from its
/// stored origin as `v` is) holding every point of the section of two
/// cylinders whose axes cross: within `(r₁ + r₂ + |d|) / sin θ` of the axes'
/// closest points `t₁`, `t₂` (`q = (v − t₁)a₁ + r₁e + d` is `r₂` from `c2`'s
/// axis, and `|q × a₂| ≥ |v − t₁| sin θ − r₁ − |d|`), widened by a thousandth
/// and by a bound on the rounding of `t₁`, `t₂` and `d`, which grows with the
/// stored origins' magnitudes and `1 / sin θ`: two origins `2⁵²` out read
/// `t₂` `0.35` off, which an unwidened range turned into a proof that a
/// band holding the section was empty. `None` for axes parallel to
/// rounding or values that are not finite.
fn cylinder_section_extent(
    c1: &CylindricalSurface,
    c2: &CylindricalSurface,
) -> Option<[(f64, f64); 2]> {
    let (o1, o2) = (c1.origin(), c2.origin());
    let (a1, a2) = (c1.axis(), c2.axis());
    let (r1, r2) = (c1.radius(), c2.radius());
    let cross = a1.cross(a2);
    let cross_sq = cross.length_squared();
    let sine = cross_sq.sqrt();
    if sine <= PARALLEL_AXES_SINE {
        return None;
    }
    let delta = Vec3::new(o1.x() - o2.x(), o1.y() - o2.y(), o1.z() - o2.z());
    let t1 = -delta.cross(a2).dot(cross) / cross_sq;
    let d = cross * (delta.dot(cross) / cross_sq);
    let t2 = (delta + a1 * t1).dot(a2);
    let position = |p: Point3| Vec3::new(p.x(), p.y(), p.z()).length();
    // Every quantity above is a short sum of products of magnitudes at most
    // `m`, divided by at most `sin² θ`: a generous bound on its rounding.
    let m = position(o1) + position(o2) + t1.abs() + t2.abs() + r1 + r2;
    let rounding = 64.0 * f64::EPSILON * m / cross_sq;
    let half = 1.001f64.mul_add((r1 + r2 + d.length()) / sine, rounding * (1.0 + 1.0 / sine));
    let range = |t: f64| (t - half, t + half);
    [t1, t2, half]
        .iter()
        .all(|x| x.is_finite())
        .then(|| [range(t1), range(t2)])
}

/// Where [`sample_cylinder_cylinder`] forms its quadratic for `c1`'s
/// angle: `None` to keep the stored origins, or `(d, t₁)` to form it about
/// the axes' closest points, `o₁ + t₁a₁` on `c1`'s axis and `o₁ + t₁a₁ − d`
/// on `c2`'s, `d = ŵ((o₁ − o₂)·ŵ)`, `ŵ = a₁ × a₂ / |a₁ × a₂|`.
///
/// About the stored origins, `q` (a point of `c1` less `c2`'s origin) is as
/// long as the origins lie apart, and `disc = b² − 4ac` rounds by about
/// `ε|q|²`. The hammer holder's round and hole with their origins `30 000`
/// along their axes read `disc` 1e-6 off, ten times the `-tol` clamp it is
/// held to: the tangency node where the hole's top touches the round's
/// crest read as a gap, and the oval through it missed the section by
/// 2.9e-6 while staying within 1e-8 of both walls. About the closest points
/// `q` is as long as `c1`'s radius and the axes' separation, wherever the
/// origins lie, so the pair reads as it does placed at its section.
///
/// The stored origins are kept, and the quadratic, its roots and every
/// section read from them stay bit for bit as they were, while a
/// first-order estimate of their rounding of `disc`, `512 ε (S·P + S² +
/// r₂²)` (`S = |o₁ − o₂| + r₁` bounds `|q|`, `P = |o₁| + |o₂| + r₁` the
/// magnitudes `q` is rounded at), stays within a sixteenth of the clamp.
/// Past it the closest points are taken where they shorten `q` (their
/// estimate, `P = S = |d| + r₁`, is smaller).
fn cylinder_section_anchor(
    c1: &CylindricalSurface,
    c2: &CylindricalSurface,
) -> Option<(Vec3, f64)> {
    #[cfg(test)]
    if STORED_ORIGINS_ONLY.with(std::cell::Cell::get) {
        return None;
    }
    let (o1, o2) = (c1.origin(), c2.origin());
    let (r1, r2) = (c1.radius(), c2.radius());
    let position = |p: Point3| Vec3::new(p.x(), p.y(), p.z()).length();
    let delta = Vec3::new(o1.x() - o2.x(), o1.y() - o2.y(), o1.z() - o2.z());
    let estimate = |s: f64, p: f64| 512.0 * f64::EPSILON * s.mul_add(p, s.mul_add(s, r2 * r2));
    let stored = delta.length() + r1;
    let stored_error = estimate(stored, position(o1) + position(o2) + r1);
    if stored_error <= Tolerance::new().linear / 16.0 {
        return None;
    }
    let (d, t1) = cylinder_closest_points(c1, c2);
    let anchored = d.length() + r1;
    (t1.is_finite() && estimate(anchored, anchored) < stored_error).then_some((d, t1))
}

/// The axes' closest points: `d`, from `c2`'s axis to `c1`'s and square to
/// both, and `t₁`, the closest point's parameter along `c1`'s axis from its
/// stored origin. Both are formed from the stored origins' difference,
/// rounded at its own size, not at the origins'.
fn cylinder_closest_points(c1: &CylindricalSurface, c2: &CylindricalSurface) -> (Vec3, f64) {
    let (o1, o2) = (c1.origin(), c2.origin());
    let (a1, a2) = (c1.axis(), c2.axis());
    let delta = Vec3::new(o1.x() - o2.x(), o1.y() - o2.y(), o1.z() - o2.z());
    let cross = a1.cross(a2);
    let cross_sq = cross.length_squared();
    // `t₁ = ((o₂ − o₁) × a₂)·(a₁ × a₂) / |a₁ × a₂|²`, as for the crossing
    // ellipses: no `1 − (a₁·a₂)²` cancellation.
    let t1 = -delta.cross(a2).dot(cross) / cross_sq;
    let d = cross * (delta.dot(cross) / cross_sq);
    (d, t1)
}

/// How [`sample_cylinder_cylinder`] reads a hidden dip of `disc` between two
/// windows, about the reading's own origin.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Dip {
    /// A gap the section keeps: the windows end either side of it.
    Open,
    /// No gap: one window runs through it.
    Closed,
    /// Read the dip again about the axes' closest points.
    Reread,
    /// Neither reading decides it: the section is refused.
    Unresolved,
}

std::thread_local! {
    /// Cylinder sections [`sample_cylinder_cylinder`] has refused on this
    /// thread as unresolved: a running count, read by
    /// [`UnresolvedSectionScope`].
    static UNRESOLVED_SECTIONS: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
}

/// The cylinder sections refused as unresolved on this thread since the
/// scope was entered.
///
/// The cylinder-cylinder sampler refuses a section it cannot read
/// (a hidden dip no reading decides, or two loops no fit keeps apart) with
/// [`MathError::ConvergenceFailure`] at zero iterations, so that neither the
/// other operand order nor the marcher reads it in its place. That is a
/// quality refusal, not a solver that failed to converge: an operation that
/// reports its errors as they arrive (a region boolean) can tell the two
/// apart through this scope and report the refusal as its exact-only
/// policy's own.
///
/// Not a supported API: the boolean entry points of `remus-operations` read
/// the sampler's unresolved refusals through it.
///
/// The count is the entering thread's, so a scope is bound to that thread: it
/// is neither `Send` nor `Sync`, and neither it nor a reference to it can
/// reach another thread, where it would read another count (and a count
/// smaller than its start would underflow). Each of these is refused at
/// compile time:
///
/// ```compile_fail
/// use remus_math::analytic_intersection::UnresolvedSectionScope;
/// fn send<T: Send>(_: T) {}
/// send(UnresolvedSectionScope::enter());
/// ```
///
/// ```compile_fail
/// use remus_math::analytic_intersection::UnresolvedSectionScope;
/// fn sync<T: Sync>() {}
/// sync::<UnresolvedSectionScope>();
/// ```
///
/// ```compile_fail
/// use remus_math::analytic_intersection::UnresolvedSectionScope;
/// let scope = UnresolvedSectionScope::enter();
/// std::thread::spawn(move || scope.refused()).join().ok();
/// ```
///
/// ```compile_fail
/// use remus_math::analytic_intersection::UnresolvedSectionScope;
/// let scope = UnresolvedSectionScope::enter();
/// let shared = &scope;
/// std::thread::scope(|threads| {
///     threads.spawn(|| shared.refused());
/// });
/// ```
///
/// On its own thread a scope reads as it always has, and its count, a plain
/// number, goes anywhere:
///
/// ```
/// use remus_math::analytic_intersection::UnresolvedSectionScope;
/// use remus_math::MathError;
/// fn send<T: Send>(_: T) {}
/// let scope = UnresolvedSectionScope::enter();
/// let shared = &scope;
/// assert_eq!(shared.refused(), 0);
/// assert!(!scope.refused_with(&MathError::ConvergenceFailure { iterations: 0 }));
/// send(scope.refused());
/// std::thread::scope(|threads| {
///     threads.spawn(|| UnresolvedSectionScope::enter().refused());
/// });
/// ```
#[doc(hidden)]
#[derive(Debug)]
pub struct UnresolvedSectionScope {
    start: u64,
    /// Neither `Send` nor `Sync`: the count read is this thread's.
    _thread: std::marker::PhantomData<*const ()>,
}

impl UnresolvedSectionScope {
    /// Start counting on this thread.
    #[must_use]
    pub fn enter() -> Self {
        Self {
            start: UNRESOLVED_SECTIONS.with(std::cell::Cell::get),
            _thread: std::marker::PhantomData,
        }
    }

    /// Sections refused as unresolved since [`Self::enter`].
    #[must_use]
    pub fn refused(&self) -> u64 {
        UNRESOLVED_SECTIONS.with(std::cell::Cell::get) - self.start
    }

    /// Whether `error` is the sampler's refusal of an unresolved section,
    /// one of which this scope has counted: a
    /// [`MathError::ConvergenceFailure`] at zero iterations, with at least
    /// one refusal since [`Self::enter`]. A solver that failed to converge
    /// reports the iterations it ran.
    #[must_use]
    pub fn refused_with(&self, error: &MathError) -> bool {
        self.refused() > 0 && matches!(error, MathError::ConvergenceFailure { iterations: 0 })
    }
}

#[cfg(test)]
std::thread_local! {
    /// Test-only: read every cylinder pair about its stored origins, as
    /// before [`cylinder_section_anchor`], for differential oracles.
    static STORED_ORIGINS_ONLY: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

#[cfg(test)]
std::thread_local! {
    /// Test-only: split hidden dips by the `-tol` clamp alone, and keep the
    /// samples inside them, as [`sample_cylinder_cylinder`] did before the
    /// tangency-band reading, for differential oracles.
    static CLAMP_ONLY: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Runs `f` with [`sample_cylinder_cylinder`] reading hidden dips by the
/// `-tol` clamp alone, exactly as before the tangency-band reading (test
/// only).
#[cfg(test)]
fn with_clamp_only<T>(f: impl FnOnce() -> T) -> T {
    CLAMP_ONLY.with(|on| on.set(true));
    let out = f();
    CLAMP_ONLY.with(|on| on.set(false));
    out
}

/// Runs `f` with [`cylinder_section_anchor`] off: the sampler then reads
/// every pair about its stored origins, exactly as before it (test only).
#[cfg(test)]
fn with_stored_origins<T>(f: impl FnOnce() -> T) -> T {
    STORED_ORIGINS_ONLY.with(|off| off.set(true));
    let out = f();
    STORED_ORIGINS_ONLY.with(|off| off.set(false));
    out
}

/// The section of two cylinders with non-parallel axes, sampled around
/// `c1`'s angle and fitted as the direct or stable form `fit` reads it.
/// `bands` (a bounded call's, `c1`'s then `c2`'s, either possibly absent)
/// lets a pair whose stored origins cost the clamp its digits be read about
/// the axes' closest points (see [`cylinder_section_anchor`]), that reading
/// kept only once both its directions are proved within the bands, each
/// read within the section's extent along its axis
/// ([`qualify_bounded_cylinder_section`]); `None` reads every pair about its
/// stored origins.
#[allow(
    clippy::too_many_lines,
    clippy::unnecessary_wraps,
    clippy::cast_precision_loss
)]
fn sample_cylinder_cylinder(
    c1: &CylindricalSurface,
    c2: &CylindricalSurface,
    fit: CylCylFit,
    bands: Option<[Option<(f64, f64)>; 2]>,
) -> Result<Option<Vec<IntersectionCurve>>, MathError> {
    let stable = fit == CylCylFit::Stable;
    let alpha = c1.axis().dot(c2.axis());
    let r1 = c1.radius();
    let r2 = c2.radius();
    let o1 = c1.origin();
    let o2 = c2.origin();
    let a1 = c1.axis();
    let a2 = c2.axis();
    let x1 = c1.x_axis();
    let y1 = c1.y_axis();
    let cross = a1.cross(a2);
    // Stable: `1 − α² = |a₁ × a₂|²`, `a₁ − α a₂ = a₂ × (a₁ × a₂)` and
    // `|q|² − (q·a₂)² = |q × a₂|²`.
    let a_coeff = if stable {
        cross.length_squared()
    } else {
        1.0 - alpha * alpha
    };
    let a1_off_a2 = a2.cross(cross);

    // Should only be called for non-parallel axes.
    if a_coeff.abs() < 1e-12 {
        return Ok(None);
    }

    // Separation check: distance between axes vs sum of radii.
    // Closest approach of two skew lines:
    let delta = Vec3::new(o1.x() - o2.x(), o1.y() - o2.y(), o1.z() - o2.z());
    let cross_len = cross.length();
    let signed_distance = delta.dot(cross) / cross_len;
    if cross_len > 1e-12 && signed_distance.abs() > r1 + r2 + Tolerance::new().linear {
        return Ok(Some(vec![])); // No intersection
    }

    // Where the quadratic is formed: about the stored origins, or, for a
    // bounded call, about the axes' closest points where the stored origins
    // lie far enough apart to cost the decisions below their digits (see
    // `cylinder_section_anchor`). `v` is still read from `c1`'s stored
    // origin. An unbounded call reads every pair as it always has.
    let anchor = bands.and_then(|_| cylinder_section_anchor(c1, c2));
    // A first-order bound on the rounding of `disc` read about `(s, p)`, as
    // [`cylinder_section_anchor`] estimates it: `512 ε (S·P + S² + r₂²)`,
    // `S` bounding `|q|` and `P` the magnitudes `q` is rounded at.
    let rounding = |s: f64, p: f64| 512.0 * f64::EPSILON * s.mul_add(p, s.mul_add(s, r2 * r2));
    let disc_rounding = {
        let position = |p: Point3| Vec3::new(p.x(), p.y(), p.z()).length();
        let (s, p) = anchor.map_or_else(
            || (delta.length() + r1, position(o1) + position(o2) + r1),
            |(d, _)| (d.length() + r1, d.length() + r1),
        );
        rounding(s, p)
    };
    // Where this reading is about the stored origins, the axes' closest
    // points and the bound about them (not in the test-only stored-origin
    // oracle): there `disc` is rounded at the section's size, not the
    // placement's, and a dip the stored origins cannot read is read again.
    #[cfg(test)]
    let stored_only = STORED_ORIGINS_ONLY.with(std::cell::Cell::get);
    #[cfg(not(test))]
    let stored_only = false;
    let (closest, closest_t1) = if anchor.is_none() && !stored_only {
        let (d, t1) = cylinder_closest_points(c1, c2);
        let s = d.length() + r1;
        let round = rounding(s, s);
        (
            (t1.is_finite() && round < disc_rounding).then_some((d, round)),
            t1,
        )
    } else {
        (None, 0.0)
    };
    let tangent_band = CYL_CYL_TANGENT_BAND * (r1 + r2);
    #[cfg(test)]
    let clamp_only = CLAMP_ONLY.with(std::cell::Cell::get);
    #[cfg(not(test))]
    let clamp_only = false;
    // How a hidden dip of `disc` reads (`Dip`), given `disc` at the samples
    // either side where both keep roots.
    //
    // Below the `-tol` the samples are read by it is open, as it always was.
    // Otherwise it is read as a gap of `c1`'s ruling from `c2`:
    // `disc = 4a(r₂² − δ²)`, `δ` the distance of `c1`'s ruling from `c2`'s
    // axis, so the ruling misses `c2` by `δ − r₂ = e / (δ + r₂)`,
    // `e = −disc / 4a`, and the dip is open where that gap is wider than the
    // tangency band (the tangent-contact gate's) and clear of rounding. The
    // `-tol` clamp alone is in `disc` units, squared lengths: on a
    // radius-`0.07` drill it reads a ruling `1.8e-7` clear of the wall (past
    // the linear tolerance) as touching, where on a radius-`7` one it reads
    // `1.8e-9`. The K10 drill at a hundredth of the scale, `3e-10` short of
    // the bar's wall, outside the band (`1.7e-10`) the gate holds as
    // contact, was read as touching it: the two ovals either side of the
    // bridge were joined into one loop and the cut built a slot through the
    // wall (#2375).
    //
    // The gap reading splits only a dip between two windows the samples read
    // firmly (`firm_at`): `disc` past its rounding at both neighbours, and
    // the roots it gives there resolved to a sixteenth of the tolerance
    // (`rounding / (4a √disc)`, a length, so the test reads alike at every
    // scale; a bound on `disc` itself let the K10 bridge at `7e-4` of the
    // scale through as one loop). Nearly parallel axes, whose roots the
    // rounding amplifies by `1 / a`, fail it and keep the clamp's reading.
    // A dip whose neighbours fail it only for the stored origins' rounding,
    // or whose sign that rounding hides while the gap it could hide passes
    // the band (the K10 bridge `2000` out: `−1.7e-10` under a rounding of
    // `2.4e-10`), is read again about the closest points (`Dip::Reread`),
    // and only the dip: the samples and fits stay this reading's. A dip no
    // reading decides, or one opening a gap whose two window ends lie within
    // the fit target of each other (no fit keeps those loops apart), refuses
    // the section: neither the other operand order nor the marcher reads it
    // better.
    let tolerance = Tolerance::new().linear;
    // Counted for [`UnresolvedSectionScope`], so an operation can report it
    // as the quality refusal it is.
    let unresolved = || {
        UNRESOLVED_SECTIONS.with(|count| count.set(count.get() + 1));
        Err(MathError::ConvergenceFailure { iterations: 0 })
    };
    let gap_passes_band = |minus_disc: f64| {
        let e = minus_disc / (4.0 * a_coeff);
        e / (r2.mul_add(r2, e).sqrt() + r2) > tangent_band
    };
    let firm_at = |round: f64, disc: f64| {
        disc > round && round / (4.0 * a_coeff * disc.sqrt()) <= tolerance / 16.0
    };
    // A dip read about a centre whose rounding is `round`; `Reread` never.
    let read_dip_about = |disc: f64, neighbours: [f64; 2], round: f64| {
        if !neighbours.iter().all(|&n| firm_at(round, n)) || disc > round {
            Dip::Closed
        } else if disc < -round {
            if gap_passes_band(-disc) {
                Dip::Open
            } else {
                Dip::Closed
            }
        } else if gap_passes_band(round) {
            Dip::Unresolved
        } else {
            Dip::Closed
        }
    };
    let read_dip = |disc: f64, neighbours: Option<[f64; 2]>| {
        if disc < -tolerance {
            return Dip::Open;
        }
        let Some(neighbours) = neighbours.filter(|_| !clamp_only) else {
            return Dip::Closed;
        };
        let here = read_dip_about(disc, neighbours, disc_rounding);
        let firm_here = neighbours.iter().all(|&n| firm_at(disc_rounding, n));
        let reread =
            closest.is_some_and(|(_, round)| neighbours.iter().all(|&n| firm_at(round, n)));
        match here {
            Dip::Unresolved if reread => Dip::Reread,
            Dip::Closed if reread && !firm_here && disc <= disc_rounding => Dip::Reread,
            other => other,
        }
    };
    // A reading about the closest points is new: kept only once both of its
    // directions are proved within the bands by the marcher's own
    // qualification (every sample and evaluation on the section, every
    // section point in the bands traced, by a bounded cell subdivision), an
    // empty reading included; refused to the marcher otherwise.
    let qualified_reading = |curves: Vec<IntersectionCurve>| {
        let (Some(_), Some([band_1, band_2])) = (anchor, bands) else {
            return Some(curves);
        };
        // Each band read within the section's conservative extent along
        // its axis (a missing band, that extent): no section point is lost,
        // and the cells the coverage is proved over stay finite.
        let [extent_1, extent_2] = cylinder_section_extent(c1, c2)?;
        let within = |band: Option<(f64, f64)>, (lo, hi): (f64, f64)| {
            band.map_or((lo, hi), |(a, b)| (a.min(b).max(lo), a.max(b).min(hi)))
        };
        // The cells' lookup bucket: no less than the longest step between
        // samples, so a sample's nearest neighbours lie in the buckets
        // beside it.
        let bucket = curves
            .iter()
            .flat_map(|c| {
                c.points
                    .windows(2)
                    .map(|w| (w[1].point - w[0].point).length())
            })
            .fold(0.05 * r1.min(r2), f64::max);
        qualify_bounded_cylinder_section(
            c1,
            c2,
            &curves,
            within(band_1, extent_1),
            within(band_2, extent_2),
            2.0 * bucket,
        )
        .ok()
        .map(|()| curves)
    };
    let along = |v_local: f64| anchor.map_or(v_local, |(_, t1)| t1 + v_local);

    // Sample u from 0 to 2π on cylinder 1. Offset by half a step to avoid
    // landing exactly on crossing points where disc=0 and both curves coincide.
    // This ensures the two algebraic branches have distinct sample endpoints,
    // so the face splitter's wire builder doesn't face 4-way junction ambiguity.
    let n_samples = 128;
    let u_offset = TAU / (n_samples as f64 * 2.0); // half a step

    // The quadratic's coefficients at angle `u` on cylinder 1. `disc >= 0`
    // marks the angular window where cylinder 2 actually reaches cylinder 1.
    let quadratic_about = |u: f64, centre: Option<Vec3>| -> (f64, f64) {
        let (sin_u, cos_u) = u.sin_cos();
        // Radial point on c1 at angle u, height v=0:
        // q = c1.origin + r1*(cos(u)*x1 + sin(u)*y1) - c2.origin
        let (qx, qy, qz) = if let Some(d) = centre {
            // About the anchor: `d` runs from `c2`'s axis to `c1`'s, square
            // to both, so `q` stays the size of the section, not of the
            // placement.
            (
                d.x() + r1 * (cos_u * x1.x() + sin_u * y1.x()),
                d.y() + r1 * (cos_u * x1.y() + sin_u * y1.y()),
                d.z() + r1 * (cos_u * x1.z() + sin_u * y1.z()),
            )
        } else {
            (
                o1.x() + r1 * (cos_u * x1.x() + sin_u * y1.x()) - o2.x(),
                o1.y() + r1 * (cos_u * x1.y() + sin_u * y1.y()) - o2.y(),
                o1.z() + r1 * (cos_u * x1.z() + sin_u * y1.z()) - o2.z(),
            )
        };
        let (b_coeff, c_coeff) = if stable {
            let q = Vec3::new(qx, qy, qz);
            (
                2.0 * q.dot(a1_off_a2),
                q.cross(a2).length_squared() - r2 * r2,
            )
        } else {
            let q_dot_a1 = qx * a1.x() + qy * a1.y() + qz * a1.z();
            let q_dot_a2 = qx * a2.x() + qy * a2.y() + qz * a2.z();
            let q_sq = qx * qx + qy * qy + qz * qz;
            (
                2.0 * (q_dot_a1 - alpha * q_dot_a2),
                q_sq - q_dot_a2 * q_dot_a2 - r2 * r2,
            )
        };
        (b_coeff, b_coeff.fma(b_coeff, -(4.0 * a_coeff * c_coeff)))
    };
    let quadratic_at = |u: f64| quadratic_about(u, anchor.map(|(d, _)| d));
    // Distance of `p` from a cylinder, in closed form.
    let off_cylinder = |c: &CylindricalSurface, p: Point3| {
        let q = p - c.origin();
        let radial = q - c.axis() * q.dot(c.axis());
        (radial.length() - c.radius()).abs()
    };
    let roots_for = |u: f64, (b_coeff, disc): (f64, f64)| -> Option<(f64, f64)> {
        // Clamp tiny negative discriminant (floating-point noise near tangent
        // crossing points where disc → 0) rather than dropping the sample.
        if disc < -Tolerance::new().linear {
            return None;
        }
        let sqrt_disc = disc.max(0.0).sqrt();
        let roots = (
            along((-b_coeff + sqrt_disc) / (2.0 * a_coeff)),
            along((-b_coeff - sqrt_disc) / (2.0 * a_coeff)),
        );
        // The clamp is in `disc` units, which scale with `1 − α²`: nearly
        // parallel axes admit a non-real pair whose clamped double root lies
        // far off cylinder 2. Keep a clamped root only where it lies on it.
        if disc < 0.0 && off_cylinder(c2, c1.evaluate(u, roots.0)) > CYL_CYL_FIT_TARGET {
            return None;
        }
        Some(roots)
    };
    // Whether both roots at `u` lie on cylinder 2 within the fit target. The
    // quadratic loses them to cancellation when the axes are nearly parallel
    // (the roots run to `|v| ~ 1/sin`); a sampled section is then refused.
    let roots_on_partner = |u: f64, (v_plus, v_minus): (f64, f64)| {
        off_cylinder(c2, c1.evaluate(u, v_plus)) <= CYL_CYL_FIT_TARGET
            && off_cylinder(c2, c1.evaluate(u, v_minus)) <= CYL_CYL_FIT_TARGET
    };
    // Bisect for the tangency angle where `disc` changes sign. `u_in` has real
    // roots, `u_out` does not; the returned angle is the branch turning point,
    // where `v_plus == v_minus == -b/2a`.
    // About `centre` where given (a dip read about the axes' closest
    // points), about this reading's origin otherwise.
    let tangency_u = |u_in: f64, u_out: f64, centre: Option<Vec3>| -> f64 {
        let (mut lo, mut hi) = (u_in, u_out);
        for _ in 0..60 {
            let mid = f64::midpoint(lo, hi);
            let disc =
                centre.map_or_else(|| quadratic_at(mid).1, |d| quadratic_about(mid, Some(d)).1);
            if disc >= 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        lo
    };

    #[allow(clippy::cast_precision_loss)]
    let angle = |offset: f64, i: usize| offset + TAU * i as f64 / n_samples as f64;
    let mut samples = Vec::with_capacity(n_samples);
    let mut discs = Vec::with_capacity(n_samples);
    for i in 0..n_samples {
        let u = angle(u_offset, i);
        let quadratic = quadratic_at(u);
        samples.push(roots_for(u, quadratic));
        discs.push(quadratic.1);
    }
    // A shallow external crossing can fit wholly between two grid lines.
    // At angle θ from the common normal pointing towards c2, the ruling
    // misses c2's axis by |d − r1 cos θ|. For |r1 − r2| < d < r1 + r2
    // there is exactly one window, centred on θ = 0. Seed it there when
    // the ordinary grid missed it, retaining the same tip bisections,
    // root checks and oval fit. Leave contact inside the tangency band alone.
    // A clamped double root can lie within the wall target yet far from
    // the section. Only the unclamped sign tells us a ruling reached it.
    // A change of seam can put one true ruling in the same narrow
    // window, surrounded by clamped false tips. Recenter that case too.
    let recovered = signed_distance.abs() > (r1 - r2).abs()
        && r1 + r2 - signed_distance.abs() > tangent_band
        && discs.iter().filter(|&&disc| disc >= 0.0).nth(1).is_none();
    let offset = if recovered {
        let toward = cross * -signed_distance.signum();
        let u = toward.dot(y1).atan2(toward.dot(x1));
        let crest = quadratic_at(u);
        if crest.1 <= disc_rounding {
            return Ok(None);
        }
        // With at most one true sample the half-width cannot exceed
        // one step. Verify both brackets before dropping the old grid.
        samples.fill(None);
        samples[0] = roots_for(u, crest);
        for (i, disc) in discs.iter_mut().enumerate() {
            *disc = quadratic_at(angle(u, i)).1;
        }
        if ![discs[1], discs[n_samples - 1]]
            .iter()
            .all(|&v| v < -disc_rounding)
        {
            return Ok(None);
        }
        u
    } else {
        u_offset
    };
    let u_at = |i: usize| angle(offset, i);
    let step = TAU / n_samples as f64;
    // Inaccurate roots are a refusal (`None`: the marcher decides), never a
    // section: dropping the samples would read as a gap or as no crossing.
    if samples
        .iter()
        .enumerate()
        .any(|(i, roots)| roots.is_some_and(|r| !roots_on_partner(u_at(i), r)))
    {
        return Ok(None);
    }

    // A gap narrower than the grid step can hide between two samples that both
    // have roots: a drill grown to within 1e-3 of internal tangency with a
    // bar leaves the bar's wall over two windows split by 0.028 rad around its
    // top line, against a 0.049 rad step. Read as one window, the two ovals
    // were bridged into one loop 1e-3 off the drill. `disc` is a degree-2
    // trigonometric polynomial in `u`, so a hidden dip shows as a discrete
    // local minimum among the samples; each such minimum is refined over its
    // neighbouring steps, and a dip below the same `-tol` the samples are read
    // by, or one opening a gap wider than the tangency band (`read_dip`),
    // splits the window there. `dip_after[i]` holds the dip's offset past
    // sample `i`, inside `(0, step)`, and the centre it was read about where
    // that is the axes' closest points.
    let disc_at = |u: f64| quadratic_at(u).1;
    let mut dip_after: Vec<Option<(f64, Option<Vec3>)>> = vec![None; n_samples];
    // Samples lying inside a gap that splits their window: their roots are
    // the clamp's, not the section's, and are dropped once every dip is
    // read.
    let mut in_gap: Vec<usize> = Vec::new();
    // Every refined local minimum of `disc`: where the two root branches come
    // closest, and meet when it reaches zero.
    let mut disc_minima: Vec<f64> = Vec::new();
    // The branches meet at `u` when their root points lie within the weld
    // band (see the all-angle fit below).
    let weld_band = 100.0 * Tolerance::new().linear;
    // Whether the two branches at a dip that keeps its roots (`disc` past
    // `round`, read about `centre` where given) cross `c2` deeper than the
    // tangency band (no contact: the tangent-contact gate reads those) and
    // still lie within the fit target of each other: a neck or a pair of
    // loops no fit keeps apart, which the other operand order reads as a
    // gap (`tip` below). Never at scales where `a r₂ (r₁ + r₂)` passes
    // `1e-4`: the branches part by `√(8 r₂ p / a)` past a penetration `p`.
    let pinched = |u: f64, centre: Option<Vec3>, round: f64| {
        if clamp_only {
            return false;
        }
        let (b_coeff, disc) =
            centre.map_or_else(|| quadratic_at(u), |d| quadratic_about(u, Some(d)));
        let e = disc / (4.0 * a_coeff);
        if disc <= round || e >= r2 * r2 || e / (r2 + (r2 * r2 - e).sqrt()) <= tangent_band {
            return false;
        }
        let root = disc.sqrt();
        let on = |signed: f64| {
            let v = (signed - b_coeff) / (2.0 * a_coeff);
            c1.evaluate(u, centre.map_or_else(|| along(v), |_| closest_t1 + v))
        };
        (on(root) - on(-root)).length() <= CYL_CYL_FIT_TARGET
    };
    let branches_meet = |u: f64| {
        let (b_coeff, disc) = quadratic_at(u);
        let root = disc.max(0.0).sqrt();
        let on = |signed: f64| c1.evaluate(u, along((signed - b_coeff) / (2.0 * a_coeff)));
        (on(root) - on(-root)).length() <= weld_band
    };
    // Whether the section about the dip at sample `u_i` (both branches over
    // the steps either side, a double root standing in where `disc` dips
    // below zero) lies wholly to one side of one of a bounded call's bands,
    // clear of it by a margin: twice the longest step between its points,
    // the fit target, the weld band and the points' rounding. The section a
    // face pair keeps lies in both bands, so such a dip is no part of it:
    // a refusal there would refuse a pair whose faces never come near the
    // contact (a bar and a drill trimmed short of where their carriers
    // touch, #2375 review), and the dip is read by the `-tol` clamp, as it
    // always was. Read on 65 angles per branch, about the axes' closest
    // points where this reading has them: a sampled bound, not a proof,
    // whose margin covers the section between its points. An unbounded
    // call, or a band the dip's section enters or comes near, never clears
    // it: the refusal stands.
    let dip_off_bands = |u_i: f64, centre: Option<Vec3>| -> bool {
        const PIECES: usize = 64;
        let Some(bands) = bands else {
            return false;
        };
        let centre = centre.or_else(|| closest.map(|(d, _)| d));
        let mut branches = [
            Vec::with_capacity(PIECES + 1),
            Vec::with_capacity(PIECES + 1),
        ];
        for j in 0..=PIECES {
            let u = (2.0 * step).mul_add(j as f64 / PIECES as f64, u_i - step);
            let (b_coeff, disc) =
                centre.map_or_else(|| quadratic_at(u), |d| quadratic_about(u, Some(d)));
            let root = disc.max(0.0).sqrt();
            for (branch, signed) in branches.iter_mut().zip([root, -root]) {
                let v = (signed - b_coeff) / (2.0 * a_coeff);
                branch.push(c1.evaluate(u, centre.map_or_else(|| along(v), |_| closest_t1 + v)));
            }
        }
        let spread = branches
            .iter()
            .flat_map(|branch| branch.windows(2).map(|w| (w[1] - w[0]).length()))
            .fold(0.0_f64, f64::max);
        let margin = 2.0f64.mul_add(spread, CYL_CYL_FIT_TARGET + weld_band);
        let position = |p: Point3| Vec3::new(p.x(), p.y(), p.z()).length();
        [(c1, bands[0]), (c2, bands[1])]
            .into_iter()
            .any(|(c, band)| {
                band.is_some_and(|(a, b)| {
                    let (lo, hi) = (a.min(b), a.max(b));
                    let side = |p: Point3| {
                        let q = p - c.origin();
                        let v = Vec3::new(q.x(), q.y(), q.z()).dot(c.axis());
                        let slack = (64.0 * f64::EPSILON)
                            .mul_add(position(p) + position(c.origin()), margin);
                        if v < lo - slack {
                            Some(false)
                        } else if v > hi + slack {
                            Some(true)
                        } else {
                            None
                        }
                    };
                    let mut points = branches.iter().flatten().map(|&p| side(p));
                    let Some(Some(first)) = points.next() else {
                        return false;
                    };
                    points.all(|s| s == Some(first))
                })
            })
    };
    for i in 0..n_samples {
        let (prev, next) = ((i + n_samples - 1) % n_samples, (i + 1) % n_samples);
        let has = |j: usize| samples[j].is_some();
        if !has(i) || (has(prev) && discs[prev] < discs[i]) || (has(next) && discs[next] < discs[i])
        {
            continue;
        }
        // Golden-section search for the minimum over the steps either side
        // that keep roots.
        let u_i = u_at(i);
        let bracket = (
            if has(prev) { u_i - step } else { u_i },
            if has(next) { u_i + step } else { u_i },
        );
        let minimum = |disc: &dyn Fn(f64) -> f64| {
            let (mut lo, mut hi) = bracket;
            let ratio = 0.5 * (5.0_f64.sqrt() - 1.0);
            for _ in 0..80 {
                let left = (hi - lo).mul_add(-ratio, hi);
                let right = (hi - lo).mul_add(ratio, lo);
                if disc(left) < disc(right) {
                    hi = right;
                } else {
                    lo = left;
                }
            }
            f64::midpoint(lo, hi)
        };
        let u_first = minimum(&disc_at);
        let mut u_min = u_first;
        disc_minima.push(u_min);
        let neighbours = (has(prev) && has(next)).then(|| [discs[prev], discs[next]]);
        let mut centre = None;
        // Whether the readings below refuse the section at this dip.
        let mut refused = false;
        match read_dip(disc_at(u_min), neighbours) {
            Dip::Open => {}
            Dip::Closed if pinched(u_min, None, disc_rounding) => refused = true,
            Dip::Closed => continue,
            Dip::Unresolved => refused = true,
            Dip::Reread => {
                let Some((d, round)) = closest else {
                    continue;
                };
                let about = |u: f64| quadratic_about(u, Some(d)).1;
                u_min = minimum(&about);
                let neighbours = [about(u_i - step), about(u_i + step)];
                match read_dip_about(about(u_min), neighbours, round) {
                    Dip::Open => centre = Some(d),
                    Dip::Unresolved => refused = true,
                    Dip::Closed | Dip::Reread if pinched(u_min, Some(d), round) => refused = true,
                    Dip::Closed | Dip::Reread => continue,
                }
            }
        }
        // The two windows' ends across the gap: closer than the fit target,
        // no fit keeps the loops apart, and the section is refused.
        if !refused && !clamp_only {
            let tip = |u_in: f64| {
                let u = tangency_u(u_in, u_min, centre);
                let b_coeff =
                    centre.map_or_else(|| quadratic_at(u).0, |d| quadratic_about(u, Some(d)).0);
                let v = -b_coeff / (2.0 * a_coeff);
                c1.evaluate(u, centre.map_or_else(|| along(v), |_| closest_t1 + v))
            };
            refused = (tip(u_i - step) - tip(u_i + step)).length() <= CYL_CYL_FIT_TARGET;
        }
        // A refused dip whose section lies outside a bounded call's band is
        // read by the `-tol` clamp alone, as it always was: open below it,
        // closed otherwise, its samples kept.
        if refused {
            if !dip_off_bands(u_i, centre) {
                return unresolved();
            }
            if disc_at(u_first) >= -tolerance {
                continue;
            }
            // `read_dip` opened it on the clamp: about this reading's own
            // origin, at its own minimum.
            debug_assert!(centre.is_none() && u_min.to_bits() == u_first.to_bits());
        }
        // A sample inside the gap (`disc < 0`, kept by the clamp) bounds no
        // window: the windows either side end at the tangencies bisected
        // from their own samples towards it.
        let inside = centre.map_or(discs[i], |d| quadratic_about(u_i, Some(d)).1);
        if inside < 0.0 && !clamp_only && !refused {
            in_gap.push(i);
        }
        if u_min < u_i {
            dip_after[prev] = Some((u_min - (u_i - step), centre));
        } else if u_min > u_i {
            dip_after[i] = Some((u_min - u_i, centre));
        }
    }
    for i in in_gap {
        samples[i] = None;
    }

    // Largest distance of a fitted curve from either cylinder: at its fit
    // points and between them (eight probes per point interval).
    let fit_deviation = |curve: &crate::nurbs::curve::NurbsCurve, pts: &[Point3]| {
        use crate::traits::ParametricCurve;
        let at_points = pts
            .iter()
            .map(|&p| off_cylinder(c1, p).max(off_cylinder(c2, p)))
            .fold(0.0_f64, f64::max);
        let (t0, t1) = ParametricCurve::domain(curve);
        let probes = 8 * pts.len();
        (0..=probes)
            .map(|i| {
                let t = (t1 - t0).mul_add(i as f64 / probes as f64, t0);
                let p = ParametricCurve::evaluate(curve, t);
                off_cylinder(c1, p).max(off_cylinder(c2, p))
            })
            .fold(at_points, f64::max)
    };
    // A reading about the closest points is new: it is the reading the pair
    // has placed at its section, which near tangency a fit can keep within
    // the target of both walls while missing the section itself by far more
    // (a hole lowered `1e-10` under a round's crest, 1.2e-3). Its fits are
    // read denser while their probes inside both bands (widened by the weld
    // band) miss the section itself ([`cylinder_section_distance_bound`]),
    // and refused when a root does: `Ok(())`, or `Err(at_points)`, whether a
    // fit point (a root, which no denser grid reads better) is off. Only a
    // guide for anchored readings, which must pass `qualified_reading`.
    // Apply the same section-distance test to a recovered shallow oval,
    // where the wall normals are nearly opposite throughout.
    let held = |curve: &crate::nurbs::curve::NurbsCurve, pts: &[Point3]| {
        use crate::traits::ParametricCurve;
        if anchor.is_none() && !recovered {
            return Ok(());
        }
        let bands = bands.unwrap_or([None, None]);
        let weld = 100.0 * Tolerance::new().linear;
        let in_band = |c: &CylindricalSurface, band: Option<(f64, f64)>, p: Point3| {
            band.is_none_or(|(lo, hi)| {
                let q = p - c.origin();
                let v = Vec3::new(q.x(), q.y(), q.z()).dot(c.axis());
                v >= lo.min(hi) - weld && v <= lo.max(hi) + weld
            })
        };
        let within = |p: Point3| {
            !(in_band(c1, bands[0], p) && in_band(c2, bands[1], p))
                || cylinder_section_distance_bound(c1, c2, p)
                    .is_some_and(|d| d <= CYL_CYL_FIT_TARGET)
        };
        if !pts.iter().all(|&p| within(p)) {
            return Err(true);
        }
        let (t0, t1) = ParametricCurve::domain(curve);
        let probes = 8 * pts.len();
        (0..=probes)
            .all(|i| {
                within(ParametricCurve::evaluate(
                    curve,
                    (t1 - t0).mul_add(i as f64 / probes as f64, t0),
                ))
            })
            .then_some(())
            .ok_or(false)
    };
    let fit_points = |pts: &[Point3]| -> Vec<IntersectionPoint> {
        pts.iter()
            .map(|&p| {
                let (u1, v1) = c1.project_point(p);
                let (u2, v2) = c2.project_point(p);
                IntersectionPoint {
                    point: p,
                    param1: (u1, v1),
                    param2: (u2, v2),
                }
            })
            .collect()
    };

    let mut curves = Vec::new();

    if samples.iter().all(Option::is_some) && dip_after.iter().all(Option::is_none) {
        // Cylinder 2 reaches every angle of cylinder 1 (equal radii, or an
        // axis separation small enough that the sweep never leaves it): the two
        // algebraic branches are each a closed loop over the full period.
        // Phase FF intercepts the exact equal-radius perpendicular case via
        // `exact_cylinder_cylinder` and splits its figure-eight seam at the
        // pinch points before weaving. This sampled branch remains the generic
        // path for every other all-angle cylinder pair.
        //
        // Each branch is fitted through exact roots at evenly spaced angles,
        // doubling the count until the fit lies within `CYL_CYL_FIT_TARGET` of
        // both cylinders, on chord-length parameters (`Direct`) or on the
        // angles themselves (`Stable`). Every grid keeps the half-step offset: the doubled
        // grid would otherwise land on the frame's quarter angles, where a
        // primitive keeps its seam and a partner's crossing (a bore's seam
        // sample became a knot that a pave split 2e-16 away from).
        // Where the two branches meet (a `disc` minimum whose root points lie
        // within the weld band) the walls are tangent, so distance from them
        // no longer bounds distance from the section, and the ordered roots
        // swap branches through a corner that a single fit rounds: with equal
        // radii and crossing axes it stayed 6.9e-7 from both walls but 2.8e-3
        // from each crossing. The stable form never qualifies such a section.
        // The direct form keeps the reading every operation has been built
        // on: a section through a meeting point is a pinched face (a drill
        // grown to internal tangency with a bar, a hole touching a fillet's
        // cylinder), which the builder does not yet carry through, and the
        // rounded fit is what those cuts were qualified with.
        if stable && disc_minima.iter().any(|&u_m| branches_meet(u_m)) {
            return Ok(None);
        }
        let mut density = n_samples;
        loop {
            // Every angle must keep its roots on the finer grid too: one
            // without them is a gap the coarse grid missed, and the branches
            // are not closed loops.
            let Some(roots): Option<Vec<(f64, (f64, f64))>> = (0..density)
                .map(|i| {
                    let u = TAU * (i as f64 + 0.5) / density as f64;
                    roots_for(u, quadratic_at(u))
                        .filter(|&r| roots_on_partner(u, r))
                        .map(|r| (u, r))
                })
                .collect()
            else {
                return Ok(None);
            };
            let branch = |plus: bool| -> Vec<Point3> {
                let mut pts: Vec<Point3> = roots
                    .iter()
                    .map(|&(u, (v_plus, v_minus))| {
                        c1.evaluate(u, if plus { v_plus } else { v_minus })
                    })
                    .collect();
                // Explicitly close the curve by copying the first point (exact
                // match avoids near-zero chord length in NURBS interpolation).
                pts.push(pts[0]);
                pts
            };
            let params: Vec<f64> = (0..=density).map(|k| k as f64 / density as f64).collect();
            let mut fitted: Vec<(Vec<Point3>, crate::nurbs::curve::NurbsCurve)> =
                Vec::with_capacity(2);
            for pts in [branch(true), branch(false)] {
                // Both branches or none: a section missing one is not a
                // partial success.
                let fitted_curve = if stable {
                    crate::nurbs::fitting::interpolate_with_params(&pts, 3, &params)
                } else {
                    interpolate(&pts, 3)
                };
                let Ok(curve) = fitted_curve else {
                    return Ok(None);
                };
                fitted.push((pts, curve));
            }
            let worst = fitted
                .iter()
                .map(|(pts, curve)| fit_deviation(curve, pts))
                .fold(0.0_f64, f64::max);
            if worst > CYL_CYL_FIT_TARGET && density >= CYL_CYL_MAX_SAMPLES {
                // The ceiling never admits an over-target fit.
                return Ok(None);
            }
            if worst <= CYL_CYL_FIT_TARGET {
                // A root off the section is a refusal, a fit off it between
                // roots reads denser.
                match fitted
                    .iter()
                    .map(|(pts, curve)| held(curve, pts))
                    .find(Result::is_err)
                {
                    Some(Err(true)) => return Ok(None),
                    Some(_) if density >= CYL_CYL_MAX_SAMPLES => return Ok(None),
                    Some(_) => {
                        density *= 2;
                        continue;
                    }
                    None => {}
                }
                for (pts, curve) in fitted {
                    curves.push(IntersectionCurve {
                        curve,
                        points: fit_points(&pts),
                    });
                }
                return Ok(qualified_reading(curves));
            }
            density *= 2;
        }
    }

    // Otherwise the roots exist only over one or more angular WINDOWS — a
    // narrow bore breaking out of a wide shaft reaches the shaft wall near two
    // opposed angles and nowhere else. Concatenating the surviving samples into
    // one loop (the historical behaviour) chords straight across each gap, and
    // the interpolated curve dives through the cylinder's interior: a 1 mm bore
    // through a 3 mm shaft produced a breakout "circle" reaching radius 0.18.
    // Emit one loop PER WINDOW instead. Within a window the two branches meet
    // at the tangency angles bounding it (where `disc = 0`, so
    // `v_plus == v_minus`), so the window's real breakout is the single closed
    // oval: plus-branch out, minus-branch back.
    if samples.iter().all(Option::is_none) {
        return Ok(qualified_reading(curves));
    }
    // Rotate so index 0 starts a window, making each window contiguous despite
    // the period wrap. A window starts after a sample without roots or after
    // a hidden dip.
    let start = (0..n_samples)
        .find(|&i| {
            let prev = (i + n_samples - 1) % n_samples;
            samples[i].is_some() && (samples[prev].is_none() || dip_after[prev].is_some())
        })
        .unwrap_or(0);
    let mut i = 0;
    while i < n_samples {
        let idx = (start + i) % n_samples;
        if samples[idx].is_none() {
            i += 1;
            continue;
        }
        // Measure this contiguous window on the 128-angle grid, up to the next
        // sample without roots or hidden dip.
        let first_u = u_at(idx);
        let opening_dip = dip_after[(idx + n_samples - 1) % n_samples];
        let mut count = 0;
        let mut closing_dip = None;
        while i < n_samples && samples[(start + i) % n_samples].is_some() {
            closing_dip = dip_after[(start + i) % n_samples];
            count += 1;
            i += 1;
            if closing_dip.is_some() {
                break;
            }
        }
        let last_u = first_u + step * (count - 1) as f64;
        // The bisection's outer end is the dip itself when one bounds the
        // window (`disc < 0` there), else the neighbouring sample.
        let u_open = tangency_u(
            first_u,
            first_u - step + opening_dip.map_or(0.0, |(at, _)| at),
            opening_dip.and_then(|(_, centre)| centre),
        );
        let u_close = tangency_u(
            last_u,
            last_u + closing_dip.map_or(step, |(at, _)| at),
            closing_dip.and_then(|(_, centre)| centre),
        );
        // Sample the oval by `θ` with `u = mid − half·cos θ`: `θ = 0` and `π`
        // are the two tangencies, where `v` has a square-root turn in `u`.
        // There `disc ∝ sin²θ`, so `sign(sin θ)·√disc` is smooth in `θ`
        // and an even `θ` grid resolves the turn the even `u` grid cut off
        // (a narrow cutter's oval missed both walls by up to 2e-2). The oval
        // still starts at the opening tangency and runs plus-branch out,
        // minus-branch back.
        let (mid, half) = (f64::midpoint(u_open, u_close), 0.5 * (u_close - u_open));
        let oval_point = |theta: f64| {
            let (sin_t, cos_t) = theta.sin_cos();
            let u = half.mul_add(-cos_t, mid);
            let (b_coeff, disc) = quadratic_at(u);
            let root = disc.max(0.0).sqrt().copysign(sin_t);
            c1.evaluate(u, along((root - b_coeff) / (2.0 * a_coeff)))
        };
        // Uniform `θ` parameters: the interpolant follows the smooth `θ`
        // parameterization rather than chord length, and the density grows
        // until the oval lies within `CYL_CYL_FIT_TARGET` of both cylinders.
        // The count stays `2 mod 4`, so `θ = π/2` and `3π/2` are never fit
        // parameters (knots). There the oval reaches the partner's generator
        // through its extreme height, and when the axes meet that generator
        // is where a primitive cylinder turned onto its side keeps its seam:
        // the wall's chart certificate then exhausted its pair budget on the
        // pieces meeting at a seam crossing exactly on a knot (the B7
        // split-loop control and the oblique tunnel crossing failed on a
        // 128-knot oval and passed on 130). `θ = 0` and `π`, the
        // tangencies, stay samples.
        // A meeting of the branches inside the window is a corner of the oval:
        // as for the all-angle branches, the stable form refuses it.
        if stable
            && disc_minima.iter().any(|&u_m| {
                let w = u_open + (u_m - u_open).rem_euclid(TAU);
                w > u_open && w < u_close && branches_meet(u_m)
            })
        {
            return Ok(None);
        }
        let mut density = n_samples + 2;
        loop {
            let params: Vec<f64> = (0..=density).map(|k| k as f64 / density as f64).collect();
            let mut pts: Vec<Point3> = params[..density]
                .iter()
                .map(|&f| oval_point(TAU * f))
                .collect();
            pts.push(pts[0]);
            let Ok(curve) = crate::nurbs::fitting::interpolate_with_params(&pts, 3, &params) else {
                return Ok(None);
            };
            let worst = fit_deviation(&curve, &pts);
            // As for the all-angle branches: a root off the section refused.
            let section = if worst <= CYL_CYL_FIT_TARGET {
                held(&curve, &pts)
            } else {
                Err(false)
            };
            if section == Err(true) {
                return Ok(None);
            }
            if section.is_ok() {
                curves.push(IntersectionCurve {
                    curve,
                    points: fit_points(&pts),
                });
                break;
            }
            if density >= CYL_CYL_MAX_SAMPLES {
                // The ceiling never admits an over-target oval, and the other
                // windows' ovals are no section without it.
                return Ok(None);
            }
            density = 2 * density - 2;
        }
    }

    Ok(qualified_reading(curves))
}

/// Algebraic cone-cylinder intersection for PARALLEL (or antiparallel) axes.
///
/// When the axes are parallel, every plane perpendicular to them cuts the cone
/// in a circle of radius `rho = v * cos(half_angle)` about a FIXED centre and
/// the cylinder in a circle of radius `R` about a second FIXED centre, so the
/// axis separation `d` is constant in `v`. Two coplanar circles meet at
/// `u = phi0 +/- acos((d^2 + rho^2 - R^2) / (2*d*rho))`, giving two branches
/// parameterised exactly by the cone's own `v`. The branches exist only where
/// `rho` lies in `[|d - R|, d + R]`, which bounds the curve naturally.
///
/// This replaces the general grid-seeded marcher for the configuration, which
/// mis-handles it badly: seeds are accepted anywhere within half the surface
/// diagonal of the partner, the march-result dedup only consumes seeds the
/// traced polyline passes near, and the survivors are dozens of overlapping
/// partial traces of the same curve. Those fragments carry no usable in-face
/// span, so a cone corner-round crossed by a boss cylinder never splits (a
/// counterbore/countersink meeting a pad — the gridfinity lightweight base).
///
/// Returns `None` (defer to the caller's other paths) when the axes are not
/// parallel, or when they are coaxial — a coaxial pair degenerates to shared
/// circles, which [`exact_cone_cylinder`] emits exactly and phase FF calls
/// directly. Note that `intersect_analytic_analytic_bounded` does NOT consult
/// `exact_cone_cylinder`, so a coaxial pair reaching this path through that
/// caller falls through to the marcher; only the FF path gets the exact circles.
// Result-wrapped to match the other `try_algebraic_intersection` arms' shape.
#[allow(clippy::unnecessary_wraps)]
fn algebraic_parallel_cone_cylinder(
    cone: &ConicalSurface,
    cyl: &CylindricalSurface,
    v_range_cone: Option<(f64, f64)>,
    v_range_cyl: Option<(f64, f64)>,
) -> Result<Option<Vec<IntersectionCurve>>, MathError> {
    let axis = cone.axis();
    // A dot-product comparison loses the first-order angular error near 1.0:
    // an axis tilted by 1e-5 radians still has a dot product within 1e-10 of
    // one.  This construction requires the axes themselves to be parallel, so
    // classify their angular separation directly.
    if axis.cross(cyl.axis()).length() > Tolerance::new().angular {
        return Ok(None); // Skew/oblique — general marcher.
    }

    let apex = cone.apex();
    let delta = cyl.origin() - apex;
    let along = delta.dot(axis);
    let perp = delta - axis * along;
    let d = perp.length();
    if d < 1e-9 {
        return Ok(None); // Coaxial — `exact_cone_cylinder` owns this.
    }

    let (e1, e2) = (cone.x_axis(), cone.y_axis());
    let phi0 = perp.dot(e2).atan2(perp.dot(e1));

    let (sin_t, cos_t) = cone.half_angle().sin_cos();
    if cos_t < 1e-12 || sin_t < 1e-12 {
        return Ok(None);
    }
    let r = cyl.radius();

    // Branch existence: |d - R| <= rho <= d + R, with rho = v * cos(half_angle).
    let mut v_min = (d - r).abs() / cos_t;
    let mut v_max = (d + r) / cos_t;
    if v_max <= v_min {
        return Ok(Some(vec![]));
    }

    // Narrow the sampled span to the faces' own extents so the fixed sample
    // budget resolves the in-face part of the curve rather than spreading over
    // a loop that mostly lies off both patches. A face's crossing can be a
    // fraction of a degree of the cone's sweep (the corner-round case above),
    // and an unnarrowed sampling puts fewer than one sample across it.
    let mut lo = v_min;
    let mut hi = v_max;
    // Clip EXACTLY to the hints, not to a padded window: an endpoint that lands
    // exactly on the face's own v-limit lies ON that boundary rim, so the
    // downstream pave machinery anchors it to the rim edge instead of leaving
    // the section dangling just past the face.
    if let Some((a, b)) = v_range_cone {
        let (a, b) = if a <= b { (a, b) } else { (b, a) };
        lo = lo.max(a);
        hi = hi.min(b);
    }
    if let Some((a, b)) = v_range_cyl {
        // The cylinder's v is a signed distance along its axis from its origin;
        // convert both ends to the cone's v via the shared axial direction.
        let flip = cyl.axis().dot(axis);
        let to_cone_v = |cv: f64| (along + cv * flip) / sin_t;
        let (a, b) = (to_cone_v(a), to_cone_v(b));
        let (a, b) = if a <= b { (a, b) } else { (b, a) };
        lo = lo.max(a);
        hi = hi.min(b);
    }
    v_min = lo.max(v_min);
    v_max = hi.min(v_max);
    if v_max - v_min <= 1e-12 {
        return Ok(Some(vec![]));
    }

    let n_samples = 128;
    let mut plus: Vec<Point3> = Vec::with_capacity(n_samples + 1);
    let mut minus: Vec<Point3> = Vec::with_capacity(n_samples + 1);
    #[allow(clippy::cast_precision_loss)]
    for i in 0..=n_samples {
        let v = v_min + (v_max - v_min) * (i as f64) / (n_samples as f64);
        let rho = v * cos_t;
        if rho < 1e-12 {
            // The apex. `cos_alpha` has rho in its denominator, so it is only
            // meaningful in the limit: it tends to 0 (alpha -> pi/2) when the
            // cylinder passes exactly through the apex (d == R), and diverges
            // otherwise — where the clamp would manufacture a spurious alpha of
            // 0 or pi. So keep the apex only in the d == R case, where it is a
            // genuine point of the intersection and the shared endpoint at
            // which the two branches meet.
            if (d - r).abs() < 1e-12 {
                let apex = cone.evaluate(phi0, v);
                plus.push(apex);
                minus.push(apex);
            }
            continue;
        }
        let cos_alpha = ((d * d + rho * rho - r * r) / (2.0 * d * rho)).clamp(-1.0, 1.0);
        let alpha = cos_alpha.acos();
        plus.push(cone.evaluate(phi0 + alpha, v));
        minus.push(cone.evaluate(phi0 - alpha, v));
    }

    let mut curves = Vec::new();
    for pts in [&plus, &minus] {
        // Fewer than four samples in range means this branch does not cross the
        // bounded region at all (the other branch may still).
        if pts.len() < 4 {
            continue;
        }
        let ipts: Vec<IntersectionPoint> = pts
            .iter()
            .map(|&p| IntersectionPoint {
                point: p,
                param1: cone.project_point(p),
                param2: cyl.project_point(p),
            })
            .collect();
        let degree = 3.min(pts.len() - 1);
        match interpolate(pts, degree) {
            Ok(curve) => curves.push(IntersectionCurve {
                curve,
                points: ipts,
            }),
            // Emitting only the branch that happened to fit would starve the
            // section chain of exactly the piece this path exists to supply —
            // the same silent half-answer the marcher's fragments produced.
            // Defer the whole pair to the caller's other paths instead.
            Err(_) => return Ok(None),
        }
    }

    Ok(Some(curves))
}

/// Algebraic sphere-sphere intersection.
///
/// Two spheres intersect in a circle lying in the radical plane.
/// The radical plane is perpendicular to the line connecting the centers,
/// at a distance d1 from center1 where:
///   d1 = (D² + R1² - R2²) / (2D)
/// and D is the distance between centers.
fn algebraic_sphere_sphere(
    s1: &SphericalSurface,
    s2: &SphericalSurface,
) -> Result<Vec<IntersectionCurve>, MathError> {
    let c1 = s1.center();
    let c2 = s2.center();
    let r1 = s1.radius();
    let r2 = s2.radius();

    let delta = c2 - c1;
    let d_sq = delta.x() * delta.x() + delta.y() * delta.y() + delta.z() * delta.z();
    let d = d_sq.sqrt();

    if d < 1e-12 {
        // Concentric spheres: no intersection (unless same radius → degenerate).
        return Ok(vec![]);
    }

    // Check separation conditions.
    if d > r1 + r2 + 1e-10 {
        return Ok(vec![]); // Too far apart
    }
    if d + r2.min(r1) + 1e-10 < r1.max(r2) {
        return Ok(vec![]); // One inside the other
    }

    // Distance from c1 to the radical plane along the center line.
    let d1 = (d_sq + r1 * r1 - r2 * r2) / (2.0 * d);

    // Radius of the intersection circle.
    let r_circle_sq = r1 * r1 - d1 * d1;
    if r_circle_sq < 0.0 {
        // Tangent or no intersection (numerical noise).
        if r_circle_sq > -1e-10 {
            // Tangent: single point.
            let axis = Vec3::new(delta.x() / d, delta.y() / d, delta.z() / d);
            let tangent_pt = Point3::new(
                c1.x() + axis.x() * d1,
                c1.y() + axis.y() * d1,
                c1.z() + axis.z() * d1,
            );
            let ipt = IntersectionPoint {
                point: tangent_pt,
                param1: (0.0, 0.0),
                param2: (0.0, 0.0),
            };
            // Single-point "curve" — not very useful but correct.
            return Ok(vec![IntersectionCurve {
                curve: interpolate(&[tangent_pt, tangent_pt], 1)?,
                points: vec![ipt],
            }]);
        }
        return Ok(vec![]);
    }

    let r_circle = r_circle_sq.sqrt();
    let axis = Vec3::new(delta.x() / d, delta.y() / d, delta.z() / d);
    let center = Point3::new(
        c1.x() + axis.x() * d1,
        c1.y() + axis.y() * d1,
        c1.z() + axis.z() * d1,
    );

    // Build a reference frame for the circle.
    let basis = Frame3::from_normal(center, axis)?;
    let u_dir = basis.x;
    let v_dir = basis.y;

    // Sample the circle for the IntersectionCurve representation.
    let n_samples = 33; // Odd for symmetry
    let mut points = Vec::with_capacity(n_samples);
    let mut positions = Vec::with_capacity(n_samples);
    #[allow(clippy::cast_precision_loss)]
    for i in 0..n_samples {
        let theta = TAU * i as f64 / (n_samples - 1) as f64;
        let (sin_t, cos_t) = theta.sin_cos();
        let pt = Point3::new(
            center.x() + (u_dir.x() * cos_t + v_dir.x() * sin_t) * r_circle,
            center.y() + (u_dir.y() * cos_t + v_dir.y() * sin_t) * r_circle,
            center.z() + (u_dir.z() * cos_t + v_dir.z() * sin_t) * r_circle,
        );
        positions.push(pt);
        points.push(IntersectionPoint {
            point: pt,
            param1: (0.0, 0.0),
            param2: (0.0, 0.0),
        });
    }

    let degree = 3.min(positions.len() - 1);
    let curve = interpolate(&positions, degree)?;

    Ok(vec![IntersectionCurve { curve, points }])
}

#[cfg(test)]
thread_local! {
    /// Corrections run on this thread, so tests can bound a march's work.
    pub(crate) static CORRECTOR_CALLS: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
}

/// Newton correction: project a point back onto the intersection curve
/// of two analytic surfaces. Solves the 3×3 system:
///   δ · na = -da  (eliminate distance to surface A)
///   δ · nb = -db  (eliminate distance to surface B)
///   δ · t  = 0    (minimal correction, perpendicular to tangent)
#[allow(clippy::too_many_arguments)]
fn correct_to_intersection(
    a: &AnalyticSurface<'_>,
    b: &AnalyticSurface<'_>,
    surf_a: &dyn Fn(f64, f64) -> Point3,
    norm_a: &dyn Fn(f64, f64) -> Vec3,
    surf_b: &dyn Fn(f64, f64) -> Point3,
    norm_b: &dyn Fn(f64, f64) -> Vec3,
    point: Point3,
    u_range_a: (f64, f64),
    v_range_a: (f64, f64),
    u_range_b: (f64, f64),
    v_range_b: (f64, f64),
    max_iters: usize,
) -> Point3 {
    #[cfg(test)]
    CORRECTOR_CALLS.with(|c| c.set(c.get() + 1));
    let mut p = point;
    for _ in 0..max_iters {
        let (ua, va) = project_analytic(a, p, u_range_a, v_range_a);
        let (ub, vb) = project_analytic(b, p, u_range_b, v_range_b);
        let pa = surf_a(ua, va);
        let pb = surf_b(ub, vb);
        let na = norm_a(ua, va);
        let nb = norm_b(ub, vb);
        let pv = Vec3::new(p.x(), p.y(), p.z());

        let da = (pv - Vec3::new(pa.x(), pa.y(), pa.z())).dot(na);
        let db = (pv - Vec3::new(pb.x(), pb.y(), pb.z())).dot(nb);

        if da.abs() < CORRECTOR_STOP && db.abs() < CORRECTOR_STOP {
            break;
        }

        let t = na.cross(nb);
        let t_len = t.length();
        if t_len < 1e-10 {
            // Surfaces are tangent — fall back to midpoint.
            return Point3::new(
                (pa.x() + pb.x()) * 0.5,
                (pa.y() + pb.y()) * 0.5,
                (pa.z() + pb.z()) * 0.5,
            );
        }
        let t_hat = t * (1.0 / t_len);

        // Solve [na; nb; t_hat] · δ = [-da, -db, 0] via Cramer's rule.
        let det = na.x() * (nb.y() * t_hat.z() - nb.z() * t_hat.y())
            - na.y() * (nb.x() * t_hat.z() - nb.z() * t_hat.x())
            + na.z() * (nb.x() * t_hat.y() - nb.y() * t_hat.x());
        if det.abs() < 1e-15 {
            return Point3::new(
                (pa.x() + pb.x()) * 0.5,
                (pa.y() + pb.y()) * 0.5,
                (pa.z() + pb.z()) * 0.5,
            );
        }
        let inv = 1.0 / det;
        // Cramer's rule: replace each column of A with rhs = (-da, -db, 0).
        let dx = inv
            * (-da * (nb.y() * t_hat.z() - nb.z() * t_hat.y())
                + db * (na.y() * t_hat.z() - na.z() * t_hat.y()));
        let dy = inv
            * (da * (nb.x() * t_hat.z() - nb.z() * t_hat.x())
                - db * (na.x() * t_hat.z() - na.z() * t_hat.x()));
        let dz = inv
            * (-da * (nb.x() * t_hat.y() - nb.y() * t_hat.x())
                + db * (na.x() * t_hat.y() - na.y() * t_hat.x()));
        let candidate = Point3::new(p.x() + dx, p.y() + dy, p.z() + dz);

        // Divergence guard: if the correction moves farther from both
        // surfaces, abandon Newton and return the best point so far.
        let (uc, vc) = project_analytic(a, candidate, u_range_a, v_range_a);
        let (ud, vd) = project_analytic(b, candidate, u_range_b, v_range_b);
        let pc_a = surf_a(uc, vc);
        let pc_b = surf_b(ud, vd);
        let cv = Vec3::new(candidate.x(), candidate.y(), candidate.z());
        let da_new = (cv - Vec3::new(pc_a.x(), pc_a.y(), pc_a.z()))
            .dot(norm_a(uc, vc))
            .abs();
        let db_new = (cv - Vec3::new(pc_b.x(), pc_b.y(), pc_b.z()))
            .dot(norm_b(ud, vd))
            .abs();
        if da_new > da.abs() && db_new > db.abs() {
            return p;
        }

        p = candidate;
    }
    p
}

/// Whether a marched trace between `s` (with its `v` band and that band's
/// provenance) and `t` lands its band exits exactly on the band edge.
///
/// Band exits land exactly on the band edge for a cone against a cylinder
/// (crossing axes; a coaxial pair is solved exactly before marching) when
/// either one's band is a full-turn RIM BAND ([`BandCoverage::Rims`]: the
/// face is the whole band between its two end parallels, bounded only by
/// them and a seam, as a frustum or a cylinder side). A trace leaving that
/// band leaves the face through a rim, where the cap plane's section
/// through the same rim point ends too. A step-short end there was up to a
/// whole step off the rim (0.38 on a frustum collar over a pipe, `R12→R8`
/// against `R15`), which no weld closes: the section dangled, the face
/// split kept no loop and the exact boolean was refused.
///
/// Otherwise they land exactly on the band edge only for a torus against a
/// frustum or cylinder WALL whose exits are all rim crossings:
/// - a FULL-TUBE torus — the family whose wall arcs must chain with
///   cap-plane sections at exact rim crossings (B39). With the torus band
///   spanning the whole tube, the trace can only leave through the wall's
///   band, i.e. at a rim;
/// - a full-turn RIM BAND ([`BandCoverage::Rims`]: a round on a boss's
///   rim, met by a hole's wall). Its band edges are its two rim circles all
///   the way round, so a trace leaving through them lands inside a rim edge,
///   where the cap plane's and the boss wall's sections through the same
///   rim point end too. A step-short end there is up to a whole step off
///   the rim (0.1 on a 2 mm round), which no weld closes: the section
///   dangles and the round's partition fails.
///
/// Every other marched pair keeps its trace ending at the last in-band
/// sample: their downstream consumers are calibrated to that end. Measured:
/// - an exact end on the rim crossing of two coplanar frustum caps
///   misbuilds the tapered-feet fuse (cone × cone);
/// - exact ends of sphere × corner-round traces that run off the sphere
///   patch survive the in-both restriction and weave an X across the round
///   (hammer-holder opening replay);
/// - a torus FILLET patch (a partial tube band) against a fillet cylinder:
///   the hammer holder's shifted intersect takes 12 such exits, 10 of them
///   through the torus patch's own band edge, landing on patch-boundary
///   corners. Natively the result closes; on wasm32, whose libm rounds
///   differently, the same exits leave 4 free edges and the exact boolean
///   refuses (WASM smoke, 2026-09-24). Step-short ends there are absorbed by
///   the EF paves and junction snapping the fillet patches were built with.
///
/// The torus side's coverage must be PROVED. A band of a whole turn can
/// also be a certified partial band straddling the projection's wrap, or
/// the conservative band of an uncertified face; both are partial patches
/// whose exits would land on patch-boundary corners, so a
/// [`BandCoverage::Bounded`] hint never qualifies, whatever its width. A
/// fillet patch's corners are what a [`BandCoverage::Rims`] proof rules
/// out: its band is a proper sub-band whose ends are rims all the way round.
fn exits_land_on_rims(
    s: &AnalyticSurface<'_>,
    s_v: (f64, f64),
    coverage: BandCoverage,
    t: &AnalyticSurface<'_>,
) -> bool {
    let whole_width = s_v.1 - s_v.0 >= TAU - 1e-9;
    // A `WholeTube` proof still needs the whole-turn range it was given:
    // a narrower range would stop traces at the torus band, not the wall's.
    let proved = match coverage {
        BandCoverage::FromWidth | BandCoverage::WholeTube => whole_width,
        BandCoverage::Rims => !whole_width,
        BandCoverage::Bounded => false,
    };
    match (s, t) {
        (AnalyticSurface::Torus(_), AnalyticSurface::Cone(_) | AnalyticSurface::Cylinder(_)) => {
            proved
        }
        (AnalyticSurface::Cone(_), AnalyticSurface::Cylinder(_))
        | (AnalyticSurface::Cylinder(_), AnalyticSurface::Cone(_)) => {
            coverage == BandCoverage::Rims
        }
        _ => false,
    }
}

/// March along the intersection of two surfaces from a seed point.
///
/// Uses the cross product of surface normals as the tangent direction
/// and projects back onto both surfaces using analytical projection
/// (for cylinders/spheres) or grid search (fallback).
#[allow(clippy::too_many_arguments)]
fn march_analytic_intersection(
    a: &AnalyticSurface<'_>,
    b: &AnalyticSurface<'_>,
    surf_a: &dyn Fn(f64, f64) -> Point3,
    norm_a: &dyn Fn(f64, f64) -> Vec3,
    surf_b: &dyn Fn(f64, f64) -> Point3,
    norm_b: &dyn Fn(f64, f64) -> Vec3,
    seed: Point3,
    u_range_a: (f64, f64),
    v_range_a: (f64, f64),
    u_range_b: (f64, f64),
    v_range_b: (f64, f64),
    initial_step: f64,
    u_periodic_a: bool,
    u_periodic_b: bool,
    bisect_exits: bool,
) -> Result<Vec<Point3>, MathError> {
    let seed = correct_to_intersection(
        a, b, surf_a, norm_a, surf_b, norm_b, seed, u_range_a, v_range_a, u_range_b, v_range_b, 20,
    );
    let max_steps = 500;
    let h_min = 1e-6;
    let h_max = initial_step * MAX_STEP_RATIO;
    // A step whose end turns the section's oriented tangent by more than
    // this is rejected and retried at half the step.
    let max_turn_cos = 45.0_f64.to_radians().cos();
    // Angular thresholds for curvature-adaptive stepping.
    let max_angle = 10.0_f64.to_radians();
    let min_angle = 2.0_f64.to_radians();
    // `bisect_exits`: see `exits_land_on_rims` for the families whose band
    // exits land exactly on the band edge.

    // March forward from seed, collecting points.
    let mut forward = Vec::new();
    // March backward from seed, collecting points (reversed at end).
    let mut backward = Vec::new();

    for (direction, points) in [(1.0_f64, &mut forward), (-1.0_f64, &mut backward)] {
        let mut current = seed;
        let mut h = initial_step;
        let mut prev_tangent: Option<Vec3> = None;
        let mut departure: Option<Vec3> = None;
        let mut reached_end = false;

        for _ in 0..max_steps {
            let (ua, va) = project_analytic(a, current, u_range_a, v_range_a);
            let (ub, vb) = project_analytic(b, current, u_range_b, v_range_b);

            let na = norm_a(ua, va);
            let nb = norm_b(ub, vb);

            let tangent = na.cross(nb);
            let t_len = tangent.length();
            if t_len < 1e-10 {
                reached_end = true;
                break;
            }
            let t_dir = tangent * (direction / t_len);
            let departure = *departure.get_or_insert(t_dir);

            // Curvature-adaptive step: check angular deviation from previous tangent.
            if let Some(prev_t) = prev_tangent {
                let cos_angle = prev_t.dot(t_dir).clamp(-1.0, 1.0);
                let angle = cos_angle.acos();
                if angle > max_angle && h > h_min {
                    h = (h * 0.5).max(h_min);
                } else if angle < min_angle {
                    h = (h * 2.0).min(h_max);
                }
            }
            prev_tangent = Some(t_dir);

            // Predict a step along the tangent, correct it onto the section,
            // and keep it only if the section runs on the same way there.
            // Where two loops nearly touch, their facing arcs run opposite
            // ways (the oriented tangent `na x nb` flips across the gap), so
            // a step that lands on the other loop turns the tangent by up to
            // half a turn: round a 0.3 torus tube under a sphere 1 degree off
            // tangent, a step grown to 0.2 slid from one loop onto the other
            // 0.04 away and circled it for 500 steps. Halve and predict
            // again. A step far longer than a small loop can also correct
            // back behind where it started, onto the same arc with the
            // tangent unturned: round a 1.9e-4 torus tube under a 0.18
            // sphere, the first steps (4e-3 and 8e-3) landed behind the seed
            // and the trace doubled back over its first arm, so the fitted
            // loop missed a seed on that arm and the loop was marched twice.
            // A step whose chord runs over 45 degrees off the tangent is
            // halved too. The angle control holds a step's turn near 10
            // degrees, far inside the 45 allowed, so other traces are
            // unchanged. A prediction leaving a band is left to the exit
            // handling below.
            let (mid, out_a, out_b) = loop {
                let next = Point3::new(
                    h.fma(t_dir.x(), current.x()),
                    h.fma(t_dir.y(), current.y()),
                    h.fma(t_dir.z(), current.z()),
                );

                let (ua2, va2) = project_analytic(a, next, u_range_a, v_range_a);
                let (ub2, vb2) = project_analytic(b, next, u_range_b, v_range_b);

                let pa = surf_a(ua2, va2);
                let pb = surf_b(ub2, vb2);
                let mid = correct_to_intersection(
                    a,
                    b,
                    surf_a,
                    norm_a,
                    surf_b,
                    norm_b,
                    Point3::new(
                        (pa.x() + pb.x()) * 0.5,
                        (pa.y() + pb.y()) * 0.5,
                        (pa.z() + pb.z()) * 0.5,
                    ),
                    u_range_a,
                    v_range_a,
                    u_range_b,
                    v_range_b,
                    10,
                );
                let leaves_a = |u: f64, v: f64| {
                    (!u_periodic_a && (u <= u_range_a.0 || u >= u_range_a.1))
                        || v <= v_range_a.0
                        || v >= v_range_a.1
                };
                let leaves_b = |u: f64, v: f64| {
                    (!u_periodic_b && (u <= u_range_b.0 || u >= u_range_b.1))
                        || v <= v_range_b.0
                        || v >= v_range_b.1
                };
                let mut out_a = leaves_a(ua2, va2);
                let mut out_b = leaves_b(ub2, vb2);
                if !(out_a || out_b) {
                    let (ua3, va3) = project_analytic(a, mid, u_range_a, v_range_a);
                    let (ub3, vb3) = project_analytic(b, mid, u_range_b, v_range_b);
                    if h > h_min {
                        let onward = norm_a(ua3, va3).cross(norm_b(ub3, vb3)) * direction;
                        let onward_len = onward.length();
                        let chord = mid - current;
                        let turned =
                            onward_len > 1e-10 && onward.dot(t_dir) < max_turn_cos * onward_len;
                        let fell_back = chord.dot(t_dir) < max_turn_cos * chord.length();
                        if turned || fell_back {
                            h = (h * 0.5).max(h_min);
                            continue;
                        }
                    }
                    // Where exits land on the band edge, a step on the branch
                    // whose prediction stays in the band but whose correction
                    // leaves it is an exit too. Kept as a sample, it put the
                    // trace past the edge, and the next step's bisection,
                    // which starts in the band, could no longer land it: a
                    // cone rim crossing a pipe bore at a hundredth of the
                    // demo tee's size ended 7e-5 past the rim.
                    if bisect_exits {
                        out_a = leaves_a(ua3, va3);
                        out_b = leaves_b(ub3, vb3);
                    }
                }
                break (mid, out_a, out_b);
            };

            if out_a || out_b {
                // The trace is bounded to the carriers' parametric bands, so
                // it must END on the band it left, not one step short of it:
                // stopping at the last in-band sample left the end up to a
                // full step (~2% of the carrier) off the band boundary — a
                // torus x frustum-wall arc ended ~0.02 from the rim it
                // crosses — and no junction weld downstream can close that
                // gap, so a composite loop built from this section and the
                // cap-plane section through the same rim point never chains
                // (B39). Bisect the exiting step along the corrected
                // intersection curve for the last in-band point.
                if bisect_exits
                    && let Some(end) = bisect_band_exit(
                        a,
                        b,
                        surf_a,
                        norm_a,
                        surf_b,
                        norm_b,
                        current,
                        t_dir,
                        h,
                        u_range_a,
                        v_range_a,
                        u_range_b,
                        v_range_b,
                        u_periodic_a,
                        u_periodic_b,
                    )
                {
                    if (end - current).length() > h_min {
                        points.push(end);
                    } else if let Some(last) = points.last_mut() {
                        // The previous sample already sat on the band edge
                        // to within the minimum step: move it onto the edge
                        // rather than interpolate through a near-duplicate.
                        *last = end;
                    }
                }
                reached_end = true;
                break;
            }

            // The loop closes on the step that returns to the seed, going
            // the way the trace left it (`passes_seed`), so the closed trace
            // ends a part-step from its seed and the step's far end, past
            // the seed, is dropped. Closing on distance to the seed (five
            // steps) closed any loop narrower than that wherever the trace
            // stood after eleven steps: half a loop round a 0.1 torus tube,
            // a jump no fit could bridge.
            if points.len() >= 3 && passes_seed(current, mid, seed, t_dir, departure) {
                // That part-step can be any fraction of a step. A last sample
                // within half its own step of the seed is a near-duplicate of
                // it, and the closing span it leaves cannot be refined away:
                // the fit only splits spans. Round a tilted r 7 cylinder
                // through an r 73.5 sphere, the trace stopped 9.3e-5 short of
                // its seed after steps of 0.499, and the interpolant rang about
                // that span at 1e-8, ten times the fit residual, however
                // often it was split (#2374). Drop that sample, so the loop
                // closes on a span of one to one and a half steps.
                let previous = points.len().checked_sub(2).map_or(seed, |i| points[i]);
                if (seed - current).length() < 0.5 * (current - previous).length() {
                    points.pop();
                }
                let mut closed = vec![seed];
                closed.append(points);
                closed.push(seed);
                return Ok(closed);
            }

            points.push(mid);
            current = mid;
        }
        // An exhausted trace is not a bounded section. Fitting the prefix
        // would silently certify an incomplete intersection as exact.
        if !reached_end {
            return Err(MathError::ConvergenceFailure {
                iterations: max_steps,
            });
        }
    }

    // Assemble result: backward (reversed) + seed + forward
    backward.reverse();
    let mut result = backward;
    result.push(seed);
    result.append(&mut forward);

    // Refine all points onto the intersection curve via Newton correction.
    for pt in &mut result {
        *pt = correct_to_intersection(
            a, b, surf_a, norm_a, surf_b, norm_b, *pt, u_range_a, v_range_a, u_range_b, v_range_b,
            5,
        );
    }

    Ok(result)
}

/// Last in-band point of a marched trace whose next step left a carrier's
/// parametric band.
///
/// Bisects the step length `h` from `current` (in band) along `t_dir`,
/// correcting every probe onto both surfaces, with the same band predicate
/// the marcher uses. Returns the in-band side of the converged bracket — on
/// the band boundary to roundoff — or `None` (the marcher keeps its previous
/// end) when there is no single band crossing to land on:
/// - `current` itself already reads out of band after correction, or the
///   corrected full step does not;
/// - a CORNER exit — the trace leaves BOTH carriers' bands at the same point
///   (two frustum walls meeting exactly where their coplanar cap rims cross:
///   the point is a four-face junction the coplanar-cap machinery owns, not a
///   rim crossing of one wall);
/// - corrected probes switch branches or do not converge onto both carriers
///   and the exiting band's rim within the linear tolerance.
#[allow(clippy::too_many_arguments)]
fn bisect_band_exit(
    a: &AnalyticSurface<'_>,
    b: &AnalyticSurface<'_>,
    surf_a: &dyn Fn(f64, f64) -> Point3,
    norm_a: &dyn Fn(f64, f64) -> Vec3,
    surf_b: &dyn Fn(f64, f64) -> Point3,
    norm_b: &dyn Fn(f64, f64) -> Vec3,
    current: Point3,
    t_dir: Vec3,
    h: f64,
    u_range_a: (f64, f64),
    v_range_a: (f64, f64),
    u_range_b: (f64, f64),
    v_range_b: (f64, f64),
    u_periodic_a: bool,
    u_periodic_b: bool,
) -> Option<Point3> {
    let out_a = |p: Point3| -> bool {
        let (ua, va) = project_analytic(a, p, u_range_a, v_range_a);
        (!u_periodic_a && (ua <= u_range_a.0 || ua >= u_range_a.1))
            || va <= v_range_a.0
            || va >= v_range_a.1
    };
    let out_b = |p: Point3| -> bool {
        let (ub, vb) = project_analytic(b, p, u_range_b, v_range_b);
        (!u_periodic_b && (ub <= u_range_b.0 || ub >= u_range_b.1))
            || vb <= v_range_b.0
            || vb >= v_range_b.1
    };
    let out_of_band = |p: Point3| out_a(p) || out_b(p);
    let probe = |s: f64| -> Point3 {
        correct_to_intersection(
            a,
            b,
            surf_a,
            norm_a,
            surf_b,
            norm_b,
            Point3::new(
                s.fma(t_dir.x(), current.x()),
                s.fma(t_dir.y(), current.y()),
                s.fma(t_dir.z(), current.z()),
            ),
            u_range_a,
            v_range_a,
            u_range_b,
            v_range_b,
            20,
        )
    };
    // Every probe must stay on the branch being marched: within twice its
    // step of `current` and within 60° of the march direction. Newton
    // correction of a lengthened step can otherwise land on another branch
    // of the intersection, and the bracket would then straddle two curves.
    let dir_len = t_dir.length();
    let on_branch = |p: Point3, s: f64| {
        let d = p - current;
        let len = d.length();
        len <= 2.0 * s.abs() + 1e-9 && d.dot(t_dir) >= 0.5 * len * dir_len
    };
    if out_of_band(current) {
        return None;
    }
    // The uncorrected step left the band, but correcting it onto both
    // surfaces can pull it back in when the trace meets the band edge at a
    // shallow angle (a whole-tube torus meeting a wall just below its rim).
    // Lengthen the step, at most twice, until the corrected probe is out;
    // stopping at the last in-band sample instead left the trace up to a
    // step short of the rim it crosses.
    let mut reach = h;
    let mut outside = probe(reach);
    for _ in 0..2 {
        if out_of_band(outside) {
            break;
        }
        reach *= 2.0;
        outside = probe(reach);
    }
    if !out_of_band(outside) || !on_branch(outside, reach) {
        return None;
    }
    let (mut lo, mut hi) = (0.0_f64, reach);
    let mut inside = current;
    for _ in 0..64 {
        let mid = 0.5 * (lo + hi);
        if mid <= lo || mid >= hi {
            break;
        }
        let p = probe(mid);
        if !on_branch(p, mid) {
            return None;
        }
        if out_of_band(p) {
            hi = mid;
            outside = p;
        } else {
            lo = mid;
            inside = p;
        }
    }
    // Corner exit: both bands end at the crossing.
    if out_a(outside) && out_b(outside) {
        return None;
    }
    // A parameter bracket can converge at a discontinuity between Newton
    // basins. It represents a geometric rim crossing only if its corrected
    // points converge too, on both carriers and on the exiting band's rim.
    let tolerance = Tolerance::default().linear;
    let close = |distance: f64| distance.is_finite() && distance <= tolerance;
    let pa = project_analytic(a, inside, u_range_a, v_range_a);
    let pb = project_analytic(b, inside, u_range_b, v_range_b);
    if !close((outside - inside).length())
        || !close((surf_a(pa.0, pa.1) - inside).length())
        || !close((surf_b(pb.0, pb.1) - inside).length())
    {
        return None;
    }
    let on_rim = |surface: &dyn Fn(f64, f64) -> Point3,
                  (u, v): (f64, f64),
                  ur: (f64, f64),
                  vr: (f64, f64),
                  periodic_u: bool| {
        let mut distance = (surface(u, vr.0) - inside)
            .length()
            .min((surface(u, vr.1) - inside).length());
        if !periodic_u {
            distance = distance
                .min((surface(ur.0, v) - inside).length())
                .min((surface(ur.1, v) - inside).length());
        }
        close(distance)
    };
    if (out_a(outside) && !on_rim(surf_a, pa, u_range_a, v_range_a, u_periodic_a))
        || (out_b(outside) && !on_rim(surf_b, pb, u_range_b, v_range_b, u_periodic_b))
    {
        return None;
    }
    Some(inside)
}

/// Project a 3D point onto an analytic surface using the surface's
/// analytical projection method. Falls back to grid search for surface
/// types without analytical projection.
fn project_analytic(
    surface: &AnalyticSurface<'_>,
    point: Point3,
    u_range: (f64, f64),
    v_range: (f64, f64),
) -> (f64, f64) {
    match surface {
        AnalyticSurface::Cylinder(cyl) => {
            let (u, v) = cyl.project_point(point);
            (u.clamp(u_range.0, u_range.1), v.clamp(v_range.0, v_range.1))
        }
        AnalyticSurface::Sphere(sphere) => {
            let (u, v) = sphere.project_point(point);
            (u.clamp(u_range.0, u_range.1), v.clamp(v_range.0, v_range.1))
        }
        AnalyticSurface::Cone(cone) => {
            let (u, v) = cone.project_point(point);
            (u.clamp(u_range.0, u_range.1), v.clamp(v_range.0, v_range.1))
        }
        AnalyticSurface::Torus(torus) => {
            let (u, v) = torus.project_point(point);
            (
                u.clamp(u_range.0, u_range.1),
                torus_v_toward_band(v, v_range).clamp(v_range.0, v_range.1),
            )
        }
        AnalyticSurface::Plane { normal, d } => {
            // Orthogonal projection onto the plane, expressed in the same
            // frame `surface_closures` builds for it.
            let origin = Point3::new(normal.x() * d, normal.y() * d, normal.z() * d);
            let frame = Frame3::from_normal(origin, *normal);
            let Ok(frame) = frame else {
                return (0.0, 0.0);
            };
            let along = dot_np(*normal, point) - d;
            let q = point - *normal * along;
            let dq = q - frame.origin;
            (
                dq.dot(frame.x).clamp(u_range.0, u_range.1),
                dq.dot(frame.y).clamp(v_range.0, v_range.1),
            )
        }
    }
}

/// The turn of the torus minor angle `v` (as `project_point` reads it, in
/// `[0, 2π)`) nearest the band `[v0, v1]`, so clamping it lands on the band
/// edge the point is nearest round the tube.
///
/// The minor angle is periodic, the band's ends are not: a point just past
/// a band's `v0 = 0` end reads `v` just under `2π`, which clamps to the FAR
/// end `v1`. A Newton correction from there starts on the other rim, and a
/// band exit bisected through it never brackets (a trace leaving a round
/// through the rim where it meets the boss wall ended a step short).
/// Within the band, and wherever the plain reading is nearer, `v` is kept.
fn torus_v_toward_band(v: f64, (v0, v1): (f64, f64)) -> f64 {
    let outside = |w: f64| (v0 - w).max(w - v1).max(0.0);
    let mut nearest = v;
    for turned in [v - TAU, v + TAU] {
        if outside(turned) < outside(nearest) {
            nearest = turned;
        }
    }
    nearest
}

/// Returns `true` if the surface's u-parameter is periodic (wraps around 2π).
/// All quadric `AnalyticSurface` variants have periodic u; a plane does not.
fn is_u_periodic(surface: &AnalyticSurface<'_>) -> bool {
    matches!(
        surface,
        AnalyticSurface::Cylinder(_)
            | AnalyticSurface::Cone(_)
            | AnalyticSurface::Sphere(_)
            | AnalyticSurface::Torus(_)
    )
}

/// Extract closures and parameter ranges for an analytic surface.
#[allow(clippy::type_complexity)]
fn surface_closures<'a>(
    surface: &'a AnalyticSurface<'a>,
) -> (
    Box<dyn Fn(f64, f64) -> Point3 + 'a>,
    Box<dyn Fn(f64, f64) -> Vec3 + 'a>,
    (f64, f64),
    (f64, f64),
) {
    match surface {
        AnalyticSurface::Cylinder(cyl) => (
            Box::new(|u, v| cyl.evaluate(u, v)),
            Box::new(|u, v| cyl.normal(u, v)),
            (0.0, TAU),
            (-1.0, 1.0),
        ),
        AnalyticSurface::Cone(cone) => (
            Box::new(|u, v| cone.evaluate(u, v)),
            Box::new(|u, v| cone.normal(u, v)),
            (0.0, TAU),
            (0.01, 2.0),
        ),
        AnalyticSurface::Sphere(sphere) => (
            Box::new(|u, v| sphere.evaluate(u, v)),
            Box::new(|u, v| sphere.normal(u, v)),
            (0.0, TAU),
            (-FRAC_PI_2, FRAC_PI_2),
        ),
        AnalyticSurface::Torus(torus) => (
            Box::new(|u, v| torus.evaluate(u, v)),
            Box::new(|u, v| torus.normal(u, v)),
            (0.0, TAU),
            (0.0, TAU),
        ),
        AnalyticSurface::Plane { normal, d } => {
            // Plane pairs are decided exactly before the marcher runs; these
            // arms exist for exhaustiveness. The frame is deterministic given
            // the plane, so `project_analytic`'s arm agrees with it.
            let (normal, d) = (*normal, *d);
            let origin = Point3::new(normal.x() * d, normal.y() * d, normal.z() * d);
            let frame = Frame3::from_normal(origin, normal).unwrap_or_else(|_| Frame3 {
                // A zero-normal plane is malformed; give a harmless frame.
                origin,
                x: Vec3::new(1.0, 0.0, 0.0),
                y: Vec3::new(0.0, 1.0, 0.0),
                z: Vec3::new(0.0, 0.0, 1.0),
            });
            let (x, y) = (frame.x, frame.y);
            (
                Box::new(move |u, v| origin + x * u + y * v),
                Box::new(move |_, _| normal),
                (-1.0, 1.0),
                (-1.0, 1.0),
            )
        }
    }
}

#[cfg(test)]
mod plane_torus_oracle_tests;

#[cfg(test)]
mod quartic_cycle_tests;

#[cfg(test)]
mod marcher_scale_tests;

#[cfg(test)]
mod marcher_closure_tests;

#[cfg(test)]
mod marcher_rim_exit_tests;

#[cfg(test)]
mod bounded_cylinder_tests;

#[cfg(test)]
mod tangency_gap_tests;

#[cfg(test)]
mod torus_norm_tests {
    //! Threshold decisions preserve the original hypot and NaN/max semantics.
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use super::{Complex, intersect_line_torus};
    use crate::mat::Mat4;
    use crate::surfaces::ToroidalSurface;
    use crate::vec::{Point3, Vec3};

    fn compare(value: Complex, threshold: f64) {
        let norm = value.norm();
        assert_eq!(
            value.norm_below(threshold),
            norm < threshold,
            "below {:?} {:?} at {threshold:e}",
            value.re,
            value.im
        );
        assert_eq!(
            value.norm_at_least(threshold),
            norm >= threshold,
            "at least {:?} {:?} at {threshold:e}",
            value.re,
            value.im
        );
    }

    #[test]
    fn component_bounds_match_hypot_on_threshold_neighbors_and_ieee_patterns() {
        for threshold in [1e-300_f64, 1e-14] {
            let mut values = vec![
                0.0,
                -0.0,
                f64::from_bits(1),
                f64::MIN_POSITIVE,
                f64::MAX,
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::NAN,
            ];
            for center in [threshold * 0.5, threshold, threshold * 2.0] {
                let mut below = center;
                let mut above = center;
                for _ in 0..8 {
                    values.extend([below, -below, above, -above]);
                    below = below.next_down();
                    above = above.next_up();
                }
            }
            for &real in &values {
                for &imaginary in &values {
                    compare(Complex::new(real, imaginary), threshold);
                }
            }
            let mut state = 0x9E37_79B9_7F4A_7C15_u64;
            for _ in 0..20_000 {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                let real = f64::from_bits(state);
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                compare(Complex::new(real, f64::from_bits(state)), threshold);
            }
        }
    }

    #[test]
    fn boolean_convergence_keeps_max_nan_suppression_and_infinity() {
        let threshold = 1e-14;
        let small = Complex::new(1e-18, -1e-18);
        let nan = Complex::new(f64::NAN, 1.0);
        for steps in [
            [small; 4],
            [nan; 4],
            [small, nan, small, nan],
            [small, Complex::new(f64::INFINITY, f64::NAN), nan, small],
            [
                small,
                Complex::new(0.7 * threshold, 0.7 * threshold),
                nan,
                small,
            ],
            [
                small,
                Complex::new(0.8 * threshold, 0.8 * threshold),
                nan,
                small,
            ],
            [small, Complex::new(threshold, 0.0), nan, small],
        ] {
            let old = steps
                .iter()
                .fold(0.0_f64, |maximum, step| maximum.max(step.norm()))
                < threshold;
            let new = !steps.iter().any(|step| step.norm_at_least(threshold));
            assert_eq!(new, old);
        }
    }

    #[test]
    fn unsupported_thresholds_and_boundary_bands_keep_the_original_norm() {
        for threshold in [
            0.0,
            -1.0,
            f64::from_bits(1),
            f64::MIN_POSITIVE,
            f64::MAX,
            f64::INFINITY,
            f64::NAN,
        ] {
            let value = Complex::new(0.7, -0.8);
            assert!(value.norm_below_bound(threshold).is_none());
            compare(value, threshold);
        }
        for threshold in [1e-300, 1e-14] {
            assert_eq!(
                Complex::new(threshold * 0.25, threshold * 0.25).norm_below_bound(threshold),
                Some(true)
            );
            assert_eq!(
                Complex::new(threshold * 4.0, 0.0).norm_below_bound(threshold),
                Some(false)
            );
            for factor in [0.7, 1.0, 1.7] {
                assert!(
                    Complex::new(threshold * factor, 0.0)
                        .norm_below_bound(threshold)
                        .is_none()
                );
            }
        }
    }

    fn direction(matrix: Mat4, v: Vec3) -> Vec3 {
        Vec3::new(
            matrix.0[0][0] * v.x() + matrix.0[0][1] * v.y() + matrix.0[0][2] * v.z(),
            matrix.0[1][0] * v.x() + matrix.0[1][1] * v.y() + matrix.0[1][2] * v.z(),
            matrix.0[2][0] * v.x() + matrix.0[2][1] * v.y() + matrix.0[2][2] * v.z(),
        )
    }

    #[test]
    fn torus_root_sets_match_independent_cartesian_sections_across_pose_and_scale() {
        for scale in [0.1, 1.0, 10.0] {
            for placed in [false, true] {
                let pose = if placed {
                    Mat4::translation(37.0 * scale, -91.0 * scale, 13.0 * scale)
                        * Mat4::rotation_x(0.37)
                        * Mat4::rotation_z(0.23)
                } else {
                    Mat4::identity()
                };
                let torus = ToroidalSurface::with_axis_and_ref_dir(
                    pose.mul_point(Point3::new(0.0, 0.0, 0.0)),
                    10.0 * scale,
                    3.0 * scale,
                    direction(pose, Vec3::new(0.0, 0.0, 1.0)),
                    direction(pose, Vec3::new(1.0, 0.0, 0.0)),
                )
                .unwrap();
                for speed in [0.25, 1.0, 3.5] {
                    for (origin, axis, roots) in [
                        (
                            Point3::new(-15.0, 0.0, 0.0),
                            Vec3::new(1.0, 0.0, 0.0),
                            vec![2.0, 8.0, 22.0, 28.0],
                        ),
                        (
                            Point3::new(10.0, 0.0, 5.0),
                            Vec3::new(0.0, 0.0, -1.0),
                            vec![2.0, 8.0],
                        ),
                        (
                            Point3::new(0.0, 0.0, 5.0),
                            Vec3::new(0.0, 0.0, -1.0),
                            vec![],
                        ),
                        (
                            Point3::new(10.0, 0.0, 0.0),
                            Vec3::new(0.0, 0.0, 1.0),
                            vec![-3.0, 3.0],
                        ),
                    ] {
                        let origin = pose.mul_point(Point3::new(
                            origin.x() * scale,
                            origin.y() * scale,
                            origin.z() * scale,
                        ));
                        let axis = direction(pose, axis * (scale * speed));
                        let actual = intersect_line_torus(&torus, origin, axis);
                        assert_eq!(
                            actual.len(),
                            roots.len(),
                            "scale={scale} placed={placed} speed={speed}: {actual:?}"
                        );
                        for (&t, expected) in actual.iter().zip(roots) {
                            assert!(
                                (t - expected / speed).abs() < 1e-6,
                                "scale={scale} placed={placed}: {t}"
                            );
                            let point = origin + axis * t - torus.center();
                            let z = point.dot(torus.z_axis());
                            let radial = (point - torus.z_axis() * z).length();
                            assert!(
                                ((radial - 10.0 * scale).hypot(z) - 3.0 * scale).abs()
                                    < 1e-6 * scale
                            );
                        }
                    }
                }
            }
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod tests {
    use super::*;
    use crate::tolerance::Tolerance;

    #[test]
    fn perpendicular_cylinder_torus_tangency_has_no_spurious_curve() {
        let torus = ToroidalSurface::new(Point3::new(-9.0, 34.5, 9.5), 8.0, 3.0).unwrap();
        for z in [20.5, 20.6, -1.5, -1.6] {
            let cylinder =
                CylindricalSurface::new(Point3::new(41.0, 37.5, z), Vec3::new(-1.0, 0.0, 0.0), 8.0)
                    .unwrap();
            assert!(
                exact_torus_cylinder(&torus, &cylinder)
                    .unwrap()
                    .unwrap()
                    .is_empty()
            );
            for (a, b) in [
                (
                    AnalyticSurface::Cylinder(&cylinder),
                    AnalyticSurface::Torus(&torus),
                ),
                (
                    AnalyticSurface::Torus(&torus),
                    AnalyticSurface::Cylinder(&cylinder),
                ),
            ] {
                assert!(intersect_analytic_analytic(a, b, 16).unwrap().is_empty());
            }
        }
        // Even a small true overlap must retain the general intersection path.
        for z in [20.5 - 1e-8, -1.5 + 1e-8] {
            let cylinder =
                CylindricalSurface::new(Point3::new(41.0, 37.5, z), Vec3::new(-1.0, 0.0, 0.0), 8.0)
                    .unwrap();
            assert!(exact_torus_cylinder(&torus, &cylinder).unwrap().is_none());
        }
    }

    #[test]
    fn plane_cylinder_perpendicular() {
        let cyl =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 2.0)
                .unwrap();

        // Horizontal plane at z=3 -- produces a circle at height 3.
        let curves = intersect_plane_cylinder(&cyl, Vec3::new(0.0, 0.0, 1.0), 3.0).unwrap();
        assert!(!curves.is_empty(), "should find intersection curve");
        assert!(
            curves[0].points.len() > 10,
            "should have many sample points"
        );

        let tol = Tolerance::loose();
        for pt in &curves[0].points {
            assert!(
                tol.approx_eq(pt.point.z(), 3.0),
                "z should be ~3.0, got {}",
                pt.point.z()
            );
            let r = pt.point.x().hypot(pt.point.y());
            assert!(tol.approx_eq(r, 2.0), "radius should be ~2.0, got {r}");
        }
    }

    #[test]
    fn plane_sphere_equator() {
        let sphere = SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), 3.0).unwrap();

        let curves = intersect_plane_sphere(&sphere, Vec3::new(0.0, 0.0, 1.0), 0.0).unwrap();
        assert!(!curves.is_empty());

        let tol = Tolerance::loose();
        for pt in &curves[0].points {
            assert!(
                tol.approx_eq(pt.point.z(), 0.0),
                "z should be ~0, got {}",
                pt.point.z()
            );
            let r = pt.point.x().hypot(pt.point.y());
            assert!(tol.approx_eq(r, 3.0), "radius should be ~3.0, got {r}");
        }
    }

    #[test]
    fn plane_sphere_no_intersection() {
        let sphere = SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), 1.0).unwrap();

        let curves = intersect_plane_sphere(&sphere, Vec3::new(0.0, 0.0, 1.0), 5.0).unwrap();
        assert!(curves.is_empty());
    }

    #[test]
    fn plane_cone_cross_section() {
        let cone = ConicalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            std::f64::consts::FRAC_PI_4,
        )
        .unwrap();

        let curves = intersect_plane_cone(&cone, Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        assert!(!curves.is_empty(), "should find intersection with cone");
    }

    #[test]
    fn coaxial_cones_cross_at_single_circle() {
        // Two coaxial truncated cones (outer base r10->top r8, inner r9->r8
        // over height 10) cross where their radii match: z=10, r=8. The
        // intersection must be ONE clean circle, not the dozens of degenerate
        // micro-curves the general marcher produces at near-tangency.
        let outer = ConicalSurface::new(
            Point3::new(0.0, 0.0, 50.0),
            Vec3::new(0.0, 0.0, -1.0),
            5.0_f64.atan(),
        )
        .unwrap();
        let inner = ConicalSurface::new(
            Point3::new(0.0, 0.0, 90.0),
            Vec3::new(0.0, 0.0, -1.0),
            10.0_f64.atan(),
        )
        .unwrap();

        let curves = intersect_analytic_analytic_bounded(
            AnalyticSurface::Cone(&outer),
            AnalyticSurface::Cone(&inner),
            32,
            None,
            None,
        )
        .unwrap();

        assert_eq!(
            curves.len(),
            1,
            "coaxial cones crossing at one circle must yield exactly one curve, got {}",
            curves.len()
        );
        for p in &curves[0].points {
            let r = p.point.x().hypot(p.point.y());
            assert!(
                (p.point.z() - 10.0).abs() < 1e-6 && (r - 8.0).abs() < 1e-6,
                "intersection point off the expected z=10,r=8 circle: {:?}",
                p.point
            );
        }
    }

    #[test]
    fn plane_torus_cross_section() {
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 5.0, 1.0).unwrap();

        let curves = intersect_plane_torus(&torus, Vec3::new(0.0, 0.0, 1.0), 0.0).unwrap();
        assert!(
            !curves.is_empty(),
            "should find intersection curves with torus"
        );
    }

    /// Signed distance of a point to a z-axis torus centred at the origin:
    /// `sqrt((sqrt(x^2+y^2) - R)^2 + z^2) - r`.
    fn torus_implicit(p: Point3, major: f64, minor: f64) -> f64 {
        let rho = p.x().hypot(p.y());
        ((rho - major).hypot(p.z())) - minor
    }

    /// The gridfinity lightweight base's failing corner, reduced: a cavity
    /// corner-round cone (apex below the floor, 45 deg, axis +z) crossed by a
    /// parallel-axis boss cylinder. The general marcher returned ~49 overlapping
    /// partial traces of one curve here; the algebraic path must return exactly
    /// the two branches, each ON both surfaces and inside the cone's v-hint.
    #[test]
    fn parallel_cone_cylinder_gives_two_exact_branches() {
        use crate::traits::ParametricCurve;
        let cone = ConicalSurface::new(
            Point3::new(-5.45, -36.55, -4.85),
            Vec3::new(0.0, 0.0, 1.0),
            std::f64::consts::FRAC_PI_4,
        )
        .unwrap();
        let cyl = CylindricalSurface::new(
            Point3::new(-8.0, -34.0, -5.0),
            Vec3::new(0.0, 0.0, 1.0),
            4.45,
        )
        .unwrap();
        // The cone face spans z in [-3.8, -3.0]; v = (z - apex_z) / sin(45 deg).
        let v_hint = (1.484_924_240_492_058, 2.616_295_090_390_43);
        let curves = intersect_analytic_analytic_bounded(
            AnalyticSurface::Cone(&cone),
            AnalyticSurface::Cylinder(&cyl),
            32,
            Some(v_hint),
            Some((0.0, 2.5)),
        )
        .unwrap();

        assert_eq!(curves.len(), 2, "expected exactly the two branches");
        for c in &curves {
            let (t0, t1) = c.curve.domain();
            for k in 0..=32 {
                let t = (t1 - t0).mul_add(f64::from(k) / 32.0, t0);
                let p = ParametricCurve::evaluate(&c.curve, t);
                // On the cylinder: radial distance from its axis is the radius.
                let radial = ((p.x() + 8.0).powi(2) + (p.y() + 34.0).powi(2)).sqrt();
                assert!((radial - 4.45).abs() < 1e-6, "off cylinder: {radial}");
                // On the cone: radial distance from its axis is z - apex_z.
                let cone_r = ((p.x() + 5.45).powi(2) + (p.y() + 36.55).powi(2)).sqrt();
                assert!((cone_r - (p.z() + 4.85)).abs() < 1e-6, "off cone at {p:?}");
                // Inside the cone face's own v-window (the hint is respected).
                assert!(p.z() >= -3.8 - 1e-9 && p.z() <= -3.0 + 1e-9, "z={}", p.z());
            }
        }
    }

    /// A coaxial pair has no radical line; the algebraic path must defer rather
    /// than divide by a zero axis separation.
    #[test]
    fn coaxial_cone_cylinder_defers_to_other_paths() {
        let cone = ConicalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            std::f64::consts::FRAC_PI_4,
        )
        .unwrap();
        let cyl =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 2.0)
                .unwrap();
        assert!(
            algebraic_parallel_cone_cylinder(&cone, &cyl, None, None)
                .unwrap()
                .is_none()
        );
    }

    #[test]
    fn oblique_cone_cylinder_defers_to_other_paths() {
        let cone = ConicalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            std::f64::consts::FRAC_PI_4,
        )
        .unwrap();
        let cyl =
            CylindricalSurface::new(Point3::new(3.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0), 1.0)
                .unwrap();
        assert!(
            algebraic_parallel_cone_cylinder(&cone, &cyl, None, None)
                .unwrap()
                .is_none()
        );
    }

    #[test]
    fn near_parallel_cone_cylinder_defers_to_other_paths() {
        let cone = ConicalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            std::f64::consts::FRAC_PI_4,
        )
        .unwrap();
        let tilt = 1e-5_f64;
        let cyl = CylindricalSurface::new(
            Point3::new(1000.0, 0.0, 0.0),
            Vec3::new(tilt.sin(), 0.0, tilt.cos()),
            5.0,
        )
        .unwrap();

        assert!(
            algebraic_parallel_cone_cylinder(&cone, &cyl, None, None)
                .unwrap()
                .is_none(),
            "a tilted cylinder must use the general intersection path"
        );
    }

    #[test]
    fn plane_torus_lobe_closes_and_stays_on_surface() {
        use crate::traits::ParametricCurve;
        let (major, minor) = (10.0, 3.0);
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), major, minor).unwrap();

        // The census cutting planes (y=-4, x=6) each cut the +x and -x tube lobes
        // in a CLOSED oval. The greedy marcher stops one grid step short of
        // closing; the wrap-close must make every fitted lobe close exactly.
        for (n, d) in [
            (Vec3::new(0.0, -1.0, 0.0), 4.0),  // y = -4
            (Vec3::new(-1.0, 0.0, 0.0), -6.0), // x = 6
            (Vec3::new(0.0, 0.0, 1.0), 0.0),   // z = 0 -> two concentric circles
        ] {
            let curves = intersect_plane_torus(&torus, n, d).unwrap();
            assert!(!curves.is_empty(), "plane n={n:?} d={d} found no curves");
            for c in &curves {
                let p0 = ParametricCurve::evaluate(&c.curve, 0.0);
                let p1 = ParametricCurve::evaluate(&c.curve, 1.0);
                assert!(
                    (p0 - p1).length() < 1e-7,
                    "lobe not closed: gap={} (n={n:?} d={d})",
                    (p0 - p1).length()
                );
                // Every fitted sample stays on the torus (shape-preserving).
                for k in 0..=64 {
                    let t = f64::from(k) / 64.0;
                    let p = ParametricCurve::evaluate(&c.curve, t);
                    assert!(
                        torus_implicit(p, major, minor).abs() < 1e-2,
                        "off-surface point {p:?} implicit={}",
                        torus_implicit(p, major, minor)
                    );
                }
            }
        }
    }

    #[test]
    fn plane_torus_lobes_close_across_model_scales() {
        use crate::traits::ParametricCurve;
        for scale in [0.1, 1.0, 10.0] {
            let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 10.0 * scale, 3.0 * scale)
                .unwrap();
            for (normal, distance) in [
                (Vec3::new(0.0, -1.0, 0.0), 4.0 * scale),
                (Vec3::new(-1.0, 0.0, 0.0), -6.0 * scale),
            ] {
                let curves = intersect_plane_torus(&torus, normal, distance).unwrap();
                assert_eq!(curves.len(), 2, "scale={scale}, normal={normal:?}");
                for curve in curves {
                    let (lo, hi) = curve.curve.domain();
                    let gap = (ParametricCurve::evaluate(&curve.curve, lo)
                        - ParametricCurve::evaluate(&curve.curve, hi))
                    .length();
                    assert!(gap <= 1e-7, "scale={scale}: closure gap={gap}");
                }
            }
        }
    }

    #[test]
    fn plane_torus_inner_tangent_figure_eight_stays_open() {
        use crate::traits::ParametricCurve;
        let (major, minor) = (10.0, 3.0);
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), major, minor).unwrap();

        // A plane tangent to the inner equator (x = major - minor = 7) cuts a
        // self-touching figure-eight. The marcher traces it as a single chain
        // whose end lands on the opposite lobe — FAR from its start (gap is many
        // point-spacings). The wrap-close must NOT force-close this into a wrong
        // loop; it must stay OPEN so a self-touching curve is never sealed.
        let curves =
            intersect_plane_torus(&torus, Vec3::new(-1.0, 0.0, 0.0), -(major - minor)).unwrap();
        assert!(!curves.is_empty(), "inner-tangent plane found no curves");
        let max_gap = curves
            .iter()
            .map(|c| {
                let p0 = ParametricCurve::evaluate(&c.curve, 0.0);
                let p1 = ParametricCurve::evaluate(&c.curve, 1.0);
                (p0 - p1).length()
            })
            .fold(0.0_f64, f64::max);
        assert!(
            max_gap > 1e-2,
            "figure-eight chain was wrongly force-closed (max end-gap={max_gap})"
        );
    }

    #[test]
    fn line_torus_box_edge_crossing_is_exact() {
        // The census box edge x=6, y=-4 (z varying) crosses the torus (R=10,r=3)
        // at z = ±sqrt(r² − (rho−R)²), rho = hypot(6,4) ≈ 7.2111 → z ≈ ±1.1055.
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 10.0, 3.0).unwrap();
        let ts = intersect_line_torus(
            &torus,
            Point3::new(6.0, -4.0, -5.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        // Vertical line through (6,-4) meets the tube twice.
        assert_eq!(ts.len(), 2, "expected 2 crossings, got {ts:?}");
        let zs: Vec<f64> = ts.iter().map(|t| -5.0 + t).collect();
        let rho = 6.0_f64.hypot(4.0);
        let z_exp = (9.0 - (rho - 10.0).powi(2)).sqrt();
        assert!(
            (zs[0] - (-z_exp)).abs() < 1e-9,
            "z0={} exp={}",
            zs[0],
            -z_exp
        );
        assert!((zs[1] - z_exp).abs() < 1e-9, "z1={} exp={}", zs[1], z_exp);
        // Each crossing lies on the torus.
        for &t in &ts {
            let p = Point3::new(6.0, -4.0, -5.0 + t);
            let rho = p.x().hypot(p.y());
            let impl_v = (rho - 10.0).hypot(p.z()) - 3.0;
            assert!(impl_v.abs() < 1e-9, "off-torus impl={impl_v}");
        }
    }

    #[test]
    fn line_torus_miss_and_tangent() {
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 10.0, 3.0).unwrap();
        // A vertical line at rho beyond the outer rim (x=20) misses entirely.
        let miss = intersect_line_torus(
            &torus,
            Point3::new(20.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        assert!(miss.is_empty(), "expected no crossings, got {miss:?}");
        // The z-axis (rho=0) passes through the hole — no intersection.
        let axis =
            intersect_line_torus(&torus, Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        assert!(axis.is_empty(), "z-axis should miss the tube, got {axis:?}");
    }

    /// Lines with no chart (zero or non-finite direction, non-finite origin)
    /// are solved by the iterative solver about the caller's origin as
    /// given, bit for bit as before the certified solve, and say that
    /// nothing about them is certified.
    #[test]
    fn line_torus_without_a_chart_is_solved_as_given() {
        use super::{intersect_line_torus_contacts, solve_line_torus};
        use crate::intersect::ContactKind;
        let torus = ToroidalSurface::new(Point3::new(1.0, -2.0, 0.5), 1.5, 0.5).unwrap();
        let finite = Point3::new(-5.0, 0.2, 0.1);
        let cases = [
            (finite, Vec3::new(0.0, 0.0, 0.0)),
            (finite, Vec3::new(f64::NAN, 0.0, 1.0)),
            (finite, Vec3::new(f64::INFINITY, 0.0, 1.0)),
            (Point3::new(f64::NAN, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)),
            (
                Point3::new(f64::INFINITY, 0.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            ),
        ];
        for (origin, dir) in cases {
            let got = intersect_line_torus_contacts(&torus, origin, dir);
            let want: Vec<u64> = solve_line_torus(&torus, origin, dir)
                .iter()
                .map(|&(t, _)| t.to_bits())
                .collect();
            let bits: Vec<u64> = got.iter().map(|root| root.t.to_bits()).collect();
            assert_eq!(bits, want, "{origin:?} {dir:?}");
            assert!(got.iter().all(|root| !root.resolved
                && root.kind == ContactKind::Unclassified
                && root.t_lo == f64::NEG_INFINITY
                && root.t_hi == f64::INFINITY));
        }
        assert!(intersect_line_torus_contacts(&torus, finite, Vec3::new(0.0, 0.0, 0.0)).is_empty());
    }

    /// A charted line whose solve stops is reported uncertified, never as a
    /// miss. With no wide budget, a line a hair off tangency (which plain
    /// balls cannot decide) comes back as contacts in the window
    /// `(-∞, +∞)`: the iterative solver's roots, or, if it finds none, one
    /// contact at the line's point nearest the centre. A line plain balls
    /// do decide is unaffected by the budget.
    #[test]
    fn line_torus_whose_solve_stops_is_never_a_miss() {
        use super::line_torus::{self, Outcome};
        use super::{LineTorusContact, line_torus_contacts, report_unsettled};
        use crate::intersect::ContactKind;
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 1.5, 0.5).unwrap();
        let collect = |origin: Point3, dir: Vec3, work: u32| {
            let mut out: Vec<(LineTorusContact, Vec<f64>)> = Vec::new();
            line_torus_contacts(&torus, origin, dir, work, &mut |contact, points| {
                out.push((contact, points.to_vec()));
            });
            out
        };
        let whole_line = |contact: &LineTorusContact| {
            !contact.resolved
                && contact.roots == 0
                && contact.kind == ContactKind::Unclassified
                && contact.t_lo == f64::NEG_INFINITY
                && contact.t_hi == f64::INFINITY
        };
        // The outer equator along its circle, one unit in the last place
        // outside and inside, and exactly on it.
        for x in [2.0_f64.next_up(), 2.0, 2.0_f64.next_down()] {
            let (origin, dir) = (Point3::new(x, -3.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
            let mut sink = |_: LineTorusContact, _: &[f64]| {};
            assert_eq!(
                line_torus::contacts_of_line(&torus, origin, dir, 0, &mut sink),
                Outcome::Stopped { at: 3.0 },
                "{x}"
            );
            let stopped = collect(origin, dir, 0);
            assert!(!stopped.is_empty(), "{x}");
            for (contact, points) in &stopped {
                assert!(whole_line(contact), "{x}: {contact:?}");
                assert_eq!(points, &vec![contact.t], "{x}");
                assert!((contact.t - 3.0).abs() <= 1e-3, "{x}: {contact:?}");
            }
            // With its budget the same line is certified.
            let budgeted = collect(origin, dir, line_torus::WIDE_WORK);
            assert!(
                budgeted.iter().all(|(c, _)| c.t_hi.is_finite()),
                "{x}: {budgeted:?}"
            );
        }
        // No roots from the iterative solver: one contact where the line
        // comes nearest, for a stopped solve only.
        let mut out = Vec::new();
        report_unsettled(Outcome::Stopped { at: 3.0 }, &[], &mut |contact, points| {
            out.push((contact, points.to_vec()));
        });
        assert_eq!(out.len(), 1);
        assert!(whole_line(&out[0].0) && out[0].1 == vec![3.0]);
        assert_eq!(out[0].0.t.to_bits(), 3.0_f64.to_bits());
        let mut count = 0;
        report_unsettled(Outcome::NoChart, &[], &mut |_, _| count += 1);
        assert_eq!(count, 0);
        report_unsettled(
            Outcome::Stopped { at: 3.0 },
            &[(1.0, 2), (2.0, 1)],
            &mut |_, _| {
                count += 1;
            },
        );
        assert_eq!(count, 2);
        // A clean chord and a clean miss never reach the wide solve.
        let chord = collect(Point3::new(-4.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), 0);
        assert_eq!(chord.len(), 4);
        assert!(chord.iter().all(|(c, _)| c.resolved));
        assert!(collect(Point3::new(-4.0, 0.0, 0.6), Vec3::new(1.0, 0.0, 0.0), 0).is_empty());
    }

    /// Directions and tori of any representable size are certified: the
    /// chart scales both by exact powers of two. The roots of
    /// `(-3, 0, 0) + t·(k, 0, 0)` on the unit-scale torus are `{1, 2, 4,
    /// 5}/k` whatever `k`.
    #[test]
    fn line_torus_is_certified_at_extreme_scales() {
        use super::intersect_line_torus_contacts;
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 1.5, 0.5).unwrap();
        for k in [1e-200, 1e-30, 1.0, 1e30, 1e200] {
            let got = intersect_line_torus_contacts(
                &torus,
                Point3::new(-3.0, 0.0, 0.0),
                Vec3::new(k, 0.0, 0.0),
            );
            assert_eq!(got.len(), 4, "{k}: {got:?}");
            for (contact, want) in got.iter().zip([1.0, 2.0, 4.0, 5.0]) {
                let want = want / k;
                assert!(contact.resolved, "{k}: {contact:?}");
                assert!(
                    contact.t_lo <= want && want <= contact.t_hi,
                    "{k}: {contact:?} vs {want}"
                );
                assert!(
                    contact.t_hi - contact.t_lo <= 64.0 * f64::EPSILON * want,
                    "{k}: {contact:?}"
                );
            }
        }
        for scale in [1e-150, 1e-20, 1e20, 1e150] {
            let torus =
                ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 1.5 * scale, 0.5 * scale).unwrap();
            let got = intersect_line_torus_contacts(
                &torus,
                Point3::new(-3.0 * scale, 0.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            );
            assert_eq!(got.len(), 4, "{scale}: {got:?}");
            for (contact, want) in got.iter().zip([1.0, 2.0, 4.0, 5.0]) {
                let want = want * scale;
                assert!(
                    contact.resolved && (contact.t - want).abs() <= 64.0 * f64::EPSILON * want,
                    "{scale}: {contact:?} vs {want}"
                );
            }
        }
    }

    #[test]
    fn dispatch_via_analytic_surface() {
        let cyl =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                .unwrap();
        let curves = intersect_plane_analytic(
            AnalyticSurface::Cylinder(&cyl),
            Vec3::new(0.0, 0.0, 1.0),
            0.0,
        )
        .unwrap();
        assert!(!curves.is_empty());
    }

    #[test]
    fn perpendicular_cylinders_intersect() {
        let cyl_z =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                .unwrap();
        let cyl_x =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), 1.0)
                .unwrap();

        let curves = intersect_analytic_analytic(
            AnalyticSurface::Cylinder(&cyl_z),
            AnalyticSurface::Cylinder(&cyl_x),
            16,
        )
        .unwrap();

        assert!(
            !curves.is_empty(),
            "perpendicular cylinders should intersect"
        );

        for c in &curves {
            assert!(
                c.points.len() >= 2,
                "intersection curve should have >= 2 points, got {}",
                c.points.len()
            );
        }
    }

    #[test]
    fn sphere_cylinder_intersect() {
        let sphere = SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), 2.0).unwrap();
        let cyl =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                .unwrap();

        let curves = intersect_analytic_analytic(
            AnalyticSurface::Sphere(&sphere),
            AnalyticSurface::Cylinder(&cyl),
            16,
        )
        .unwrap();

        // A sphere of radius 2 and a cylinder of radius 1, both centered
        // at the origin, should intersect (the cylinder passes through
        // the sphere).
        assert!(!curves.is_empty(), "sphere and cylinder should intersect");
    }

    #[test]
    fn exact_sphere_cylinder_coaxial_two_circles() {
        // Sphere r=6 at origin, coaxial cylinder r=3 along z: two latitude
        // circles at z = ±sqrt(36-9) = ±sqrt(27), each of radius 3.
        let sphere = SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), 6.0).unwrap();
        let cyl =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 3.0)
                .unwrap();
        let circles = exact_sphere_cylinder(&sphere, &cyl)
            .unwrap()
            .expect("coaxial case returns Some");
        assert_eq!(circles.len(), 2, "through-bore meets the sphere twice");
        let mut zs: Vec<f64> = circles
            .iter()
            .filter_map(|c| match c {
                ExactIntersectionCurve::Circle(circle) => {
                    assert!(
                        (circle.radius() - 3.0).abs() < 1e-9,
                        "rim radius == cyl radius"
                    );
                    Some(circle.center().z())
                }
                _ => None,
            })
            .collect();
        assert_eq!(zs.len(), 2, "both sections must be exact circles");
        zs.compact_sort_by(f64::total_cmp);
        let z = 27.0_f64.sqrt();
        assert!((zs[0] + z).abs() < 1e-9 && (zs[1] - z).abs() < 1e-9);
    }

    #[test]
    fn exact_sphere_cylinder_non_coaxial_defers() {
        // Cylinder axis offset from the sphere center → quartic curve, deferred.
        let sphere = SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), 6.0).unwrap();
        let cyl =
            CylindricalSurface::new(Point3::new(2.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 3.0)
                .unwrap();
        assert!(
            exact_sphere_cylinder(&sphere, &cyl).unwrap().is_none(),
            "non-coaxial sphere/cylinder defers to the marcher"
        );
    }

    #[test]
    fn exact_sphere_sphere_returns_radical_plane_circle() {
        let s1 = SphericalSurface::new(Point3::new(-2.0, 1.0, 3.0), 5.0).unwrap();
        let s2 = SphericalSurface::new(Point3::new(2.0, 4.0, 3.0), 4.0).unwrap();
        let curves = exact_sphere_sphere(&s1, &s2)
            .unwrap()
            .expect("distinct transversal spheres have an exact arm");
        assert_eq!(curves.len(), 1);
        assert!(
            matches!(&curves[0], ExactIntersectionCurve::Circle(_)),
            "expected an exact circle"
        );
        let ExactIntersectionCurve::Circle(circle) = &curves[0] else {
            return;
        };

        // d=5, r1=5, r2=4: radical plane is 17/5 from c1 along
        // (4/5, 3/5, 0), and the section radius is 4*sqrt(21)/5.
        assert!((circle.center().x() - 18.0 / 25.0).abs() < 1e-12);
        assert!((circle.center().y() - 76.0 / 25.0).abs() < 1e-12);
        assert!((circle.center().z() - 3.0).abs() < 1e-12);
        assert!((circle.radius() - 4.0 * 21.0_f64.sqrt() / 5.0).abs() < 1e-12);
        assert!(circle.normal().dot(Vec3::new(0.8, 0.6, 0.0)) > 1.0 - 1e-12);

        for i in 0..8 {
            let t = std::f64::consts::TAU * f64::from(i) / 8.0;
            let point = circle.evaluate(t);
            assert!(((point - s1.center()).length() - s1.radius()).abs() < 1e-10);
            assert!(((point - s2.center()).length() - s2.radius()).abs() < 1e-10);
        }
    }

    #[test]
    fn exact_sphere_sphere_classifies_non_curve_cases() {
        let unit = SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), 1.0).unwrap();
        let coincident = SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), 1.0).unwrap();
        let concentric_inner = SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), 0.5).unwrap();
        let separated = SphericalSurface::new(Point3::new(3.0, 0.0, 0.0), 1.0).unwrap();
        let tangent = SphericalSurface::new(Point3::new(2.0, 0.0, 0.0), 1.0).unwrap();

        assert!(exact_sphere_sphere(&unit, &coincident).unwrap().is_none());
        assert!(
            exact_sphere_sphere(&unit, &concentric_inner)
                .unwrap()
                .is_some_and(|curves| curves.is_empty())
        );
        assert!(
            exact_sphere_sphere(&unit, &separated)
                .unwrap()
                .is_some_and(|curves| curves.is_empty())
        );
        assert!(exact_sphere_sphere(&unit, &tangent).unwrap().is_none());
    }

    // ── Steinmetz: equal-radius perpendicular cylinders ──────────────────

    /// Distance from `p` to the line through `o` with unit direction `a`.
    fn dist_to_axis(p: Point3, o: Point3, a: Vec3) -> f64 {
        let v = Vec3::new(p.x() - o.x(), p.y() - o.y(), p.z() - o.z());
        let along = v.dot(a);
        (v - a * along).length()
    }

    /// Witness check: every sample of every emitted ellipse lies on BOTH
    /// cylinders (relative axial-distance error) and in that ellipse's own
    /// plane. Returns the max relative on-surface error seen.
    fn assert_steinmetz_on_surfaces(
        curves: &[ExactIntersectionCurve],
        cyl1: &CylindricalSurface,
        cyl2: &CylindricalSurface,
    ) -> f64 {
        let mut max_err = 0.0_f64;
        for curve in curves {
            assert!(
                matches!(curve, ExactIntersectionCurve::Ellipse(_)),
                "Steinmetz seam must be exact ellipses"
            );
            let ExactIntersectionCurve::Ellipse(e) = curve else {
                continue;
            };
            for p in collect_points(curve) {
                let d1 = dist_to_axis(p, cyl1.origin(), cyl1.axis());
                let d2 = dist_to_axis(p, cyl2.origin(), cyl2.axis());
                let err = ((d1 - cyl1.radius()).abs() / cyl1.radius())
                    .max((d2 - cyl2.radius()).abs() / cyl2.radius());
                max_err = max_err.max(err);
                let planar = (p - e.center()).dot(e.normal());
                assert!(planar.abs() < 1e-9, "point off the ellipse plane");
            }
        }
        assert!(
            max_err < 1e-12,
            "ellipse sample off a cylinder surface by {max_err:.3e} (relative)"
        );
        max_err
    }

    #[test]
    fn steinmetz_exact_two_ellipses_canonical() {
        // Cylinder A: axis z through origin; cylinder B: axis x through
        // origin; both radius 2. The seam is the figure-eight pair of
        // bisector-plane ellipses z = ±x.
        let r = 2.0;
        let cyl_z =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), r)
                .unwrap();
        let cyl_x =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), r)
                .unwrap();

        let curves = exact_cylinder_cylinder(&cyl_z, &cyl_x)
            .unwrap()
            .expect("equal-radius perpendicular crossing is the exact arm");
        assert_eq!(curves.len(), 2, "two bisector-plane ellipses");

        let sq2 = 2.0_f64.sqrt();
        for curve in &curves {
            assert!(
                matches!(curve, ExactIntersectionCurve::Ellipse(_)),
                "expected exact Ellipse"
            );
            let ExactIntersectionCurve::Ellipse(e) = curve else {
                continue;
            };
            assert!(
                (e.semi_major() - r * sq2).abs() < 1e-12,
                "semi-major must be the diagonal r√2, got {}",
                e.semi_major()
            );
            assert!(
                (e.semi_minor() - r).abs() < 1e-12,
                "semi-minor must be the cylinder radius"
            );
            assert!(
                e.center().x().abs() < 1e-12
                    && e.center().y().abs() < 1e-12
                    && e.center().z().abs() < 1e-12,
                "centre at the axis crossing (the origin)"
            );
            // Planes: z = x (normal (a2-a1)/√2) and z = -x (normal (a1+a2)/√2);
            // major directions (a1+a2)/√2 and (a1-a2)/√2 up to sign.
            let major_is_sum = e.u_axis().dot(Vec3::new(1.0, 0.0, 1.0)).abs() > 0.999;
            let n = e.normal();
            let expected = if major_is_sum {
                Vec3::new(1.0, 0.0, -1.0)
            } else {
                Vec3::new(1.0, 0.0, 1.0)
            } * FRAC_1_SQRT_2;
            assert!(
                (n - expected).length() < 1e-12,
                "plane normal must be a bisector of the axes, got {n:?}"
            );
        }
        // The majors span the two diagonals — one per ellipse.
        let majors: Vec<Vec3> = curves
            .iter()
            .filter_map(|c| match c {
                ExactIntersectionCurve::Ellipse(e) => Some(e.u_axis()),
                _ => None,
            })
            .collect();
        assert_eq!(majors.len(), 2);
        let dot = majors[0].dot(majors[1]).abs();
        assert!(
            dot < 1e-9,
            "the two major directions must be the orthogonal diagonals"
        );
    }

    #[test]
    fn steinmetz_pinch_points_shared_by_both_ellipses() {
        // The two ellipses touch at p0 ± r·(a1×a2) = (0, ±2, 0): the
        // figure-eight seam. Each ellipse must pass through BOTH points.
        let r = 2.0;
        let cyl_z =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), r)
                .unwrap();
        let cyl_x =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), r)
                .unwrap();
        let curves = exact_cylinder_cylinder(&cyl_z, &cyl_x)
            .unwrap()
            .expect("exact arm fires");
        let pinches = [Point3::new(0.0, r, 0.0), Point3::new(0.0, -r, 0.0)];
        for curve in &curves {
            let pts = collect_points(curve);
            for pinch in &pinches {
                let best = pts
                    .iter()
                    .map(|p| (*p - *pinch).length())
                    .fold(f64::INFINITY, f64::min);
                assert!(
                    best < 1e-9,
                    "ellipse misses the pinch {pinch:?} (closest {best:.3e})"
                );
            }
        }
    }

    #[test]
    fn steinmetz_witness_max_error_below_1e_12() {
        // Canonical axes …
        let r = 2.0;
        let cyl_z =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), r)
                .unwrap();
        let cyl_x =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), r)
                .unwrap();
        let err = assert_steinmetz_on_surfaces(
            &exact_cylinder_cylinder(&cyl_z, &cyl_x)
                .unwrap()
                .expect("exact arm"),
            &cyl_z,
            &cyl_x,
        );
        // General position: axes still perpendicular and crossing, but
        // rotated away from the canonical frame and shifted off the origin.
        let a1 = Vec3::new(0.0, 0.0, 1.0);
        let a2 = Vec3::new(1.0, 1.0, 0.0).normalize().unwrap(); // ⊥ a1, 45° tilt
        let p0 = Point3::new(4.0, -1.0, 7.0);
        let rr = 1.3;
        let cyl1 = CylindricalSurface::new(p0, a1, rr).unwrap();
        let cyl2 = CylindricalSurface::new(
            Point3::new(
                p0.x() + a2.x() * 5.0,
                p0.y() + a2.y() * 5.0,
                p0.z() + a2.z() * 5.0,
            ),
            a2,
            rr,
        )
        .unwrap();
        let curves = exact_cylinder_cylinder(&cyl2, &cyl1)
            .unwrap()
            .expect("general-position crossing is still exact");
        let err2 = assert_steinmetz_on_surfaces(&curves, &cyl1, &cyl2);
        assert!(err.max(err2) < 1e-12);
    }

    #[test]
    fn steinmetz_unequal_radii_fall_through() {
        use crate::traits::ParametricCurve;
        // Shaft r=3 along z through the origin; bore r=1 along x through the
        // axis: unequal radii → the sampled quadratic path, never the exact
        // ellipses. (Regression guard for the breakout-window sampler.)
        let shaft =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 3.0)
                .unwrap();
        let bore =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 15.0), Vec3::new(1.0, 0.0, 0.0), 1.0)
                .unwrap();
        assert!(exact_cylinder_cylinder(&shaft, &bore).unwrap().is_none());

        let curves = intersect_analytic_analytic(
            AnalyticSurface::Cylinder(&shaft),
            AnalyticSurface::Cylinder(&bore),
            16,
        )
        .unwrap();
        assert!(!curves.is_empty(), "bore still breaks out of the shaft");
        for c in &curves {
            let (t0, t1) = c.curve.domain();
            for i in 0..=100 {
                #[allow(clippy::cast_precision_loss)]
                let t = t0 + (t1 - t0) * (i as f64) / 100.0;
                let p = ParametricCurve::evaluate(&c.curve, t);
                let radius = p.x().hypot(p.y());
                // Interpolated (non-exact) path: cubic NURBS misfit ~1e-4.
                assert!((radius - 3.0).abs() < 1e-3, "off the r=3 shaft: {p:?}");
            }
        }
    }

    #[test]
    fn steinmetz_oblique_axes_fall_through() {
        // Equal radii, axes crossing, but tilted 30° off perpendicular: a
        // genuine quartic pair — the exact arm must defer.
        let r = 2.0;
        let angle = 30.0_f64.to_radians();
        let cyl1 = CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), r)
            .unwrap();
        let a2 = Vec3::new(angle.cos(), 0.0, angle.sin()); // 30° off perpendicular
        let cyl2 = CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), a2, r).unwrap();
        assert!(exact_cylinder_cylinder(&cyl1, &cyl2).unwrap().is_none());
        let curves = intersect_analytic_analytic(
            AnalyticSurface::Cylinder(&cyl1),
            AnalyticSurface::Cylinder(&cyl2),
            16,
        )
        .unwrap();
        assert!(
            !curves.is_empty(),
            "oblique equal-radius crossing must still intersect"
        );
    }

    #[test]
    fn steinmetz_skew_axes_fall_through() {
        use crate::traits::ParametricCurve;
        // Perpendicular, equal radius, but the axis LINES do not cross (bore
        // offset 0.5 off the shaft axis): the subtracted equations keep a
        // linear term, so the seam is NOT planar — the sampled window path
        // must still serve it.
        let shaft =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                .unwrap();
        let bore =
            CylindricalSurface::new(Point3::new(0.0, 0.5, 0.0), Vec3::new(1.0, 0.0, 0.0), 1.0)
                .unwrap();
        assert!(exact_cylinder_cylinder(&shaft, &bore).unwrap().is_none());

        let curves = intersect_analytic_analytic(
            AnalyticSurface::Cylinder(&shaft),
            AnalyticSurface::Cylinder(&bore),
            32,
        )
        .unwrap();
        assert!(!curves.is_empty(), "skew equal-radius pair must intersect");
        for c in &curves {
            let (t0, t1) = c.curve.domain();
            for i in 0..=100 {
                #[allow(clippy::cast_precision_loss)]
                let t = t0 + (t1 - t0) * (i as f64) / 100.0;
                let p = ParametricCurve::evaluate(&c.curve, t);
                let on1 = dist_to_axis(p, shaft.origin(), shaft.axis()) - 1.0;
                let on2 = dist_to_axis(p, bore.origin(), bore.axis());
                // Interpolated (non-exact) path: cubic NURBS misfit ~1e-5.
                assert!(
                    on1.abs() < 1e-4 && (on2 - 1.0).abs() < 1e-2,
                    "skew fall-through sample off a surface: on1={on1:.3e} d2={on2:.3e}"
                );
            }
        }
    }

    #[test]
    fn steinmetz_parallel_and_tangent_unchanged() {
        // Coaxial equal-radius cylinders: the dispatch's existing overlap
        // handling (None → marcher) is untouched by the new arm, and
        // disjoint coaxial radii stay empty.
        let exact_none =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                .unwrap();
        let shifted =
            CylindricalSurface::new(Point3::new(5.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 0.5)
                .unwrap();
        assert!(
            exact_cylinder_cylinder(&exact_none, &shifted)
                .unwrap()
                .is_none(),
            "parallel axes never take the Steinmetz arm"
        );
        let curves = intersect_analytic_analytic(
            AnalyticSurface::Cylinder(&exact_none),
            AnalyticSurface::Cylinder(&shifted),
            16,
        )
        .unwrap();
        assert!(
            curves.is_empty(),
            "coaxial different radii: no intersection"
        );
    }

    #[test]
    fn steinmetz_dispatch_emits_two_exact_loops() {
        use crate::traits::ParametricCurve;
        // Through the public entry the canonical Steinmetz pair yields two
        // clean closed curves whose samples lie on BOTH cylinders.
        let r = 2.0;
        let cyl_z =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), r)
                .unwrap();
        let cyl_x =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), r)
                .unwrap();

        let curves = intersect_analytic_analytic(
            AnalyticSurface::Cylinder(&cyl_z),
            AnalyticSurface::Cylinder(&cyl_x),
            16,
        )
        .unwrap();
        assert_eq!(curves.len(), 2, "two seam loops");
        let mut max_err = 0.0_f64;
        for c in &curves {
            let (t0, t1) = c.curve.domain();
            for i in 0..=64 {
                #[allow(clippy::cast_precision_loss)]
                let t = t0 + (t1 - t0) * (i as f64) / 100.0;
                let p = ParametricCurve::evaluate(&c.curve, t);
                let e1 = (dist_to_axis(p, cyl_z.origin(), cyl_z.axis()) - r).abs() / r;
                let e2 = (dist_to_axis(p, cyl_x.origin(), cyl_x.axis()) - r).abs() / r;
                max_err = max_err.max(e1).max(e2);
            }
        }
        assert!(
            max_err < 5e-4,
            "dispatch-level Steinmetz samples off the surfaces by {max_err:.3e}"
        );
    }

    #[test]
    fn disjoint_cylinders_no_intersection() {
        let cyl_a =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 0.5)
                .unwrap();
        let cyl_b =
            CylindricalSurface::new(Point3::new(5.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 0.5)
                .unwrap();

        let curves = intersect_analytic_analytic(
            AnalyticSurface::Cylinder(&cyl_a),
            AnalyticSurface::Cylinder(&cyl_b),
            16,
        )
        .unwrap();

        assert!(curves.is_empty(), "disjoint cylinders should not intersect");
    }

    // ── Oblique plane × cone conic (ellipse / parabola / hyperbola) ──────

    /// Collect 3D points from a returned exact curve, sampling analytic forms.
    fn collect_points(curve: &ExactIntersectionCurve) -> Vec<Point3> {
        use crate::traits::ParametricCurve;
        match curve {
            ExactIntersectionCurve::Circle(c) => (0..=64)
                .map(|i| ParametricCurve::evaluate(c, TAU * f64::from(i) / 64.0))
                .collect(),
            ExactIntersectionCurve::Ellipse(e) => (0..=64)
                .map(|i| ParametricCurve::evaluate(e, TAU * f64::from(i) / 64.0))
                .collect(),
            ExactIntersectionCurve::Points(pts) => pts.clone(),
            ExactIntersectionCurve::Line { point, direction } => (-4..=4)
                .map(|i| *point + *direction * f64::from(i))
                .collect(),
        }
    }

    /// Assert every returned point lies on the plane and the cone surface, on
    /// the real (`v >= 0`) nappe, and within a sane axial bound.
    fn assert_on_plane_and_cone(
        curves: &[ExactIntersectionCurve],
        cone: &ConicalSurface,
        n: Vec3,
        d: f64,
        z_bound: (f64, f64),
    ) {
        assert!(!curves.is_empty(), "expected at least one section curve");
        let mut total = 0;
        for curve in curves {
            for p in collect_points(curve) {
                total += 1;
                let plane_err = (n.x() * p.x() + n.y() * p.y() + n.z() * p.z() - d).abs();
                assert!(
                    plane_err < 1e-9,
                    "point off plane by {plane_err:.2e}: {p:?}"
                );
                let (u, v) = cone.project_point(p);
                let q = cone.evaluate(u, v);
                let cone_err =
                    ((p.x() - q.x()).powi(2) + (p.y() - q.y()).powi(2) + (p.z() - q.z()).powi(2))
                        .sqrt();
                assert!(cone_err < 1e-7, "point off cone by {cone_err:.2e}: {p:?}");
                assert!(v >= -1e-9, "point on phantom nappe (v={v:.4}): {p:?}");
                assert!(
                    p.z() >= z_bound.0 - 1e-6 && p.z() <= z_bound.1 + 1e-6,
                    "point z={:.4} outside sane bound {z_bound:?}: {p:?}",
                    p.z()
                );
            }
        }
        assert!(total >= 8, "too few section points ({total})");
    }

    #[test]
    fn oblique_plane_cone_ellipse_is_exact_and_on_both() {
        // 45°-half-angle cone (axis +z). A plane tilted only ~16.7° off horizontal
        // has plane-axis angle ≈ 73° > 45° (the cone's half-opening from axis) →
        // ellipse. Must come back as an exact Ellipse, fully on both surfaces.
        let cone = ConicalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            std::f64::consts::FRAC_PI_4,
        )
        .unwrap();
        let n = Vec3::new(0.3, 0.0, 1.0).normalize().unwrap();
        // Plane through (0,0,5): d = n·(0,0,5).
        let d = n.z() * 5.0;
        let curves = exact_plane_cone(&cone, n, d, None).unwrap();
        assert!(
            curves
                .iter()
                .any(|c| matches!(c, ExactIntersectionCurve::Ellipse(_))),
            "oblique steep plane × cone must yield an exact Ellipse"
        );
        // The ellipse straddles z=5; with the 0.3 tilt the z-extent stays modest.
        assert_on_plane_and_cone(&curves, &cone, n, d, (0.0, 12.0));
    }

    #[test]
    fn oblique_plane_cone_wrong_nappe_is_empty() {
        // Same ellipse-regime plane as above, but offset to the FAR side of the
        // apex (z=-5). The +z cone's real (v≥0) nappe is not met — only the
        // phantom v<0 nappe — so the result must be EMPTY, not a phantom ellipse.
        let cone = ConicalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            std::f64::consts::FRAC_PI_4,
        )
        .unwrap();
        let n = Vec3::new(0.3, 0.0, 1.0).normalize().unwrap();
        let d = n.z() * -5.0;
        let curves = exact_plane_cone(&cone, n, d, None).unwrap();
        assert!(
            curves.is_empty(),
            "plane on the phantom-nappe side must yield no real curve, got {}",
            curves.len()
        );
    }

    #[test]
    fn oblique_plane_cone_parabola_on_both_single_branch() {
        // Plane normal at exactly 45° to the axis (= the cone half-opening) → the
        // plane is parallel to a generator → parabola. One unbounded branch.
        let cone = ConicalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            std::f64::consts::FRAC_PI_4,
        )
        .unwrap();
        let n = Vec3::new(1.0, 0.0, 1.0).normalize().unwrap();
        let d = n.x() * 3.0 + n.z() * 3.0; // through (3,0,3)
        let curves = exact_plane_cone(&cone, n, d, None).unwrap();
        assert_eq!(
            curves.len(),
            1,
            "a parabola is a single branch, got {}",
            curves.len()
        );
        // Bounded by r_max = 32·|e|; |e| here is O(few), so allow a wide z window.
        assert_on_plane_and_cone(&curves, &cone, n, d, (0.0, 400.0));
    }

    #[test]
    fn oblique_plane_cone_hyperbola_real_nappe_only() {
        // Faithful scooplabel lip-foot geometry: a 45° cone with axis −z and
        // apex at (−59,−59,15.85) (a bin corner), cut by the upper ramp tread
        // plane n=(0,0.99518,0.09802), d=−58.36056. The plane is nearly parallel
        // to the axis (cos≈0.098) → plane-axis angle ≈ 5.6° < 45° → hyperbola.
        // The downward real nappe is hit by exactly one branch; the phantom
        // upward nappe (and the asymptote runaway) must NOT appear, and the arc
        // must stay near the apex (the plane is ~1.2 mm from it).
        let cone = ConicalSurface::new(
            Point3::new(-59.0, -59.0, 15.85),
            Vec3::new(0.0, 0.0, -1.0),
            std::f64::consts::FRAC_PI_4,
        )
        .unwrap();
        let n = Vec3::new(0.0, 0.995_18, 0.098_02).normalize().unwrap();
        let d = -58.360_56;
        let cos_theta = n.dot(cone.axis()).abs();
        assert!(cos_theta < 0.2, "expected a shallow (hyperbola) plane");
        let curves = exact_plane_cone(&cone, n, d, None).unwrap();
        // Real downward nappe only: never above the apex (z=15.85). The vertex is
        // ~1.2 mm from the apex, so the bounded arc stays within a few mm of it.
        assert_on_plane_and_cone(&curves, &cone, n, d, (5.0, 15.85));
        // Every returned curve is sampled Points (no false Circle/Ellipse).
        for c in &curves {
            assert!(
                matches!(c, ExactIntersectionCurve::Points(_)),
                "hyperbola must be sampled Points, not a closed conic"
            );
        }
    }

    /// A narrow bore breaking out of a wide shaft: the two cylinders meet only
    /// over two opposed angular WINDOWS of the shaft, not its whole sweep.
    ///
    /// The sampler solves a quadratic in the shaft's axial parameter at each
    /// angle and skips angles with no real root. Concatenating the survivors
    /// into one loop chorded straight across the skipped gap, and the
    /// interpolated curve dived through the shaft's interior: a r=1 bore
    /// through a r=3 shaft produced a "breakout circle" reaching radius 0.18
    /// where every point must sit at exactly 3. Nothing downstream could
    /// notice until the tessellator started honouring inner wires, at which
    /// point the drilled wall collapsed toward the axis.
    ///
    /// Every point of every returned curve must lie ON the shaft.
    #[test]
    fn narrow_bore_breakout_stays_on_the_shaft() {
        use crate::traits::ParametricCurve;
        for bore_r in [0.5, 1.0, 2.0, 2.9] {
            let shaft =
                CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 3.0)
                    .unwrap();
            let bore = CylindricalSurface::new(
                Point3::new(0.0, 0.0, 15.0),
                Vec3::new(1.0, 0.0, 0.0),
                bore_r,
            )
            .unwrap();

            let curves = algebraic_cylinder_cylinder(&shaft, &bore)
                .unwrap()
                .expect("non-parallel axes take the algebraic path");
            assert!(
                !curves.is_empty(),
                "bore r={bore_r} must break out of the shaft"
            );

            for c in &curves {
                let (t0, t1) = c.curve.domain();
                for i in 0..=200 {
                    #[allow(clippy::cast_precision_loss)]
                    let t = t0 + (t1 - t0) * (i as f64) / 200.0;
                    let p = ParametricCurve::evaluate(&c.curve, t);
                    let radius = p.x().hypot(p.y());
                    assert!(
                        (radius - 3.0).abs() < 1e-3,
                        "bore r={bore_r}: breakout point at radius {radius} is off the r=3 shaft"
                    );
                }
            }
        }
    }

    /// Every sampled cylinder-cylinder section lies within the B7 weld band
    /// of both cylinders, so trimming vertices computed on either wall attach
    /// to it. The 128-angle `u` grid this replaced cut the square-root turn
    /// at each window's tangency off: the plate repro's bore × tunnel oval
    /// strayed 2.3e-4 from the walls and a tilted r 0.4 cutter's oval 1.8e-2,
    /// against a weld band of 1e-5. Both argument orders are read: each
    /// cylinder is the sampled one once.
    #[test]
    fn sampled_cylinder_sections_stay_on_both_walls() {
        use crate::traits::ParametricCurve;
        let off = |c: &CylindricalSurface, p: Point3| {
            let q = p - c.origin();
            ((q - c.axis() * q.dot(c.axis())).length() - c.radius()).abs()
        };
        let cyl = |o: [f64; 3], a: [f64; 3], r: f64| {
            CylindricalSurface::new(
                Point3::new(o[0], o[1], o[2]),
                Vec3::new(a[0], a[1], a[2]),
                r,
            )
            .unwrap()
        };
        let bore = cyl([5.0, 5.0, -1.0], [0.0, 0.0, 1.0], 2.0);
        let (s30, c30) = std::f64::consts::FRAC_PI_6.sin_cos();
        let pairs = [
            // Each wall meets the other over an angular window: one oval.
            (
                "bore × tunnel",
                bore.clone(),
                cyl([-1.0, 6.0, 2.0], [1.0, 0.0, 0.0], 1.2),
            ),
            // A tilted narrow cutter: windows on the bore, a full turn on it.
            (
                "bore × tilted r 0.4",
                bore.clone(),
                cyl([7.0, 3.0, -1.0], [0.0, 0.5f64.sin(), 0.5f64.cos()], 0.4),
            ),
            // The oblique r 0.8 cutter: two windows on the bore, two closed
            // branches on the cutter.
            (
                "bore × oblique r 0.8",
                bore,
                cyl([5.0, 5.0, 2.3], [c30, s30, 0.0], 0.8),
            ),
            (
                "shaft × r 2.9 bore",
                cyl([0.0; 3], [0.0, 0.0, 1.0], 3.0),
                cyl([0.0, 0.0, 15.0], [1.0, 0.0, 0.0], 2.9),
            ),
            // A drill 1e-3 short of internal tangency with a bar: two
            // windows on the bar split by 0.028 rad, under the grid step.
            (
                "bar × near-tangent drill",
                cyl([-30.0, 0.0, 0.0], [1.0, 0.0, 0.0], 10.0),
                cyl([0.0, 3.0, -30.0], [0.0, 0.0, 1.0], 6.999),
            ),
        ];
        for (name, a, b) in pairs {
            for (first, second) in [(&a, &b), (&b, &a)] {
                let curves = algebraic_cylinder_cylinder(first, second)
                    .unwrap()
                    .expect("non-parallel axes take the algebraic path");
                assert!(!curves.is_empty(), "{name}: the cylinders meet");
                if name == "bar × near-tangent drill" {
                    // Two ovals on the bar, two closed branches on the drill;
                    // one bridged loop is the defect.
                    assert_eq!(curves.len(), 2, "{name}: the two loops stay apart");
                }
                for c in &curves {
                    let (t0, t1) = c.curve.domain();
                    let start = ParametricCurve::evaluate(&c.curve, t0);
                    let end = ParametricCurve::evaluate(&c.curve, t1);
                    assert!((start - end).length() < 1e-12, "{name}: a section closes");
                    let worst = (0..=4000)
                        .map(|i| {
                            let t = (t1 - t0).mul_add(f64::from(i) / 4000.0, t0);
                            let p = ParametricCurve::evaluate(&c.curve, t);
                            off(first, p).max(off(second, p))
                        })
                        .fold(0.0_f64, f64::max);
                    assert!(
                        worst <= 2.0 * CYL_CYL_FIT_TARGET,
                        "{name}: section strays {worst:e} from the walls"
                    );
                }
            }
        }
    }

    /// Nearly parallel axes (sine 1e-4) meeting at the origin, radii 3 and 1:
    /// sampled around the r 3 cylinder the quadratic's discriminant clamp
    /// admitted non-real pairs, and that order returned two curves up to
    /// 0.846 off the r 1 cylinder; sampled around the r 1 cylinder the fit
    /// stopped at the sample ceiling over target and was accepted anyway.
    /// Clamped roots off the partner are now no roots, an over-target fit is
    /// refused whole, and the public intersection takes the order that
    /// holds: in either argument order every curve lies on both walls.
    #[test]
    fn nearly_parallel_cylinders_never_return_an_off_wall_section() {
        use crate::traits::ParametricCurve;
        let sine = 1e-4_f64;
        let wide =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 3.0)
                .unwrap();
        let narrow = CylindricalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(sine, 0.0, sine.mul_add(-sine, 1.0).sqrt()),
            1.0,
        )
        .unwrap();
        let off = |c: &CylindricalSurface, p: Point3| {
            let q = p - c.origin();
            ((q - c.axis() * q.dot(c.axis())).length() - c.radius()).abs()
        };
        let worst_of = |c: &IntersectionCurve, a: &CylindricalSurface, b: &CylindricalSurface| {
            let (t0, t1) = c.curve.domain();
            (0..=4000)
                .map(|i| {
                    let t = (t1 - t0).mul_add(f64::from(i) / 4000.0, t0);
                    let p = ParametricCurve::evaluate(&c.curve, t);
                    off(a, p).max(off(b, p))
                })
                .fold(0.0_f64, f64::max)
        };
        // Sampled in either order the section is on both walls or refused
        // whole.
        let mut held = 0;
        for (first, second) in [(&wide, &narrow), (&narrow, &wide)] {
            if let Some(curves) = algebraic_cylinder_cylinder(first, second).unwrap() {
                held += 1;
                assert_eq!(curves.len(), 2, "both branches or none");
                for c in &curves {
                    let worst = worst_of(c, first, second);
                    assert!(
                        worst <= 2.0 * CYL_CYL_FIT_TARGET,
                        "sampled section strays {worst:e}"
                    );
                }
            }
        }
        assert!(held > 0, "one sampling order holds");
        let mut counts = Vec::new();
        for (first, second) in [(&wide, &narrow), (&narrow, &wide)] {
            let curves = intersect_analytic_analytic(
                AnalyticSurface::Cylinder(first),
                AnalyticSurface::Cylinder(second),
                32,
            )
            .unwrap();
            counts.push(curves.len());
            for c in &curves {
                let worst = worst_of(c, first, second);
                assert!(
                    worst <= 2.0 * CYL_CYL_FIT_TARGET,
                    "section strays {worst:e}"
                );
                // The points' parameters belong to the surfaces in the
                // caller's order, whichever order was sampled.
                for ip in &c.points {
                    let p1 = first.evaluate(ip.param1.0, ip.param1.1);
                    let p2 = second.evaluate(ip.param2.0, ip.param2.1);
                    assert!((p1 - ip.point).length() < 1e-6 && (p2 - ip.point).length() < 1e-6);
                }
            }
        }
        assert_eq!(counts, [2, 2], "both orders give the two branches");
    }

    /// Radii 1 and 20, axes through the origin along `z` and at sine 1e-4 to
    /// it: the walls meet only in two closed loops near `z = ±2e5`,
    /// `z = (cos u · cos φ ± √(400 − sin² u)) / sin φ` over the narrow wall's
    /// angle `u`. Each loop climbs 1e4 along the axis per unit of radius.
    /// Chord-length fit parameters left the narrow-first fit 1e-5 off at the
    /// sample ceiling, and `1 − α²` cancellation put the wide-first roots
    /// 0.04 off; both orders refused and the marcher, searching `|v| <= 1`,
    /// returned no section at all. The stable form, tried once the direct one
    /// refuses in both orders, gives two distinct complete loops on both
    /// walls in either order.
    /// Radius-5 cylinders whose axes cross at the origin, `z` and
    /// `(sin 10°, 0, cos 10°)`: the section is the two plane ellipses
    /// `z = cot(5°)·x` and `z = −tan(5°)·x`, which meet at the crossings
    /// `(0, ±5, 0)`. The ordered roots of the sampled quadratic swap branches
    /// at the crossings; a fit rounding those corners stayed 6.9e-7 from both
    /// walls but at least 2.8e-3 from each crossing. Checked here by plane
    /// membership, both crossings and one turn per branch, independently of
    /// the wall residual.
    #[test]
    fn equal_radius_oblique_crossing_keeps_both_ellipses() {
        use crate::traits::ParametricCurve;
        let half = 5.0_f64.to_radians();
        let tilt = 2.0 * half;
        let z_axis =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 5.0)
                .unwrap();
        let tilted = CylindricalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(tilt.sin(), 0.0, tilt.cos()),
            5.0,
        )
        .unwrap();
        // The public exact arm stays perpendicular-only.
        assert!(exact_cylinder_cylinder(&z_axis, &tilted).unwrap().is_none());
        let crossings = [Point3::new(0.0, 5.0, 0.0), Point3::new(0.0, -5.0, 0.0)];
        // Plane `z = slope·x` written as a unit normal.
        let planes = [1.0 / half.tan(), -half.tan()].map(|slope: f64| {
            let n = Vec3::new(-slope, 0.0, 1.0);
            n * (1.0 / n.length())
        });
        let off = |c: &CylindricalSurface, p: Point3| {
            let q = p - c.origin();
            ((q - c.axis() * q.dot(c.axis())).length() - c.radius()).abs()
        };
        for (first, second) in [(&z_axis, &tilted), (&tilted, &z_axis)] {
            // The sampled quadratic alone never reports a fit that misses the
            // crossings: it qualifies one through them or refuses.
            for fit in [CylCylFit::Direct, CylCylFit::Stable] {
                if let Some(curves) = sample_cylinder_cylinder(first, second, fit, None).unwrap() {
                    for c in &curves {
                        for &x in &crossings {
                            let miss = curve_distance(&c.curve, x);
                            assert!(
                                miss <= CYL_CYL_FIT_TARGET,
                                "{fit:?} misses {x:?} by {miss:e}"
                            );
                        }
                    }
                }
            }
            let curves = intersect_analytic_analytic(
                AnalyticSurface::Cylinder(first),
                AnalyticSurface::Cylinder(second),
                32,
            )
            .unwrap();
            assert_eq!(curves.len(), 2, "two ellipses");
            let mut planes_hit = Vec::new();
            for c in &curves {
                let (t0, t1) = c.curve.domain();
                let pts: Vec<Point3> = (0..=4000)
                    .map(|i| {
                        ParametricCurve::evaluate(
                            &c.curve,
                            (t1 - t0).mul_add(f64::from(i) / 4000.0, t0),
                        )
                    })
                    .collect();
                // One plane holds the whole branch.
                let plane = planes
                    .iter()
                    .position(|n| {
                        pts.iter()
                            .all(|p| Vec3::new(p.x(), p.y(), p.z()).dot(*n).abs() < 1e-9)
                    })
                    .expect("each branch lies in one of the two planes");
                planes_hit.push(plane);
                // Both crossings lie on it.
                for &x in &crossings {
                    let miss = curve_distance(&c.curve, x);
                    assert!(miss < 1e-9, "branch misses the crossing {x:?} by {miss:e}");
                }
                // It turns once about the crossing point, closed.
                let turn: f64 = pts
                    .windows(2)
                    .map(|w| {
                        let d = w[1].y().atan2(w[1].x()) - w[0].y().atan2(w[0].x());
                        (d + std::f64::consts::PI).rem_euclid(TAU) - std::f64::consts::PI
                    })
                    .sum();
                assert!((turn.abs() - TAU).abs() < 1e-9, "turn {turn}");
                assert!((pts[0] - pts[4000]).length() < 1e-12);
                let worst = pts
                    .iter()
                    .map(|&p| off(first, p).max(off(second, p)))
                    .fold(0.0_f64, f64::max);
                assert!(worst < 1e-9, "on both walls: {worst:e}");
                // The points' parameters belong to the caller's order.
                for ip in &c.points {
                    let p1 = first.evaluate(ip.param1.0, ip.param1.1);
                    let p2 = second.evaluate(ip.param2.0, ip.param2.1);
                    assert!((p1 - ip.point).length() < 1e-9 && (p2 - ip.point).length() < 1e-9);
                }
            }
            planes_hit.sort_unstable();
            assert_eq!(planes_hit, [0, 1], "one ellipse per plane");
        }
    }

    /// Largest distance from either wall over the curve (4000 evaluations)
    /// and its sample points, measured as `|q − a(q·a)| − r`.
    fn crossing_wall_error(
        first: &CylindricalSurface,
        second: &CylindricalSurface,
        c: &IntersectionCurve,
    ) -> f64 {
        use crate::traits::ParametricCurve;
        let off = |cyl: &CylindricalSurface, p: Point3| {
            let q = p - cyl.origin();
            ((q - cyl.axis() * q.dot(cyl.axis())).length() - cyl.radius()).abs()
        };
        let (t0, t1) = c.curve.domain();
        (0..=4000)
            .map(|i| {
                ParametricCurve::evaluate(&c.curve, (t1 - t0).mul_add(f64::from(i) / 4000.0, t0))
            })
            .chain(c.points.iter().map(|ip| ip.point))
            .map(|p| off(first, p).max(off(second, p)))
            .fold(0.0_f64, f64::max)
    }

    /// Public answer for a pair near an equal-radius crossing that the
    /// shortcut must not take: an explicit refusal, or non-empty loops that
    /// lie on the actual section (not only on both walls) and pass through
    /// no crossing `xs`. Never an empty success.
    fn assert_near_crossing_refused_or_on_section(
        first: &CylindricalSurface,
        second: &CylindricalSurface,
        crossings: &[Point3],
        label: &str,
    ) {
        assert!(
            equal_radius_crossing_ellipses(first, second)
                .unwrap()
                .is_none(),
            "{label}: crossing shortcut"
        );
        match intersect_analytic_analytic(
            AnalyticSurface::Cylinder(first),
            AnalyticSurface::Cylinder(second),
            32,
        ) {
            Err(MathError::ResourceLimitExceeded { .. }) => {}
            Err(e) => panic!("{label}: unexpected error {e:?}"),
            Ok(curves) => {
                assert!(!curves.is_empty(), "{label}: empty success");
                assert!(
                    on_cylinder_section(first, second, &curves),
                    "{label}: off the section"
                );
                for c in &curves {
                    let worst = crossing_wall_error(first, second, c);
                    assert!(
                        worst <= CYL_CYL_FIT_TARGET,
                        "{label}: off the walls {worst:e}"
                    );
                    let through = crossings
                        .iter()
                        .all(|&x| curve_distance(&c.curve, x) < 1e-9);
                    assert!(!through, "{label}: through both crossings");
                }
            }
        }
    }

    /// Radii 10000 and 10000.000009 at 10° with axes through the origin pass
    /// a relative `1e-9` equality test, but the section is two disjoint loops:
    /// the crossing ellipses stayed 9e-6 from the wider wall. The sampled
    /// loops stay 1.7e-7 from both walls, yet near their closest approach,
    /// where the walls are nearly tangent, the fit passes 4.79e-4 from the
    /// actual section (checked against the closed-form roots in
    /// `section_distance_matches_the_closed_form_roots`). Neither is
    /// qualified: both orders refuse explicitly or return loops on the
    /// section.
    #[test]
    fn nearly_equal_radii_never_take_the_crossing_shortcut() {
        let tilt = 10.0_f64.to_radians();
        let z_axis = CylindricalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            10_000.0,
        )
        .unwrap();
        let tilted = CylindricalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(tilt.sin(), 0.0, tilt.cos()),
            10_000.000_009,
        )
        .unwrap();
        let crossings = [
            Point3::new(0.0, 10_000.0, 0.0),
            Point3::new(0.0, -10_000.0, 0.0),
        ];
        for (first, second) in [(&z_axis, &tilted), (&tilted, &z_axis)] {
            assert_near_crossing_refused_or_on_section(first, second, &crossings, "1e4 at 10°");
        }
    }

    /// The section distance used to qualify near-crossing fits agrees with
    /// the closed form: on the 10° pair of radii 10000 and 10000.000009, the
    /// point `wp` of the sampled loop (1.7e-7 from both walls) lies 4.787e-4
    /// from the section, found independently by scanning the exact roots
    /// `v(θ)` of `sin²α·v² − 2r·cosθ·sinα·cosα·v + (r − R)(r + R) −
    /// r²cos²θ·sin²α = 0` over `θ` in steps of `1e-10`.
    #[test]
    fn section_distance_matches_the_closed_form_roots() {
        let tilt = 10.0_f64.to_radians();
        let z_axis = CylindricalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            10_000.0,
        )
        .unwrap();
        let tilted = CylindricalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(tilt.sin(), 0.0, tilt.cos()),
            10_000.000_009,
        )
        .unwrap();
        let wp = Point3::new(
            -0.410_381_654_486_029_8,
            9_999.999_991_655_737,
            1.070_881_813_987_737_2,
        );
        for (first, second) in [(&z_axis, &tilted), (&tilted, &z_axis)] {
            let d = distance_to_cylinder_section(first, second, wp).unwrap();
            assert!((d - 4.787e-4).abs() < 2e-6, "section distance {d:e}");
        }
    }

    /// Radius-5 axes `z` and `(s, 0, √(1 − s²))`, `s = 1e-4`, through the
    /// origin. Radii 5 and `5.next_up()` (one ulp apart): the sampled loops
    /// kept 7.9e-8 from both walls but passed 1.3e-3 and more from the
    /// section. Equal radii 5 with the tilted origin at
    /// `(0, f64::from_bits(1), 0)`: the offset times `s` underflowed to zero
    /// in the exact triple product, which read the skew axes as crossing.
    /// Both orders now refuse explicitly or return loops on the section.
    #[test]
    fn near_crossing_one_ulp_radius_and_underflowed_skew_are_not_crossings() {
        let s = 1e-4_f64;
        let tilt = Vec3::new(s, 0.0, s.mul_add(-s, 1.0).sqrt());
        let origin = Point3::new(0.0, 0.0, 0.0);
        let up = Vec3::new(0.0, 0.0, 1.0);
        let crossings = [Point3::new(0.0, 5.0, 0.0), Point3::new(0.0, -5.0, 0.0)];
        let z_axis = CylindricalSurface::new(origin, up, 5.0).unwrap();
        let wider = CylindricalSurface::new(origin, tilt, 5.0_f64.next_up()).unwrap();
        let denormal =
            CylindricalSurface::new(Point3::new(0.0, f64::from_bits(1), 0.0), tilt, 5.0).unwrap();
        assert_eq!(
            axes_coplanarity(origin, up, denormal.origin(), tilt),
            None,
            "an underflowed offset stays undecided"
        );
        for (label, other) in [("one ulp of radius", &wider), ("denormal skew", &denormal)] {
            for (first, second) in [(&z_axis, other), (other, &z_axis)] {
                assert_near_crossing_refused_or_on_section(first, second, &crossings, label);
            }
        }
    }

    /// Radius-5 axes `z` and `(s, 0, √(1 − s²))`, `s = 1e-4`, the tilted
    /// one offset along the common normal `y` by `g`, placed at the origin,
    /// far along `z` (`(0, 0, 1e8)`), translated to `(0, 1e8, 0)` and to
    /// `(3e7, 1e8, −2e7)`. A skew bound scaled by the whole origin
    /// separation, then by the coordinates the normal sees, allowed 1.42e-6
    /// and 7.1e-7 and returned two crossing ellipses for `g = 1e-7` (stored
    /// as 1.04e-7 at `y = 1e8`). Decided exactly, every `g = 1e-7` pair
    /// refuses the shortcut and the public answer is an explicit refusal or
    /// loops on both walls, never a section through the crossings nor an
    /// empty success; every `g = 0` control keeps both ellipses through the
    /// crossings `p₀ ± 5·ŷ`. Both orders.
    #[test]
    fn crossing_skew_is_decided_exactly_at_the_origin_and_translated() {
        let s = 1e-4_f64;
        let tilt = Vec3::new(s, 0.0, s.mul_add(-s, 1.0).sqrt());
        let up = Vec3::new(0.0, 0.0, 1.0);
        // (z-axis origin, tilted origin before the offset, crossing point)
        let placements = [
            (Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 0.0, 0.0)),
            (Point3::new(0.0, 0.0, 1e8), Point3::new(0.0, 0.0, 0.0)),
            (Point3::new(0.0, 1e8, 0.0), Point3::new(0.0, 1e8, 0.0)),
            (Point3::new(3e7, 1e8, -2e7), Point3::new(3e7, 1e8, -2e7)),
        ];
        for (z_origin, tilted_origin) in placements {
            let crossings = [5.0, -5.0].map(|y| tilted_origin + Vec3::new(0.0, y, 0.0));
            for gap in [0.0, 1e-7] {
                let z_axis = CylindricalSurface::new(z_origin, up, 5.0).unwrap();
                let tilted =
                    CylindricalSurface::new(tilted_origin + Vec3::new(0.0, gap, 0.0), tilt, 5.0)
                        .unwrap();
                for (first, second) in [(&z_axis, &tilted), (&tilted, &z_axis)] {
                    let label = format!("{z_origin:?} gap {gap:e}");
                    let shortcut = equal_radius_crossing_ellipses(first, second).unwrap();
                    let public = intersect_analytic_analytic(
                        AnalyticSurface::Cylinder(first),
                        AnalyticSurface::Cylinder(second),
                        32,
                    );
                    if gap > 0.0 {
                        assert!(shortcut.is_none(), "{label}: shortcut on skew axes");
                        match public {
                            Err(MathError::ResourceLimitExceeded { .. }) => {}
                            Err(e) => panic!("{label}: unexpected error {e:?}"),
                            Ok(curves) => {
                                assert!(!curves.is_empty(), "{label}: empty success");
                                for c in &curves {
                                    let worst = crossing_wall_error(first, second, c);
                                    assert!(
                                        worst <= CYL_CYL_FIT_TARGET,
                                        "{label}: off the walls by {worst:e}"
                                    );
                                    let through = crossings
                                        .iter()
                                        .all(|&x| curve_distance(&c.curve, x) < 1e-9);
                                    assert!(!through, "{label}: through both crossings");
                                }
                            }
                        }
                    } else {
                        assert!(shortcut.is_some(), "{label}: control refused");
                        let curves = public.unwrap();
                        assert_eq!(curves.len(), 2, "{label}: two ellipses");
                        for c in &curves {
                            let worst = crossing_wall_error(first, second, c);
                            assert!(
                                worst <= CYL_CYL_FIT_TARGET,
                                "{label}: off the walls by {worst:e}"
                            );
                            for &x in &crossings {
                                let miss = c
                                    .points
                                    .iter()
                                    .map(|ip| (ip.point - x).length())
                                    .fold(f64::INFINITY, f64::min);
                                assert!(miss < 1e-9, "{label}: misses {x:?} by {miss:e}");
                            }
                        }
                    }
                }
            }
        }
    }

    /// Radius-5 cylinders through one origin with axes
    /// `(f64::from_bits(1), 0, 1)` and `(1e-4, 0, √(1 − 1e-8))`: the axes
    /// meet at the origin, so the triple product is exactly zero, but the
    /// subnormal direction product (checked before its zero origin
    /// multiplier) left the predicate undecided and both orders refused. The
    /// zero origin difference now skips its terms: both orders return the two
    /// exact crossing ellipses through `(0, ±5, 0)`, while a nonzero
    /// subnormal skew stays undecided.
    #[test]
    fn shared_origin_with_a_subnormal_direction_keeps_both_ellipses() {
        let s = 1e-4_f64;
        let origin = Point3::new(0.0, 0.0, 0.0);
        let near_z = Vec3::new(f64::from_bits(1), 0.0, 1.0);
        let tilt = Vec3::new(s, 0.0, s.mul_add(-s, 1.0).sqrt());
        let first_axis = CylindricalSurface::new(origin, near_z, 5.0).unwrap();
        let tilted = CylindricalSurface::new(origin, tilt, 5.0).unwrap();
        assert_eq!(
            axes_coplanarity(origin, first_axis.axis(), origin, tilted.axis()),
            Some(true)
        );
        let skew = Point3::new(0.0, f64::from_bits(1), 0.0);
        assert_eq!(
            axes_coplanarity(origin, first_axis.axis(), skew, tilted.axis()),
            None
        );
        let crossings = [Point3::new(0.0, 5.0, 0.0), Point3::new(0.0, -5.0, 0.0)];
        for (first, second) in [(&first_axis, &tilted), (&tilted, &first_axis)] {
            assert!(
                equal_radius_crossing_ellipses(first, second)
                    .unwrap()
                    .is_some()
            );
            let curves = intersect_analytic_analytic(
                AnalyticSurface::Cylinder(first),
                AnalyticSurface::Cylinder(second),
                32,
            )
            .unwrap();
            assert_eq!(curves.len(), 2, "two ellipses");
            for c in &curves {
                let worst = crossing_wall_error(first, second, c);
                assert!(worst <= CYL_CYL_FIT_TARGET, "off the walls by {worst:e}");
                for &x in &crossings {
                    let miss = c
                        .points
                        .iter()
                        .map(|ip| (ip.point - x).length())
                        .fold(f64::INFINITY, f64::min);
                    assert!(miss < 1e-9, "misses {x:?} by {miss:e}");
                    let miss = curve_distance(&c.curve, x);
                    assert!(miss < 1e-9, "curve misses {x:?} by {miss:e}");
                }
                for ip in &c.points {
                    let p1 = first.evaluate(ip.param1.0, ip.param1.1);
                    let p2 = second.evaluate(ip.param2.0, ip.param2.1);
                    assert!((p1 - ip.point).length() < 1e-9 && (p2 - ip.point).length() < 1e-9);
                }
            }
        }
    }

    /// [`axes_coplanarity`], which must decide.
    fn decided_coplanar(o1: Point3, a1: Vec3, o2: Point3, a2: Vec3) -> bool {
        axes_coplanarity(o1, a1, o2, a2).expect("decided")
    }

    /// The coplanarity predicate is exact: one ulp of offset at `1e8` is
    /// skew, a triple product whose naive evaluation cancels to zero still
    /// reports skew, and lines in one stored plane report coplanar.
    #[test]
    fn axes_coplanarity_is_exact() {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let o = Point3::new(0.0, 1e8, 0.0);
        assert!(decided_coplanar(o, z, o, x));
        // One ulp of `1e8` along the common normal.
        let ulp = 1e8_f64.next_up() - 1e8;
        let skew = Point3::new(0.0, 1e8 + ulp, 0.0);
        assert!(!decided_coplanar(o, z, skew, x));
        assert!(!decided_coplanar(skew, x, o, z));
        // Lines along `x` through `(0, 1e8, 0)` and along `(0, 1, −1)`
        // through `(0, 1e-9, 1e8)` miss by `1e-9 / √2`. The triple product
        // is `δ_y + δ_z`; `δ_y = 1e-9 − 1e8` rounds to `−1e8`, so the naive
        // evaluation cancels to zero. The subtraction error keeps it skew.
        let (o1, o2) = (Point3::new(0.0, 1e8, 0.0), Point3::new(0.0, 1e-9, 1e8));
        let (u, v) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, -1.0));
        let naive = o2 - o1;
        let naive = Vec3::new(naive.x(), naive.y(), naive.z()).dot(u.cross(v));
        assert!(naive.abs() <= 0.0, "naive triple product {naive:e}");
        assert!(!decided_coplanar(o1, u, o2, v));
        assert!(!decided_coplanar(o2, v, o1, u));
        // Oblique lines in the plane `y = 1e8` are coplanar; one ulp off it
        // they are not.
        let (u, v) = (Vec3::new(0.1, 0.0, 0.3), Vec3::new(0.7, 0.0, 0.2));
        assert!(decided_coplanar(o, u, o + Vec3::new(5.0, 0.0, -3.0), v));
        assert!(!decided_coplanar(o, u, skew, v));
    }

    /// Equal-radius axes `1e-9` apart in the skew direction at radius 5,
    /// inside the old `1e-9·r` gate, do not meet: the crossing shortcut is
    /// limited to axes meeting to rounding of the pair's scale.
    #[test]
    fn skew_equal_radius_axes_never_take_the_crossing_shortcut() {
        let tilt = 10.0_f64.to_radians();
        let z_axis =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 5.0)
                .unwrap();
        let skew = CylindricalSurface::new(
            Point3::new(0.0, 1e-9, 0.0),
            Vec3::new(tilt.sin(), 0.0, tilt.cos()),
            5.0,
        )
        .unwrap();
        for (first, second) in [(&z_axis, &skew), (&skew, &z_axis)] {
            assert!(
                equal_radius_crossing_ellipses(first, second)
                    .unwrap()
                    .is_none()
            );
        }
    }

    /// Radius-5 axes `z` and `(s, 0, √(1 − s²))`, `s = 1.01e-6`, with origins
    /// one unit along each axis from their crossing at the origin. The
    /// semi-major `r / √(1 − (m̂·a₁)²)` cancelled to 1.29e-3 off the walls;
    /// read as `r / |m̂ × a|` the ellipses stay on both walls and through the
    /// crossings `(0, ±5, 0)`, in both orders.
    #[test]
    fn equal_radius_crossing_at_a_tiny_angle_stays_on_both_walls() {
        let s = 1.01e-6_f64;
        let tilt = Vec3::new(s, 0.0, s.mul_add(-s, 1.0).sqrt());
        let z_axis =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 0.0, 1.0), 5.0)
                .unwrap();
        let tilted = CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0) + tilt, tilt, 5.0).unwrap();
        let crossings = [Point3::new(0.0, 5.0, 0.0), Point3::new(0.0, -5.0, 0.0)];
        for (first, second) in [(&z_axis, &tilted), (&tilted, &z_axis)] {
            let curves = equal_radius_crossing_ellipses(first, second)
                .unwrap()
                .expect("true crossing");
            assert_eq!(curves.len(), 2);
            for c in &curves {
                let worst = crossing_wall_error(first, second, c);
                assert!(worst <= CYL_CYL_FIT_TARGET, "off the walls by {worst:e}");
                for &x in &crossings {
                    let miss = c
                        .points
                        .iter()
                        .map(|ip| (ip.point - x).length())
                        .fold(f64::INFINITY, f64::min);
                    assert!(miss < 1e-9, "misses the crossing {x:?} by {miss:e}");
                }
            }
            let public = intersect_analytic_analytic(
                AnalyticSurface::Cylinder(first),
                AnalyticSurface::Cylinder(second),
                32,
            )
            .unwrap();
            assert_eq!(public.len(), 2);
        }
    }

    /// Radius-5 axes `z` through `(0, 0, 1e8)` and `(s, 0, √(1 − s²))`,
    /// `s = 1e-4`, through the origin cross at the origin, so the crossings
    /// are `(0, ±5, 0)`. The `1 − (a₁·a₂)²` line parameter put them at
    /// `z ≈ 2.98` with `z` first; anchored on the nearer origin with
    /// cross-product parameters, both orders hit them.
    #[test]
    fn equal_radius_crossing_far_from_one_origin_keeps_the_crossings() {
        let s = 1e-4_f64;
        let z_axis =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 1e8), Vec3::new(0.0, 0.0, 1.0), 5.0)
                .unwrap();
        let tilted = CylindricalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(s, 0.0, s.mul_add(-s, 1.0).sqrt()),
            5.0,
        )
        .unwrap();
        let crossings = [Point3::new(0.0, 5.0, 0.0), Point3::new(0.0, -5.0, 0.0)];
        for (first, second) in [(&z_axis, &tilted), (&tilted, &z_axis)] {
            let curves = intersect_analytic_analytic(
                AnalyticSurface::Cylinder(first),
                AnalyticSurface::Cylinder(second),
                32,
            )
            .unwrap();
            assert_eq!(curves.len(), 2);
            for c in &curves {
                let worst = crossing_wall_error(first, second, c);
                assert!(worst <= CYL_CYL_FIT_TARGET, "off the walls by {worst:e}");
                for &x in &crossings {
                    let miss = c
                        .points
                        .iter()
                        .map(|ip| (ip.point - x).length())
                        .fold(f64::INFINITY, f64::min);
                    assert!(miss < 1e-9, "misses the crossing {x:?} by {miss:e}");
                    let miss = curve_distance(&c.curve, x);
                    assert!(miss < 1e-9, "curve misses the crossing {x:?} by {miss:e}");
                }
            }
        }
    }

    /// A radius-3 drill along `z` at `(35, 10)` touches the cylinder of an R4
    /// fillet (axis along `y` through `x = 36, z = 6`) at `(32, 10, 6)`,
    /// where the walls are tangent and the two root branches meet. A single
    /// fit rounds that corner: the direct form's section passes 2.2e-3 from
    /// the touch point while staying on both walls, the reading the tangent
    /// hole cuts are qualified with (a section through the touch is a
    /// pinched face the builder does not yet carry). The stable form, which
    /// only answers pairs the direct form refuses, never qualifies such a
    /// section in either order.
    #[test]
    fn the_stable_form_refuses_a_meeting_of_the_branches() {
        let drill = CylindricalSurface::new(
            Point3::new(35.0, 10.0, -10.0),
            Vec3::new(0.0, 0.0, 1.0),
            3.0,
        )
        .unwrap();
        let fillet =
            CylindricalSurface::new(Point3::new(36.0, 0.0, 6.0), Vec3::new(0.0, 1.0, 0.0), 4.0)
                .unwrap();
        for (first, second) in [(&drill, &fillet), (&fillet, &drill)] {
            assert!(
                sample_cylinder_cylinder(first, second, CylCylFit::Stable, None)
                    .unwrap()
                    .is_none()
            );
        }
    }

    #[test]
    fn far_loops_of_nearly_parallel_cylinders_are_both_found() {
        use crate::traits::ParametricCurve;
        let sine = 1e-4_f64;
        let narrow =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                .unwrap();
        let wide = CylindricalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(sine, 0.0, sine.mul_add(-sine, 1.0).sqrt()),
            20.0,
        )
        .unwrap();
        let off = |c: &CylindricalSurface, p: Point3| {
            let q = p - c.origin();
            ((q - c.axis() * q.dot(c.axis())).length() - c.radius()).abs()
        };
        let check =
            |curves: &[IntersectionCurve], a: &CylindricalSurface, b: &CylindricalSurface| {
                assert_eq!(curves.len(), 2, "two loops");
                let mut heights = Vec::new();
                for c in curves {
                    let (t0, t1) = c.curve.domain();
                    let pts: Vec<Point3> = (0..=8000)
                        .map(|i| {
                            ParametricCurve::evaluate(
                                &c.curve,
                                (t1 - t0).mul_add(f64::from(i) / 8000.0, t0),
                            )
                        })
                        .collect();
                    let worst = pts
                        .iter()
                        .map(|&p| off(a, p).max(off(b, p)))
                        .fold(0.0_f64, f64::max);
                    assert!(worst <= CYL_CYL_FIT_TARGET, "loop strays {worst:e}");
                    assert!(
                        (pts[0] - pts[8000]).length() < 1e-9,
                        "the loop closes: {:?} {:?}",
                        pts[0],
                        pts[8000]
                    );
                    // Complete: the loop winds once around the narrow axis.
                    let winding: f64 = pts
                        .windows(2)
                        .map(|w| {
                            let d = w[1].y().atan2(w[1].x()) - w[0].y().atan2(w[0].x());
                            (d + std::f64::consts::PI).rem_euclid(TAU) - std::f64::consts::PI
                        })
                        .sum();
                    assert!((winding.abs() - TAU).abs() < 1e-6, "winding {winding}");
                    let z_mid = pts.iter().map(|p| p.z()).sum::<f64>() / pts.len() as f64;
                    heights.push(z_mid);
                }
                heights.sort_by(f64::total_cmp);
                assert!(
                    heights[0] < -1.9e5 && heights[1] > 1.9e5,
                    "one loop near each end: {heights:?}"
                );
            };
        for (first, second) in [(&narrow, &wide), (&wide, &narrow)] {
            // The direct form refuses the pair; the stable form qualifies it
            // in either sampling order.
            assert!(
                algebraic_cylinder_cylinder(first, second)
                    .unwrap()
                    .is_none()
            );
            let sampled = sample_cylinder_cylinder(first, second, CylCylFit::Stable, None)
                .unwrap()
                .expect("each sampling order qualifies the section");
            check(&sampled, first, second);
            let curves = intersect_analytic_analytic(
                AnalyticSurface::Cylinder(first),
                AnalyticSurface::Cylinder(second),
                32,
            )
            .unwrap();
            check(&curves, first, second);
        }
    }

    // ── Coaxial exact ring routes (issue #260) ───────────────────────────

    /// Collect (radius, z) of every exact ring in a result.
    fn rings(curves: &[ExactIntersectionCurve]) -> Vec<(f64, f64)> {
        curves
            .iter()
            .filter_map(|c| match c {
                ExactIntersectionCurve::Circle(c) => Some((c.radius(), c.center().z())),
                _ => None,
            })
            .collect()
    }

    #[test]
    fn coaxial_torus_torus_gives_exact_rings() {
        // t1: R=3, r=1 at the origin; t2: R=2.5, r=1 at z=0.5.
        // Meridian circles (ρ−3)²+z²=1 and (ρ−2.5)²+(z−0.5)²=1 cross at
        // ρ≈2.0886, z≈−0.4114 and ρ≈3.4114, z≈0.9114 (z = ρ − 2.5).
        let t1 = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 3.0, 1.0).unwrap();
        let t2 = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.5), 2.5, 1.0).unwrap();
        let rings = rings(&exact_torus_torus(&t1, &t2).unwrap().unwrap());
        assert_eq!(rings.len(), 2, "two crossings: {rings:?}");
        // Closed form: midpoint (2.75, 0.25) ± √(7/8)·(∓√2/2, ±√2/2).
        let h = 0.875_f64.sqrt();
        let s = 0.5_f64.sqrt();
        let expected = [(2.75 - h * s, 0.25 - h * s), (2.75 + h * s, 0.25 + h * s)];
        for &(er, ez) in &expected {
            assert!(
                rings
                    .iter()
                    .any(|&(r, z)| (r - er).abs() < 1e-9 && (z - ez).abs() < 1e-9),
                "expected ring radius={er} z={ez} in {rings:?}"
            );
        }

        // Every ring point must lie on both tori.
        let curves = exact_torus_torus(&t1, &t2).unwrap().unwrap();
        for c in &curves {
            let ExactIntersectionCurve::Circle(circle) = c else {
                continue;
            };
            for i in 0..16 {
                #[allow(clippy::cast_precision_loss)]
                let t = TAU * f64::from(i) / 16.0;
                let p = crate::traits::ParametricCurve::evaluate(circle, t);
                let (rho, z) = (p.x().hypot(p.y()), p.z());
                let e1 = ((rho - 3.0).powi(2) + z * z).sqrt() - 1.0;
                let e2 = ((rho - 2.5).powi(2) + (z - 0.5).powi(2)).sqrt() - 1.0;
                assert!(
                    e1.abs() < 1e-9 && e2.abs() < 1e-9,
                    "point {p:?} off a torus"
                );
            }
        }
    }

    #[test]
    fn non_coaxial_torus_torus_defers() {
        let t1 = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 3.0, 1.0).unwrap();
        let t2 = ToroidalSurface::new(Point3::new(0.5, 0.0, 0.0), 2.5, 1.0).unwrap();
        assert!(exact_torus_torus(&t1, &t2).unwrap().is_none());
    }

    #[test]
    fn coaxial_torus_cone_gives_exact_rings() {
        // Torus R=2, r=1 at the origin; cone apex (0,0,−1), axis +z, 45°
        // half-angle (m = 1): (t−2)²+(t−1)²=1 → t=1 (ring ρ=1 at z=0) and
        // t=2 (ring ρ=2 at z=1).
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 2.0, 1.0).unwrap();
        let cone = ConicalSurface::new(
            Point3::new(0.0, 0.0, -1.0),
            Vec3::new(0.0, 0.0, 1.0),
            std::f64::consts::FRAC_PI_4,
        )
        .unwrap();
        let rings = rings(&exact_torus_cone(&torus, &cone).unwrap().unwrap());
        assert_eq!(rings.len(), 2, "two crossings: {rings:?}");
        for &(er, ez) in &[(1.0_f64, 0.0_f64), (2.0_f64, 1.0_f64)] {
            assert!(
                rings
                    .iter()
                    .any(|&(r, z)| (r - er).abs() < 1e-9 && (z - ez).abs() < 1e-9),
                "expected ring radius={er} z={ez} in {rings:?}"
            );
        }

        // Off-axis cone defers to the marcher.
        let cone_off = ConicalSurface::new(
            Point3::new(0.5, 0.0, -1.0),
            Vec3::new(0.0, 0.0, 1.0),
            std::f64::consts::FRAC_PI_4,
        )
        .unwrap();
        assert!(exact_torus_cone(&torus, &cone_off).unwrap().is_none());
    }

    #[test]
    fn cone_sphere_apex_requires_a_one_sided_band_and_outgoing_rulings() {
        let apex = Point3::new(1.0, 2.0, 3.0);
        let cone = ConicalSurface::new(apex, Vec3::new(1.0, 2.0, 3.0), 1.0).unwrap();
        // An oblique contact normal, with squared distance 3² + 4² = 5².
        let sphere = SphericalSurface::new(Point3::new(1.0, -1.0, -1.0), 5.0).unwrap();
        let wall = AnalyticSurface::Cone(&cone);
        let ball = AnalyticSurface::Sphere(&sphere);
        let band = Some((0.0, 12.0));
        for (a, b, va, vb) in [(wall, ball, band, None), (ball, wall, None, band)] {
            assert!(
                intersect_analytic_analytic_bounded(a, b, 32, va, vb)
                    .unwrap()
                    .is_empty()
            );
        }
        // Negative v includes the other nappe, which cuts the sphere.
        for range in [None, Some((-12.0, 0.0)), Some((-12.0, 12.0))] {
            assert!(
                algebraic_cone_sphere(&cone, &sphere, range)
                    .unwrap()
                    .is_none()
            );
        }
        // Turn the sphere towards the cone. The apex is still on the
        // sphere and the second root now gives an ordinary section ring.
        let axis = Vec3::new(0.0, 0.0, 1.0);
        let cone = ConicalSurface::new(apex, axis, std::f64::consts::FRAC_PI_4).unwrap();
        let sphere = SphericalSurface::new(apex + axis * 2.0, 2.0).unwrap();
        let rings = algebraic_cone_sphere(&cone, &sphere, band)
            .unwrap()
            .unwrap();
        assert_eq!(rings.len(), 1);
        for p in &rings[0].points {
            assert!((p.point.z() - 5.0).abs() < 1e-12);
        }
    }

    #[test]
    fn cone_sphere_apex_exit_beyond_trim_is_not_a_crossing() {
        let cone = ConicalSurface::new(
            Point3::new(0., 0., 0.),
            Vec3::new(0., 0., 1.),
            std::f64::consts::FRAC_PI_4,
        )
        .unwrap();
        let sphere = SphericalSurface::new(Point3::new(0., 0., f64::EPSILON - 1.), 1.).unwrap();
        let wall = AnalyticSurface::Cone(&cone);
        let ball = AnalyticSurface::Sphere(&sphere);
        // Along every ruling the exit is just under sqrt(2) eps.
        for (hi, clear) in [(f64::EPSILON / 8., true), (f64::EPSILON * 2., false)] {
            let band = Some((0., hi));
            for (a, b, va, vb) in [(wall, ball, band, None), (ball, wall, None, band)] {
                let result = intersect_analytic_analytic_bounded(a, b, 32, va, vb);
                if clear {
                    assert!(result.unwrap().is_empty());
                } else {
                    assert!(matches!(result, Err(MathError::ConvergenceFailure { .. })));
                }
            }
        }
    }

    #[test]
    fn cone_sphere_axis_centred_gives_exact_rings() {
        // Cone apex at the origin, axis +z, 45° half-angle (m = 1); sphere
        // centre (0,0,3), radius 2.5: t²+(t−3)²=6.25 → 2t²−6t+2.75=0 →
        // t = (6±√14)/4 ≈ 2.4354 or 0.5646.
        let cone = ConicalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            std::f64::consts::FRAC_PI_4,
        )
        .unwrap();
        let sphere = SphericalSurface::new(Point3::new(0.0, 0.0, 3.0), 2.5).unwrap();
        let rings = rings(&exact_cone_sphere(&cone, &sphere).unwrap().unwrap());
        assert_eq!(rings.len(), 2, "two crossings: {rings:?}");
        let expected = [(6.0 + 14.0_f64.sqrt()) / 4.0, (6.0 - 14.0_f64.sqrt()) / 4.0];
        for &et in &expected {
            assert!(
                rings
                    .iter()
                    .any(|&(r, z)| (r - et).abs() < 1e-9 && (z - et).abs() < 1e-9),
                "expected ring radius=z={et} in {rings:?}"
            );
        }

        // Sphere centre off the cone axis defers.
        let sphere_off = SphericalSurface::new(Point3::new(0.5, 0.0, 3.0), 2.5).unwrap();
        assert!(exact_cone_sphere(&cone, &sphere_off).unwrap().is_none());
    }

    #[test]
    fn unified_entry_uses_exact_torus_torus_route() {
        // The marcher entry must pick up the exact rings (the NURBS refit of
        // each circle), not a fragmented march.
        let t1 = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 3.0, 1.0).unwrap();
        let t2 = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.5), 2.5, 1.0).unwrap();
        let curves = intersect_analytic_analytic(
            AnalyticSurface::Torus(&t1),
            AnalyticSurface::Torus(&t2),
            16,
        )
        .unwrap();
        assert_eq!(curves.len(), 2, "two exact rings: {:?}", curves.len());
        for c in &curves {
            let (t0, t1) = c.curve.domain();
            for i in 0..=32 {
                #[allow(clippy::cast_precision_loss)]
                let t = t0 + (t1 - t0) * (i as f64) / 32.0;
                let p = crate::traits::ParametricCurve::evaluate(&c.curve, t);
                let (rho, z) = (p.x().hypot(p.y()), p.z());
                let e1 = ((rho - 3.0).powi(2) + z * z).sqrt() - 1.0;
                let e2 = ((rho - 2.5).powi(2) + (z - 0.5).powi(2)).sqrt() - 1.0;
                assert!(
                    e1.abs() < 1e-3 && e2.abs() < 1e-3,
                    "refit ring point {p:?} off a torus"
                );
            }
        }
    }

    // ── Plane variant routing (issues #258, #259) ────────────────────────

    #[test]
    fn plane_plane_returns_exact_line_variant() {
        // z=0 plane × y=0 plane → the x-axis.
        let curves = exact_plane_analytic_bounded(
            AnalyticSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
            Vec3::new(0.0, 1.0, 0.0),
            0.0,
            None,
        )
        .unwrap();
        assert_eq!(curves.len(), 1, "crossing planes give one line");
        let ExactIntersectionCurve::Line { point, direction } = &curves[0] else {
            panic!("expected a Line, got {:?}", curves[0]);
        };
        assert!(
            direction.x().abs() > 1.0 - 1e-9,
            "the line runs along x: {direction:?}"
        );
        assert!(
            point.y().abs() < 1e-12 && point.z().abs() < 1e-12,
            "the line lies in both planes: {point:?}"
        );
    }

    #[test]
    fn parallel_planes_return_no_curve() {
        let curves = exact_plane_analytic_bounded(
            AnalyticSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
            Vec3::new(0.0, 0.0, 1.0),
            2.0,
            None,
        )
        .unwrap();
        assert!(curves.is_empty(), "parallel planes do not intersect");
    }

    #[test]
    fn unified_entry_routes_plane_plane_exactly() {
        use crate::traits::ParametricCurve;
        // The marcher entry must not march a plane pair: one straight
        // degree-1 segment comes back.
        let curves = intersect_analytic_analytic(
            AnalyticSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
            AnalyticSurface::Plane {
                normal: Vec3::new(0.0, 1.0, 0.0),
                d: 0.0,
            },
            8,
        )
        .unwrap();
        assert_eq!(curves.len(), 1);
        let (t0, t1) = curves[0].curve.domain();
        let p0 = ParametricCurve::evaluate(&curves[0].curve, t0);
        let p1 = ParametricCurve::evaluate(&curves[0].curve, t1);
        let dir = (p1 - p0).normalize().unwrap();
        assert!(
            dir.x().abs() > 1.0 - 1e-6,
            "the unified entry's plane/plane curve is the x-axis line: {dir:?}"
        );
    }

    #[test]
    fn unified_entry_routes_plane_cylinder_exactly() {
        use crate::traits::ParametricCurve;
        // z = 3 plane across an r=2 z-axis cylinder → exact circle, no march.
        let cyl =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 2.0)
                .unwrap();
        let curves = intersect_analytic_analytic(
            AnalyticSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 3.0,
            },
            AnalyticSurface::Cylinder(&cyl),
            8,
        )
        .unwrap();
        assert_eq!(curves.len(), 1);
        let (t0, t1) = curves[0].curve.domain();
        // The unified entry returns the sampled (refit) form; the exact
        // circle is available through `exact_plane_analytic_bounded`.
        for i in 0..=64 {
            #[allow(clippy::cast_precision_loss)]
            let t = t0 + (t1 - t0) * (i as f64) / 64.0;
            let p = ParametricCurve::evaluate(&curves[0].curve, t);
            assert!(
                ((p.x().hypot(p.y()) - 2.0).abs() < 1e-4) && (p.z() - 3.0).abs() < 1e-6,
                "point {p:?} must lie on both the cylinder and the plane"
            );
        }
    }

    #[test]
    fn unified_entry_routes_plane_torus_to_sampled_curves() {
        use crate::traits::ParametricCurve;

        // z = 0 plane through the tube centre of an R=3, r=1 torus → the two
        // circles of radius R−r and R+r, kept as refit sampled chains.
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 3.0, 1.0).unwrap();
        let curves = intersect_analytic_analytic(
            AnalyticSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
            AnalyticSurface::Torus(&torus),
            12,
        )
        .unwrap();
        assert!(
            !curves.is_empty(),
            "plane through the tube must yield section curves"
        );
        for c in &curves {
            let (t0, t1) = c.curve.domain();
            for i in 0..=32 {
                #[allow(clippy::cast_precision_loss)]
                let t = t0 + (t1 - t0) * (i as f64) / 32.0;
                let p = ParametricCurve::evaluate(&c.curve, t);
                assert!(
                    p.z().abs() < 1e-4,
                    "plane×torus point {p:?} must lie on the plane"
                );
                let on_torus = ((p.x().hypot(p.y()) - 3.0).powi(2) + p.z().powi(2)).sqrt() - 1.0;
                assert!(
                    on_torus.abs() < 1e-3,
                    "plane×torus point {p:?} must lie on the torus"
                );
            }
        }
    }

    #[test]
    fn band_exit_rejects_a_discontinuous_newton_branch_switch() {
        // These carriers meet in two circles at z = +/-1. An overstepping
        // predictor through the tube centre changes Newton's basin from one
        // circle to the other. A converged parameter bracket at that switch
        // is not a geometric crossing of a carrier's band boundary.
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 3.0, 1.0).unwrap();
        let cylinder =
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 3.0)
                .unwrap();
        let turn = (0.0, std::f64::consts::TAU);
        let end = bisect_band_exit(
            &AnalyticSurface::Torus(&torus),
            &AnalyticSurface::Cylinder(&cylinder),
            &|u, v| torus.evaluate(u, v),
            &|u, v| torus.normal(u, v),
            &|u, v| cylinder.evaluate(u, v),
            &|u, v| cylinder.normal(u, v),
            Point3::new(3.0, 0.0, 1.0),
            Vec3::new(0.0, 0.0, -1.0),
            2.0,
            turn,
            turn,
            turn,
            (-0.25, 2.0),
            true,
            true,
        );
        assert!(end.is_none(), "branch switch accepted as a rim: {end:?}");
    }

    /// B39: a bounded marched trace ends ON the band edge it leaves, not one
    /// step short of it. A torus tube crossing a frustum wall (the B39 unit
    /// cell: R=3/r=0.5 torus, frustum wall between its rims at cone v ∈
    /// [√5, 1.5·√5]) meets the wall in two arcs running rim to rim; each arc
    /// end must sit on a rim to roundoff so the cap-plane sections through the
    /// same rim∩torus crossings chain onto it. Before the fix the ends sat up
    /// to a full march step (~0.02) short.
    #[test]
    fn marched_trace_ends_on_the_band_edge_it_leaves() {
        use crate::traits::ParametricCurve;
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 3.0, 0.5).unwrap();
        let cone = ConicalSurface::new(
            Point3::new(-1.5, 2.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            2.0_f64.atan2(1.0),
        )
        .unwrap();
        let band = (5.0_f64.sqrt(), 1.5 * 5.0_f64.sqrt());
        let curves = intersect_analytic_analytic_bounded(
            AnalyticSurface::Torus(&torus),
            AnalyticSurface::Cone(&cone),
            32,
            None,
            Some(band),
        )
        .unwrap();
        assert_eq!(curves.len(), 2, "two wall arcs, rim to rim");
        for c in &curves {
            let (t0, t1) = c.curve.domain();
            let mut rims = Vec::new();
            for t in [t0, t1] {
                let p = ParametricCurve::evaluate(&c.curve, t);
                let (_, v) = cone.project_point(p);
                let off = (v - band.0).abs().min((v - band.1).abs());
                assert!(off < 1e-9, "trace end {p:?} is {off:e} off the band edge");
                rims.push((v - band.0).abs() < (v - band.1).abs());
                let (u, w) = torus.project_point(p);
                assert!((torus.evaluate(u, w) - p).length() < 1e-9);
            }
            assert_ne!(rims[0], rims[1], "each arc runs from one rim to the other");
        }
    }

    /// The band-edge landing needs a FULL-TUBE torus: a torus fillet patch (a
    /// partial tube band, the imported hammer holder's corner rounds) against
    /// a wall keeps its step-short end. Same wall arcs as the B39 unit cell,
    /// but the torus is a patch whose band still contains both arcs: the
    /// traces leave through the wall's rims exactly as before, yet their ends
    /// must stay off the rim. Landing them on patch-boundary corners took the
    /// hammer holder's shifted intersect to 4 free edges on wasm32 (the WASM
    /// smoke, 2026-09-24) while native libm happened to close it.
    #[test]
    fn torus_patch_marches_keep_their_band_exit() {
        use crate::traits::ParametricCurve;
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 3.0, 0.5).unwrap();
        let cone = ConicalSurface::new(
            Point3::new(-1.5, 2.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            2.0_f64.atan2(1.0),
        )
        .unwrap();
        let band = (5.0_f64.sqrt(), 1.5 * 5.0_f64.sqrt());
        let curves = intersect_analytic_analytic_bounded(
            AnalyticSurface::Torus(&torus),
            AnalyticSurface::Cone(&cone),
            32,
            Some((0.05, 4.5)),
            Some(band),
        )
        .unwrap();
        assert!(!curves.is_empty());
        for c in &curves {
            let (t0, t1) = c.curve.domain();
            for t in [t0, t1] {
                let p = ParametricCurve::evaluate(&c.curve, t);
                let (_, v) = cone.project_point(p);
                let off = (v - band.0).abs().min((v - band.1).abs());
                assert!(
                    off > 1e-6,
                    "torus-patch × wall trace end {p:?} was moved onto the rim ({off:e})"
                );
            }
        }
    }

    /// The band-edge landing is scoped to full-tube torus × wall marches. Other marched
    /// pairs keep their previous end (the last in-band sample): their
    /// downstream consumers are calibrated to it — two frustums side by side
    /// (the tapered-feet fuse) misbuild when their wall section lands exactly
    /// on the crossing of their coplanar top rims.
    #[test]
    fn non_torus_marches_keep_their_band_exit() {
        use crate::traits::ParametricCurve;
        // make_cone(2.0, 2.5, 5.0) twice, the second moved 4 along x: apex 20
        // below the r = 2 base, walls between cone v = 20/sin a and 25/sin a.
        let half = 25.0_f64.atan2(2.5);
        let wall = |x: f64| {
            ConicalSurface::new(Point3::new(x, 0.0, -20.0), Vec3::new(0.0, 0.0, 1.0), half).unwrap()
        };
        let (a, b) = (wall(0.0), wall(4.0));
        let band = (20.0 / half.sin(), 25.0 / half.sin());
        let curves = intersect_analytic_analytic_bounded(
            AnalyticSurface::Cone(&a),
            AnalyticSurface::Cone(&b),
            32,
            Some(band),
            Some(band),
        )
        .unwrap();
        assert!(!curves.is_empty());
        for c in &curves {
            let (t0, t1) = c.curve.domain();
            for t in [t0, t1] {
                let p = ParametricCurve::evaluate(&c.curve, t);
                let (_, v) = a.project_point(p);
                assert!(
                    (v - band.1).abs() > 1e-6,
                    "cone × cone trace end {p:?} was moved onto the top band edge"
                );
            }
        }
    }

    /// The B39 unit cell's wall-arc ends, as distances from the wall's band
    /// edges, for a torus hint of `torus_hint`.
    fn b39_rim_offsets(torus_hint: VRangeHint) -> Vec<f64> {
        use crate::traits::ParametricCurve;
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 3.0, 0.5).unwrap();
        let cone = ConicalSurface::new(
            Point3::new(-1.5, 2.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            2.0_f64.atan2(1.0),
        )
        .unwrap();
        let band = (5.0_f64.sqrt(), 1.5 * 5.0_f64.sqrt());
        let curves = intersect_analytic_analytic_hinted(
            AnalyticSurface::Torus(&torus),
            AnalyticSurface::Cone(&cone),
            32,
            torus_hint,
            VRangeHint::new(Some(band), BandCoverage::Bounded),
        )
        .unwrap();
        assert_eq!(curves.len(), 2, "two wall arcs");
        curves
            .iter()
            .flat_map(|c| {
                let (t0, t1) = c.curve.domain();
                [t0, t1].map(|t| {
                    let (_, v) = cone.project_point(ParametricCurve::evaluate(&c.curve, t));
                    (v - band.0).abs().min((v - band.1).abs())
                })
            })
            .collect()
    }

    /// F2: whole-tube exits need a PROVED whole tube. The same whole-turn
    /// torus range lands its exits on the wall rim when it is proved (or, for
    /// the legacy `_bounded` contract, inferred from its width), and keeps
    /// the step-short ends of a partial patch when it is only a bound: a
    /// certified band straddling the wrap, or an uncertified face.
    #[test]
    fn whole_turn_torus_band_lands_rim_exits_only_with_a_proof() {
        let turn = Some((0.0, TAU));
        for hint in [
            VRangeHint::new(turn, BandCoverage::WholeTube),
            VRangeHint::new(None, BandCoverage::WholeTube),
            VRangeHint::from_width(turn),
            VRangeHint::from_width(None),
        ] {
            let worst = b39_rim_offsets(hint).into_iter().fold(0.0, f64::max);
            assert!(worst < 1e-9, "{hint:?}: exit {worst:e} off the rim");
        }
        for hint in [
            VRangeHint::new(turn, BandCoverage::Bounded),
            VRangeHint::new(None, BandCoverage::Bounded),
            // A proof cannot widen a narrower range into a whole tube.
            VRangeHint::new(Some((0.05, 4.5)), BandCoverage::WholeTube),
        ] {
            let nearest = b39_rim_offsets(hint)
                .into_iter()
                .fold(f64::INFINITY, f64::min);
            assert!(
                nearest > 1e-6,
                "{hint:?}: a partial band's exit was moved onto the rim ({nearest:e})"
            );
        }
    }

    /// The wall arcs of a ⌀6 hole centred on the outline of a ⌀16 cap,
    /// through the R2 round on its rim (torus R8 r2 at z = 18, the face its
    /// band `v` in `[0, π/2]`), as each end's distance from the nearer rim.
    fn rim_round_exit_offsets(torus_hint: VRangeHint) -> Vec<f64> {
        use crate::traits::ParametricCurve;
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 18.0), 8.0, 2.0).unwrap();
        let wall =
            CylindricalSurface::new(Point3::new(-8.0, 0.0, -1.33), Vec3::new(0.0, 0.0, 1.0), 3.0)
                .unwrap();
        let curves = intersect_analytic_analytic_hinted(
            AnalyticSurface::Torus(&torus),
            AnalyticSurface::Cylinder(&wall),
            32,
            torus_hint,
            VRangeHint::new(Some((0.0, 25.0)), BandCoverage::Bounded),
        )
        .unwrap();
        assert_eq!(curves.len(), 2, "two wall arcs across the round");
        curves
            .iter()
            .flat_map(|c| {
                let (t0, t1) = c.curve.domain();
                [t0, t1].map(|t| {
                    let p = ParametricCurve::evaluate(&c.curve, t);
                    let (_, v) = torus.project_point(p);
                    v.min(TAU - v).min((v - FRAC_PI_2).abs())
                })
            })
            .collect()
    }

    /// A full-turn rim band lands its wall arcs on its rims, where the cap's
    /// and the boss wall's sections end too; the same range as a bound only
    /// keeps the step-short ends. The `v = 0` rim is the projection's wrap:
    /// a point just below it reads `v` near `2π`.
    #[test]
    fn rim_band_torus_lands_wall_exits_on_its_rims() {
        let band = Some((0.0, FRAC_PI_2));
        let worst = rim_round_exit_offsets(VRangeHint::new(band, BandCoverage::Rims))
            .into_iter()
            .fold(0.0, f64::max);
        assert!(worst < 1e-9, "a rim band exit is {worst:e} off its rim");
        let nearest = rim_round_exit_offsets(VRangeHint::new(band, BandCoverage::Bounded))
            .into_iter()
            .fold(f64::INFINITY, f64::min);
        assert!(
            nearest > 1e-6,
            "a bounded band exit was moved onto the rim ({nearest:e})"
        );
    }

    /// The minor angle is read toward the band: past a `v0 = 0` end it is
    /// negative, not just under `2π`, so it clamps to the near rim.
    #[test]
    #[allow(
        clippy::float_cmp,
        reason = "a reading already toward the band is returned unchanged, bit for bit"
    )]
    fn torus_v_is_read_toward_the_band() {
        let band = (0.0, FRAC_PI_2);
        assert!((torus_v_toward_band(TAU - 0.1, band) + 0.1).abs() < 1e-15);
        assert_eq!(torus_v_toward_band(0.3, band), 0.3);
        assert_eq!(torus_v_toward_band(2.0, band), 2.0);
        // Past the far end, nearer it than round the turn to `v0`.
        let pi = std::f64::consts::PI;
        assert_eq!(torus_v_toward_band(pi, band), pi);
        // A band straddling π keeps readings nearer it as they are, and
        // turns one nearer it round the wrap.
        assert_eq!(torus_v_toward_band(1.0, (3.0, 4.0)), 1.0);
        assert_eq!(torus_v_toward_band(6.0, (3.0, 4.0)), 6.0);
        assert!((torus_v_toward_band(0.2, (3.0, 4.0)) - (0.2 + TAU)).abs() < 1e-15);
        assert!((torus_v_toward_band(6.2, (-0.5, 0.5)) - (6.2 - TAU)).abs() < 1e-15);
    }

    /// The legacy entry point keeps its contract: it is the hinted one with
    /// width-inferred coverage.
    #[test]
    fn bounded_entry_point_is_the_width_inferred_hint() {
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 3.0, 0.5).unwrap();
        let cone = ConicalSurface::new(
            Point3::new(-1.5, 2.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            2.0_f64.atan2(1.0),
        )
        .unwrap();
        let band = Some((5.0_f64.sqrt(), 1.5 * 5.0_f64.sqrt()));
        for torus_range in [None, Some((0.0, TAU)), Some((0.05, 4.5))] {
            let legacy = intersect_analytic_analytic_bounded(
                AnalyticSurface::Torus(&torus),
                AnalyticSurface::Cone(&cone),
                32,
                torus_range,
                band,
            )
            .unwrap();
            let hinted = intersect_analytic_analytic_hinted(
                AnalyticSurface::Torus(&torus),
                AnalyticSurface::Cone(&cone),
                32,
                VRangeHint::from_width(torus_range),
                VRangeHint::from_width(band),
            )
            .unwrap();
            assert_eq!(legacy.len(), hinted.len());
            for (l, h) in legacy.iter().zip(&hinted) {
                assert_eq!(l.curve.control_points(), h.curve.control_points());
            }
        }
    }

    /// B39: the plane×torus oval fit never retraces itself at its seam. A
    /// grid corner the section passes close to yields two crossings a small
    /// fraction of the spacing apart; when the greedy chain started on the
    /// one AHEAD, it stepped back to the other and doubled over the start, so
    /// the fitted loop came within 2e-6 of itself and both meshes folded
    /// there. The plane `y = z` through the torus axis is that case (the B39
    /// oblique cell's base cap); `z = 0.2` is the general-position companion.
    #[test]
    fn plane_torus_oval_never_retraces_its_seam() {
        use crate::traits::ParametricCurve;
        let torus = ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), 3.0, 0.5).unwrap();
        let s = std::f64::consts::FRAC_1_SQRT_2;
        for (normal, d) in [
            (Vec3::new(0.0, s, -s), 0.0),
            (Vec3::new(0.0, 0.0, 1.0), 0.2),
        ] {
            let curves = intersect_plane_torus(&torus, normal, d).unwrap();
            assert!(!curves.is_empty(), "plane {normal:?} crosses the tube");
            for c in &curves {
                let (t0, t1) = c.curve.domain();
                let n = 4000_u32;
                let pts: Vec<Point3> = (0..n)
                    .map(|i| {
                        ParametricCurve::evaluate(
                            &c.curve,
                            t0 + (t1 - t0) * f64::from(i) / f64::from(n),
                        )
                    })
                    .collect();
                for i in 0..pts.len() {
                    let prev = pts[(i + pts.len() - 1) % pts.len()];
                    let next = pts[(i + 1) % pts.len()];
                    assert!(
                        (pts[i] - prev).dot(next - pts[i]) > 0.0,
                        "fit doubles back at {:?} (plane {normal:?})",
                        pts[i]
                    );
                    let (u, v) = torus.project_point(pts[i]);
                    assert!(
                        (torus.evaluate(u, v) - pts[i]).length() < 5e-5,
                        "fit leaves the torus at {:?}",
                        pts[i]
                    );
                }
            }
        }
    }
}

#[cfg(test)]
mod line_torus_polish_tests {
    //! The Newton polish of `intersect_line_torus` must never move a root
    //! off the surface: a near-tangent root used to be thrown up to a few
    //! hundredths of the tube radius by a fixed finite-difference step.
    #![allow(clippy::unwrap_used)]

    use super::intersect_line_torus;
    use crate::surfaces::ToroidalSurface;
    use crate::vec::{Point3, Vec3};

    fn tangent_dir(n: Vec3, theta: f64) -> Vec3 {
        let helper = if n.x().abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let e1 = n.cross(helper).normalize().unwrap();
        let e2 = n.cross(e1);
        e1 * theta.cos() + e2 * theta.sin()
    }

    /// Signed distance to the torus, computed independently of the solver.
    fn distance(tor: &ToroidalSurface, p: Point3) -> f64 {
        let q = p - tor.center();
        let z = q.dot(tor.z_axis());
        let rho = (q - tor.z_axis() * z).length();
        (rho - tor.major_radius()).hypot(z) - tor.minor_radius()
    }

    /// Tangent lines on the convex outer part, which the line touches without
    /// crossing anywhere near: every root within half a tube radius of the
    /// tangent parameter must sit on it, up to the double root's
    /// `sqrt(rounding)` spread. Translations stay within a 1e6
    /// coordinate-to-tube ratio; past that, rounding the line itself makes it
    /// cross.
    #[test]
    fn near_tangent_roots_stay_on_the_tangent_point() {
        let mut checked = 0;
        for &s in &[1e-3, 0.37, 1.0, 13.0, 1e3] {
            for &offset in &[0.0, 1e3, 1e6] {
                if offset > 1e6 * s {
                    continue;
                }
                let c = Point3::new(offset, -0.5 * offset, offset / 3.0);
                let tor = ToroidalSurface::new(c, 3.0 * s, s).unwrap();
                for iu in 0..24 {
                    for iv in 0..24 {
                        let u = 0.1 + f64::from(iu) * 0.26;
                        let v = f64::from(iv) * std::f64::consts::TAU / 24.0;
                        if v.cos() <= 0.05 {
                            continue;
                        }
                        for it in 0..4 {
                            let d = tangent_dir(tor.normal(u, v), 0.2 + f64::from(it) * 0.8);
                            let origin = tor.evaluate(u, v) - d * (2.0 * s);
                            for t in intersect_line_torus(&tor, origin, d) {
                                let off = (t - 2.0 * s).abs();
                                assert!(
                                    off <= 1e-4 * s || off >= 0.5 * s,
                                    "s {s:e} offset {offset:e} u {u} v {v}: root {t} is {off:e} \
                                     from the tangent point"
                                );
                            }
                            checked += 1;
                        }
                    }
                }
            }
        }
        assert!(checked > 5000, "only {checked} tangent lines");
    }

    /// Well-conditioned crossings land on the surface to rounding at every
    /// scale: the polish keeps full precision where it is useful.
    #[test]
    fn transversal_roots_lie_on_the_surface() {
        for &s in &[1e-3, 0.37, 1.0, 13.0, 1e3] {
            for &offset in &[0.0, 1e3, 1e6] {
                if offset > 1e6 * s {
                    continue;
                }
                let c = Point3::new(offset, -0.5 * offset, offset / 3.0);
                let tor = ToroidalSurface::new(c, 3.0 * s, s).unwrap();
                let scale = offset + 4.0 * s;
                for k in 0..64 {
                    let (u, v) = (0.37 * f64::from(k), 1.13 * f64::from(k));
                    let target = tor.evaluate(u, v);
                    let n = tor.normal(u, v);
                    // A ray into the surface at 45 degrees to the normal.
                    let d = (tangent_dir(n, f64::from(k)) - n).normalize().unwrap();
                    let origin = target - d * (2.0 * s);
                    let roots = intersect_line_torus(&tor, origin, d);
                    let t = roots
                        .iter()
                        .copied()
                        .min_by(|a, b| (a - 2.0 * s).abs().total_cmp(&(b - 2.0 * s).abs()))
                        .unwrap();
                    assert!((t - 2.0 * s).abs() <= 1e-9 * s.max(scale * 1e-6));
                    let residual = distance(&tor, origin + d * t).abs();
                    assert!(
                        residual <= 64.0 * f64::EPSILON * scale,
                        "s {s:e} offset {offset:e} k {k}: residual {residual:e}"
                    );
                }
            }
        }
    }
}
