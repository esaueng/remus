// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Geometric properties: volume, area, center of mass, inertia tensor.

pub mod accumulator;
pub mod analytic;
pub mod bbox;
pub mod face_cache;
pub mod face_integrator;
pub mod loop_nesting;

pub use accumulator::GProps;

use remus_math::aabb::Aabb3;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;

use crate::CheckError;

/// Options for property computation.
///
/// All three controls are effective on every quadrature path; none is
/// silently ignored.
///
/// * **Untrimmed analytic patches** (full-revolution bands, spherical caps,
///   and other analytic faces the trim resolver maps to an unmasked UV
///   rectangle) always refine: each initial patch is compared with its four
///   quadrants until the estimator converges.
/// * **Trimmed curved faces, NURBS faces and torus tube bands** keep the
///   fixed composite rule while `adaptive_eps` and `max_depth` are both at
///   their defaults (default measurements are not refined); on a NURBS face
///   whose window holds interior knots that rule's cells are aligned to the
///   knots, so it converges with `gauss_order` (B131). Any other
///   pair refines them as sliced domains: the outer axis is cut at every trim
///   vertex (or, on a torus band, every rim sample) and, on a NURBS carrier,
///   at every interior knot; inner spans are split at interior knots too, so
///   each Gauss cell sees one polynomial piece. Refinement halves an outer
///   interval while doubling its inner tiling, worst interval first, until
///   the summed estimate meets the face-level budget.
/// * **Exact planar boundary integrals** and the **sampled planar polygon
///   fallback** integrate in closed form; there is no quadrature to refine, so
///   any validated controls are satisfied.
///
/// The estimator compares a coarse rule with its refinement for all area,
/// volume and raw moment components. It measures quadrature convergence over
/// the face's resolved domain. It is not a certified geometric error bound,
/// nor a bound on the assembled centroid or inertia after cancellation. A
/// sampled trim outline is part of the resolved domain, so tightening
/// `adaptive_eps` cannot reduce its chord error.
/// The order-only [`face_integrator::integrate_face`] API remains fixed-order.
#[derive(Debug, Clone)]
pub struct PropertiesOptions {
    /// Gauss quadrature order in `1..=20` (default 5).
    pub gauss_order: usize,
    /// Positive finite relative quadrature-estimator tolerance (default 1e-6).
    /// Component scales use absolute integrals grouped by physical dimension
    /// (per initial patch on a rectangle, per face on a sliced domain), so
    /// zero moments do not require a dimensional floor.
    pub adaptive_eps: f64,
    /// Maximum recursive subdivisions beyond the initial patches (default 8).
    /// Zero permits only the initial coarse/fine convergence comparison.
    /// Depth exhaustion, a safety depth of 32, or the per-face work budget
    /// returns an error; the latter two apply even to larger requests. The
    /// budget is `32,768 * gauss_order²` surface evaluations (32,768 tensor
    /// rules) on a rectangle and 64 times that on a sliced domain, whose base
    /// pass alone must visit every trim window and knot piece.
    pub max_depth: usize,
}

impl Default for PropertiesOptions {
    fn default() -> Self {
        Self {
            gauss_order: 5,
            adaptive_eps: 1e-6,
            max_depth: 8,
        }
    }
}

impl PropertiesOptions {
    pub(crate) fn validate(&self) -> Result<(), CheckError> {
        if !self.adaptive_eps.is_finite() || self.adaptive_eps <= 0.0 {
            return Err(CheckError::IntegrationFailed(
                "adaptive_eps must be positive and finite".into(),
            ));
        }
        if !(1..=remus_math::quadrature::MAX_ORDER).contains(&self.gauss_order) {
            return Err(CheckError::IntegrationFailed(
                "gauss_order must be in 1..=20".into(),
            ));
        }
        Ok(())
    }
}

/// Compute the bounding box of a solid.
///
/// # Errors
///
/// Returns an error if any topology entity is missing or the solid has no vertices.
pub fn bounding_box(topo: &Topology, solid: SolidId) -> Result<Aabb3, CheckError> {
    bbox::bounding_box(topo, solid)
}

/// The point a solid's boundary integrals are taken about: the centre of its
/// boundary vertices' bounding box, or the world origin for a solid with no
/// vertices.
///
/// Every positional integrand (P·n, and the first and second moments) is a
/// polynomial in the position. About the world origin, a small body far from
/// it cancels terms of order |offset|·L², |offset|²·L³ against its L³, L⁴ and
/// L⁵ answers, and the error of the large terms survives: a 1e-3 frustum moved
/// 1.5e4 body lengths read its inertia tensor several times off (B58). Any
/// point within a few body lengths keeps every term at the body's own scale;
/// the vertex box is the cheapest such point and does not depend on how the
/// faces are listed. A solid whose faces carry no vertex (none of the shipped
/// primitives) keeps the historic origin.
///
/// A trimmed curved face integrates over its sampled UV outline, so a body
/// with such faces does not close exactly and its volume moves with the
/// reference by the reference dotted with that chord-sized residual. Callers
/// that must reproduce [`solid_properties`]' volume to round-off sum
/// [`face_integrator::integrate_face_about`] about this same point.
///
/// # Errors
///
/// Returns an error if any topology entity is missing.
pub fn integration_reference(topo: &Topology, solid: SolidId) -> Result<Point3, CheckError> {
    let faces = remus_topology::explorer::solid_faces(topo, solid)?;
    faces_reference(topo, &faces)
}

/// [`integration_reference`] over an already collected face list.
fn faces_reference(topo: &Topology, faces: &[FaceId]) -> Result<Point3, CheckError> {
    let mut bounds: Option<(Point3, Point3)> = None;
    for &fid in faces {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oe in topo.wire(wid)?.edges() {
                let edge = topo.edge(oe.edge())?;
                for vid in [edge.start(), edge.end()] {
                    let p = topo.vertex(vid)?.point();
                    bounds = Some(bounds.map_or((p, p), |(lo, hi)| {
                        (
                            Point3::new(lo.x().min(p.x()), lo.y().min(p.y()), lo.z().min(p.z())),
                            Point3::new(hi.x().max(p.x()), hi.y().max(p.y()), hi.z().max(p.z())),
                        )
                    }));
                }
            }
        }
    }
    Ok(bounds.map_or(Point3::new(0.0, 0.0, 0.0), |(lo, hi)| {
        Point3::new(
            f64::midpoint(lo.x(), hi.x()),
            f64::midpoint(lo.y(), hi.y()),
            f64::midpoint(lo.z(), hi.z()),
        )
    }))
}

/// Compute the volume of a solid via face integration.
///
/// Uses the divergence theorem: V = (1/3) sum of integral (P - r) dot N dA
/// over all faces of the outer and inner shells, about a reference point `r`
/// on the body (see [`solid_properties`]); a closed boundary encloses the
/// same volume about every point. Reversed inner-shell faces subtract cavity
/// volume through their signed contributions.
///
/// # Errors
///
/// Returns an error if any topology entity is missing or integration fails.
pub fn solid_volume(
    topo: &Topology,
    solid: SolidId,
    options: &PropertiesOptions,
) -> Result<f64, CheckError> {
    options.validate()?;
    let faces = remus_topology::explorer::solid_faces(topo, solid)?;
    let reference = faces_reference(topo, &faces)?;

    let mut total_volume = 0.0;
    for fid in faces {
        let contrib = face_integrator::integrate_face_about(topo, fid, options, reference)?;
        total_volume += contrib.volume;
    }
    Ok(total_volume)
}

/// Compute the total surface area of a solid.
///
/// Sums the area of each face in all of the solid's shells, including cavity
/// walls.
///
/// # Errors
///
/// Returns an error if any topology entity is missing or integration fails.
pub fn solid_area(
    topo: &Topology,
    solid: SolidId,
    options: &PropertiesOptions,
) -> Result<f64, CheckError> {
    options.validate()?;
    let faces = remus_topology::explorer::solid_faces(topo, solid)?;

    let mut total_area = 0.0;
    for fid in faces {
        let contrib = face_integrator::integrate_face_with_options(topo, fid, options)?;
        total_area += contrib.area;
    }
    Ok(total_area)
}

/// Compute the center of mass of a solid.
///
/// Uses the divergence theorem: for each coordinate axis, integrates
/// `(1/2) x_i^2 * n_i` over the solid's boundary, then divides by total
/// volume to obtain the volumetric centroid (solid CoM). Coordinates are
/// taken about a reference point on the body and the centroid is shifted
/// back afterwards (see [`solid_properties`]).
///
/// # Errors
///
/// Returns an error if any topology entity is missing, integration fails,
/// or the solid has zero volume.
pub fn center_of_mass(
    topo: &Topology,
    solid: SolidId,
    options: &PropertiesOptions,
) -> Result<Point3, CheckError> {
    options.validate()?;
    let faces = remus_topology::explorer::solid_faces(topo, solid)?;
    let reference = faces_reference(topo, &faces)?;

    let mut total_volume = 0.0;
    let mut mx = 0.0;
    let mut my = 0.0;
    let mut mz = 0.0;

    for fid in faces {
        let contrib = face_integrator::integrate_face_about(topo, fid, options, reference)?;
        total_volume += contrib.volume;
        mx += contrib.volume_moment_x;
        my += contrib.volume_moment_y;
        mz += contrib.volume_moment_z;
    }

    if total_volume.abs() < 1e-30 {
        return Err(CheckError::IntegrationFailed(
            "solid has zero volume".into(),
        ));
    }

    Ok(reference + Vec3::new(mx / total_volume, my / total_volume, mz / total_volume))
}

// Only schedule substantial, independent analytic trims. In particular, leave
// fitted edges (which can share a thread-local reading), complex wires,
// and explicit refinement requests on the calling thread.
#[cfg(not(target_arch = "wasm32"))]
fn round_patch(topo: &Topology, id: FaceId) -> bool {
    use remus_topology::{edge::EdgeCurve, face::FaceSurface};
    let Ok(face) = topo.face(id) else {
        return false;
    };
    if !matches!(
        face.surface(),
        FaceSurface::Cylinder(_) | FaceSurface::Sphere(_)
    ) || !face.inner_wires().is_empty()
    {
        return false;
    }
    let Ok(wire) = topo.wire(face.outer_wire()) else {
        return false;
    };
    if !(3..=16).contains(&wire.edges().len()) {
        return false;
    }
    let mut arcs = 0;
    for oe in wire.edges() {
        match topo.edge(oe.edge()).map(remus_topology::edge::Edge::curve) {
            Ok(EdgeCurve::Circle(_)) => arcs += 1,
            Ok(EdgeCurve::Line) => {}
            Ok(
                EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_),
            )
            | Err(_) => return false,
        }
    }
    arcs >= 2
}

#[cfg(not(target_arch = "wasm32"))]
type FaceReading = Result<face_integrator::FaceContribution, CheckError>;

/// Compute individual faces ahead, never partial sums. The jobs are indexed
/// in shell order, even when a short patch finishes before a longer one.
/// The caller handles missing results and consumes errors in that same order.
#[cfg(not(target_arch = "wasm32"))]
fn round_readings(
    topo: &Topology,
    faces: &[FaceId],
    options: &PropertiesOptions,
    reference: Point3,
    parallelism: impl FnOnce() -> usize,
) -> Vec<(usize, std::sync::OnceLock<FaceReading>)> {
    use std::sync::{
        OnceLock,
        atomic::{AtomicUsize, Ordering},
    };

    // Amortize thread startup over at least two substantial patches per
    // worker. Keep non-default refinement and small orders serial.
    const MIN_PATCHES: usize = 8;
    let defaults = PropertiesOptions::default();
    if faces.len() < MIN_PATCHES
        || options.gauss_order < defaults.gauss_order
        || options.max_depth != defaults.max_depth
        || options.adaptive_eps.to_bits() != defaults.adaptive_eps.to_bits()
    {
        return Vec::new();
    }
    let jobs: Vec<_> = faces
        .iter()
        .enumerate()
        .filter(|&(_, &id)| round_patch(topo, id))
        .map(|(i, _)| (i, OnceLock::new()))
        .collect();
    if jobs.len() < MIN_PATCHES {
        return Vec::new();
    }
    let workers = parallelism().min(4);
    if workers < 2 {
        return Vec::new();
    }
    // Each index has a single writer. The counter only assigns work; the
    // scope joins all workers before the caller consumes the slots.
    let next = AtomicUsize::new(0);
    let read = || {
        while let Some(&(i, ref slot)) = jobs.get(next.fetch_add(1, Ordering::Relaxed)) {
            let _ = slot.set(face_integrator::integrate_face_about(
                topo, faces[i], options, reference,
            ));
        }
    };
    std::thread::scope(|scope| {
        for _ in 1..workers {
            // The calling thread drains the queue even if spawning fails.
            if std::thread::Builder::new()
                .spawn_scoped(scope, read)
                .is_err()
            {
                break;
            }
        }
        read();
    });
    jobs
}

#[cfg(not(target_arch = "wasm32"))]
fn face_readings<'a>(
    topo: &'a Topology,
    faces: &'a [FaceId],
    options: &'a PropertiesOptions,
    reference: Point3,
    parallelism: impl Fn() -> usize + 'a,
) -> impl Iterator<Item = FaceReading> + 'a {
    // Bound scratch space and work ahead of a possible error on large solids.
    faces.chunks(64).flat_map(move |batch| {
        let mut ready = round_readings(topo, batch, options, reference, &parallelism)
            .into_iter()
            .peekable();
        batch.iter().enumerate().map(move |(i, &fid)| {
            ready
                .next_if(|&(at, _)| at == i)
                .and_then(|(_, slot)| slot.into_inner())
                .unwrap_or_else(|| {
                    face_integrator::integrate_face_about(topo, fid, options, reference)
                })
        })
    })
}

/// Compute volume, center of mass, and inertia for a uniform-density solid.
///
/// The returned mass is the signed enclosed volume (density `1`). The inertia
/// tensor is expressed about the center of mass in the kernel's global axes.
/// With the canonical millimetre length unit, mass has units of `mm^3` and
/// inertia has units of `mm^5`.
///
/// Every boundary integral is taken about a reference point on the body (the
/// centre of its vertices' bounding box), not the world origin, so the
/// result does not depend on where the body sits (B58). The raw moments are
/// moved to the centroid about that point, and only the centroid is shifted
/// back into world coordinates.
///
/// # Errors
///
/// Returns an error if any topology entity is missing, integration fails, or
/// the solid has effectively zero volume.
pub fn solid_properties(
    topo: &Topology,
    solid: SolidId,
    options: &PropertiesOptions,
) -> Result<GProps, CheckError> {
    options.validate()?;
    let faces = remus_topology::explorer::solid_faces(topo, solid)?;
    let reference = faces_reference(topo, &faces)?;

    let mut volume = 0.0;
    let mut mx = 0.0;
    let mut my = 0.0;
    let mut mz = 0.0;
    let mut qxx = 0.0;
    let mut qyy = 0.0;
    let mut qzz = 0.0;
    let mut qxy = 0.0;
    let mut qxz = 0.0;
    let mut qyz = 0.0;

    #[cfg(not(target_arch = "wasm32"))]
    let faces = face_readings(topo, &faces, options, reference, || {
        std::thread::available_parallelism().map_or(1, usize::from)
    });
    for fid in faces {
        #[cfg(not(target_arch = "wasm32"))]
        let contribution = fid?;
        #[cfg(target_arch = "wasm32")]
        let contribution = face_integrator::integrate_face_about(topo, fid, options, reference)?;
        volume += contribution.volume;
        mx += contribution.volume_moment_x;
        my += contribution.volume_moment_y;
        mz += contribution.volume_moment_z;
        qxx += contribution.volume_second_x;
        qyy += contribution.volume_second_y;
        qzz += contribution.volume_second_z;
        qxy += contribution.volume_product_xy;
        qxz += contribution.volume_product_xz;
        qyz += contribution.volume_product_yz;
    }

    if volume.abs() < 1e-30 {
        return Err(CheckError::IntegrationFailed(
            "solid has zero volume".into(),
        ));
    }

    // Centroid relative to `reference`; the second moments are about it too.
    let local = Vec3::new(mx / volume, my / volume, mz / volume);
    let centered_xx = qxx - volume * local.x() * local.x();
    let centered_yy = qyy - volume * local.y() * local.y();
    let centered_zz = qzz - volume * local.z() * local.z();
    let centered_xy = qxy - volume * local.x() * local.y();
    let centered_xz = qxz - volume * local.x() * local.z();
    let centered_yz = qyz - volume * local.y() * local.z();

    Ok(GProps {
        mass: volume,
        center: reference + local,
        inertia: [
            centered_yy + centered_zz,
            centered_xx + centered_zz,
            centered_xx + centered_yy,
            centered_xy,
            centered_xz,
            centered_yz,
        ],
    })
}

/// Compute the v-range for an analytic surface by projecting face wire
/// vertices onto the given axis.
///
/// Iterates over all wires (outer + inner) of `face_id`, projects each vertex
/// position onto `axis` relative to `origin`, and returns `(v_min, v_max)`.
/// If the face has no distinguishable range (e.g. a single vertex),
/// returns `(-1.0, 1.0)` as a fallback.
///
/// # Errors
///
/// Returns an error if any topology entity is missing.
pub fn axial_v_range(
    topo: &Topology,
    face_id: FaceId,
    origin: Point3,
    axis: Vec3,
) -> Result<(f64, f64), CheckError> {
    let face_data = topo.face(face_id)?;
    let outer = topo.wire(face_data.outer_wire())?;

    let mut v_min = f64::MAX;
    let mut v_max = f64::MIN;

    // Chain outer wire and inner wires.
    let inner_wires: Vec<_> = face_data
        .inner_wires()
        .iter()
        .filter_map(|&wid| topo.wire(wid).ok())
        .collect();

    for wire in std::iter::once(outer).chain(inner_wires.iter().copied()) {
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge())?;
            for vid in [oe.oriented_start(edge), oe.oriented_end(edge)] {
                let pt = topo.vertex(vid)?.point();
                let to_pt = Vec3::new(
                    pt.x() - origin.x(),
                    pt.y() - origin.y(),
                    pt.z() - origin.z(),
                );
                let v = axis.dot(to_pt);
                v_min = v_min.min(v);
                v_max = v_max.max(v);
            }
        }
    }

    if v_min < v_max {
        Ok((v_min, v_max))
    } else {
        Ok((-1.0, 1.0))
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests {
    use super::*;
    use remus_math::vec::Point3;
    use remus_topology::Topology;
    use remus_topology::test_utils::make_unit_cube_manifold;

    #[test]
    fn gprops_accumulator_two_cubes() {
        // Two unit cubes side by side along x-axis
        let a = analytic::box_props(1.0, 1.0, 1.0);
        let mut b = analytic::box_props(1.0, 1.0, 1.0);
        // Shift b's center to (1.5, 0.5, 0.5) — as if placed at x=1
        b.center = Point3::new(1.5, 0.5, 0.5);

        let mut combined = a;
        combined.add(&b);

        // Total volume = 2
        assert!((combined.mass - 2.0).abs() < 1e-12);
        // Combined center = (1.0, 0.5, 0.5)
        assert!((combined.center.x() - 1.0).abs() < 1e-12);
        assert!((combined.center.y() - 0.5).abs() < 1e-12);
        assert!((combined.center.z() - 0.5).abs() < 1e-12);
    }

    #[test]
    fn box_props_volume_and_com() {
        let props = analytic::box_props(2.0, 3.0, 4.0);
        assert!((props.mass - 24.0).abs() < 1e-12);
        assert!((props.center.x() - 1.0).abs() < 1e-12);
        assert!((props.center.y() - 1.5).abs() < 1e-12);
        assert!((props.center.z() - 2.0).abs() < 1e-12);
        // Ixx = 24/12 * (9 + 16) = 50
        assert!((props.inertia[0] - 50.0).abs() < 1e-12);
    }

    #[test]
    fn sphere_props_volume() {
        let props = analytic::sphere_props(1.0);
        let expected = 4.0 / 3.0 * std::f64::consts::PI;
        assert!((props.mass - expected).abs() < 1e-12);
        assert!((props.center.x()).abs() < 1e-12);
        assert!((props.center.y()).abs() < 1e-12);
        assert!((props.center.z()).abs() < 1e-12);
    }

    #[test]
    fn cylinder_props_volume_and_com() {
        let props = analytic::cylinder_props(1.0, 2.0);
        let expected_v = std::f64::consts::PI * 2.0;
        assert!((props.mass - expected_v).abs() < 1e-12);
        assert!((props.center.z() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn cone_full_volume() {
        let props = analytic::cone_props(1.0, 0.0, 3.0);
        let expected_v = std::f64::consts::PI * 3.0 / 3.0; // pi * h/3 * r^2
        assert!((props.mass - expected_v).abs() < 1e-12);
        // CoM of full cone at h/4 from base
        assert!((props.center.z() - 0.75).abs() < 1e-12);
    }

    #[test]
    fn torus_props_volume() {
        let props = analytic::torus_props(3.0, 1.0);
        let expected_v = 2.0 * std::f64::consts::PI * std::f64::consts::PI * 3.0;
        assert!((props.mass - expected_v).abs() < 1e-12);
    }

    #[test]
    fn box_surface_area() {
        let area = analytic::box_area(2.0, 3.0, 4.0);
        // 2*(6 + 12 + 8) = 52
        assert!((area - 52.0).abs() < 1e-12);
    }

    #[test]
    fn sphere_surface_area() {
        let area = analytic::sphere_area(2.0);
        let expected = 4.0 * std::f64::consts::PI * 4.0;
        assert!((area - expected).abs() < 1e-12);
    }

    #[test]
    fn inertia_matrix_symmetric() {
        let mut props = GProps::new();
        props.inertia = [10.0, 20.0, 30.0, 1.0, 2.0, 3.0];
        let mat = props.matrix_of_inertia();
        // Off-diagonal symmetry
        assert!((mat[0][1] - mat[1][0]).abs() < 1e-15);
        assert!((mat[0][2] - mat[2][0]).abs() < 1e-15);
        assert!((mat[1][2] - mat[2][1]).abs() < 1e-15);
        // Diagonal values
        assert!((mat[0][0] - 10.0).abs() < 1e-15);
        assert!((mat[1][1] - 20.0).abs() < 1e-15);
        assert!((mat[2][2] - 30.0).abs() < 1e-15);
    }

    #[test]
    fn bounding_box_unit_cube() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let aabb = bounding_box(&topo, solid).unwrap();
        // Unit cube at origin: min=(0,0,0), max=(1,1,1)
        assert!((aabb.min.x()).abs() < 1e-12);
        assert!((aabb.min.y()).abs() < 1e-12);
        assert!((aabb.min.z()).abs() < 1e-12);
        assert!((aabb.max.x() - 1.0).abs() < 1e-12);
        assert!((aabb.max.y() - 1.0).abs() < 1e-12);
        assert!((aabb.max.z() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn gauss_volume_matches_analytic() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let options = PropertiesOptions::default();
        let vol = solid_volume(&topo, solid, &options).unwrap();
        // Unit cube volume = 1.0
        assert!((vol - 1.0).abs() < 1e-10, "expected volume 1.0, got {vol}");
    }

    #[test]
    fn gauss_area_matches_analytic() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let options = PropertiesOptions::default();
        let area = solid_area(&topo, solid, &options).unwrap();
        // Unit cube surface area = 6.0
        assert!((area - 6.0).abs() < 1e-10, "expected area 6.0, got {area}");
    }

    #[test]
    fn gauss_com_matches_analytic() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let options = PropertiesOptions::default();
        let com = center_of_mass(&topo, solid, &options).unwrap();
        // Unit cube CoM at (0.5, 0.5, 0.5)
        assert!((com.x() - 0.5).abs() < 1e-10, "com.x = {}", com.x());
        assert!((com.y() - 0.5).abs() < 1e-10, "com.y = {}", com.y());
        assert!((com.z() - 0.5).abs() < 1e-10, "com.z = {}", com.z());
    }

    #[test]
    fn integrated_unit_cube_properties_match_analytic() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let integrated = solid_properties(&topo, solid, &PropertiesOptions::default()).unwrap();
        let expected = analytic::box_props(1.0, 1.0, 1.0);

        assert!((integrated.mass - expected.mass).abs() < 1e-10);
        assert!((integrated.center.x() - expected.center.x()).abs() < 1e-10);
        assert!((integrated.center.y() - expected.center.y()).abs() < 1e-10);
        assert!((integrated.center.z() - expected.center.z()).abs() < 1e-10);
        for (actual, expected) in integrated.inertia.iter().zip(expected.inertia) {
            assert!(
                (actual - expected).abs() < 1e-10,
                "expected inertia {expected}, got {actual}"
            );
        }
    }

    #[test]
    fn principal_inertia_of_diagonal_tensor_is_sorted_identity() {
        let mut props = GProps::new();
        props.inertia = [30.0, 10.0, 20.0, 0.0, 0.0, 0.0];
        let (moments, axes) = props.principal_inertia();
        assert!((moments[0] - 10.0).abs() < 1e-12);
        assert!((moments[1] - 20.0).abs() < 1e-12);
        assert!((moments[2] - 30.0).abs() < 1e-12);
        // Axis for the smallest moment (10 = Iyy) is ±y.
        assert!(axes[0][1].abs() > 0.999, "axes[0] = {:?}", axes[0]);
        // Each axis is unit length.
        for axis in &axes {
            let len2: f64 = axis.iter().map(|c| c * c).sum();
            assert!((len2 - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn principal_inertia_recovers_rotated_tensor() {
        // A tensor with off-diagonal terms: rotate diag(1, 2, 3) by 30° about z.
        // I' = R D R^T; principal moments must recover {1, 2, 3}.
        let (s, c) = (30.0_f64.to_radians()).sin_cos();
        let d = [1.0, 2.0, 3.0];
        let ixx = c * c * d[0] + s * s * d[1];
        let iyy = s * s * d[0] + c * c * d[1];
        let ixy_signed = c * s * (d[0] - d[1]); // entry (0,1) of R D R^T
        let mut props = GProps::new();
        // matrix_of_inertia negates the stored products, so store -entry.
        props.inertia = [ixx, iyy, d[2], -ixy_signed, 0.0, 0.0];
        let (moments, _) = props.principal_inertia();
        assert!((moments[0] - 1.0).abs() < 1e-12, "moments = {moments:?}");
        assert!((moments[1] - 2.0).abs() < 1e-12);
        assert!((moments[2] - 3.0).abs() < 1e-12);
    }

    #[test]
    fn accumulator_default_is_zero() {
        let props = GProps::default();
        assert!((props.mass).abs() < 1e-15);
        assert!((props.center.x()).abs() < 1e-15);
        assert!((props.center.y()).abs() < 1e-15);
        assert!((props.center.z()).abs() < 1e-15);
        for &c in &props.inertia {
            assert!(c.abs() < 1e-15);
        }
    }
}
