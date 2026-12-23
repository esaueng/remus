// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Point-in-solid classification (ray casting + winding numbers).
//!
//! The primary entry point is [`classify_point`], which uses analytic ray
//! casting with UV boundary containment to determine whether a 3D point
//! lies inside, outside, or on the boundary of a B-Rep solid.

pub(crate) mod boundary;
#[cfg(not(target_arch = "wasm32"))]
pub use boundary::ray_distances::solid_ray_distances;
pub use boundary::{
    BodyShells, PreparedFaceTrim, lone_face_winds_left, surface_point_in_face,
    surface_point_in_face_of, torus_pole,
};
pub mod cache;
pub(crate) mod graze;
pub mod prepared;
pub(crate) mod ray_surface;
pub(crate) mod winding;

pub use cache::{
    CacheStats, ClassificationCache, DEFAULT_CACHE_BYTE_BUDGET, DEFAULT_CACHE_CAPACITY,
};
pub use prepared::{FaceCrossingMemo, PreparedSolid};

use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use crate::CheckError;

/// Result of classifying a point relative to a solid.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PointClassification {
    /// The point is inside the solid.
    Inside,
    /// The point is outside the solid.
    Outside,
    /// The point is on the boundary (within tolerance).
    OnBoundary,
}

/// Options controlling the classification algorithm.
#[derive(Debug, Clone)]
pub struct ClassifyOptions {
    /// Distance threshold for "on boundary" detection.
    pub tolerance: f64,
    /// Maximum recovery attempts when ray hits face boundary: extra ray
    /// directions drawn, beyond the three base rays, to replace rays that
    /// pass through an edge or vertex of the solid.
    pub max_recovery_attempts: usize,
}

impl Default for ClassifyOptions {
    fn default() -> Self {
        Self {
            tolerance: 1e-6,
            max_recovery_attempts: 10,
        }
    }
}

/// Classify a point relative to a solid using analytic ray casting.
///
/// Uses three irrational ray directions for majority-vote consensus.
/// If the first two agree, the third is skipped. A ray that passes through
/// an edge or vertex of the solid (within a small margin) abstains: its
/// crossing count is unreliable, so up to
/// [`ClassifyOptions::max_recovery_attempts`] perturbed recovery directions
/// are drawn in its place.
///
/// This is the one-shot convenience path: it gathers the face list and
/// rebuilds the BVH and trim polygons on every call. For repeated queries
/// against the same solid, prepare once with [`PreparedSolid`] instead —
/// both paths run the same `classify_point_with_source` vote loop over
/// the same faces, bounds and trims.
///
/// # Errors
///
/// Returns an error if the solid or its faces contain invalid topology references.
#[allow(clippy::cast_precision_loss, clippy::too_many_lines)]
pub fn classify_point(
    topo: &Topology,
    solid: SolidId,
    point: Point3,
    options: &ClassifyOptions,
) -> Result<PointClassification, CheckError> {
    let faces = remus_topology::explorer::solid_faces(topo, solid)?;
    let skeleton = graze::BoundarySkeleton::build(topo, &faces)?;
    classify_point_with_source(
        &OneShotSource {
            topo,
            faces,
            body: BodyShells::of_solid(solid),
            skeleton,
        },
        point,
        options,
    )
}

/// Internal refusal carried through crossing APIs when a NURBS or quadric
/// contact is too close to tangency to determine crossing parity. The shared
/// vote loop treats this one qualified error as an abstention and tries
/// another ray.
pub(crate) const NURBS_RAY_GRAZE: &str = "NURBS ray contact has unresolved crossing parity";
const TORUS_TRIM_GRAZE: &str = "torus spline trim has unresolved crossing parity";
pub(crate) const ELLIPTIC_CAP_RAY_GRAZE: &str = "elliptic cap trim has unresolved crossing parity";

fn is_nurbs_ray_graze(error: &CheckError) -> bool {
    matches!(error, CheckError::ClassificationFailed(message) if message == NURBS_RAY_GRAZE)
}

fn is_unresolved_ray(error: &CheckError) -> bool {
    is_nurbs_ray_graze(error)
        || matches!(error, CheckError::ClassificationFailed(message) if message == ELLIPTIC_CAP_RAY_GRAZE || message == TORUS_TRIM_GRAZE)
}

/// Source of boundary and crossing answers for the shared vote loop.
///
/// The one-shot path answers from a freshly gathered face list; the prepared
/// path answers from its once-built bounds, BVH and trim cache. Both run the
/// same `classify_point_with_source` loop, so ray ordering, recovery
/// sequence, tolerance handling and determinism are identical by construction.
pub(crate) trait ClassifySource {
    /// The same boundary test [`classify_point`] applies.
    fn check_boundary(&self, point: Point3, tolerance: f64) -> Result<bool, CheckError>;
    /// Crossings of one ray over the faces the boundary test covers.
    fn count_crossings(&self, point: Point3, direction: Vec3) -> Result<u32, CheckError>;
    /// Whether one ray passes through an edge or vertex of those faces, so
    /// that its crossing count cannot be trusted.
    fn ray_grazes_boundary(&self, point: Point3, direction: Vec3) -> Result<bool, CheckError>;
}

/// One-shot [`ClassifySource`]: freshly gathered faces, bounds and BVH built
/// per ray, trim polygons built per candidate face — exactly the work the
/// pre-PERF-Q01 `classify_point` always did — plus the boundary skeleton the
/// grazing test reads, built once per query.
pub(crate) struct OneShotSource<'a> {
    pub(crate) topo: &'a Topology,
    pub(crate) faces: Vec<FaceId>,
    pub(crate) body: BodyShells,
    pub(crate) skeleton: graze::BoundarySkeleton,
}

impl ClassifySource for OneShotSource<'_> {
    fn check_boundary(&self, point: Point3, tolerance: f64) -> Result<bool, CheckError> {
        is_on_boundary(self.topo, &self.faces, point, tolerance)
    }

    fn count_crossings(&self, point: Point3, direction: Vec3) -> Result<u32, CheckError> {
        count_ray_crossings(
            self.topo,
            &self.faces,
            &self.body,
            point,
            direction,
            &self.skeleton,
        )
    }

    fn ray_grazes_boundary(&self, point: Point3, direction: Vec3) -> Result<bool, CheckError> {
        self.skeleton.grazed_by(self.topo, point, direction)
    }
}

/// Shared ray-vote loop behind both [`classify_point`] and [`PreparedSolid`].
///
/// Three irrational ray directions vote by crossing parity, with early exit
/// once two agree. A ray that grazes the boundary skeleton abstains, and the
/// perturbed recovery directions stand in for it; with no ray grazing, the
/// three base rays decide exactly as they always have. `source` supplies the
/// boundary test, the per-ray crossing counts and the grazing test.
///
/// # Errors
///
/// Returns an error if the source's topology lookups fail.
///
/// Takes the source as a trait object, so the loop compiles once for every
/// source rather than once per source type; each source call does a whole
/// boundary test or ray cast, far more than the indirect call.
#[inline(never)]
pub(crate) fn classify_point_with_source(
    source: &dyn ClassifySource,
    point: Point3,
    options: &ClassifyOptions,
) -> Result<PointClassification, CheckError> {
    if source.check_boundary(point, options.tolerance)? {
        return Ok(PointClassification::OnBoundary);
    }

    // Three irrational ray directions for majority-vote consensus.
    // If the first two agree, the third breaks no tie and we exit early.
    let base_dirs = [
        Vec3::new(
            0.573_576_436_351_046,
            0.740_535_693_464_567_5,
            0.350_889_803_483_932_2,
        ),
        Vec3::new(
            -0.350_889_803_483_932_2,
            0.573_576_436_351_046,
            0.740_535_693_464_567_5,
        ),
        Vec3::new(
            0.740_535_693_464_567_5,
            -0.350_889_803_483_932_2,
            0.573_576_436_351_046,
        ),
    ];
    let recovery_dirs = (0..options.max_recovery_attempts).map(recovery_direction);

    let mut inside_votes = 0u32;
    let mut outside_votes = 0u32;
    for dir in base_dirs.into_iter().chain(recovery_dirs) {
        if source.ray_grazes_boundary(point, dir)? {
            continue;
        }
        let crossings = match source.count_crossings(point, dir) {
            Ok(crossings) => crossings,
            Err(error) if is_unresolved_ray(&error) => continue,
            Err(error) => return Err(error),
        };
        if crossings % 2 == 1 {
            inside_votes += 1;
        } else {
            outside_votes += 1;
        }
        // Early exit: if 2 rays agree, that's the answer.
        if inside_votes >= 2 {
            return Ok(PointClassification::Inside);
        }
        if outside_votes >= 2 {
            return Ok(PointClassification::Outside);
        }
    }

    // Recovery ran out with no two clean rays agreeing. One clean vote
    // stands alone; otherwise fall back on the base rays' plain majority,
    // grazing or not — the verdict before any ray could abstain.
    if inside_votes != outside_votes {
        return Ok(if inside_votes > outside_votes {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        });
    }
    let mut base_inside = 0u32;
    let mut base_count = 0u32;
    let mut unresolved = None;
    for dir in base_dirs {
        match source.count_crossings(point, dir) {
            Ok(crossings) => {
                base_inside += crossings % 2;
                base_count += 1;
            }
            Err(error) if is_unresolved_ray(&error) => unresolved = Some(error),
            Err(error) => return Err(error),
        }
    }
    if base_count == 0 || 2 * base_inside == base_count {
        return Err(
            unresolved.unwrap_or_else(|| CheckError::ClassificationFailed(NURBS_RAY_GRAZE.into()))
        );
    }
    Ok(if 2 * base_inside > base_count {
        PointClassification::Inside
    } else {
        PointClassification::Outside
    })
}

/// The `attempt`-th recovery direction: a golden-ratio sequence on the unit
/// sphere.
#[allow(clippy::cast_precision_loss)]
fn recovery_direction(attempt: usize) -> Vec3 {
    let seed = (attempt as f64 + 1.0) * 0.618_033_988_749_895;
    let theta = seed * std::f64::consts::TAU;
    let phi = (seed * std::f64::consts::E).fract() * std::f64::consts::PI;
    Vec3::new(phi.sin() * theta.cos(), phi.sin() * theta.sin(), phi.cos())
}

/// Distance from `point` to the support surface of one face.
///
/// The cheap first half of the boundary test: no wire sampling, so the caller
/// only builds trim polygons once this is already within tolerance.
/// `tolerance` doubles as the NURBS projection tolerance, exactly as the
/// pre-refactor `is_on_boundary` passed it.
///
/// # Errors
///
/// Returns an error if the face handle is invalid.
pub(crate) fn face_surface_distance(
    topo: &Topology,
    fid: FaceId,
    point: Point3,
    tolerance: f64,
) -> Result<f64, CheckError> {
    face_surface_distance_cached(topo, fid, point, tolerance, None)
}

/// [`face_surface_distance`] with an optional prepared face cache, whose NURBS
/// projection seed grid gives the same Newton start and so the same distance.
///
/// # Errors
///
/// Returns an error if the face handle is invalid.
pub(crate) fn face_surface_distance_cached(
    topo: &Topology,
    fid: FaceId,
    point: Point3,
    tolerance: f64,
    cache: Option<&boundary::FaceCache>,
) -> Result<f64, CheckError> {
    let face = topo.face(fid)?;
    match face.surface() {
        FaceSurface::Plane { normal, d } => {
            let pv = Vec3::new(point.x(), point.y(), point.z());
            Ok((normal.dot(pv) - d).abs())
        }
        FaceSurface::Cylinder(cyl) => {
            let (u, v) = cyl.project_point(point);
            let on_surface = cyl.evaluate(u, v);
            Ok((point - on_surface).length())
        }
        FaceSurface::Cone(cone) => {
            let (u, v) = cone.project_point(point);
            let on_surface = cone.evaluate(u, v);
            Ok((point - on_surface).length())
        }
        FaceSurface::Sphere(sph) => {
            let (u, v) = sph.project_point(point);
            let on_surface = sph.evaluate(u, v);
            Ok((point - on_surface).length())
        }
        FaceSurface::Torus(tor) => {
            boundary::torus_face_distance(topo, fid, tor, point, tolerance, cache)
        }
        FaceSurface::Nurbs(surface) => {
            // Newton has no unique longitude at a pole. A clamped
            // sector corner is itself a surface point, including there.
            if surface.degree_u() == 2 && surface.control_points().len() == 3 {
                let row = &surface.control_points()[0];
                let gap = (point - row[0])
                    .length()
                    .min((point - row[row.len() - 1]).length());
                if gap < tolerance && crate::nurbs_cap::polar_sector(topo, fid, surface) {
                    return Ok(gap);
                }
            }
            let projection = match cache {
                Some(cache) => remus_math::nurbs::projection::project_point_to_surface_with_grid(
                    surface,
                    point,
                    tolerance,
                    cache.projection_grid(surface),
                ),
                None => remus_math::nurbs::projection::project_point_to_surface(
                    surface, point, tolerance,
                ),
            };
            match projection {
                Ok(proj) => Ok(proj.distance),
                Err(_) => Ok(f64::INFINITY),
            }
        }
    }
}

/// Containment second half of the boundary test: `point` is already within
/// tolerance of the face's support surface — check it falls inside the face's
/// trims (outer wire minus inner hole wires).
#[must_use]
pub(crate) fn trim_contains_point(trim: &boundary::FaceTrimData, point: Point3) -> bool {
    if !boundary::outer_contains_point(&trim.outer, point) {
        return false;
    }
    if trim.outer.len() < 3 {
        // Full-surface face (like torus with seam edges only).
        return true;
    }
    // A point in one of the face's holes lies in open space,
    // not on the trimmed face.
    let normal = boundary::polygon_normal(&trim.outer);
    !trim
        .holes
        .iter()
        .any(|hole| crate::util::point_in_polygon_3d(&point, hole, &normal))
}

/// Trim membership of a point already within tolerance of the face's
/// support surface: the UV trim for cylinder, cone and torus faces, whose
/// 3D outer polygon can project degenerately (RFC 0008 F4), the
/// stereographic chart for a sphere face whose trim holds a pole or winds
/// the axis (B264), else the projected polygon.
pub(crate) fn face_trim_contains(
    topo: &Topology,
    fid: FaceId,
    trim: &boundary::FaceTrimData,
    cache: Option<&boundary::FaceCache>,
    point: Point3,
) -> Result<bool, CheckError> {
    if let FaceSurface::Nurbs(s) = topo.face(fid)?.surface()
        && crate::nurbs_cap::polar_sector(topo, fid, s)
    {
        return Ok(true);
    }
    if let Some(inside) = boundary::analytic_uv_trim_contains(topo, fid, trim, cache, point)? {
        return Ok(inside);
    }
    if let Some(inside) = boundary::sphere_pole_trim_contains(topo, fid, trim, cache, point)? {
        return Ok(inside);
    }
    Ok(trim_contains_point(trim, point))
}

// A ray vote can abstain on a trim graze. For the boundary pre-check
// accept it only with a 3D witness within the query's own tolerance.
fn on_face_trim(
    topo: &Topology,
    fid: FaceId,
    trim: &boundary::FaceTrimData,
    cache: Option<&boundary::FaceCache>,
    point: Point3,
    tolerance: f64,
) -> Result<bool, CheckError> {
    face_trim_contains(topo, fid, trim, cache, point).or_else(|error| {
        boundary::torus_trim_contact(topo, fid, point, point, tolerance, error).map(|_| true)
    })
}

/// Whether a face's boundary trim is decided in its own `(u, v)` by
/// [`face_trim_contains`] rather than by the projected polygon.
pub(crate) const fn trim_is_uv_decided(surface: &FaceSurface) -> bool {
    matches!(
        surface,
        FaceSurface::Cylinder(_) | FaceSurface::Cone(_) | FaceSurface::Torus(_)
    )
}

/// Checks if a point is within `tolerance` of any face boundary.
///
/// Uses analytic point-to-surface distance for all surface types, then
/// verifies the projection falls within the face polygon. Trim polygons are
/// built lazily — outer wires only for faces the point is already near, hole
/// wires only when the point survives outer containment — exactly the
/// pre-PERF-Q01 order.
fn is_on_boundary(
    topo: &Topology,
    faces: &[FaceId],
    point: Point3,
    tolerance: f64,
) -> Result<bool, CheckError> {
    for &fid in faces {
        if face_surface_distance(topo, fid, point, tolerance)? < tolerance {
            if let Some(inside) =
                boundary::qualified_sphere_trim_contains(topo, fid, None, point, tolerance)?
            {
                if inside {
                    return Ok(true);
                }
                continue;
            }
            let surface = topo.face(fid)?.surface();
            if let FaceSurface::Nurbs(s) = surface
                && crate::nurbs_cap::polar_sector(topo, fid, s)
            {
                return Ok(true);
            }
            if trim_is_uv_decided(surface) || matches!(surface, FaceSurface::Sphere(_)) {
                let trim = boundary::FaceTrimData::build(topo, fid)?;
                if on_face_trim(topo, fid, &trim, None, point, tolerance)? {
                    return Ok(true);
                }
                continue;
            }
            let outer = boundary::FaceTrimData::build_outer(topo, fid)?;
            if boundary::outer_contains_point(&outer, point) {
                let holes = boundary::FaceTrimData::build_holes(topo, fid)?;
                if trim_contains_point(&boundary::FaceTrimData::from_parts(outer, holes), point) {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// Test whether `point` lies within `tolerance` of the solid's boundary.
///
/// Exposed so higher layers can reuse the same boundary test [`classify_point`]
/// applies, instead of duplicating the per-surface distance logic. In
/// particular `remus-operations` needs it for its tessellation-based winding
/// classifier, which cannot live in this crate (tessellation is L3).
///
/// # Errors
///
/// Returns an error if the solid or its faces contain invalid topology references.
pub fn is_point_on_boundary(
    topo: &Topology,
    solid: SolidId,
    point: Point3,
    tolerance: f64,
) -> Result<bool, CheckError> {
    let faces = remus_topology::explorer::solid_faces(topo, solid)?;
    is_on_boundary(topo, &faces, point, tolerance)
}

/// Classify a point relative to a solid using generalized winding numbers.
///
/// Sums the signed solid angles of each face's boundary-loop fan
/// triangulation, with holes subtracted.
///
/// # Accuracy
///
/// **Exact only for planar faces.** The fan is built from a face's *boundary
/// loop*, which equals the face itself only when the face is planar. For a
/// cylindrical face the loop is `bottom rim -> seam -> top rim -> seam`, whose
/// fan is not the tube, so the solid-angle sum is wrong for curved geometry —
/// interior points of a cylinder can read `Outside`. Subtracting holes (which
/// this does) does not change that.
///
/// For curved solids use [`classify_point`] (analytic ray casting, exact for
/// every supported surface type), or
/// `remus_operations::classify::classify_point_winding`, which sums solid
/// angles over a real watertight tessellation.
///
/// # Errors
///
/// Returns an error if the solid or its faces contain invalid topology references.
pub fn classify_point_winding(
    topo: &Topology,
    solid: SolidId,
    point: Point3,
    options: &ClassifyOptions,
) -> Result<PointClassification, CheckError> {
    let faces = remus_topology::explorer::solid_faces(topo, solid)?;
    if is_on_boundary(topo, &faces, point, options.tolerance)? {
        return Ok(PointClassification::OnBoundary);
    }

    let w = winding::winding_number(topo, solid, point)?;
    if w > 0.5 {
        Ok(PointClassification::Inside)
    } else {
        Ok(PointClassification::Outside)
    }
}

/// Robust classification combining winding numbers and ray casting.
///
/// Uses winding numbers first, falling back to ray casting when the
/// winding number is ambiguous (between 0.4 and 0.6).
///
/// # Accuracy
///
/// Inherits the curved-face limitation of [`classify_point_winding`]: a
/// confidently-wrong winding number (outside the 0.4..0.6 band) is returned
/// without ever consulting the ray caster. On curved solids prefer
/// [`classify_point`].
///
/// # Errors
///
/// Returns an error if the solid or its faces contain invalid topology references.
pub fn classify_point_robust(
    topo: &Topology,
    solid: SolidId,
    point: Point3,
    options: &ClassifyOptions,
) -> Result<PointClassification, CheckError> {
    let faces = remus_topology::explorer::solid_faces(topo, solid)?;
    if is_on_boundary(topo, &faces, point, options.tolerance)? {
        return Ok(PointClassification::OnBoundary);
    }

    let w = winding::winding_number(topo, solid, point)?;
    if w > 0.6 {
        return Ok(PointClassification::Inside);
    }
    if w < 0.4 {
        return Ok(PointClassification::Outside);
    }
    classify_point(topo, solid, point, options)
}

/// Count total ray crossings across all faces of a shell.
///
/// Builds a BVH over face AABBs to skip faces whose bounding box
/// the ray does not intersect.
fn count_ray_crossings(
    topo: &Topology,
    faces: &[FaceId],
    body: &BodyShells,
    origin: Point3,
    direction: Vec3,
    skeleton: &graze::BoundarySkeleton,
) -> Result<u32, CheckError> {
    use remus_math::bvh::Bvh;

    let face_aabbs: Vec<(usize, remus_math::aabb::Aabb3)> = faces
        .iter()
        .enumerate()
        .filter_map(|(i, &fid)| {
            crate::perf::bump_classify_face_aabb_eval();
            crate::util::face_ray_bound(topo, fid)
                .ok()
                .map(|aabb| (i, aabb))
        })
        .collect();
    let bvh = Bvh::build(&face_aabbs);
    crate::perf::bump_classify_bvh_build();

    // query_ray returns the primitive IDs (the `i` values), which are
    // indices into the original `faces` slice.
    let candidates = bvh.query_ray(origin, direction);

    let mut crossings = 0u32;
    for face_idx in candidates {
        let face = faces[face_idx];
        crossings += boundary::count_face_ray_crossings_cached(
            topo,
            face,
            None,
            None,
            origin,
            direction,
            skeleton.elliptic_trim(face),
            Some(body),
        )?;
    }
    Ok(crossings)
}

// ===========================================================================
// Tests
// ===========================================================================

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests {
    use super::winding;
    use super::*;
    use remus_topology::face::FaceSurface;
    use remus_topology::solid::{Solid, SolidId};
    use remus_topology::test_utils::make_unit_cube_manifold;

    fn make_hollow_unit_cube(topo: &mut Topology) -> SolidId {
        let outer = make_unit_cube_manifold(topo);
        let inner = make_unit_cube_manifold(topo);
        let inner_shell = topo.solid(inner).unwrap().outer_shell();

        for vertex_id in remus_topology::explorer::solid_vertices(topo, inner).unwrap() {
            let point = topo.vertex(vertex_id).unwrap().point();
            topo.vertex_mut(vertex_id).unwrap().set_point(Point3::new(
                0.25 + 0.5 * point.x(),
                0.25 + 0.5 * point.y(),
                0.25 + 0.5 * point.z(),
            ));
        }

        let inner_faces = topo.shell(inner_shell).unwrap().faces().to_vec();
        for face_id in inner_faces {
            let (normal, wire_id) = match topo.face(face_id).unwrap().surface() {
                FaceSurface::Plane { normal, .. } => {
                    (*normal, topo.face(face_id).unwrap().outer_wire())
                }
                _ => unreachable!("test cube faces are planar"),
            };
            let wire = topo.wire(wire_id).unwrap();
            let oriented_edge = wire.edges()[0];
            let edge = topo.edge(oriented_edge.edge()).unwrap();
            let point = topo
                .vertex(oriented_edge.oriented_start(edge))
                .unwrap()
                .point();
            let d = normal.dot(Vec3::new(point.x(), point.y(), point.z()));
            let face = topo.face_mut(face_id).unwrap();
            face.set_surface(FaceSurface::Plane { normal, d });
            face.set_reversed(true);
        }

        let outer_shell = topo.solid(outer).unwrap().outer_shell();
        topo.add_solid(Solid::new(outer_shell, vec![inner_shell]))
    }

    #[test]
    fn point_inside_box() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let center = Point3::new(0.5, 0.5, 0.5);
        let opts = ClassifyOptions::default();

        let result = classify_point(&topo, solid, center, &opts).unwrap();
        assert_eq!(result, PointClassification::Inside);
    }

    #[test]
    fn hollow_solid_classifiers_subtract_inner_shell() {
        let mut topo = Topology::new();
        let solid = make_hollow_unit_cube(&mut topo);
        let options = ClassifyOptions::default();
        let cavity = Point3::new(0.5, 0.5, 0.5);
        let material = Point3::new(0.1, 0.1, 0.1);

        for classify in [
            classify_point,
            classify_point_winding,
            classify_point_robust,
        ] {
            assert_eq!(
                classify(&topo, solid, cavity, &options).unwrap(),
                PointClassification::Outside
            );
            assert_eq!(
                classify(&topo, solid, material, &options).unwrap(),
                PointClassification::Inside
            );
        }

        let properties_options = crate::properties::PropertiesOptions::default();
        let volume = crate::properties::solid_volume(&topo, solid, &properties_options).unwrap();
        let area = crate::properties::solid_area(&topo, solid, &properties_options).unwrap();
        let center = crate::properties::center_of_mass(&topo, solid, &properties_options).unwrap();
        assert!((volume - 0.875).abs() < 1e-12, "volume={volume}");
        assert!((area - 7.5).abs() < 1e-12, "area={area}");
        assert!((center - Point3::new(0.5, 0.5, 0.5)).length() < 1e-12);
    }

    #[test]
    fn point_outside_box() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let far = Point3::new(5.0, 5.0, 5.0);
        let opts = ClassifyOptions::default();

        let result = classify_point(&topo, solid, far, &opts).unwrap();
        assert_eq!(result, PointClassification::Outside);
    }

    #[test]
    fn point_on_boundary_box() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        // Center of the top face (z=1).
        let on_face = Point3::new(0.5, 0.5, 1.0);
        let opts = ClassifyOptions::default();

        let result = classify_point(&topo, solid, on_face, &opts).unwrap();
        assert_eq!(result, PointClassification::OnBoundary);
    }

    #[test]
    fn point_near_edge_outside() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        // Just outside the box along the x-axis.
        let outside = Point3::new(1.001, 0.5, 0.5);
        let opts = ClassifyOptions::default();

        let result = classify_point(&topo, solid, outside, &opts).unwrap();
        assert_eq!(result, PointClassification::Outside);
    }

    #[test]
    fn point_at_corner_boundary() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        // Very close to a vertex of the box.
        let near_corner = Point3::new(0.0, 0.0, 0.0);
        let opts = ClassifyOptions::default();

        let result = classify_point(&topo, solid, near_corner, &opts).unwrap();
        assert_eq!(result, PointClassification::OnBoundary);
    }

    #[test]
    fn winding_inside_box() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let center = Point3::new(0.5, 0.5, 0.5);

        let w = winding::winding_number(&topo, solid, center).unwrap();
        assert!(
            w > 0.5,
            "winding number for interior point should be > 0.5, got {w}"
        );
    }

    #[test]
    fn winding_outside_box() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let far = Point3::new(5.0, 5.0, 5.0);

        let w = winding::winding_number(&topo, solid, far).unwrap();
        assert!(
            w < 0.5,
            "winding number for exterior point should be < 0.5, got {w}"
        );
    }

    #[test]
    fn classify_winding_matches_ray() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let center = Point3::new(0.5, 0.5, 0.5);
        let opts = ClassifyOptions::default();

        let ray_result = classify_point(&topo, solid, center, &opts).unwrap();
        let winding_result = classify_point_winding(&topo, solid, center, &opts).unwrap();
        assert_eq!(ray_result, winding_result);
    }

    #[test]
    fn point_negative_quadrant_outside() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let neg = Point3::new(-1.0, -1.0, -1.0);
        let opts = ClassifyOptions::default();

        let result = classify_point(&topo, solid, neg, &opts).unwrap();
        assert_eq!(result, PointClassification::Outside);
    }

    /// Add a planar face whose plane normal is taken from the loop's own
    /// winding, so every wire orientation stays consistent with the outward
    /// normal it implies.
    fn add_planar_face(
        topo: &mut Topology,
        outer: &[Point3],
        holes: &[Vec<Point3>],
        tol: f64,
    ) -> remus_topology::face::FaceId {
        use remus_topology::builder::make_polygon_wire;
        use remus_topology::face::Face;

        let normal = crate::util::polygon_normal(outer);
        let p0 = outer[0];
        let d = normal.dot(Vec3::new(p0.x(), p0.y(), p0.z()));
        let outer_wire = make_polygon_wire(topo, outer, tol).unwrap();
        let inner_wires = holes
            .iter()
            .map(|h| make_polygon_wire(topo, h, tol).unwrap())
            .collect();
        topo.add_face(Face::new(
            outer_wire,
            inner_wires,
            FaceSurface::Plane { normal, d },
        ))
    }

    /// Build a square slab (x,y in `[0,4]`, z in `[0,1]`) pierced by a square
    /// through-hole (x,y in `[1,3]`).
    ///
    /// The z=0 and z=1 caps each carry the hole as an inner wire — the shape
    /// a boolean cut leaves behind, and the one a classifier that reads only
    /// outer wires gets wrong. The hole is wide relative to the slab so the
    /// classifier's fixed ray directions actually travel up it instead of
    /// leaving through a side wall first.
    fn make_slab_with_square_hole(topo: &mut Topology) -> SolidId {
        use remus_topology::shell::Shell;

        const TOL: f64 = 1e-7;
        const Z0: f64 = 0.0;
        const Z1: f64 = 1.0;
        let (lo, hi) = (1.0_f64, 3.0_f64);

        // Square ring, counter-clockwise seen from +z.
        let ccw = |z: f64, a: f64, b: f64| {
            vec![
                Point3::new(a, a, z),
                Point3::new(b, a, z),
                Point3::new(b, b, z),
                Point3::new(a, b, z),
            ]
        };
        let cw = |z: f64, a: f64, b: f64| {
            let mut r = ccw(z, a, b);
            r.reverse();
            r
        };

        let mut faces = Vec::new();
        // Bottom cap: outer clockwise (normal -z), hole wound the other way.
        faces.push(add_planar_face(
            topo,
            &cw(Z0, 0.0, 4.0),
            &[ccw(Z0, lo, hi)],
            TOL,
        ));
        // Top cap: outer counter-clockwise (normal +z), hole reversed.
        faces.push(add_planar_face(
            topo,
            &ccw(Z1, 0.0, 4.0),
            &[cw(Z1, lo, hi)],
            TOL,
        ));

        // Walls. Traversing the base counter-clockwise then rising gives a
        // Newell normal of (dy, -dx) — outward for the slab rim. The hole
        // ring is walked clockwise so its walls face into the hole, i.e.
        // away from material in both cases.
        for ring in [ccw(Z0, 0.0, 4.0), cw(Z0, lo, hi)] {
            for i in 0..4 {
                let a = ring[i];
                let b = ring[(i + 1) % 4];
                faces.push(add_planar_face(
                    topo,
                    &[
                        Point3::new(a.x(), a.y(), Z0),
                        Point3::new(b.x(), b.y(), Z0),
                        Point3::new(b.x(), b.y(), Z1),
                        Point3::new(a.x(), a.y(), Z1),
                    ],
                    &[],
                    TOL,
                ));
            }
        }

        let shell = topo.add_shell(Shell::new(faces).unwrap());
        topo.add_solid(Solid::new(shell, vec![]))
    }

    /// The fixture itself must be a well-formed solid: every wall and cap
    /// normal points away from material, and the volume is the slab minus
    /// the through-hole.
    #[test]
    fn slab_with_square_hole_fixture_is_well_formed() {
        let mut topo = Topology::new();
        let solid = make_slab_with_square_hole(&mut topo);
        let opts = crate::properties::PropertiesOptions::default();
        let volume = crate::properties::solid_volume(&topo, solid, &opts).unwrap();
        assert!(
            (volume - 12.0).abs() < 1e-9,
            "4x4x1 slab minus a 2x2x1 hole should be 12, got {volume}"
        );
    }

    /// Regression: a ray passing through a face's hole must not be counted as
    /// a crossing. `face_polygon` returns only the outer wire, so a holed cap
    /// reported a crossing for rays travelling up the through-hole, flipping
    /// the parity and classifying exterior points as Inside.
    #[test]
    fn holed_face_does_not_count_crossings_through_the_hole() {
        let mut topo = Topology::new();
        let solid = make_slab_with_square_hole(&mut topo);
        let opts = ClassifyOptions::default();

        // Just below the bottom cap, under the hole: every ray crosses the
        // z=0 plane inside the hole, which is open space, not material.
        // Likewise just under the top cap, and mid-hole.
        let outside = [
            Point3::new(2.0, 2.0, -0.05),
            Point3::new(1.6, 2.3, -0.05),
            Point3::new(2.4, 1.7, -0.02),
            Point3::new(2.0, 2.0, 0.95),
            Point3::new(2.0, 2.0, 0.5),
            Point3::new(2.0, 2.0, 1.05),
        ];
        for p in outside {
            assert_eq!(
                classify_point(&topo, solid, p, &opts).unwrap(),
                PointClassification::Outside,
                "probe {p:?}"
            );
        }

        // Material away from the hole must still read Inside.
        let inside = [
            Point3::new(0.5, 0.5, 0.5),
            Point3::new(3.5, 2.0, 0.5),
            Point3::new(2.0, 0.5, 0.5),
            Point3::new(0.5, 3.5, 0.25),
            Point3::new(3.5, 3.5, 0.75),
        ];
        for p in inside {
            assert_eq!(
                classify_point(&topo, solid, p, &opts).unwrap(),
                PointClassification::Inside,
                "probe {p:?}"
            );
        }
    }

    /// A point sitting in the open space of a through-hole is not "on" the
    /// cap face whose plane it happens to share.
    #[test]
    fn point_in_hole_is_not_on_boundary() {
        let mut topo = Topology::new();
        let solid = make_slab_with_square_hole(&mut topo);
        let opts = ClassifyOptions::default();

        assert_eq!(
            classify_point(&topo, solid, Point3::new(2.0, 2.0, 0.0), &opts).unwrap(),
            PointClassification::Outside,
            "hole centre on the z=0 cap plane is open space"
        );
        // The cap itself, away from the hole, is still boundary.
        assert_eq!(
            classify_point(&topo, solid, Point3::new(0.5, 0.5, 0.0), &opts).unwrap(),
            PointClassification::OnBoundary
        );
    }

    /// The winding classifier subtracts holes too.
    #[test]
    fn winding_number_subtracts_face_holes() {
        let mut topo = Topology::new();
        let solid = make_slab_with_square_hole(&mut topo);

        let in_hole = winding::winding_number(&topo, solid, Point3::new(2.0, 2.0, 0.5)).unwrap();
        assert!(
            in_hole < 0.5,
            "through-hole interior should be out: {in_hole}"
        );
        let in_material =
            winding::winding_number(&topo, solid, Point3::new(0.5, 0.5, 0.5)).unwrap();
        assert!(
            in_material > 0.5,
            "slab material should be in: {in_material}"
        );
    }

    /// Build the 3-face solid a partial-turn circle revolve produces: one
    /// trimmed torus band (u in `[0, angle]`, full tube wrap; wire = two
    /// closed rim circles + a doubled seam arc, only 2 distinct vertices)
    /// plus two planar disc caps each bounded by a single closed circle.
    fn make_partial_torus_band(topo: &mut Topology, big_r: f64, rho: f64, angle: f64) -> SolidId {
        use remus_math::curves::Circle3D;
        use remus_math::surfaces::ToroidalSurface;
        use remus_topology::edge::{Edge, EdgeCurve};
        use remus_topology::face::{Face, FaceSurface};
        use remus_topology::shell::Shell;
        use remus_topology::solid::Solid;
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::{OrientedEdge, Wire};

        let (sin_a, cos_a) = angle.sin_cos();
        let v1 = topo.add_vertex(Vertex::new(Point3::new(big_r, 0.0, -rho), 1e-7));
        let v2 = topo.add_vertex(Vertex::new(
            Point3::new(big_r * cos_a, big_r * sin_a, -rho),
            1e-7,
        ));

        let rim1 =
            Circle3D::new(Point3::new(big_r, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0), rho).unwrap();
        let rim2 = Circle3D::new(
            Point3::new(big_r * cos_a, big_r * sin_a, 0.0),
            Vec3::new(-sin_a, cos_a, 0.0),
            rho,
        )
        .unwrap();
        let seam =
            Circle3D::new(Point3::new(0.0, 0.0, -rho), Vec3::new(0.0, 0.0, 1.0), big_r).unwrap();

        let mut rim1_edge = Edge::new(v1, v1, EdgeCurve::Circle(rim1.clone()));
        let rim1_anchor = rim1.project(topo.vertex(v1).unwrap().point());
        rim1_edge.set_trim(Some((rim1_anchor, rim1_anchor + std::f64::consts::TAU)));
        let e_rim1 = topo.add_edge(rim1_edge);

        let mut rim2_edge = Edge::new(v2, v2, EdgeCurve::Circle(rim2.clone()));
        let rim2_anchor = rim2.project(topo.vertex(v2).unwrap().point());
        rim2_edge.set_trim(Some((rim2_anchor, rim2_anchor + std::f64::consts::TAU)));
        let e_rim2 = topo.add_edge(rim2_edge);

        let mut seam_edge = Edge::new(v1, v2, EdgeCurve::Circle(seam.clone()));
        let seam_start = seam.project(topo.vertex(v1).unwrap().point());
        let canonical_seam_end = seam.project(topo.vertex(v2).unwrap().point());
        let seam_end = if canonical_seam_end <= seam_start {
            canonical_seam_end + std::f64::consts::TAU
        } else {
            canonical_seam_end
        };
        seam_edge.set_trim(Some((seam_start, seam_end)));
        let e_seam = topo.add_edge(seam_edge);

        let band_wire = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(e_rim1, true),
                    OrientedEdge::new(e_seam, true),
                    OrientedEdge::new(e_rim2, false),
                    OrientedEdge::new(e_seam, false),
                ],
                true,
            )
            .unwrap(),
        );
        let torus = ToroidalSurface::with_axis(
            Point3::new(0.0, 0.0, 0.0),
            big_r,
            rho,
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        let band = topo.add_face(Face::new(band_wire, vec![], FaceSurface::Torus(torus)));

        let cap1_wire =
            topo.add_wire(Wire::new(vec![OrientedEdge::new(e_rim1, false)], true).unwrap());
        let cap1 = topo.add_face(Face::new(
            cap1_wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 1.0, 0.0),
                d: 0.0,
            },
        ));
        let cap2_wire =
            topo.add_wire(Wire::new(vec![OrientedEdge::new(e_rim2, true)], true).unwrap());
        let cap2 = topo.add_face(Face::new(
            cap2_wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(-sin_a, cos_a, 0.0),
                d: 0.0,
            },
        ));

        let shell = topo.add_shell(Shell::new(vec![band, cap1, cap2]).unwrap());
        topo.add_solid(Solid::new(shell, vec![]))
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn ray_distances_clip_the_near_half_of_a_torus() {
        let mut topo = Topology::new();
        let solid = make_partial_torus_band(&mut topo, 6.0, 2.0, std::f64::consts::FRAC_PI_2);
        // The diagonal crosses the complete carrier at 2, 6, 14 and 18.
        // Only its positive quadrant is present.
        let d = Vec3::new(1.0, 1.0, 0.0);
        let start = Point3::new(0.0, 0.0, 0.0) - d.normalize().unwrap() * 10.0;
        let hits = solid_ray_distances(&topo, solid, &[(start, d)]).unwrap();
        assert_eq!(hits[0].len(), 2, "{hits:?}");
        assert!((hits[0][0] - 14.0).abs() < 1e-10);
        assert!((hits[0][1] - 18.0).abs() < 1e-10);
    }

    /// Regression: interior points of a partial-turn torus band read Outside.
    /// Two stacked roots: the local Ferrari ray-torus quartic missed real
    /// roots and emitted off-surface spurious ones, and `face_aabb` collapsed
    /// each cap disc (single closed-circle wire, one vertex) to a point AABB,
    /// so the BVH prefilter never offered the caps and their crossings were
    /// dropped from the parity count.
    #[test]
    fn partial_torus_band_interior_points() {
        let (big_r, rho, angle) = (6.0_f64, 2.0_f64, 2.0 * std::f64::consts::PI / 3.0);
        let mut topo = Topology::new();
        let solid = make_partial_torus_band(&mut topo, big_r, rho, angle);
        let opts = ClassifyOptions::default();

        let mid = angle / 2.0;
        let inside = [
            Point3::new(big_r * mid.cos(), big_r * mid.sin(), 0.0),
            Point3::new(big_r * mid.cos(), big_r * mid.sin(), 1.0),
            Point3::new(big_r * mid.cos(), big_r * mid.sin(), -1.0),
            Point3::new(big_r * 0.05f64.cos(), big_r * 0.05f64.sin(), 0.0),
            Point3::new(
                big_r * (angle - 0.05).cos(),
                big_r * (angle - 0.05).sin(),
                0.0,
            ),
            Point3::new((big_r - 1.5) * mid.cos(), (big_r - 1.5) * mid.sin(), 0.0),
            Point3::new((big_r + 1.5) * mid.cos(), (big_r + 1.5) * mid.sin(), 0.0),
        ];
        for p in inside {
            let result = classify_point(&topo, solid, p, &opts).unwrap();
            assert_eq!(result, PointClassification::Inside, "probe {p:?}");
        }

        let outside = [
            Point3::new(big_r * mid.cos(), big_r * mid.sin(), 2.5),
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(-big_r, 0.0, 0.0),
            Point3::new(
                big_r * (angle + 0.1).cos(),
                big_r * (angle + 0.1).sin(),
                0.0,
            ),
            Point3::new(big_r * (-0.1f64).cos(), big_r * (-0.1f64).sin(), 0.0),
        ];
        for p in outside {
            let result = classify_point(&topo, solid, p, &opts).unwrap();
            assert_eq!(result, PointClassification::Outside, "probe {p:?}");
        }
    }

    const BASE_DIRS: [Vec3; 3] = [
        Vec3::new(
            0.573_576_436_351_046,
            0.740_535_693_464_567_5,
            0.350_889_803_483_932_2,
        ),
        Vec3::new(
            -0.350_889_803_483_932_2,
            0.573_576_436_351_046,
            0.740_535_693_464_567_5,
        ),
        Vec3::new(
            0.740_535_693_464_567_5,
            -0.350_889_803_483_932_2,
            0.573_576_436_351_046,
        ),
    ];

    /// A planar tetrahedron around `origin` with one vertex on each of the
    /// first two base rays (at 1.5 and 2.5), the other two behind the origin.
    /// Both rays leave through a vertex shared by three faces.
    fn tetrahedron_on_base_rays(topo: &mut Topology, origin: Point3) -> SolidId {
        use remus_topology::edge::{Edge, EdgeCurve};
        use remus_topology::face::Face;
        use remus_topology::shell::Shell;
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::{OrientedEdge, Wire};

        let back = (BASE_DIRS[0] + BASE_DIRS[1]).normalize().unwrap();
        let side = BASE_DIRS[0].cross(BASE_DIRS[1]).normalize().unwrap();
        let mut p = [
            origin + BASE_DIRS[0] * 1.5,
            origin + BASE_DIRS[1] * 2.5,
            origin - back * 2.0 + side * 1.5,
            origin - back * 2.0 - side * 1.5,
        ];
        // Outward faces need (p1 - p0) × (p2 - p0) · (p3 - p0) < 0.
        if (p[1] - p[0]).cross(p[2] - p[0]).dot(p[3] - p[0]) > 0.0 {
            p.swap(1, 2);
        }
        let v: Vec<_> = p
            .iter()
            .map(|&q| topo.add_vertex(Vertex::new(q, 1e-7)))
            .collect();
        let mut edges = std::collections::BTreeMap::new();
        let mut faces = Vec::new();
        for tri in [[0, 1, 2], [0, 3, 1], [1, 3, 2], [2, 3, 0]] {
            let mut uses = Vec::new();
            for k in 0..3 {
                let (a, b) = (tri[k], tri[(k + 1) % 3]);
                let key = (a.min(b), a.max(b));
                let edge = *edges.entry(key).or_insert_with(|| {
                    topo.add_edge(Edge::new(v[key.0], v[key.1], EdgeCurve::Line))
                });
                uses.push(OrientedEdge::new(edge, a < b));
            }
            let normal = (p[tri[1]] - p[tri[0]])
                .cross(p[tri[2]] - p[tri[0]])
                .normalize()
                .unwrap();
            let q = p[tri[0]];
            let d = normal.dot(Vec3::new(q.x(), q.y(), q.z()));
            let wire = topo.add_wire(Wire::new(uses, true).unwrap());
            faces.push(topo.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d })));
        }
        let shell = topo.add_shell(Shell::new(faces).unwrap());
        topo.add_solid(Solid::new(shell, vec![]))
    }

    /// Regression (HC-11): both rays through a vertex counted 0 crossings,
    /// outvoting the clean third ray, so an interior point read Outside and
    /// the recovery loop, unreachable behind three binary votes, never ran.
    #[test]
    fn rays_through_vertices_abstain_and_recovery_decides() {
        let origin = Point3::new(0.0, -0.2, 0.3);
        let mut topo = Topology::new();
        let solid = tetrahedron_on_base_rays(&mut topo, origin);
        let opts = ClassifyOptions::default();

        let prepared = PreparedSolid::prepare(&topo, solid).unwrap();
        assert_eq!(
            prepared.count_ray_crossings(origin, BASE_DIRS[2]).unwrap(),
            1
        );

        assert_eq!(
            classify_point(&topo, solid, origin, &opts).unwrap(),
            PointClassification::Inside
        );
        assert_eq!(
            prepared.classify_point(origin, &opts).unwrap(),
            PointClassification::Inside
        );
        let mut cache = ClassificationCache::default();
        assert_eq!(
            cache.classify_point(&topo, solid, origin, &opts).unwrap(),
            PointClassification::Inside
        );
    }

    /// The same tetrahedron translated far from the world origin: the graze
    /// margin must cover the roundoff of coordinates near 1e9 (one ULP is
    /// about 1.2e-7 there), or the vertex rays vote again.
    #[test]
    fn rays_through_vertices_abstain_far_from_the_origin() {
        for offset in [1e6, 1e9] {
            let origin = Point3::new(offset, -0.2 - offset, 0.3 + offset);
            let mut topo = Topology::new();
            let solid = tetrahedron_on_base_rays(&mut topo, origin);
            let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
            let skeleton = graze::BoundarySkeleton::build(&topo, &faces).unwrap();
            for dir in &BASE_DIRS[..2] {
                assert!(
                    skeleton.grazed_by(&topo, origin, *dir).unwrap(),
                    "offset {offset}: ray {dir:?}"
                );
            }
            assert_eq!(
                classify_point(&topo, solid, origin, &ClassifyOptions::default()).unwrap(),
                PointClassification::Inside,
                "offset {offset}"
            );
        }
    }

    /// A ray cast from far away (1e9) at a unit cube's corner rounds at the
    /// origin's scale: the edge boxes, axis-aligned and thin, must be widened
    /// by the same per-query margin as the distance test.
    #[test]
    fn rays_from_a_distant_origin_graze_thin_edge_boxes() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
        let skeleton = graze::BoundarySkeleton::build(&topo, &faces).unwrap();
        let origin = Point3::new(1e9, 0.7e9, 0.3e9);
        // 1.4e-6 off the vertical edge at x = y = 1: far inside the query's
        // ~5.7e-5 roundoff margin, far outside the build-time box padding.
        let target = Point3::new(1.0 + 1e-6, 1.0 + 1e-6, 0.5);
        assert!(skeleton.grazed_by(&topo, origin, target - origin).unwrap());
    }

    #[test]
    fn skeleton_flags_exactly_the_rays_through_vertices() {
        let origin = Point3::new(0.0, -0.2, 0.3);
        let mut topo = Topology::new();
        let solid = tetrahedron_on_base_rays(&mut topo, origin);
        let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
        let skeleton = graze::BoundarySkeleton::build(&topo, &faces).unwrap();
        for (dir, grazes) in BASE_DIRS.iter().zip([true, true, false]) {
            assert_eq!(
                skeleton.grazed_by(&topo, origin, *dir).unwrap(),
                grazes,
                "ray {dir:?}"
            );
        }
    }

    /// Curved edges graze through their chords, sampled on first use: a ray
    /// through a rim vertex or a seam chord vertex abstains; one clear of
    /// every edge does not.
    #[test]
    fn skeleton_flags_rays_through_curved_edges() {
        let (big_r, rho, angle) = (6.0_f64, 2.0_f64, 2.0 * std::f64::consts::PI / 3.0);
        let mut topo = Topology::new();
        let solid = make_partial_torus_band(&mut topo, big_r, rho, angle);
        let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
        let skeleton = graze::BoundarySkeleton::build(&topo, &faces).unwrap();

        let mid = angle / 2.0;
        let origin = Point3::new(big_r * mid.cos(), big_r * mid.sin(), 0.0);
        let rim_vertex = Point3::new(big_r, 0.0, -rho);
        // The seam's middle chord vertex (sample 16 of 32 over [0, angle]).
        let seam_mid = Point3::new(big_r * mid.cos(), big_r * mid.sin(), -rho);
        for (target, grazes) in [
            (rim_vertex, true),
            (seam_mid, true),
            (origin + Vec3::new(0.0, 0.0, 1.0), false),
        ] {
            assert_eq!(
                skeleton.grazed_by(&topo, origin, target - origin).unwrap(),
                grazes,
                "ray to {target:?}"
            );
        }
        assert_eq!(
            classify_point(&topo, solid, origin, &ClassifyOptions::default()).unwrap(),
            PointClassification::Inside
        );
    }

    /// A source whose rays graze or not by index and count fixed parities.
    struct ScriptedSource {
        /// `(grazes, crossings)` per ray, base rays first, in draw order.
        rays: Vec<(bool, u32)>,
        directions: Vec<Vec3>,
        counted: std::cell::RefCell<Vec<usize>>,
    }

    impl ScriptedSource {
        fn new(rays: Vec<(bool, u32)>) -> Self {
            let directions = BASE_DIRS
                .iter()
                .copied()
                .chain((0..rays.len().saturating_sub(3)).map(recovery_direction))
                .collect();
            Self {
                rays,
                directions,
                counted: std::cell::RefCell::new(Vec::new()),
            }
        }

        fn index(&self, direction: Vec3) -> usize {
            self.directions
                .iter()
                .position(|d| {
                    d.0.iter()
                        .zip(direction.0.iter())
                        .all(|(a, b)| a.to_bits() == b.to_bits())
                })
                .unwrap()
        }
    }

    impl ClassifySource for ScriptedSource {
        fn check_boundary(&self, _: Point3, _: f64) -> Result<bool, CheckError> {
            Ok(false)
        }

        fn count_crossings(&self, _: Point3, direction: Vec3) -> Result<u32, CheckError> {
            let i = self.index(direction);
            self.counted.borrow_mut().push(i);
            if self.rays[i].1 == u32::MAX {
                return Err(CheckError::ClassificationFailed(NURBS_RAY_GRAZE.into()));
            }
            Ok(self.rays[i].1)
        }

        fn ray_grazes_boundary(&self, _: Point3, direction: Vec3) -> Result<bool, CheckError> {
            Ok(self.rays[self.index(direction)].0)
        }
    }

    #[test]
    fn uncertain_nurbs_tangencies_abstain_and_recovery_decides() {
        let source = ScriptedSource::new(vec![
            (false, u32::MAX),
            (false, u32::MAX),
            (false, 1),
            (false, 1),
        ]);
        let options = ClassifyOptions {
            tolerance: 1e-7,
            max_recovery_attempts: 1,
        };
        assert_eq!(
            classify_point_with_source(&source, Point3::new(0.0, 0.0, 0.0), &options).unwrap(),
            PointClassification::Inside
        );
        assert_eq!(*source.counted.borrow(), vec![0, 1, 2, 3]);
        let source = ScriptedSource::new(vec![(false, u32::MAX); 3]);
        let options = ClassifyOptions {
            max_recovery_attempts: 0,
            ..options
        };
        assert!(classify_point_with_source(&source, Point3::new(0.0, 0.0, 0.0), &options).is_err());
    }

    #[test]
    fn grazing_rays_draw_recovery_directions_up_to_the_option() {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let options = |attempts| ClassifyOptions {
            tolerance: 1e-6,
            max_recovery_attempts: attempts,
        };
        // Two grazing base rays that read Outside, then clean recovery rays
        // that read Inside: the second recovery ray settles it.
        let rays = vec![(true, 0), (true, 2), (false, 1), (false, 1), (false, 1)];
        let source = ScriptedSource::new(rays.clone());
        assert_eq!(
            classify_point_with_source(&source, origin, &options(2)).unwrap(),
            PointClassification::Inside
        );
        assert_eq!(*source.counted.borrow(), vec![2, 3]);

        // No recovery allowed: the lone clean base ray decides.
        let source = ScriptedSource::new(rays);
        assert_eq!(
            classify_point_with_source(&source, origin, &options(0)).unwrap(),
            PointClassification::Inside
        );
        assert_eq!(*source.counted.borrow(), vec![2]);

        // Every ray grazes: fall back on the base rays' plain majority.
        let rays = vec![(true, 0), (true, 2), (true, 1), (true, 1)];
        let source = ScriptedSource::new(rays);
        assert_eq!(
            classify_point_with_source(&source, origin, &options(1)).unwrap(),
            PointClassification::Outside
        );
        assert_eq!(*source.counted.borrow(), vec![0, 1, 2]);

        // Clean base rays: the recovery directions are never drawn.
        let rays = vec![(false, 1), (false, 0), (false, 3), (false, 0)];
        let source = ScriptedSource::new(rays);
        assert_eq!(
            classify_point_with_source(&source, origin, &options(1)).unwrap(),
            PointClassification::Inside
        );
        assert_eq!(*source.counted.borrow(), vec![0, 1, 2]);
    }

    /// A cap disc bounded by a single closed circle edge must get a full-disc
    /// AABB, not a point box at its lone seam vertex (the collapsed box
    /// starved the classifier's BVH prefilter).
    #[test]
    fn face_aabb_covers_closed_circle_boundary() {
        let (big_r, rho, angle) = (6.0_f64, 2.0_f64, 2.0 * std::f64::consts::PI / 3.0);
        let mut topo = Topology::new();
        let solid = make_partial_torus_band(&mut topo, big_r, rho, angle);
        let shell = topo
            .shell(topo.solid(solid).unwrap().outer_shell())
            .unwrap();

        // Face index 1 is the y=0 cap: disc center (6,0,0) radius 2 in the
        // xz-plane, so the AABB must span x in [4,8] and z in [-2,2].
        let cap = shell.faces()[1];
        let aabb = crate::util::face_aabb(&topo, cap).unwrap();
        assert!(
            aabb.min.x() < 4.0 + 1e-9 && aabb.max.x() > 8.0 - 1e-9,
            "cap AABB x-span collapsed: {aabb:?}"
        );
        assert!(
            aabb.min.z() < -2.0 + 1e-9 && aabb.max.z() > 2.0 - 1e-9,
            "cap AABB z-span collapsed: {aabb:?}"
        );
    }
}
