// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Point-in-solid classification via ray casting and generalized winding
//! numbers.
//!
//! Determines whether a 3D point is inside, outside, or on the boundary of a
//! solid.
//!
//! Three classifiers are provided:
//! - [`classify_point`]: analytic ray casting. Delegates to
//!   [`remus_check::classify::classify_point`], which is the ground-truth
//!   classifier — exact for every supported surface type, and hole-aware.
//! - [`classify_point_winding`]: a true generalized winding number, summing
//!   signed solid angles over a watertight tessellation of the solid.
//! - [`classify_point_robust`]: winding numbers with a ray-casting fallback in
//!   the ambiguous band and near the mesh.
//!
//! # Why winding lives here and not in `remus-check`
//!
//! A correct winding number needs a triangulation of the solid, and the mesher
//! is L3 (`crate::tessellate`) while `remus-check` is L2. The version in
//! `remus-check` fan-triangulates each face's *boundary loop*, which equals
//! the face only when the face is planar — on curved geometry it is wrong.
//! This module sums solid angles over `tessellate_solid` output instead, which
//! handles cylinders, cones, spheres, tori, and NURBS correctly.

pub(crate) mod mesh_memo;
mod winding_tree;

use std::f64::consts::PI;

use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

use crate::OperationsError;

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

impl From<remus_check::classify::PointClassification> for PointClassification {
    fn from(c: remus_check::classify::PointClassification) -> Self {
        use remus_check::classify::PointClassification as C;
        match c {
            C::Inside => Self::Inside,
            C::Outside => Self::Outside,
            C::OnBoundary => Self::OnBoundary,
        }
    }
}

/// Winding number above which a point counts as inside.
const INSIDE_THRESHOLD: f64 = 0.5;

/// Winding numbers within `INSIDE_THRESHOLD +/- AMBIGUOUS_BAND` are treated as
/// unreliable by [`classify_point_robust`], which then defers to ray casting.
const AMBIGUOUS_BAND: f64 = 0.1;

/// Classifies a point relative to a solid using analytic ray casting.
///
/// Shoots rays from `point` and counts crossings with the solid's boundary
/// faces, using direct ray-surface intersection for analytic faces (plane,
/// cylinder, cone, sphere, torus) and line-surface intersection for NURBS.
/// Crossings landing inside a face's holes (inner wires) are correctly not
/// counted.
///
/// `deflection` is accepted for API compatibility and ignored: the analytic
/// ray caster needs no tessellation.
/// `tolerance` is the distance threshold for "on boundary" classification.
///
/// This is the one-shot convenience path (bounds, BVH and trims rebuilt per
/// call). For repeated queries against the same solid, use [`classify_points`].
///
/// # Errors
/// Returns an error if the solid or its faces are invalid.
pub fn classify_point(
    topo: &Topology,
    solid: SolidId,
    point: Point3,
    deflection: f64,
    tolerance: f64,
) -> Result<PointClassification, OperationsError> {
    let _ = deflection;
    let options = remus_check::classify::ClassifyOptions {
        tolerance,
        ..Default::default()
    };
    Ok(remus_check::classify::classify_point(topo, solid, point, &options)?.into())
}

/// Classifies many points relative to one solid, preparing once (PERF-Q01).
///
/// Builds a single [`remus_check::classify::PreparedSolid`] — face list,
/// conservative bounds with their BVH, and trim polygons — and amortizes it
/// over every point. Results are identical to calling [`classify_point`] per
/// point: both run the same vote loop over the same faces, bounds and trims.
///
/// `deflection` is accepted for API compatibility and ignored, as in
/// [`classify_point`].
///
/// # Errors
/// Returns an error if the solid or its faces are invalid.
pub fn classify_points(
    topo: &Topology,
    solid: SolidId,
    points: &[Point3],
    deflection: f64,
    tolerance: f64,
) -> Result<Vec<PointClassification>, OperationsError> {
    let _ = deflection;
    let options = remus_check::classify::ClassifyOptions {
        tolerance,
        ..Default::default()
    };
    let prepared = crate::query::prepare_memoized_classifier(topo, solid)?;
    Ok(prepared
        .classify_points(points, &options)?
        .into_iter()
        .map(PointClassification::from)
        .collect())
}

/// Generalized winding number of `point` with respect to `solid`.
///
/// Tessellates the solid at `deflection` and sums the signed solid angle each
/// triangle subtends at `point` (Van Oosterom & Strackee). The total, divided
/// by 4*pi, is ~1.0 for interior points and ~0.0 for exterior points.
///
/// Unlike a ray-parity test this degrades gracefully on imperfect meshes: small
/// gaps and T-junctions perturb the sum slightly rather than flipping it.
///
/// # Performance
///
/// Tessellates the solid on **every call**, which costs roughly 80x an analytic
/// [`classify_point`] query (measured ~0.8ms vs ~10us on a 7-face boolean
/// result). Prefer [`classify_point`] for bulk point queries; reach for winding
/// when the mesh may be imperfect and ray parity cannot be trusted.
///
/// # Errors
/// Returns an error if the solid is invalid or cannot be tessellated.
pub fn winding_number(
    topo: &Topology,
    solid: SolidId,
    point: Point3,
    deflection: f64,
) -> Result<f64, OperationsError> {
    let mesh = crate::tessellate::tessellate_solid_for_analysis(
        topo,
        solid,
        deflection,
        remus_math::chord::DEFAULT_ANGULAR_TOL,
    )?;

    Ok(mesh_winding_number(&mesh, point))
}

fn mesh_winding_number(mesh: &crate::tessellate::TriangleMesh, point: Point3) -> f64 {
    let mut total = 0.0;
    for tri in mesh.indices.chunks_exact(3) {
        let (a, b, c) = (
            mesh.positions[tri[0] as usize],
            mesh.positions[tri[1] as usize],
            mesh.positions[tri[2] as usize],
        );
        total += solid_angle(point, a, b, c);
    }

    total / (4.0 * PI)
}

/// Classifies a point using generalized winding numbers.
///
/// `deflection` controls tessellation quality — finer meshes give sharper
/// winding numbers near thin features.
/// `tolerance` is the distance threshold for "on boundary" classification.
///
/// # Errors
/// Returns an error if the solid is invalid or cannot be tessellated.
pub fn classify_point_winding(
    topo: &Topology,
    solid: SolidId,
    point: Point3,
    deflection: f64,
    tolerance: f64,
) -> Result<PointClassification, OperationsError> {
    if remus_check::classify::is_point_on_boundary(topo, solid, point, tolerance)? {
        return Ok(PointClassification::OnBoundary);
    }
    let w = winding_number(topo, solid, point, deflection)?;
    Ok(if w > INSIDE_THRESHOLD {
        PointClassification::Inside
    } else {
        PointClassification::Outside
    })
}

/// Robust point classification combining winding numbers and ray casting.
///
/// A curved wall and its mesh can lie on opposite sides of the query point.
/// Even a winding number of zero or one can then give the wrong answer for
/// the solid. Use analytic ray casting within twice the mesh deflection and
/// whenever the winding number falls in the ambiguous band around 0.5.
/// Within reach of the ray-origin cutoff use the side of nearby trimmed
/// analytic faces when they agree. For uncertain projections keep the
/// winding decision. Only the caller's tolerance sets the boundary.
///
/// # Errors
/// Returns an error if the solid is invalid or cannot be tessellated.
pub fn classify_point_robust(
    topo: &Topology,
    solid: SolidId,
    point: Point3,
    deflection: f64,
    tolerance: f64,
) -> Result<PointClassification, OperationsError> {
    RobustClassifier::new(topo, solid, deflection, tolerance).classify_with(point, true)
}

/// Allow one chord sag in each direction on a doubly curved patch.
/// This is a proximity heuristic, not an error bound for arbitrary meshes.
const MESH_BAND_FACTOR: f64 = 2.0;

// remus-check discards hits with t <= 1e-12 in ray_surface and boundary.
// Its ray directions have length below two. Only trust proximity to the
// mesh as a reason to override winding outside this reach of the solid.
const RAY_ORIGIN_REACH: f64 = 2.0 * 1e-12;

// A projection outside the face does not put a crossing at the ray
// origin. A cap and its wall can both have valid projections at a rim.
enum RayOrigin {
    Clear,
    Side(PointClassification),
}

// None means a trim, orientation or choice of side was inconclusive.
fn ray_origin(topo: &Topology, solid: SolidId, point: Point3, tolerance: f64) -> Option<RayOrigin> {
    use remus_topology::face::FaceSurface;

    let mut result = RayOrigin::Clear;
    let body = remus_check::classify::BodyShells::of_solid(solid);
    for id in remus_topology::explorer::solid_faces(topo, solid).ok()? {
        let face = topo.face(id).ok()?;
        let surface = face.surface();
        let foot = if let FaceSurface::Plane { normal, d } = surface {
            let p = remus_math::vec::Vec3::new(point.x(), point.y(), point.z());
            let offset = normal.dot(p) - d;
            if offset.abs() > RAY_ORIGIN_REACH {
                continue;
            }
            // The polygon through rim samples can exclude the very strip
            // between a circle and its chord that we need to classify.
            let foot = point - *normal * offset;
            let trim = remus_check::distance::PlanarTrim::build(topo, id, *normal).ok()?;
            match trim.contains(foot) {
                Ok(true) => {}
                Ok(false) => continue,
                Err(_) => {
                    // A trim ray can run through an arc endpoint even on
                    // a distant face. Only discard an undecided face if
                    // its conservative box excludes the entire origin band.
                    let bound = remus_check::distance::face_bounds::face_bound(topo, id).ok()?;
                    if bound.prunable
                        && !bound.aabb.expanded(RAY_ORIGIN_REACH).contains_point(point)
                    {
                        continue;
                    }
                    return None;
                }
            }
            foot
        } else {
            let (u, v) = surface.project_point(point)?;
            let foot = surface.evaluate(u, v)?;
            if (point - foot).length() > RAY_ORIGIN_REACH
                || !remus_check::classify::surface_point_in_face_of(topo, &body, id, foot).ok()?
            {
                continue;
            }
            if matches!(surface, FaceSurface::Nurbs(_)) {
                return None;
            }
            foot
        };
        let signed = (point - foot).dot(crate::query::effective_face_normal(topo, id, foot)?);
        if !signed.is_finite() || signed.abs() < tolerance || signed == 0.0 {
            return None;
        }
        let side = if signed < 0.0 {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        };
        if matches!(result, RayOrigin::Side(previous) if previous != side) {
            return None;
        }
        result = RayOrigin::Side(side);
    }
    Some(result)
}

/// Whether triangle `index` of `mesh` comes within `sqrt(band_squared)` of
/// `point`. A non-finite point is never within.
fn triangle_within(
    mesh: &crate::tessellate::TriangleMesh,
    index: usize,
    point: Point3,
    band_squared: f64,
) -> bool {
    let tri = &mesh.indices[3 * index..3 * index + 3];
    let foot = crate::triangle_intersection::closest_point_on_triangle(
        point,
        mesh.positions[tri[0] as usize],
        mesh.positions[tri[1] as usize],
        mesh.positions[tri[2] as usize],
    );
    (foot - point).length_squared() <= band_squared
}

#[cfg(test)]
thread_local! {
    /// Whole-solid meshes [`RobustClassifier`] built on this thread, so tests
    /// can pin that batch callers tessellate once rather than per point.
    pub(crate) static ROBUST_MESH_BUILDS: std::cell::Cell<usize> =
        const { std::cell::Cell::new(0) };
}

/// Reuses one immutable operand tessellation across a batch of point queries.
/// Internal batch callers keep their original winding and ambiguity thresholds.
pub(crate) struct RobustClassifier<'a> {
    topo: &'a Topology,
    solid: SolidId,
    deflection: f64,
    tolerance: f64,
    mesh: Option<std::sync::Arc<mesh_memo::AnalysisMesh>>,
    /// Lazily built on the first ambiguous point, then reused across every
    /// later point and every ray within each point (PERF-Q01): the winding
    /// fallback used to rebuild bounds, BVH and trims per ray via the
    /// one-shot path.
    prepared: Option<remus_check::classify::PreparedSolid<'a>>,
}

impl<'a> RobustClassifier<'a> {
    pub(crate) const fn new(
        topo: &'a Topology,
        solid: SolidId,
        deflection: f64,
        tolerance: f64,
    ) -> Self {
        Self {
            topo,
            solid,
            deflection,
            tolerance,
            mesh: None,
            prepared: None,
        }
    }

    pub(crate) fn classify(
        &mut self,
        point: Point3,
    ) -> Result<PointClassification, OperationsError> {
        self.classify_with(point, false)
    }

    fn classify_with(
        &mut self,
        point: Point3,
        ray_cast_near_mesh: bool,
    ) -> Result<PointClassification, OperationsError> {
        if remus_check::classify::is_point_on_boundary(
            self.topo,
            self.solid,
            point,
            self.tolerance,
        )? {
            return Ok(PointClassification::OnBoundary);
        }
        let mesh = match &mut self.mesh {
            Some(mesh) => mesh,
            slot @ None => {
                let mesh = mesh_memo::mesh(self.topo, self.solid, self.deflection)?;
                slot.insert(mesh)
            }
        };
        if ray_cast_near_mesh {
            let band = MESH_BAND_FACTOR * self.deflection;
            let near = match &mesh.winding {
                Some(tree) => tree.reaches(&mesh.mesh, point, band),
                None => (0..mesh.mesh.indices.len() / 3)
                    .any(|i| triangle_within(&mesh.mesh, i, point, band * band)),
            };
            if near {
                if self.tolerance >= RAY_ORIGIN_REACH {
                    return self.fallback_ray_cast(point);
                }
                match ray_origin(self.topo, self.solid, point, self.tolerance) {
                    Some(RayOrigin::Clear) => return self.fallback_ray_cast(point),
                    Some(RayOrigin::Side(side)) => return Ok(side),
                    None => {}
                }
            }
        }
        if let Some(verdict) = mesh
            .winding
            .as_ref()
            .and_then(|tree| tree.decisive(&mesh.mesh, point))
        {
            let _interval = crate::performance::span("classification.winding.interval");
            return Ok(verdict);
        }
        let w = crate::performance::timed("classification.winding.full", || {
            mesh_winding_number(&mesh.mesh, point)
        });
        if w > INSIDE_THRESHOLD + AMBIGUOUS_BAND {
            return Ok(PointClassification::Inside);
        }
        if w < INSIDE_THRESHOLD - AMBIGUOUS_BAND {
            return Ok(PointClassification::Outside);
        }
        // Ambiguous winding: fall back to analytic ray casting over the
        // lazily prepared context (see `fallback_ray_cast`).
        self.fallback_ray_cast(point)
    }

    /// Analytic ray-cast fallback for ambiguous winding numbers.
    ///
    /// Prepares once per classifier (face list, bounds/BVH, trims) and reuses
    /// the preparation across every later point and every ray within each
    /// point. If preparation itself fails (invalid solid) the one-shot path
    /// surfaces the original typed error.
    pub(crate) fn fallback_ray_cast(
        &mut self,
        point: Point3,
    ) -> Result<PointClassification, OperationsError> {
        if self.prepared.is_none()
            && let Ok(prepared) =
                remus_check::classify::PreparedSolid::prepare(self.topo, self.solid)
        {
            self.prepared = Some(prepared);
        }
        match &self.prepared {
            Some(prepared) => {
                let options = remus_check::classify::ClassifyOptions {
                    tolerance: self.tolerance,
                    ..Default::default()
                };
                Ok(prepared.classify_point(point, &options)?.into())
            }
            None => classify_point(
                self.topo,
                self.solid,
                point,
                self.deflection,
                self.tolerance,
            ),
        }
    }
}

/// Signed solid angle subtended by triangle `(a, b, c)` at `p`, in steradians.
///
/// Van Oosterom & Strackee (1983):
/// `tan(omega/2) = det(a',b',c') / (|a'||b'||c'| + (a'.b')|c'| + (a'.c')|b'| + (b'.c')|a'|)`
/// where `a' = a - p`.
fn solid_angle(p: Point3, a: Point3, b: Point3, c: Point3) -> f64 {
    let pa = a - p;
    let pb = b - p;
    let pc = c - p;

    let la = pa.length();
    let lb = pb.length();
    let lc = pc.length();

    // The point coincides with a triangle vertex — contributes nothing.
    if la < 1e-15 || lb < 1e-15 || lc < 1e-15 {
        return 0.0;
    }

    let num = pa.x() * (pb.y() * pc.z() - pb.z() * pc.y())
        + pa.y() * (pb.z() * pc.x() - pb.x() * pc.z())
        + pa.z() * (pb.x() * pc.y() - pb.y() * pc.x());

    let den = la
        .mul_add(lb * lc, pa.dot(pb) * lc)
        .mul_add(1.0, pa.dot(pc) * lb + pb.dot(pc) * la);

    2.0 * num.atan2(den)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests {
    use super::*;
    use crate::primitives::{self, make_box, make_cone, make_cylinder, make_sphere, make_torus};
    use remus_math::vec::Vec3;
    use remus_topology::face::FaceSurface;

    #[test]
    fn batch_robust_classification_retains_curved_boundary_and_interior_semantics() {
        let mut topo = Topology::new();
        let cylinder = make_cylinder(&mut topo, 10.0, 20.0).unwrap();
        let mut classifier = RobustClassifier::new(&topo, cylinder, 0.05, 1e-6);
        for (point, expected) in [
            (
                Point3::new(10.0, 0.0, 10.0),
                PointClassification::OnBoundary,
            ),
            (Point3::new(0.0, 0.0, 10.0), PointClassification::Inside),
            (Point3::new(11.0, 0.0, 10.0), PointClassification::Outside),
            (Point3::new(0.0, 0.0, 20.0), PointClassification::OnBoundary),
            (Point3::new(0.0, -9.0, 19.0), PointClassification::Inside),
        ] {
            assert_eq!(classifier.classify(point).unwrap(), expected);
            assert_eq!(
                classify_point_robust(&topo, cylinder, point, 0.05, 1e-6).unwrap(),
                expected
            );
        }
    }

    /// #2446: a point just inside a cylinder's wall but outside the mesh
    /// chord under it has a decisive winding number of 0 on the mesh. The
    /// public robust classifier reads it, and every point within the mesh
    /// band, by the exact ray cast; points past the band keep the winding
    /// verdict without preparing the ray cast; the classifiers booleans and
    /// blends hold are unchanged.
    #[test]
    fn robust_reads_points_beside_the_mesh_exactly() {
        let (radius, deflection, tolerance) = (12.0, 0.1, 1e-6);
        let mut topo = Topology::new();
        let cylinder = make_cylinder(&mut topo, radius, 40.0).unwrap();
        let mesh = crate::tessellate::tessellate_solid_for_analysis(
            &topo,
            cylinder,
            deflection,
            remus_math::chord::DEFAULT_ANGULAR_TOL,
        )
        .unwrap();
        // The widest angular gap between the wall's vertex columns.
        let mut angles: Vec<f64> = mesh
            .positions
            .iter()
            .filter(|q| (q.x().hypot(q.y()) - radius).abs() < 1e-9)
            .map(|q| q.y().atan2(q.x()))
            .collect();
        angles.sort_by(f64::total_cmp);
        angles.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
        let (gap, middle) = angles
            .windows(2)
            .map(|w| (w[1] - w[0], f64::midpoint(w[0], w[1])))
            .max_by(|a, b| a.0.total_cmp(&b.0))
            .unwrap();
        let sagitta = radius * (1.0 - (gap / 2.0).cos());
        assert!(sagitta > 100.0 * tolerance && sagitta < deflection);
        let at = |r: f64, z: f64| Point3::new(r * middle.cos(), r * middle.sin(), z);

        let beside = at(radius - sagitta / 2.0, 20.0);
        let exact = classify_point(&topo, cylinder, beside, deflection, tolerance).unwrap();
        assert_eq!(exact, PointClassification::Inside);
        assert_eq!(
            RobustClassifier::new(&topo, cylinder, deflection, tolerance)
                .classify(beside)
                .unwrap(),
            PointClassification::Outside,
            "the mesh winding reads the point outside: the premise"
        );
        assert_eq!(
            classify_point_robust(&topo, cylinder, beside, deflection, tolerance).unwrap(),
            exact
        );

        // Across the wall and the band: the exact answer everywhere.
        for (r, z, expected) in [
            (radius - 3.0 * sagitta, 20.0, PointClassification::Inside),
            (radius - sagitta, 20.0, PointClassification::Inside),
            (radius - 10.0 * tolerance, 20.0, PointClassification::Inside),
            (radius, 20.0, PointClassification::OnBoundary),
            (
                radius - 0.5 * tolerance,
                20.0,
                PointClassification::OnBoundary,
            ),
            (
                radius + 10.0 * tolerance,
                20.0,
                PointClassification::Outside,
            ),
            (radius + sagitta / 2.0, 20.0, PointClassification::Outside),
            (radius + 3.0 * sagitta, 20.0, PointClassification::Outside),
            (
                radius - sagitta / 2.0,
                40.0 - sagitta / 2.0,
                PointClassification::Inside,
            ),
            (
                radius - sagitta / 2.0,
                40.0 + sagitta / 2.0,
                PointClassification::Outside,
            ),
        ] {
            let point = at(r, z);
            assert_eq!(
                classify_point_robust(&topo, cylinder, point, deflection, tolerance).unwrap(),
                expected,
                "r {r} z {z}"
            );
            assert_eq!(
                classify_point(&topo, cylinder, point, deflection, tolerance).unwrap(),
                expected,
                "exact, r {r} z {z}"
            );
        }

        // Past the band the winding verdict stands and no ray cast is
        // prepared; inside it the ray cast answers.
        let mut classifier = RobustClassifier::new(&topo, cylinder, deflection, tolerance);
        for point in [
            at(radius - 2.5 * deflection - sagitta, 20.0),
            at(radius + 2.5 * deflection, 20.0),
            Point3::new(0.0, 0.0, 20.0),
        ] {
            let verdict = classifier.classify_with(point, true).unwrap();
            assert_eq!(verdict, classifier.classify(point).unwrap());
        }
        assert!(classifier.prepared.is_none(), "no ray cast past the band");
        assert_eq!(
            classifier.classify_with(beside, true).unwrap(),
            PointClassification::Inside
        );
        assert!(classifier.prepared.is_some());
    }

    /// The ambiguous-winding fallback answers through one lazily prepared
    /// context: preparation happens on the first fallback and is then reused,
    /// with verdicts identical to the one-shot path.
    #[test]
    fn fallback_ray_cast_prepares_once_and_matches_one_shot() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();
        let mut classifier = RobustClassifier::new(&topo, solid, 0.1, 1e-6);
        assert!(classifier.prepared.is_none());

        for point in [
            Point3::new(1.0, 1.0, 1.0),
            Point3::new(5.0, 5.0, 5.0),
            Point3::new(1.0, 1.0, 2.0),
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.999_999, 1.0, 1.0),
        ] {
            assert_eq!(
                classifier.fallback_ray_cast(point).unwrap(),
                classify_point(&topo, solid, point, 0.1, 1e-6).unwrap(),
                "probe {point:?}"
            );
        }
        let prepared = classifier.prepared.as_ref().unwrap();
        assert_eq!(prepared.face_count(), 6);
        assert_eq!(prepared.bounded_face_count(), 6);
        assert_eq!(prepared.cached_trim_count(), 6);
    }

    #[test]
    fn batch_classify_points_matches_scalar_calls() {
        let mut topo = Topology::new();
        let solid = make_cylinder(&mut topo, 2.0, 5.0).unwrap();
        let points = [
            Point3::new(0.0, 0.0, 2.5),
            Point3::new(10.0, 0.0, 2.5),
            Point3::new(2.0, 0.0, 2.5),
            Point3::new(0.0, 0.0, 0.0),
        ];
        let batch = classify_points(&topo, solid, &points, 0.1, 1e-6).unwrap();
        for (index, point) in points.iter().enumerate() {
            assert_eq!(
                batch[index],
                classify_point(&topo, solid, *point, 0.1, 1e-6).unwrap(),
                "probe {point:?}"
            );
        }
    }

    /// Complexity guard for PERF-Q01, executed by the CI `Complexity guards`
    /// step (`nextest -p remus-operations --features perf-counters -E
    /// 'test(scaling_)'`, which is the only configured run enabling the
    /// counters): preparation happens once per solid, not once per ray.
    /// A reintroduced per-ray rebuild turns the constant counts linear and
    /// trips the bounds with no timing flakiness.
    #[cfg(feature = "perf-counters")]
    #[test]
    fn scaling_prepared_classification_reuses_preparation() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();
        // Deterministic sweep over the box neighborhood; large enough that
        // per-ray rebuilds separate clearly from the one-per-face preparation.
        let points: Vec<Point3> = (0..64)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let t = i as f64 / 64.0;
                Point3::new(
                    4.0f64.mul_add(t, -1.0),
                    4.0f64.mul_add((7.0 * t).fract(), -1.0),
                    4.0f64.mul_add((13.0 * t).fract(), -1.0),
                )
            })
            .collect();

        remus_check::perf::reset();
        let oneshot: Vec<_> = points
            .iter()
            .map(|&point| classify_point(&topo, solid, point, 0.1, 1e-6).unwrap())
            .collect();
        let oneshot_counts = remus_check::perf::snapshot();

        remus_check::perf::reset();
        let prepared = classify_points(&topo, solid, &points, 0.1, 1e-6).unwrap();
        let prepared_counts = remus_check::perf::snapshot();

        assert_eq!(prepared, oneshot);

        let queried = oneshot
            .iter()
            .filter(|result| **result != PointClassification::OnBoundary)
            .count() as u64;
        assert_eq!(prepared_counts.bvh_builds, 1);
        assert!(
            oneshot_counts.bvh_builds >= 2 * queried,
            "one-shot built {} BVHs for {queried} queried points",
            oneshot_counts.bvh_builds
        );
        assert_eq!(prepared_counts.face_aabb_evals, 6);
        assert_eq!(prepared_counts.trim_builds, 6);
        assert!(
            oneshot_counts.trim_builds > prepared_counts.trim_builds,
            "one-shot built {} trims",
            oneshot_counts.trim_builds
        );
    }

    #[test]
    fn point_inside_box() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();

        let result = classify_point(&topo, solid, Point3::new(1.0, 1.0, 1.0), 0.1, 1e-6).unwrap();
        assert_eq!(result, PointClassification::Inside);
    }

    #[test]
    fn point_outside_box() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();

        let result = classify_point(&topo, solid, Point3::new(5.0, 5.0, 5.0), 0.1, 1e-6).unwrap();
        assert_eq!(result, PointClassification::Outside);
    }

    #[test]
    fn point_on_boundary_box() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();

        let result = classify_point(&topo, solid, Point3::new(1.0, 1.0, 2.0), 0.1, 1e-3).unwrap();
        assert_eq!(result, PointClassification::OnBoundary);
    }

    #[test]
    fn hollow_box_classifiers_treat_cavity_as_outside() {
        let mut topo = Topology::new();
        let outer = make_box(&mut topo, 3.0, 3.0, 3.0).unwrap();
        let inner = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        crate::transform::transform_solid(
            &mut topo,
            inner,
            &remus_math::mat::Mat4::translation(1.0, 1.0, 1.0),
        )
        .unwrap();
        let hollow =
            crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, outer, inner)
                .unwrap();
        assert_eq!(topo.solid(hollow).unwrap().inner_shells().len(), 1);

        let cavity = Point3::new(1.5, 1.5, 1.5);
        let material = Point3::new(0.5, 0.5, 0.5);
        for classify in [
            classify_point,
            classify_point_winding,
            classify_point_robust,
        ] {
            assert_eq!(
                classify(&topo, hollow, cavity, 0.01, 1e-7).unwrap(),
                PointClassification::Outside
            );
            assert_eq!(
                classify(&topo, hollow, material, 0.01, 1e-7).unwrap(),
                PointClassification::Inside
            );
        }
    }

    #[test]
    fn point_outside_negative_direction() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();

        let result =
            classify_point(&topo, solid, Point3::new(-5.0, -5.0, -5.0), 0.1, 1e-6).unwrap();
        assert_eq!(result, PointClassification::Outside);
    }

    #[test]
    fn point_near_corner() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();

        let result = classify_point(&topo, solid, Point3::new(0.9, 0.9, 0.9), 0.1, 1e-6).unwrap();
        assert_eq!(result, PointClassification::Inside);
    }

    #[test]
    fn point_inside_cylinder() {
        let mut topo = Topology::new();
        let solid = make_cylinder(&mut topo, 2.0, 5.0).unwrap();

        let result = classify_point(&topo, solid, Point3::new(0.0, 0.0, 2.5), 0.1, 1e-6).unwrap();
        assert_eq!(result, PointClassification::Inside);
    }

    #[test]
    fn point_outside_cylinder() {
        let mut topo = Topology::new();
        let solid = make_cylinder(&mut topo, 2.0, 5.0).unwrap();

        let result = classify_point(&topo, solid, Point3::new(10.0, 0.0, 2.5), 0.1, 1e-6).unwrap();
        assert_eq!(result, PointClassification::Outside);
    }

    #[test]
    fn point_inside_sphere() {
        let mut topo = Topology::new();
        let solid = make_sphere(&mut topo, 3.0, 32).unwrap();

        let result = classify_point(&topo, solid, Point3::new(0.0, 0.0, 0.0), 0.1, 1e-6).unwrap();
        assert_eq!(result, PointClassification::Inside);
    }

    #[test]
    fn point_outside_sphere() {
        let mut topo = Topology::new();
        let solid = make_sphere(&mut topo, 3.0, 32).unwrap();

        let result = classify_point(&topo, solid, Point3::new(5.0, 0.0, 0.0), 0.1, 1e-6).unwrap();
        assert_eq!(result, PointClassification::Outside);
    }

    #[test]
    fn point_inside_cone() {
        let mut topo = Topology::new();
        let solid = make_cone(&mut topo, 2.0, 1.0, 5.0).unwrap();

        // Point on the axis, inside the cone
        let result = classify_point(&topo, solid, Point3::new(0.0, 0.0, 2.5), 0.1, 1e-6).unwrap();
        assert_eq!(result, PointClassification::Inside);
    }

    #[test]
    fn point_outside_cone() {
        let mut topo = Topology::new();
        let solid = make_cone(&mut topo, 2.0, 1.0, 5.0).unwrap();

        let result = classify_point(&topo, solid, Point3::new(10.0, 0.0, 2.5), 0.1, 1e-6).unwrap();
        assert_eq!(result, PointClassification::Outside);
    }

    /// A large rim round keeps the outer quarter of a spindle torus.
    /// At height 3/5 of the way up the round, the generating circle
    /// extends 4/5 of its radius to either side of the centre. Revolving
    /// the negative endpoint gives a second intersection *inside* the solid.
    #[test]
    fn cylinder_rim_owns_only_the_outer_quarter_of_the_tube() {
        use PointClassification::{Inside, OnBoundary, Outside};
        use remus_topology::explorer::solid_edges;

        let (radius, height) = (8.0, 20.0);
        for (round, shift) in [
            (2.0, 0.0),
            (4.0, 0.0),
            (6.0, 0.0),
            (radius - 0.001, 0.0),
            (radius - 0.000_001, 0.0),
            // The cap rim's height relative to the tube centre rounds
            // down far enough to change the implicit sheet sign.
            (radius - 0.000_002, 100_000.0),
        ] {
            let mut topo = Topology::new();
            let cylinder = make_cylinder(&mut topo, radius, height).unwrap();
            let rim = solid_edges(&topo, cylinder)
                .unwrap()
                .into_iter()
                .find(|&id| {
                    let e = topo.edge(id).unwrap();
                    e.start() == e.end() && topo.vertex(e.start()).unwrap().point().z() > 0.0
                })
                .unwrap();
            let solid = crate::blend_ops::fillet_cascade(&mut topo, cylinder, &[rim], round)
                .unwrap()
                .solid;

            if shift != 0.0 {
                let move_up = remus_math::mat::Mat4::translation(0.0, 0.0, shift);
                crate::transform::transform_solid(&mut topo, solid, &move_up).unwrap();
            }
            let height = height + shift;
            let ring = radius - round;
            let z = height - round + 0.6 * round;
            let outer = ring + 0.8 * round;
            let mut probes = vec![
                (Point3::new(0.0, 0.0, z), Inside),
                (Point3::new(0.0, outer, z), OnBoundary),
                (Point3::new(0.0, outer - 5e-7, z), Inside),
                (Point3::new(0.0, outer + 5e-7, z), Outside),
                (Point3::new(0.0, 0.0, height), OnBoundary),
                (Point3::new(0.0, 0.0, shift + 1.0), Inside),
            ];
            // Just inside the tube, beside the remaining flat cap. This
            // point is within tolerance of the outer sheet even when the
            // two sheets are closer together than that tolerance.
            let rise = (round * round - 1e-8).sqrt();
            probes.push((
                Point3::new(ring + 1e-4, 0.0, height - round + rise - 5e-8),
                OnBoundary,
            ));
            if ring < 0.8 * round {
                probes.push((Point3::new(0.8 * round - ring, 0.0, z), Inside));
            }
            let points: Vec<_> = probes.iter().map(|&(p, _)| p).collect();
            let batch = classify_points(&topo, solid, &points, 0.01, 1e-7).unwrap();
            for ((point, expected), got) in probes.into_iter().zip(batch) {
                assert_eq!(got, expected, "round {round}, point {point:?}");
                assert_eq!(
                    classify_point(&topo, solid, point, 0.01, 1e-7).unwrap(),
                    expected,
                    "round {round}, point {point:?}"
                );
            }
        }
    }

    #[test]
    fn point_inside_torus() {
        let mut topo = Topology::new();
        // major=3, minor=1 → tube center at distance 3 from origin
        let solid = make_torus(&mut topo, 3.0, 1.0, 32).unwrap();

        // Point inside the tube (on the x-axis at distance 3 from origin)
        let result = classify_point(&topo, solid, Point3::new(3.0, 0.0, 0.0), 0.1, 1e-6).unwrap();
        assert_eq!(result, PointClassification::Inside);
    }

    #[test]
    fn point_outside_torus() {
        let mut topo = Topology::new();
        let solid = make_torus(&mut topo, 3.0, 1.0, 32).unwrap();

        // Point at origin — in the hole of the torus
        let result = classify_point(&topo, solid, Point3::new(0.0, 0.0, 0.0), 0.1, 1e-6).unwrap();
        assert_eq!(result, PointClassification::Outside);
    }

    #[test]
    fn point_outside_torus_far() {
        let mut topo = Topology::new();
        let solid = make_torus(&mut topo, 3.0, 1.0, 32).unwrap();

        // Point far from torus
        let result = classify_point(&topo, solid, Point3::new(10.0, 0.0, 0.0), 0.1, 1e-6).unwrap();
        assert_eq!(result, PointClassification::Outside);
    }

    /// Build the partial-turn revolve of a circle profile: one trimmed torus
    /// band (wire = 2 closed rims + doubled seam) plus 2 planar disc caps.
    fn make_partial_torus(
        topo: &mut Topology,
        big_r: f64,
        rho: f64,
        angle: f64,
    ) -> remus_topology::solid::SolidId {
        use remus_math::curves::Circle3D;
        use remus_topology::edge::{Edge, EdgeCurve};
        use remus_topology::face::Face;
        use remus_topology::vertex::Vertex;
        use remus_topology::wire::{OrientedEdge, Wire};

        let circ =
            Circle3D::new(Point3::new(big_r, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0), rho).unwrap();
        let p0 = circ.evaluate(0.0);
        let v0 = topo.add_vertex(Vertex::new(p0, 1e-7));
        let eid = topo.add_edge(Edge::new(v0, v0, EdgeCurve::Circle(circ)));
        let wire = Wire::new(vec![OrientedEdge::new(eid, true)], true).unwrap();
        let wid = topo.add_wire(wire);
        let face = topo.add_face(Face::new(
            wid,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 1.0, 0.0),
                d: 0.0,
            },
        ));
        crate::revolve::revolve(
            topo,
            face,
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            angle,
        )
        .unwrap()
    }

    /// Regression: the trimmed-torus band of a partial-turn revolve. Two
    /// stacked defects made every interior point read Outside: the local
    /// Ferrari ray-torus quartic missed real roots and emitted off-surface
    /// spurious ones, and the UV boundary sampled closed rim circles from the
    /// curve's parameter origin, so the two rims entered the periodic unwrap
    /// at incoherent phases and the UV polygon rejected real band hits.
    #[test]
    fn partial_turn_torus_band_classification() {
        let (big_r, rho, angle) = (6.0_f64, 2.0_f64, 2.0 * PI / 3.0);
        let mut topo = Topology::new();
        let solid = make_partial_torus(&mut topo, big_r, rho, angle);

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
            let result = classify_point(&topo, solid, p, 0.05, 1e-6).unwrap();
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
            let result = classify_point(&topo, solid, p, 0.05, 1e-6).unwrap();
            assert_eq!(result, PointClassification::Outside, "probe {p:?}");
        }
    }

    /// A full-turn revolve (single closed torus face, seam edges only) must
    /// keep classifying correctly alongside the partial-band fix.
    #[test]
    fn full_turn_torus_classification() {
        let (big_r, rho) = (6.0_f64, 2.0_f64);
        let mut topo = Topology::new();
        let solid = make_partial_torus(&mut topo, big_r, rho, 2.0 * PI);

        for theta in [0.0_f64, 1.0, 2.5, 4.0, 5.5] {
            let p = Point3::new(big_r * theta.cos(), big_r * theta.sin(), 0.0);
            let result = classify_point(&topo, solid, p, 0.05, 1e-6).unwrap();
            assert_eq!(result, PointClassification::Inside, "tube center {theta}");
        }
        for p in [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(big_r, 0.0, 2.5),
            Point3::new(2.0 * big_r, 0.0, 0.0),
        ] {
            let result = classify_point(&topo, solid, p, 0.05, 1e-6).unwrap();
            assert_eq!(result, PointClassification::Outside, "probe {p:?}");
        }
    }

    #[test]
    fn winding_point_inside_box() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();

        let result =
            classify_point_winding(&topo, solid, Point3::new(1.0, 1.0, 1.0), 0.1, 1e-6).unwrap();
        assert_eq!(result, PointClassification::Inside);
    }

    #[test]
    fn winding_point_outside_box() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();

        let result =
            classify_point_winding(&topo, solid, Point3::new(5.0, 5.0, 5.0), 0.1, 1e-6).unwrap();
        assert_eq!(result, PointClassification::Outside);
    }

    #[test]
    fn robust_point_inside_box() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();

        let result =
            classify_point_robust(&topo, solid, Point3::new(1.0, 1.0, 1.0), 0.1, 1e-6).unwrap();
        assert_eq!(result, PointClassification::Inside);
    }

    #[test]
    fn robust_point_outside_box() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();

        let result =
            classify_point_robust(&topo, solid, Point3::new(5.0, 5.0, 5.0), 0.1, 1e-6).unwrap();
        assert_eq!(result, PointClassification::Outside);
    }

    #[test]
    fn winding_handles_curved_faces() {
        let mut topo = Topology::new();
        let cyl = primitives::make_cylinder(&mut topo, 10.0, 20.0).unwrap();

        for p in [
            Point3::new(0.0, 0.0, 10.0),
            Point3::new(9.0, 0.0, 1.0),
            Point3::new(0.0, -9.0, 19.0),
            Point3::new(5.0, 5.0, 10.0),
        ] {
            let w = winding_number(&topo, cyl, p, 0.05).unwrap();
            assert!(w > 0.9, "interior point {p:?} has winding {w}");
            assert_eq!(
                classify_point_winding(&topo, cyl, p, 0.05, 1e-6).unwrap(),
                PointClassification::Inside,
                "probe {p:?}"
            );
        }

        for p in [
            Point3::new(0.0, 0.0, -1.0),
            Point3::new(11.0, 0.0, 10.0),
            Point3::new(0.0, 0.0, 21.0),
            Point3::new(20.0, 20.0, 10.0),
        ] {
            let w = winding_number(&topo, cyl, p, 0.05).unwrap();
            assert!(w < 0.1, "exterior point {p:?} has winding {w}");
            assert_eq!(
                classify_point_winding(&topo, cyl, p, 0.05, 1e-6).unwrap(),
                PointClassification::Outside,
                "probe {p:?}"
            );
        }
    }

    #[test]
    fn winding_handles_sphere() {
        let mut topo = Topology::new();
        let sph = primitives::make_sphere(&mut topo, 8.0, 32).unwrap();

        let w_in = winding_number(&topo, sph, Point3::new(0.0, 0.0, 0.0), 0.05).unwrap();
        assert!(w_in > 0.9, "sphere centre winding {w_in}");
        let w_out = winding_number(&topo, sph, Point3::new(20.0, 0.0, 0.0), 0.05).unwrap();
        assert!(w_out < 0.1, "point outside sphere winding {w_out}");
    }

    #[test]
    fn on_boundary_detected() {
        let mut topo = Topology::new();
        let cyl = primitives::make_cylinder(&mut topo, 10.0, 20.0).unwrap();
        // Dead centre of the z=0 cap.
        let p = Point3::new(0.0, 0.0, 0.0);
        assert_eq!(
            classify_point_winding(&topo, cyl, p, 0.05, 1e-6).unwrap(),
            PointClassification::OnBoundary
        );
        assert_eq!(
            classify_point_robust(&topo, cyl, p, 0.05, 1e-6).unwrap(),
            PointClassification::OnBoundary
        );
    }
}
