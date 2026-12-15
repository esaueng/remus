//! Shared visibility queries for projected edges and silhouettes.

use remus_check::classify::{
    ClassifyOptions, PointClassification, PreparedFaceTrim, PreparedSolid,
};
use remus_math::aabb::Aabb3;
use remus_math::bvh::Bvh;
use remus_math::compact_sort::CompactSort;
use remus_math::intersect::ContactKind;
use remus_math::ray::ray_cylinder;
use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

use crate::OperationsError;

const TOLERANCE: f64 = 1e-7;
/// Up to 16 times the initial step for tangential boundary probes.
const PROBE_RETRIES: usize = 4;

struct CylinderFace<'a> {
    surface: &'a CylindricalSurface,
    trim: PreparedFaceTrim<'a>,
    reversed: bool,
    window: Option<ProjectedCylinder>,
}

pub(super) struct Occlusion<'a> {
    solid: PreparedSolid<'a>,
    options: ClassifyOptions,
    toward_camera: Vec3,
    step: f64,
    cylinders: Vec<CylinderFace<'a>>,
    cylinder_bvh: Bvh,
    candidates: Vec<usize>,
}

impl<'a> Occlusion<'a> {
    pub(super) fn new(
        topo: &'a Topology,
        solid: SolidId,
        view_direction: Vec3,
    ) -> Result<Self, OperationsError> {
        let bbox = crate::measure::solid_bounding_box(topo, solid)?;
        let diag = (bbox.max - bbox.min).length();
        let step = (diag * 1e-4).clamp(1e-6, 1e-2);
        let mut cylinders = Vec::new();
        let mut bounds = Vec::new();
        for face_id in remus_topology::explorer::solid_faces(topo, solid)? {
            let face = topo.face(face_id)?;
            if let FaceSurface::Cylinder(surface) = face.surface() {
                let bounds_for_face = remus_check::util::face_aabb(topo, face_id)?;
                bounds.push((cylinders.len(), bounds_for_face.expanded(TOLERANCE)));
                cylinders.push(CylinderFace {
                    surface,
                    trim: PreparedFaceTrim::new(topo, face_id)?,
                    reversed: face.is_reversed(),
                    window: ProjectedCylinder::new(surface, bounds_for_face, view_direction),
                });
            }
        }
        Ok(Self {
            solid: PreparedSolid::prepare(topo, solid)?,
            options: ClassifyOptions {
                tolerance: TOLERANCE,
                ..ClassifyOptions::default()
            },
            toward_camera: -view_direction,
            step,
            cylinders,
            cylinder_bvh: Bvh::build(&bounds),
            candidates: Vec::new(),
        })
    }

    /// Add samples only in the shadow windows of cylindrical faces. The
    /// strip between a cylinder's two projected rulings provides breakpoints
    /// even when a narrow boss overlaps a long straight edge off its middle.
    pub(super) fn line_points(
        &self,
        start: Point3,
        end: Point3,
        deflection: f64,
        extra: usize,
    ) -> Vec<Point3> {
        let span = end - start;
        let projected_length = span.cross(self.toward_camera).length();
        let mut params = Vec::new();
        if projected_length > TOLERANCE {
            for window in self
                .cylinders
                .iter()
                .filter_map(|face| face.window.as_ref())
            {
                if extra - params.len() < 2 {
                    break;
                }
                if let Some((lo, hi)) = window.clip(start, span) {
                    // Leave room for more cylinders on the same line.
                    // The strip ends always get samples when the budget allows.
                    let segments = (((hi - lo) * projected_length / deflection).ceil() as usize)
                        .clamp(1, 64)
                        .min(extra - params.len() - 1);
                    #[allow(clippy::cast_precision_loss)]
                    params.extend(
                        (0..=segments)
                            .map(|i| {
                                if i == segments {
                                    hi
                                } else {
                                    (hi - lo).mul_add(i as f64 / segments as f64, lo)
                                }
                            })
                            .filter(|t| *t > 0.0 && *t < 1.0),
                    );
                }
            }
        }
        params.compact_sort_unstable_by(f64::total_cmp);
        params.dedup();
        std::iter::once(start)
            .chain(params.into_iter().map(|t| start + span * t))
            .chain(std::iter::once(end))
            .collect()
    }

    /// A short step detects material adjacent to the sample, including a
    /// tangent step into a concave wall. An outside sample can still be
    /// behind a cylindrical wall further along the same view ray.
    pub(super) fn is_hidden(&mut self, point: Point3) -> Result<bool, OperationsError> {
        if self.probe_inside(point, self.toward_camera, self.step)? {
            return Ok(true);
        }
        self.cylinder_bvh
            .query_ray_into(point, self.toward_camera, &mut self.candidates);
        for &index in &self.candidates {
            let face = &self.cylinders[index];
            let hits = ray_cylinder(point, self.toward_camera, face.surface);
            for hit in hits.iter() {
                if hit.kind != ContactKind::Transversal || hit.t <= TOLERANCE {
                    continue;
                }
                let on_wall = point + self.toward_camera * hit.t;
                if !face.trim.contains(on_wall)? {
                    continue;
                }
                let (u, v) = face.surface.project_point(on_wall);
                let incidence = face.surface.normal(u, v).dot(self.toward_camera);
                let toward_outside = (incidence > 0.0) ^ face.reversed;
                let inward = if toward_outside {
                    -self.toward_camera
                } else {
                    self.toward_camera
                };
                // Verify there is material on the view ray. A hit exactly on
                // the trim can run along a cap or another boundary, and a
                // hit on the carrier alone never establishes occlusion.
                // Start close enough to detect thin material, with the
                // initial normal clearance tied to the classifier's tolerance.
                let step = (2.0 * TOLERANCE / incidence.abs())
                    .min(self.step / 16.0)
                    .min(hit.t / 32.0);
                if self.probe_inside(on_wall, inward, step)? {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    fn probe_inside(
        &self,
        origin: Point3,
        direction: Vec3,
        mut step: f64,
    ) -> Result<bool, OperationsError> {
        for _ in 0..=PROBE_RETRIES {
            match self
                .solid
                .classify_point(origin + direction * step, &self.options)?
            {
                PointClassification::Inside => return Ok(true),
                PointClassification::Outside => return Ok(false),
                PointClassification::OnBoundary => step *= 2.0,
            }
        }
        Ok(false)
    }
}

/// A conservative rectangle around a trimmed wall in view coordinates.
/// Its transverse sides lie exactly on the carrier's silhouette rulings.
struct ProjectedCylinder {
    origin: Point3,
    across: Vec3,
    along: Vec3,
    radius: f64,
    half_height: f64,
    axial_offset: f64,
}

impl ProjectedCylinder {
    fn new(surface: &CylindricalSurface, bounds: Aabb3, view: Vec3) -> Option<Self> {
        let across = surface.axis().cross(view).normalize().ok()?;
        let along = view.cross(across);
        let half = (bounds.max - bounds.min) * 0.5;
        let center = bounds.min + half;
        Some(Self {
            origin: surface.origin(),
            across,
            along,
            radius: surface.radius(),
            half_height: half.dot(Vec3::new(along.x().abs(), along.y().abs(), along.z().abs()))
                + TOLERANCE,
            axial_offset: (center - surface.origin()).dot(along),
        })
    }

    fn clip(&self, start: Point3, span: Vec3) -> Option<(f64, f64)> {
        let local = start - self.origin;
        let mut lo: f64 = 0.0;
        let mut hi: f64 = 1.0;
        for (origin, delta, half_width) in [
            (local.dot(self.across), span.dot(self.across), self.radius),
            (
                local.dot(self.along) - self.axial_offset,
                span.dot(self.along),
                self.half_height,
            ),
        ] {
            if delta == 0.0 {
                if origin.abs() > half_width {
                    return None;
                }
                continue;
            }
            let a = (-half_width - origin) / delta;
            let b = (half_width - origin) / delta;
            lo = lo.max(a.min(b));
            hi = hi.min(a.max(b));
        }
        (lo < hi).then_some((lo, hi))
    }
}
