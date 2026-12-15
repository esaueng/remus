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
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use crate::OperationsError;

const TOLERANCE: f64 = 1e-7;
/// The cylinder–cylinder section fitter's carrier residual bound. Use it
/// only to identify a fitted edge's hit on its own carrier.
const CYLINDER_SECTION_FIT_TOLERANCE: f64 = 1e-6;
/// Up to 16 times the initial step for tangential boundary probes.
const PROBE_RETRIES: usize = 4;

struct CylinderFace<'a> {
    id: FaceId,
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
                    id: face_id,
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

    pub(super) fn line_visibility(
        &mut self,
        start: Point3,
        end: Point3,
        deflection: f64,
        extra: usize,
    ) -> Result<(Vec<Point3>, Vec<bool>), OperationsError> {
        let span = end - start;
        let projected_length = span.cross(self.toward_camera).length();
        let mut params = self.line_parameters(start, span, projected_length, deflection, extra);
        // An inserted vertex creates one extra midpoint query. The remaining
        // per-line allowance pays for bisection queries at transitions.
        let remaining = extra - (params.len() - 2);
        let hidden = classify_line(&mut params, deflection / projected_length, remaining, |t| {
            self.is_hidden(start + span * t)
        })?;
        let mut points: Vec<_> = params.into_iter().map(|t| start + span * t).collect();
        // Preserve the original endpoint coordinates exactly.
        points[0] = start;
        let last = points.len() - 1;
        points[last] = end;
        Ok((points, hidden))
    }

    /// Add samples only in the shadow windows of cylindrical faces. The
    /// strip between a cylinder's two projected rulings provides breakpoints
    /// even when a narrow boss overlaps a long straight edge off its middle.
    fn line_parameters(
        &self,
        start: Point3,
        span: Vec3,
        projected_length: f64,
        deflection: f64,
        extra: usize,
    ) -> Vec<f64> {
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
        params.insert(0, 0.0);
        params.push(1.0);
        params
    }

    /// A short step detects material adjacent to the sample, including a
    /// tangent step into a concave wall. An outside sample can still be
    /// behind a cylindrical wall further along the same view ray.
    pub(super) fn is_hidden(&mut self, point: Point3) -> Result<bool, OperationsError> {
        self.is_hidden_from_fitted_edge(point, &[])
    }

    pub(super) fn is_hidden_from_fitted_edge(
        &mut self,
        point: Point3,
        source_faces: &[FaceId],
    ) -> Result<bool, OperationsError> {
        if self.probe_inside(point, self.toward_camera, self.step)? {
            return Ok(true);
        }
        self.cylinder_bvh
            .query_ray_into(point, self.toward_camera, &mut self.candidates);
        for &index in &self.candidates {
            let face = &self.cylinders[index];
            let hits = ray_cylinder(point, self.toward_camera, face.surface);
            let self_hit = if source_faces.contains(&face.id) {
                let radial = (point - face.surface.origin()).cross(face.surface.axis());
                if (radial.length() - face.surface.radius()).abs() <= CYLINDER_SECTION_FIT_TOLERANCE
                {
                    hits.iter().min_by(|a, b| a.t.abs().total_cmp(&b.t.abs()))
                } else {
                    None
                }
            } else {
                None
            };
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
                // A fitted edge can sit just inside its own wall. The short
                // probe already checked for adjacent material. Ignore the
                // exit from the fit residual at the source, but keep any
                // distinct crossing of this or another face.
                if toward_outside && self_hit.is_some_and(|source| std::ptr::eq(source, hit)) {
                    continue;
                }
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

/// Locate each observed visibility change between adjacent classified
/// midpoints. When the query allowance runs out, keep the best available
/// location. A transition receiving no refinement keeps its original vertex.
fn classify_line(
    params: &mut [f64],
    tolerance: f64,
    mut remaining: usize,
    mut is_hidden: impl FnMut(f64) -> Result<bool, OperationsError>,
) -> Result<Vec<bool>, OperationsError> {
    let samples: Vec<_> = params
        .windows(2)
        .map(|pair| pair[0].midpoint(pair[1]))
        .collect();
    let hidden = samples
        .iter()
        .copied()
        .map(&mut is_hidden)
        .collect::<Result<Vec<_>, _>>()?;
    let mut transitions = hidden.windows(2).filter(|pair| pair[0] != pair[1]).count();
    for (i, pair) in hidden.windows(2).enumerate() {
        if remaining == 0 {
            break;
        }
        if pair[0] == pair[1] {
            continue;
        }
        let allowance = remaining.div_ceil(transitions);
        transitions -= 1;
        let (mut lo, mut hi) = (samples[i], samples[i + 1]);
        for _ in 0..allowance {
            let mid = lo.midpoint(hi);
            if hi - lo <= tolerance || mid <= lo || mid >= hi {
                break;
            }
            if is_hidden(mid)? == pair[0] {
                lo = mid;
            } else {
                hi = mid;
            }
            remaining -= 1;
        }
        // A cylinder's projected ruling can already be the exact split.
        // Keep the original cut when the refined bracket still contains it.
        if params[i + 1] < lo || params[i + 1] > hi {
            params[i + 1] = lo.midpoint(hi);
        }
    }
    Ok(hidden)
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

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    #[test]
    fn line_refinement_counts_queries_against_its_allowance() {
        let original = [0.0, 0.25, 0.75, 1.0];
        let tolerance = 1e-4;
        for allowance in [0, 1, 5, 32] {
            let mut params = original;
            let mut queries = 0;
            let hidden = classify_line(&mut params, tolerance, allowance, |t| {
                queries += 1;
                Ok((0.31..0.67).contains(&t))
            })
            .unwrap();
            assert_eq!(hidden, [false, true, false]);
            assert!(
                queries <= 3 + allowance,
                "{queries} queries with {allowance} extra"
            );
            assert!(params.windows(2).all(|pair| pair[0] < pair[1]));
            if allowance == 0 {
                assert_eq!(params.map(f64::to_bits), original.map(f64::to_bits));
            }
            if allowance == 32 {
                assert!((params[1] - 0.31).abs() <= tolerance);
                assert!((params[2] - 0.67).abs() <= tolerance);
            }
        }
        let mut params = original;
        classify_line(
            &mut params,
            tolerance,
            32,
            |t| Ok((0.25..0.75).contains(&t)),
        )
        .unwrap();
        assert_eq!(params.map(f64::to_bits), original.map(f64::to_bits));
    }
}
