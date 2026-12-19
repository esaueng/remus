//! Shared visibility queries for projected edges and silhouettes.

use remus_check::classify::{
    ClassifyOptions, PointClassification, PreparedFaceTrim, PreparedSolid,
};
#[cfg(not(target_arch = "wasm32"))]
use remus_check::distance::PlanarTrim;
use remus_math::aabb::Aabb3;
use remus_math::bvh::Bvh;
use remus_math::compact_sort::CompactSort;
use remus_math::intersect::ContactKind;
use remus_math::ray::ray_cylinder;
use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
#[cfg(not(target_arch = "wasm32"))]
use remus_topology::edge::EdgeCurve;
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

/// A circular or elliptic trim in its native angular parameter.
#[cfg(not(target_arch = "wasm32"))]
struct RimArc {
    center: Point3,
    u: Vec3,
    v: Vec3,
    domain: (f64, f64),
}

#[cfg(not(target_arch = "wasm32"))]
impl RimArc {
    /// Intersect the swept plane with center + u cos θ + v sin θ.
    /// Return offsets from the rear edge origin, just like the line cuts.
    fn crossings(&self, start: Point3, across: Vec3) -> [Option<Vec3>; 2] {
        let center = self.center - start;
        let cos = self.u.dot(across);
        let sin = self.v.dot(across);
        let amplitude = cos.hypot(sin);
        let offset = -center.dot(across);
        // A tangent does not open a new interval.
        if offset.abs() >= amplitude {
            return [None; 2];
        }
        let phase = sin.atan2(cos);
        let angle = (offset / amplitude).acos();
        let (a, b) = self.domain;
        [phase - angle, phase + angle].map(|theta| {
            // A stored arc can be descending or cross the angular seam.
            if (theta - a.min(b)).rem_euclid(std::f64::consts::TAU) > (b - a).abs() {
                return None;
            }
            let (s, c) = theta.sin_cos();
            Some(center + self.u * c + self.v * s)
        })
    }
}

#[cfg(not(target_arch = "wasm32"))]
struct PlaneFace {
    id: FaceId,
    normal: Vec3,
    d: f64,
    bounds: Aabb3,
    trim: PlanarTrim,
    segments: Vec<[Point3; 2]>,
    arcs: Vec<RimArc>,
}

#[cfg(not(target_arch = "wasm32"))]
impl PlaneFace {
    fn new(topo: &Topology, id: FaceId, normal: Vec3, d: f64) -> Result<Self, OperationsError> {
        let mut segments = Vec::new();
        let mut arcs = Vec::new();
        for edge_id in remus_topology::explorer::face_edges(topo, id)? {
            let edge = topo.edge(edge_id)?;
            let (center, u, v) = match edge.curve() {
                EdgeCurve::Line => {
                    segments.push([
                        topo.vertex(edge.start())?.point(),
                        topo.vertex(edge.end())?.point(),
                    ]);
                    continue;
                }
                EdgeCurve::Circle(c) => {
                    (c.center(), c.u_axis() * c.radius(), c.v_axis() * c.radius())
                }
                EdgeCurve::Ellipse(e) => (
                    e.center(),
                    e.u_axis() * e.semi_major(),
                    e.v_axis() * e.semi_minor(),
                ),
                EdgeCurve::NurbsCurve(_) | EdgeCurve::Parabola(_) | EdgeCurve::Hyperbola(_) => {
                    continue;
                }
            };
            arcs.push(RimArc {
                center,
                u,
                v,
                domain: crate::authoritative_edge_domain(edge, "projected rim")?,
            });
        }
        Ok(Self {
            id,
            normal,
            d,
            bounds: remus_check::util::face_aabb(topo, id)?.expanded(TOLERANCE),
            trim: PlanarTrim::build(topo, id, normal)?,
            segments,
            arcs,
        })
    }
}

pub(super) struct Occlusion<'a> {
    #[cfg(not(target_arch = "wasm32"))]
    topo: &'a Topology,
    solid: PreparedSolid<'a>,
    options: ClassifyOptions,
    toward_camera: Vec3,
    step: f64,
    cylinders: Vec<CylinderFace<'a>>,
    cylinder_bvh: Bvh,
    #[cfg(not(target_arch = "wasm32"))]
    planes: Vec<PlaneFace>,
    #[cfg(not(target_arch = "wasm32"))]
    plane_bvh: Bvh,
    #[cfg(not(target_arch = "wasm32"))]
    reach: Vec3,
    #[cfg(not(target_arch = "wasm32"))]
    depths: Vec<(f64, bool)>,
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
        #[cfg(not(target_arch = "wasm32"))]
        let mut planes = Vec::new();
        #[cfg(not(target_arch = "wasm32"))]
        let mut plane_bounds = Vec::new();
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
            #[cfg(not(target_arch = "wasm32"))]
            if let FaceSurface::Plane { normal, d } = *face.surface() {
                // An edge-on face has no projected interior.
                if normal.dot(view_direction) != 0.0 {
                    let plane = PlaneFace::new(topo, face_id, normal, d)?;
                    plane_bounds.push((planes.len(), plane.bounds));
                    planes.push(plane);
                }
            }
        }
        Ok(Self {
            #[cfg(not(target_arch = "wasm32"))]
            topo,
            solid: PreparedSolid::prepare(topo, solid)?,
            options: ClassifyOptions {
                tolerance: TOLERANCE,
                ..ClassifyOptions::default()
            },
            toward_camera: -view_direction,
            step,
            cylinders,
            cylinder_bvh: Bvh::build(&bounds),
            #[cfg(not(target_arch = "wasm32"))]
            planes,
            #[cfg(not(target_arch = "wasm32"))]
            plane_bvh: Bvh::build(&plane_bounds),
            #[cfg(not(target_arch = "wasm32"))]
            reach: -view_direction * diag,
            #[cfg(not(target_arch = "wasm32"))]
            depths: Vec::new(),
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
        let mut params = self.cylinder_parameters(start, span, projected_length, deflection, extra);
        #[cfg(not(target_arch = "wasm32"))]
        if projected_length > TOLERANCE && params.len() < extra {
            self.planar_cuts(start, span, projected_length, extra, &mut params);
        }
        params.compact_sort_unstable_by(f64::total_cmp);
        params.dedup();
        params.insert(0, 0.0);
        params.push(1.0);
        // An inserted vertex creates one extra midpoint query. The remaining
        // per-line allowance pays for bisection queries at transitions.
        let remaining = extra - (params.len() - 2);
        let hidden = classify_line(&mut params, deflection / projected_length, remaining, |t| {
            let point = start + span * t;
            let hidden = self.is_hidden(point)?;
            #[cfg(not(target_arch = "wasm32"))]
            let hidden = hidden || self.behind_plane(point)?;
            Ok(hidden)
        })?;
        let mut points: Vec<_> = params.into_iter().map(|t| start + span * t).collect();
        // Preserve the original endpoint coordinates exactly.
        points[0] = start;
        let last = points.len() - 1;
        points[last] = end;
        Ok((points, hidden))
    }

    /// Sample cylindrical shadow windows. The
    /// strip between a cylinder's two projected rulings provides breakpoints
    /// even when a narrow boss overlaps a long straight edge off its middle.
    fn cylinder_parameters(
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
        params
    }

    /// Intersect line and conic trims (including holes) with the plane
    /// swept out by the edge toward the camera. Only crossings in front of
    /// the edge can start or end a shadow. Work relative to the edge origin.
    #[cfg(not(target_arch = "wasm32"))]
    fn planar_cuts(
        &mut self,
        start: Point3,
        span: Vec3,
        length: f64,
        extra: usize,
        params: &mut Vec<f64>,
    ) {
        let end = start + span;
        let swept = Aabb3::from_points([start, end, start + self.reach, end + self.reach]);
        self.plane_bvh
            .query_overlap_into(&swept, &mut self.candidates);
        let across = span.cross(self.toward_camera) * (1.0 / length);
        let along = self.toward_camera.cross(across);
        let margin = TOLERANCE / length;
        for &index in &self.candidates {
            let face = &self.planes[index];
            let segments = face.segments.iter().filter_map(|&[a, b]| {
                let (a, b) = (a - start, b - start);
                let (da, db) = (a.dot(across), b.dot(across));
                let delta = da - db;
                if delta == 0.0 || da.min(db) > 0.0 || da.max(db) < 0.0 {
                    return None;
                }
                Some(a + (b - a) * (da / delta))
            });
            let arcs = face
                .arcs
                .iter()
                .flat_map(|rim| rim.crossings(start, across))
                .flatten();
            for crossing in segments.chain(arcs) {
                let t = crossing.dot(along) / length;
                // Projected corners can round just inside an endpoint or
                // yield slightly different cuts from the two incident trims.
                // Don't spend a sample on a boundary-only interval.
                if t > margin
                    && t < 1.0 - margin
                    && (crossing - span * t).dot(self.toward_camera) > TOLERANCE
                    && !params.iter().any(|&p| (p - t).abs() <= margin)
                {
                    params.push(t);
                    if params.len() == extra {
                        return;
                    }
                }
            }
        }
    }

    /// Between consecutive planar crossings a ray through a polyhedron
    /// stays on the same side of its boundary. A carrier through a hole
    /// could split a thin slab into two intervals too short to probe.
    /// Only the solid classifier can establish material, so a ray running
    /// along a wall or touching a corner stays visible.
    #[cfg(not(target_arch = "wasm32"))]
    fn behind_plane(&mut self, point: Point3) -> Result<bool, OperationsError> {
        self.plane_bvh
            .query_ray_into(point, self.toward_camera, &mut self.candidates);
        self.depths.clear();
        let origin = Vec3::new(point.x(), point.y(), point.z());
        for &index in &self.candidates {
            let face = &self.planes[index];
            let t = (face.d - face.normal.dot(origin)) / face.normal.dot(self.toward_camera);
            let hit = point + self.toward_camera * t;
            if t <= TOLERANCE || !face.bounds.contains_point(hit) {
                continue;
            }
            let (in_trim, exact) = match face.trim.contains(hit) {
                // For unsupported curves or ambiguous arc events, the
                // classifier's sampled trim can still suggest a probe.
                Err(remus_check::CheckError::DistanceFailed(_)) => (
                    remus_check::classify::surface_point_in_face(self.topo, face.id, hit)?,
                    false,
                ),
                result => (result?, true),
            };
            if in_trim {
                self.depths.push((t, exact));
            }
        }
        self.probe_depths(point)
    }

    #[cfg(not(target_arch = "wasm32"))]
    fn probe_depths(&mut self, point: Point3) -> Result<bool, OperationsError> {
        // A sampled hole can be too small. Preserve every interval between
        // qualified hits even if a sampled carrier bisects that interval.
        self.depths
            .compact_sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let mut previous = 0.0;
        let mut qualified = 0.0;
        let mut unresolved = false;
        let classify = |a: f64, b: f64| -> Result<PointClassification, OperationsError> {
            if b - a <= 2.0 * TOLERANCE {
                return Ok(PointClassification::OnBoundary);
            }
            let mid = point + self.toward_camera * b.midpoint(a);
            Ok(self.solid.classify_point(mid, &self.options)?)
        };
        for &(depth, exact) in &self.depths {
            if exact {
                if previous > qualified && depth - qualified > 2.0 * TOLERANCE {
                    match classify(qualified, depth)? {
                        PointClassification::Inside => return Ok(true),
                        // The same approximate trim can also classify this
                        // midpoint as boundary. It cannot prove visibility.
                        PointClassification::OnBoundary => unresolved = true,
                        PointClassification::Outside => {}
                    }
                }
                qualified = depth;
            }
            if classify(previous, depth)? == PointClassification::Inside {
                return Ok(true);
            }
            previous = depth;
        }
        if unresolved {
            return Err(OperationsError::Unsupported {
                operation: "project_edges",
                reason: "unresolved visibility at a sampled planar trim".into(),
            });
        }
        Ok(false)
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
    #[cfg(not(target_arch = "wasm32"))]
    mod planar {
        use super::*;
        use crate::boolean::{BooleanOp, boolean};
        use crate::primitives::{make_box, make_cylinder};
        use crate::projection::project_edges;
        use crate::transform::transform_solid;
        use remus_math::mat::Mat4;

        const DOWN: Vec3 = Vec3::new(0.0, 0.0, -1.0);

        fn separated_boxes(x: f64, width: f64, y: f64) -> (Topology, SolidId) {
            let mut topo = Topology::new();
            let back = make_box(&mut topo, 10.0, 2.0, 1.0).unwrap();
            let front = make_box(&mut topo, width, 4.0, 1.0).unwrap();
            transform_solid(&mut topo, front, &Mat4::translation(x, y, 4.0)).unwrap();
            let solid = boolean(&mut topo, BooleanOp::Fuse, back, front).unwrap();
            (topo, solid)
        }

        #[test]
        fn disjoint_plate_splits_only_the_covered_stretch() {
            // Both horizontal edges at y = 0 project to the same line. Running
            // along the rear box's side alone does not hide either of them.
            for (x, width, lo, hi) in [(1.0, 0.25, 1.0, 1.25), (-1.0, 12.0, 0.0, 10.0)] {
                let (topo, solid) = separated_boxes(x, width, -1.0);
                let draw = |hidden| {
                    project_edges(
                        &topo,
                        solid,
                        Point3::new(0.0, 0.0, 0.0),
                        DOWN,
                        Vec3::new(1.0, 0.0, 0.0),
                        hidden,
                        1e-4,
                    )
                    .unwrap()
                };
                let out = draw(true);
                let mut count = 0;
                for line in &out.hidden {
                    let (a, b) = (line[0], line[1]);
                    if a.y() == 0.0 && b.y() == 0.0 && (a.x() - b.x()).abs() > TOLERANCE {
                        assert!((a.x().min(b.x()) - lo).abs() < TOLERANCE);
                        assert!((a.x().max(b.x()) - hi).abs() < TOLERANCE);
                        count += 1;
                    }
                }
                assert_eq!(count, 2);
                let visible_only = draw(false);
                assert_eq!(out.visible, visible_only.visible);
                assert!(visible_only.hidden.is_empty());
            }
        }

        #[test]
        fn axial_plate_and_its_bore_cut_only_their_chords() {
            for bored in [false, true] {
                let mut topo = Topology::new();
                let back = make_box(&mut topo, 10.0, 2.0, 1.0).unwrap();
                let mut plate = make_cylinder(&mut topo, 0.5, 1.0).unwrap();
                if bored {
                    let tool = make_cylinder(&mut topo, 0.375, 3.0).unwrap();
                    transform_solid(&mut topo, tool, &Mat4::translation(0.0, 0.0, -1.0)).unwrap();
                    plate = boolean(&mut topo, BooleanOp::Cut, plate, tool).unwrap();
                }
                transform_solid(&mut topo, plate, &Mat4::translation(1.5, 0.3, 4.0)).unwrap();
                let solid = boolean(&mut topo, BooleanOp::Fuse, back, plate).unwrap();
                // At y = 0 the half chords are 0.4 and 0.225. Neither
                // projected rim reaches the midpoint of the rear edge.
                let a = Point3::new(0.0, 0.0, 1.0);
                let b = Point3::new(10.0, 0.0, 1.0);
                let cuts: &[f64] = if bored {
                    &[1.1, 1.275, 1.725, 1.9]
                } else {
                    &[1.1, 1.9]
                };
                for (start, end) in [(a, b), (b, a)] {
                    let mut occ = Occlusion::new(&topo, solid, DOWN).unwrap();
                    for extra in [cuts.len(), 64] {
                        let (points, hidden) =
                            occ.line_visibility(start, end, 1e-4, extra).unwrap();
                        assert_eq!(points.len(), cuts.len() + 2);
                        assert_eq!(hidden.len(), cuts.len() + 1);
                        for (i, &x) in cuts.iter().enumerate() {
                            let index = if start == a { i + 1 } else { cuts.len() - i };
                            assert!((points[index].x() - x).abs() < TOLERANCE);
                        }
                        for (i, &covered) in hidden.iter().enumerate() {
                            assert_eq!(covered, i % 2 == 1);
                        }
                    }
                    let mut reverse = Occlusion::new(&topo, solid, -DOWN).unwrap();
                    let (_, hidden) = reverse.line_visibility(start, end, 1e-4, 64).unwrap();
                    assert_eq!(hidden, [false]);
                }
            }
        }

        #[test]
        fn a_carrier_through_a_hole_cannot_bisect_a_thin_blocker() {
            let mut topo = Topology::new();
            let back = make_box(&mut topo, 2.0, 1.0, 1.0).unwrap();
            transform_solid(&mut topo, back, &Mat4::translation(4.0, 0.0, 0.0)).unwrap();
            let frame = make_box(&mut topo, 10.0, 6.0, 1.0).unwrap();
            transform_solid(&mut topo, frame, &Mat4::translation(0.0, -3.0, 4.0)).unwrap();
            let tool = make_box(&mut topo, 6.0, 4.0, 3.0).unwrap();
            transform_solid(&mut topo, tool, &Mat4::translation(2.0, -2.0, 3.0)).unwrap();
            let frame = boolean(&mut topo, BooleanOp::Cut, frame, tool).unwrap();
            let open = boolean(&mut topo, BooleanOp::Fuse, back, frame).unwrap();
            // The bottom of the frame is at the slab's mid-depth, but its
            // opening surrounds the entire slab with clearance on every side.
            let thickness = 3.0 * TOLERANCE;
            let slab = make_box(&mut topo, 4.0, 2.0, thickness).unwrap();
            transform_solid(
                &mut topo,
                slab,
                &Mat4::translation(3.0, -1.0, 4.0 - thickness / 2.0),
            )
            .unwrap();
            let blocked = boolean(&mut topo, BooleanOp::Fuse, open, slab).unwrap();
            for (solid, covered) in [(open, false), (blocked, true)] {
                let mut occ = Occlusion::new(&topo, solid, DOWN).unwrap();
                let (_, hidden) = occ
                    .line_visibility(
                        Point3::new(4.0, 0.0, 1.0),
                        Point3::new(6.0, 0.0, 1.0),
                        1e-4,
                        0,
                    )
                    .unwrap();
                assert_eq!(hidden, [covered]);
                // Inject the false positive produced by a chord across a curved
                // opening. Its carrier is halfway through the 3-tolerance slab.
                if covered {
                    occ.depths = vec![
                        (3., false),
                        (3. + thickness / 2., true),
                        (3. - thickness / 2., true),
                    ];
                    assert!(occ.probe_depths(Point3::new(5., 0., 1.)).unwrap());
                    // Place the same three depth events across the frame's
                    // actual bottom face. Its midpoint is now OnBoundary.
                    assert!(matches!(
                        occ.probe_depths(Point3::new(1., 0., 1.)),
                        Err(OperationsError::Unsupported { .. })
                    ));
                }
            }
        }

        #[test]
        fn oblique_shadow_includes_side_wall_and_respects_line_budget() {
            let (topo, solid) = separated_boxes(6.0, 1.0, -1.0);
            let view = Vec3::new(-1.0, 0.0, -1.0).normalize().unwrap();
            let mut occ = Occlusion::new(&topo, solid, view).unwrap();
            let a = Point3::new(0.0, 0.0, 1.0);
            let b = Point3::new(10.0, 0.0, 1.0);
            // x - z is constant along the ray. The shadow on z = 1 runs
            // from 6 - (5 - 1) through 7 - (4 - 1), missing the midpoint.
            for (start, end) in [(a, b), (b, a)] {
                for extra in [0, 1, 2, 64] {
                    let (pts, hidden) = occ.line_visibility(start, end, 1e-4, extra).unwrap();
                    assert!(pts.len() <= 2 + extra);
                    assert_eq!(pts.len(), hidden.len() + 1);
                    assert_eq!(pts[0], start);
                    assert_eq!(pts[hidden.len()], end);
                    if extra == 64 {
                        let mut length = 0.0;
                        for (pair, covered) in pts.windows(2).zip(hidden) {
                            let mid = pair[0].x().midpoint(pair[1].x());
                            assert_eq!(covered, (2.0..4.0).contains(&mid));
                            if covered {
                                length += (pair[0].x() - pair[1].x()).abs();
                            }
                        }
                        assert!((length - 2.0).abs() < TOLERANCE);
                    }
                }
            }
        }

        #[test]
        fn coincident_projected_corners_do_not_split_off_visible_endpoints() {
            let mut topo = Topology::new();
            let front = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
            let back = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
            transform_solid(&mut topo, back, &Mat4::translation(3.0, 3.0, 3.0)).unwrap();
            let solid = boolean(&mut topo, BooleanOp::Fuse, front, back).unwrap();
            let view = Vec3::new(1.0, 1.0, 1.0).normalize().unwrap();
            let mut occ = Occlusion::new(&topo, solid, view).unwrap();
            let start = Point3::new(3.0, 3.0, 3.0);
            let end = Point3::new(4.0, 3.0, 3.0);
            let (points, hidden) = occ.line_visibility(start, end, 1e-4, 64).unwrap();
            assert_eq!(hidden, [true]);
            assert_eq!(points, [start, end]);
        }

        #[test]
        fn opening_in_rotated_plate_keeps_the_rear_edge_visible_through_it() {
            let (mut topo, solid) = separated_boxes(-1.0, 12.0, -1.0);
            let tool = make_box(&mut topo, 1.0, 1.0, 3.0).unwrap();
            transform_solid(&mut topo, tool, &Mat4::translation(2.0, -0.5, 3.0)).unwrap();
            let slotted = boolean(&mut topo, BooleanOp::Cut, solid, tool).unwrap();
            let pose = Mat4::rotation_x(0.43) * Mat4::rotation_y(-0.71);
            transform_solid(&mut topo, slotted, &pose).unwrap();
            let start = pose.mul_point(Point3::new(0.0, 0.0, 1.0));
            let end = pose.mul_point(Point3::new(10.0, 0.0, 1.0));
            let view = Point3::new(0.0, 0.0, 0.0) - start;
            let mut occ = Occlusion::new(&topo, slotted, view).unwrap();
            let (points, hidden) = occ.line_visibility(start, end, 1e-4, 64).unwrap();
            let mut exposed = 0.0;
            for (pair, covered) in points.windows(2).zip(hidden) {
                if !covered {
                    assert!((pair[0] - start).length() >= 2.0 - TOLERANCE);
                    assert!((pair[1] - start).length() <= 3.0 + TOLERANCE);
                    exposed += (pair[1] - pair[0]).length();
                }
            }
            assert!((exposed - 1.0).abs() < TOLERANCE);
        }

        #[test]
        fn planar_shadow_needs_forward_material_beyond_boundary_ties() {
            for (y, covered) in [
                (1.0, false),
                (0.0, false),
                (-0.5 * TOLERANCE, false),
                (-1e-4, true),
            ] {
                let (topo, solid) = separated_boxes(-1.0, 12.0, y);
                for view in [DOWN, -DOWN] {
                    let mut occ = Occlusion::new(&topo, solid, view).unwrap();
                    let (_, hidden) = occ
                        .line_visibility(
                            Point3::new(0.0, 0.0, 1.0),
                            Point3::new(10.0, 0.0, 1.0),
                            1e-4,
                            0,
                        )
                        .unwrap();
                    assert_eq!(hidden, [covered && view == DOWN], "view {view:?}, y {y}");
                }
            }
        }
    }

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
