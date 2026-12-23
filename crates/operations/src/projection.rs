// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Edge projection with hidden-line removal (HLR).
//!
//! Projects a solid's edges onto a view plane and splits each edge into visible
//! and hidden polylines. Visibility is sampled along the drawing curves. The
//! occlusion probe tests for adjacent solid material and casts toward the
//! camera against trimmed cylindrical walls.

#[cfg(not(target_arch = "wasm32"))]
use std::collections::BTreeMap;
#[cfg(not(target_arch = "wasm32"))]
use std::f64::consts::TAU;

#[cfg(not(target_arch = "wasm32"))]
use remus_math::curves::{Circle3D, Ellipse3D};
#[cfg(not(target_arch = "wasm32"))]
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
#[cfg(not(target_arch = "wasm32"))]
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use crate::tessellate::edge_sampling::{edge_sample_count, sample_curved_edge_with_midpoints};
use crate::tessellate::is_wireframe_edge;
use occlusion::Occlusion;

#[cfg(not(target_arch = "wasm32"))]
mod drawing;
mod occlusion;
mod silhouette;

#[cfg(not(target_arch = "wasm32"))]
pub use drawing::project_drawing;
pub(crate) use silhouette::same_carrier;
pub use silhouette::{ProjectedSilhouettes, UnsupportedSilhouette, project_silhouettes};

/// Hidden-line removal performs a point-in-solid query for every sampled
/// segment, so bound both its allocation and classification work.
const MAX_PROJECT_EDGE_SAMPLE_POINTS: usize = 100_000;

/// Projected edges, split into visible and hidden 2D polylines (in the view
/// plane's `(x, y)` coordinates).
#[derive(Debug, Clone, Default)]
pub struct ProjectedEdges {
    /// Polylines that are not occluded by the solid.
    pub visible: Vec<Vec<Point2>>,
    /// Polylines hidden behind the solid (empty when `hidden_lines` is false).
    pub hidden: Vec<Vec<Point2>>,
}

/// Project a solid's edges onto the view plane through `origin` with in-plane
/// x-axis `x_axis`, viewed along `direction` (orthographic), classifying each
/// segment as visible or hidden.
///
/// `direction` points from the camera into the scene. `x_axis` is the horizontal
/// view direction (re-orthonormalized against `direction`). `deflection` controls
/// edge-sampling density (the point-classification tolerance is fixed). When
/// `hidden_lines` is false, hidden segments are dropped and `hidden` is left empty.
/// Visibility transitions are limited by the curve sampling and work budget.
///
/// # Errors
///
/// Returns [`crate::OperationsError::InvalidInput`] if `direction` or `x_axis`
/// is degenerate, `deflection` is invalid, or the requested sampling density
/// exceeds the projection work limit. Propagates topology, sampling, and
/// point-classification errors.
pub fn project_edges(
    topo: &Topology,
    solid: SolidId,
    origin: Point3,
    direction: Vec3,
    x_axis: Vec3,
    hidden_lines: bool,
    deflection: f64,
) -> Result<ProjectedEdges, crate::OperationsError> {
    if !deflection.is_finite() || deflection <= 0.0 {
        return Err(crate::OperationsError::InvalidInput {
            reason: "projection deflection must be finite and positive".into(),
        });
    }

    // Preflight the exact sampler counts before it allocates. This check lives
    // in the native operation (rather than only in WASM validation) so every
    // caller, including batch dispatch, receives the same resource bound.
    let edges = remus_topology::explorer::solid_edges(topo, solid)?;
    let mut sample_points = 0usize;
    let mut straight_edges = 0usize;
    let angular_tol = remus_math::chord::DEFAULT_ANGULAR_TOL;
    for &edge_id in &edges {
        let edge = topo.edge(edge_id)?;
        straight_edges += usize::from(matches!(edge.curve(), EdgeCurve::Line));
        let count = edge_sample_count(edge, deflection, angular_tol, false)?;
        sample_points = sample_points.saturating_add(count);
        if sample_points > MAX_PROJECT_EDGE_SAMPLE_POINTS {
            return Err(crate::OperationsError::InvalidInput {
                reason: format!(
                    "projection sampling exceeds the {MAX_PROJECT_EDGE_SAMPLE_POINTS}-point limit; increase deflection"
                ),
            });
        }
    }

    let view = View::new(origin, direction, x_axis)?;
    let mut occlusion = Occlusion::new(topo, solid, view.dir)?;
    let mut result = ProjectedEdges::default();
    // Reserve only the vertices we will insert. Each one also costs a
    // midpoint query. Leave the balance for straight-edge visibility.
    let extra = MAX_PROJECT_EDGE_SAMPLE_POINTS - sample_points;
    let edge_faces = remus_topology::explorer::edge_to_face_map(topo, solid)?;
    #[cfg(not(target_arch = "wasm32"))]
    let (events, extra) = {
        let mut left = extra;
        let events =
            cylinder_rim_events(topo, solid, view.dir, deflection, &edge_faces, &mut left)?;
        (events, left)
    };
    let line_budget = extra / straight_edges.max(1);
    for edge_id in edges {
        let faces = edge_faces
            .get(&edge_id.index())
            .map_or(&[][..], |faces| faces.as_slice());
        if !is_wireframe_edge(topo, faces)? {
            continue;
        }
        let edge = topo.edge(edge_id)?;
        let straight = matches!(edge.curve(), EdgeCurve::Line);
        let (points, hidden) = if straight {
            let start = topo.vertex(edge.start())?.point();
            let end = topo.vertex(edge.end())?.point();
            occlusion.line_visibility(start, end, deflection, line_budget)?
        } else {
            let (points, midpoints) =
                sample_curved_edge_with_midpoints(topo, edge, deflection, angular_tol)?;
            #[cfg(not(target_arch = "wasm32"))]
            let (points, midpoints, rim) = {
                let (mut points, mut midpoints) = (points, midpoints);
                let mut rim = None;
                if let EdgeCurve::Circle(circle) = edge.curve()
                    && let Some(event) = events.get(&edge_id.index())
                {
                    split_rim(circle, &event.cuts, &mut points, &mut midpoints);
                    if enters_cap(topo, faces, view.dir)? {
                        rim = Some((circle, &event.wall));
                    }
                }
                (points, midpoints, rim)
            };
            let fitted_faces = if matches!(edge.curve(), EdgeCurve::NurbsCurve(_)) {
                faces
            } else {
                &[]
            };
            let hidden = midpoints
                .into_iter()
                .map(|point| {
                    let hidden = occlusion.is_hidden_from_fitted_edge(point, fitted_faces)?;
                    #[cfg(not(target_arch = "wasm32"))]
                    let hidden = hidden
                        || rim.is_some_and(|(circle, wall)| wall.blocks(circle, point, view.dir));
                    Ok(hidden)
                })
                .collect::<Result<Vec<_>, crate::OperationsError>>()?;
            (points, hidden)
        };
        push_classified_runs(
            &points,
            &hidden,
            &view,
            hidden_lines,
            straight,
            &mut result.visible,
            &mut result.hidden,
        );
    }

    Ok(result)
}

#[cfg(not(target_arch = "wasm32"))]
struct RimEvents {
    cuts: Vec<RimCut>,
    wall: RimWall,
}

#[cfg(not(target_arch = "wasm32"))]
enum RimWall {
    Outer,
    Bore { normal: Vec3, offset: f64 },
    TrimmedBore,
}

#[cfg(not(target_arch = "wasm32"))]
impl RimWall {
    /// A short chord beside a ruling can stay within the classifier's
    /// boundary band. With the ray entering the cap, entering the outside
    /// wall proves occlusion. In an uninterrupted bore, so does leaving
    /// the cylinder before reaching the opening.
    fn blocks(&self, circle: &Circle3D, point: Point3, view: Vec3) -> bool {
        let radial = point - circle.center();
        let margin = circle.radius() * Tolerance::new().angular;
        match self {
            Self::Outer => radial.dot(view) > margin,
            Self::Bore { normal, offset } => radial.dot(*normal) + margin < *offset,
            Self::TrimmedBore => false,
        }
    }
}

#[cfg(not(target_arch = "wasm32"))]
fn enters_cap(
    topo: &Topology,
    faces: &[FaceId],
    view: Vec3,
) -> Result<bool, crate::OperationsError> {
    for &id in faces {
        if let Some(n) = topo.face(id)?.effective_plane_normal()
            && n.dot(view) > Tolerance::new().angular
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// On a cylindrical band the second wall hit from radial vector r is
/// r - 2 (r · d) view / s, where d is the unit transverse view and s
/// its transverse speed. Substituting this in the opening plane leaves
/// a line in the exit plane. Only use it for an entire, separated opening
/// that projects along the cylinder axis to the exit circle.
#[cfg(not(target_arch = "wasm32"))]
fn tilted_rim_chord(
    circle: &Circle3D,
    opening: &Ellipse3D,
    axis: Vec3,
    view: Vec3,
) -> Option<(Vec3, f64)> {
    let tol = Tolerance::new();
    let radius = circle.radius();
    let delta = circle.center() - opening.center();
    let u = opening.u_axis().cross(axis) * opening.semi_major();
    let v = opening.v_axis().cross(axis) * opening.semi_minor();
    if delta.cross(axis).length() > tol.linear
        || !tol.approx_eq(u.length(), radius)
        || !tol.approx_eq(v.length(), radius)
        || u.normalize().ok()?.dot(v.normalize().ok()?).abs() > tol.angular
    {
        return None;
    }
    // Orient the plane into the band. Its entire exit must be on
    // the material side, and the camera ray must head toward it.
    let n = opening.normal() * opening.normal().dot(axis).signum();
    let gap = n.dot(delta);
    if n.dot(axis) <= tol.angular
        || n.dot(view) <= tol.angular
        || gap - radius * n.cross(axis).length() <= tol.linear
    {
        return None;
    }
    let transverse = axis.cross(view);
    let speed = transverse.length();
    let d = transverse.cross(axis).normalize().ok()?;
    let chord = d * (2.0 * n.dot(view)) - n * speed;
    let in_plane = axis.cross(chord).cross(axis);
    let length = in_plane.length();
    if length <= tol.angular {
        return None;
    }
    Some((in_plane.normalize().ok()?, gap * speed / length))
}

/// Candidate visibility changes on the far rim of a cylindrical wall.
/// These only partition the samples: the solid still decides visibility,
/// including when another face blocks the view. Gather per wall so a rim
/// made of many arcs needs only one traversal of the trims.
#[cfg(not(target_arch = "wasm32"))]
fn cylinder_rim_events(
    topo: &Topology,
    solid: SolidId,
    view: Vec3,
    deflection: f64,
    edge_faces: &BTreeMap<usize, impl AsRef<[FaceId]>>,
    extra: &mut usize,
) -> Result<BTreeMap<usize, RimEvents>, crate::OperationsError> {
    let tol = Tolerance::new();
    let mut events = BTreeMap::new();
    for id in remus_topology::explorer::solid_faces(topo, solid)? {
        let face = topo.face(id)?;
        let FaceSurface::Cylinder(wall) = face.surface() else {
            continue;
        };
        let axial = view.dot(wall.axis());
        let transverse = view.cross(wall.axis()).length();
        if axial.abs() <= tol.angular || transverse <= tol.angular {
            continue;
        }

        let mut rims = Vec::new();
        let mut near = f64::INFINITY;
        let mut origin = None;
        let mut closed_rims = 0;
        let mut seams = 0;
        let mut interrupted = false;
        let mut opening = None;
        for edge in remus_topology::explorer::face_edges(topo, id)? {
            let trim = topo.edge(edge)?;
            if let EdgeCurve::Circle(circle) = trim.curve()
                && circle.normal().cross(wall.axis()).length() <= tol.angular
            {
                // Measure relative to a rim: the stored axis origin can
                // lie arbitrarily far away from this trim.
                let reference = *origin.get_or_insert_with(|| circle.center());
                let depth = (circle.center() - reference).dot(wall.axis()) * axial.signum();
                near = near.min(depth);
                rims.push((edge, circle, depth));
                closed_rims += usize::from(trim.is_closed());
            } else if let EdgeCurve::Ellipse(ellipse) = trim.curve()
                && trim.is_closed()
                && opening.is_none()
            {
                opening = Some(ellipse);
            } else if matches!(trim.curve(), EdgeCurve::Line) {
                seams += 1;
            } else {
                interrupted = true;
            }
        }
        // Two closed rings, optionally joined by a single seam. Any other
        // trim could let the ray escape before it reaches the near ring.
        let full_band = !interrupted
            && seams <= 1
            && rims.len() == closed_rims
            && closed_rims + usize::from(opening.is_some()) == 2;
        for (edge, circle, depth) in rims {
            let faces = edge_faces.get(&edge.index()).map_or(&[][..], AsRef::as_ref);
            if events.contains_key(&edge.index()) || !is_wireframe_edge(topo, faces)? {
                continue;
            }
            let (direction, cosine, wall) = if let Some(ellipse) = opening.filter(|_| full_band) {
                let axis = wall.axis() * axial.signum();
                let Some((normal, offset)) = tilted_rim_chord(circle, ellipse, axis, view) else {
                    continue;
                };
                if face.is_reversed() {
                    (
                        normal,
                        offset / circle.radius(),
                        RimWall::Bore { normal, offset },
                    )
                } else {
                    (view, 0.0, RimWall::Outer)
                }
            } else {
                let height = depth - near;
                if height <= tol.linear {
                    continue;
                }
                // Outside, a viewer ray grazes the wall at the two rulings.
                // In a straight bore the projected openings have a common
                // chord halfway between their centres.
                if face.is_reversed() {
                    let half_shift = height * transverse / axial.abs() * 0.5;
                    let kind = if full_band {
                        RimWall::Bore {
                            normal: view,
                            offset: half_shift * view.cross(circle.normal()).length(),
                        }
                    } else {
                        RimWall::TrimmedBore
                    };
                    (view, half_shift / circle.radius(), kind)
                } else {
                    (view, 0.0, RimWall::Outer)
                }
            };
            if cosine <= 1.0 {
                let azimuth = direction
                    .dot(circle.v_axis())
                    .atan2(direction.dot(circle.u_axis()));
                let half = cosine.acos();
                let trim = topo.edge(edge)?;
                let span = crate::authoritative_edge_domain(trim, "circle sampling")?;
                let count = edge_sample_count(
                    trim,
                    deflection,
                    remus_math::chord::DEFAULT_ANGULAR_TOL,
                    false,
                )?;
                let cuts = rim_cuts(span, count, [azimuth - half, azimuth + half]);
                // Keep the pair together if both cuts are needed to
                // isolate a short visible arc.
                if cuts.len() <= *extra {
                    *extra -= cuts.len();
                    events.insert(edge.index(), RimEvents { cuts, wall });
                }
            }
        }
    }
    Ok(events)
}

#[cfg(not(target_arch = "wasm32"))]
struct RimCut {
    index: usize,
    angle: f64,
    before: f64,
    after: f64,
}

/// Plan the insertions against the sampler's uniform parameters, including
/// on decreasing and seam-crossing trims. Ignore existing vertices.
#[allow(clippy::cast_precision_loss)]
#[cfg(not(target_arch = "wasm32"))]
fn rim_cuts((start, end): (f64, f64), count: usize, angles: [f64; 2]) -> Vec<RimCut> {
    let sense = (end - start).signum();
    let length = (end - start).abs();
    let segments = (count - 1) as f64;
    let mut offsets: Vec<_> = (0..count).map(|i| length * (i as f64 / segments)).collect();
    let mut cuts = Vec::new();
    for angle in angles {
        let cut = ((angle - start) * sense).rem_euclid(TAU);
        let i = offsets.partition_point(|&s| s < cut);
        if i == 0 || i == offsets.len() {
            continue;
        }
        let (a, b) = (offsets[i - 1], offsets[i]);
        if (cut - a).min(b - cut) <= Tolerance::new().angular {
            continue;
        }
        offsets.insert(i, cut);
        cuts.push(RimCut {
            index: i,
            angle: start + sense * cut,
            before: start + sense * a.midpoint(cut),
            after: start + sense * cut.midpoint(b),
        });
    }
    cuts
}

/// Preserve the original chord bound and evaluate both probes on the arc.
#[cfg(not(target_arch = "wasm32"))]
fn split_rim(
    circle: &Circle3D,
    cuts: &[RimCut],
    points: &mut Vec<Point3>,
    midpoints: &mut Vec<Point3>,
) {
    for cut in cuts {
        points.insert(cut.index, circle.evaluate(cut.angle));
        midpoints[cut.index - 1] = circle.evaluate(cut.before);
        midpoints.insert(cut.index, circle.evaluate(cut.after));
    }
}

/// An orthographic view: the plane through `origin` with in-plane basis
/// `(x, y)`, looked at along `dir` (camera into scene).
struct View {
    origin: Point3,
    dir: Vec3,
    x: Vec3,
    y: Vec3,
}

impl View {
    fn new(origin: Point3, direction: Vec3, x_axis: Vec3) -> Result<Self, crate::OperationsError> {
        let dir = direction
            .normalize()
            .map_err(|_| crate::OperationsError::InvalidInput {
                reason: "projection direction must be non-zero".into(),
            })?;
        // In-plane orthonormal basis: x re-orthonormalized against the view, y = x × view.
        let x = (x_axis - dir * dir.dot(x_axis)).normalize().map_err(|_| {
            crate::OperationsError::InvalidInput {
                reason: "projection x_axis is parallel to the direction".into(),
            }
        })?;
        let y = x.cross(dir);
        Ok(Self { origin, dir, x, y })
    }

    fn project(&self, p: Point3) -> Point2 {
        let v = p - self.origin;
        Point2::new(self.x.dot(v), self.y.dot(v))
    }
}

/// Merge consecutive same-visibility segments of `pts`, segment `j` hidden
/// when `seg_hidden[j]`, into projected polylines.
fn push_classified_runs(
    pts: &[Point3],
    seg_hidden: &[bool],
    view: &View,
    hidden_lines: bool,
    straight: bool,
    visible: &mut Vec<Vec<Point2>>,
    hidden: &mut Vec<Vec<Point2>>,
) {
    let mut j = 0;
    while j < seg_hidden.len() {
        let is_run_hidden = seg_hidden[j];
        let run_start = j;
        while j < seg_hidden.len() && seg_hidden[j] == is_run_hidden {
            j += 1;
        }
        // Run covers segments [run_start, j), i.e. points [run_start, j].
        if is_run_hidden && !hidden_lines {
            continue;
        }
        let poly = if straight {
            vec![view.project(pts[run_start]), view.project(pts[j])]
        } else {
            (run_start..=j).map(|k| view.project(pts[k])).collect()
        };
        if is_run_hidden {
            hidden.push(poly);
        } else {
            visible.push(poly);
        }
    }
}

#[cfg(test)]
mod occlusion_tests;
#[cfg(test)]
mod silhouette_tests;

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    // An oblique view along (1,1,1): the three edges meeting at the far corner
    // (10,10,10) are unambiguously occluded by the three near faces.
    fn oblique() -> (Point3, Vec3, Vec3) {
        (
            Point3::new(-100.0, -100.0, -100.0),
            Vec3::new(1.0, 1.0, 1.0),
            Vec3::new(1.0, -1.0, 0.0),
        )
    }

    #[test]
    fn project_box_oblique_view_has_visible_and_hidden_edges() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let (o, d, x) = oblique();
        let result = project_edges(&topo, solid, o, d, x, true, 0.1).unwrap();
        assert!(
            !result.visible.is_empty(),
            "oblique view must have visible edges"
        );
        assert!(
            !result.hidden.is_empty(),
            "the far corner's edges must be hidden behind the box"
        );
    }

    #[test]
    fn project_box_without_hidden_lines_drops_hidden() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let (o, d, x) = oblique();
        let result = project_edges(&topo, solid, o, d, x, false, 0.1).unwrap();
        assert!(!result.visible.is_empty());
        assert!(
            result.hidden.is_empty(),
            "hidden lines disabled → no hidden polylines"
        );
    }

    #[cfg(not(target_arch = "wasm32"))]
    mod native_rims {
        use super::*;
        // In the far rim's plane, the camera ray moves by (height * slope)
        // towards the viewer before reaching the other cap. The outer wall
        // changes visibility at tangency. In a bore, the two equal circles
        // intersect halfway along that displacement.
        fn check_rim_splits(bore: bool, slope: f64, along: Vec3) {
            use crate::boolean::{BooleanOp, boolean};
            use crate::primitives::{make_box, make_cylinder};
            use remus_math::mat::Mat4;

            let mut topo = Topology::new();
            let (radius, height) = (2.0, 3.0);
            let (solid, center) = if bore {
                let plate = make_box(&mut topo, 10.0, 10.0, height).unwrap();
                let drill = make_cylinder(&mut topo, radius, height + 2.0).unwrap();
                crate::transform::transform_solid(
                    &mut topo,
                    drill,
                    &Mat4::translation(5.0, 5.0, -1.0),
                )
                .unwrap();
                (
                    boolean(&mut topo, BooleanOp::Cut, plate, drill).unwrap(),
                    Point3::new(5.0, 5.0, 0.0),
                )
            } else {
                (
                    make_cylinder(&mut topo, radius, height).unwrap(),
                    Point3::new(0.0, 0.0, 0.0),
                )
            };
            let across = Vec3::new(along.y(), -along.x(), 0.0);
            let offset = if bore { height * slope / 2.0 } else { 0.0 };
            let half_width = (radius * radius - offset * offset).sqrt();
            for sign in [-1.0, 1.0] {
                let direction = (along * slope - Vec3::new(0.0, 0.0, 1.0)) * sign;
                let far = center + Vec3::new(0.0, 0.0, if sign > 0.0 { 0.0 } else { height });
                let view = View::new(far, direction, across).unwrap();
                for deflection in [0.1, 0.01] {
                    let out = project_edges(&topo, solid, far, direction, across, true, deflection)
                        .unwrap();
                    for side in [-1.0, 1.0] {
                        let split = view
                            .project(far + along * (sign * offset) + across * (side * half_width));
                        for lines in [&out.visible, &out.hidden] {
                            let distance = lines
                                .iter()
                                .flat_map(|line| [line[0], line[line.len() - 1]])
                                .map(|p| (p - split).length())
                                .fold(f64::INFINITY, f64::min);
                            assert!(
                                distance < 1e-7,
                                "bore={bore}, {direction:?}, {split:?}, missed by {distance}"
                            );
                        }
                    }
                    let visible_only =
                        project_edges(&topo, solid, far, direction, across, false, deflection)
                            .unwrap();
                    assert_eq!(visible_only.visible, out.visible);
                    assert!(visible_only.hidden.is_empty());
                }
            }
        }

        #[test]
        fn cylinder_rim_splits_at_the_silhouette_rulings() {
            check_rim_splits(false, 0.5, Vec3::new(0.6, 0.8, 0.0));
        }

        #[test]
        fn drilled_box_rim_splits_at_the_projected_opening() {
            let along = Vec3::new(0.6, 0.8, 0.0);
            check_rim_splits(true, 0.5, along);
            // A narrow visible arc can fit between two ordinary probes.
            check_rim_splits(true, 1.333, along);
            // The probe halfway from the seam to the cut grazes the wall,
            // but that ray still leaves the opening before reaching the cap.
            let sine: f64 = 0.02;
            check_rim_splits(
                true,
                4.0 * sine / 3.0,
                Vec3::new(-sine, (1.0 - sine * sine).sqrt(), 0.0),
            );
        }

        #[test]
        fn drilled_wedge_splits_the_exit_at_the_tilted_entrance() {
            use crate::boolean::{BooleanOp, boolean};
            use crate::primitives::{make_box, make_cylinder};
            use remus_math::mat::Mat4;
            use remus_topology::explorer::solid_faces;

            let mut topo = Topology::new();
            let plate = make_box(&mut topo, 10.0, 8.0, 4.0).unwrap();
            let drill = make_cylinder(&mut topo, 1.0, 8.0).unwrap();
            crate::transform::transform_solid(&mut topo, drill, &Mat4::translation(5.0, 4.0, -2.0))
                .unwrap();
            let block = boolean(&mut topo, BooleanOp::Cut, plate, drill).unwrap();
            let top = solid_faces(&topo, block)
                .unwrap()
                .into_iter()
                .find(|&id| {
                    topo.face(id)
                        .unwrap()
                        .effective_plane_normal()
                        .is_some_and(|n| n.z() > 0.0)
                })
                .unwrap();
            // Relative to the centre of the circular exit, z = 4 + x/5.
            let normal = Vec3::new(-0.2, 0.0, 1.0).normalize().unwrap();
            let solid = crate::replace_surface::replace_surface(
                &mut topo,
                block,
                top,
                FaceSurface::Plane {
                    normal,
                    d: 3.0 * normal.z(),
                },
            )
            .unwrap()
            .solid;
            let origin = Point3::new(5.0, 4.0, 0.0);
            // Construct sightlines from independently chosen rim points.
            // The last pair of crossings encloses a sliver narrower than a
            // sample interval. The YZ sightline crosses the slope sideways.
            let check = |exit: Vec3, entrance: Vec3| {
                let direction = exit - entrance;
                let across = Vec3::new(-direction.y(), direction.x(), 0.0);
                let view = View::new(origin, direction, across).unwrap();
                let expected = view.project(origin + exit);
                for deflection in [0.1, 0.01] {
                    let out =
                        project_edges(&topo, solid, origin, direction, across, true, deflection)
                            .unwrap();
                    for lines in [&out.visible, &out.hidden] {
                        assert!(
                            lines.iter().any(|line| [line[0], line[line.len() - 1]]
                                .into_iter()
                                .any(|p| (p - expected).length() < 1e-7)),
                            "missing split at {expected:?}"
                        );
                    }
                }
            };
            check(Vec3::new(0.6, 0.8, 0.0), Vec3::new(0.6, -0.8, 4.12));
            for x in [0.6_f64, 0.9998] {
                let y = (1.0 - x * x).sqrt();
                for side in [-y, y] {
                    check(Vec3::new(x, side, 0.0), Vec3::new(-x, side, 4.0 - x / 5.0));
                }
            }
        }

        #[test]
        fn tilted_opening_tangency_requires_a_matching_separated_band() {
            let axis = Vec3::new(0.0, 0.0, -1.0);
            let circle = Circle3D::new(Point3::new(0.0, 0.0, 0.0), axis, 1.0).unwrap();
            // The opening at z = h + 3x/4 has radii 5/4 and 1.
            let opening = |h, minor| {
                Ellipse3D::new_with_ref(
                    Point3::new(0.0, 0.0, h),
                    Vec3::new(-0.6, 0.0, 0.8),
                    1.25,
                    minor,
                    Vec3::new(0.8, 0.0, 0.6),
                )
                .unwrap()
            };
            // At h = 4.75, (-1,0,4) projects exactly to (1,0,0).
            let view = Vec3::new(2.0, 0.0, -4.0).normalize().unwrap();
            let chord = |h, minor| tilted_rim_chord(&circle, &opening(h, minor), axis, view);
            let (normal, offset) = chord(4.75, 1.0).unwrap();
            assert!((normal * offset - Vec3::new(1.0, 0.0, 0.0)).length() < 1e-12);
            assert!(chord(4.75, 0.9).is_none());
            assert!(chord(0.75, 1.0).is_none());
            assert!(chord(-4.75, 1.0).is_none());
        }

        #[test]
        fn cylinder_tangency_beside_the_seam_keeps_the_short_hidden_arc() {
            let mut topo = Topology::new();
            let solid = crate::primitives::make_cylinder(&mut topo, 2.0, 3.0).unwrap();
            let origin = Point3::new(0.0, 0.0, 0.0);
            let direction = Vec3::new(1e-5, 1.0, -1.0);
            let across = Vec3::new(1.0, -1e-5, 0.0);
            let out = project_edges(&topo, solid, origin, direction, across, true, 0.01).unwrap();
            let ruling = Point2::new(2.0, 0.0);
            assert!(
                out.hidden
                    .iter()
                    .any(|line| line.len() == 2
                        && line.iter().any(|p| (*p - ruling).length() < 1e-7))
            );
            let faces = remus_topology::explorer::edge_to_face_map(&topo, solid).unwrap();
            for initial in 0..=2 {
                let mut extra = initial;
                let events = cylinder_rim_events(
                    &topo,
                    solid,
                    direction.normalize().unwrap(),
                    0.01,
                    &faces,
                    &mut extra,
                )
                .unwrap();
                assert_eq!(events.len(), initial / 2);
                assert_eq!(extra, initial % 2);
            }
        }

        #[test]
        fn subdivided_rim_charges_only_new_points_to_the_line_budget() {
            use remus_topology::edge::Edge;
            use remus_topology::explorer::{edge_to_face_map, solid_edges, solid_faces};
            use remus_topology::vertex::Vertex;
            use remus_topology::wire::{OrientedEdge, Wire};

            let mut topo = Topology::new();
            let solid = crate::primitives::make_cylinder(&mut topo, 2.0, 3.0).unwrap();
            let bottom = solid_edges(&topo, solid)
                .unwrap()
                .into_iter()
                .find(|&id| {
                    matches!(topo.edge(id).unwrap().curve(), EdgeCurve::Circle(c) if c.center().z() == 0.0)
                })
                .unwrap();
            let edge = topo.edge(bottom).unwrap().clone();
            let EdgeCurve::Circle(circle) = edge.curve() else {
                unreachable!()
            };
            let (start, _) = edge.strict_domain().unwrap();
            let mut from = edge.start();
            let mut arcs = Vec::new();
            for i in 1..=32 {
                let a = start + TAU * f64::from(i - 1) / 32.0;
                let b = start + TAU * f64::from(i) / 32.0;
                let to = if i == 32 {
                    edge.end()
                } else {
                    topo.add_vertex(Vertex::new(circle.evaluate(b), Tolerance::new().linear))
                };
                let mut arc = Edge::new(from, to, edge.curve().clone());
                arc.set_trim(Some((a, b)));
                arcs.push(topo.add_edge(arc));
                from = to;
            }
            for id in solid_faces(&topo, solid).unwrap() {
                let wire = topo.face(id).unwrap().outer_wire();
                let mut uses = Vec::new();
                for &item in topo.wire(wire).unwrap().edges() {
                    if item.edge() != bottom {
                        uses.push(item);
                    } else if item.is_forward() {
                        uses.extend(arcs.iter().map(|&arc| OrientedEdge::new(arc, true)));
                    } else {
                        uses.extend(arcs.iter().rev().map(|&arc| OrientedEdge::new(arc, false)));
                    }
                }
                let updated = topo.add_wire(Wire::new(uses, true).unwrap());
                topo.set_face_boundary_wires(id, updated, vec![]).unwrap();
            }
            let faces = edge_to_face_map(&topo, solid).unwrap();
            // The two rulings either meet existing arc endpoints or land
            // inside two distinct arcs, even with only two spare points.
            for (x, charge) in [(0.0, 0), (0.031, 2)] {
                let view = Vec3::new(x, 1.0, -1.0).normalize().unwrap();
                for initial in [2, 67] {
                    let mut extra = initial;
                    let events =
                        cylinder_rim_events(&topo, solid, view, 0.1, &faces, &mut extra).unwrap();
                    assert_eq!(extra, initial - charge);
                    assert_eq!(
                        events.values().map(|event| event.cuts.len()).sum::<usize>(),
                        charge
                    );
                }
            }
        }

        #[test]
        fn reversed_arc_cuts_preserve_chord_bounds_and_curve_probes() {
            let circle = Circle3D::new_with_ref(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                2.0,
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let mut points = [0.3, 0.1, -0.1].map(|t| circle.evaluate(t)).to_vec();
            let mut probes = [0.2, 0.0].map(|t| circle.evaluate(t)).to_vec();
            split_rim(
                &circle,
                &rim_cuts((0.3, -0.1), 3, [TAU - 0.05, 0.04]),
                &mut points,
                &mut probes,
            );
            assert_eq!((points.len(), probes.len()), (5, 4));
            for (pair, probe) in points.windows(2).zip(probes) {
                let (a, b) = (circle.project(pair[0]), circle.project(pair[1]));
                assert!(a > b && a - b <= 0.2 + 1e-12);
                assert!((circle.evaluate(a.midpoint(b)) - probe).length() < 1e-12);
            }
        }
    }

    #[test]
    fn project_rejects_sampling_that_exceeds_work_limit() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_cylinder(&mut topo, 10.0, 10.0).unwrap();
        let (o, d, x) = oblique();
        let err = project_edges(&topo, solid, o, d, x, true, 1e-12).unwrap_err();
        assert!(
            matches!(err, crate::OperationsError::InvalidInput { .. }),
            "excessive sampling must be rejected before allocation"
        );
    }

    #[test]
    fn project_rejects_non_positive_deflection() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
        let (o, d, x) = oblique();
        assert!(matches!(
            project_edges(&topo, solid, o, d, x, true, 0.0),
            Err(crate::OperationsError::InvalidInput { .. })
        ));
    }
}
