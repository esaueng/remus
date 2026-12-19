// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Edge projection with hidden-line removal (HLR).
//!
//! Projects a solid's edges onto a view plane and splits each edge into visible
//! and hidden polylines. Visibility is sampled along the drawing curves. The
//! occlusion probe tests for adjacent solid material and casts toward the
//! camera against trimmed cylindrical walls.

use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::solid::SolidId;

use crate::tessellate::edge_sampling::{edge_sample_count, sample_curved_edge_with_midpoints};
use crate::tessellate::is_wireframe_edge;
use occlusion::Occlusion;

mod occlusion;
mod silhouette;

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
    let line_budget = (MAX_PROJECT_EDGE_SAMPLE_POINTS - sample_points) / straight_edges.max(1);
    let edge_faces = remus_topology::explorer::edge_to_face_map(topo, solid)?;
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
            let fitted_faces = if matches!(edge.curve(), EdgeCurve::NurbsCurve(_)) {
                faces
            } else {
                &[]
            };
            let hidden = midpoints
                .into_iter()
                .map(|point| occlusion.is_hidden_from_fitted_edge(point, fitted_faces))
                .collect::<Result<Vec<_>, _>>()?;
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
