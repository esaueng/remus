// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Edge analysis — vertex-curve deviation, degeneracy, arc length.

use remus_math::tolerance::Tolerance;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;

use crate::HealError;
use crate::status::Status;

/// Number of sample points used to approximate arc length.
const ARC_LENGTH_SAMPLES: usize = 16;

/// Result of analyzing a single edge.
#[derive(Debug, Clone)]
pub struct EdgeAnalysis {
    /// Whether the edge has a 3D curve (non-Line variants always do).
    pub has_curve_3d: bool,
    /// Whether the edge is degenerate (start == end vertex and zero-length curve).
    pub is_degenerate: bool,
    /// Distance from the edge's 3D curve start to the start vertex position.
    pub vertex_start_deviation: f64,
    /// Distance from the edge's 3D curve end to the end vertex position.
    pub vertex_end_deviation: f64,
    /// Approximate arc length computed by chord-length summation.
    pub curve_length_approx: f64,
    /// Outcome status flags.
    pub status: Status,
}

/// Returns `true` if the edge has stored 3D curve geometry.
///
/// `Line` edges derive geometry from their vertices, so this returns
/// `false` for them. All other variants (`NurbsCurve`, `Circle`,
/// `Ellipse`) carry explicit geometry.
///
/// # Errors
///
/// Returns [`HealError`] if the edge ID is invalid.
pub fn has_curve_3d(topo: &Topology, edge_id: EdgeId) -> Result<bool, HealError> {
    let edge = topo.edge(edge_id)?;
    Ok(!matches!(
        edge.curve(),
        remus_topology::edge::EdgeCurve::Line
    ))
}

/// Returns `true` if a pcurve exists for the given edge on the given face.
///
/// # Errors
///
/// Returns [`HealError`] if the edge or face ID is invalid.
pub fn has_pcurve(
    topo: &Topology,
    edge_id: EdgeId,
    face_id: remus_topology::face::FaceId,
) -> Result<bool, HealError> {
    // Validate that both entities exist.
    let _ = topo.edge(edge_id)?;
    let _ = topo.face(face_id)?;
    Ok(topo.has_pcurve(edge_id, face_id)?)
}

/// Returns `true` if the edge is a seam edge on the given face.
///
/// A seam edge appears both forward and reverse in the same face's wires.
///
/// # Errors
///
/// Returns [`HealError`] if entity lookups fail.
pub fn is_seam(
    topo: &Topology,
    edge_id: EdgeId,
    face_id: remus_topology::face::FaceId,
) -> Result<bool, HealError> {
    let face = topo.face(face_id)?;
    let mut forward_count = 0u32;
    let mut reverse_count = 0u32;

    let wire_ids: Vec<_> = std::iter::once(face.outer_wire())
        .chain(face.inner_wires().iter().copied())
        .collect();

    for wid in wire_ids {
        let wire = topo.wire(wid)?;
        for oe in wire.edges() {
            if oe.edge() == edge_id {
                if oe.is_forward() {
                    forward_count += 1;
                } else {
                    reverse_count += 1;
                }
            }
        }
    }

    Ok(forward_count > 0 && reverse_count > 0)
}

/// Computes the deviation between vertex positions and the curve endpoints.
///
/// Returns `(start_deviation, end_deviation)` as Euclidean distances.
///
/// # Errors
///
/// Returns [`HealError`] if entity lookups fail.
pub fn vertex_curve_deviation(topo: &Topology, edge_id: EdgeId) -> Result<(f64, f64), HealError> {
    let edge = topo.edge(edge_id)?;
    let start_pos = topo.vertex(edge.start())?.point();
    let end_pos = topo.vertex(edge.end())?.point();

    let (t_min, t_max) = edge
        .strict_domain()
        .map_err(crate::error::analysis_edge_domain)?;
    let curve_start = edge
        .curve()
        .evaluate_with_endpoints(t_min, start_pos, end_pos);
    let curve_end = edge
        .curve()
        .evaluate_with_endpoints(t_max, start_pos, end_pos);

    Ok((
        (curve_start - start_pos).length(),
        (curve_end - end_pos).length(),
    ))
}

/// Approximate the arc length of an edge by chord-length summation.
fn approx_arc_length(topo: &Topology, edge_id: EdgeId) -> Result<f64, HealError> {
    let edge = topo.edge(edge_id)?;
    let start_pos = topo.vertex(edge.start())?.point();
    let end_pos = topo.vertex(edge.end())?.point();
    let (t_min, t_max) = edge
        .strict_domain()
        .map_err(crate::error::analysis_edge_domain)?;

    let mut length = 0.0;
    let mut prev = edge
        .curve()
        .evaluate_with_endpoints(t_min, start_pos, end_pos);
    for i in 1..=ARC_LENGTH_SAMPLES {
        let t = t_min + (t_max - t_min) * (i as f64 / ARC_LENGTH_SAMPLES as f64);
        let pt = edge.curve().evaluate_with_endpoints(t, start_pos, end_pos);
        length += (pt - prev).length();
        prev = pt;
    }
    Ok(length)
}

/// Perform a full analysis of the given edge.
///
/// # Errors
///
/// Returns [`HealError`] if entity lookups fail.
pub fn analyze_edge(
    topo: &Topology,
    edge_id: EdgeId,
    tolerance: &Tolerance,
) -> Result<EdgeAnalysis, HealError> {
    let has_3d = has_curve_3d(topo, edge_id)?;
    let (start_dev, end_dev) = vertex_curve_deviation(topo, edge_id)?;
    let arc_len = approx_arc_length(topo, edge_id)?;

    let edge = topo.edge(edge_id)?;
    let is_degenerate = edge.is_closed() && arc_len < tolerance.linear;

    let mut status = Status::OK;
    if start_dev > tolerance.linear || end_dev > tolerance.linear {
        status = status.merge(Status::DONE1);
    }
    if is_degenerate {
        status = status.merge(Status::DONE2);
    }

    Ok(EdgeAnalysis {
        has_curve_3d: has_3d,
        is_degenerate,
        vertex_start_deviation: start_dev,
        vertex_end_deviation: end_dev,
        curve_length_approx: arc_len,
        status,
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use remus_math::curves::Circle3D;
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::Topology;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::vertex::Vertex;

    use super::*;

    #[test]
    fn analysis_uses_reversed_major_authority_and_refuses_a_missing_range() {
        let mut topo = Topology::new();
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
        let range = (5.5, 0.5);
        let start = topo.add_vertex(Vertex::new(circle.evaluate(range.0), 1e-7));
        let end = topo.add_vertex(Vertex::new(circle.evaluate(range.1), 1e-7));
        let mut edge = Edge::new(start, end, EdgeCurve::Circle(circle));
        edge.set_trim(Some(range));
        let edge_id = topo.add_edge(edge);

        let analysis = analyze_edge(&topo, edge_id, &Tolerance::new()).unwrap();
        assert!(analysis.vertex_start_deviation < 1e-12);
        assert!(analysis.vertex_end_deviation < 1e-12);
        assert!(
            analysis.curve_length_approx > 4.9,
            "the reversed major branch must not collapse to its short complement: {}",
            analysis.curve_length_approx
        );

        topo.edge_mut(edge_id).unwrap().set_trim(None);
        let error = analyze_edge(&topo, edge_id, &Tolerance::new()).unwrap_err();
        assert!(matches!(error, HealError::AnalysisFailed(_)));
        assert!(
            error
                .to_string()
                .contains("no authoritative parameter range")
        );
    }
}
