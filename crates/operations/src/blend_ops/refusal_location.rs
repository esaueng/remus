//! Where a blend refusal happened, read from the input solid.
//!
//! A fillet or chamfer refusal names the vertex, edge or face it stopped at
//! by handle (`unsupported vertex blend at Id(25)`). A caller that did not
//! build the solid by hand, an AI agent above all, cannot tell which corner
//! that is. [`locate_blend_refusal`] reads each entity a refusal names back
//! from the input solid: a vertex's position and the edges meeting there, an
//! edge's ends and middle, a face's surface kind, box and (for a plane) its
//! outward normal.
//!
//! Only entities that are still part of the input solid are located. A
//! refused blend leaves its input as it was, but a refusal raised inside an
//! intermediate body can name an entity the rollback removed, or whose slot
//! now holds something else; those are left out rather than guessed at.

use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;

use crate::OperationsError;
use remus_blend::BlendError;

/// The most edges of an [`BlendError::EdgesNotBlended`] refusal located.
const MAX_EDGES: usize = 8;

/// One entity a blend refusal names, read from the input solid.
#[derive(Clone, Debug, PartialEq)]
pub enum RefusalSite {
    /// A vertex: where the blend's stripes meet, or a corner it stopped at.
    Vertex {
        /// The vertex the refusal names.
        vertex: VertexId,
        /// Its position.
        position: Point3,
        /// The input solid's edges that end at it, in solid edge order.
        edges: Vec<EdgeId>,
    },
    /// An edge: the one the blend was walking or could not blend.
    Edge {
        /// The edge the refusal names.
        edge: EdgeId,
        /// Its curve kind (`line`, `circle`, ...).
        curve: &'static str,
        /// Its start vertex's position.
        start: Point3,
        /// Its end vertex's position.
        end: Point3,
        /// The point halfway along its stored parameter range; `None` for an
        /// edge other than a line that stores no trim.
        middle: Option<Point3>,
    },
    /// A face: the support the blend could not trim or run on.
    Face {
        /// The face the refusal names.
        face: FaceId,
        /// Its surface kind (`plane`, `cylinder`, ...).
        surface: &'static str,
        /// The box of its boundary vertices.
        min: Point3,
        /// The box of its boundary vertices.
        max: Point3,
        /// A plane's outward normal; `None` on curved faces.
        normal: Option<Vec3>,
    },
}

/// The entities `error` names, located on `solid`.
///
/// Returns them in the order the refusal names them (a cliff's edge before
/// its face, a setback's edge before its vertex). A refusal that names no
/// entity, or only entities no longer in `solid`, returns an empty list.
///
/// # Errors
///
/// Returns an error if `solid`'s own topology cannot be read.
pub fn locate_blend_refusal(
    topo: &Topology,
    solid: SolidId,
    error: &OperationsError,
) -> Result<Vec<RefusalSite>, OperationsError> {
    let OperationsError::Blend(error) = error else {
        return Ok(Vec::new());
    };
    let (vertices, edges, faces) = named_entities(error);
    if vertices.is_empty() && edges.is_empty() && faces.is_empty() {
        return Ok(Vec::new());
    }
    let solid_vertices = solid_vertices(topo, solid)?;
    let solid_edge_list = solid_edges(topo, solid)?;
    let solid_face_list = solid_faces(topo, solid)?;

    let mut sites = Vec::new();
    // The input solid's edges first, then the limit: an edge of another
    // solid never crowds out one this solid holds.
    for edge in edges
        .into_iter()
        .filter(|edge| solid_edge_list.contains(edge))
        .take(MAX_EDGES)
    {
        sites.push(edge_site(topo, edge)?);
    }
    for face in faces {
        if solid_face_list.contains(&face) {
            sites.push(face_site(topo, face)?);
        }
    }
    for vertex in vertices {
        if solid_vertices.contains(&vertex) {
            sites.push(vertex_site(topo, vertex, &solid_edge_list)?);
        }
    }
    Ok(sites)
}

/// The vertices, edges and faces a blend refusal names.
fn named_entities(error: &BlendError) -> (Vec<VertexId>, Vec<EdgeId>, Vec<FaceId>) {
    match error {
        BlendError::UnsupportedVertexBlend { vertex, .. }
        | BlendError::CornerFailure { vertex }
        | BlendError::UnsupportedSetbackCorner { vertex, .. } => (vec![*vertex], vec![], vec![]),
        BlendError::SetbackMismatch { edge, vertex, .. } => (vec![*vertex], vec![*edge], vec![]),
        BlendError::StartSolutionFailure { edge, .. }
        | BlendError::WalkingFailure { edge, .. }
        | BlendError::RadiusTooLarge { edge, .. }
        | BlendError::UnsupportedSeamCrossing { edge }
        | BlendError::UnsupportedVariableSupport { edge, .. } => (vec![], vec![*edge], vec![]),
        BlendError::CliffEncountered { edge, face, .. } => (vec![], vec![*edge], vec![*face]),
        BlendError::TrimmingFailure { face } | BlendError::UnsupportedSurface { face, .. } => {
            (vec![], vec![], vec![*face])
        }
        BlendError::EdgesNotBlended { edges, .. } => (vec![], edges.clone(), vec![]),
        BlendError::InvalidInput { .. }
        | BlendError::TwistedSurface { .. }
        | BlendError::UnsupportedFaceFaceBlend { .. }
        | BlendError::UnrecordedCorner { .. }
        | BlendError::Topology(_)
        | BlendError::Math(_) => (vec![], vec![], vec![]),
    }
}

fn vertex_site(
    topo: &Topology,
    vertex: VertexId,
    solid_edges: &[EdgeId],
) -> Result<RefusalSite, OperationsError> {
    let position = topo.vertex(vertex)?.point();
    let mut edges = Vec::new();
    for &edge in solid_edges {
        let data = topo.edge(edge)?;
        if data.start() == vertex || data.end() == vertex {
            edges.push(edge);
        }
    }
    Ok(RefusalSite::Vertex {
        vertex,
        position,
        edges,
    })
}

fn edge_site(topo: &Topology, edge: EdgeId) -> Result<RefusalSite, OperationsError> {
    let data = topo.edge(edge)?;
    let start = topo.vertex(data.start())?.point();
    let end = topo.vertex(data.end())?.point();
    let middle = data.strict_domain().ok().map(|(t0, t1)| {
        data.curve()
            .evaluate_with_endpoints(0.5 * (t0 + t1), start, end)
    });
    Ok(RefusalSite::Edge {
        edge,
        curve: data.curve().type_tag(),
        start,
        end,
        middle,
    })
}

fn face_site(topo: &Topology, face: FaceId) -> Result<RefusalSite, OperationsError> {
    let surface = topo.face(face)?.surface();
    let kind = surface.type_tag();
    let planar = surface.is_planar();
    let bounds = crate::measure::face_set_vertex_bounding_box(topo, &[face])?;
    let normal = if planar {
        let centre = Point3::new(
            0.5 * (bounds.min.x() + bounds.max.x()),
            0.5 * (bounds.min.y() + bounds.max.y()),
            0.5 * (bounds.min.z() + bounds.max.z()),
        );
        crate::query::effective_face_normal(topo, face, centre)
    } else {
        None
    };
    Ok(RefusalSite::Face {
        face,
        surface: kind,
        min: bounds.min,
        max: bounds.max,
        normal,
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use super::*;
    use crate::primitives::make_box;
    use remus_math::curves::Circle3D;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::vertex::Vertex;

    #[test]
    fn locates_a_vertex_with_the_edges_meeting_there() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();
        let vertex = solid_vertices(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|&v| topo.vertex(v).unwrap().point() == Point3::new(2.0, 3.0, 4.0))
            .unwrap();
        let error =
            OperationsError::Blend(BlendError::UnsupportedVertexBlend { vertex, stripes: 2 });
        let sites = locate_blend_refusal(&topo, solid, &error).unwrap();
        let [
            RefusalSite::Vertex {
                position, edges, ..
            },
        ] = sites.as_slice()
        else {
            panic!("one vertex site, got {sites:?}");
        };
        assert_eq!(*position, Point3::new(2.0, 3.0, 4.0));
        assert_eq!(edges.len(), 3, "a box corner joins three edges");
        for &edge in edges {
            let data = topo.edge(edge).unwrap();
            assert!(data.start() == vertex || data.end() == vertex);
        }
    }

    #[test]
    fn locates_a_plane_face_with_its_outward_normal() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();
        let top = solid_faces(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|&f| {
                let b = crate::measure::face_set_vertex_bounding_box(&topo, &[f]).unwrap();
                (b.min.z() - 4.0).abs() < 1e-12 && (b.max.z() - 4.0).abs() < 1e-12
            })
            .unwrap();
        let error = OperationsError::Blend(BlendError::TrimmingFailure { face: top });
        let sites = locate_blend_refusal(&topo, solid, &error).unwrap();
        let [
            RefusalSite::Face {
                surface,
                min,
                max,
                normal,
                ..
            },
        ] = sites.as_slice()
        else {
            panic!("one face site, got {sites:?}");
        };
        assert_eq!(*surface, "plane");
        assert_eq!(*min, Point3::new(0.0, 0.0, 4.0));
        assert_eq!(*max, Point3::new(2.0, 3.0, 4.0));
        let normal = normal.expect("a plane has a normal");
        assert!((normal.z() - 1.0).abs() < 1e-12, "top faces up: {normal:?}");
    }

    #[test]
    fn locates_an_edge_by_its_ends_and_middle() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();
        let edge = solid_edges(&topo, solid).unwrap()[0];
        let error = OperationsError::Blend(BlendError::RadiusTooLarge {
            edge,
            max_radius: 1.0,
        });
        let sites = locate_blend_refusal(&topo, solid, &error).unwrap();
        let [
            RefusalSite::Edge {
                curve,
                start,
                end,
                middle,
                ..
            },
        ] = sites.as_slice()
        else {
            panic!("one edge site, got {sites:?}");
        };
        assert_eq!(*curve, "line");
        let mid = Point3::new(
            0.5 * (start.x() + end.x()),
            0.5 * (start.y() + end.y()),
            0.5 * (start.z() + end.z()),
        );
        let middle = middle.expect("a line has a middle");
        assert!((middle - mid).length() < 1e-12);
    }

    #[test]
    fn an_edge_without_a_stored_range_has_no_middle() {
        let mut topo = Topology::new();
        let circle =
            Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 2.0).unwrap();
        let start = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1.0e-7));
        let end = topo.add_vertex(Vertex::new(circle.evaluate(1.0), 1.0e-7));
        let mut arc = Edge::new(start, end, EdgeCurve::Circle(circle.clone()));
        let untrimmed = topo.add_edge(arc.clone());
        let RefusalSite::Edge { curve, middle, .. } = edge_site(&topo, untrimmed).unwrap() else {
            panic!("an edge site");
        };
        assert_eq!(curve, "circle");
        assert!(middle.is_none());

        arc.set_trim(Some((0.0, 1.0)));
        let trimmed = topo.add_edge(arc);
        let RefusalSite::Edge { middle, .. } = edge_site(&topo, trimmed).unwrap() else {
            panic!("an edge site");
        };
        let middle = middle.expect("a trimmed arc has a middle");
        assert!((middle - circle.evaluate(0.5)).length() < 1e-12);
    }

    #[test]
    fn leaves_out_entities_of_another_solid() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        let other = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        let vertex = solid_vertices(&topo, other).unwrap()[0];
        let face = solid_faces(&topo, other).unwrap()[0];
        for error in [
            BlendError::UnsupportedVertexBlend { vertex, stripes: 2 },
            BlendError::TrimmingFailure { face },
        ] {
            let sites = locate_blend_refusal(&topo, solid, &OperationsError::Blend(error)).unwrap();
            assert!(sites.is_empty(), "{sites:?}");
        }
        // Edges of another solid ahead of the limit leave this solid's edge
        // located.
        let mut named = solid_edges(&topo, other).unwrap()[..MAX_EDGES].to_vec();
        let own = solid_edges(&topo, solid).unwrap()[0];
        named.push(own);
        let error = OperationsError::Blend(BlendError::EdgesNotBlended {
            edges: named,
            reason: String::new(),
        });
        let sites = locate_blend_refusal(&topo, solid, &error).unwrap();
        assert!(
            matches!(sites.as_slice(), [RefusalSite::Edge { edge, .. }] if *edge == own),
            "{sites:?}"
        );
        let unnamed = OperationsError::Blend(BlendError::TwistedSurface { stripe_idx: 0 });
        assert!(
            locate_blend_refusal(&topo, solid, &unnamed)
                .unwrap()
                .is_empty()
        );
    }
}
