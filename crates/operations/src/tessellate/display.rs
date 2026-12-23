//! Face-local shading and topology for native solid viewers.

use remus_math::chord::DEFAULT_ANGULAR_TOL;
use remus_math::det_hash::DetHashMap;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::FaceSurface;
use remus_topology::{EdgeId, FaceId, SolidId, Topology, explorer};

use super::surface_normal::FaceCharts;
use super::{
    TriangleMesh, edge_sampling, is_watertight, mesh_ops, tessellate_solid_grouped_positions,
};
use crate::OperationsError;

#[cfg(test)]
mod tests;

/// Native display geometry for a closed solid.
#[derive(Clone, Debug)]
pub struct SolidDisplay {
    /// Face-local positions, outward unit normals and CCW triangle indices,
    /// in [solid face order](explorer::solid_faces).
    pub faces: Vec<TriangleMesh>,
    /// Edges shared by distinct faces, including tangent joins and splits.
    pub edges: Vec<DisplayEdge>,
    /// Each non-collapsed edge used twice by one face, sampled once.
    pub seams: Vec<Vec<Point3>>,
}

/// One non-seam boundary, with the two uses of its topological edge.
#[derive(Clone, Debug)]
pub struct DisplayEdge {
    /// Samples in the edge's stored direction. Closed curves repeat the start.
    pub points: Vec<Point3>,
    /// Indices into [the face list](SolidDisplay::faces).
    pub faces: [u32; 2],
    /// Minimum and maximum turn over the samples in radians, positive
    /// for convex joins and negative for concave joins.
    pub turn: [f64; 2],
    /// Both faces lie on one geometric support.
    pub split: bool,
}

// Bound aggregate output in addition to the native per-edge and grid limits.
const MAX_POINTS: usize = 1_000_000;
const MAX_TRIANGLES: usize = 2_000_000;

fn unsupported(reason: &str) -> OperationsError {
    OperationsError::Unsupported {
        operation: "solid_display",
        reason: reason.into(),
    }
}

/// Mesh an oriented manifold solid and report its edges for display.
///
/// Accepts planes, cylinders, cones and spheres bounded by lines and circles.
/// `tolerance` is a positive finite linear deflection in model units. Both
/// meshing and edge sampling use [the default angular cap](DEFAULT_ANGULAR_TOL).
/// A cone apex is duplicated per incident triangle for directional shading.
///
/// # Errors
///
/// Refuses unsupported geometry, invalid topology, unresolved normals or
/// turns, inconsistent winding, and meshes exceeding the native sampling
/// limits, one million polyline points or two million triangles.
pub fn solid_display(
    topo: &Topology,
    solid: SolidId,
    tolerance: f64,
) -> Result<SolidDisplay, OperationsError> {
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return Err(OperationsError::InvalidInput {
            reason: "display tolerance must be positive and finite".into(),
        });
    }
    let ids = explorer::solid_faces(topo, solid)?;
    let charts = FaceCharts::default();
    let mut face_indices = DetHashMap::default();
    for (i, &id) in ids.iter().enumerate() {
        let face = topo.face(id)?;
        if !matches!(
            face.surface(),
            FaceSurface::Plane { .. }
                | FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
        ) {
            return Err(unsupported("expected a plane, cylinder, cone or sphere"));
        }
        let index = u32::try_from(i).map_err(|_| unsupported("too many faces"))?;
        face_indices.insert(id, index);
    }
    let uses = oriented_uses(topo, &ids)?;
    let mut edges = Vec::new();
    let mut seams = Vec::new();
    let mut remaining = MAX_POINTS;
    for id in explorer::solid_edges(topo, solid)? {
        let edge = topo.edge(id)?;
        if !matches!(edge.curve(), EdgeCurve::Line | EdgeCurve::Circle(_)) {
            return Err(unsupported("expected a line or circle edge"));
        }
        let points = edge_sampling::sample_edge(topo, edge, tolerance, DEFAULT_ANGULAR_TOL, false)?;
        if let EdgeCurve::Circle(circle) = edge.curve() {
            // Detect under-resolved samples even when 1 - tolerance/r
            // rounded to 1 in the segment count.
            let (start, end) = edge_sampling::circle_param_range(edge)?;
            let step = (end - start).abs() / (points.len() - 1) as f64;
            let sag = circle.radius() * (2.0 * (step * 0.25).sin().powi(2));
            // The sampler snaps both ends to topology vertices. On each
            // chord that moves the interpolant by at most the larger end
            // displacement, including tangential and axial components.
            let offsets = [
                (points[0] - circle.evaluate(start)).length(),
                (points[points.len() - 1] - circle.evaluate(end)).length(),
            ];
            if !sag.is_finite()
                || offsets
                    .iter()
                    .any(|d| !d.is_finite() || sag + d > tolerance)
            {
                return Err(unsupported("circle sampling cannot meet display tolerance"));
            }
        } else if points[0] == points[1] {
            continue;
        }
        remaining = remaining
            .checked_sub(points.len())
            .ok_or_else(|| unsupported("display edge sample budget exceeded"))?;
        let Some(&[first, second]) = uses.get(&id).map(Vec::as_slice) else {
            return Err(OperationsError::NonManifoldResult);
        };
        let (a, b) = (first.0, second.0);
        if a == b {
            seams.push(points);
            continue;
        }
        let turn = turns(topo, &charts, edge, [first, second], &points)?;
        let split = turn[1].abs() <= Tolerance::new().angular
            && turn[0].abs() <= Tolerance::new().angular
            && !mesh_ops::is_wireframe_edge(topo, &[a, b])?;
        edges.push(DisplayEdge {
            points,
            faces: [face_indices[&a], face_indices[&b]],
            turn,
            split,
        });
    }

    let (grouped, declined) = super::with_triangle_allowance(MAX_TRIANGLES, || {
        tessellate_solid_grouped_positions(topo, solid, tolerance, DEFAULT_ANGULAR_TOL)
    });
    let (mesh, offsets) = grouped?;
    if declined || mesh.indices.len() / 3 > MAX_TRIANGLES {
        return Err(unsupported("display triangle budget exceeded"));
    }
    if !is_watertight(&mesh) {
        return Err(OperationsError::NonManifoldResult);
    }
    let mut faces = Vec::with_capacity(ids.len());
    for (&face, range) in ids.iter().zip(offsets.windows(2)) {
        let indices = &mesh.indices[range[0] as usize..range[1] as usize];
        faces.push(local_mesh(topo, &charts, face, &mesh.positions, indices)?);
    }
    Ok(SolidDisplay {
        faces,
        edges,
        seams,
    })
}

fn normal(
    topo: &Topology,
    charts: &FaceCharts,
    face: FaceId,
    point: Point3,
) -> Result<Vec3, OperationsError> {
    // A cone's projection gives atan2(0, 0) at the apex. It has no
    // distinguished longitude there. Only triangle corners with a
    // known incident ruling (handled in local_mesh) may shade a tip.
    if matches!(topo.face(face)?.surface(), FaceSurface::Cone(c) if point == c.apex()) {
        return Err(unsupported("cone tip has no unique edge normal"));
    }
    charts
        .normal(topo, face, point)
        .ok_or_else(|| unsupported("undefined display normal"))
}

type EdgeUses = DetHashMap<EdgeId, Vec<(FaceId, bool)>>;

// A boundary runs with the face on the left when viewed from outside.
// Planar holes may be stored with either winding, even on a reversed cap.
// Qualify each loop once, independently of its neighbours.
fn oriented_uses(topo: &Topology, faces: &[FaceId]) -> Result<EdgeUses, OperationsError> {
    let mut uses = EdgeUses::default();
    for &id in faces {
        let face = topo.face(id)?;
        let outer = face.outer_wire();
        for wire in std::iter::once(outer).chain(face.inner_wires().iter().copied()) {
            let reverse = if let Some(outward) = face.effective_plane_normal() {
                let (winding, _) = remus_topology::builder::wire_plane(topo, wire)?;
                let alignment = winding.dot(outward);
                if !alignment.is_finite() || alignment.abs() < 1. - Tolerance::new().relative {
                    return Err(unsupported("indeterminate planar winding"));
                }
                (alignment < 0.) != (wire != outer)
            } else {
                face.is_reversed()
            };
            for oe in topo.wire(wire)?.edges() {
                uses.entry(oe.edge())
                    .or_default()
                    .push((id, oe.is_forward() != reverse));
            }
        }
    }
    Ok(uses)
}

fn turns(
    topo: &Topology,
    charts: &FaceCharts,
    edge: &Edge,
    [(a, forward), (b, other)]: [(FaceId, bool); 2],
    points: &[Point3],
) -> Result<[f64; 2], OperationsError> {
    let mut low = f64::INFINITY;
    let mut high = f64::NEG_INFINITY;
    let angular = Tolerance::new().angular;
    let (start, end) = edge_sampling::edge_param_span(topo, edge)?;
    let step = (end - start) / (points.len() - 1) as f64;
    for (i, &p) in points.iter().enumerate() {
        let na = normal(topo, charts, a, p)?;
        let nb = normal(topo, charts, b, p)?;
        let cross = na.cross(nb);
        let dot = na.dot(nb);
        let angle = if cross.length() <= angular && dot > 0. {
            0.
        } else {
            if forward == other {
                return Err(unsupported("inconsistent boundary directions"));
            }
            let tangent = match edge.curve() {
                EdgeCurve::Line => (points[1] - points[0]).normalize()?,
                EdgeCurve::Circle(circle) => {
                    // Match sample_circle_uniform, including descending trims.
                    let t = if i + 1 == points.len() {
                        end
                    } else {
                        start + i as f64 * step
                    };
                    circle.tangent(t) * step.signum()
                }
                EdgeCurve::Ellipse(_)
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Parabola(_)
                | EdgeCurve::Hyperbola(_) => {
                    return Err(unsupported("expected a line or circle edge"));
                }
            };
            // Swapping faces reverses both the cross and the traversal.
            let signed = cross.dot(if forward { tangent } else { -tangent });
            if !signed.is_finite() || signed.abs() <= angular {
                return Err(unsupported("indeterminate edge turn"));
            }
            signed.atan2(dot)
        };
        low = low.min(angle);
        high = high.max(angle);
    }
    if low < 0. && high > 0. {
        return Err(unsupported("edge turn changes sign"));
    }
    Ok([low, high])
}

fn local_mesh(
    topo: &Topology,
    charts: &FaceCharts,
    face: FaceId,
    positions: &[Point3],
    indices: &[u32],
) -> Result<TriangleMesh, OperationsError> {
    if indices.is_empty() {
        return Err(unsupported("empty display face"));
    }
    let surface = topo.face(face)?.surface();
    let mut mesh = TriangleMesh::default();
    let mut local = DetHashMap::default();
    for tri in indices.chunks_exact(3) {
        let [a, b, c] = [tri[0], tri[1], tri[2]].map(|i| positions[i as usize]);
        let winding = (b - a).cross(c - a);
        for (k, &index) in tri.iter().enumerate() {
            let p = positions[index as usize];
            let apex = matches!(surface, FaceSurface::Cone(cone) if p == cone.apex());
            let vertex = if let Some(&existing) = local.get(&index) {
                existing
            } else {
                // Each apex copy gets the normal along the cone ruling
                // through the longitude of the opposite chord's midpoint.
                let sample = if apex {
                    let u = positions[tri[(k + 1) % 3] as usize];
                    let v = positions[tri[(k + 2) % 3] as usize];
                    u + (v - u) * 0.5
                } else {
                    p
                };
                let n = normal(topo, charts, face, sample)?;
                let next = u32::try_from(mesh.positions.len())
                    .map_err(|_| unsupported("too many display vertices"))?;
                mesh.positions.push(p);
                mesh.normals.push(n);
                if !apex {
                    local.insert(index, next);
                }
                next
            };
            let dot = winding.dot(mesh.normals[vertex as usize]);
            if !dot.is_finite() || dot <= 0.0 {
                return Err(unsupported("inconsistent display triangle orientation"));
            }
            mesh.indices.push(vertex);
        }
    }
    Ok(mesh)
}
