//! Triangles, volumes and sizes of the bodies of a file.

use std::collections::HashMap;

use remus_math::aabb::Aabb3;
use remus_math::chord::DEFAULT_ANGULAR_TOL;
use remus_math::vec::Point3;
use remus_operations::measure::{solid_bounding_box, solid_volume};
use remus_operations::tessellate::{
    TriangleMesh, tessellate, tessellate_solid_grouped_with_tolerance,
};
use remus_topology::Topology;
use remus_topology::explorer::{face_vertices, solid_faces};
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;

use super::super::reader::shape::ShapeBody;
use super::{StepFaceTriangles, StepSolidSummary};
use crate::IoError;

/// Volume below which a solid counts as empty: this share of the cube of its
/// diagonal, and never less than this many cubic millimetres.
const EMPTY: f64 = 1e-12;

/// The part's diagonal over the default deflection.
const DEFLECTIONS: f64 = 500.0;

/// How the faces are to be meshed.
#[derive(Debug, Clone, Copy)]
pub(super) struct MeshRequest {
    pub(super) deflection: Option<f64>,
    pub(super) keep: bool,
}

/// All bodies of a file in numbers.
#[derive(Debug, Default)]
pub(super) struct Survey {
    pub(super) solids: Vec<StepSolidSummary>,
    pub(super) faces: usize,
    pub(super) loose_faces: usize,
    pub(super) open_edges: usize,
    pub(super) turned_faces: usize,
    pub(super) untriangulated: Vec<u64>,
    pub(super) triangles: Vec<StepFaceTriangles>,
    pub(super) bounds: Option<Aabb3>,
}

impl Survey {
    pub(super) fn volume_mm3(&self) -> f64 {
        self.solids
            .iter()
            .fold(0.0, |sum, solid| sum + solid.volume_mm3)
    }

    pub(super) fn diagonal_mm(&self) -> f64 {
        self.bounds.map_or(0.0, diagonal)
    }
}

fn diagonal(bounds: Aabb3) -> f64 {
    (bounds.max - bounds.min).length()
}

/// Whether a volume is one, for a body of this diagonal.
pub(super) fn has_volume(volume: f64, diagonal: f64) -> bool {
    volume > (diagonal.powi(3) * EMPTY).max(EMPTY)
}

/// Mesh and measure `bodies`.
pub(super) fn survey(
    topo: &Topology,
    bodies: &[ShapeBody],
    request: MeshRequest,
) -> Result<Survey, IoError> {
    let mut survey = Survey::default();
    let mut boxes = Vec::with_capacity(bodies.len());
    for body in bodies {
        let faces = solid_faces(topo, body.solid)?;
        let bounds = solid_bounding_box(topo, body.solid)?;
        survey.bounds = Some(survey.bounds.map_or(bounds, |all| all.union(bounds)));
        boxes.push((faces, bounds));
    }
    let deflection = request
        .deflection
        .filter(|deflection| deflection.is_finite() && *deflection > 0.0)
        .unwrap_or_else(|| survey.diagonal_mm() / DEFLECTIONS);
    if !(deflection.is_finite() && deflection > 0.0) {
        return Err(IoError::ParseError {
            reason: "every face lies in one point".to_string(),
        });
    }
    for (index, (body, (faces, bounds))) in bodies.iter().zip(boxes).enumerate() {
        let meshes = face_meshes(topo, body, &faces, deflection);
        if body.is_solid {
            let diagonal_mm = diagonal(bounds);
            let volume_mm3 = solid_volume(topo, body.solid, deflection)
                .map(f64::abs)
                .ok()
                .filter(|volume| volume.is_finite())
                .unwrap_or_else(|| enclosed(&meshes));
            survey.solids.push(StepSolidSummary {
                entity: body.entity,
                volume_mm3,
                diagonal_mm,
                has_volume: has_volume(volume_mm3, diagonal_mm),
                pieces: pieces(topo, body.solid)?,
            });
        } else {
            survey.loose_faces += meshes.len();
        }
        survey.faces += meshes.len();
        survey.open_edges += body.open_edges;
        survey.turned_faces += body.turned_faces;
        for (face_entity, mesh) in meshes {
            if !is_meshed(&mesh) {
                survey.untriangulated.push(face_entity);
            }
            if request.keep {
                survey.triangles.push(StepFaceTriangles {
                    face_entity,
                    body: index,
                    in_solid: body.is_solid,
                    mesh,
                });
            }
        }
    }
    Ok(survey)
}

/// Parts of a solid's outer shell that share no vertex.
fn pieces(topo: &Topology, solid: SolidId) -> Result<usize, IoError> {
    let faces = topo.shell(topo.solid(solid)?.outer_shell())?.faces();
    let mut part: Vec<usize> = (0..faces.len()).collect();
    let root = |part: &mut Vec<usize>, mut at: usize| {
        while part[at] != at {
            part[at] = part[part[at]];
            at = part[at];
        }
        at
    };
    let mut first: HashMap<VertexId, usize> = HashMap::new();
    let mut pieces = faces.len();
    for (index, &face) in faces.iter().enumerate() {
        for vertex in face_vertices(topo, face)? {
            let other = *first.entry(vertex).or_insert(index);
            let (a, b) = (root(&mut part, index), root(&mut part, other));
            if a != b {
                part[a] = b;
                pieces -= 1;
            }
        }
    }
    Ok(pieces)
}

fn is_meshed(mesh: &TriangleMesh) -> bool {
    !mesh.indices.is_empty()
        && mesh
            .positions
            .iter()
            .all(|point| point.0.iter().all(|value| value.is_finite()))
}

/// The triangles of each face the file states. One it states may have been
/// built as several, one after the other: a whole sphere is two halves here.
fn face_meshes(
    topo: &Topology,
    body: &ShapeBody,
    faces: &[FaceId],
    deflection: f64,
) -> Vec<(u64, TriangleMesh)> {
    let split = mesh_body(topo, body.solid, faces, deflection);
    let mut meshes: Vec<(u64, TriangleMesh)> = Vec::with_capacity(split.len());
    let mut last_failed = false;
    for (&entity, mesh) in body.face_entities.iter().zip(split) {
        let failed = !is_meshed(&mesh);
        match meshes.last_mut() {
            Some((previous, whole)) if *previous == entity && entity != 0 => {
                // A face one part of which failed has failed.
                if failed || last_failed {
                    *whole = TriangleMesh::default();
                } else {
                    append(whole, mesh);
                }
                last_failed |= failed;
            }
            _ => {
                meshes.push((entity, mesh));
                last_failed = failed;
            }
        }
    }
    meshes
}

fn append(whole: &mut TriangleMesh, part: TriangleMesh) {
    let first = u32::try_from(whole.positions.len()).unwrap_or(u32::MAX);
    whole.positions.extend(part.positions);
    whole.normals.extend(part.normals);
    whole.indices.extend(
        part.indices
            .into_iter()
            .map(|index| index.saturating_add(first)),
    );
}

/// Each face's own triangles. All faces are meshed at once, so that
/// neighbours share their boundary points; one that has none that way is
/// tried alone.
fn mesh_body(
    topo: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    deflection: f64,
) -> Vec<TriangleMesh> {
    let mut meshes = Vec::with_capacity(faces.len());
    let grouped =
        tessellate_solid_grouped_with_tolerance(topo, solid, deflection, DEFAULT_ANGULAR_TOL);
    if let Ok((mesh, offsets)) = grouped {
        let mut places = vec![u32::MAX; mesh.positions.len()];
        for range in offsets.windows(2) {
            let range = range[0] as usize..range[1] as usize;
            meshes.push(part_of(&mesh, &mesh.indices[range], &mut places));
        }
    }
    meshes.resize_with(faces.len(), TriangleMesh::default);
    for (mesh, &face) in meshes.iter_mut().zip(faces) {
        if !is_meshed(mesh) {
            *mesh = tessellate(topo, face, deflection).unwrap_or_default();
        }
    }
    meshes
}

/// The triangles `indices` names, with only the points they use. `places` is
/// all `u32::MAX`, and is left so.
fn part_of(mesh: &TriangleMesh, indices: &[u32], places: &mut [u32]) -> TriangleMesh {
    let mut part = TriangleMesh::default();
    part.indices.reserve(indices.len());
    let mut used = Vec::new();
    for &index in indices {
        let place = &mut places[index as usize];
        if *place == u32::MAX {
            *place = u32::try_from(part.positions.len()).unwrap_or(u32::MAX);
            part.positions.push(mesh.positions[index as usize]);
            part.normals.push(mesh.normals[index as usize]);
            used.push(index);
        }
        part.indices.push(*place);
    }
    for index in used {
        places[index as usize] = u32::MAX;
    }
    part
}

/// What triangles enclose, for a solid nothing else can measure.
fn enclosed(meshes: &[(u64, TriangleMesh)]) -> f64 {
    let Some(about) = meshes
        .iter()
        .find_map(|(_, mesh)| mesh.positions.first().copied())
    else {
        return 0.0;
    };
    let mut six = 0.0;
    for (_, mesh) in meshes {
        for triangle in mesh.indices.chunks_exact(3) {
            let [a, b, c] = [triangle[0], triangle[1], triangle[2]]
                .map(|index| -> Point3 { mesh.positions[index as usize] })
                .map(|point| point - about);
            six += a.dot(b.cross(c));
        }
    }
    (six / 6.0).abs()
}
