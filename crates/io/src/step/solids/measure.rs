//! Triangles, volumes and sizes of the bodies of a file.

use std::collections::{HashMap, HashSet};

use remus_math::aabb::Aabb3;
use remus_math::chord::DEFAULT_ANGULAR_TOL;
use remus_operations::OperationsError;
use remus_operations::measure::{Encloses, VolumeTotal, enclosed_by_triangles, solid_bounding_box};
use remus_operations::tessellate::{
    TriangleMesh, tessellate, tessellate_solid_grouped_with_tolerance,
};
use remus_topology::Topology;
use remus_topology::explorer::{face_vertices, solid_faces};
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;

use super::super::reader::shape::ShapeBody;
use super::super::reader::solid_audit::OffFaces;
use super::{StepFaceTriangles, StepSolidSummary};
use crate::IoError;

/// Volume below which a solid counts as empty: this share of the cube of its
/// diagonal, and never less than this many cubic millimetres.
const EMPTY: f64 = 1e-12;

/// How near an integrated volume comes to the true one, as a share of it.
const SAME: f64 = 1e-6;

/// The part's diagonal over the default deflection.
const DEFLECTIONS: f64 = 500.0;

/// A reading of a solid's volume from its faces themselves. Held as a
/// pointer that only the options asking for it name, so that a program that
/// never does is linked without the integration behind it.
pub(super) type ExactVolume = fn(&Topology, SolidId, f64) -> Result<f64, OperationsError>;

/// How the faces are to be meshed and the solids measured.
#[derive(Debug, Clone, Copy)]
pub(super) struct MeshRequest {
    pub(super) deflection: Option<f64>,
    pub(super) keep: bool,
    pub(super) exact_volume: Option<ExactVolume>,
}

/// All bodies of a file in numbers.
#[derive(Debug, Default)]
pub(super) struct Survey {
    pub(super) solids: Vec<StepSolidSummary>,
    pub(super) faces: usize,
    pub(super) loose_faces: usize,
    pub(super) open_edges: usize,
    pub(super) turned_faces: usize,
    pub(super) off_faces: OffFaces,
    pub(super) untriangulated: Vec<u64>,
    pub(super) triangles: Vec<StepFaceTriangles>,
    pub(super) bounds: Option<Aabb3>,
}

impl Survey {
    /// What all solids enclose together.
    pub(super) fn volume(&self) -> VolumeTotal {
        let mut total = VolumeTotal::default();
        for solid in &self.solids {
            total.add(solid.volume_mm3, solid.volume_error_mm3);
        }
        total
    }

    pub(super) fn diagonal_mm(&self) -> f64 {
        self.bounds.map_or(0.0, diagonal)
    }
}

fn diagonal(bounds: Aabb3) -> f64 {
    (bounds.max - bounds.min).length()
}

/// The volume at which a body of this diagonal encloses something.
fn least_volume(diagonal: f64) -> f64 {
    (diagonal.powi(3) * EMPTY).max(EMPTY)
}

/// The volume of a solid.
#[derive(Debug, Clone, Copy)]
pub(super) struct SolidVolume {
    pub(super) volume: f64,
    /// How far that may be off.
    pub(super) error: f64,
    /// Whether it is more than [`least_volume`], if that can be told.
    is_one: Option<bool>,
    /// Whether the triangles look into it, all in all.
    is_inside_out: bool,
}

/// The volume of a solid from its faces, or from their triangles where that
/// is not asked for or does not come off. Whether it is one is always read
/// from the triangles, so that it does not depend on what was asked for.
fn volume(
    topo: &Topology,
    solid: SolidId,
    faces: &[(FaceId, TriangleMesh)],
    (deflection, diagonal): (f64, f64),
    exact: Option<ExactVolume>,
) -> Result<SolidVolume, IoError> {
    let least = least_volume(diagonal);
    let faces = faces.iter().map(|(face, mesh)| (*face, mesh));
    let read = enclosed_by_triangles(topo, faces, deflection, least)?;
    let is_one = match read.encloses {
        Encloses::Something => Some(true),
        Encloses::Nothing => Some(false),
        Encloses::Unknown => None,
    };
    // The integration is not made for solids that fold onto themselves. What
    // it says must fit what the triangles say.
    let near = |exact: &f64| (exact - read.volume.abs()).abs() <= read.error + SAME * exact;
    let (volume, error) = exact_volume(topo, solid, deflection, exact)
        .filter(near)
        .map_or_else(
            || (read.volume.abs(), read.error),
            |volume| (volume, read.rounding),
        );
    Ok(SolidVolume {
        volume,
        error,
        is_one,
        is_inside_out: is_one == Some(true) && read.volume < 0.0,
    })
}

fn exact_volume(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
    exact: Option<ExactVolume>,
) -> Option<f64> {
    exact?(topo, solid, deflection)
        .ok()
        .map(f64::abs)
        .filter(|volume| volume.is_finite())
}

/// The volume of a solid that has no triangles yet.
pub(super) fn solid_volume(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
    exact: Option<ExactVolume>,
) -> Result<SolidVolume, IoError> {
    let faces = mesh_body(topo, solid, &solid_faces(topo, solid)?, deflection);
    volume(topo, solid, &faces, (deflection, 0.0), exact)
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
        let mut built = mesh_body(topo, body.solid, &faces, deflection);
        let mut turned_faces = body.turned_faces;
        if body.is_solid {
            let diagonal_mm = diagonal(bounds);
            let read = volume(
                topo,
                body.solid,
                &built,
                (deflection, diagonal_mm),
                request.exact_volume,
            )?;
            if read.is_inside_out {
                // The reader turns what it can tell to be inside out face by
                // face. This is what it could not place.
                turned_faces = body.face_entities.iter().collect::<HashSet<_>>().len();
                for (_, mesh) in &mut built {
                    turn(mesh);
                }
            }
            survey.solids.push(StepSolidSummary {
                entity: body.entity,
                volume_mm3: read.volume,
                volume_error_mm3: read.error,
                diagonal_mm,
                has_volume: read.is_one,
                pieces: pieces(topo, body.solid)?,
            });
        }
        let meshes = face_meshes(body, built);
        if !body.is_solid {
            survey.loose_faces += meshes.len();
        }
        survey.faces += meshes.len();
        survey.open_edges += body.open_edges;
        survey.turned_faces += turned_faces;
        survey.off_faces.edges += body.off_faces.edges;
        survey.off_faces.gap = survey.off_faces.gap.max(body.off_faces.gap);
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

fn turn(mesh: &mut TriangleMesh) {
    for corners in mesh.indices.chunks_exact_mut(3) {
        corners.swap(1, 2);
    }
    for normal in &mut mesh.normals {
        *normal = -*normal;
    }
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
fn face_meshes(body: &ShapeBody, built: Vec<(FaceId, TriangleMesh)>) -> Vec<(u64, TriangleMesh)> {
    let mut meshes: Vec<(u64, TriangleMesh)> = Vec::with_capacity(built.len());
    let mut last_failed = false;
    for (&entity, (_, mesh)) in body.face_entities.iter().zip(built) {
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

/// Farther than this from the origin, in millimetres, faces are meshed one
/// by one. The mesh of a whole body joins points through a grid of integers
/// that ends some ten times farther out, and is one point from there on.
const FAR: f64 = 1e11;

/// Whether any vertex of `faces` lies past [`FAR`].
fn is_far(topo: &Topology, faces: &[FaceId]) -> bool {
    faces.iter().any(|&face| {
        face_vertices(topo, face).is_ok_and(|vertices| {
            vertices.iter().any(|&vertex| {
                topo.vertex(vertex)
                    .is_ok_and(|vertex| vertex.point().0.iter().any(|at| at.abs() > FAR))
            })
        })
    })
}

/// Each face's own triangles. All faces are meshed at once, so that
/// neighbours share their boundary points; one that has none that way is
/// tried alone.
fn mesh_body(
    topo: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    deflection: f64,
) -> Vec<(FaceId, TriangleMesh)> {
    let mut meshes = Vec::with_capacity(faces.len());
    let grouped = (!is_far(topo, faces)).then(|| {
        tessellate_solid_grouped_with_tolerance(topo, solid, deflection, DEFAULT_ANGULAR_TOL)
    });
    if let Some(Ok((mesh, offsets))) = grouped {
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
    faces.iter().copied().zip(meshes).collect()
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
