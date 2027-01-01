//! Triangles, volumes and sizes of the bodies of a file.

use std::collections::{BTreeSet, HashMap};

use remus_math::aabb::Aabb3;
use remus_math::chord::DEFAULT_ANGULAR_TOL;
use remus_operations::OperationsError;
use remus_operations::face_sense::separate_parts;
use remus_operations::measure::{
    EnclosedVolume, Encloses, VolumeTotal, enclosed_by_triangles, solid_bounding_box,
};
use remus_operations::tessellate::{
    TriangleMesh, tessellate, tessellate_solid_grouped_with_tolerance,
};
use remus_topology::Topology;
use remus_topology::explorer::{face_vertices, solid_faces};
use remus_topology::face::FaceId;
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::transaction::RollbackSnapshot;
use remus_topology::vertex::VertexId;

use super::super::reader::StepImportDiagnostic;
use super::super::reader::shape::{ShapeBody, turn_round};
use super::super::reader::solid_audit::OffFaces;
use super::sides::{self, Facing, facing};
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
    /// Solids written inside out, which were turned round.
    pub(super) turned_solids: usize,
    /// What there is to say of where their faces point, once for every solid
    /// the file states.
    pub(super) sides: Vec<StepImportDiagnostic>,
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
}

impl SolidVolume {
    /// The volume of a solid whose triangles enclose what was `read`, from its
    /// faces themselves if that is asked for and comes off. Whether it is one
    /// is always read from the triangles, so that it does not depend on what
    /// was asked for.
    fn of(
        topo: &mut Topology,
        solid: SolidId,
        parts: &[usize],
        (faces, read): (&[(FaceId, TriangleMesh)], &EnclosedVolume),
        deflection: f64,
        exact: Option<ExactVolume>,
    ) -> Result<Self, IoError> {
        let exact = match exact {
            Some(exact) => exact_volume(topo, solid, parts, faces, deflection, exact)?,
            None => None,
        };
        let (volume, error) = exact.filter(|&exact| fits(exact, read)).map_or_else(
            || (read.volume.abs(), read.error),
            |volume| (volume, read.rounding),
        );
        Ok(Self {
            volume,
            error,
            is_one: match read.encloses {
                Encloses::Something => Some(true),
                Encloses::Nothing => Some(false),
                Encloses::Unknown => None,
            },
        })
    }
}

fn enclosed(
    topo: &Topology,
    faces: &[(FaceId, TriangleMesh)],
    (deflection, diagonal): (f64, f64),
) -> Result<EnclosedVolume, IoError> {
    let faces = faces.iter().map(|(face, mesh)| (*face, mesh));
    let least = least_volume(diagonal);
    Ok(enclosed_by_triangles(topo, faces, deflection, least)?)
}

/// Whether an integrated volume fits what the triangles say. The integration
/// is not made for solids that fold onto themselves.
fn fits(exact: f64, read: &EnclosedVolume) -> bool {
    (exact - read.volume.abs()).abs() <= read.error + SAME * exact
}

/// The volume of a solid from its faces themselves.
///
/// A solid of several parts is the sum of them: of most such solids the
/// integration reads triangles instead, which are off by more than is said.
fn exact_volume(
    topo: &mut Topology,
    solid: SolidId,
    parts: &[usize],
    faces: &[(FaceId, TriangleMesh)],
    deflection: f64,
    exact: ExactVolume,
) -> Result<Option<f64>, IoError> {
    let read = |topo: &Topology, solid| {
        exact(topo, solid, deflection)
            .ok()
            .map(f64::abs)
            .filter(|volume| volume.is_finite())
    };
    let count = parts.iter().max().map_or(0, |most| most + 1);
    if count < 2 {
        return Ok(read(topo, solid));
    }
    let mut of_part = vec![Vec::new(); count];
    for ((face, mesh), &part) in faces.iter().zip(parts) {
        of_part[part].push((*face, mesh));
    }
    let (mut added, mut taken) = (0.0, 0.0);
    for meshes in of_part {
        let own: Vec<FaceId> = meshes.iter().map(|&(face, _)| face).collect();
        let Some(volume) = aside(topo, &own, read)? else {
            return Ok(None);
        };
        let Some(own) = clear_of_zero(topo, &own, &meshes, deflection)? else {
            return Ok(None);
        };
        if !fits(volume, &own) {
            return Ok(None);
        }
        // A part that bounds a void counts against what is around it.
        if own.volume > 0.0 {
            added += volume;
        } else {
            taken += volume;
        }
    }
    Ok(Some((added - taken).abs()))
}

/// What the triangles of a part enclose, with triangles so fine that they
/// tell whether it is its material or a void that they go round.
fn clear_of_zero(
    topo: &mut Topology,
    own: &[FaceId],
    meshes: &[(FaceId, &TriangleMesh)],
    deflection: f64,
) -> Result<Option<EnclosedVolume>, IoError> {
    let tells = |read: &EnclosedVolume| read.volume.abs() > read.error;
    let mut read = enclosed_by_triangles(topo, meshes.iter().copied(), deflection, EMPTY)?;
    let points = || meshes.iter().flat_map(|(_, mesh)| &mesh.positions);
    let size = Aabb3::try_from_points(points().copied()).map_or(0.0, diagonal);
    let mut finer = deflection.min(size / sides::DEFLECTIONS);
    for _ in 0..=sides::TIMES {
        if tells(&read) {
            return Ok(Some(read));
        }
        if !(finer > 0.0 && read.error > read.rounding) {
            break;
        }
        let meshed = aside(topo, own, |topo, solid| mesh_body(topo, solid, own, finer))?;
        let triangles: usize = meshed.iter().map(|(_, mesh)| mesh.indices.len() / 3).sum();
        let of = meshed.iter().map(|(face, mesh)| (*face, mesh));
        read = enclosed_by_triangles(topo, of, finer, EMPTY)?;
        if triangles > sides::MAX_TRIANGLES / 8 {
            break;
        }
        finer /= sides::FINER;
    }
    Ok(Some(read).filter(tells))
}

/// Ask for something of `faces` as a solid of their own, and leave nothing of
/// that solid behind.
pub(super) fn aside<T>(
    topo: &mut Topology,
    faces: &[FaceId],
    ask: impl FnOnce(&Topology, SolidId) -> T,
) -> Result<T, IoError> {
    let shell = Shell::new(faces.to_vec())?;
    let before = RollbackSnapshot::capture(topo);
    let shell = topo.add_shell(shell);
    let solid = topo.add_solid(Solid::new(shell, Vec::new()));
    let told = ask(topo, solid);
    before.restore(topo);
    Ok(told)
}

/// The volume of a solid that has no triangles yet.
pub(super) fn solid_volume(
    topo: &mut Topology,
    solid: SolidId,
    deflection: f64,
    exact: Option<ExactVolume>,
) -> Result<SolidVolume, IoError> {
    let faces = solid_faces(topo, solid)?;
    let parts = separate_parts(topo, &faces, &[])?;
    let faces = mesh_body(topo, solid, &faces, deflection);
    let read = enclosed(topo, &faces, (deflection, 0.0))?;
    SolidVolume::of(topo, solid, &parts, (&faces, &read), deflection, exact)
}

/// Mesh and measure `bodies`.
///
/// Solids that turn out to be written inside out only now are turned round.
pub(super) fn survey(
    topo: &mut Topology,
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
    let mut said = BTreeSet::new();
    for (index, (body, (faces, bounds))) in bodies.iter().zip(boxes).enumerate() {
        let mut built = mesh_body(topo, body.solid, &faces, deflection);
        let mut is_turned = false;
        let mut contradicts = None;
        if body.is_solid {
            let diagonal_mm = diagonal(bounds);
            let enclosed = enclosed(topo, &built, (deflection, diagonal_mm))?;
            let is_one = enclosed.encloses == Encloses::Something;
            // First what is the matter, and only then is anything done.
            let facing = facing(topo, body, &built, deflection)?;
            contradicts = match facing {
                Facing::Both => Some(true),
                Facing::PartlyIn => Some(false),
                // Of a solid that encloses nothing that is the thing to say.
                Facing::Unknown => is_one.then_some(false),
                // All in all the triangles have to look the same way, if they
                // are fine enough to tell.
                Facing::Out => (is_one && enclosed.volume < -enclosed.error).then_some(true),
                Facing::Alike => (is_one && enclosed.volume < 0.0).then_some(true),
                Facing::In => (is_one && enclosed.volume > enclosed.error).then_some(true),
            };
            if facing == Facing::In && contradicts.is_none() {
                is_turned = true;
                turn_round(topo, body.solid)?;
                for (_, mesh) in &mut built {
                    turn(mesh);
                }
            }
            let read = if contradicts.is_some() {
                // No more is known than that it lies in its box.
                let size = bounds.max - bounds.min;
                SolidVolume {
                    volume: 0.0,
                    error: size.x() * size.y() * size.z(),
                    is_one: None,
                }
            } else {
                let parts = &body.sides.parts;
                let read = (built.as_slice(), &enclosed);
                let exact = request.exact_volume;
                SolidVolume::of(topo, body.solid, parts, read, deflection, exact)?
            };
            survey.solids.push(StepSolidSummary {
                entity: body.entity,
                volume_mm3: read.volume,
                volume_error_mm3: read.error,
                diagonal_mm,
                has_volume: read.is_one,
                sides_known: contradicts.is_none(),
                pieces: pieces(topo, body.solid)?,
            });
        }
        let meshes = face_meshes(body, built);
        if !body.is_solid {
            survey.loose_faces += meshes.len();
        }
        survey.faces += meshes.len();
        survey.open_edges += body.open_edges;
        if let Some(contradict) = contradicts {
            if said.insert(body.entity) {
                survey
                    .sides
                    .push(StepImportDiagnostic::SolidSidesUndecided {
                        solid_entity: body.entity,
                        contradict,
                    });
            }
        } else if is_turned {
            survey.turned_solids += 1;
            survey.turned_faces += meshes.len();
            if said.insert(body.entity) {
                survey.sides.push(StepImportDiagnostic::SolidTurnedRound {
                    solid_entity: body.entity,
                    face_count: meshes.len(),
                });
            }
        }
        survey.off_faces.add(body.off_faces);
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
pub(super) fn mesh_body(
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
