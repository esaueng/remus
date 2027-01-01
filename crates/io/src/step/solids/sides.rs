//! Which side of its faces a solid's material lies on.

use std::borrow::Cow;

use remus_math::aabb::Aabb3;
use remus_operations::face_sense::{
    FaceTriangles, chooses_region, inward_by_few_faces, run_through_others, sides_by_triangles,
};
use remus_operations::tessellate::TriangleMesh;
use remus_topology::Topology;
use remus_topology::face::FaceId;

use super::super::reader::shape::ShapeBody;
use super::measure::{aside, mesh_body};
use crate::IoError;

/// Where the faces of a solid point.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Facing {
    /// All of them out of the material.
    Out,
    /// All of them into it.
    In,
    /// Some into it and some out of it, or some may be other regions of their
    /// surfaces than were meant.
    Both,
    /// Some into it, and nobody knows of the others.
    PartlyIn,
    /// None into it, and nobody knows of some.
    Unknown,
    /// All of them the same way, and nobody knows which.
    Alike,
}

/// A part's diagonal over the deflection it is meshed with at most, to be
/// told which side it looks to.
pub(super) const DEFLECTIONS: f64 = 100.0;

/// By how much finer a part is meshed that did not tell, and how often.
pub(super) const FINER: f64 = 8.0;
pub(super) const TIMES: usize = 4;

/// Triangles of a solid that are made to see where it points.
pub(super) const MAX_TRIANGLES: usize = 1 << 22;

/// The triangles of a solid's faces, each part's as fine as its own size
/// asks for.
struct Meshes<'a> {
    faces: &'a [(FaceId, TriangleMesh)],
    /// For each face its triangles, and how far they may lie from it.
    of: Vec<(Cow<'a, TriangleMesh>, f64)>,
    /// The places of the faces of each part, and the deflection it is meshed
    /// with. A part without curved faces is the same with any.
    parts: Vec<(Vec<usize>, Option<f64>)>,
    made: usize,
}

impl<'a> Meshes<'a> {
    fn of(
        topo: &Topology,
        faces: &'a [(FaceId, TriangleMesh)],
        part_of: &[usize],
        deflection: f64,
    ) -> Result<Self, IoError> {
        let count = part_of.iter().max().map_or(0, |most| most + 1);
        let mut parts = vec![(Vec::new(), None); count];
        let mut of = Vec::with_capacity(faces.len());
        for (place, ((face, mesh), &part)) in faces.iter().zip(part_of).enumerate() {
            let is_planar = topo.face(*face)?.surface().is_planar();
            of.push((
                Cow::Borrowed(mesh),
                if is_planar { 0.0 } else { deflection },
            ));
            parts[part].0.push(place);
            if !is_planar {
                parts[part].1 = Some(deflection);
            }
        }
        Ok(Self {
            faces,
            of,
            parts,
            made: 0,
        })
    }

    /// The diagonal of a part, as its triangles have it.
    fn diagonal(&self, part: usize) -> f64 {
        let points = self.parts[part]
            .0
            .iter()
            .flat_map(|&place| self.of[place].0.positions.iter().copied());
        Aabb3::try_from_points(points).map_or(0.0, |bounds| (bounds.max - bounds.min).length())
    }

    /// Mesh a part with `deflection`, if it is curved and that is finer.
    /// Whether it was done.
    fn refine(
        &mut self,
        topo: &mut Topology,
        part: usize,
        deflection: f64,
    ) -> Result<bool, IoError> {
        let (places, Some(now)) = &self.parts[part] else {
            return Ok(false);
        };
        if !(deflection > 0.0 && deflection < *now) {
            return Ok(false);
        }
        // Of a surface that bends both ways there are as many more.
        let before: usize = places
            .iter()
            .map(|&place| self.of[place].0.indices.len() / 3)
            .sum();
        #[allow(
            clippy::cast_precision_loss,
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss
        )]
        let likely = (before as f64 * (now / deflection)) as usize;
        if self.made.saturating_add(likely) > MAX_TRIANGLES {
            return Ok(false);
        }
        // Meshed as a solid of its own: its faces meet in equal points.
        let own: Vec<FaceId> = places.iter().map(|&place| self.faces[place].0).collect();
        let meshes = aside(topo, &own, |topo, solid| {
            mesh_body(topo, solid, &own, deflection)
        })?;
        for (place, (face, mesh)) in places.clone().into_iter().zip(meshes) {
            self.made += mesh.indices.len() / 3;
            let is_planar = topo.face(face)?.surface().is_planar();
            self.of[place] = (Cow::Owned(mesh), if is_planar { 0.0 } else { deflection });
        }
        self.parts[part].1 = Some(deflection);
        Ok(true)
    }

    fn asked(&self, outward: &[Option<bool>]) -> Vec<FaceTriangles<'_>> {
        self.of
            .iter()
            .zip(outward)
            .map(|((mesh, off), &outward)| FaceTriangles {
                mesh,
                off: *off,
                outward,
            })
            .collect()
    }
}

/// Where the faces of a closed solid point: what is known from the faces
/// themselves ([`ShapeBody::sides`]), and for the rest what the triangles
/// tell. `faces` are its faces in order, meshed with `deflection`.
///
/// Every separate part is asked by itself, with triangles that suit its own
/// size: those that suit the whole file may be coarser than a part is thick.
pub(super) fn facing(
    topo: &mut Topology,
    body: &ShapeBody,
    faces: &[(FaceId, TriangleMesh)],
    deflection: f64,
) -> Result<Facing, IoError> {
    let sides = &body.sides;
    if sides.folds_back {
        return Ok(Facing::Both);
    }
    let mut choosing = Vec::new();
    for (place, (face, _)) in faces.iter().enumerate() {
        if chooses_region(topo.face(*face)?.surface()) {
            choosing.push(place);
        }
    }
    let mut meshes = Meshes::of(topo, faces, &sides.parts, deflection)?;
    for part in 0..meshes.parts.len() {
        let suits = meshes.diagonal(part) / DEFLECTIONS;
        meshes.refine(topo, part, suits)?;
    }
    let mut told = sides_by_triangles(&meshes.asked(&sides.outward));
    for time in 0..TIMES {
        if told.contradicted || !told.outward.contains(&None) {
            break;
        }
        let mut is_finer = false;
        for part in 0..meshes.parts.len() {
            let (places, now) = &meshes.parts[part];
            // What lies beside a part may be too coarse as well.
            let is_told = places.iter().all(|&place| told.outward[place].is_some());
            if let Some(now) = *now
                && (time > 0 || !is_told)
            {
                is_finer |= meshes.refine(topo, part, now / FINER)?;
            }
        }
        if is_finer {
            told = sides_by_triangles(&meshes.asked(&sides.outward));
        } else if time > 0 {
            break;
        }
    }

    if told.contradicted || run_through_others(&meshes.asked(&sides.outward), &choosing) {
        return Ok(Facing::Both);
    }
    let any = |side| told.outward.contains(&side);
    Ok(match (any(Some(true)), any(Some(false)), any(None)) {
        (true, true, _) => Facing::Both,
        (false, true, true) => Facing::PartlyIn,
        (false, true, false) => {
            let all: Vec<FaceId> = faces.iter().map(|&(face, _)| face).collect();
            let mut by_few = inward_by_few_faces(topo, &all)?;
            for (places, _) in meshes.parts.iter().filter(|_| meshes.parts.len() > 1) {
                let part: Vec<FaceId> = places.iter().map(|&place| all[place]).collect();
                by_few = by_few || inward_by_few_faces(topo, &part)?;
            }
            if by_few { Facing::Both } else { Facing::In }
        }
        (false, false, true) if told.related => Facing::Alike,
        (_, false, true) => Facing::Unknown,
        (_, false, false) => Facing::Out,
    })
}
