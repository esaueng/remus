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
}

/// A part's diagonal over the deflection it is meshed with at most, to be
/// told which side it looks to.
const DEFLECTIONS: f64 = 100.0;

/// The triangles of a solid's faces, those of each part no coarser than its
/// own size asks for.
struct Meshes<'a> {
    /// For each face its triangles, and how far they may lie from it.
    of: Vec<(Cow<'a, TriangleMesh>, f64)>,
    /// The places of the faces of each part.
    parts: Vec<Vec<usize>>,
}

impl<'a> Meshes<'a> {
    /// `faces` are meshed with `deflection`; the parts that is too coarse for
    /// are meshed again.
    fn of(
        topo: &mut Topology,
        faces: &'a [(FaceId, TriangleMesh)],
        part_of: &[usize],
        deflection: f64,
    ) -> Result<Self, IoError> {
        let count = part_of.iter().max().map_or(0, |most| most + 1);
        let mut parts = vec![Vec::new(); count];
        let mut of = Vec::with_capacity(faces.len());
        for (place, ((face, mesh), &part)) in faces.iter().zip(part_of).enumerate() {
            let is_planar = topo.face(*face)?.surface().is_planar();
            let off = if is_planar { 0.0 } else { deflection };
            of.push((Cow::Borrowed(mesh), off));
            parts[part].push(place);
        }
        for places in &parts {
            let points = places.iter().flat_map(|&place| &faces[place].1.positions);
            let suits = Aabb3::try_from_points(points.copied()).map_or(0.0, |bounds| {
                (bounds.max - bounds.min).length() / DEFLECTIONS
            });
            let is_curved = places.iter().any(|&place| of[place].1 > 0.0);
            if !(is_curved && suits > 0.0 && suits < deflection) {
                continue;
            }
            // Meshed as a solid of its own: its faces meet in equal points.
            let own: Vec<FaceId> = places.iter().map(|&place| faces[place].0).collect();
            let meshes = aside(topo, &own, |topo, solid| {
                mesh_body(topo, solid, &own, suits)
            })?;
            for (&place, (_, mesh)) in places.iter().zip(meshes) {
                let off = of[place].1.min(suits);
                of[place] = (Cow::Owned(mesh), off);
            }
        }
        Ok(Self { of, parts })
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
    let meshes = Meshes::of(topo, faces, &sides.parts, deflection)?;
    let asked = meshes.asked(&sides.outward);
    let told = sides_by_triangles(&asked);
    if told.contradicted || run_through_others(&asked, &choosing) {
        return Ok(Facing::Both);
    }
    let any = |side| told.outward.contains(&side);
    Ok(match (any(Some(true)), any(Some(false)), any(None)) {
        (true, true, _) => Facing::Both,
        (false, true, true) => Facing::PartlyIn,
        (false, true, false) => {
            let all: Vec<FaceId> = faces.iter().map(|&(face, _)| face).collect();
            let mut by_few = inward_by_few_faces(topo, &all)?;
            for places in meshes.parts.iter().filter(|_| meshes.parts.len() > 1) {
                let part: Vec<FaceId> = places.iter().map(|&place| all[place]).collect();
                by_few = by_few || inward_by_few_faces(topo, &part)?;
            }
            if by_few { Facing::Both } else { Facing::In }
        }
        (_, false, true) => Facing::Unknown,
        (_, false, false) => Facing::Out,
    })
}
