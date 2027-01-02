//! Which side of its faces a solid's material lies on.

use std::borrow::Cow;

use remus_math::aabb::Aabb3;
use remus_math::vec::{Point3, Vec3};
use remus_operations::classify::{PointClassification, classify_points};
use remus_operations::face_sense::{
    FaceTriangles, chooses_region, inward_by_few_faces, run_through_others, sides_by_triangles,
};
use remus_operations::tessellate::TriangleMesh;
use remus_topology::Topology;
use remus_topology::face::{FaceId, FaceSurface};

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

/// Faces of the parts of one solid that may be read themselves to see whether
/// they hold a point, counted each time.
const MAX_FACES_READ: usize = 1 << 18;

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

    /// How far the triangles of each face lie from it, as they are: those of a
    /// slender part may be allowed more than it is thick, and keep far nearer.
    fn measured(
        &self,
        topo: &Topology,
        faces: &[(FaceId, TriangleMesh)],
    ) -> Result<Vec<f64>, IoError> {
        let one = |((mesh, off), (face, _)): (&(Cow<'_, TriangleMesh>, f64), &(FaceId, _))| {
            Ok(stand_off(topo.face(*face)?.surface(), mesh).map_or(*off, |own| own.min(*off)))
        };
        self.of.iter().zip(faces).map(one).collect()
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

/// How far triangles lie at most from the surface their corners lie on. `None`
/// for a surface that does not tell.
///
/// How far a point lies inside a cylinder, a cone or a ball is a concave
/// function of it: in the middle of a triangle it is no less than a third of
/// what it is anywhere in it. Across a ring and along it a triangle bends to
/// either side, so there the middles of its sides are asked too. In the mesh of
/// a ring some run the one way and some the other; for any triangle that would
/// be no proof.
fn stand_off(surface: &FaceSurface, mesh: &TriangleMesh) -> Option<f64> {
    // How far a point is out from an axis and up along it.
    let about = |origin: Point3, axis: Vec3, point: Point3| {
        let from = point - origin;
        (from.cross(axis).length(), from.dot(axis))
    };
    match surface {
        FaceSurface::Plane { .. } | FaceSurface::Nurbs(_) => None,
        FaceSurface::Cylinder(wall) => farthest(mesh, false, |point| {
            about(wall.origin(), wall.axis(), point).0 - wall.radius()
        }),
        FaceSurface::Cone(wall) => {
            let (sin, cos) = wall.half_angle().sin_cos();
            farthest(mesh, false, |point| {
                let (out, up) = about(wall.apex(), wall.axis(), point);
                out.mul_add(sin, -(up.abs() * cos))
            })
        }
        FaceSurface::Sphere(ball) => farthest(mesh, false, |point| {
            (point - ball.center()).length() - ball.radius()
        }),
        FaceSurface::Torus(ring) => farthest(mesh, true, |point| {
            let (out, up) = about(ring.center(), ring.z_axis(), point);
            (out - ring.major_radius()).hypot(up) - ring.minor_radius()
        }),
    }
}

/// No less than how far any triangle of `mesh` lies from where `off` is
/// nothing; see [`stand_off`].
fn farthest(
    mesh: &TriangleMesh,
    bends_both_ways: bool,
    off: impl Fn(Point3) -> f64,
) -> Option<f64> {
    let at_corners = mesh
        .positions
        .iter()
        .fold(0.0_f64, |most, &corner| most.max(off(corner).abs()));
    let mut between = 0.0_f64;
    for corners in mesh.indices.chunks_exact(3) {
        let at = |at: usize| mesh.positions.get(corners[at] as usize).copied();
        let (a, b, c) = (at(0)?, at(1)?, at(2)?);
        between = between.max(off(a + ((b - a) + (c - a)) * (1.0 / 3.0)).abs());
        if bends_both_ways {
            for (from, to) in [(a, b), (b, c), (c, a)] {
                between = between.max(off(from + (to - from) * 0.5).abs());
            }
        }
    }
    let off = 3.0 * (between + at_corners);
    off.is_finite().then_some(off)
}

/// Whether `faces`, which close, hold each of `points`: read from the faces
/// themselves, however near they come to it. `None` for one that lies on them.
fn hold(topo: &mut Topology, faces: &[FaceId], points: &[Point3]) -> Vec<Option<bool>> {
    /// Nearer than this to a face a point lies on it, as every vertex may.
    const ON: f64 = 1e-7;

    let places = aside(topo, faces, |topo, solid| {
        classify_points(topo, solid, points, ON, ON)
    });
    let Ok(Ok(places)) = places else {
        return vec![None; points.len()];
    };
    let one = |place| match place {
        PointClassification::Inside => Some(true),
        PointClassification::Outside => Some(false),
        PointClassification::OnBoundary => None,
    };
    places.into_iter().map(one).collect()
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
    let meshes = Meshes::of(topo, faces, &sides.parts, deflection)?;
    // A face that is a part by itself, a whole ring, is bounded by nothing but
    // its seams: there is no other region it could be.
    let mut choosing = Vec::new();
    for &place in meshes.parts.iter().filter(|part| part.len() > 1).flatten() {
        if chooses_region(topo.face(faces[place].0)?.surface()) {
            choosing.push(place);
        }
    }
    let asked = meshes.asked(&sides.outward);
    let mut near = asked.clone();
    for (face, off) in near.iter_mut().zip(meshes.measured(topo, faces)?) {
        face.off = off;
    }
    let mut left = MAX_FACES_READ;
    let told = sides_by_triangles(&near, &mut |places, points| {
        let Some(rest) = left.checked_sub(places.len() * points.len()) else {
            return vec![None; points.len()];
        };
        left = rest;
        let own: Vec<FaceId> = places.iter().map(|&place| faces[place].0).collect();
        hold(topo, &own, points)
    });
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
