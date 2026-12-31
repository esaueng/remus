//! What the triangles of a closed set of faces enclose, and whether that is
//! anything at all.
//!
//! For callers that have the triangles already and need no more than a
//! volume as good as they are. Nothing here reaches the exact integration of
//! [`super::solid_volume`], which is most of what that weighs in a browser.

use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::{FaceId, FaceSurface};

use crate::OperationsError;
use crate::tessellate::TriangleMesh;

/// What [`enclosed_by_triangles`] read.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct EnclosedVolume {
    /// The volume, positive where the triangles look outward.
    pub volume: f64,
    /// How far [`Self::volume`] may lie from that of the faces themselves:
    /// what fits between curved faces and triangles within the deflection of
    /// them, and rounding.
    pub error: f64,
    /// Whether the faces enclose no more than the limit asked about, or no
    /// more than coordinates of this size can tell from nothing.
    ///
    /// `true` is certain up to the rounding. Triangles that enclose next to
    /// nothing do not make a solid empty: thin ones of curved faces are read
    /// between the triangles first. `false` with a volume below
    /// [`Self::error`] is what the triangles say, no more: two curved faces
    /// that lie on each other and are meshed differently end there.
    pub is_empty: bool,
}

/// Triangles that enclose more than this many times the limit are no reason
/// to look closer.
const CLEAR: f64 = 1e3;

/// Points a triangle is read at per side, coarse and fine, where the
/// triangles alone do not tell.
const PARTS: [u32; 2] = [2, 4];

/// How many times the readings with both must differ less than they say.
const SURE: f64 = 4.0;

/// Measure what `faces`, each with its triangles, enclose.
///
/// The faces must close. The triangles must lie within `deflection` of them,
/// as [`crate::tessellate`] makes them, and be wound the same way out.
///
/// # Errors
///
/// Returns an error if a face is not in `topo`.
pub fn enclosed_by_triangles<'a>(
    topo: &Topology,
    faces: impl Iterator<Item = (FaceId, &'a TriangleMesh)> + Clone,
    deflection: f64,
    limit: f64,
) -> Result<EnclosedVolume, OperationsError> {
    let Some(about) = faces
        .clone()
        .find_map(|(_, mesh)| mesh.positions.first().copied())
    else {
        return Ok(EnclosedVolume {
            volume: 0.0,
            error: 0.0,
            is_empty: true,
        });
    };
    let (mut six, mut area, mut curved_area) = (0.0, 0.0, 0.0);
    let (mut reach, mut place): (f64, f64) = (0.0, 0.0);
    for (face, mesh) in faces.clone() {
        let mut own = 0.0;
        for corners in triangles(mesh) {
            let [a, b, c] = corners.map(|corner| corner - about);
            six += a.dot(b.cross(c));
            own += (b - a).cross(c - a).length() / 2.0;
        }
        for point in &mesh.positions {
            reach = reach.max((*point - about).length());
            place = point.0.iter().fold(place, |most, at| most.max(at.abs()));
        }
        area += own;
        if !topo.face(face)?.surface().is_planar() {
            curved_area += own;
        }
    }
    // Each corner is off by the rounding of its coordinates, and so is each
    // product of three offsets.
    let rounding = 8.0 * f64::EPSILON * area * (place + reach);
    // The solid and its triangles differ by points within the deflection of
    // a curved face, on either side of it.
    let between = 2.0 * deflection * curved_area;
    let limit = limit.max(rounding);
    let mut read = EnclosedVolume {
        volume: six / 6.0,
        error: between + rounding,
        is_empty: false,
    };
    if read.volume.abs() > CLEAR * limit {
        return Ok(read);
    }
    if curved_area <= 0.0 {
        read.is_empty = read.volume.abs() <= limit;
        return Ok(read);
    }
    // A thin solid of curved faces. What lies between each triangle and its
    // face is most of what the triangles miss.
    let mut missed = [0.0; 2];
    for (face, mesh) in faces {
        let surface = topo.face(face)?.surface();
        if surface.is_planar() {
            continue;
        }
        for corners in triangles(mesh) {
            for (missed, parts) in missed.iter_mut().zip(PARTS) {
                let Some(under) = under_face(surface, corners, parts, deflection) else {
                    return Ok(read);
                };
                *missed += under;
            }
        }
    }
    let [coarse, fine] = missed.map(|missed| read.volume + missed);
    let unsure = SURE * (fine - coarse).abs();
    read.volume = fine;
    read.is_empty = fine.abs() <= limit && unsure <= limit;
    Ok(read)
}

fn triangles(mesh: &TriangleMesh) -> impl Iterator<Item = [Point3; 3]> + '_ {
    mesh.indices
        .chunks_exact(3)
        .map(|corners| [0, 1, 2].map(|at| mesh.positions[corners[at] as usize]))
}

/// The volume between a triangle and its face, positive where the face lies
/// on the side the triangle looks to, from the middles of `parts²` equal
/// parts of it. `None` where the face is not where the triangle says.
fn under_face(
    surface: &FaceSurface,
    [a, b, c]: [Point3; 3],
    parts: u32,
    deflection: f64,
) -> Option<f64> {
    let (along, across) = (b - a, c - a);
    let doubled: Vec3 = along.cross(across);
    if doubled.length() <= 0.0 {
        return Some(0.0);
    }
    let step = f64::from(parts).recip();
    let mut sum = 0.0;
    let mut read = |i: u32, j: u32, third: f64| {
        let point =
            a + along * ((f64::from(i) + third) * step) + across * ((f64::from(j) + third) * step);
        let (u, v) = surface.project_point(point)?;
        let off = surface.evaluate(u, v)? - point;
        // Off by more than a mesh of this deflection can be.
        if off.length() > 4.0 * deflection {
            return None;
        }
        sum += off.dot(doubled);
        Some(())
    };
    for i in 0..parts {
        for j in 0..parts - i {
            read(i, j, 1.0 / 3.0)?;
            if i + j + 1 < parts {
                read(i, j, 2.0 / 3.0)?;
            }
        }
    }
    Some(sum / 2.0 * step * step)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::f64::consts::PI;

    use remus_math::mat::Mat4;
    use remus_topology::explorer::solid_faces;
    use remus_topology::solid::SolidId;

    use super::*;
    use crate::boolean::{BooleanOp, boolean};
    use crate::primitives::{make_box, make_cylinder, make_sphere};
    use crate::tessellate::tessellate;
    use crate::transform::transform_solid;

    fn meshes(topo: &Topology, faces: &[FaceId], deflection: f64) -> Vec<(FaceId, TriangleMesh)> {
        faces
            .iter()
            .map(|&face| (face, tessellate(topo, face, deflection).unwrap()))
            .collect()
    }

    fn read(topo: &Topology, solid: SolidId, deflection: f64, limit: f64) -> EnclosedVolume {
        let meshes = meshes(topo, &solid_faces(topo, solid).unwrap(), deflection);
        let faces = meshes.iter().map(|(face, mesh)| (*face, mesh));
        enclosed_by_triangles(topo, faces, deflection, limit).unwrap()
    }

    #[test]
    fn the_error_holds_the_volume_of_round_and_flat_bodies() {
        for scale in [1e-3, 1.0, 1e3] {
            for away in [0.0, 1e4] {
                let mut topo = Topology::new();
                let bodies = [
                    (make_box(&mut topo, scale, 2.0 * scale, 3.0 * scale), 6.0),
                    (
                        make_cylinder(&mut topo, 2.0 * scale, 3.0 * scale),
                        12.0 * PI,
                    ),
                    (make_sphere(&mut topo, 2.0 * scale, 16), 32.0 / 3.0 * PI),
                ];
                for (index, (body, volume)) in bodies.into_iter().enumerate() {
                    let body = body.unwrap();
                    transform_solid(&mut topo, body, &Mat4::translation(away, -away, away))
                        .unwrap();
                    let volume = volume * scale.powi(3);
                    let read = read(&topo, body, 0.01 * scale, 0.0);
                    assert!(
                        (read.volume - volume).abs() <= read.error,
                        "{read:?} {volume}"
                    );
                    assert!(!read.is_empty);
                    let share = if index == 0 { 1e-6 } else { 0.05 };
                    assert!(read.error <= share * volume, "{read:?} {volume}");
                }
            }
        }
    }

    /// Two balls that overlap by a lens far thinner than the deflection: its
    /// triangles may be flat, and enclose nothing.
    #[test]
    fn a_lens_thinner_than_the_deflection_is_not_empty() {
        let (radius, height) = (100.0, 0.002);
        let mut topo = Topology::new();
        let one = make_sphere(&mut topo, radius, 16).unwrap();
        let other = make_sphere(&mut topo, radius, 16).unwrap();
        let apart = 2.0 * (radius - height);
        transform_solid(&mut topo, other, &Mat4::translation(0.0, 0.0, apart)).unwrap();
        let lens = boolean(&mut topo, BooleanOp::Intersect, one, other).unwrap();
        let volume = 2.0 * PI * height * height * (radius - height / 3.0);
        let read = read(&topo, lens, 0.01, 1e-12);
        assert!(!read.is_empty, "{read:?}");
        assert!(
            (read.volume - volume).abs() < 0.05 * volume,
            "{read:?} {volume}"
        );
    }

    /// The same curved face twice, once from each side.
    #[test]
    fn a_curved_face_on_itself_is_empty() {
        let mut topo = Topology::new();
        let cylinder = make_cylinder(&mut topo, 5.0, 8.0).unwrap();
        let wall = solid_faces(&topo, cylinder)
            .unwrap()
            .into_iter()
            .find(|&face| !topo.face(face).unwrap().surface().is_planar())
            .unwrap();
        let mesh = tessellate(&topo, wall, 0.02).unwrap();
        let mut back = mesh.clone();
        for corners in back.indices.chunks_exact_mut(3) {
            corners.swap(1, 2);
        }
        let faces = [(wall, &mesh), (wall, &back)].into_iter();
        let read = enclosed_by_triangles(&topo, faces, 0.02, 1e-12).unwrap();
        assert!(read.is_empty, "{read:?}");
    }

    #[test]
    fn a_film_between_two_walls_is_not_empty() {
        let mut topo = Topology::new();
        let outer = make_cylinder(&mut topo, 5.0, 8.0).unwrap();
        let inner = make_cylinder(&mut topo, 5.0 - 1e-4, 8.0).unwrap();
        let film = boolean(&mut topo, BooleanOp::Cut, outer, inner).unwrap();
        let read = read(&topo, film, 0.02, 1e-12);
        let volume = 8.0 * PI * (25.0 - (5.0f64 - 1e-4).powi(2));
        assert!(!read.is_empty, "{read:?} {volume}");
    }
}
