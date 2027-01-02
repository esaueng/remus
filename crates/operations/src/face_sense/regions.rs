//! Faces whose loops choose between two regions of a closed surface.
//!
//! A loop on a ball bounds a cap on one side and the rest of the ball on the
//! other, and the face is the one on its left about its normal. So turning
//! the normal of such a face alone contradicts nothing in the face: it makes
//! another region of it, and every edge is still used once each way. The same
//! holds on a ring. What gives the wrong one away, where anything does, is
//! how it meets the rest of the body: it folds back on its neighbours, runs
//! through other faces ([`super::run_through_others`]), or has them all look
//! into the material. Where it does none of these the body is a sound one,
//! and no reader can tell that another was meant.

use remus_check::classify::PreparedFaceTrim;
use remus_math::det_hash::DetHashMap;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::{face_vertices, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;

use super::{
    EdgeProbe, JoinedEdges, LoopSense, MAX_PROBED_EDGES, face_edge_uses, face_loop_sense,
    foot_and_normal,
};
use crate::OperationsError;

/// Whether the loops of a face on `surface` choose between two regions of it
/// that both are bounded.
#[must_use]
pub const fn chooses_region(surface: &FaceSurface) -> bool {
    matches!(surface, FaceSurface::Sphere(_) | FaceSurface::Torus(_))
}

/// Whether `point` lies in the ball or the ring a surface bounds.
fn holds(surface: &FaceSurface, point: Point3) -> bool {
    match surface {
        FaceSurface::Sphere(sphere) => (point - sphere.center()).length() < sphere.radius(),
        FaceSurface::Torus(torus) => {
            let arm = point - torus.center();
            let height = arm.dot(torus.z_axis());
            let out = (arm - torus.z_axis() * height).length() - torus.major_radius();
            out.hypot(height) < torus.minor_radius()
        }
        FaceSurface::Plane { .. }
        | FaceSurface::Nurbs(_)
        | FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_) => false,
    }
}

/// Faces of a closed solid on a ball or a ring that leave an edge the way the
/// face on its other side does, so that the solid has no thickness there.
///
/// A rounded corner goes on smoothly from the rounds beside it. Where its
/// normal is turned it is the rest of the ball, which turns back on them.
/// The two sides of a thin lens meet at next to no angle too, but each is a
/// small part of its ball: only a face that goes on for most of a quarter turn
/// from the edge counts, or on a ring one that meets the other at none at all.
///
/// `joined` names the pairs of edges that stand for one shared edge.
///
/// # Errors
///
/// Returns an error if an entity the solid refers to is missing.
pub fn faces_folding_back(
    topo: &Topology,
    solid: SolidId,
    joined: &[JoinedEdges],
) -> Result<Vec<FaceId>, OperationsError> {
    let faces = solid_faces(topo, solid)?;
    let mut choosing = Vec::new();
    for &face in &faces {
        if chooses_region(topo.face(face)?.surface()) {
            choosing.push(face);
        }
    }
    if choosing.is_empty() {
        return Ok(choosing);
    }
    let mut uses: DetHashMap<EdgeId, Vec<(FaceId, bool)>> = DetHashMap::default();
    for &face in &faces {
        for (edge, forward) in face_edge_uses(topo, face)? {
            uses.entry(edge).or_default().push((face, forward));
        }
    }
    let mut partner: DetHashMap<EdgeId, (EdgeId, bool)> = DetHashMap::default();
    for pair in joined {
        let [a, b] = pair.edges;
        partner.insert(a, (b, pair.same_way));
        partner.insert(b, (a, pair.same_way));
    }
    // To the side of an edge the face lies on, where its loops fit its normal.
    let sign = |face| -> Result<f64, OperationsError> {
        let contradicts = face_loop_sense(topo, face)? == LoopSense::Contradicts;
        Ok(if contradicts { -1.0 } else { 1.0 })
    };
    let mut found = Vec::new();
    for face in choosing {
        let surface = topo.face(face)?.surface();
        let own_sign = sign(face)?;
        for (edge, forward) in face_edge_uses(topo, face)? {
            let only = |edge: EdgeId| uses.get(&edge).map(Vec::as_slice);
            let (other, along) = match (only(edge), partner.get(&edge)) {
                (Some(&[a, b]), _) => {
                    let (other, other_forward) = if a.0 == face { b } else { a };
                    (other, other_forward == forward)
                }
                (Some(&[_]), Some(&(beside, same_way))) => {
                    let Some(&[(other, other_forward)]) = only(beside) else {
                        continue;
                    };
                    (other, (other_forward == forward) == same_way)
                }
                _ => continue,
            };
            if other == face {
                continue;
            }
            let Some(probe) = EdgeProbe::read(topo, surface, edge, forward)? else {
                continue;
            };
            let normals = (
                foot_and_normal(surface, probe.middle),
                foot_and_normal(topo.face(other)?.surface(), probe.middle),
            );
            let (Some((_, normal)), Some((_, other_normal))) = normals else {
                continue;
            };
            let way = probe.left.cross(normal) * if along { 1.0 } else { -1.0 };
            let Ok(other_left) = other_normal.cross(way).normalize() else {
                continue;
            };
            let between: Vec3 = other_left * (own_sign * sign(other)?);
            if folds(topo, face, &probe, probe.left.dot(between)) {
                found.push(face);
                break;
            }
        }
    }
    Ok(found)
}

/// Whether a face on a ball or ring that leaves an edge at an angle of this
/// cosine to the next one folds back on it.
fn folds(topo: &Topology, face: FaceId, probe: &EdgeProbe, cosine: f64) -> bool {
    /// Less than two degrees.
    const SLIGHT: f64 = 0.9995;
    /// A quarter of one.
    const NONE: f64 = 0.99999;
    /// How far round its ball a face has to go on, in radians.
    const FAR: f64 = 1.4;

    if cosine <= SLIGHT {
        return false;
    }
    let surface = match topo.face(face) {
        Ok(face) => face.surface(),
        Err(_) => return false,
    };
    let FaceSurface::Sphere(sphere) = surface else {
        return cosine > NONE;
    };
    let out = probe.middle - sphere.center();
    let there = sphere.center() + out * FAR.cos() + probe.left * (sphere.radius() * FAR.sin());
    PreparedFaceTrim::new(topo, face)
        .is_ok_and(|trim| super::holds(&trim, surface, there) == Some(true))
}

/// Whether `faces`, a solid or a separate part of one, all of whose normals
/// point into the material, would bound a sound one as well with the normals
/// of only some faces on balls and rings turned.
///
/// That changes it by the whole ball, so that every other face has its
/// other side in the material if it lies in there. A cap of a ball written
/// inside out is, number for number, the rest of that ball with one normal
/// wrong.
///
/// # Errors
///
/// Returns an error if an entity a face refers to is missing.
pub fn inward_by_few_faces(topo: &Topology, faces: &[FaceId]) -> Result<bool, OperationsError> {
    let mut choosing = Vec::new();
    for &face in faces {
        let surface = topo.face(face)?.surface();
        if chooses_region(surface) {
            choosing.push(surface.clone());
        }
    }
    if choosing.is_empty() {
        return Ok(false);
    }
    // For each of those faces alone, and for all of them, whether the others
    // all lie in, and whether there are others.
    let mut alone = vec![(true, false); choosing.len()];
    let mut all = (true, false);
    for &face in faces {
        let surface = topo.face(face)?.surface();
        let Some(point) = point_inside(topo, face)? else {
            continue;
        };
        let mut held = 0;
        for (ball, seen) in choosing.iter().zip(&mut alone) {
            let is_in = holds(ball, point);
            held += usize::from(is_in);
            if !same_carrier(ball, surface) {
                *seen = (seen.0 && is_in, true);
            }
        }
        if !chooses_region(surface) {
            all = (all.0 && held % 2 == 1, true);
        }
    }
    Ok(alone.iter().chain([&all]).any(|&seen| seen == (true, true)))
}

/// Any point of a face off its boundary.
fn point_inside(topo: &Topology, face: FaceId) -> Result<Option<Point3>, OperationsError> {
    let surface = topo.face(face)?.surface();
    let Ok(trim) = PreparedFaceTrim::new(topo, face) else {
        return Ok(None);
    };
    for (edge, forward) in face_edge_uses(topo, face)?
        .into_iter()
        .take(MAX_PROBED_EDGES)
    {
        let found = EdgeProbe::read(topo, surface, edge, forward)?
            .and_then(|probe| probe.inside(&trim, surface));
        if let Some((point, _)) = found {
            return Ok(Some(point));
        }
    }
    Ok(None)
}

fn same_carrier(a: &FaceSurface, b: &FaceSurface) -> bool {
    /// As a share of the radius.
    const SAME: f64 = 1e-6;
    match (a, b) {
        (FaceSurface::Sphere(a), FaceSurface::Sphere(b)) => {
            (a.center() - b.center()).length() + (a.radius() - b.radius()).abs()
                <= SAME * a.radius()
        }
        (FaceSurface::Torus(a), FaceSurface::Torus(b)) => {
            (a.center() - b.center()).length()
                + (a.major_radius() - b.major_radius()).abs()
                + (a.minor_radius() - b.minor_radius()).abs()
                + a.z_axis().cross(b.z_axis()).length() * a.major_radius()
                <= SAME * a.minor_radius()
        }
        (
            FaceSurface::Plane { .. }
            | FaceSurface::Nurbs(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_),
            _,
        ) => false,
    }
}

/// For each of `faces` the separate part of them it belongs to.
///
/// Parts are numbered from zero by the first of their faces. Two faces are of
/// one part where they share a vertex or meet along one of the `joined` pairs
/// of edges, and where others lead from one to the other so.
///
/// # Errors
///
/// Returns an error if an entity a face refers to is missing.
pub fn separate_parts(
    topo: &Topology,
    faces: &[FaceId],
    joined: &[JoinedEdges],
) -> Result<Vec<usize>, OperationsError> {
    fn root(above: &mut [usize], mut at: usize) -> usize {
        while above[at] != at {
            above[at] = above[above[at]];
            at = above[at];
        }
        at
    }
    // The lower place stays on top.
    fn join(above: &mut [usize], a: usize, b: usize) {
        let (a, b) = (root(above, a), root(above, b));
        above[a.max(b)] = a.min(b);
    }
    let mut above: Vec<usize> = (0..faces.len()).collect();
    let mut at_vertex: DetHashMap<VertexId, usize> = DetHashMap::default();
    for (place, &face) in faces.iter().enumerate() {
        for vertex in face_vertices(topo, face)? {
            let first = *at_vertex.entry(vertex).or_insert(place);
            join(&mut above, first, place);
        }
    }
    for pair in joined {
        let [a, b] = pair.edges;
        let [a, b] = [topo.edge(a)?.start(), topo.edge(b)?.start()].map(|end| at_vertex.get(&end));
        if let (Some(&a), Some(&b)) = (a, b) {
            join(&mut above, a, b);
        }
    }
    let mut numbers: DetHashMap<usize, usize> = DetHashMap::default();
    Ok((0..faces.len())
        .map(|place| {
            let next = numbers.len();
            *numbers.entry(root(&mut above, place)).or_insert(next)
        })
        .collect())
}
