//! A taper that makes faces of a convex planar body vanish.
//!
//! Walls that lean toward each other can meet below the top of a body: the
//! top is then gone, and the walls meet along a ridge or at an apex, or run
//! into a wall the draft leaves alone. No corner of the source slides to those
//! places, so the construction by relocated corners refuses.
//!
//! A body whose every vertex is certain to lie inside the plane of its every
//! face is convex and is what those planes enclose, so the drafted body is what the tapered
//! planes enclose. Its edges are read from the planes, two at a time, each cut
//! to where all the others allow it, and its corners are solved again from
//! every plane that meets there. Nothing here moves a plane or closes a gap:
//! where the edges do not bound each face in one cycle there is no answer.
//!
//! No concavity is small enough to pass. Where two walls are nearly one plane
//! and one of them is drafted, the body keeps what is inside both of them if
//! their edge is convex, and what is inside either if it is concave: a whole
//! wedge apart, however slightly the edge turns.

use std::collections::{BTreeMap, BTreeSet};

use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{FaceId, FaceSurface};

use super::{MIN_DRAFT_AXIS_SINE, Plane, faces_at_vertex, resolve_corner, wire_vertices};
use crate::OperationsError;
use crate::boolean::FaceSpec;

/// Most faces read here: every pair of planes is cut by every other.
const MAX_FACES: usize = 256;

/// How far inside a plane every corner off its face has to be, in linear
/// tolerances, for the edges of that face to be certain to be convex.
///
/// Corners within one tolerance of the carrier of a face `w` wide leave the
/// plane through them turned from it by at most `2 / w` tolerances, and so for
/// the face across an edge. A corner of the narrower one this far inside the
/// other's carrier sets the carriers at more than both turns together, so the
/// corners and the carriers read the edge alike.
const CLEAR: f64 = 4.0;

/// An edge of the enclosed body: the faces it is on and its two ends.
struct Edge {
    faces: [usize; 2],
    ends: [Point3; 2],
}

/// The drafted faces and their neighbours after a taper from `before` to
/// `after`, each with the position of its source face; a source face without
/// one is gone. `None` where the body is not convex and planar, or a drafted
/// face itself would vanish, or the tapered planes enclose nothing certain.
pub(super) fn specs(
    topo: &Topology,
    all_faces: &[FaceId],
    drafted: &[bool],
    [before, after]: [&[Option<Plane>]; 2],
) -> Result<Option<Vec<(usize, FaceSpec)>>, OperationsError> {
    let planar = |planes: &[Option<Plane>]| planes.iter().copied().collect::<Option<Vec<_>>>();
    let (Some(old), Some(new)) = (planar(before), planar(after)) else {
        return Ok(None);
    };
    let tol = Tolerance::new().linear;
    let Some(corners) = convex_corners(topo, all_faces, &old, tol)? else {
        return Ok(None);
    };

    // A plane that bounds nothing, or only a stretch no wider than the
    // tolerance, is dropped, and the others are read without it.
    let mut kept: Vec<usize> = (0..new.len()).collect();
    let edges = loop {
        let Some(edges) = edges(&new, &kept, corners[0], tol) else {
            return Ok(None);
        };
        let sides = |face: usize| edges.iter().filter(|e| e.faces.contains(&face)).count();
        let (stay, gone): (Vec<_>, Vec<_>) = kept.iter().partition(|&&face| sides(face) >= 3);
        if gone.is_empty() {
            break edges;
        }
        if gone.iter().any(|&face: &usize| drafted[face]) {
            return Ok(None);
        }
        kept = stay;
    };

    // The corners: ends of edges at one place, solved from all planes there.
    let mut places: Vec<(Point3, BTreeSet<usize>)> = Vec::new();
    let mut joined: Vec<[usize; 2]> = Vec::with_capacity(edges.len());
    for edge in &edges {
        joined.push(edge.ends.map(|end| {
            let near = places.iter().position(|(p, _)| (*p - end).length() <= tol);
            let at = near.unwrap_or_else(|| {
                places.push((end, BTreeSet::new()));
                places.len() - 1
            });
            places[at].1.extend(edge.faces);
            at
        }));
    }
    let mut points = Vec::with_capacity(places.len());
    for (i, (place, faces)) in places.iter().enumerate() {
        let solved = resolve_corner(faces, after, all_faces, i, tol, &mut Vec::new());
        let Ok(point) = solved else { return Ok(None) };
        // A corner the taper leaves alone stays bit for bit where it was.
        let kept = corners.iter().find(|c| (**c - point).length() <= tol);
        let point = kept.copied().unwrap_or(point);
        let inside = new.iter().all(|plane| plane.distance(point) <= tol);
        if !inside || (point - *place).length() > 2.0 * tol {
            return Ok(None);
        }
        points.push(point);
    }
    if points.len() + kept.len() != edges.len() + 2 {
        return Ok(None);
    }

    let mut specs = Vec::with_capacity(kept.len());
    for &face in &kept {
        let sides = edges.iter().zip(&joined);
        let sides: Vec<_> = sides
            .filter(|(edge, _)| edge.faces.contains(&face))
            .map(|(_, ends)| *ends)
            .collect();
        let Some(cycle) = cycle(&sides) else {
            return Ok(None);
        };
        let mut outline: Vec<Point3> = cycle.into_iter().map(|i| points[i]).collect();
        let source = topo.face(all_faces[face])?;
        let stored: Vec<Point3> = wire_vertices(topo, source.outer_wire())?
            .into_iter()
            .map(|v| topo.vertex(v).map(remus_topology::vertex::Vertex::point))
            .collect::<Result<_, _>>()?;
        // Round the outline the way the source runs.
        let turn = |outline: &[Point3], plane: Plane| area(outline).dot(plane.normal);
        if turn(&outline, new[face]) * turn(&stored, old[face]) < 0.0 {
            outline.reverse();
        }
        specs.push((
            face,
            spec(topo, all_faces[face], drafted[face], new[face], outline)?,
        ));
    }
    Ok(Some(specs))
}

/// The face rebuilt on `outline`: on its tapered plane when it is drafted, and
/// on its own surface otherwise.
fn spec(
    topo: &Topology,
    face: FaceId,
    drafted: bool,
    plane: Plane,
    outline: Vec<Point3>,
) -> Result<FaceSpec, OperationsError> {
    if !drafted {
        return Ok(FaceSpec::Existing {
            face,
            outer: Some(outline),
        });
    }
    let reversed = topo.face(face)?.is_reversed();
    let normal = if reversed {
        -plane.normal
    } else {
        plane.normal
    };
    let d = crate::dot_normal_point(normal, outline[0]);
    Ok(FaceSpec::Surface {
        vertices: outline,
        surface: FaceSurface::Plane { normal, d },
        reversed,
        inner_wires: vec![],
    })
}

/// The corners of a body that is convex and bounded by whole planar faces
/// with straight edges; `None` for any other.
///
/// Convex means that every corner is on the planes of its own faces, to `tol`,
/// and more than [`CLEAR`] times that inside every other. Two faces on one
/// plane, and a corner on fewer than three faces, are boundaries the planes
/// alone cannot give back.
fn convex_corners(
    topo: &Topology,
    all_faces: &[FaceId],
    planes: &[Plane],
    tol: f64,
) -> Result<Option<Vec<Point3>>, OperationsError> {
    if all_faces.len() > MAX_FACES {
        return Ok(None);
    }
    for (i, plane) in planes.iter().enumerate() {
        let along = |other: &Plane| {
            plane.normal.dot(other.normal) > 0.0
                && plane.normal.cross(other.normal).length() <= MIN_DRAFT_AXIS_SINE
        };
        if planes[..i].iter().any(along) {
            return Ok(None);
        }
        let face = topo.face(all_faces[i])?;
        if !face.inner_wires().is_empty() {
            return Ok(None);
        }
        for use_ in topo.wire(face.outer_wire())?.edges() {
            if !matches!(topo.edge(use_.edge())?.curve(), EdgeCurve::Line) {
                return Ok(None);
            }
        }
    }
    let mut corners = Vec::new();
    for (vertex, faces) in faces_at_vertex(topo, all_faces)? {
        let Some(vertex) = topo.vertex_id_from_index(vertex) else {
            return Ok(None);
        };
        let point = topo.vertex(vertex)?.point();
        let holds = |(i, plane): (usize, &Plane)| {
            let over = plane.distance(point);
            if faces.contains(&i) {
                over.abs() <= tol
            } else {
                over < -CLEAR * tol
            }
        };
        if faces.len() < 3 || !planes.iter().enumerate().all(holds) {
            return Ok(None);
        }
        corners.push(point);
    }
    Ok((!corners.is_empty()).then_some(corners))
}

/// The edges longer than `tol` of what the planes `kept` enclose, read about
/// `origin`; `None` where they leave it open.
fn edges(planes: &[Plane], kept: &[usize], origin: Point3, tol: f64) -> Option<Vec<Edge>> {
    let offset = |i: usize| -planes[i].distance(origin);
    let mut edges = Vec::new();
    for (at, &i) in kept.iter().enumerate() {
        for &j in &kept[at + 1..] {
            let (a, b) = (planes[i].normal, planes[j].normal);
            let cross = a.cross(b);
            let sine = cross.length();
            if sine <= MIN_DRAFT_AXIS_SINE {
                continue;
            }
            let along = cross * (1.0 / sine);
            // The point of both planes nearest to the origin.
            let foot =
                (b.cross(cross) * offset(i) + cross.cross(a) * offset(j)) * (1.0 / (sine * sine));
            let (mut low, mut high) = (f64::NEG_INFINITY, f64::INFINITY);
            for &k in kept.iter().filter(|&&k| k != i && k != j) {
                let normal = planes[k].normal;
                let (rate, room) = (normal.dot(along), offset(k) - normal.dot(foot));
                if rate.abs() <= MIN_DRAFT_AXIS_SINE {
                    // Beside the line all along, or it cuts all of it off.
                    if room < -tol {
                        high = f64::NEG_INFINITY;
                    }
                } else if rate > 0.0 {
                    high = high.min(room / rate);
                } else {
                    low = low.max(room / rate);
                }
            }
            if high - low <= tol {
                continue;
            }
            if !(low.is_finite() && high.is_finite()) {
                return None;
            }
            edges.push(Edge {
                faces: [i, j],
                ends: [low, high].map(|t| origin + foot + along * t),
            });
        }
    }
    Some(edges)
}

/// The corners of one closed cycle that runs once along every one of `sides`.
fn cycle(sides: &[[usize; 2]]) -> Option<Vec<usize>> {
    let mut beside: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for &[a, b] in sides {
        beside.entry(a).or_default().push(b);
        beside.entry(b).or_default().push(a);
    }
    if beside.len() < 3 || beside.values().any(|next| next.len() != 2) {
        return None;
    }
    let first = *beside.keys().next()?;
    let (mut from, mut at) = (first, beside[&first][0]);
    let mut cycle = vec![first];
    while at != first {
        cycle.push(at);
        let next = &beside[&at];
        let to = if next[0] == from { next[1] } else { next[0] };
        (from, at) = (at, to);
    }
    (cycle.len() == sides.len()).then_some(cycle)
}

/// Twice the vector area of a flat outline.
fn area(outline: &[Point3]) -> Vec3 {
    let first = outline[0];
    outline
        .windows(2)
        .fold(Vec3::new(0.0, 0.0, 0.0), |sum, side| {
            sum + (side[0] - first).cross(side[1] - first)
        })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use remus_topology::builder::make_planar_face;
    use remus_topology::explorer::solid_faces;

    use super::*;

    /// Two walls 1e-3 wide with a dent of 1e-8 between them, each on a plane
    /// that leans about its middle until its corners are all but the tolerance
    /// off it. The planes bulge, and each has the end of the other wall inside
    /// it by 2.8 tolerances: one tolerance would not tell.
    #[test]
    fn leaning_planes_do_not_turn_a_dent_into_a_bulge() {
        let (wide, tol) = (1e-3, 1e-7);
        let build = |dent: f64| {
            let outline = [
                (0.0, 0.0),
                (wide, 0.0),
                (2.0 * wide, -dent),
                (2.0 * wide, 1.0),
                (0.0, 1.0),
            ]
            .map(|(x, y)| Point3::new(x, y, 0.0));
            let mut topo = Topology::new();
            let face = make_planar_face(&mut topo, &outline, tol).unwrap();
            let up = Vec3::new(0.0, 0.0, 1.0);
            let body = crate::extrude::extrude(&mut topo, face, up, 2.0).unwrap();
            let faces = solid_faces(&topo, body).unwrap();
            let planes: Option<Vec<_>> = super::super::face_planes(&topo, &faces)
                .unwrap()
                .into_iter()
                .collect();
            (topo, faces, planes.unwrap())
        };
        let read = |topo: &Topology, faces: &[FaceId], planes: &[Plane]| {
            convex_corners(topo, faces, planes, tol).unwrap().is_some()
        };

        let (topo, faces, mut planes) = build(1e-8);
        let mut leaned = 0;
        for plane in planes.iter_mut().filter(|plane| plane.normal.y() < -0.9) {
            // The wall at the origin leans to -x, and the other to +x.
            let first = plane.normal.x().abs() < 1e-9;
            let (lean, middle) = if first {
                (-1.9e-4, Point3::new(0.5 * wide, 0.0, 0.0))
            } else {
                (1.9e-4, Point3::new(1.5 * wide, -5e-9, 0.0))
            };
            let normal = Vec3::new(lean, -1.0, 0.0).normalize().unwrap();
            let d = crate::dot_normal_point(normal, middle);
            *plane = Plane { normal, d };
            leaned += 1;
        }
        assert_eq!(leaned, 2);
        assert!(!read(&topo, &faces, &planes));

        // A bulge that is one by the corners and the planes alike.
        let (topo, faces, planes) = build(-1e-6);
        assert!(read(&topo, &faces, &planes));
    }
}
