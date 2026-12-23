//! Trim membership of a point on a sphere face bounded by circular arcs that
//! lie on the sphere, whatever the number of supporting circles (RFC 0008 F2).
//!
//! The cap, great-circle and two-plane paths each take a restricted family; a
//! patch cut by three or more circles, which need not be convex (a sphere
//! protruding through several faces of a box), fell through to a chorded 3D
//! polygon projected onto one plane, which does not bound a strongly curved
//! patch.
//!
//! The face lies on one side of every one of its loops: the left for boolean
//! results, the right for some analytic shortcuts (the box-sphere octant),
//! since no rule fixes a winding. A consistently oriented shell has one side
//! throughout, so the side is measured exactly on a planar face of the same
//! shell sharing an edge, where the loop's Newell normal against the plane
//! normal gives it. A face of another shell tells nothing, even one on the
//! same edges: the two parts of a split body may wind opposite ways.
//! With no planar neighbour any planar face of the same shell tells it, and in
//! a shell with none (a cluster of balls) its corners do: read on the wrong
//! side, two faces run on through each other past the end of an edge they
//! share. Splines are read where no closed form tells: one that is exactly a
//! plane as a plane, any other at its corners.
//!
//! A shell may say nothing (a lens of two balls, a sheet of the one face), and
//! that is no vote for either side. A face in several shells lies on the side
//! told by those that say something; where they differ, the ones of the body
//! asked about decide. Only a face whose own shells all say nothing, or that is
//! in none, is read off a planar face on one of its edges anywhere in the
//! arena, and then, in a shell, on the left, the side every producer winds:
//! with its loops turned round a lens is, number for number, the union of its
//! two balls. A face of no shell with no such neighbour declines.
//!
//! Sides are read the way the shell validator reads orientation: a reversed
//! face traverses each loop edge the other way and turns its normal over, and
//! the two flips cancel. So the side a face lies on is the same on its stored
//! loop looking down its stored surface normal (the outward sphere normal, a
//! plane's stored normal) whether or not it is reversed. Reading the
//! neighbour's loop against its effective normal and flipping the sphere's
//! side for a reversed face, as this did first, turned the side over whenever
//! exactly one of the two faces was reversed: every patch of a sphere cut out
//! of a box read inside out, and a point in the cut-away ball read as
//! material (remus#2305).
//!
//! From the query point, walk a great circle and find the first boundary arc
//! it crosses: the point is inside exactly when the walk leaves the face
//! there. Every crossing is a closed-form circle-circle event on the sphere,
//! so no chord approximates the boundary. A walk that meets a vertex, touches
//! an arc tangentially or starts on the boundary proves nothing and the next
//! direction is tried; when every direction fails the test declines and the
//! caller keeps its previous path.

use remus_geometry::convert::certified_plane::certify_affine_nurbs_plane;
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::nurbs::projection::project_point_to_surface;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::surfaces::SphericalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::ShellId;
use remus_topology::sphere_trim::SphereTrim;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, WireId};

use crate::CheckError;

/// The least sine of a corner's turn, or between the two faces at an edge,
/// that tells a side.
const CLEAR_SINE: f64 = 1e-3;

#[derive(Debug, Clone)]
pub(super) struct SphereArcTrim(SphereTrim);

impl SphereArcTrim {
    pub(super) fn build(
        topo: &Topology,
        face_id: FaceId,
        sphere: &SphericalSurface,
        asked: &[FaceId],
    ) -> Result<Option<Self>, CheckError> {
        let face = topo.face(face_id)?;
        // Only look for a neighbouring plane after qualifying every arc.
        let Some(trim) = SphereTrim::build(topo, face, sphere, true)? else {
            return Ok(None);
        };
        let Some(left) = shell_winds_left_in(topo, face_id, asked)? else {
            return Ok(None);
        };
        Ok(Some(Self(trim.with_shell_side(left))))
    }

    pub(super) fn contains(&self, point: Point3) -> Option<bool> {
        self.0.contains(point)
    }
}

/// Whether faces around `face_id` lie left of their stored loops looking down
/// their stored surface normals: [`shell_winds_left_in`] with no body named.
///
/// # Errors
/// Returns an error when a topology lookup fails.
pub fn shell_winds_left(topo: &Topology, face_id: FaceId) -> Result<Option<bool>, CheckError> {
    shell_winds_left_in(topo, face_id, &[])
}

/// Whether faces around `face_id` lie left of their stored loops looking down
/// their stored surface normals, asked for the body with the faces `asked`
/// (empty where no body is meant).
///
/// Told by the shells that hold the face ([`told_by`]), those that say nothing
/// left out. Where they differ, the shells made up of `asked` faces decide, and
/// `None` is returned if there is none or they differ too. Where none says
/// anything, a flat face anywhere in the topology that shares an edge with this
/// one does, then the left for a face of some shell; `None` for a face of none.
///
/// # Errors
/// Returns an error when a topology lookup fails.
pub fn shell_winds_left_in(
    topo: &Topology,
    face_id: FaceId,
    asked: &[FaceId],
) -> Result<Option<bool>, CheckError> {
    let edges = boundary_edges(topo, face_id)?;
    let mut held = false;
    let mut told: Vec<(bool, &[FaceId])> = Vec::new();
    for (_, shell) in topo.shells().iter() {
        if shell.faces().contains(&face_id) {
            held = true;
            if let Some(left) = told_by(topo, &edges, shell.faces())? {
                told.push((left, shell.faces()));
            }
        }
    }
    let agreed = |told: &[(bool, &[FaceId])]| {
        let left = told.first()?.0;
        told.iter().all(|other| other.0 == left).then_some(left)
    };
    if told.is_empty() {
        for splines in [false, true] {
            for (_, face) in topo.faces().iter() {
                if let Some(left) = flat_face_side(topo, face, Some(&edges), splines)? {
                    return Ok(Some(left));
                }
            }
        }
        return Ok(held.then_some(true));
    }
    if agreed(&told).is_none() {
        let asked: DetHashSet<FaceId> = asked.iter().copied().collect();
        told.retain(|(_, faces)| faces.iter().all(|face| asked.contains(face)));
    }
    Ok(agreed(&told))
}

/// Whether the faces of a body, given by its shells, fix the side its sphere
/// faces lie on: every shell with a sphere face says something, and no other
/// shell of the topology holds one of those faces.
///
/// What was read off a body's content alone may be kept under that content;
/// where this fails, the sides [`shell_winds_left`] gives belong with it.
///
/// # Errors
/// Returns an error when a topology lookup fails.
pub fn sphere_sides_are_told_within(
    topo: &Topology,
    shells: &[ShellId],
) -> Result<bool, CheckError> {
    let mut spheres: DetHashSet<FaceId> = DetHashSet::default();
    for &shell in shells {
        let faces = topo.shell(shell)?.faces();
        let before = spheres.len();
        for &face in faces {
            if matches!(topo.face(face)?.surface(), FaceSurface::Sphere(_)) {
                spheres.insert(face);
            }
        }
        if spheres.len() > before && told_by(topo, &[], faces)?.is_none() {
            return Ok(false);
        }
    }
    Ok(spheres.is_empty()
        || topo.shells().iter().all(|(id, shell)| {
            shells.contains(&id) || !shell.faces().iter().any(|face| spheres.contains(face))
        }))
}

/// Every edge of a face's wires.
fn boundary_edges(topo: &Topology, face_id: FaceId) -> Result<Vec<EdgeId>, CheckError> {
    let face = topo.face(face_id)?;
    let mut edges = Vec::new();
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        edges.extend(topo.wire(wire)?.edges().iter().map(OrientedEdge::edge));
    }
    Ok(edges)
}

/// The side one shell's faces tell they lie on of their stored loops; `None`
/// where they say nothing.
///
/// Read off the first planar face on one of `edges`: its stored loop's Newell
/// normal points along its stored plane normal exactly when an outer loop winds
/// the face on its left (an inner loop the other way). The stored normal, not
/// the effective one: a reversed plane traverses its loop the other way too
/// (see the module documentation). With no such face, read off any planar face,
/// else off the corners, and only then the same way round off spline faces.
/// Whether anything is said does not depend on `edges`.
fn told_by(
    topo: &Topology,
    edges: &[EdgeId],
    faces: &[FaceId],
) -> Result<Option<bool>, CheckError> {
    for splines in [false, true] {
        for on in [Some(edges), None] {
            for &face in faces {
                if let Some(left) = flat_face_side(topo, topo.face(face)?, on, splines)? {
                    return Ok(Some(left));
                }
            }
        }
        let found = if splines {
            // A spline's normal takes a projection: the corners nearby first.
            let mut near = Vec::new();
            let mut far = Vec::new();
            for &face in faces {
                let beside = boundary_edges(topo, face)?
                    .iter()
                    .any(|edge| edges.contains(edge));
                if beside { &mut near } else { &mut far }.push(face);
            }
            near.append(&mut far);
            corners_wind_left(topo, &near, true)?
        } else {
            corners_wind_left(topo, faces, false)?
        };
        if found.is_some() {
            return Ok(found);
        }
    }
    Ok(None)
}

/// The side a flat face lies on of its loops, read off the first that tells:
/// a plane, or with `splines` a spline that is exactly one. With `on` only the
/// loops that use one of those edges are read.
fn flat_face_side(
    topo: &Topology,
    face: &Face,
    on: Option<&[EdgeId]>,
    splines: bool,
) -> Result<Option<bool>, CheckError> {
    let flat = match face.surface() {
        FaceSurface::Plane { .. } => !splines,
        FaceSurface::Nurbs(_) => splines,
        FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => false,
    };
    if !flat {
        return Ok(None);
    }
    let mut normal = None;
    for (k, wire) in std::iter::once(face.outer_wire())
        .chain(face.inner_wires().iter().copied())
        .enumerate()
    {
        if let Some(edges) = on
            && !topo
                .wire(wire)?
                .edges()
                .iter()
                .any(|oriented| edges.contains(&oriented.edge()))
        {
            continue;
        }
        let normal = match normal {
            Some(normal) => normal,
            None => match flat_normal(face.surface()) {
                Some(found) => *normal.insert(found),
                None => return Ok(None),
            },
        };
        if let Some(left) = planar_loop_side(topo, wire, k == 0, normal)? {
            return Ok(Some(left));
        }
    }
    Ok(None)
}

/// The stored normal of a plane, or of a spline that is exactly one.
fn flat_normal(surface: &FaceSurface) -> Option<Vec3> {
    match surface {
        FaceSurface::Plane { normal, .. } => Some(*normal),
        FaceSurface::Nurbs(spline) => {
            certify_affine_nurbs_plane(spline, Tolerance::new().linear).map(|plane| plane.normal())
        }
        FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_) => None,
    }
}

/// The side `faces` lie on of their stored loops, read off the first corner
/// that tells: two faces that share an edge and cross at an angle cannot both
/// fill more than half a turn at its end, as both would then hold the edge's
/// run beyond it, where their surfaces go through each other. Where both loops
/// turn right there, the faces lie on their right, and where both turn left,
/// on their left. Every corner of three faces has such a pair. `None` where no
/// corner is sharp enough, or its edges or faces are of a kind that is not
/// read; a spline face only with `splines`.
fn corners_wind_left(
    topo: &Topology,
    faces: &[FaceId],
    splines: bool,
) -> Result<Option<bool>, CheckError> {
    // Per edge and end of it: the first face's loop turn and normal there.
    let mut turns: DetHashMap<(EdgeId, bool), (f64, Vec3)> = DetHashMap::default();
    for &face in faces {
        let face = topo.face(face)?;
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let edges = topo.wire(wire)?.edges();
            for (i, &into) in edges.iter().enumerate() {
                let out_of = edges[(i + 1) % edges.len()];
                let Some((at, arriving)) = run(topo, into, true)? else {
                    continue;
                };
                let Some((_, leaving)) = run(topo, out_of, false)? else {
                    continue;
                };
                let normal = match face.surface() {
                    FaceSurface::Nurbs(spline) if splines => {
                        let edge = topo.edge(into.edge())?;
                        let corner = topo.vertex(into.oriented_end(edge))?;
                        spline_normal(spline, corner)
                    }
                    surface => closed_form_normal(surface, at),
                };
                let Some(normal) = normal else {
                    continue;
                };
                let turn = arriving.cross(leaving).dot(normal);
                if turn.abs() < CLEAR_SINE {
                    continue;
                }
                for end in [
                    (into.edge(), into.is_forward()),
                    (out_of.edge(), !out_of.is_forward()),
                ] {
                    let Some((other, across)) = turns.insert(end, (turn, normal)) else {
                        continue;
                    };
                    if (other > 0.0) == (turn > 0.0) && across.cross(normal).length() >= CLEAR_SINE
                    {
                        return Ok(Some(turn > 0.0));
                    }
                }
            }
        }
    }
    Ok(None)
}

/// Where a loop's use of an edge ends, or else begins, and the way it runs
/// there; `None` for a spline, which may turn off at the end of its trim into
/// a stretch the edge does not use.
fn run(
    topo: &Topology,
    oriented: OrientedEdge,
    ending: bool,
) -> Result<Option<(Point3, Vec3)>, CheckError> {
    let edge = topo.edge(oriented.edge())?;
    if matches!(edge.curve(), EdgeCurve::NurbsCurve(_)) {
        return Ok(None);
    }
    let start = topo.vertex(edge.start())?.point();
    let end = topo.vertex(edge.end())?.point();
    let Ok((t0, t1)) = edge.strict_domain() else {
        return Ok(None);
    };
    let last = ending == oriented.is_forward();
    let (at, t) = if last { (end, t1) } else { (start, t0) };
    let along = edge.curve().tangent_with_endpoints(t, start, end);
    let onward = if (t1 > t0) == oriented.is_forward() {
        along
    } else {
        -along
    };
    Ok(onward.normalize().ok().map(|onward| (at, onward)))
}

/// The stored normal of a surface that has one at every point near it.
fn closed_form_normal(surface: &FaceSurface, at: Point3) -> Option<Vec3> {
    let normal = match surface {
        FaceSurface::Plane { normal, .. } => *normal,
        FaceSurface::Sphere(sphere) => at - sphere.center(),
        FaceSurface::Cylinder(cylinder) => {
            let out = at - cylinder.origin();
            out - cylinder.axis() * out.dot(cylinder.axis())
        }
        FaceSurface::Cone(_) | FaceSurface::Torus(_) | FaceSurface::Nurbs(_) => return None,
    };
    normal.normalize().ok()
}

/// The stored normal of a spline at the foot of a corner on it; `None` where
/// the corner is off the spline or on a crease of it.
fn spline_normal(spline: &NurbsSurface, corner: &Vertex) -> Option<Vec3> {
    let near = corner.tolerance().max(Tolerance::new().linear);
    let foot = project_point_to_surface(spline, corner.point(), Tolerance::new().linear).ok()?;
    let creased = |knots: &[f64], degree: usize, at: f64| {
        let (first, last) = (knots[degree], knots[knots.len() - 1 - degree]);
        let hair = 1e-9 * (last - first);
        let inside = at - first > hair && last - at > hair;
        inside
            && knots
                .iter()
                .filter(|&&knot| (knot - at).abs() <= hair)
                .count()
                >= degree
    };
    if foot.distance > near
        || creased(spline.knots_u(), spline.degree_u(), foot.u)
        || creased(spline.knots_v(), spline.degree_v(), foot.v)
    {
        return None;
    }
    spline.normal(foot.u, foot.v).ok()
}

/// Whether a planar face lies left of one of its loops looking down its
/// stored `normal`; `None` for a loop with no extent.
fn planar_loop_side(
    topo: &Topology,
    wire: WireId,
    outer: bool,
    normal: Vec3,
) -> Result<Option<bool>, CheckError> {
    let along = crate::util::polygon_normal(&crate::util::wire_polygon(topo, wire)?).dot(normal);
    // A degenerate loop's Newell normal is a placeholder.
    Ok((along.abs() >= 0.5).then_some((along > 0.0) == outer))
}
