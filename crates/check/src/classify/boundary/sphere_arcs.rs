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
//! share. A shell without a corner either (a lens of two balls) is read on the
//! left, the side every producer winds: with its loops turned round a lens is,
//! number for number, the union of its two balls. A face of no shell declines.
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

use remus_math::det_hash::DetHashMap;
use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::sphere_trim::SphereTrim;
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
    ) -> Result<Option<Self>, CheckError> {
        let face = topo.face(face_id)?;
        // Only look for a neighbouring plane after qualifying every arc.
        let Some(trim) = SphereTrim::build(topo, face, sphere, true)? else {
            return Ok(None);
        };
        let Some(left) = shell_winds_left(topo, face_id)? else {
            return Ok(None);
        };
        Ok(Some(Self(trim.with_shell_side(left))))
    }

    pub(super) fn contains(&self, point: Point3) -> Option<bool> {
        self.0.contains(point)
    }
}

/// Whether faces around `face_id` lie left of their stored loops looking down
/// their stored surface normals.
///
/// Only the faces of its own shell tell. Read off the first planar one that
/// shares an edge with it: its stored loop's Newell normal points along its
/// stored plane normal exactly when an outer loop winds the face on its left
/// (an inner loop the other way). The stored normal, not the effective one: a
/// reversed plane traverses its loop the other way too (see the module
/// documentation). With no such face, read off any planar face of the shell,
/// else off its corners, and on the left in a shell without either; `None`
/// for a face of no shell, or of shells that disagree.
///
/// # Errors
/// Returns an error when a topology lookup fails.
pub fn shell_winds_left(topo: &Topology, face_id: FaceId) -> Result<Option<bool>, CheckError> {
    let mut side = None;
    for (_, shell) in topo.shells().iter() {
        if !shell.faces().contains(&face_id) {
            continue;
        }
        let left = faces_wind_left(topo, face_id, shell.faces())?;
        if side.is_some_and(|other| other != left) {
            return Ok(None);
        }
        side = Some(left);
    }
    Ok(side)
}

/// [`shell_winds_left`] in one shell of the face, given by its faces.
fn faces_wind_left(topo: &Topology, face_id: FaceId, faces: &[FaceId]) -> Result<bool, CheckError> {
    let face = topo.face(face_id)?;
    let mut edges = Vec::new();
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        edges.extend(topo.wire(wire)?.edges().iter().map(OrientedEdge::edge));
    }
    for beside in [true, false] {
        for &other in faces {
            if other == face_id {
                continue;
            }
            let face = topo.face(other)?;
            let FaceSurface::Plane { normal, .. } = face.surface() else {
                continue;
            };
            for (k, wire) in std::iter::once(face.outer_wire())
                .chain(face.inner_wires().iter().copied())
                .enumerate()
            {
                let shares = || -> Result<bool, CheckError> {
                    let uses = topo.wire(wire)?.edges();
                    Ok(uses.iter().any(|use_| edges.contains(&use_.edge())))
                };
                if (!beside || shares()?)
                    && let Some(left) = planar_loop_side(topo, wire, k == 0, *normal)?
                {
                    return Ok(left);
                }
            }
        }
    }
    Ok(corners_wind_left(topo, faces)?.unwrap_or(true))
}

/// The side `faces` lie on of their stored loops, read off the first corner
/// that tells: two faces that share an edge and cross at an angle cannot both
/// fill more than half a turn at its end, as both would then hold the edge's
/// run beyond it, where their surfaces go through each other. Where both loops
/// turn right there, the faces lie on their right, and where both turn left,
/// on their left. Every corner of three faces has such a pair. `None` where no
/// corner is sharp enough, or its edges or faces are of a kind that is not
/// read.
fn corners_wind_left(topo: &Topology, faces: &[FaceId]) -> Result<Option<bool>, CheckError> {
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
                let Some(normal) = closed_form_normal(face.surface(), at) else {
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
