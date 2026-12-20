//! Direct re-intersection of a simple polyhedron's supporting planes.

use std::collections::BTreeMap;

use remus_math::mat::Mat4;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{face_vertices, solid_edges};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;

use super::{clear_plane_trims, rotate, translation, unsupported};
use crate::{OperationsError, dot_normal_point};

struct Support {
    id: FaceId,
    vertices: Vec<VertexId>,
    before: Vec3,
    after: Vec3,
    moved: bool,
}

#[derive(Clone, Copy)]
struct Path {
    start: Point3,
    end: Point3,
    axes: [Vec3; 3],
}

impl Path {
    // The difference of the projections is affine throughout a translation.
    fn behind(&self, other: &Self, axis: Vec3) -> bool {
        let eps = Tolerance::new().linear;
        (other.start - self.start).dot(axis) > eps && (other.end - self.end).dot(axis) > eps
    }
}

fn solve(
    p: Point3,
    incident: &[&Support],
    m: &Mat4,
    translating: bool,
) -> Result<Path, OperationsError> {
    let &[a, b, c] = incident else {
        return Err(unsupported("expected three planar supports at each corner"));
    };
    let old = a.before.dot(b.before.cross(c.before));
    let [u, v, w] = [a.after, b.after, c.after];
    let det = u.dot(v.cross(w));
    // With at most one turning plane the determinant is linear when
    // interpolating the plane equations. Its sign must never change.
    if old.abs() <= Tolerance::new().angular || det * old.signum() <= Tolerance::new().angular {
        return Err(unsupported("singular or inverted corner"));
    }
    // Solve relative to the old corner to avoid subtracting large offsets.
    let delta = if translating {
        translation(m)
    } else {
        m.mul_point(p) - p
    };
    let shift = |plane: &Support| {
        if plane.moved {
            plane.after.dot(delta)
        } else {
            0.0
        }
    };
    let offset =
        (v.cross(w) * shift(a) + w.cross(u) * shift(b) + u.cross(v) * shift(c)) * det.recip();
    let end = p + offset;
    if !end.0.iter().all(|x| x.is_finite())
        || incident.iter().any(|plane| {
            let residual = plane.after.dot(end - p) - shift(plane);
            !residual.is_finite() || residual.abs() > Tolerance::new().linear
        })
    {
        return Err(unsupported("corner does not resolve on its supports"));
    }
    Ok(Path {
        start: p,
        end,
        axes: [a.before, b.before, c.before],
    })
}

type Corners = BTreeMap<VertexId, Path>;

// A convex polyhedron is the intersection of its inward half-spaces.
// Moving just one support inwards gives a subset of the original body.
// If every old vertex is strictly outside the new half-space, that subset
// is empty. Only run this proof when ordinary separation already failed.
fn excludes_material(
    topo: &Topology,
    solid: SolidId,
    planes: &[Support],
    points: &Corners,
    delta: Vec3,
) -> Result<bool, OperationsError> {
    for id in solid_edges(topo, solid)? {
        if !matches!(topo.edge(id)?.curve(), EdgeCurve::Line) {
            return Ok(false);
        }
    }
    for support in planes {
        let a = points[&support.vertices[0]].start;
        let n = support.before;
        let shift = if support.moved {
            delta
        } else {
            Vec3::new(0., 0., 0.)
        };
        for (&id, path) in points {
            if !support.moved && support.vertices.contains(&id) {
                continue;
            }
            let d = path.start - a;
            let scale =
                d.0.into_iter()
                    .chain(shift.0)
                    .map(f64::abs)
                    .fold(0., f64::max);
            let margin = Tolerance::new().linear + 32. * f64::EPSILON * scale;
            let side = (d - shift).dot(n);
            if !side.is_finite() || (if support.moved { side } else { -side }) <= margin {
                return Ok(false);
            }
            // The old moved plane must also be a supporting plane.
            if support.moved && !support.vertices.contains(&id) && d.dot(n) >= -margin {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

fn check_faces(
    planes: &[Support],
    points: &Corners,
    translating: bool,
) -> Result<(), OperationsError> {
    for face in planes {
        let origin = points[&face.vertices[0]];
        for (&id, p) in points {
            if face.vertices.contains(&id) {
                continue;
            }
            let clear = if translating {
                // Any common strict separator suffices, including an axis in
                // the plane of two disjoint patches on the same support.
                std::iter::once(face.before).chain(p.axes).any(|axis| {
                    face.vertices.iter().all(|v| p.behind(&points[v], axis))
                        || face.vertices.iter().all(|v| points[v].behind(p, axis))
                })
            } else {
                // Convex cut by one turning plane. Its corners slide on
                // fixed lines between their endpoint positions, while all
                // off-plane corners stay put. Thus every nonincidence stays
                // strictly inside throughout interpolation of the equations.
                (p.start - origin.start).dot(face.before) < -Tolerance::new().linear
                    && (p.end - origin.end).dot(face.after) < -Tolerance::new().linear
            };
            if !clear {
                return Err(unsupported("a corner may reach a nonincident face"));
            }
        }
    }
    Ok(())
}

fn check_edges(
    topo: &Topology,
    solid: SolidId,
    points: &Corners,
    translating: bool,
) -> Result<(), OperationsError> {
    let mut edges = Vec::new();
    for id in solid_edges(topo, solid)? {
        let edge = topo.edge(id)?;
        if !matches!(edge.curve(), EdgeCurve::Line) {
            return Err(unsupported("planar re-trimming requires straight edges"));
        }
        let (a, b) = (edge.start(), edge.end());
        let axis = (points[&b].start - points[&a].start).normalize()?;
        if !points[&a].behind(&points[&b], axis) {
            return Err(unsupported("a boundary edge collapses or reverses"));
        }
        edges.push([a, b]);
    }
    if translating {
        // A first contact can also be edge-interior to edge-interior.
        // Adjacent edges cannot overlap without a singular corner.
        for (i, pair) in edges.iter().enumerate() {
            for other in &edges[..i] {
                if pair.iter().any(|v| other.contains(v)) {
                    continue;
                }
                let before = |axis| {
                    pair.iter()
                        .all(|a| other.iter().all(|b| points[a].behind(&points[b], axis)))
                };
                // Opposite tetrahedron edges share a projected endpoint on
                // every incident face normal. Their common perpendicular
                // also gives a fixed candidate axis. The same strict test
                // must hold at both ends for all four endpoint pairs.
                let skew = || {
                    let a = points[&pair[1]].start - points[&pair[0]].start;
                    let b = points[&other[1]].start - points[&other[0]].start;
                    a.cross(b)
                        .normalize()
                        .is_ok_and(|n| before(n) || before(-n))
                };
                if !pair
                    .iter()
                    .chain(other)
                    .flat_map(|v| points[v].axes)
                    .any(|axis| before(axis) || before(-axis))
                    && !skew()
                {
                    return Err(unsupported("two disjoint edges may meet during the move"));
                }
            }
        }
    }
    Ok(())
}

pub(super) fn retrim(
    topo: &mut Topology,
    solid: SolidId,
    all: &[FaceId],
    selected: &[FaceId],
    m: &Mat4,
    translating: bool,
) -> Result<(), OperationsError> {
    if !translating && selected.len() != 1 {
        return Err(unsupported("only one planar support may turn"));
    }
    let mut planes = Vec::new();
    for &id in all {
        let face = topo.face(id)?;
        let Some(before) = face.effective_plane_normal() else {
            return Err(unsupported(
                "a planar move requires planar neighbours throughout",
            ));
        };
        let vertices = face_vertices(topo, id)?;
        if vertices.len() < 3 || !face.inner_wires().is_empty() {
            return Err(unsupported("expected one polygon per planar support"));
        }
        let moved = selected.contains(&id);
        let after = if moved && !translating {
            rotate(m, before).normalize()?
        } else {
            before
        };
        planes.push(Support {
            id,
            vertices,
            before,
            after,
            moved,
        });
    }
    let mut incident: BTreeMap<VertexId, Vec<&Support>> = BTreeMap::new();
    for face in &planes {
        for &id in &face.vertices {
            incident.entry(id).or_default().push(face);
        }
    }
    let mut points = Corners::new();
    for (id, at) in incident {
        points.insert(id, solve(topo.vertex(id)?.point(), &at, m, translating)?);
    }
    if let Err(err) = check_faces(&planes, &points, translating) {
        if translating
            && selected.len() == 1
            && excludes_material(topo, solid, &planes, &points, translation(m))?
        {
            return Err(super::invalid(
                "translated support excludes the whole solid",
            ));
        }
        return Err(err);
    }
    check_edges(topo, solid, &points, translating)?;
    for (&id, path) in &points {
        topo.vertex_mut(id)?.set_point(path.end);
    }
    for plane in planes {
        if plane.moved {
            let face = topo.face_mut(plane.id)?;
            let normal = if face.is_reversed() {
                -plane.after
            } else {
                plane.after
            };
            face.set_surface(FaceSurface::Plane {
                normal,
                d: dot_normal_point(normal, points[&plane.vertices[0]].end),
            });
        }
        clear_plane_trims(topo, plane.id)?;
    }
    Ok(())
}
