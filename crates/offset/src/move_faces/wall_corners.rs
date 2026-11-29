//! Hidden block corners and planes against the cylinder walls they sit in.
//!
//! A block fused with a boss absorbs every part of its faces that falls
//! inside the boss: the faces stop where they meet the wall, and a vertical
//! edge where two of them met (a block corner) may lie wholly inside the
//! boss, with no trace in the B-rep. A topology-preserving edit reads the
//! absorbed material as the extension of the planes around the wall: each
//! planar face parallel to the wall's axis continues into the boss, to where
//! it meets the next. So in a section across the axis the hidden block
//! boundary is made of the lines of those planes, and of their crossings.
//!
//! The rebuild keeps every face, edge and vertex, so the edit is correct
//! only while none of that hidden boundary comes out of the wall (or an
//! exposed corner goes into it). In the section the wall is a circle of
//! radius `r` and each plane a line; as the edit runs (the radius changes,
//! or planes translate) two events can change which of them the circle
//! meets:
//!
//! - **A corner crosses the circle.** The crossing point of two lines is a
//!   block corner; once it passes the circle the result needs a corner edge
//!   the source lacks (shrinking the boss past an absorbed corner, or moving
//!   a face until the corner leaves the boss), or loses one it has (growing
//!   over an exposed corner). Every other way a line can meet the circle in a
//!   new place reduces to this one: a slid side vertex runs along its line,
//!   and the far crossing of an off-axis side plane (the line's second point
//!   on the circle) enters the block exactly where it reaches another line,
//!   at their corner, since only those lines bound the block inside the swept
//!   band (every other source edge and face is certified clear of it first).
//!   Growing the wall over an exposed corner is the same event; that corner
//!   is a source edge, which the sweep's clearance check refuses first.
//! - **A plane stops cutting the circle, or starts to.** A plane that cuts
//!   the wall has a hidden chord inside it; when the plane leaves the
//!   cylinder (a face moved past the boss, the boss detaching) or only
//!   touches it, that chord comes out with no corner to see it.
//!
//! The planes read are those of the planar faces parallel to the axis that
//! border the wall or border a face that does (a seam chamfer stands between
//! the block face and the wall), at heights the wall shares. For a corner
//! moving along a straight path the distance from the axis is convex, so the
//! test is exact on the path's segment; a resize keeps every corner fixed
//! and sweeps the radius.
//!
//! - A corner inside the wall in the source is a hidden block corner: one that
//!   reaches the wall or passes it is a proven topology change
//!   ([`RefusalKind::Limit`]). So is a corner on the wall in the source (a
//!   wall tangent to a block face at its corner) that leaves it; one that
//!   moves inside keeps the topology the source already has.
//! - A corner outside the wall bounds material only where its two faces
//!   meet: the crossing of two seam chamfers' planes beyond the wall is no
//!   corner and is not read. A real edge reaching into the wall may be a
//!   blend a fresh construction would solve again, so it is
//!   [`RefusalKind::Unproven`],
//!   as is a path that only grazes the wall within the tolerance, or
//!   heights that only touch.
//! - A plane that cut the wall and no longer does, or only touches it, or
//!   one that comes to cut it, is a [`RefusalKind::Limit`] when its chord
//!   lies within the faces around the wall; a plane tangent to the wall in
//!   the source (a blend band's support) hides no chord and is not read.
//!
//! Callers run this certificate after every other check, so inputs that
//! refuse for another reason keep that reason.

use std::collections::{BTreeMap, BTreeSet};

use remus_math::{tolerance::Tolerance, vec::Vec3};
use remus_topology::{
    Topology,
    edge::EdgeCurve,
    face::{FaceId, FaceSurface},
};

use crate::{OffsetError, RefusalKind};

/// What an edit changes about the walls and planes.
pub(super) enum Motion<'a> {
    /// The wall `wall` takes radius `radius` about the same axis.
    Resize { wall: FaceId, radius: f64 },
    /// Planar faces move to new planes `(normal, d)` with `normal · p = d`,
    /// keyed by face index; every other face stays.
    Planes(&'a BTreeMap<usize, (Vec3, f64)>),
}

/// A plane's line in a wall's section: `normal · q = offset`, `normal` a
/// unit 2D vector and `q` measured from the axis.
#[derive(Clone, Copy)]
struct Line {
    normal: [f64; 2],
    offset: f64,
}

struct SectionPlane {
    face: FaceId,
    before: Line,
    after: Line,
    heights: [f64; 2],
}

/// Wall frame: origin on the axis, `u`, `v` across it, `w` along it.
struct Frame {
    origin: remus_math::vec::Point3,
    u: Vec3,
    v: Vec3,
    w: Vec3,
}

impl Frame {
    /// The plane `normal · p = d` as a line of the section, when it lies
    /// parallel to the axis.
    fn line(&self, normal: Vec3, d: f64, tolerance: Tolerance) -> Option<Line> {
        let length = normal.length();
        if length <= f64::EPSILON || !d.is_finite() {
            return None;
        }
        let normal = normal * (1.0 / length);
        if normal.dot(self.w).abs() > tolerance.angular {
            return None;
        }
        let planar = [normal.dot(self.u), normal.dot(self.v)];
        let scale = planar[0].hypot(planar[1]);
        if scale <= f64::EPSILON {
            return None;
        }
        let offset = (d / length
            - normal.dot(self.origin - remus_math::vec::Point3::new(0.0, 0.0, 0.0)))
            / scale;
        Some(Line {
            normal: [planar[0] / scale, planar[1] / scale],
            offset,
        })
    }
}

/// The face's extent along the axis, or `None` when an edge's is unknown.
fn heights(topo: &Topology, face: FaceId, frame: &Frame) -> Result<Option<[f64; 2]>, OffsetError> {
    let mut range = [f64::INFINITY, f64::NEG_INFINITY];
    let mut include = |w: f64| {
        range[0] = range[0].min(w);
        range[1] = range[1].max(w);
    };
    for edge_id in remus_topology::explorer::face_edges(topo, face)? {
        let edge = topo.edge(edge_id)?;
        for vertex in [edge.start(), edge.end()] {
            include((topo.vertex(vertex)?.point() - frame.origin).dot(frame.w));
        }
        match edge.curve() {
            EdgeCurve::Line => {}
            EdgeCurve::Circle(circle) => {
                let along = circle.normal().dot(frame.w);
                let reach = circle.radius() * (1.0 - along * along).max(0.0).sqrt();
                let level = (circle.center() - frame.origin).dot(frame.w);
                include(level - reach);
                include(level + reach);
            }
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return Ok(None),
        }
    }
    Ok((range[0] <= range[1]).then_some(range))
}

/// The 2D coordinates of a face's boundary vertices.
fn section_points(
    topo: &Topology,
    face: FaceId,
    frame: &Frame,
    points: &mut Vec<[f64; 2]>,
) -> Result<(), OffsetError> {
    for vertex in remus_topology::explorer::face_vertices(topo, face)? {
        let delta = topo.vertex(vertex)?.point() - frame.origin;
        points.push([delta.dot(frame.u), delta.dot(frame.v)]);
    }
    Ok(())
}

/// The crossing of two lines, if they are not parallel.
fn corner(first: Line, second: Line, tolerance: Tolerance) -> Option<[f64; 2]> {
    let [a, b] = first.normal;
    let [c, d] = second.normal;
    let det = a.mul_add(d, -(b * c));
    if det.abs() <= tolerance.angular {
        return None;
    }
    Some([
        first.offset.mul_add(d, -(b * second.offset)) / det,
        a.mul_add(second.offset, -(c * first.offset)) / det,
    ])
}

/// Least distance of the segment `from → to` from the origin.
fn segment_reach(from: [f64; 2], to: [f64; 2]) -> f64 {
    let (du, dv) = (to[0] - from[0], to[1] - from[1]);
    let length_squared = du.mul_add(du, dv * dv);
    let t = if length_squared > 0.0 {
        (-from[0].mul_add(du, from[1] * dv) / length_squared).clamp(0.0, 1.0)
    } else {
        0.0
    };
    t.mul_add(du, from[0]).hypot(t.mul_add(dv, from[1]))
}

/// How `g(t) = distance(t) − radius(t)` behaves over the edit, from its end
/// values and its least value (it is convex in `t`). `None` when the point
/// or plane keeps its side of the wall: clear of `margin` throughout, or
/// touching in the source and ending inside, which the source's topology
/// already reads as inside (a block corner on a tangent wall is one of the
/// wall's vertices).
fn crossing(start: f64, end: f64, least: f64, margin: f64) -> Option<RefusalKind> {
    if start.abs() <= margin {
        (end >= -margin).then_some(RefusalKind::Limit)
    } else if start < 0.0 {
        // Inside throughout unless it ends on or past the wall.
        (end >= -margin).then_some(RefusalKind::Limit)
    } else if end <= margin || least < -margin {
        Some(RefusalKind::Limit)
    } else if least <= margin {
        // Only grazes the wall within the tolerance.
        Some(RefusalKind::Unproven)
    } else {
        None
    }
}

fn refusal(kind: RefusalKind, face: FaceId, reason: &str) -> OffsetError {
    OffsetError::TopologyChange {
        kind,
        face: Some(face),
        edge: None,
        reason: reason.into(),
    }
}

/// Refuse an edit under which a hidden block corner or plane crosses a
/// cylinder wall it borders (see the module docs).
///
/// `edge_faces` maps every source edge to the faces it bounds.
#[allow(clippy::too_many_lines)]
pub(super) fn certify<V: std::ops::Deref<Target = [FaceId]>>(
    topo: &Topology,
    edge_faces: &BTreeMap<usize, V>,
    motion: &Motion<'_>,
    tolerance: Tolerance,
) -> Result<(), OffsetError> {
    let margin = 4.0 * tolerance.linear;
    let mut neighbors: BTreeMap<usize, (FaceId, BTreeSet<usize>)> = BTreeMap::new();
    let mut faces: BTreeMap<usize, FaceId> = BTreeMap::new();
    for adjacent in edge_faces.values() {
        for &face in adjacent.iter() {
            faces.insert(face.index(), face);
            let entry = neighbors
                .entry(face.index())
                .or_insert_with(|| (face, BTreeSet::new()));
            entry.1.extend(
                adjacent
                    .iter()
                    .map(|other| other.index())
                    .filter(|&other| other != face.index()),
            );
        }
    }
    let moved = |face: FaceId| match motion {
        Motion::Planes(planes) => planes.get(&face.index()).copied(),
        Motion::Resize { .. } => None,
    };
    let walls: Vec<FaceId> = match motion {
        Motion::Resize { wall, .. } => vec![*wall],
        Motion::Planes(planes) if planes.is_empty() => Vec::new(),
        Motion::Planes(_) => faces
            .values()
            .copied()
            .filter(|&face| {
                topo.face(face)
                    .is_ok_and(|data| matches!(data.surface(), FaceSurface::Cylinder(_)))
            })
            .collect(),
    };

    for wall in walls {
        let FaceSurface::Cylinder(cylinder) = topo.face(wall)?.surface() else {
            continue;
        };
        let w = cylinder.axis().normalize()?;
        let u = cylinder.x_axis().normalize()?;
        let frame = Frame {
            origin: cylinder.origin(),
            u,
            v: w.cross(u),
            w,
        };
        let radius_before = cylinder.radius();
        let radius_after = match motion {
            Motion::Resize { radius, .. } => *radius,
            Motion::Planes(_) => radius_before,
        };
        let Some(wall_heights) = heights(topo, wall, &frame)? else {
            continue;
        };

        // The planar faces parallel to the axis that border the wall or a
        // face that does.
        let parallel = |face: FaceId| -> Result<Option<(Line, Line)>, OffsetError> {
            let data = topo.face(face)?;
            let FaceSurface::Plane { normal, d } = data.surface() else {
                return Ok(None);
            };
            let Some(before) = frame.line(*normal, *d, tolerance) else {
                return Ok(None);
            };
            let after = match moved(face) {
                Some((normal, d)) => match frame.line(normal, d, tolerance) {
                    Some(after) => after,
                    None => return Ok(None),
                },
                None => before,
            };
            Ok(Some((before, after)))
        };
        let mut ring: BTreeSet<usize> = BTreeSet::new();
        let first: Vec<usize> = neighbors
            .get(&wall.index())
            .map(|(_, set)| set.iter().copied().collect())
            .unwrap_or_default();
        for &index in &first {
            let Some(&face) = faces.get(&index) else {
                continue;
            };
            if parallel(face)?.is_none() {
                continue;
            }
            ring.insert(index);
            if let Some((_, second)) = neighbors.get(&index) {
                ring.extend(
                    second
                        .iter()
                        .copied()
                        .filter(|&other| other != wall.index()),
                );
            }
        }
        let mut planes = Vec::new();
        let mut span_points = Vec::new();
        for index in ring {
            let Some(&face) = faces.get(&index) else {
                continue;
            };
            let Some((before, after)) = parallel(face)? else {
                continue;
            };
            let Some(face_heights) = heights(topo, face, &frame)? else {
                // An edge of unknown reach: the face may span any height.
                planes.push(SectionPlane {
                    face,
                    before,
                    after,
                    heights: [f64::NEG_INFINITY, f64::INFINITY],
                });
                section_points(topo, face, &frame, &mut span_points)?;
                continue;
            };
            if face_heights[1].min(wall_heights[1]) - face_heights[0].max(wall_heights[0])
                < -tolerance.linear
            {
                continue;
            }
            section_points(topo, face, &frame, &mut span_points)?;
            planes.push(SectionPlane {
                face,
                before,
                after,
                heights: face_heights,
            });
        }
        // Exact comparisons: any change at all moves the plane or the wall.
        #[allow(clippy::float_cmp)]
        let changes = |line: &SectionPlane| {
            radius_after != radius_before
                || line.before.offset != line.after.offset
                || line.before.normal != line.after.normal
        };
        let shared = |planes: &[&SectionPlane]| {
            let lo = planes
                .iter()
                .map(|plane| plane.heights[0])
                .fold(wall_heights[0], f64::max);
            let hi = planes
                .iter()
                .map(|plane| plane.heights[1])
                .fold(wall_heights[1], f64::min);
            hi - lo
        };
        let radius_most = radius_before.max(radius_after);

        // A plane that stops cutting the wall, starts to, or only touches.
        for plane in planes.iter().filter(|plane| changes(plane)) {
            let start = plane.before.offset.abs() - radius_before;
            let end = plane.after.offset.abs() - radius_after;
            // A plane tangent to the wall hides no chord: it is a blend
            // band's support, or the wall only touches the block.
            if start.abs() <= margin {
                continue;
            }
            let least = if plane.before.offset.signum() == plane.after.offset.signum() {
                start.min(end)
            } else {
                -radius_most
            };
            let Some(mut kind) = crossing(start, end, least, margin) else {
                continue;
            };
            // Only a chord inside the material around the wall is hidden
            // block face: read it at whichever end the plane cuts.
            let chord_in_span = [(plane.before, radius_before), (plane.after, radius_after)]
                .into_iter()
                .any(|(line, radius)| {
                    let half = radius.mul_add(radius, -(line.offset * line.offset));
                    if half < 0.0 {
                        return false;
                    }
                    let half = half.sqrt();
                    let along = [-line.normal[1], line.normal[0]];
                    let (lo, hi) = span_points.iter().fold(
                        (f64::INFINITY, f64::NEG_INFINITY),
                        |(lo, hi), point| {
                            let s = point[0].mul_add(along[0], point[1] * along[1]);
                            (lo.min(s), hi.max(s))
                        },
                    );
                    half.min(hi) - (-half).max(lo) > tolerance.linear
                });
            if !chord_in_span {
                continue;
            }
            let overlap = shared(&[plane]);
            if overlap < -tolerance.linear {
                continue;
            }
            if overlap <= tolerance.linear {
                kind = RefusalKind::Unproven;
            }
            return Err(refusal(
                kind,
                plane.face,
                if start < 0.0 {
                    "face would no longer cut the cylinder wall its hidden part lies in"
                } else {
                    "face would cut into a cylinder wall it did not cut"
                },
            ));
        }

        // A block corner that crosses the wall.
        for (index, first) in planes.iter().enumerate() {
            for second in &planes[index + 1..] {
                if !(changes(first) || changes(second)) {
                    continue;
                }
                let overlap = shared(&[first, second]);
                if overlap < -tolerance.linear {
                    continue;
                }
                let (Some(from), Some(to)) = (
                    corner(first.before, second.before, tolerance),
                    corner(first.after, second.after, tolerance),
                ) else {
                    continue;
                };
                let start = from[0].hypot(from[1]) - radius_before;
                let end = to[0].hypot(to[1]) - radius_after;
                let least = segment_reach(from, to) - radius_most;
                let Some(mut kind) = crossing(start, end, least, margin) else {
                    continue;
                };
                if start > margin {
                    // Outside the wall the lines bound material only where
                    // the faces meet: where they do not, the crossing (of two
                    // seam chamfers' planes, say) is no corner of the body.
                    // Where they do, the edge reaches into the wall, which
                    // may be a blend a fresh construction would solve again.
                    let meet = neighbors
                        .get(&first.face.index())
                        .is_some_and(|(_, set)| set.contains(&second.face.index()));
                    if !meet {
                        continue;
                    }
                    kind = RefusalKind::Unproven;
                }
                if overlap <= tolerance.linear {
                    kind = RefusalKind::Unproven;
                }
                return Err(refusal(
                    kind,
                    first.face,
                    if start < -margin {
                        "a block corner hidden in a cylinder wall would cross it: the edit needs an edge the source does not have"
                    } else if start <= margin {
                        "a block corner on a cylinder wall would leave it: the edit needs an edge the source does not have"
                    } else {
                        "a block corner would cross a cylinder wall it stands outside"
                    },
                ));
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    #[test]
    fn crossing_reads_strict_touching_grazing_and_clear_paths() {
        let margin = 1e-6;
        // A hidden corner leaving, reaching the wall, or staying inside.
        assert_eq!(crossing(-1.0, 1.0, -1.0, margin), Some(RefusalKind::Limit));
        assert_eq!(crossing(-1.0, 1e-7, -1.0, margin), Some(RefusalKind::Limit));
        assert_eq!(crossing(-1.0, -2.0, -2.0, margin), None);
        // An exposed corner entering, passing through, grazing or clear.
        assert_eq!(crossing(1.0, -1.0, -1.0, margin), Some(RefusalKind::Limit));
        assert_eq!(crossing(1.0, 1.0, -0.5, margin), Some(RefusalKind::Limit));
        assert_eq!(
            crossing(1.0, 1.0, 1e-7, margin),
            Some(RefusalKind::Unproven)
        );
        assert_eq!(crossing(1.0, 2.0, 0.5, margin), None);
        // A corner on the wall in the source: out of it is a change, into
        // it is how the source already reads it.
        assert_eq!(crossing(0.0, 1.0, 0.0, margin), Some(RefusalKind::Limit));
        assert_eq!(crossing(0.0, 0.0, 0.0, margin), Some(RefusalKind::Limit));
        assert_eq!(crossing(0.0, -1.0, -1.0, margin), None);
    }

    #[test]
    fn corners_and_reaches_are_exact() {
        let tolerance = Tolerance::new();
        let x = Line {
            normal: [1.0, 0.0],
            offset: 4.25,
        };
        let y = Line {
            normal: [0.0, -1.0],
            offset: 3.25,
        };
        let point = corner(x, y, tolerance).unwrap();
        assert!((point[0] - 4.25).abs() < 1e-15 && (point[1] + 3.25).abs() < 1e-15);
        assert!(corner(x, x, tolerance).is_none());
        assert!((segment_reach([-3.0, 4.0], [3.0, 4.0]) - 4.0).abs() < 1e-15);
        assert!((segment_reach([3.0, 4.0], [6.0, 8.0]) - 5.0).abs() < 1e-15);
    }
}
