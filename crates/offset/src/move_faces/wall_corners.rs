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
//! The planes read are those of the planar faces that border the wall or
//! border a face that does (a seam chamfer stands between the block face and
//! the wall), at heights the wall shares, except planes across the axis (the
//! wall's rims). A plane parallel to the axis is one line of the section. A
//! plane that is not (a drafted face, however slightly) cuts each height in
//! a line of its own; it is read at the middle of the shared heights, and
//! every reading is widened by how far the other heights' lines lie from
//! that one, so it refuses unless every height keeps its side, and is a
//! limit only when every height crosses. For a corner moving along a
//! straight path the distance from the axis is convex, so the test is exact
//! on the path's segment; a resize keeps every corner fixed and sweeps the
//! radius.
//!
//! - A corner inside the wall in the source is a hidden block corner, a
//!   proven one only when the two faces meet there as a block's do: each
//!   leaves the crossing into the other's material (a convex corner), and a
//!   cap across the axis (the block's top or bottom) borders the wall and
//!   both faces, so they bound one region of material beside the wall. One
//!   that reaches the wall or passes it is then a proven topology change
//!   ([`RefusalKind::Limit`]); so is a corner on the wall in the source (a
//!   wall tangent to a block face at its corner) that leaves it, and one
//!   that moves inside keeps the topology the source already has. Any other
//!   crossing of two planes inside the wall (two plates buried in a boss) is
//!   the same B-rep as a body with a corner there (an L-shaped body whose arm
//!   runs on inside the boss), so it refuses as [`RefusalKind::Unproven`].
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
/// unit 2D vector and `q` measured from the axis. A plane not exactly
/// parallel to the axis (a drafted face) cuts each height in a parallel
/// line of its own: `offset` is read at one height and `slope` is how far
/// the line moves per unit height.
#[derive(Clone, Copy)]
struct Line {
    normal: [f64; 2],
    offset: f64,
    slope: f64,
}

impl Line {
    /// The line at height `w`.
    fn at(self, w: f64) -> Self {
        Self {
            offset: self.slope.mul_add(-w, self.offset),
            slope: 0.0,
            ..self
        }
    }
}

struct SectionPlane {
    face: FaceId,
    /// The lines at the middle of the heights the plane shares with the wall.
    before: Line,
    after: Line,
    /// How far, at most, the plane's line at any of those heights lies from
    /// the middle one (zero for a plane parallel to the axis).
    drift: f64,
    heights: [f64; 2],
    /// `-1` when the face's material lies on the side `normal` points to.
    outward: f64,
    /// The face's boundary vertices in the section.
    points: Vec<[f64; 2]>,
}

/// Wall frame: origin on the axis, `u`, `v` across it, `w` along it.
struct Frame {
    origin: remus_math::vec::Point3,
    u: Vec3,
    v: Vec3,
    w: Vec3,
}

/// How a plane cuts a wall's section.
enum Section {
    /// Across the axis within the angular tolerance (`|n × axis| ≤` it): a
    /// rim or cap plane, which only bounds the heights.
    Rim,
    /// Every other plane, however steep: a line at each height.
    Side(Line),
    /// A plane that cannot be read (not finite).
    Unreadable,
}

impl Frame {
    /// The plane `normal · p = d` in the section.
    fn line(&self, normal: Vec3, d: f64, tolerance: Tolerance) -> Section {
        let length = normal.length();
        if !(length > f64::EPSILON && length.is_finite() && d.is_finite()) {
            return Section::Unreadable;
        }
        let normal = normal * (1.0 / length);
        let along = normal.dot(self.w);
        // `|normal × axis|`: a test on `|normal · axis|` against `1 − tol`
        // would let a face within `tol²/2` of the axis pass as a rim.
        let planar = [normal.dot(self.u), normal.dot(self.v)];
        let scale = planar[0].hypot(planar[1]);
        if scale <= tolerance.angular {
            return Section::Rim;
        }
        // `normal · p = d` at `p = origin + q + w·axis` reads
        // `scale · (n̂ · q) = d − normal · origin − along · w`.
        let offset = (d / length
            - normal.dot(self.origin - remus_math::vec::Point3::new(0.0, 0.0, 0.0)))
            / scale;
        let line = Line {
            normal: [planar[0] / scale, planar[1] / scale],
            offset,
            slope: along / scale,
        };
        if line.offset.is_finite() && line.slope.is_finite() {
            Section::Side(line)
        } else {
            Section::Unreadable
        }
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

/// The crossing of two lines, if they are not parallel, with the sine of
/// the angle between them (moving either line by `e` moves the crossing by
/// at most `e / |sine|`).
fn corner(first: Line, second: Line, tolerance: Tolerance) -> Option<([f64; 2], f64)> {
    let [a, b] = first.normal;
    let [c, d] = second.normal;
    let det = a.mul_add(d, -(b * c));
    if det.abs() <= tolerance.angular {
        return None;
    }
    Some((
        [
            first.offset.mul_add(d, -(b * second.offset)) / det,
            a.mul_add(second.offset, -(c * first.offset)) / det,
        ],
        det.abs(),
    ))
}

/// The direction along `plane`'s line, away from `point`, in which the
/// face's boundary lies, or `None` when it lies on both sides.
fn ray_from(plane: &SectionPlane, point: [f64; 2], tolerance: f64) -> Option<[f64; 2]> {
    let along = [-plane.before.normal[1], plane.before.normal[0]];
    let (lo, hi) = plane
        .points
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), q| {
            let s = (q[0] - point[0]).mul_add(along[0], (q[1] - point[1]) * along[1]);
            (lo.min(s), hi.max(s))
        });
    if lo >= -tolerance && hi > tolerance {
        Some(along)
    } else if hi <= tolerance && lo < -tolerance {
        Some([-along[0], -along[1]])
    } else {
        None
    }
}

/// Whether the two faces meet at `point` as the faces of one convex block
/// corner would: each face leaves it along its own line, and each leaves
/// into the other's material. Only then is the crossing of their planes a
/// corner the source reads as material; where the faces' material lies
/// either side of it (two plates whose planes cross inside a boss), the
/// source is the same B-rep as an L-shaped block's buried inner corner, and
/// nothing tells the two apart.
fn convex_corner(
    first: &SectionPlane,
    second: &SectionPlane,
    point: [f64; 2],
    tolerance: f64,
) -> bool {
    let (Some(first_ray), Some(second_ray)) = (
        ray_from(first, point, tolerance),
        ray_from(second, point, tolerance),
    ) else {
        return false;
    };
    let into = |plane: &SectionPlane, ray: [f64; 2]| {
        -plane.outward * plane.before.normal[0].mul_add(ray[0], plane.before.normal[1] * ray[1])
    };
    into(first, second_ray) > tolerance && into(second, first_ray) > tolerance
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
///
/// With `drift > 0` the values are read on the middle line of a drafted
/// plane, and every height's own values lie within `drift` of them. It is
/// then `None` only when every height keeps its side, and a `Limit` only
/// when every height crosses.
fn crossing(start: f64, end: f64, least: f64, margin: f64, drift: f64) -> Option<RefusalKind> {
    if drift > 0.0 {
        let wide = margin + drift;
        return if (start < -wide && end < -wide) || (start > wide && end > wide && least > wide) {
            None
        } else if (start < -wide && end > wide) || (start > wide && (end < -wide || least < -wide))
        {
            Some(RefusalKind::Limit)
        } else {
            Some(RefusalKind::Unproven)
        };
    }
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

/// The wall's radius before and after the edit.
#[derive(Clone, Copy)]
struct Radii {
    before: f64,
    after: f64,
}

/// How the faces of a pair stand to each other in the source.
#[derive(Clone, Copy)]
struct Bond {
    /// The two faces share an edge.
    meet: bool,
    /// One planar face across the axis borders the wall and both faces (a
    /// block's top or bottom): at that height the two faces bound one
    /// region of material beside the wall, as a block's faces at its corner
    /// do. Two plates whose planes cross inside a boss share no such face.
    cap: bool,
}

/// Whether the crossing of `first`'s and `second`'s planes meets the wall
/// over the edit, with the refusal it calls for.
///
/// A crossing inside the wall is a proven corner (a `Limit` when it comes
/// out) only for a convex block corner whose faces share a cap with the
/// wall. Otherwise the same B-rep may hide a corner or not (two plates
/// buried in a boss, or an L-shaped body whose arm runs on inside it), so a
/// crossing is `Unproven`.
fn corner_event(
    first: &SectionPlane,
    second: &SectionPlane,
    radii: Radii,
    bond: Bond,
    tolerance: Tolerance,
) -> Option<(RefusalKind, &'static str)> {
    let margin = 4.0 * tolerance.linear;
    let (from, sine_before) = corner(first.before, second.before, tolerance)?;
    let (to, sine_after) = corner(first.after, second.after, tolerance)?;
    // Drafted planes move the crossing with the height.
    let drift = (first.drift + second.drift) / sine_before.min(sine_after);
    let start = from[0].hypot(from[1]) - radii.before;
    let end = to[0].hypot(to[1]) - radii.after;
    let least = segment_reach(from, to) - radii.before.max(radii.after);
    let mut kind = crossing(start, end, least, margin, drift)?;
    if start > margin + drift {
        // Outside the wall the lines bound material only where the faces
        // meet: where they do not, the crossing (of two seam chamfers'
        // planes, say) is no corner of the body. Where they do, the edge
        // reaches into the wall, which may be a blend a fresh construction
        // would solve again.
        if !bond.meet {
            return None;
        }
        kind = RefusalKind::Unproven;
    } else if kind == RefusalKind::Limit
        && !(bond.cap && convex_corner(first, second, from, 10.0 * tolerance.linear))
    {
        // Not proven a corner of the body's material.
        kind = RefusalKind::Unproven;
    }
    Some((
        kind,
        if start < -margin {
            "a block corner hidden in a cylinder wall would cross it: the edit needs an edge the source does not have"
        } else if start <= margin {
            "a block corner on a cylinder wall would leave it: the edit needs an edge the source does not have"
        } else {
            "a block corner would cross a cylinder wall it stands outside"
        },
    ))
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
        let parallel = |face: FaceId| -> Result<Option<(Line, Line, f64)>, OffsetError> {
            let data = topo.face(face)?;
            let FaceSurface::Plane { normal, d } = data.surface() else {
                return Ok(None);
            };
            let outward = if data.is_reversed() { -1.0 } else { 1.0 };
            let before = frame.line(*normal, *d, tolerance);
            let after = moved(face).map(|(normal, d)| frame.line(normal, d, tolerance));
            match (before, after) {
                (Section::Rim, None | Some(Section::Rim)) => Ok(None),
                (Section::Side(before), None) => Ok(Some((before, before, outward))),
                (Section::Side(before), Some(Section::Side(after))) => {
                    Ok(Some((before, after, outward)))
                }
                // A source plane that cannot be read bounds nothing the
                // certificate relies on, unless it moves.
                (Section::Unreadable, None) => Ok(None),
                // A moved plane turning onto or off the axis, or one that
                // cannot be read, is never skipped.
                _ => Err(refusal(
                    RefusalKind::Unproven,
                    face,
                    "a moved face cannot be read against the cylinder wall beside it",
                )),
            }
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
        // The planar faces across the axis that border the wall.
        let mut caps = BTreeSet::new();
        for &index in &first {
            let Some(&face) = faces.get(&index) else {
                continue;
            };
            if let FaceSurface::Plane { normal, d } = topo.face(face)?.surface()
                && matches!(frame.line(*normal, *d, tolerance), Section::Rim)
            {
                caps.insert(index);
            }
        }
        let mut planes = Vec::new();
        let mut span_points = Vec::new();
        for index in ring {
            let Some(&face) = faces.get(&index) else {
                continue;
            };
            let Some((before, after, outward)) = parallel(face)? else {
                continue;
            };
            // An edge of unknown reach: the face may span any height.
            let face_heights =
                heights(topo, face, &frame)?.unwrap_or([f64::NEG_INFINITY, f64::INFINITY]);
            let lo = face_heights[0].max(wall_heights[0]);
            let hi = face_heights[1].min(wall_heights[1]);
            if hi - lo < -tolerance.linear {
                continue;
            }
            // A drafted plane is read at the middle of the shared heights,
            // every other height's line within `drift` of it.
            let middle = 0.5 * (lo + hi);
            let half = 0.5 * (hi - lo).max(0.0);
            let drift = before.slope.abs().max(after.slope.abs()) * half;
            let mut points = Vec::new();
            section_points(topo, face, &frame, &mut points)?;
            span_points.extend_from_slice(&points);
            planes.push(SectionPlane {
                face,
                before: before.at(middle),
                after: after.at(middle),
                drift: if drift.is_finite() {
                    drift
                } else {
                    f64::INFINITY
                },
                heights: face_heights,
                outward,
                points,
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
            if plane.drift == 0.0 && start.abs() <= margin {
                continue;
            }
            let least = if plane.before.offset.signum() == plane.after.offset.signum()
                && plane.before.offset.abs().min(plane.after.offset.abs()) > plane.drift
            {
                start.min(end)
            } else {
                -radius_most
            };
            let Some(mut kind) = crossing(start, end, least, margin, plane.drift) else {
                continue;
            };
            // Only a chord inside the material around the wall is hidden
            // block face: read it at whichever end the plane cuts.
            let chord_in_span = [(plane.before, radius_before), (plane.after, radius_after)]
                .into_iter()
                .any(|(line, radius)| {
                    let near = (line.offset.abs() - plane.drift).max(0.0);
                    let half = radius.mul_add(radius, -(near * near));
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
                let around = |face: FaceId| neighbors.get(&face.index()).map(|(_, set)| set);
                let meet = around(first.face).is_some_and(|set| set.contains(&second.face.index()));
                let cap = match (around(wall), around(first.face), around(second.face)) {
                    (Some(wall_set), Some(first_set), Some(second_set)) => wall_set
                        .iter()
                        .filter(|index| first_set.contains(index) && second_set.contains(index))
                        .any(|index| caps.contains(index)),
                    _ => false,
                };
                let walls = Radii {
                    before: radius_before,
                    after: radius_after,
                };
                if let Some((mut kind, reason)) =
                    corner_event(first, second, walls, Bond { meet, cap }, tolerance)
                {
                    if overlap <= tolerance.linear {
                        kind = RefusalKind::Unproven;
                    }
                    return Err(refusal(kind, first.face, reason));
                }
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]
    use super::*;

    /// A face on `normal · q = offset` (material on the side `normal`
    /// points away from) whose boundary runs through `points`.
    fn plane(normal: [f64; 2], offset: f64, points: &[[f64; 2]]) -> SectionPlane {
        let line = Line {
            normal,
            offset,
            slope: 0.0,
        };
        let mut topo = Topology::new();
        SectionPlane {
            face: remus_topology::test_utils::make_unit_square_face(&mut topo),
            before: line,
            after: line,
            drift: 0.0,
            heights: [0.0, 10.0],
            outward: 1.0,
            points: points.to_vec(),
        }
    }

    /// Review finding 3: plates `[0, 12] × [4, 4.2]` and `[−3.2, −3] × [0, 12]`
    /// on an r6 boss about the origin, shrunk to r4.8. The planes `x = −3.2`
    /// and `y = 4.2` cross 5.28 from the axis, inside the band, where neither
    /// plate's material meets the other's: no convex corner, so a refusal
    /// there is unproven, never a limit (the certificate read it as a limit).
    /// The block corner of the first finding, read the same way, stays one.
    #[test]
    fn only_a_convex_block_corner_is_a_limit() {
        let tolerance = Tolerance::new();
        let shrink = Radii {
            before: 6.0,
            after: 4.8,
        };
        // The plates meet nowhere and share no cap; a block's faces at its
        // corner share its top.
        let apart = Bond {
            meet: false,
            cap: false,
        };
        let capped = Bond {
            meet: false,
            cap: true,
        };
        // The faces' boundaries outside the r6 wall.
        let plate_top = plane([0.0, 1.0], 4.2, &[[4.29, 4.2], [12.0, 4.2]]);
        let plate_bottom = plane([0.0, -1.0], -4.0, &[[4.47, 4.0], [12.0, 4.0]]);
        let other_left = plane([-1.0, 0.0], 3.2, &[[-3.2, 5.08], [-3.2, 12.0]]);
        let other_right = plane([1.0, 0.0], -3.0, &[[-3.0, 5.17], [-3.0, 12.0]]);
        for (first, second) in [
            (&plate_top, &other_left),
            (&plate_top, &other_right),
            (&plate_bottom, &other_left),
            (&plate_bottom, &other_right),
        ] {
            let event = corner_event(first, second, shrink, apart, tolerance);
            assert!(
                event.is_none_or(|(kind, _)| kind == RefusalKind::Unproven),
                "{:?}",
                event.map(|(kind, _)| kind)
            );
        }
        // The reported crossing, and the convex-looking one beside it.
        for (first, second) in [(&plate_top, &other_left), (&plate_bottom, &other_left)] {
            assert_eq!(
                corner_event(first, second, shrink, apart, tolerance).map(|(kind, _)| kind),
                Some(RefusalKind::Unproven)
            );
        }

        // The block `[0, 64] × [0, 36]` about a boss axis at (59.75, 3.25),
        // in the boss's frame: its corner 5.35 out, shrunk from r8.5 to r5.
        let right = plane([1.0, 0.0], 4.25, &[[4.25, 7.36], [4.25, 32.75]]);
        let front = plane([0.0, -1.0], 3.25, &[[-59.75, -3.25], [-7.65, -3.25]]);
        let corner_shrink = Radii {
            before: 8.5,
            after: 5.0,
        };
        assert_eq!(
            corner_event(&right, &front, corner_shrink, capped, tolerance).map(|(kind, _)| kind),
            Some(RefusalKind::Limit)
        );
        // Without the cap it is no proven corner.
        assert_eq!(
            corner_event(&right, &front, corner_shrink, apart, tolerance).map(|(kind, _)| kind),
            Some(RefusalKind::Unproven)
        );
    }

    #[test]
    fn crossing_reads_strict_touching_grazing_and_clear_paths() {
        let margin = 1e-6;
        // A hidden corner leaving, reaching the wall, or staying inside.
        assert_eq!(
            crossing(-1.0, 1.0, -1.0, margin, 0.0),
            Some(RefusalKind::Limit)
        );
        assert_eq!(
            crossing(-1.0, 1e-7, -1.0, margin, 0.0),
            Some(RefusalKind::Limit)
        );
        assert_eq!(crossing(-1.0, -2.0, -2.0, margin, 0.0), None);
        // An exposed corner entering, passing through, grazing or clear.
        assert_eq!(
            crossing(1.0, -1.0, -1.0, margin, 0.0),
            Some(RefusalKind::Limit)
        );
        assert_eq!(
            crossing(1.0, 1.0, -0.5, margin, 0.0),
            Some(RefusalKind::Limit)
        );
        assert_eq!(
            crossing(1.0, 1.0, 1e-7, margin, 0.0),
            Some(RefusalKind::Unproven)
        );
        assert_eq!(crossing(1.0, 2.0, 0.5, margin, 0.0), None);
        // A corner on the wall in the source: out of it is a change, into
        // it is how the source already reads it.
        assert_eq!(
            crossing(0.0, 1.0, 0.0, margin, 0.0),
            Some(RefusalKind::Limit)
        );
        assert_eq!(
            crossing(0.0, 0.0, 0.0, margin, 0.0),
            Some(RefusalKind::Limit)
        );
        assert_eq!(crossing(0.0, -1.0, -1.0, margin, 0.0), None);
    }

    /// A drafted plane's heights each keep their side, or each cross, before
    /// the middle line's reading decides; anything between is unproven.
    #[test]
    fn a_drift_widens_every_reading() {
        let margin = 1e-6;
        let drift = 0.1;
        assert_eq!(crossing(-1.0, -1.0, -1.0, margin, drift), None);
        assert_eq!(crossing(1.0, 1.0, 0.5, margin, drift), None);
        assert_eq!(
            crossing(-1.0, 1.0, -1.0, margin, drift),
            Some(RefusalKind::Limit)
        );
        assert_eq!(
            crossing(1.0, 1.0, -0.5, margin, drift),
            Some(RefusalKind::Limit)
        );
        // Within the drift of the wall at either end, or grazing it.
        assert_eq!(
            crossing(-1.0, -0.05, -1.0, margin, drift),
            Some(RefusalKind::Unproven)
        );
        assert_eq!(
            crossing(0.05, -1.0, -1.0, margin, drift),
            Some(RefusalKind::Unproven)
        );
        assert_eq!(
            crossing(1.0, 1.0, 0.05, margin, drift),
            Some(RefusalKind::Unproven)
        );
        // A tangent source corner moving inside no longer passes unread.
        assert_eq!(
            crossing(0.0, -1.0, -1.0, margin, drift),
            Some(RefusalKind::Unproven)
        );
    }

    #[test]
    fn a_drafted_plane_moves_its_line_with_the_height() {
        let w = Vec3::new(0.0, 0.0, 1.0);
        let frame = Frame {
            origin: remus_math::vec::Point3::new(0.0, 0.0, 0.0),
            u: Vec3::new(1.0, 0.0, 0.0),
            v: w.cross(Vec3::new(1.0, 0.0, 0.0)),
            w,
        };
        let tolerance = Tolerance::new();
        // x − z/10000 = 7: the line x = 7 + z/10000.
        let Section::Side(line) = frame.line(Vec3::new(1.0, 0.0, -1e-4), 7.0, tolerance) else {
            panic!("a drafted plane is a side")
        };
        for z in [0.0, 9.0, 18.0] {
            assert!(
                (line.at(z).offset - 1e-4f64.mul_add(z, 7.0)).abs() < 1e-12,
                "z {z}"
            );
        }
        // A rim plane is no line of the section; a face within 5e-13 of
        // across the axis (`x = 10⁶ · z`) still is one.
        assert!(matches!(frame.line(w, 3.0, tolerance), Section::Rim));
        assert!(matches!(
            frame.line(Vec3::new(1e-13, 0.0, 1.0), 3.0, tolerance),
            Section::Rim
        ));
        let Section::Side(steep) = frame.line(Vec3::new(1.0, 0.0, -1e6), 0.0, tolerance) else {
            panic!("a steep plane is a side")
        };
        assert!(
            (steep.at(1e-4).offset - 100.0).abs() < 1e-6,
            "{}",
            steep.at(1e-4).offset
        );
    }

    #[test]
    fn corners_and_reaches_are_exact() {
        let tolerance = Tolerance::new();
        let x = Line {
            normal: [1.0, 0.0],
            offset: 4.25,
            slope: 0.0,
        };
        let y = Line {
            normal: [0.0, -1.0],
            offset: 3.25,
            slope: 0.0,
        };
        let (point, sine) = corner(x, y, tolerance).unwrap();
        assert!((sine - 1.0).abs() < 1e-15);
        assert!((point[0] - 4.25).abs() < 1e-15 && (point[1] + 3.25).abs() < 1e-15);
        assert!(corner(x, x, tolerance).is_none());
        assert!((segment_reach([-3.0, 4.0], [3.0, 4.0]) - 4.0).abs() < 1e-15);
        assert!((segment_reach([3.0, 4.0], [6.0, 8.0]) - 5.0).abs() < 1e-15);
    }
}
