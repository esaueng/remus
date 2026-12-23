//! Certified meetings of rays with a closed trimmed boundary.
//!
//! Every crossing of the ray's whole line with every face's carrier is
//! isolated (`roots.rs`, `nets.rs`) and read against the face's
//! trim. One proven inside its trim, or proven off it, is settled. One on an
//! edge, a vertex or a seam, a tangency too short to matter, and one on a
//! face whose trim is not readable stay open.
//!
//! The boundary is closed and oriented, so a line starts and ends outside
//! the material and settled crossings enter and leave it in turn. That
//! decides an open meeting with settled neighbours: it is a crossing exactly
//! when the material differs before and after it. Between two open meetings
//! the material is read along other lines from a point between them. Every
//! contradiction refuses the ray, as does whatever stays undecided.

use super::model::Model;
use super::nets::{self, Line, Place};
use super::roots;
use super::shape::{Carrier, Surface, most, unit};
use super::trim::Kind;
use crate::CheckError;
use remus_math::compact_sort::CompactSort;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::explorer::{solid_faces, solid_vertices};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

/// The widest an unsettled meeting may be and still be one point of the ray:
/// the linear tolerance.
const WIDE: f64 = 1e-7;

/// The farthest an edge may stand off its faces: patches fitted to their
/// edges miss them by more than the linear tolerance. A crossing that near an
/// edge is never settled by one face alone.
const STRAY: f64 = 1e-5;

/// The settled crossings do not enter and leave in turn.
const ASTRAY: Open = "crossings out of turn";

/// A meeting of the line with the boundary, in arc length from the anchor.
#[derive(Clone, Copy, Debug)]
struct Event {
    lo: f64,
    hi: f64,
    /// Whether the line leaves the material here, if it crosses.
    leaves: Option<bool>,
    /// Proven to be one crossing of the boundary.
    settled: bool,
}

/// Directions to read the material along, none of them special to a body.
const ASIDE: [[f64; 3]; 12] = [
    [0.5377, 0.2113, 0.8163],
    [-0.7423, 0.6071, 0.2837],
    [0.1931, -0.9437, 0.2687],
    [-0.3719, -0.4583, -0.8071],
    [0.8819, 0.4517, -0.1361],
    [-0.0973, 0.7879, -0.6079],
    [0.6637, -0.5849, -0.4663],
    [-0.8513, -0.1747, 0.4943],
    [0.2971, 0.9091, 0.2917],
    [-0.4127, 0.0829, 0.9067],
    [0.0547, -0.3943, 0.9173],
    [0.9613, -0.2239, 0.1601],
];

/// Why a ray stays undecided.
pub type Open = &'static str;

/// Sorted distances along each ray to its crossings of the boundary, or why
/// one ray stays undecided.
///
/// # Errors
/// Only for missing topology.
pub fn distances(
    topo: &Topology,
    solid: SolidId,
    rays: &[(Point3, Vec3)],
) -> Result<Result<Vec<Vec<f64>>, Open>, CheckError> {
    let Some(&first) = solid_vertices(topo, solid)?.first() else {
        return Ok(Err("no vertex"));
    };
    let origin = topo.vertex(first)?.point();
    let faces = solid_faces(topo, solid)?;
    let mut out: Vec<Vec<f64>> = Vec::with_capacity(rays.len());
    let mut open = "unreadable boundary";
    // Following trims across spline patches takes long to set up, and few
    // rays need it: only on faces near them.
    for followed in [false, true] {
        let left = if followed { &rays[out.len()..] } else { &[] };
        let follow = left.iter().map(|&(o, d)| (o - origin, d)).collect();
        let Some(mut model) = Model::read(topo, solid, origin, STRAY, Some(follow))? else {
            break;
        };
        if model.face().is_none() {
            return Ok(Err("faces turned against each other"));
        }
        let known = out.len();
        for &(start, direction) in &rays[known..] {
            let mut passed = Vec::with_capacity(faces.len());
            for &face in &faces {
                passed.push(passes(topo.face(face)?.surface(), start, direction));
            }
            match cast(&mut model, start - origin, direction, &passed) {
                Ok(hits) => out.push(hits),
                Err(why) => {
                    open = why;
                    break;
                }
            }
        }
        if out.len() == rays.len() {
            return Ok(Ok(out));
        }
    }
    Ok(Err(open))
}

/// Whether the line never enters a sphere or a cylinder, touching it at
/// most, by a coordinate that is the same all along the line and the axis.
/// The comparison of stored numbers is exact.
fn passes(surface: &FaceSurface, start: Point3, direction: Vec3) -> bool {
    let (centre, radius, axis) = match surface {
        FaceSurface::Sphere(s) => (s.center(), s.radius(), None),
        FaceSurface::Cylinder(c) => (c.origin(), c.radius(), Some(c.axis())),
        FaceSurface::Plane { .. }
        | FaceSurface::Cone(_)
        | FaceSurface::Torus(_)
        | FaceSurface::Nurbs(_) => return false,
    };
    (0..3).any(|i| {
        if direction.0[i] != 0.0 || axis.is_some_and(|a| a.0[i] != 0.0) {
            return false;
        }
        let (a, b) = (start.0[i], centre.0[i]);
        let (high, low) = (a.max(b), a.min(b));
        // The difference and what rounding took from it.
        let gap = high - low;
        let back = high - gap;
        let lost = if high.abs() >= low.abs() {
            back - low
        } else {
            high - (gap + low)
        };
        gap > radius || (gap >= radius && lost >= 0.0)
    })
}

fn cast(
    model: &mut Model,
    start: Vec3,
    direction: Vec3,
    passed: &[bool],
) -> Result<Vec<f64>, Open> {
    let largest = direction.0.into_iter().map(f64::abs).fold(0.0, f64::max);
    let direction = unit(Vec3::new(
        direction.x() / largest,
        direction.y() / largest,
        direction.z() / largest,
    ))
    .ok_or("no direction")?;
    // Work from the point of the line nearest the body, so that the way to
    // it costs one rounding.
    let back = -start.dot(direction);
    let from = start + direction * back;
    let line = line(model, from, direction, start.length()).ok_or("no direction")?;
    let events = settle(model, &line, passed)?;
    let mut hits = Vec::new();
    for event in events {
        let round = 4.0 * f64::EPSILON * (back.abs() + event.hi.abs());
        let (lo, hi) = (event.lo + back - round, event.hi + back + round);
        if hi - lo > 2.0 * WIDE {
            return Err("uncertain place");
        }
        // A ray that starts on the boundary does not meet it there.
        if lo > 0.0 {
            hits.push(lo.midpoint(hi));
        }
    }
    Ok(hits)
}

fn line(model: &Model, from: Vec3, direction: Vec3, far: f64) -> Option<Line> {
    let helper = {
        let [x, y, z] = direction.0.map(f64::abs);
        if x <= y && x <= z {
            Vec3::new(1.0, 0.0, 0.0)
        } else if y <= z {
            Vec3::new(0.0, 1.0, 0.0)
        } else {
            Vec3::new(0.0, 0.0, 1.0)
        }
    };
    let x = unit(helper.cross(direction))?;
    let size = model.size + model.reach() + from.length() + far;
    size.is_finite().then_some(Line {
        from,
        unit: direction,
        across: [x, direction.cross(x)],
        size,
    })
}

/// Every meeting of the line with a face, before the trims are weighed
/// against each other.
///
/// `passed` names the faces whose carrier the line is known not to enter.
fn meetings(model: &mut Model, line: &Line, passed: &[bool]) -> Result<Vec<Event>, Open> {
    let mut events = Vec::new();
    // Two faces may each miss a shared edge by what the edges stray.
    let near = 2.0 * model.stray + 1e-10 + 256.0 * f64::EPSILON * line.size;
    for face in 0..model.faces.len() {
        let piece = &model.faces[face];
        if !piece
            .roots
            .iter()
            .any(|&r| line.may_meet(&piece.nodes[r as usize].span))
        {
            continue;
        }
        let reversed = model.trims[face].reversed;
        let whole = model.trims[face].trim.kind == Kind::Whole;
        // Such a face is first to be followed: that also tells whether its
        // edges close on the patch.
        let unread = model.trims[face].trim.kind == Kind::Superset && model.follow.is_empty();
        // An open meeting's sense is only as good as the face's own.
        let known = model.trims[face].facing;
        let Carrier::Surface(surface) = &piece.carrier else {
            return Err("no carrier");
        };
        if matches!(surface, Surface::Nurbs(_)) {
            for c in nets::meetings(model, face, line, near).ok_or("budget on a spline face")? {
                let on = if whole {
                    Some(true)
                } else if c.along.is_some() {
                    model.beside_place(face, c.at, near)
                } else {
                    None
                };
                if on == Some(false) {
                    continue;
                }
                if unread {
                    return Err("a face with no trim");
                }
                events.push(Event {
                    lo: c.lo,
                    hi: c.hi,
                    leaves: known.and(c.along).map(|along| along != reversed),
                    settled: known.is_some()
                        && on == Some(true)
                        && c.along.is_some()
                        && c.place == Place::Interior,
                });
            }
            continue;
        }
        let span = &piece.nodes[piece.roots[0] as usize].span;
        let centre = (span.c - line.from).dot(line.unit);
        let reach = span.reach() * 1.01 + 1e-6 * WIDE + near;
        let stretch = (centre - reach, centre + reach);
        let mut found = Vec::new();
        let met = roots::meetings(surface, line.from, line.unit, stretch, line.size)
            .ok_or("budget on an analytic face")?;
        for root in met {
            if root.along.is_some() {
                found.push(root);
            } else if passed.get(face) != Some(&true) {
                let window = (root.lo, root.hi);
                match roots::resolve(surface, line.from, line.unit, window, line.size) {
                    Some(roots) => found.extend(roots),
                    None => found.push(root),
                }
            }
        }
        for root in found {
            if unread {
                return Err("a face with no trim");
            }
            let sense = root.along.map(|along| along != reversed);
            let sure = sense.filter(|_| whole || known.is_some());
            sift(model, face, line, near, root, [sense, sure], &mut events)?;
        }
    }
    events.compact_sort_by(|a, b| a.lo.total_cmp(&b.lo).then(a.hi.total_cmp(&b.hi)));
    Ok(events)
}

/// Read a carrier's meeting against the face's trim. A window is halved
/// while part of it may be on the face.
fn sift(
    model: &mut Model,
    face: usize,
    line: &Line,
    near: f64,
    root: roots::Root,
    [sense, sure]: [Option<bool>; 2],
    events: &mut Vec<Event>,
) -> Result<(), Open> {
    let mut stack = vec![(root.lo, root.hi)];
    let mut work = 0;
    while let Some((lo, hi)) = stack.pop() {
        work += 1;
        if work > 512 {
            return Err("a long tangency");
        }
        let t = lo.midpoint(hi);
        let half = 0.5 * (hi - lo);
        match model.beside(face, line.from + line.unit * t, near + half) {
            Some(false) => {}
            Some(true) if root.along.is_some() => events.push(Event {
                lo,
                hi,
                leaves: sense,
                settled: true,
            }),
            // A tangency within the face, or a crossing too near its edge.
            _ if root.along.is_some() || hi - lo <= 0.5 * WIDE => events.push(Event {
                lo,
                hi,
                leaves: sure,
                settled: false,
            }),
            // It runs along the face.
            Some(true) => return Err("the ray runs along a face"),
            None => {
                stack.push((t, hi));
                stack.push((lo, t));
            }
        }
    }
    Ok(())
}

/// Join open meetings that are one within the tolerance.
fn join(events: Vec<Event>) -> Result<Vec<Event>, Open> {
    let mut out: Vec<Event> = Vec::with_capacity(events.len());
    for event in events {
        if !event.settled
            && let Some(last) = out.last_mut()
            && !last.settled
            && event.lo - last.hi <= 0.01 * WIDE
        {
            last.hi = last.hi.max(event.hi);
            if last.leaves != event.leaves {
                last.leaves = None;
            }
            if last.hi - last.lo > WIDE {
                return Err("a wide meeting");
            }
            continue;
        }
        out.push(event);
    }
    Ok(out)
}

/// The crossings among the meetings of a line, in order.
fn settle(model: &mut Model, line: &Line, passed: &[bool]) -> Result<Vec<Event>, Open> {
    let events = join(meetings(model, line, passed)?)?;
    let mut out = Vec::new();
    let mut inside = false;
    let mut i = 0;
    while i < events.len() {
        let event = events[i];
        if event.settled {
            if event.leaves != Some(inside) {
                return Err(ASTRAY);
            }
            inside = !inside;
            out.push(event);
            i += 1;
            continue;
        }
        // The run of open meetings, and the material after it.
        let end = (i..events.len())
            .find(|&k| events[k].settled)
            .unwrap_or(events.len());
        let after = match events.get(end) {
            Some(next) => next.leaves == Some(true),
            None => false,
        };
        for k in i..end {
            let next = if k + 1 == end {
                after
            } else {
                // Leaving where nothing is inside, or entering where all is,
                // crosses nothing.
                let idle = events[k].leaves == Some(!inside);
                if idle {
                    inside
                } else {
                    let (a, b) = (events[k].hi, events[k + 1].lo);
                    if b - a <= 0.01 * WIDE {
                        return Err("meetings too near");
                    }
                    material(model, line, a.midpoint(b)).ok_or("undecided material")?
                }
            };
            if next != inside {
                if events[k].leaves == Some(!inside) {
                    return Err(ASTRAY);
                }
                out.push(Event {
                    leaves: Some(inside),
                    ..events[k]
                });
            }
            inside = next;
        }
        i = end;
    }
    if inside { Err(ASTRAY) } else { Ok(out) }
}

/// Whether the point at `t` of the line is in the material, by the first
/// settled crossing of another line through it.
fn material(model: &mut Model, line: &Line, t: f64) -> Option<bool> {
    let p = line.from + line.unit * t;
    for d in ASIDE {
        let Some(direction) = unit(Vec3::new(d[0], d[1], d[2])) else {
            continue;
        };
        let Some(other) = self::line(model, p, direction, 0.0) else {
            continue;
        };
        let Ok(events) = meetings(model, &other, &[]).and_then(join) else {
            continue;
        };
        // Only a point no open meeting touches, with a settled crossing or
        // nothing at all next to it, is read.
        if events.iter().any(|e| e.lo <= 0.0 && e.hi >= 0.0) {
            continue;
        }
        let ahead = events.iter().find(|e| e.lo > 0.0);
        let behind = events.iter().rev().find(|e| e.hi < 0.0);
        let fore = match ahead {
            None => Some(false),
            Some(e) if e.settled => e.leaves,
            Some(_) => None,
        };
        let aft = match behind {
            None => Some(false),
            Some(e) if e.settled => e.leaves.map(|leaves| !leaves),
            Some(_) => None,
        };
        match (fore, aft) {
            (Some(a), Some(b)) if a != b => return None,
            (Some(a), _) | (None, Some(a)) => return Some(a),
            (None, None) => {}
        }
    }
    None
}

impl Model {
    /// The farthest any cell of a face reaches from the origin.
    fn reach(&self) -> f64 {
        let cells = self
            .faces
            .iter()
            .flat_map(|f| f.roots.iter().map(move |&r| (f, r)));
        let spans = cells.map(|(f, r)| &f.nodes[r as usize].span);
        most(spans.map(|s| s.c.length() + s.reach()))
    }

    /// [`Model::beside`] for a NURBS carrier's point by its chart place.
    fn beside_place(&mut self, face: usize, at: ([f64; 2], [f64; 2]), near: f64) -> Option<bool> {
        let Carrier::Surface(surface) = &self.faces[face].carrier else {
            return None;
        };
        self.trims[face]
            .trim
            .beside_place(surface, &mut self.edges, at, near)
    }

    /// Whether every point of the carrier within `near` of `p` is on the
    /// face, or none is.
    fn beside(&mut self, face: usize, p: Vec3, near: f64) -> Option<bool> {
        let piece = &self.faces[face];
        let Carrier::Surface(surface) = &piece.carrier else {
            return None;
        };
        self.trims[face]
            .trim
            .beside(surface, &mut self.edges, p, near)
    }
}
