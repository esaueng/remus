//! A straight plane × plane section cut where it crosses a hole of either
//! planar face.
//!
//! Phase FF clips a plane × plane line to each face's OUTER polygon
//! (`clip_line_to_face`) and hands the same piece to both faces. A hole of
//! one face is invisible to that clip, so a line crossing it reaches the
//! OTHER face whole: on the partner it runs over the hole as if the holed
//! face were material there, and ends nowhere the partner's other sections
//! meet it. A plate drilled near the edge of a box it is fused with put the
//! plate's top and bottom lines across the box side whole, past the two
//! rulings where the hole's wall meets that side; the box side's loops never
//! closed, its face was split wrongly, and the union came back with
//! misoriented faces and the hole's wall missing.
//!
//! This module reads the holes of a planar face exactly, as lines and
//! circular arcs, and returns the windows of the section that lie outside
//! every hole. A hole with any other edge, a section running along a hole's
//! edge, or a window whose middle lies within the band of a hole's boundary
//! is not read, and the section keeps its previous handling.

use remus_math::compact_sort::CompactSort;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point2, Point3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{FaceId, FaceSurface};

use crate::builder::classify_2d::{PlanarLoopEdge, point_in_planar_loop};
use crate::builder::plane_frame::PlaneFrame;
use crate::ds::{GfaArena, PaveBlockId};
use crate::error::AlgoError;

/// The band, in linear tolerances, within which a point is read as on a
/// hole's boundary: the weld radius of the section tolerance model.
const BAND_FACTOR: f64 = 10.0;

/// The windows of the segment `start → end`, as fractions of it, that lie
/// outside every hole of the planar face `face_id`.
///
/// `Ok(None)` when the face has no hole the segment enters, or when it
/// cannot be read exactly: a face that is not a plane, a segment off its
/// plane, a hole edge that is not a line or a circle in the plane, a circle
/// with no stored parameter range, a segment collinear with a hole edge, or
/// a window too near a hole's boundary to decide, or a window that ends at
/// a crossing where no vertex of `anchors` lies. The caller then keeps the
/// segment whole, as before.
///
/// `anchors` are the vertices the earlier phases placed on the face's hole
/// edges (see [`hole_anchors`]). A section cut at a hole's boundary must end
/// on one of them: the hole edge is split only at its paves, so a section
/// ending between them would split the hole edge in this face and not in
/// the faces it shares the edge with.
///
/// # Errors
///
/// Returns a topology error when a face, wire, edge or vertex is missing.
pub(super) fn windows_outside_holes(
    topo: &Topology,
    face_id: FaceId,
    start: Point3,
    end: Point3,
    anchors: &[Point3],
    tol: Tolerance,
) -> Result<Option<Vec<(f64, f64)>>, AlgoError> {
    let face = topo.face(face_id)?;
    let FaceSurface::Plane { normal, d } = face.surface() else {
        return Ok(None);
    };
    if face.inner_wires().is_empty() {
        return Ok(None);
    }
    let band = tol.linear * BAND_FACTOR;
    let Some(unit) = normal.normalize().ok() else {
        return Ok(None);
    };
    let scale = normal.length();
    let off_plane = |p: Point3| {
        ((p.x() * normal.x() + p.y() * normal.y() + p.z() * normal.z()) - d).abs() / scale > band
    };
    if off_plane(start) || off_plane(end) {
        return Ok(None);
    }
    let frame = PlaneFrame::from_normal_and_point(unit, start);
    let s = frame.project(start);
    let e = frame.project(end);
    let dir = e - s;
    let length = dir.length();
    if length <= 2.0 * band {
        return Ok(None);
    }

    let mut cuts = vec![0.0, 1.0];
    let mut boundary: Vec<Boundary> = Vec::new();
    let mut holes: Vec<Vec<PlanarLoopEdge>> = Vec::with_capacity(face.inner_wires().len());
    for &wire_id in face.inner_wires() {
        let mut loop_edges = Vec::new();
        for oe in topo.wire(wire_id)?.edges() {
            let edge = topo.edge(oe.edge())?;
            let (s3, e3) = (
                topo.vertex(edge.start())?.point(),
                topo.vertex(edge.end())?.point(),
            );
            if off_plane(s3) || off_plane(e3) {
                return Ok(None);
            }
            match edge.curve() {
                EdgeCurve::Line => {
                    let (a, b) = (frame.project(s3), frame.project(e3));
                    boundary.push(Boundary::Segment(a, b));
                    match segment_crossing(s, dir, length, a, b, band) {
                        Crossing::Parallel => {}
                        Crossing::Collinear => return Ok(None),
                        Crossing::At(f) => cuts.push(f),
                    }
                }
                EdgeCurve::Circle(circle) => {
                    if circle.normal().cross(unit).length() > 1e-9 {
                        return Ok(None);
                    }
                    let c = frame.project(circle.center());
                    boundary.push(Boundary::Circle(c, circle.radius()));
                    cuts.extend(circle_crossings(s, dir, c, circle.radius()));
                }
                EdgeCurve::Ellipse(_)
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => return Ok(None),
            }
            // Only an edge with authoritative parameters is read: a
            // circle's branch is not recoverable from its end points.
            let Ok((u0, u1)) = edge.strict_domain() else {
                return Ok(None);
            };
            let forward = oe.is_forward();
            let at = |t: f64| {
                let t = if forward { t } else { 1.0 - t };
                edge.curve()
                    .evaluate_with_endpoints((u1 - u0).mul_add(t, u0), s3, e3)
            };
            let closed = edge.start() == edge.end();
            let Some(projected) =
                PlanarLoopEdge::project(edge.curve(), at, closed, &frame, tol.angular)
            else {
                return Ok(None);
            };
            loop_edges.push(projected);
        }
        if loop_edges.is_empty() {
            return Ok(None);
        }
        holes.push(loop_edges);
    }

    cuts.retain(|f| (0.0..=1.0).contains(f));
    cuts.compact_sort_by(f64::total_cmp);
    // Cuts closer than the band are one crossing (a corner of a hole, or a
    // circle the segment only grazes).
    let mut merged: Vec<f64> = Vec::with_capacity(cuts.len());
    for f in cuts {
        if let Some(last) = merged.last_mut()
            && (f - *last) * length <= band
        {
            if f >= 1.0 {
                *last = 1.0;
            }
            continue;
        }
        merged.push(f);
    }
    if merged.len() < 2 {
        return Ok(None);
    }
    // Each stretch between consecutive cuts lies wholly inside or wholly
    // outside every inner wire: read it at its middle.
    let mut in_hole: Vec<bool> = Vec::with_capacity(merged.len() - 1);
    for pair in merged.windows(2) {
        let mid = (pair[0] + pair[1]) * 0.5;
        let p = Point2::new(dir.x().mul_add(mid, s.x()), dir.y().mul_add(mid, s.y()));
        // A stretch running along a hole's boundary (a section retracing a
        // hole edge) is neither inside nor outside: leave the line whole.
        if boundary.iter().any(|b| b.distance(p) <= band) {
            return Ok(None);
        }
        // Inner wires nest as void and material in turn (a hole holding an
        // island holding a hole), so a point is in the void when an odd
        // number of them hold it.
        let mut inside = false;
        for hole in &holes {
            match point_in_planar_loop(p, hole, band) {
                Some(true) => inside = !inside,
                Some(false) => {}
                None => return Ok(None),
            }
        }
        in_hole.push(inside);
    }
    // Nothing to cut, or nothing left: a section wholly inside the holes is
    // not dropped here.
    if !in_hole.iter().any(|&inside| inside) || in_hole.iter().all(|&inside| inside) {
        return Ok(None);
    }
    let mut windows = Vec::new();
    let mut open: Option<f64> = None;
    for (i, &inside) in in_hole.iter().enumerate() {
        match (inside, open) {
            (false, None) => open = Some(merged[i]),
            (true, Some(from)) => {
                windows.push((from, merged[i]));
                open = None;
            }
            _ => {}
        }
    }
    if let Some(from) = open {
        windows.push((from, 1.0));
    }
    let anchored = |f: f64| {
        let p = start + (end - start) * f;
        anchors.iter().any(|a| (*a - p).length() <= band)
    };
    for &(from, to) in &windows {
        if (from > 0.0 && !anchored(from)) || (to < 1.0 && !anchored(to)) {
            return Ok(None);
        }
    }
    Ok(Some(windows))
}

/// The positions of the vertices on the hole edges of `face_id`: each edge's
/// own ends and every pave of its pave blocks, the points the earlier phases
/// split those edges at.
///
/// # Errors
///
/// Returns a topology error when a face, wire, edge or vertex is missing.
pub(super) fn hole_anchors(
    topo: &Topology,
    arena: &GfaArena,
    face_id: FaceId,
) -> Result<Vec<Point3>, AlgoError> {
    let face = topo.face(face_id)?;
    let mut points = Vec::new();
    for &wire_id in face.inner_wires() {
        for oe in topo.wire(wire_id)?.edges() {
            let edge = topo.edge(oe.edge())?;
            points.push(topo.vertex(edge.start())?.point());
            points.push(topo.vertex(edge.end())?.point());
            let mut pending: Vec<PaveBlockId> = arena
                .edge_pave_blocks
                .get(&oe.edge())
                .cloned()
                .unwrap_or_default();
            while let Some(id) = pending.pop() {
                let Some(block) = arena.pave_blocks.get(id) else {
                    continue;
                };
                for pave in std::iter::once(&block.start)
                    .chain(std::iter::once(&block.end))
                    .chain(block.extra_paves.iter())
                {
                    points.push(topo.vertex(arena.resolve_vertex(pave.vertex))?.point());
                }
                pending.extend(block.children.iter().copied());
            }
        }
    }
    Ok(points)
}

/// A hole edge in the segment's frame, for the distance guard.
enum Boundary {
    /// A straight edge between two points.
    Segment(Point2, Point2),
    /// A circular edge, read as its whole circle (a conservative distance).
    Circle(Point2, f64),
}

impl Boundary {
    fn distance(&self, p: Point2) -> f64 {
        match *self {
            Self::Segment(a, b) => {
                let ab = b - a;
                let len2 = ab.dot(ab);
                let t = if len2 > 0.0 {
                    ((p - a).dot(ab) / len2).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                let q = Point2::new(ab.x().mul_add(t, a.x()), ab.y().mul_add(t, a.y()));
                (p - q).length()
            }
            Self::Circle(c, r) => ((p - c).length() - r).abs(),
        }
    }
}

enum Crossing {
    /// The segment and the edge do not meet inside both.
    Parallel,
    /// The segment runs along the edge's line within the band.
    Collinear,
    /// The segment crosses the edge at this fraction of itself.
    At(f64),
}

/// Where the segment `s + f·dir` (`f ∈ [0, 1]`) crosses the edge `a → b`.
fn segment_crossing(
    s: Point2,
    dir: remus_math::vec::Vec2,
    length: f64,
    a: Point2,
    b: Point2,
    band: f64,
) -> Crossing {
    let edge = b - a;
    let edge_length = edge.length();
    if edge_length <= band {
        return Crossing::Parallel;
    }
    let denom = dir.x() * edge.y() - dir.y() * edge.x();
    let offset = a - s;
    // Distance of the edge's start from the segment's line.
    let dist_a = (dir.x() * offset.y() - dir.y() * offset.x()).abs() / length;
    if denom.abs() <= 1e-12 * length * edge_length {
        let to_b = b - s;
        let dist_b = (dir.x() * to_b.y() - dir.y() * to_b.x()).abs() / length;
        if dist_a <= band && dist_b <= band {
            // Collinear: only an overlap matters.
            let fa = (offset.x() * dir.x() + offset.y() * dir.y()) / (length * length);
            let fb = (to_b.x() * dir.x() + to_b.y() * dir.y()) / (length * length);
            let (lo, hi) = if fa <= fb { (fa, fb) } else { (fb, fa) };
            if (hi.min(1.0) - lo.max(0.0)) * length > -band {
                return Crossing::Collinear;
            }
        }
        return Crossing::Parallel;
    }
    let f = (offset.x() * edge.y() - offset.y() * edge.x()) / denom;
    let g = (offset.x() * dir.y() - offset.y() * dir.x()) / denom;
    let slack = band / edge_length;
    if (-slack..=1.0 + slack).contains(&g) {
        Crossing::At(f)
    } else {
        Crossing::Parallel
    }
}

/// The fractions at which the segment `s + f·dir` meets the circle of
/// `radius` about `c` (its full carrier: crossings off the arc only add
/// cuts that the middle reading merges away).
fn circle_crossings(s: Point2, dir: remus_math::vec::Vec2, c: Point2, radius: f64) -> Vec<f64> {
    let a = dir.x().mul_add(dir.x(), dir.y() * dir.y());
    let off = s - c;
    let half_b = off.x().mul_add(dir.x(), off.y() * dir.y());
    // `|off|² − r²` as a product, to keep its cancellation small.
    let dist = off.length();
    let cc = (dist - radius) * (dist + radius);
    let disc = half_b.mul_add(half_b, -a * cc);
    if disc < 0.0 || a <= 0.0 {
        return Vec::new();
    }
    let root = disc.sqrt();
    // Cancellation-free roots.
    let q = -(half_b + root.copysign(half_b));
    let mut out = Vec::with_capacity(2);
    if q == 0.0 {
        out.push(0.0);
    } else {
        out.push(q / a);
        out.push(cc / q);
    }
    out
}

#[cfg(test)]
mod tests;
