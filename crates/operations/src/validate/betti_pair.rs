//! Certificates for two outer components whose bounds overlap. A single
//! contractible intersection joins the pieces without adding a cycle.
//! With more pieces a segment could contain other contacts, so do not
//! feed a representative point into the vertex contact graph.

// Equality here is a proof obligation. A near miss cannot certify a contact.
#![allow(clippy::float_cmp)]

use remus_math::{aabb::Aabb3, surfaces::SphericalSurface};
use remus_topology::shell::ShellId;

use super::{ComponentExtent, EdgeCurve, FaceId, FaceSurface, Point3, Topology};

pub(super) mod cylinder;

pub(super) enum Relation {
    Separate,
    Joined,
}

pub(super) fn certify(
    topo: &Topology,
    parts: &[Vec<FaceId>],
    extents: &[ComponentExtent],
    inner: &[ShellId],
) -> Option<Relation> {
    let ([a, b], [ea, eb]) = (parts, extents) else {
        return None;
    };
    if let [cavity] = inner {
        let void = sphere(topo, topo.shell(*cavity).ok()?.faces(), true)?;
        for (island, wall, bounds) in [(a, b, eb.bounds), (b, a, ea.bounds)] {
            if let Some(ball) = sphere(topo, island, false)
                && inside_ball(ball, void.center(), void.radius())
                && (0..3).all(|i| {
                    let c = void.center().0[i];
                    (c - void.radius()).next_down() > bounds.min.0[i]
                        && (c + void.radius()).next_up() < bounds.max.0[i]
                })
                && cuboid(topo, wall, bounds)
            {
                return Some(Relation::Separate);
            }
        }
        return None;
    }
    if !inner.is_empty() {
        return None;
    }

    match (sphere(topo, a, false), sphere(topo, b, false)) {
        (Some(x), Some(y)) => spheres(x, y),
        (Some(ball), None) => through_ring(topo, b, ball),
        (None, Some(ball)) => through_ring(topo, a, ball),
        (None, None) => {
            // The boxes themselves must meet in precisely one segment.
            // A face interface demands sewing; volume overlap is invalid.
            let (x, y) = (ea.bounds, eb.bounds);
            let ends = (0..3)
                .filter(|&i| x.max.0[i] == y.min.0[i] || y.max.0[i] == x.min.0[i])
                .count();
            (ends == 2 && cuboid(topo, a, x) && cuboid(topo, b, y)).then_some(Relation::Joined)
        }
    }
}

fn sphere<'a>(topo: &'a Topology, faces: &[FaceId], inner: bool) -> Option<&'a SphericalSurface> {
    use remus_topology::sphere_trim::circular_sphere_equator_partition;
    let [first, second] = faces else { return None };
    let (a, b) = (topo.face(*first).ok()?, topo.face(*second).ok()?);
    let (FaceSurface::Sphere(x), FaceSurface::Sphere(y)) = (a.surface(), b.surface()) else {
        return None;
    };
    let (north, south) = (
        topo.wire(a.outer_wire()).ok()?,
        topo.wire(b.outer_wire()).ok()?,
    );
    if a.is_reversed() != inner
        || b.is_reversed() != inner
        || !a.inner_wires().is_empty()
        || !b.inner_wires().is_empty()
        || x.center() != y.center()
        || x.radius() != y.radius()
        || x.z_axis() != y.z_axis()
        || !north.is_closed()
        || !south.is_closed()
        || north.edges().len() != south.edges().len()
        || !north
            .edges()
            .iter()
            .zip(south.edges().iter().rev())
            .all(|(u, v)| u.edge() == v.edge() && u.is_forward() != v.is_forward())
    {
        return None;
    }
    // Same seam roundoff as the native sphere recognizer. It qualifies
    // only the partition, never the gap or tangency between components.
    let scale = x
        .center()
        .0
        .into_iter()
        .map(f64::abs)
        .fold(x.radius(), f64::max);
    circular_sphere_equator_partition(topo, x, north.edges(), 128.0 * f64::EPSILON * scale)
        .then_some(x)
}

// Round every operation outwards, including the coordinate subtractions.
// Require a positive lower bound before squaring the available clearance.
fn inside_ball(ball: &SphericalSurface, center: Point3, radius: f64) -> bool {
    let room = (radius - ball.radius()).next_down();
    let mut squared = 0.0;
    for d in (ball.center() - center).0 {
        let upper = d.abs().next_up();
        squared = (squared + (upper * upper).next_up()).next_up();
    }
    room > 0.0 && squared < (room * room).next_down()
}

fn through_ring(topo: &Topology, faces: &[FaceId], ball: &SphericalSurface) -> Option<Relation> {
    // The full doubly periodic torus lies outside the open central
    // ball of radius R-r, regardless of the direction of its axis.
    let [id] = faces else { return None };
    let face = topo.face(*id).ok()?;
    let FaceSurface::Torus(ring) = face.surface() else {
        return None;
    };
    let wire = topo.wire(face.outer_wire()).ok()?;
    let [a, b, ar, br] = wire.edges() else {
        return None;
    };
    if face.is_reversed()
        || !face.inner_wires().is_empty()
        || !wire.is_closed()
        || a.edge() == b.edge()
        || a.edge() != ar.edge()
        || a.is_forward() == ar.is_forward()
        || b.edge() != br.edge()
        || b.is_forward() == br.is_forward()
    {
        return None;
    }
    for oe in [a, b] {
        let edge = topo.edge(oe.edge()).ok()?;
        if !edge.is_closed()
            || !matches!(edge.curve(), EdgeCurve::Line)
            || edge.strict_domain().is_err()
        {
            return None;
        }
    }
    inside_ball(
        ball,
        ring.center(),
        (ring.major_radius() - ring.minor_radius()).next_down(),
    )
    .then_some(Relation::Separate)
}

// TwoSum records the rounding residual. Equal rounded sums alone would
// accept both a small overlap and a small gap as an external tangency.
fn exact_sum(a: f64, b: f64) -> (f64, f64) {
    let sum = a + b;
    let part = sum - a;
    (sum, (a - (sum - part)) + (b - part))
}

fn spheres(a: &SphericalSurface, b: &SphericalSurface) -> Option<Relation> {
    let sum = exact_sum(a.radius(), b.radius());
    let mut squared = 0.0;
    for i in 0..3 {
        let (x, y) = (a.center().0[i], b.center().0[i]);
        let lower = (x - y).abs().next_down().max(0.0);
        squared = (squared + (lower * lower).next_down()).next_down();
        if sum.0.is_finite()
            && sum == exact_sum(x.max(y), -x.min(y))
            && (0..3).all(|j| j == i || a.center().0[j] == b.center().0[j])
        {
            return Some(Relation::Joined);
        }
    }
    let upper = sum.0.next_up();
    (squared > (upper * upper).next_up()).then_some(Relation::Separate)
}

// Each supporting plane must occur exactly once, with the four corners
// of its rectangle visited cyclically. The caller already checked edge
// incidences, vertex links and wire continuity.
fn cuboid(topo: &Topology, faces: &[FaceId], bounds: Aabb3) -> bool {
    faces.len() == 6 && box_sides(topo, faces, bounds, None)
}

fn box_sides(
    topo: &Topology,
    faces: &[FaceId],
    bounds: Aabb3,
    split: Option<(usize, bool)>,
) -> bool {
    if (0..3).any(|i| bounds.min.0[i] >= bounds.max.0[i]) {
        return false;
    }
    let mut seen = [[false; 2]; 3];
    for &id in faces {
        let Ok(face) = topo.face(id) else {
            return false;
        };
        let FaceSurface::Plane { normal, d } = face.surface() else {
            return false;
        };
        let Some(i) = normal.0.iter().position(|v| v.abs() == 1.0) else {
            return false;
        };
        let (u, v) = ((i + 1) % 3, (i + 2) % 3);
        let sign = normal.0[i];
        let high = sign > 0.0;
        let level = if high {
            bounds.max.0[i]
        } else {
            bounds.min.0[i]
        };
        if face.is_reversed()
            || !face.inner_wires().is_empty()
            || normal.0[u] != 0.0
            || normal.0[v] != 0.0
            || *d != sign * level
        {
            return false;
        }
        let Ok(wire) = topo.wire(face.outer_wire()) else {
            return false;
        };
        // View from the outside, including on the three low sides.
        let (u, v) = if high { (u, v) } else { (v, u) };
        if !wire.is_closed() {
            return false;
        }
        let repeated = std::mem::replace(&mut seen[i][usize::from(high)], true);
        if split == Some((i, high)) {
            // A cap can split the contact side into planar panels.
            // The other five rectangles leave precisely this perimeter.
            // Every internal cut cancels by opposite edge incidence, so
            // the panels together wind once over the whole rectangle,
            // even when a cut is slanted or an edge subdivided.
            if wire.edges().len() < 3
                || !wire.edges().iter().all(|oe| {
                    let Ok(edge) = topo.edge(oe.edge()) else {
                        return false;
                    };
                    matches!(edge.curve(), EdgeCurve::Line)
                        && edge.strict_domain().is_ok()
                        && topo
                            .vertex(oe.oriented_start(edge))
                            .is_ok_and(|p| p.point().0[i] == level)
                })
            {
                return false;
            }
        } else if repeated || !rectangle(topo, wire.edges(), bounds, [i, u, v], level) {
            return false;
        }
    }
    seen.into_iter().flatten().all(|present| present)
}

// A boolean can split either end of the shared interval. Require every
// line to advance strictly along the perimeter, and exactly one lap.
// Wire continuity was checked by has_vertex_disks.
fn rectangle(
    topo: &Topology,
    edges: &[remus_topology::wire::OrientedEdge],
    bounds: Aabb3,
    [i, u, v]: [usize; 3],
    level: f64,
) -> bool {
    let (lo, hi) = (bounds.min.0, bounds.max.0);
    let mut corners = 0;
    for oe in edges {
        let Ok(edge) = topo.edge(oe.edge()) else {
            return false;
        };
        if !matches!(edge.curve(), EdgeCurve::Line) || edge.strict_domain().is_err() {
            return false;
        }
        let (Ok(start), Ok(end)) = (
            topo.vertex(oe.oriented_start(edge)),
            topo.vertex(oe.oriented_end(edge)),
        ) else {
            return false;
        };
        let (p, q) = (start.point().0, end.point().0);
        if p[i] != level {
            return false;
        }
        let along_u =
            p[v] == q[v] && ((p[v] == lo[v] && p[u] < q[u]) || (p[v] == hi[v] && p[u] > q[u]));
        let along_v =
            p[u] == q[u] && ((p[u] == hi[u] && p[v] < q[v]) || (p[u] == lo[u] && p[v] > q[v]));
        if !along_u && !along_v {
            return false;
        }
        if (p[u] == lo[u] || p[u] == hi[u]) && (p[v] == lo[v] || p[v] == hi[v]) {
            corners += 1;
        }
    }
    corners == 4
}
