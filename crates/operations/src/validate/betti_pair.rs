//! Certificates for two outer components whose bounds overlap. A single
//! contractible intersection joins the pieces without adding a cycle.
//! With more pieces a segment could contain other contacts, so do not
//! feed a representative point into the vertex contact graph.

// Equality here is a proof obligation. A near miss cannot certify a contact.
#![allow(clippy::float_cmp)]

use remus_math::{aabb::Aabb3, surfaces::SphericalSurface};
use remus_topology::{OrientedEdge, shell::ShellId};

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
    faces.len() == 6 && box_sides(topo, faces, bounds)
}

fn box_sides(topo: &Topology, faces: &[FaceId], bounds: Aabb3) -> bool {
    if (0..3).any(|i| bounds.min.0[i] >= bounds.max.0[i]) {
        return false;
    }
    let mut sides: [Vec<_>; 6] = std::array::from_fn(|_| Vec::new());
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
        let sign = normal.0[i];
        let high = sign > 0.0;
        let level = if high {
            bounds.max.0[i]
        } else {
            bounds.min.0[i]
        };
        if face.is_reversed()
            || !face.inner_wires().is_empty()
            || normal.0[(i + 1) % 3] != 0.0
            || normal.0[(i + 2) % 3] != 0.0
            || *d != sign * level
        {
            return false;
        }
        let Ok(wire) = topo.wire(face.outer_wire()) else {
            return false;
        };
        if !wire.is_closed() {
            return false;
        }
        sides[2 * i + usize::from(high)].push(wire.edges());
    }
    sides.iter().enumerate().all(|(side, panels)| {
        let i = side / 2;
        let (u, v) = ((i + 1) % 3, (i + 2) % 3);
        // View from the outside, including on the three low sides.
        let (axes, level) = if side % 2 == 1 {
            ([i, u, v], bounds.max.0[i])
        } else {
            ([i, v, u], bounds.min.0[i])
        };
        match panels.as_slice() {
            [] => false,
            [edges] => rectangle(topo, edges, bounds, axes, level),
            _ => panel_perimeter(topo, panels, bounds, axes, level)
                .is_some_and(|edges| rectangle(topo, &edges, bounds, axes, level)),
        }
    })
}

// A cap cut may be slanted and subdivided. Prove a simple, positively
// oriented strip without assuming those vertices are collinear. The
// forward chain lies strictly below the backward chain. Thus a change
// of direction requires an end wall, which can occur only at an extreme
// and must advance consistently. Count one lap to exclude repeated strips.
fn strip(points: &[Point3], x: usize, y: usize, sign: f64) -> bool {
    let Some(bounds) = Aabb3::try_from_points(points.iter().copied()) else {
        return false;
    };
    let (lo, hi) = (bounds.min.0[x], bounds.max.0[x]);
    let mut laps = 0;
    let mut bottom = f64::NEG_INFINITY;
    let mut top = f64::INFINITY;
    let mut p = points[points.len() - 1].0;
    for point in points {
        let q = point.0;
        let (a, b) = (sign * p[y], sign * q[y]);
        if p[x] < q[x] {
            laps += usize::from(p[x] == lo);
            bottom = bottom.max(a.max(b));
        } else if p[x] > q[x] {
            top = top.min(a.min(b));
        } else if !(p[x] == lo && a > b || p[x] == hi && a < b) {
            return false;
        }
        p = q;
    }
    laps == 1 && bottom < top
}

// Internal cuts cancel only as opposite uses of the same edge on
// this side. The remaining chain must be one full rectangle. Since
// all panels wind positively, their winding numbers then sum to one
// everywhere inside the side, ruling out gaps and overlapping interiors.
fn panel_perimeter(
    topo: &Topology,
    panels: &[&[OrientedEdge]],
    bounds: Aabb3,
    [i, u, v]: [usize; 3],
    level: f64,
) -> Option<Vec<OrientedEdge>> {
    use std::collections::BTreeMap;
    let (lo, hi) = (bounds.min.0, bounds.max.0);
    let mut cuts = BTreeMap::new();
    let mut outgoing = BTreeMap::new();
    for &panel in panels {
        let mut vertices = Vec::with_capacity(panel.len());
        for &oe in panel {
            let edge = topo.edge(oe.edge()).ok()?;
            if !matches!(edge.curve(), EdgeCurve::Line) || edge.strict_domain().is_err() {
                return None;
            }
            let start = oe.oriented_start(edge);
            let end = oe.oriented_end(edge);
            let point = topo.vertex(start).ok()?.point();
            if point.0[i] != level {
                return None;
            }
            vertices.push(point);
            let p = point.0;
            let q = topo.vertex(end).ok()?.point().0;
            if [u, v]
                .into_iter()
                .any(|j| p[j] == q[j] && (p[j] == lo[j] || p[j] == hi[j]))
            {
                if outgoing.insert(start, (oe, end)).is_some() {
                    return None;
                }
            } else if let Some(forward) = cuts.remove(&oe.edge()) {
                // The caller already requires two uses in the entire shell.
                if forward == oe.is_forward() {
                    return None;
                }
            } else {
                cuts.insert(oe.edge(), oe.is_forward());
            }
        }
        // Exchanging the axes reverses the viewing direction.
        if !strip(&vertices, u, v, 1.) && !strip(&vertices, v, u, -1.) {
            return None;
        }
    }
    if !cuts.is_empty() {
        return None;
    }
    // Consume every exterior edge exactly once on one closed walk.
    let first = *outgoing.keys().next()?;
    let mut current = first;
    let mut perimeter = Vec::with_capacity(outgoing.len());
    while !outgoing.is_empty() {
        let (oe, next) = outgoing.remove(&current)?;
        perimeter.push(oe);
        current = next;
    }
    (current == first).then_some(perimeter)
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

#[test]
#[allow(clippy::unwrap_used)]
fn split_side_requires_exact_cancellation_and_one_perimeter() {
    use remus_topology::{edge::Edge, vertex::Vertex};
    // Two panels on z=0 separated by a slanted cut. For negative
    // controls, give the right panel its own cut at a chosen offset.
    for offset in [None, Some(0.), Some(f64::EPSILON), Some(-f64::EPSILON)] {
        let mut t = Topology::new();
        let mut vertex = |x, y| t.add_vertex(Vertex::new(Point3::new(x, y, 0.), 0.));
        let (a, b, c, d) = (
            vertex(0., 0.),
            vertex(2., 0.),
            vertex(2., 1.),
            vertex(0., 1.),
        );
        let (p, q) = (vertex(1., 0.), vertex(1.5, 1.));
        let (r, s) = offset.map_or((p, q), |dx| (vertex(1. + dx, 0.), vertex(1.5 + dx, 1.)));
        let mut line = |v, w| OrientedEdge::new(t.add_edge(Edge::new(v, w, EdgeCurve::Line)), true);
        let cut = line(p, q);
        let left = [line(a, p), cut, line(q, d), line(d, a)];
        let back = if offset.is_some() {
            line(s, r)
        } else {
            OrientedEdge::new(cut.edge(), false)
        };
        let right = [line(r, b), line(b, c), line(c, s), back];
        let extra = [line(a, b), line(b, c), line(c, d), line(d, a)];
        let bounds = Aabb3::from_points([Point3::new(0., 0., -1.), Point3::new(2., 1., 0.)]);
        let covers = |panels: &[&[OrientedEdge]]| {
            panel_perimeter(&t, panels, bounds, [2, 0, 1], 0.)
                .is_some_and(|edges| rectangle(&t, &edges, bounds, [2, 0, 1], 0.))
        };
        // Even coincident cuts must be opposite uses of the same edge.
        assert_eq!(covers(&[&left, &right]), offset.is_none());
        assert!(!covers(&[&left]));
        assert!(!covers(&[&left, &right, &extra]));
        assert!(!covers(&[&left, &right, &left]));
    }
}
