//! Rounded outward growth of a solid of revolution.
//!
//! Tier: native (`grow_solid` only; no binding reaches it).
//!
//! A point is nearest to a body of revolution in its own meridian
//! half-plane, so the points within `d` of the body are one turn of the
//! points within `d` of its meridian section, cut at the axis. This module
//! reads that section off the solid, grows it exactly
//! ([`super::outline::grow`]) and sweeps it back ([`super::bands`]). Concave
//! edges, tangent rounds, bores the growth closes, cones that run to a point
//! and faces the growth uses up are all decided in the plane.
//!
//! The reading is geometric and complete: every face lies on a plane across
//! the axis or on a coaxial cylinder, cone, sphere or torus, and every edge
//! either runs round the axis, or lies inside one carrier (a seam, however it
//! runs). Each carrier's part of the boundary is then bounded by whole
//! circles about the axis, the side each circle lies on is read from the
//! direction the face runs it in, and the solid's measured volume must be the
//! section's by the closed form.

use std::f64::consts::{FRAC_PI_2, TAU};

use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};

use super::bands::{Axis, full_turn};
use super::outline::{
    Chain, MIN_PIECE, Piece, Refusal, WELD, grow, merge_runs, right, turned_volume,
};
use super::reach::{drift, edge_reach, step};
use super::unsupported;
use crate::OperationsError;

/// How far a stored carrier may lie from the edges on it, or two readings of
/// one carrier from each other.
const READ: f64 = 1e-8;
/// Directions whose cross product is below this may be parallel. A lean must
/// also stay within [`READ`] over the face or the edge that leans.
const PARALLEL: f64 = 1e-10;
/// Relative volume agreement required of the source and of the result.
const VOLUME_REL: f64 = 1e-9;

/// A solid of revolution: its axis and its meridian section.
#[derive(Debug, Clone)]
pub(super) struct Revolved {
    axis: Axis,
    section: Chain,
}

/// A face carrier in the meridian half-plane.
#[derive(Debug, Clone, Copy)]
enum Carrier {
    Plane {
        z: f64,
    },
    Cylinder {
        r: f64,
    },
    /// `slope` is `dr/dz`; the face lies on one side of the apex.
    Cone {
        apex: f64,
        slope: f64,
    },
    /// A sphere (`major` zero) or a torus.
    Round {
        major: f64,
        z: f64,
        r: f64,
    },
}

impl Carrier {
    /// Whether two faces that reach over `heights` lie on one carrier.
    fn same(&self, other: &Self, heights: [f64; 2]) -> bool {
        let near = |a: f64, b: f64| (a - b).abs() <= READ;
        match (self, other) {
            (Self::Plane { z: a }, Self::Plane { z: b })
            | (Self::Cylinder { r: a }, Self::Cylinder { r: b }) => near(*a, *b),
            (Self::Cone { apex: a, slope: s }, Self::Cone { apex: b, slope: t }) => {
                (s - t).abs() <= PARALLEL * (1.0 + s * s)
                    && heights.into_iter().all(|z| near((z - a) * s, (z - b) * t))
            }
            (
                Self::Round { major, z, r },
                Self::Round {
                    major: m,
                    z: y,
                    r: q,
                },
            ) => near(*major, *m) && near(*z, *y) && near(*r, *q),
            _ => false,
        }
    }

    /// Distance of a meridian point from the carrier.
    fn gap(&self, p: Point2) -> f64 {
        match *self {
            Self::Plane { z } => (p.y() - z).abs(),
            Self::Cylinder { r } => (p.x() - r).abs(),
            Self::Cone { apex, slope } => {
                (p.x() - ((p.y() - apex) * slope).abs()).abs() / slope.hypot(1.0)
            }
            Self::Round { major, z, r } => ((p.x() - major).hypot(p.y() - z) - r).abs(),
        }
    }
}

/// The candidate axes, as a point beside the body, a direction and one square
/// to it.
///
/// The direction is that of the carrier that reaches farthest, so that a lean
/// too small to matter on a short pin is not carried over a wide plate. The
/// point is on the first round face's axis, or, on a body of planes and
/// spheres, the centre of a circular edge.
fn axes(topo: &Topology, faces: &[FaceData], edges: &[EdgeId]) -> Vec<(Point3, Vec3, Vec3)> {
    let mut widest: Option<(f64, Vec3)> = None;
    let mut first: Option<(Point3, Vec3)> = None;
    for face in faces {
        let (reach, along, on) = match &face.surface {
            FaceSurface::Plane { normal, .. } => (face.width(topo), *normal, None),
            FaceSurface::Cylinder(c) => {
                let [low, high] = face.heights(topo, c.origin(), c.axis());
                let on = step(c.origin(), c.axis(), f64::midpoint(low, high));
                (high - low, c.axis(), Some((on, c.x_axis())))
            }
            FaceSurface::Cone(c) => {
                let [low, high] = face.heights(topo, c.apex(), c.axis());
                let on = step(c.apex(), c.axis(), f64::midpoint(low, high));
                (high - low, c.axis(), Some((on, c.x_axis())))
            }
            FaceSurface::Torus(t) => (
                t.major_radius() + t.minor_radius(),
                t.z_axis(),
                Some((t.center(), t.x_axis())),
            ),
            FaceSurface::Sphere(_) | FaceSurface::Nurbs(_) => continue,
        };
        first = first.or(on);
        if widest.is_none_or(|(most, _)| reach > most) {
            widest = Some((reach, along));
        }
    }
    if let (Some((_, along)), Some((on, reference))) = (widest, first) {
        return vec![(on, along, reference)];
    }
    let mut out: Vec<(Point3, Vec3, Vec3)> = Vec::new();
    for &id in edges {
        if let Ok(edge) = topo.edge(id)
            && let EdgeCurve::Circle(c) = edge.curve()
        {
            let along = widest.map_or_else(|| c.normal(), |(_, along)| along);
            if along.cross(c.normal()).length() <= PARALLEL
                && !out.iter().any(|(p, n, _)| {
                    n.cross(along).length() <= 0.0 && (*p - c.center()).cross(*n).length() <= READ
                })
            {
                out.push((c.center(), along, c.u_axis()));
            }
        }
        if out.len() >= 8 {
            break;
        }
    }
    out
}

struct FaceData {
    surface: FaceSurface,
    reversed: bool,
    /// Every boundary use: the edge and whether the face, seen from outside,
    /// runs it forward.
    uses: Vec<(EdgeId, bool)>,
}

impl FaceData {
    /// How far the vertices and the circles of the face reach along `along`
    /// from `on`, lowest and highest.
    fn heights(&self, topo: &Topology, on: Point3, along: Vec3) -> [f64; 2] {
        let mut span = [f64::INFINITY, f64::NEG_INFINITY];
        let mut take = |p: Point3| {
            let z = (p - on).dot(along);
            span = [span[0].min(z), span[1].max(z)];
        };
        for edge in self.uses.iter().filter_map(|&(id, _)| topo.edge(id).ok()) {
            for vertex in [edge.start(), edge.end()] {
                if let Ok(vertex) = topo.vertex(vertex) {
                    take(vertex.point());
                }
            }
            if let EdgeCurve::Circle(c) = edge.curve() {
                take(c.center());
            }
        }
        span
    }

    /// How far the vertices and the circles of the face lie from the axis.
    fn radius(&self, topo: &Topology, axis: &Axis) -> f64 {
        let from = |p: Point3| {
            let v = p - axis.origin;
            (v - axis.e3 * v.dot(axis.e3)).length()
        };
        self.uses
            .iter()
            .filter_map(|&(id, _)| {
                let edge = topo.edge(id).ok()?;
                let [a, b] = [edge.start(), edge.end()].map(|v| topo.vertex(v));
                let ends = from(a.ok()?.point()).max(from(b.ok()?.point()));
                Some(match edge.curve() {
                    EdgeCurve::Circle(c) => ends.max(from(c.center()) + c.radius()),
                    EdgeCurve::Line
                    | EdgeCurve::Ellipse(_)
                    | EdgeCurve::Hyperbola(_)
                    | EdgeCurve::Parabola(_)
                    | EdgeCurve::NurbsCurve(_) => ends,
                })
            })
            .fold(0.0, f64::max)
    }

    /// The largest radius or edge of the face.
    fn width(&self, topo: &Topology) -> f64 {
        self.uses
            .iter()
            .filter_map(|&(id, _)| {
                let edge = topo.edge(id).ok()?;
                if let EdgeCurve::Circle(c) = edge.curve() {
                    return Some(c.radius());
                }
                let [a, b] = [edge.start(), edge.end()].map(|v| topo.vertex(v));
                Some((a.ok()?.point() - b.ok()?.point()).length())
            })
            .fold(0.0, f64::max)
    }
}

fn read_faces(topo: &Topology, solid: SolidId) -> Option<Vec<FaceData>> {
    solid_faces(topo, solid)
        .ok()?
        .into_iter()
        .map(|id| {
            let face = topo.face(id).ok()?;
            let mut uses = Vec::new();
            for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                for oriented in topo.wire(wire).ok()?.edges() {
                    uses.push((oriented.edge(), oriented.is_forward() != face.is_reversed()));
                }
            }
            Some(FaceData {
                surface: face.surface().clone(),
                reversed: face.is_reversed(),
                uses,
            })
        })
        .collect()
}

/// Read `solid` as a solid of revolution, or `None` when it is anything else.
pub(super) fn recognize(topo: &Topology, solid: SolidId) -> Option<Revolved> {
    if !topo.solid(solid).ok()?.inner_shells().is_empty() {
        return None;
    }
    let faces = read_faces(topo, solid)?;
    if faces.len() > 256
        || faces
            .iter()
            .any(|f| matches!(f.surface, FaceSurface::Nurbs(_)))
    {
        return None;
    }
    let mut edges: Vec<EdgeId> = Vec::new();
    for (id, _) in faces.iter().flat_map(|f| &f.uses) {
        if !edges.contains(id) {
            edges.push(*id);
        }
    }
    let revolved = axes(topo, &faces, &edges)
        .into_iter()
        .find_map(|(on, along, reference)| {
            let axis = frame(topo, &edges, on, along, reference)?;
            let section = section(topo, &axis, &faces, &edges)?;
            Some(Revolved { axis, section })
        })?;
    let expected = turned_volume(&revolved.section.pieces);
    let volume = crate::measure::mass_properties(topo, solid).ok()?.mass;
    (expected > 0.0 && (volume - expected).abs() <= VOLUME_REL * expected).then_some(revolved)
}

/// The turning frame about an axis, its origin beside the body.
fn frame(
    topo: &Topology,
    edges: &[EdgeId],
    on: Point3,
    along: Vec3,
    reference: Vec3,
) -> Option<Axis> {
    let e3 = along.normalize().ok()?;
    let e1 = (reference - e3 * reference.dot(e3)).normalize().ok()?;
    let near = topo
        .vertex(topo.edge(*edges.first()?).ok()?.start())
        .ok()?
        .point();
    Some(Axis {
        origin: on + e3 * (near - on).dot(e3),
        e1,
        e2: e3.cross(e1),
        e3,
    })
}

/// The carrier of a face that lies on it within [`READ`] over its whole
/// extent. `farthest` is the body's radius.
fn carrier(topo: &Topology, axis: &Axis, face: &FaceData, farthest: f64) -> Option<Carrier> {
    let parallel = |v: Vec3| axis.e3.cross(v).length() <= PARALLEL;
    // Height of a point of the axis.
    let height = |p: Point3| {
        let v = p - axis.origin;
        let z = v.dot(axis.e3);
        ((v - axis.e3 * z).length() <= READ).then_some(z)
    };
    // The carrier's own axis, held to the body's where the face is.
    let coaxial = |on: Point3, along: Vec3| {
        parallel(along)
            && face
                .heights(topo, axis.origin, axis.e3)
                .into_iter()
                .all(|z| drift(axis.origin, axis.e3, on, along, z) <= READ)
    };
    match &face.surface {
        FaceSurface::Plane { normal, d } => {
            if !parallel(*normal) || (normal.length() - 1.0).abs() > 1e-12 {
                return None;
            }
            // On the axis, near the body: a leaning normal read at the world
            // origin says little about the level there.
            let from_origin = axis.origin - Point3::new(0.0, 0.0, 0.0);
            let z = (d - normal.dot(from_origin)) * normal.dot(axis.e3).signum();
            let lean = *normal - axis.e3 * normal.dot(axis.e3);
            for &(edge, _) in &face.uses {
                let reach = edge_reach(topo, edge, axis.point(0.0, 0.0, z), lean)
                    .unwrap_or_else(|| lean.length() * farthest);
                if reach > READ {
                    return None;
                }
            }
            Some(Carrier::Plane { z })
        }
        FaceSurface::Cylinder(c) => {
            coaxial(c.origin(), c.axis()).then(|| Carrier::Cylinder { r: c.radius() })
        }
        FaceSurface::Cone(c) => {
            if !coaxial(c.apex(), c.axis()) {
                return None;
            }
            // `half_angle` is measured from the plane across the axis.
            let slope = 1.0 / c.half_angle().tan();
            (slope.is_finite() && slope > 1e-6).then_some(())?;
            // Tipped, a cone also climbs on one side by the lean over its
            // radius: nothing on a steep one, all of the lean on a shallow
            // one, however little the axis drifts over its height.
            let tipped = axis.e3.cross(c.axis()).length() * face.radius(topo, axis);
            if tipped * slope / slope.hypot(1.0) > READ {
                return None;
            }
            Some(Carrier::Cone {
                apex: (c.apex() - axis.origin).dot(axis.e3),
                slope,
            })
        }
        FaceSurface::Sphere(s) => Some(Carrier::Round {
            major: 0.0,
            z: height(s.center())?,
            r: s.radius(),
        }),
        FaceSurface::Torus(t) => {
            let lean = axis.e3.cross(t.z_axis()).length();
            if lean > PARALLEL || lean * (t.major_radius() + t.minor_radius()) > READ {
                return None;
            }
            Some(Carrier::Round {
                major: t.major_radius(),
                z: height(t.center())?,
                r: t.minor_radius(),
            })
        }
        FaceSurface::Nurbs(_) => None,
    }
}

/// `(radius, height)` of an edge that runs round the axis, and the signed
/// angle it runs through forward; `None` when it does not.
fn latitude(topo: &Topology, axis: &Axis, id: EdgeId) -> Option<(Point2, f64)> {
    let edge = topo.edge(id).ok()?;
    let EdgeCurve::Circle(circle) = edge.curve() else {
        return None;
    };
    let v = circle.center() - axis.origin;
    let z = v.dot(axis.e3);
    if axis.e3.cross(circle.normal()).length() > PARALLEL
        || edge_reach(topo, id, circle.center(), axis.e3)? > READ
        || (v - axis.e3 * z).length() > READ
    {
        return None;
    }
    let (t0, t1) = edge.strict_domain().ok()?;
    Some((
        Point2::new(circle.radius(), z),
        (t1 - t0) * circle.normal().dot(axis.e3).signum(),
    ))
}

fn section(topo: &Topology, axis: &Axis, faces: &[FaceData], edges: &[EdgeId]) -> Option<Chain> {
    let farthest = faces
        .iter()
        .map(|f| f.radius(topo, axis))
        .fold(0.0, f64::max);
    let carriers: Vec<Carrier> = faces
        .iter()
        .map(|f| carrier(topo, axis, f, farthest))
        .collect::<Option<_>>()?;
    // Join faces across edges that run inside one carrier.
    let mut group: Vec<usize> = (0..faces.len()).collect();
    let mut rounds: Vec<(EdgeId, usize, f64)> = Vec::new();
    let mut nodes: Vec<Point2> = Vec::new();
    for &id in edges {
        let users: Vec<(usize, bool)> = faces
            .iter()
            .enumerate()
            .flat_map(|(i, f)| {
                f.uses
                    .iter()
                    .filter(|(edge, _)| *edge == id)
                    .map(move |&(_, forward)| (i, forward))
            })
            .collect();
        let [(a, first), (b, second)] = users[..] else {
            return None;
        };
        if first == second {
            return None;
        }
        match latitude(topo, axis, id) {
            Some((at, turn)) if a != b => {
                let node = nodes
                    .iter()
                    .position(|p| (*p - at).length() <= READ)
                    .unwrap_or_else(|| {
                        nodes.push(at);
                        nodes.len() - 1
                    });
                rounds.push((id, node, turn));
            }
            _ => {
                let [low, high] = faces[a].heights(topo, axis.origin, axis.e3);
                let [least, most] = faces[b].heights(topo, axis.origin, axis.e3);
                if !carriers[a].same(&carriers[b], [low.min(least), high.max(most)]) {
                    return None;
                }
                let (from, to) = (group[a], group[b]);
                for g in &mut group {
                    if *g == from {
                        *g = to;
                    }
                }
            }
        }
    }

    let mut pieces: Vec<(Piece, Option<usize>, Option<usize>)> = Vec::new();
    for g in 0..faces.len() {
        let members: Vec<usize> = (0..faces.len()).filter(|&i| group[i] == g).collect();
        let Some(&lead) = members.first() else {
            continue;
        };
        // Whole circles bound the group: run anticlockwise about the axis
        // where the section leaves the circle, clockwise where it arrives.
        let mut turns: Vec<(usize, f64)> = Vec::new();
        for &i in &members {
            for &(edge, forward) in &faces[i].uses {
                if let Some(&(_, node, turn)) = rounds.iter().find(|(id, _, _)| *id == edge) {
                    let turn = if forward { turn } else { -turn };
                    match turns.iter_mut().find(|(n, _)| *n == node) {
                        Some((_, sum)) => *sum += turn,
                        None => turns.push((node, turn)),
                    }
                }
            }
        }
        let (mut from, mut to) = (None, None);
        for (node, turn) in turns {
            if (turn.abs() - TAU).abs() > 1e-9 || carriers[lead].gap(nodes[node]) > READ {
                return None;
            }
            let end = if turn > 0.0 { &mut from } else { &mut to };
            if end.replace(node).is_some() {
                return None;
            }
        }
        let outward = |i: usize| radially_outward(axis, &faces[i]);
        if members.iter().any(|&i| outward(i) != outward(lead)) {
            return None;
        }
        let piece = piece(
            &carriers[lead],
            outward(lead),
            from.map(|n| nodes[n]),
            to.map(|n| nodes[n]),
        )?;
        pieces.push((piece, from, to));
    }
    chain(pieces)
}

/// Whether the face's outward side is its carrier's natural one: `+e3` for a
/// plane, away from the axis or the tube for a round carrier.
fn radially_outward(axis: &Axis, face: &FaceData) -> bool {
    let natural = match &face.surface {
        FaceSurface::Plane { normal, .. } => normal.dot(axis.e3) > 0.0,
        FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_)
        | FaceSurface::Nurbs(_) => true,
    };
    natural != face.reversed
}

/// The stretch of a carrier a face group covers.
fn piece(
    carrier: &Carrier,
    outward: bool,
    from: Option<Point2>,
    to: Option<Point2>,
) -> Option<Piece> {
    match *carrier {
        Carrier::Plane { .. } | Carrier::Cylinder { .. } | Carrier::Cone { .. } => {
            let level = from.or(to)?;
            let tip = match *carrier {
                Carrier::Plane { .. } => Some(Point2::new(0.0, level.y())),
                Carrier::Cone { apex, .. } => Some(Point2::new(0.0, apex)),
                Carrier::Cylinder { .. } | Carrier::Round { .. } => None,
            };
            let (a, b) = (from.or(tip)?, to.or(tip)?);
            if let Carrier::Cone { apex, .. } = *carrier
                && (a.y() - apex) * (b.y() - apex) < 0.0
            {
                return None;
            }
            if (b - a).length() < MIN_PIECE {
                return None;
            }
            let piece = Piece::Line { a, b };
            let side = right(piece.tangent(0.0));
            let side = if matches!(carrier, Carrier::Plane { .. }) {
                side.y()
            } else {
                side.x()
            };
            ((side > 0.0) == outward).then_some(piece)
        }
        Carrier::Round { major, z, r } => {
            let center = Point2::new(major, z);
            let sense = if outward { 1.0 } else { -1.0 };
            let angle = |p: Point2| (p.y() - z).atan2(p.x() - major);
            let sphere = major == 0.0;
            if !sphere && major < MIN_PIECE {
                return None;
            }
            let (from, to) = match (from, to) {
                (None, None) if !sphere => {
                    // A whole ring.
                    return (major - r > MIN_PIECE)
                        .then(|| Piece::arc(center, r, 0.0, sense * TAU));
                }
                (from, to) if sphere => (
                    from.map_or(-sense * FRAC_PI_2, angle),
                    to.map_or(sense * FRAC_PI_2, angle),
                ),
                (Some(from), Some(to)) => (angle(from), angle(to)),
                _ => return None,
            };
            let mut sweep = to - from;
            if !sphere {
                sweep = (sweep * sense).rem_euclid(TAU) * sense;
            }
            if sweep * sense * r < MIN_PIECE {
                return None;
            }
            let piece = Piece::arc(center, r, from, sweep);
            // The section stays on its side of the axis.
            let clear = sphere || major > r || {
                let reach = |x: f64| {
                    let t = ((x - from) * sense).rem_euclid(TAU);
                    t < sweep.abs()
                };
                let back = (major / r).acos();
                !reach(std::f64::consts::PI)
                    && !reach(std::f64::consts::PI - back)
                    && !reach(back - std::f64::consts::PI)
            };
            clear.then_some(piece)
        }
    }
}

/// Order the pieces into the one chain that bounds the section.
fn chain(pieces: Vec<(Piece, Option<usize>, Option<usize>)>) -> Option<Chain> {
    if let [(ring, None, None)] = pieces[..]
        && ring.is_circle()
    {
        return Some(Chain {
            pieces: vec![ring.with_ends(ring.start(), ring.start())],
            closed: true,
        });
    }
    let closed = pieces.iter().all(|(_, from, _)| from.is_some());
    let mut current = if closed {
        0
    } else {
        pieces.iter().position(|(_, from, _)| from.is_none())?
    };
    let first = current;
    let mut order = vec![first];
    while let Some(node) = pieces[current].2 {
        let mut starts = (0..pieces.len()).filter(|&i| pieces[i].1 == Some(node));
        current = starts.next()?;
        if starts.next().is_some() {
            return None;
        }
        if current == first {
            break;
        }
        if order.contains(&current) {
            return None;
        }
        order.push(current);
    }
    if order.len() != pieces.len() {
        return None;
    }
    // A sphere's ends sit where the shared circles are.
    let n = order.len();
    let pieces: Vec<Piece> = (0..n)
        .map(|k| {
            let piece = pieces[order[k]].0;
            let next = pieces[order[(k + 1) % n]].0;
            let start = piece.start();
            let start = if k == 0 && !closed {
                Point2::new(0.0, start.y())
            } else {
                start
            };
            let end = if k + 1 < n || closed {
                next.start()
            } else {
                Point2::new(0.0, piece.end().y())
            };
            piece.with_ends(start, end)
        })
        .collect();
    let mut chain = Chain { pieces, closed };
    merge_runs(&mut chain);
    Some(chain)
}

/// The meridian section of the growth.
fn grown_section(body: &Revolved, d: f64) -> Result<Chain, Refusal> {
    let mut grown = grow(std::slice::from_ref(&body.section), d, true)?;
    if grown.len() != 1 {
        return Err("the growth closes round a cavity");
    }
    let mut chain = grown.remove(0).chain;
    merge_runs(&mut chain);
    // A sphere from pole to pole has no rim; give it its equator.
    if let [
        Piece::Arc {
            center,
            radius,
            from,
            sweep,
            a,
            b,
        },
    ] = chain.pieces[..]
        && !chain.closed
        && center.x().abs() <= WELD
    {
        let equator = Piece::arc(center, radius, from, 0.5 * sweep);
        let rest = Piece::arc(center, radius, from + 0.5 * sweep, 0.5 * sweep);
        let middle = equator.end();
        chain.pieces = vec![equator.with_ends(a, middle), rest.with_ends(middle, b)];
    }
    Ok(chain)
}

/// Build the points within `d` of a recognized body.
pub(super) fn build(
    topo: &mut Topology,
    body: &Revolved,
    d: f64,
) -> Result<SolidId, OperationsError> {
    let chain = grown_section(body, d).map_err(unsupported)?;
    let (faces, ..) = full_turn(topo, &body.axis, &chain.pieces, chain.closed)?;
    let shell = topo.add_shell(Shell::new(faces)?);
    let result = topo.add_solid(Solid::new(shell, vec![]));
    super::hold_volume(topo, result, turned_volume(&chain.pieces))?;
    Ok(result)
}
