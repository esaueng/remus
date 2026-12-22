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
use super::unsupported;
use crate::OperationsError;

/// How far a stored carrier may lie from the edges on it, or two readings of
/// one carrier from each other.
const READ: f64 = 1e-8;
/// Directions whose cross product is below this may be parallel. A circle's
/// lean must also stay within [`READ`] across its radius.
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
    fn same(&self, other: &Self) -> bool {
        let near = |a: f64, b: f64| (a - b).abs() <= READ;
        match (self, other) {
            (Self::Plane { z: a }, Self::Plane { z: b })
            | (Self::Cylinder { r: a }, Self::Cylinder { r: b }) => near(*a, *b),
            (Self::Cone { apex: a, slope: s }, Self::Cone { apex: b, slope: t }) => {
                near(*a, *b) && (s - t).abs() <= PARALLEL * (1.0 + s * s)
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

/// The candidate axes: that of the first round face, or, on a body of planes
/// and spheres, those of its circular edges.
fn axes(topo: &Topology, faces: &[FaceData], edges: &[EdgeId]) -> Vec<(Point3, Vec3, Vec3)> {
    for face in faces {
        match &face.surface {
            FaceSurface::Cylinder(c) => return vec![(c.origin(), c.axis(), c.x_axis())],
            FaceSurface::Cone(c) => return vec![(c.apex(), c.axis(), c.x_axis())],
            FaceSurface::Torus(t) => return vec![(t.center(), t.z_axis(), t.x_axis())],
            FaceSurface::Plane { .. } | FaceSurface::Sphere(_) | FaceSurface::Nurbs(_) => {}
        }
    }
    let mut out: Vec<(Point3, Vec3, Vec3)> = Vec::new();
    for &id in edges {
        if let Ok(edge) = topo.edge(id)
            && let EdgeCurve::Circle(c) = edge.curve()
            && !out.iter().any(|(p, n, _)| {
                n.cross(c.normal()).length() <= PARALLEL
                    && (*p - c.center()).cross(*n).length() <= READ
            })
        {
            out.push((c.center(), c.normal(), c.u_axis()));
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

fn carrier(axis: &Axis, surface: &FaceSurface) -> Option<Carrier> {
    let parallel = |v: Vec3| axis.e3.cross(v).length() <= PARALLEL;
    // Height of a point of the axis.
    let height = |p: Point3| {
        let v = p - axis.origin;
        let z = v.dot(axis.e3);
        ((v - axis.e3 * z).length() <= READ).then_some(z)
    };
    match surface {
        FaceSurface::Plane { normal, d } => {
            if !parallel(*normal) || (normal.length() - 1.0).abs() > 1e-12 {
                return None;
            }
            let from_origin = axis.origin - Point3::new(0.0, 0.0, 0.0);
            Some(Carrier::Plane {
                z: (d - normal.dot(from_origin)) * normal.dot(axis.e3).signum(),
            })
        }
        FaceSurface::Cylinder(c) => {
            let v = c.origin() - axis.origin;
            let off = v - axis.e3 * v.dot(axis.e3);
            (parallel(c.axis()) && off.length() <= READ)
                .then(|| Carrier::Cylinder { r: c.radius() })
        }
        FaceSurface::Cone(c) => {
            if !parallel(c.axis()) {
                return None;
            }
            // `half_angle` is measured from the plane across the axis.
            let slope = 1.0 / c.half_angle().tan();
            (slope.is_finite() && slope > 1e-6).then_some(())?;
            Some(Carrier::Cone {
                apex: height(c.apex())?,
                slope,
            })
        }
        FaceSurface::Sphere(s) => Some(Carrier::Round {
            major: 0.0,
            z: height(s.center())?,
            r: s.radius(),
        }),
        FaceSurface::Torus(t) => {
            if !parallel(t.z_axis()) {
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
    let lean = axis.e3.cross(circle.normal()).length();
    if lean > PARALLEL || lean * circle.radius() > READ || (v - axis.e3 * z).length() > READ {
        return None;
    }
    let (t0, t1) = edge.strict_domain().ok()?;
    Some((
        Point2::new(circle.radius(), z),
        (t1 - t0) * circle.normal().dot(axis.e3).signum(),
    ))
}

fn section(topo: &Topology, axis: &Axis, faces: &[FaceData], edges: &[EdgeId]) -> Option<Chain> {
    let carriers: Vec<Carrier> = faces
        .iter()
        .map(|f| carrier(axis, &f.surface))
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
                if !carriers[a].same(&carriers[b]) {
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
