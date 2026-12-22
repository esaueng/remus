//! Rounded outward growth of a right prism.
//!
//! Tier: native (`grow_solid` only; no binding reaches it).
//!
//! The prism is an outline `P` of lines and circular arcs, with any number of
//! holes, carried from `z = 0` to `z = h`. A slice of its growth by `d` is `P`
//! grown in its own plane: by `d` between the caps, and by `√(d² − s²)` at a
//! height `s` past either one. So every wall moves out by `d`, every rim edge
//! is rounded by a tube about it (a cylinder for a line, a torus for an arc),
//! a convex corner by a cylinder and two sphere patches, a crease between two
//! straight walls stays sharp and closes onto its corner along a quarter
//! ellipse, and each cap moves out unchanged.
//!
//! That construction holds when the outline grown by the full `d` keeps
//! exactly one piece of every edge and convex corner, between the ends their
//! own joints give it: a point at distance `d` along a normal keeps every
//! nearer point of that normal at its own distance, so nothing meets at a
//! smaller radius either. The outline engine proves it ([`certify`]). The one
//! exception is a circular hole no wider than the growth. It closes between
//! the caps and leaves a pit at each, where the rim's tube runs on to the
//! hole's axis.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::curves::Ellipse3D;
use remus_math::surfaces::{CylindricalSurface, SphericalSurface, ToroidalSurface};
use remus_math::vec::{Point2, Point3, Vec2, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

use super::bands::{Axis, add_face, arc_edge, full_turn, reversed, vertex};
use super::outline::{
    Chain, Joint, MIN_PIECE, Piece, Refusal, Source, WELD, area, grow, joint, merge_runs, right,
    turned_volume,
};
use super::reach::{edge_reach, step};
use super::unsupported;
use crate::OperationsError;

/// How far a stored vertex, carrier or level may lie from its reading.
const READ: f64 = 5e-9;
/// Directions whose cross or dot product is below this may be parallel or
/// square. They are read so only where the lean also stays within [`READ`]
/// over the faces it carries: 5e-11 over a height of 1e5 carries a wall 5e-6
/// off the outline, and keeps the volume.
const PARALLEL: f64 = 1e-10;
/// Relative volume agreement required of the source.
const VOLUME_REL: f64 = 1e-9;

/// A right prism: `outline` in the `(e1, e2)` plane through `axis.origin`,
/// carried `height` along `e3`. The first loop is the outer one.
#[derive(Debug, Clone)]
pub(super) struct Prism {
    axis: Axis,
    height: f64,
    outline: Vec<Chain>,
}

/// The direction the side faces stand along: a round wall's axis, or square to
/// two walls that turn from one another.
fn upright(topo: &Topology, faces: &[FaceId], caps: (FaceId, FaceId), up: Vec3) -> Option<Vec3> {
    let mut first: Option<Vec3> = None;
    let mut found: Option<Vec3> = None;
    for &id in faces.iter().filter(|&&id| id != caps.0 && id != caps.1) {
        match topo.face(id).ok()?.surface() {
            FaceSurface::Plane { normal, .. } => {
                let along = first.get_or_insert(*normal).cross(*normal);
                if found.is_none_or(|f| f.length() < along.length()) {
                    found = Some(along);
                }
            }
            FaceSurface::Cylinder(c) => {
                found = Some(c.axis());
                break;
            }
            FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => return None,
        }
    }
    let along = found.filter(|f| f.length() > 1e-3)?;
    (along * along.dot(up).signum()).normalize().ok()
}

/// Read `solid` as a right prism, or `None` when it is anything else.
pub(super) fn recognize(topo: &Topology, solid: SolidId) -> Option<Prism> {
    if !topo.solid(solid).ok()?.inner_shells().is_empty() {
        return None;
    }
    let faces = solid_faces(topo, solid).ok()?;
    if faces.len() > 512 {
        return None;
    }
    let planes: Vec<(FaceId, Vec3)> = faces
        .iter()
        .filter_map(|&id| Some((id, topo.face(id).ok()?.effective_plane_normal()?)))
        .collect();
    let mut tried: Vec<Vec3> = Vec::new();
    for &(top, normal) in &planes {
        let e3 = normal.normalize().ok()?;
        if tried.iter().any(|t| t.cross(e3).length() <= PARALLEL) {
            continue;
        }
        tried.push(e3);
        // Exactly one other face across the direction, facing away.
        let across: Vec<FaceId> = planes
            .iter()
            .filter(|(id, n)| *id != top && n.cross(e3).length() <= PARALLEL)
            .map(|&(id, _)| id)
            .collect();
        // A wide cap says best which way is up, on a tall prism its sides do.
        if let [bottom] = across[..]
            && let Some(prism) = read(topo, solid, &faces, (top, bottom), e3).or_else(|| {
                let e3 = upright(topo, &faces, (top, bottom), e3)?;
                read(topo, solid, &faces, (top, bottom), e3)
            })
        {
            return Some(prism);
        }
    }
    None
}

/// How far a point stands off a face's stored plane or cylinder.
fn stray(surface: &FaceSurface, p: Point3) -> Option<f64> {
    match surface {
        FaceSurface::Plane { normal, d } => {
            let unit = (normal.length() - 1.0).abs() <= 1e-12;
            unit.then(|| (normal.dot(p - Point3::new(0.0, 0.0, 0.0)) - d).abs())
        }
        FaceSurface::Cylinder(c) => {
            let run = (p - c.origin()).dot(c.axis());
            let out = p - step(c.origin(), c.axis(), run);
            let out = out - c.axis() * out.dot(c.axis());
            Some((out.length() - c.radius()).abs())
        }
        FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_)
        | FaceSurface::Nurbs(_) => None,
    }
}

fn read(
    topo: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    (top, bottom): (FaceId, FaceId),
    e3: Vec3,
) -> Option<Prism> {
    let corner = |face: FaceId| {
        let wire = topo.wire(topo.face(face).ok()?.outer_wire()).ok()?;
        let edge = topo.edge(wire.edges().first()?.edge()).ok()?;
        Some(topo.vertex(edge.start()).ok()?.point())
    };
    let (high, low) = (corner(top)?, corner(bottom)?);
    let height = (high - low).dot(e3);
    if height.is_nan() || height < MIN_PIECE {
        return None;
    }
    // Both caps are level: their edges, and their planes over those edges.
    for (face, corner, side) in [(top, high, 1.0), (bottom, low, -1.0)] {
        let face = topo.face(face).ok()?;
        if stray(face.surface(), corner)? > READ {
            return None;
        }
        let normal = face.effective_plane_normal()?;
        let lean = normal - e3 * normal.dot(e3);
        if lean.length() > PARALLEL || normal.dot(e3) * side < 0.0 {
            return None;
        }
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oriented in topo.wire(wire).ok()?.edges() {
                for along in [e3, lean] {
                    if edge_reach(topo, oriented.edge(), corner, along)? > READ {
                        return None;
                    }
                }
            }
        }
    }
    // Any direction across the axis measures the outline; take one off a
    // side face, so an axis-aligned part keeps round numbers.
    let mut e1 = None;
    for &id in faces.iter().filter(|&&id| id != top && id != bottom) {
        let face = topo.face(id).ok()?;
        match face.surface() {
            FaceSurface::Plane { normal, .. } => {
                let lean = normal.dot(e3).abs();
                if lean > PARALLEL || lean * height > READ {
                    return None;
                }
                e1.get_or_insert(*normal);
            }
            FaceSurface::Cylinder(c) => {
                let lean = c.axis().cross(e3).length();
                if lean > PARALLEL || lean * height > READ {
                    return None;
                }
                e1.get_or_insert_with(|| c.x_axis());
            }
            FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_) => return None,
        }
        let face = topo.face(id).ok()?;
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oriented in topo.wire(wire).ok()?.edges() {
                let edge = topo.edge(oriented.edge()).ok()?;
                for v in [edge.start(), edge.end()] {
                    let p = topo.vertex(v).ok()?.point();
                    let z = (p - high).dot(e3);
                    if (z.abs() > READ && (z + height).abs() > READ)
                        || stray(face.surface(), p)? > READ
                    {
                        return None;
                    }
                }
                // An edge that shares its ends with the wall may still bulge
                // off it, or cut across it.
                let (t0, t1) = edge.strict_domain().ok()?;
                let ends = [edge.start(), edge.end()].map(|v| topo.vertex(v).map(Vertex::point));
                let [Ok(from), Ok(to)] = ends else {
                    return None;
                };
                for part in [0.25, 0.5, 0.75] {
                    let t = (t1 - t0).mul_add(part, t0);
                    let p = edge.curve().evaluate_with_endpoints(t, from, to);
                    if stray(face.surface(), p)? > READ {
                        return None;
                    }
                }
            }
        }
    }
    let e1 = e1?;
    let e1 = (e1 - e3 * e1.dot(e3)).normalize().ok()?;
    let axis = Axis {
        origin: high - e3 * height,
        e1,
        e2: e3.cross(e1),
        e3,
    };
    let cap = topo.face(top).ok()?;
    let mut outline = Vec::new();
    for wire in std::iter::once(cap.outer_wire()).chain(cap.inner_wires().iter().copied()) {
        let mut chain = read_loop(topo, &axis, height, wire, cap.is_reversed())?;
        merge_runs(&mut chain);
        outline.push(chain);
    }
    let section: f64 = outline.iter().map(|c| area(&c.pieces)).sum();
    if area(&outline[0].pieces) <= 0.0
        || outline[1..].iter().any(|c| area(&c.pieces) >= 0.0)
        || section <= 0.0
    {
        return None;
    }
    // All sides stand on the outline and end at the two levels; the volume
    // says they bound exactly the prism on it.
    let volume = crate::measure::mass_properties(topo, solid).ok()?.mass;
    let expected = section * height;
    ((volume - expected).abs() <= VOLUME_REL * expected).then_some(Prism {
        axis,
        height,
        outline,
    })
}

/// A cap's boundary loop in the outline plane, material on its left.
fn read_loop(
    topo: &Topology,
    axis: &Axis,
    height: f64,
    wire: remus_topology::wire::WireId,
    flip: bool,
) -> Option<Chain> {
    let wire = topo.wire(wire).ok()?;
    let mut uses = wire.edges().to_vec();
    if flip {
        uses = reversed(uses);
    }
    let flat = |p: Point3| {
        let v = p - axis.origin;
        ((v.dot(axis.e3) - height).abs() <= READ)
            .then(|| Point2::new(v.dot(axis.e1), v.dot(axis.e2)))
    };
    let mut pieces = Vec::with_capacity(uses.len());
    for (i, oriented) in uses.iter().enumerate() {
        let edge = topo.edge(oriented.edge()).ok()?;
        let next = uses[(i + 1) % uses.len()];
        if oriented.oriented_end(edge) != next.oriented_start(topo.edge(next.edge()).ok()?) {
            return None;
        }
        let a = flat(topo.vertex(oriented.oriented_start(edge)).ok()?.point())?;
        let b = flat(topo.vertex(oriented.oriented_end(edge)).ok()?.point())?;
        pieces.push(match edge.curve() {
            EdgeCurve::Line => Piece::Line { a, b },
            EdgeCurve::Circle(circle) => {
                let turn = circle.normal().dot(axis.e3).signum();
                if circle.normal().cross(axis.e3).length() > PARALLEL {
                    return None;
                }
                let (t0, t1) = edge.strict_domain().ok()?;
                let (t0, t1) = if oriented.is_forward() {
                    (t0, t1)
                } else {
                    (t1, t0)
                };
                let u = circle.u_axis();
                let from = u.dot(axis.e2).atan2(u.dot(axis.e1)) + turn * t0;
                let sweep = turn * (t1 - t0);
                let arc = Piece::arc(flat(circle.center())?, circle.radius(), from, sweep);
                if sweep.abs() > TAU + 1e-12
                    || (arc.start() - a).length() > READ
                    || (arc.end() - b).length() > READ
                {
                    return None;
                }
                arc.with_ends(a, b)
            }
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return None,
        });
    }
    Some(Chain {
        pieces,
        closed: true,
    })
}

/// How one loop of the outline grows.
enum Growth {
    /// Pieces, and the joint each one starts at.
    Walls(Vec<Joint>),
    /// One whole circle.
    Circle { closes: bool },
}

/// A crease's horizontal way out: the vector from the corner to where the
/// two walls, each moved out by `d`, meet.
fn mitre(before: Vec2, after: Vec2, d: f64) -> Vec2 {
    (before + after) * (d / (1.0 + before.dot(after)))
}

/// Prove that every edge and convex corner keeps its own piece of the grown
/// outline and nothing else is left of it.
fn certify(prism: &Prism, d: f64) -> Result<Vec<Growth>, Refusal> {
    let grown = grow(&prism.outline, d, false)?;
    let mut kept: Vec<(Source, Piece)> = grown
        .into_iter()
        .flat_map(|g| g.sources.into_iter().zip(g.chain.pieces))
        .collect();
    let mut take = |source: Source, start: Point2, end: Point2| -> Result<(), Refusal> {
        let at = kept
            .iter()
            .position(|(s, p)| {
                *s == source
                    && (p.start() - start).length() <= 4.0 * WELD
                    && (p.end() - end).length() <= 4.0 * WELD
            })
            .ok_or("the growth uses up an edge of the prism's outline or runs into another")?;
        kept.swap_remove(at);
        Ok(())
    };
    let mut out = Vec::new();
    for (c, chain) in prism.outline.iter().enumerate() {
        if let [
            circle @ Piece::Arc {
                center,
                radius,
                sweep,
                ..
            },
        ] = chain.pieces[..]
            && circle.is_circle()
        {
            let closes = sweep < 0.0 && radius < d;
            if !closes {
                let grown = if sweep > 0.0 { radius + d } else { radius - d };
                let at = center + (circle.start() - center) * (grown / radius);
                take(Source::Piece(c, 0), at, at)?;
            }
            out.push(Growth::Circle { closes });
            continue;
        }
        let n = chain.pieces.len();
        let mut joints = Vec::with_capacity(n);
        for i in 0..n {
            let (before, after) = (&chain.pieces[(i + n - 1) % n], &chain.pieces[i]);
            let turn = joint(before.tangent(1.0), after.tangent(0.0), d)?;
            if matches!(turn, Joint::Reflex(_))
                && !matches!((before, after), (Piece::Line { .. }, Piece::Line { .. }))
            {
                return Err("a crease of the prism runs beside a round wall");
            }
            joints.push(turn);
        }
        for i in 0..n {
            let piece = &chain.pieces[i];
            let next = (i + 1) % n;
            let shifted = |t: f64, joint: Joint, before: Vec2, after: Vec2| {
                let base = if t > 0.5 { piece.end() } else { piece.start() };
                base + match joint {
                    Joint::Reflex(_) => mitre(before, after, d),
                    Joint::Smooth | Joint::Convex(_) => right(piece.tangent(t)) * d,
                }
            };
            let out_of = |k: usize, t: f64| right(chain.pieces[k].tangent(t));
            let before = (i + n - 1) % n;
            let start = shifted(0.0, joints[i], out_of(before, 1.0), out_of(i, 0.0));
            let end = shifted(1.0, joints[next], out_of(i, 1.0), out_of(next, 0.0));
            take(Source::Piece(c, i), start, end)?;
            if matches!(joints[i], Joint::Convex(_)) {
                let corner = piece.start();
                take(
                    Source::Corner(c, i),
                    corner + out_of(before, 1.0) * d,
                    corner + out_of(i, 0.0) * d,
                )?;
            }
        }
        out.push(Growth::Walls(joints));
    }
    if kept.is_empty() {
        Ok(out)
    } else {
        Err("the growth of the prism's outline has an edge it does not account for")
    }
}

/// The meridian of a rim round and bore about a hole's axis, `x` the radius:
/// down through the hole, or a pit at either cap.
fn hole_meridians(radius: f64, height: f64, d: f64, closes: bool) -> Vec<Vec<Piece>> {
    let (high, low) = (Point2::new(radius, height), Point2::new(radius, 0.0));
    if closes {
        // Where the tube about the rim reaches the hole's axis.
        let end = (-radius / d).acos();
        let rise = ((d - radius) * (d + radius)).sqrt();
        let on_axis = |z: f64| Point2::new(0.0, z);
        let top = Piece::arc(high, d, FRAC_PI_2, end - FRAC_PI_2);
        let bottom = Piece::arc(low, d, TAU - end, end - FRAC_PI_2);
        return vec![
            vec![top.with_ends(top.start(), on_axis(height + rise))],
            vec![bottom.with_ends(on_axis(-rise), bottom.end())],
        ];
    }
    let bore = radius - d;
    let (a, b) = (Point2::new(bore, height), Point2::new(bore, 0.0));
    let top = Piece::arc(high, d, FRAC_PI_2, FRAC_PI_2);
    let bottom = Piece::arc(low, d, PI, FRAC_PI_2);
    vec![vec![
        top.with_ends(top.start(), a),
        Piece::Line { a, b },
        bottom.with_ends(b, bottom.end()),
    ]]
}

/// The same for a round boss, upwards.
fn boss_meridian(radius: f64, height: f64, d: f64) -> Vec<Piece> {
    let bottom = Piece::arc(Point2::new(radius, 0.0), d, -FRAC_PI_2, FRAC_PI_2);
    let top = Piece::arc(Point2::new(radius, height), d, 0.0, FRAC_PI_2);
    let (a, b) = (
        Point2::new(radius + d, 0.0),
        Point2::new(radius + d, height),
    );
    vec![
        bottom.with_ends(bottom.start(), a),
        Piece::Line { a, b },
        top.with_ends(b, top.end()),
    ]
}

/// Volume of the grown prism, integrated over its slices.
fn grown_volume(prism: &Prism, growth: &[Growth], d: f64) -> f64 {
    let (mut a, mut length, mut turning, mut pits) = (0.0, 0.0, 0.0, 0.0);
    for (chain, growth) in prism.outline.iter().zip(growth) {
        a += area(&chain.pieces);
        if let (Growth::Circle { closes: true }, [Piece::Arc { radius, .. }]) =
            (growth, &chain.pieces[..])
        {
            // The hole is full to the source caps and past them up to the pit.
            a += PI * radius * radius;
            for pit in hole_meridians(*radius, prism.height, d, true) {
                let [arc] = pit[..] else { continue };
                let up = arc.start().x() > arc.end().x();
                let arc = if up { arc.reversed() } else { arc };
                let lid = Piece::Line {
                    a: arc.end(),
                    b: Point2::new(0.0, arc.end().y()),
                };
                pits += turned_volume(&[arc, lid]).abs();
            }
            continue;
        }
        length += chain.pieces.iter().map(Piece::length).sum::<f64>();
        // A slice grown by `r` has area `A + L r + K r²`.
        for piece in &chain.pieces {
            if let Piece::Arc { sweep, .. } = piece {
                turning += 0.5 * sweep;
            }
        }
        if let Growth::Walls(joints) = growth {
            for joint in joints {
                turning += match joint {
                    Joint::Smooth => 0.0,
                    Joint::Convex(turn) => 0.5 * turn,
                    Joint::Reflex(turn) => -(0.5 * turn).tan(),
                };
            }
        }
    }
    (a + length * d + turning * d * d) * prism.height
        + 2.0 * d * (a + length * PI * d / 4.0 + turning * 2.0 / 3.0 * d * d)
        - pits
}

/// The edges standing at one end of a wall.
#[derive(Clone, Copy)]
struct Station {
    /// On the wall, level with the source's caps.
    low: VertexId,
    high: VertexId,
    /// From `low` to `high`.
    upright: EdgeId,
    /// From the wall in to the moved caps.
    over_low: EdgeId,
    over_high: EdgeId,
}

/// Everything at the corner a piece starts at.
struct Corner {
    /// Its vertices on the moved caps.
    low: VertexId,
    high: VertexId,
    arrive: Station,
    leave: Station,
}

struct Builder<'a> {
    topo: &'a mut Topology,
    axis: Axis,
    height: f64,
    d: f64,
    faces: Vec<FaceId>,
    /// Boundary loops of the moved caps, seen from outside.
    low_loops: Vec<Vec<OrientedEdge>>,
    high_loops: Vec<Vec<OrientedEdge>>,
}

impl Builder<'_> {
    fn lift(&self, p: Point2, z: f64) -> Point3 {
        self.axis.point(p.x(), p.y(), z)
    }

    fn across(&self, v: Vec2) -> Vec3 {
        self.axis.e1 * v.x() + self.axis.e2 * v.y()
    }

    /// The edges where a wall ends `out` from `corner`: straight out from the
    /// caps' corners by `d`, or along a crease.
    fn station(
        &mut self,
        corner: Point2,
        out: Vec2,
        (cap_low, cap_high): (VertexId, VertexId),
    ) -> Result<Station, OperationsError> {
        let (h, d, up) = (self.height, self.d, self.axis.e3);
        let low = vertex(self.topo, self.lift(corner + out, 0.0));
        let high = vertex(self.topo, self.lift(corner + out, h));
        let upright = self.topo.add_edge(Edge::new(low, high, EdgeCurve::Line));
        let reach = out.length();
        let away = self.across(out * (1.0 / reach));
        let mut over = |z: f64, up: Vec3, wall, cap| {
            let center = self.axis.point(corner.x(), corner.y(), z);
            if (reach - d).abs() <= WELD {
                return arc_edge(self.topo, center, d, (away, up), 0.0, FRAC_PI_2, wall, cap);
            }
            let ellipse = Ellipse3D::with_axes(center, away.cross(up), reach, d, away, up)?;
            let mut edge = Edge::new(wall, cap, EdgeCurve::Ellipse(ellipse));
            edge.set_trim(Some((0.0, FRAC_PI_2)));
            Ok(self.topo.add_edge(edge))
        };
        Ok(Station {
            over_low: over(0.0, -up, low, cap_low)?,
            over_high: over(h, up, high, cap_high)?,
            low,
            high,
            upright,
        })
    }

    /// An edge along `piece` at height `z`.
    fn along(
        &mut self,
        piece: &Piece,
        z: f64,
        start: VertexId,
        end: VertexId,
    ) -> Result<EdgeId, OperationsError> {
        match *piece {
            Piece::Line { .. } => Ok(self.topo.add_edge(Edge::new(start, end, EdgeCurve::Line))),
            Piece::Arc {
                center,
                radius,
                from,
                sweep,
                ..
            } => arc_edge(
                self.topo,
                self.axis.point(center.x(), center.y(), z),
                radius,
                (self.axis.e1, self.axis.e2),
                from,
                sweep,
                start,
                end,
            ),
        }
    }

    fn face(
        &mut self,
        outside: &[(EdgeId, bool)],
        surface: FaceSurface,
        outward: bool,
    ) -> Result<(), OperationsError> {
        let uses = outside
            .iter()
            .map(|&(edge, forward)| OrientedEdge::new(edge, forward))
            .collect();
        let face = add_face(self.topo, uses, surface, outward)?;
        self.faces.push(face);
        Ok(())
    }

    /// A full circle of the outline: bands about its own axis.
    fn circle(&mut self, circle: &Piece, closes: bool) -> Result<(), OperationsError> {
        let Piece::Arc {
            center,
            radius,
            sweep,
            ..
        } = *circle
        else {
            return Err(unsupported("a prism's round loop is no circle"));
        };
        let hole = sweep < 0.0;
        let meridians = if hole {
            hole_meridians(radius, self.height, self.d, closes)
        } else {
            vec![boss_meridian(radius, self.height, self.d)]
        };
        let axis = self.axis.moved(center.x(), center.y(), 0.0);
        let cap_high = self.height + 0.5 * self.d;
        for pieces in meridians {
            let (faces, first, last) = full_turn(self.topo, &axis, &pieces, false)?;
            self.faces.extend(faces);
            let first = (first, pieces[0].start());
            let last = (last, pieces[pieces.len() - 1].end());
            // A cap runs each rim against the band it meets there.
            for ((end, at), forward) in [(first, false), (last, true)] {
                let uses = end.uses(forward);
                if uses.is_empty() {
                    continue;
                }
                if at.y() > cap_high {
                    self.high_loops.push(uses);
                } else {
                    self.low_loops.push(uses);
                }
            }
        }
        Ok(())
    }

    /// A loop of walls.
    fn walls(&mut self, pieces: &[Piece], joints: &[Joint]) -> Result<(), OperationsError> {
        let (h, d) = (self.height, self.d);
        let n = pieces.len();
        let mut corners = Vec::with_capacity(n);
        for i in 0..n {
            let at = pieces[i].start();
            let before = right(pieces[(i + n - 1) % n].tangent(1.0));
            let after = right(pieces[i].tangent(0.0));
            let caps = (
                vertex(self.topo, self.lift(at, -d)),
                vertex(self.topo, self.lift(at, h + d)),
            );
            let (arrive, leave) = match joints[i] {
                Joint::Smooth => {
                    let one = self.station(at, after * d, caps)?;
                    (one, one)
                }
                Joint::Reflex(_) => {
                    let one = self.station(at, mitre(before, after, d), caps)?;
                    (one, one)
                }
                Joint::Convex(turn) => {
                    let arrive = self.station(at, before * d, caps)?;
                    let leave = self.station(at, after * d, caps)?;
                    let arc = Piece::arc(at, d, before.y().atan2(before.x()), turn);
                    let low = self.along(&arc, 0.0, arrive.low, leave.low)?;
                    let high = self.along(&arc, h, arrive.high, leave.high)?;
                    self.corner(at, before, turn, (&arrive, &leave), (low, high))?;
                    (arrive, leave)
                }
            };
            corners.push(Corner {
                low: caps.0,
                high: caps.1,
                arrive,
                leave,
            });
        }
        let (mut low_loop, mut high_loop) = (Vec::new(), Vec::new());
        for i in 0..n {
            let (start, end) = (&corners[i], &corners[(i + 1) % n]);
            let (a, b) = (start.leave, end.arrive);
            let piece = &pieces[i];
            let moved = match *piece {
                Piece::Line { .. } => *piece,
                Piece::Arc {
                    center,
                    radius,
                    from,
                    sweep,
                    ..
                } => Piece::arc(center, radius + d * sweep.signum(), from, sweep),
            };
            let foot = self.along(&moved, 0.0, a.low, b.low)?;
            let head = self.along(&moved, h, a.high, b.high)?;
            let cap_low = self.along(piece, -d, start.low, end.low)?;
            let cap_high = self.along(piece, h + d, start.high, end.high)?;
            let (wall, outward, over_low, over_high) = self.carriers(piece)?;
            self.face(
                &[
                    (foot, true),
                    (b.upright, true),
                    (head, false),
                    (a.upright, false),
                ],
                wall,
                outward,
            )?;
            self.face(
                &[
                    (head, true),
                    (b.over_high, true),
                    (cap_high, false),
                    (a.over_high, false),
                ],
                over_high,
                true,
            )?;
            self.face(
                &[
                    (cap_low, true),
                    (b.over_low, false),
                    (foot, false),
                    (a.over_low, true),
                ],
                over_low,
                true,
            )?;
            high_loop.push(OrientedEdge::new(cap_high, true));
            low_loop.push(OrientedEdge::new(cap_low, true));
        }
        self.high_loops.push(high_loop);
        self.low_loops.push(reversed(low_loop));
        Ok(())
    }

    /// The carriers over one outline piece: its wall and whether the wall's
    /// normal is outward, and the rounds over its low and high rims.
    fn carriers(
        &self,
        piece: &Piece,
    ) -> Result<(FaceSurface, bool, FaceSurface, FaceSurface), OperationsError> {
        let (h, d, up) = (self.height, self.d, self.axis.e3);
        match *piece {
            Piece::Line { a, .. } => {
                let along = self.across(piece.tangent(0.0));
                let out = self.across(right(piece.tangent(0.0)));
                let on = self.lift(a, 0.0) + out * d;
                let wall = FaceSurface::Plane {
                    normal: out,
                    d: out.dot(on - Point3::new(0.0, 0.0, 0.0)),
                };
                // Each round's seam runs opposite its middle.
                let round = |z: f64, up: Vec3| {
                    CylindricalSurface::with_ref_dir(self.lift(a, z), along, d, -(out + up))
                        .map(FaceSurface::Cylinder)
                };
                Ok((wall, true, round(0.0, -up)?, round(h, up)?))
            }
            Piece::Arc {
                center,
                radius,
                from,
                sweep,
                ..
            } => {
                let middle = from + 0.5 * sweep;
                let seam = self.across(Vec2::new(-middle.cos(), -middle.sin()));
                let wall = CylindricalSurface::with_ref_dir(
                    self.lift(center, 0.0),
                    up,
                    radius + d * sweep.signum(),
                    seam,
                )?;
                let round = |z: f64| {
                    ToroidalSurface::with_axis_and_ref_dir(
                        self.lift(center, z),
                        radius,
                        d,
                        up,
                        seam,
                    )
                    .map(FaceSurface::Torus)
                };
                Ok((
                    FaceSurface::Cylinder(wall),
                    sweep > 0.0,
                    round(0.0)?,
                    round(h)?,
                ))
            }
        }
    }

    /// The cylinder and the two sphere patches round a convex corner.
    fn corner(
        &mut self,
        at: Point2,
        before: Vec2,
        turn: f64,
        (arrive, leave): (&Station, &Station),
        (low, high): (EdgeId, EdgeId),
    ) -> Result<(), OperationsError> {
        let (h, d, up) = (self.height, self.d, self.axis.e3);
        let (s, c) = (0.5 * turn).sin_cos();
        let middle = self.across(Vec2::new(
            before.x() * c - before.y() * s,
            before.x() * s + before.y() * c,
        ));
        let round = CylindricalSurface::with_ref_dir(self.lift(at, 0.0), up, d, -middle)?;
        self.face(
            &[
                (low, true),
                (leave.upright, true),
                (high, false),
                (arrive.upright, false),
            ],
            FaceSurface::Cylinder(round),
            true,
        )?;
        // A patch reaches from straight up to level, half the turn either side
        // of `middle`. The chart's poles, up and back from the middle, stay an
        // eighth of a turn clear of it however sharp the corner.
        let ball = |z: f64, up: Vec3| {
            SphericalSurface::with_frame(self.lift(at, z), d, up - middle, -(middle + up))
                .map(FaceSurface::Sphere)
        };
        let (under, over) = (ball(0.0, -up)?, ball(h, up)?);
        self.face(
            &[
                (high, true),
                (leave.over_high, true),
                (arrive.over_high, false),
            ],
            over,
            true,
        )?;
        self.face(
            &[
                (leave.over_low, false),
                (low, false),
                (arrive.over_low, true),
            ],
            under,
            true,
        )
    }

    fn cap(
        &mut self,
        loops: Vec<Vec<OrientedEdge>>,
        z: f64,
        normal: Vec3,
    ) -> Result<(), OperationsError> {
        let mut wires = Vec::with_capacity(loops.len());
        for uses in loops {
            wires.push(self.topo.add_wire(Wire::new(uses, true)?));
        }
        let level = self.axis.point(0.0, 0.0, z) - Point3::new(0.0, 0.0, 0.0);
        let surface = FaceSurface::Plane {
            normal,
            d: normal.dot(level),
        };
        let face = Face::new(wires.remove(0), wires, surface);
        self.faces.push(self.topo.add_face(face));
        Ok(())
    }
}

/// Build the points within `d` of a recognized prism.
pub(super) fn build(
    topo: &mut Topology,
    prism: &Prism,
    d: f64,
) -> Result<SolidId, OperationsError> {
    let growth = certify(prism, d).map_err(unsupported)?;
    let mut builder = Builder {
        topo,
        axis: prism.axis,
        height: prism.height,
        d,
        faces: Vec::new(),
        low_loops: Vec::new(),
        high_loops: Vec::new(),
    };
    for (chain, growth) in prism.outline.iter().zip(&growth) {
        match growth {
            Growth::Walls(joints) => builder.walls(&chain.pieces, joints)?,
            Growth::Circle { closes } => builder.circle(&chain.pieces[0], *closes)?,
        }
    }
    let (low, high) = (
        std::mem::take(&mut builder.low_loops),
        std::mem::take(&mut builder.high_loops),
    );
    builder.cap(low, -d, -prism.axis.e3)?;
    builder.cap(high, prism.height + d, prism.axis.e3)?;
    let faces = builder.faces;
    let shell = topo.add_shell(Shell::new(faces)?);
    let result = topo.add_solid(Solid::new(shell, vec![]));
    super::hold_volume(topo, result, grown_volume(prism, &growth, d))?;
    Ok(result)
}
