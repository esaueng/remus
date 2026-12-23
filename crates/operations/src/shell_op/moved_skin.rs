//! Shells whose cavity is the solid itself with every face moved in.
//!
//! The established construction places the inner skin from the offset tangent
//! planes at each vertex and stores its edges as chords unless a cell names
//! them exactly, so it refuses a torus band, a cone's apex, two openings that
//! share an edge and an opening between walls that turn inwards. Here the
//! cavity is built as a solid of its own and taken out of the source:
//!
//! 1. A convex round no larger than the thickness closes to nothing as it
//!    moves, and a convex round that runs into an opening is passed by the
//!    moved wall. Both are deleted from a copy ([`crate::delete_faces`]), so
//!    the faces round them meet.
//! 2. Every face left moves in by the thickness along its outward normal, an
//!    opening by nothing. The topology stays: each carrier moves in closed
//!    form, each vertex to the point its moved carriers share, each line and
//!    circle to the one on both its moved carriers.
//! 3. With no opening the cavity is the result's inner shell. Where every
//!    opening's cavity face lies inside it, clear of its boundary, the two
//!    skins are joined by the rims left between their loops. Otherwise the
//!    cavity is cut from the source, exactly or not at all.
//!
//! Nothing here is taken on trust. Every moved edge is checked on its
//! carriers, and a side that turns round has shrunk away and refuses. The
//! cavity must be a valid solid, and no two faces of its skin may meet but at
//! the edges and vertices they share, which is proven on their carriers
//! ([`apart`]) and not sampled. No point of its mesh may be nearer than the
//! thickness to a face that has a wall, nor one of the walls' meshes to its
//! skin, nor a straight edge of either to one of the other. The result must be
//! strictly valid, and its volume the source's less the cavity's.

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{PI, TAU};

use remus_geometry::extrema::segment_segment_distance;
use remus_math::compact_sort::CompactSort;
use remus_math::curves::Circle3D;
use remus_math::surfaces::{ConicalSurface, CylindricalSurface, SphericalSurface, ToroidalSurface};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{edge_to_face_map, solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::transaction::run_transacted;
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire, WireId};

use super::{VOLUME_DEFLECTION, cavity_crossing, unsupported};
use crate::OperationsError;
use crate::boolean::{BooleanOp, boolean, boolean_with_evolution};
use crate::copy::copy_solid_between_with_entity_map;
use crate::evolution::EvolutionMap;
use crate::measure::solid_volume;

mod apart;

/// Sine of the angle below which two carriers count as tangent at a point.
const TANGENT: f64 = 1e-6;
/// Sine of the angle up to which they are neither tangent nor clearly not.
const UNCLEAR: f64 = 1e-3;
/// Relative disagreement allowed between the result's volume and the source's
/// less the cavity's.
const VOLUME_AGREEMENT: f64 = 1e-7;
/// The most point-to-face distances the thickness check may ask for.
const MAX_DISTANCES: usize = 400_000;

/// The shell of `solid`, open at `open`, with its face history. It is built in
/// an arena of its own and only an accepted body is copied back, so a refusal
/// leaves `topo` as it was, handle slots included.
pub(super) fn shell(
    topo: &mut Topology,
    solid: SolidId,
    thickness: f64,
    open: &[FaceId],
) -> Result<(SolidId, EvolutionMap), OperationsError> {
    let mut work = Topology::new();
    let copied = copy_solid_between_with_entity_map(topo, &mut work, solid)?;
    let mut source_of = BTreeMap::new();
    for face in solid_faces(topo, solid)? {
        let to = copied.face_map.get(&face.index());
        source_of.insert(to.map_or(usize::MAX, |to| to.index()), face.index());
    }
    let open: Option<Vec<FaceId>> = open
        .iter()
        .map(|face| copied.face_map.get(&face.index()).copied())
        .collect();
    let open = open.ok_or_else(|| unsupported("an opening that is no face of the solid"))?;
    let (body, evolution) = shell_in_place(&mut work, copied.solid, thickness, &open)?;

    run_transacted(topo, |topo| {
        let copied = copy_solid_between_with_entity_map(&work, topo, body)?;
        let lost = || unsupported("a face with no history");
        let source = |face: usize| source_of.get(&face).copied().ok_or_else(lost);
        let result = |face: usize| {
            let to = copied.face_map.get(&face);
            to.map(|to| to.index()).ok_or_else(lost)
        };
        let mut carried = EvolutionMap {
            origin: evolution.origin,
            ..EvolutionMap::new()
        };
        for (&from, to) in &evolution.modified {
            for &to in to {
                carried.add_modified(source(from)?, result(to)?);
            }
        }
        for (&from, to) in &evolution.generated {
            for &to in to {
                carried.add_generated(source(from)?, result(to)?);
            }
        }
        for (&to, candidates) in &evolution.unresolved {
            let candidates = candidates.iter().map(|&from| source(from));
            carried.add_unresolved(result(to)?, candidates.collect::<Result<_, _>>()?);
        }
        for &from in &evolution.deleted {
            carried.add_deleted(source(from)?);
        }
        Ok((copied.solid, carried))
    })
}

fn shell_in_place(
    topo: &mut Topology,
    solid: SolidId,
    thickness: f64,
    open: &[FaceId],
) -> Result<(SolidId, EvolutionMap), OperationsError> {
    let lin = Tolerance::new().linear;
    let faces = solid_faces(topo, solid)?;
    let opened: BTreeSet<FaceId> = open.iter().copied().collect();
    if !thickness.is_finite()
        || thickness <= lin
        || !topo.solid(solid)?.inner_shells().is_empty()
        || opened.iter().any(|f| !faces.contains(f))
    {
        return Err(unsupported("not a solid this construction shells"));
    }
    for &face in &faces {
        let data = topo.face(face)?;
        if matches!(data.surface(), FaceSurface::Nurbs(_))
            || (opened.contains(&face) && !data.surface().is_planar())
        {
            return Err(unsupported("a freeform face or a curved opening"));
        }
    }

    check_source(topo, solid)?;

    // The source with the rounds the cavity does not have taken off, and the
    // source faces each of its faces stands for.
    let dropped = passed_rounds(topo, solid, thickness, &opened)?;
    let (sharp, sources) = if dropped.is_empty() {
        (solid, faces.iter().map(|&f| (f, vec![f])).collect())
    } else {
        let selection: Vec<_> = dropped.faces.iter().copied().collect();
        let deleted = crate::delete_faces::delete_faces(topo, solid, &selection)?;
        let mut sources: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
        for &face in &faces {
            for &to in deleted
                .evolution
                .modified
                .get(&face.index())
                .into_iter()
                .flatten()
            {
                let to = topo
                    .face_id_from_index(to)
                    .ok_or_else(|| unsupported("a face with no history"))?;
                sources.entry(to).or_default().push(face);
            }
        }
        (deleted.solid, sources)
    };
    let mut distance = BTreeMap::new();
    for face in solid_faces(topo, sharp)? {
        let from = sources
            .get(&face)
            .ok_or_else(|| unsupported("a face with no history"))?;
        let opens = from.iter().filter(|f| opened.contains(f)).count();
        if opens != 0 && opens != from.len() {
            return Err(unsupported("an opening merged with a wall"));
        }
        distance.insert(face, if opens == 0 { thickness } else { 0.0 });
    }

    let (cavity, moved) = move_in(topo, sharp, &distance)?;
    // The wall runs straight on past a round at an opening, so what is left
    // of the round is thinner.
    let walls: Vec<_> = faces
        .iter()
        .copied()
        .filter(|f| !opened.contains(f) && !dropped.at_opening.contains(f))
        .collect();
    let skin: Vec<_> = moved
        .iter()
        .filter(|(_, was)| distance[*was] > 0.0)
        .map(|(&face, _)| face)
        .collect();
    check_cavity(topo, solid, cavity, (&walls, &opened), &skin, thickness)?;

    let whole = solid_volume(topo, solid, VOLUME_DEFLECTION)?;
    let hollow = if dropped.at_opening.is_empty() {
        solid_volume(topo, cavity, VOLUME_DEFLECTION)?
    } else {
        // The cavity passes out of the source through the round it widens.
        let inside = boolean(topo, BooleanOp::Intersect, solid, cavity)?;
        solid_volume(topo, inside, VOLUME_DEFLECTION)?
    };
    let alone = dropped.at_opening.is_empty() && openings_stand_alone(topo, solid, &opened)?;
    let (body, evolution) = if alone {
        joined(topo, solid, &moved, &opened, &sources)?
    } else {
        cut(topo, solid, cavity, &moved, &sources, &opened)?
    };

    let report = crate::validate::validate_solid(topo, body)?;
    if !report.is_valid() {
        return Err(unsupported("the shelled body failed strict validation"));
    }
    let volume = solid_volume(topo, body, VOLUME_DEFLECTION)?;
    if hollow <= 0.0 || (volume - (whole - hollow)).abs() > VOLUME_AGREEMENT * whole {
        return Err(unsupported(format!(
            "the shelled body encloses {volume}, not {whole} less the cavity's {hollow}"
        )));
    }
    Ok((body, evolution))
}

/// Refuses a source whose edges do not end on their vertices or leave the
/// faces they bound: moving its carriers would repair it into another body.
fn check_source(topo: &Topology, solid: SolidId) -> Result<(), OperationsError> {
    let lin = Tolerance::new().linear;
    let beside = edge_to_face_map(topo, solid)?;
    for id in solid_edges(topo, solid)? {
        let edge = topo.edge(id)?;
        let a = topo.vertex(edge.start())?.point();
        let b = topo.vertex(edge.end())?.point();
        let (t0, t1) = crate::authoritative_edge_domain(edge, "shell source edge")?;
        let at = |t: f64| edge.curve().evaluate_with_endpoints(t, a, b);
        if (at(t0) - a).length() > lin || (at(t1) - b).length() > lin {
            return Err(unsupported("a source edge that misses its vertices"));
        }
        for &face in beside.get(&id.index()).into_iter().flatten() {
            let data = topo.face(face)?;
            let side = Side::new(data.surface().clone(), data.is_reversed());
            for k in 0..=8 {
                let p = at((t1 - t0).mul_add(f64::from(k) / 8.0, t0));
                // An apex, or a pole on an axis, has no normal to read.
                if side.read(p).is_ok_and(|(past, _)| past.abs() > lin) {
                    return Err(unsupported("a source edge that leaves its face"));
                }
            }
        }
    }
    Ok(())
}

/// Rounds the cavity does not have.
struct Passed {
    faces: BTreeSet<FaceId>,
    /// Those of them that run into an opening.
    at_opening: BTreeSet<FaceId>,
}

impl Passed {
    fn is_empty(&self) -> bool {
        self.faces.is_empty()
    }
}

/// The convex curved faces that close to nothing within `thickness`, and those
/// that touch an opening with their normal along its own.
fn passed_rounds(
    topo: &Topology,
    solid: SolidId,
    thickness: f64,
    opened: &BTreeSet<FaceId>,
) -> Result<Passed, OperationsError> {
    let lin = Tolerance::new().linear;
    let mut passed = Passed {
        faces: BTreeSet::new(),
        at_opening: BTreeSet::new(),
    };
    let convex = |id: FaceId| -> Result<Option<f64>, OperationsError> {
        let face = topo.face(id)?;
        let radius = match face.surface() {
            FaceSurface::Cylinder(c) => c.radius(),
            FaceSurface::Sphere(s) => s.radius(),
            FaceSurface::Torus(t) => t.minor_radius(),
            FaceSurface::Plane { .. } | FaceSurface::Cone(_) | FaceSurface::Nurbs(_) => {
                return Ok(None);
            }
        };
        Ok((!face.is_reversed()).then_some(radius))
    };
    for face in solid_faces(topo, solid)? {
        if convex(face)?.is_some_and(|radius| radius <= thickness + lin) {
            passed.faces.insert(face);
        }
    }
    let around = faces_at_vertices(topo, solid)?;
    for (vertex, faces) in around {
        let at = topo.vertex(vertex)?.point();
        for &open in faces.iter().filter(|f| opened.contains(f)) {
            let up = outward(topo, open, at)?;
            for &face in &faces {
                if convex(face)?.is_some() && outward(topo, face, at)?.cross(up).length() < TANGENT
                {
                    passed.faces.insert(face);
                    passed.at_opening.insert(face);
                }
            }
        }
    }
    Ok(passed)
}

fn faces_at_vertices(
    topo: &Topology,
    solid: SolidId,
) -> Result<BTreeMap<VertexId, Vec<FaceId>>, OperationsError> {
    let mut around: BTreeMap<VertexId, Vec<FaceId>> = BTreeMap::new();
    for face in solid_faces(topo, solid)? {
        let data = topo.face(face)?;
        for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
            for use_ in topo.wire(wire)?.edges() {
                let edge = topo.edge(use_.edge())?;
                for vertex in [edge.start(), edge.end()] {
                    let faces = around.entry(vertex).or_default();
                    if !faces.contains(&face) {
                        faces.push(face);
                    }
                }
            }
        }
    }
    Ok(around)
}

fn outward(topo: &Topology, face: FaceId, at: Point3) -> Result<Vec3, OperationsError> {
    let face = topo.face(face)?;
    Ok(Side::new(face.surface().clone(), face.is_reversed())
        .read(at)?
        .1)
}

/// A carrier and the side of it the material is not on.
struct Side {
    surface: FaceSurface,
    reversed: bool,
}

impl Side {
    const fn new(surface: FaceSurface, reversed: bool) -> Self {
        Self { surface, reversed }
    }

    /// The side moved in by `distance` along its outward normal.
    fn moved(&self, distance: f64) -> Result<Self, OperationsError> {
        let lin = Tolerance::new().linear;
        // Along the carrier's own normal.
        let by = if self.reversed { distance } else { -distance };
        let radius = |r: f64| {
            if r + by > lin {
                Ok(r + by)
            } else {
                Err(unsupported("a curved face closes to nothing"))
            }
        };
        let surface = match &self.surface {
            FaceSurface::Plane { normal, d } => FaceSurface::Plane {
                normal: *normal,
                d: d + by,
            },
            FaceSurface::Cylinder(c) => FaceSurface::Cylinder(CylindricalSurface::with_ref_dir(
                c.origin(),
                c.axis(),
                radius(c.radius())?,
                c.x_axis(),
            )?),
            // Every point moves `by` along a normal at `half_angle` to the
            // plane across the axis, away from it for an outward one.
            FaceSurface::Cone(c) => FaceSurface::Cone(ConicalSurface::with_ref_dir(
                c.apex() - c.axis() * (by / c.half_angle().cos()),
                c.axis(),
                c.half_angle(),
                c.x_axis(),
            )?),
            FaceSurface::Sphere(s) => FaceSurface::Sphere(SphericalSurface::with_frame(
                s.center(),
                radius(s.radius())?,
                s.z_axis(),
                s.x_axis(),
            )?),
            FaceSurface::Torus(t) => FaceSurface::Torus(ToroidalSurface::with_axis_and_ref_dir(
                t.center(),
                t.major_radius(),
                radius(t.minor_radius())?,
                t.z_axis(),
                t.x_axis(),
            )?),
            FaceSurface::Nurbs(_) => return Err(unsupported("a freeform face")),
        };
        Ok(Self::new(surface, self.reversed))
    }

    /// How far `p` lies past the side, and the side's outward normal there.
    fn read(&self, p: Point3) -> Result<(f64, Vec3), OperationsError> {
        let away = |v: Vec3| v.normalize().map_err(|_| unsupported("a point on an axis"));
        let (past, normal) = match &self.surface {
            FaceSurface::Plane { normal, d } => {
                (normal.dot(p - Point3::new(0.0, 0.0, 0.0)) - d, *normal)
            }
            FaceSurface::Cylinder(c) => {
                let v = p - c.origin();
                let radial = v - c.axis() * v.dot(c.axis());
                (radial.length() - c.radius(), away(radial)?)
            }
            FaceSurface::Cone(c) => {
                let v = p - c.apex();
                let radial = away(v - c.axis() * v.dot(c.axis()))?;
                let (sin, cos) = c.half_angle().sin_cos();
                let normal = radial * sin - c.axis() * cos;
                (v.dot(normal), normal)
            }
            FaceSurface::Sphere(s) => {
                let v = p - s.center();
                (v.length() - s.radius(), away(v)?)
            }
            FaceSurface::Torus(t) => {
                let v = p - t.center();
                let radial = away(v - t.z_axis() * v.dot(t.z_axis()))?;
                let v = v - radial * t.major_radius();
                (v.length() - t.minor_radius(), away(v)?)
            }
            FaceSurface::Nurbs(_) => return Err(unsupported("a freeform face")),
        };
        Ok(if self.reversed {
            (-past, -normal)
        } else {
            (past, normal)
        })
    }
}

/// The point nearest `from` on every one of `sides`: Newton's method, each
/// step the shortest onto all the tangent planes. Sides tangent to each other
/// count once, and the point must still lie on them all.
fn meet(sides: &[&Side], from: Point3, slack: f64) -> Result<Point3, OperationsError> {
    let mut at = from;
    for _ in 0..40 {
        // The step's part along each new direction of an orthonormal frame.
        let mut frame: Vec<Vec3> = Vec::with_capacity(3);
        let mut step = Vec3::new(0.0, 0.0, 0.0);
        for side in sides {
            let (past, normal) = side.read(at)?;
            let fresh = frame
                .iter()
                .fold(normal, |rest, &axis| rest - axis * rest.dot(axis));
            let sine = fresh.length();
            if sine < TANGENT || frame.len() == 3 {
                continue;
            }
            if sine < UNCLEAR {
                return Err(unsupported("faces that meet too nearly tangent"));
            }
            let axis = fresh * (1.0 / sine);
            step = step + axis * ((-past - step.dot(normal)) / sine);
            frame.push(axis);
        }
        at = at + step;
        if step.length() <= 1e-3 * slack {
            break;
        }
    }
    for side in sides {
        if side.read(at)?.0.abs() > slack {
            return Err(unsupported("moved faces that share no point"));
        }
    }
    Ok(at)
}

/// A solid with the topology of `solid`, each face moved in by its distance,
/// and the face each one came from.
#[allow(clippy::too_many_lines)]
fn move_in(
    topo: &mut Topology,
    solid: SolidId,
    distance: &BTreeMap<FaceId, f64>,
) -> Result<(SolidId, BTreeMap<FaceId, FaceId>), OperationsError> {
    let lin = Tolerance::new().linear;
    let faces = solid_faces(topo, solid)?;
    let mut sides = BTreeMap::new();
    for &face in &faces {
        let data = topo.face(face)?;
        if let FaceSurface::Plane { normal, .. } = data.surface()
            && (normal.length() - 1.0).abs() > 1e-12
        {
            return Err(unsupported("a plane whose normal is no unit vector"));
        }
        let side = Side::new(data.surface().clone(), data.is_reversed());
        let by = distance.get(&face).copied().unwrap_or(0.0);
        sides.insert(face, side.moved(by)?);
    }

    let mut reach = 1.0_f64;
    for vertex in solid_vertices(topo, solid)? {
        let p = topo.vertex(vertex)?.point();
        reach = reach.max(p.x().abs()).max(p.y().abs()).max(p.z().abs());
    }
    // A tenth of the tolerance, or the rounding of the part's coordinates.
    let slack = (0.01 * lin).max(64.0 * f64::EPSILON * reach);
    if slack > 0.1 * lin {
        return Err(unsupported("a part too far from the origin"));
    }

    let mut vertices: BTreeMap<VertexId, VertexId> = BTreeMap::new();
    for (vertex, around) in faces_at_vertices(topo, solid)? {
        let at = topo.vertex(vertex)?.point();
        let to = if let &[face] = around.as_slice()
            && let FaceSurface::Cone(cone) = topo.face(face)?.surface()
            && (cone.apex() - at).length() <= lin
            && let FaceSurface::Cone(moved) = &sides[&face].surface
        {
            moved.apex()
        } else {
            let sides: Vec<_> = around.iter().map(|f| &sides[f]).collect();
            meet(&sides, at, slack)?
        };
        vertices.insert(vertex, topo.add_vertex(Vertex::new(to, lin)));
    }

    let beside = edge_to_face_map(topo, solid)?;
    let mut edges: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    for id in solid_edges(topo, solid)? {
        let around: Vec<_> = beside
            .get(&id.index())
            .into_iter()
            .flatten()
            .map(|f| &sides[f])
            .collect();
        let edge = topo.edge(id)?.clone();
        let (from, to) = (vertices[&edge.start()], vertices[&edge.end()]);
        let ends = [from, to].map(|v| topo.vertex(v).map(Vertex::point));
        let [a, b] = ends;
        let moved = moved_edge(topo, &edge, (from, a?), (to, b?), &around, slack)?;
        edges.insert(id, topo.add_edge(moved));
    }

    let mut moved_from = BTreeMap::new();
    let mut shell = Vec::with_capacity(faces.len());
    for face in faces {
        let data = topo.face(face)?.clone();
        let mut carry = |wire: WireId| -> Result<WireId, OperationsError> {
            let source = topo.wire(wire)?;
            let closed = source.is_closed();
            let uses = source
                .edges()
                .iter()
                .map(|u| OrientedEdge::new(edges[&u.edge()], u.is_forward()))
                .collect();
            Ok(topo.add_wire(Wire::new(uses, closed)?))
        };
        let outer = carry(data.outer_wire())?;
        let inner = data
            .inner_wires()
            .iter()
            .map(|&w| carry(w))
            .collect::<Result<Vec<_>, _>>()?;
        let surface = sides[&face].surface.clone();
        let id = topo.add_face(if data.is_reversed() {
            Face::new_reversed(outer, inner, surface)
        } else {
            Face::new(outer, inner, surface)
        });
        moved_from.insert(id, face);
        shell.push(id);
    }
    let shell = topo.add_shell(Shell::new(shell)?);
    Ok((topo.add_solid(Solid::new(shell, vec![])), moved_from))
}

/// `edge` moved onto both of its moved carriers, between its moved vertices.
fn moved_edge(
    topo: &Topology,
    edge: &Edge,
    (from, a): (VertexId, Point3),
    (to, b): (VertexId, Point3),
    around: &[&Side],
    slack: f64,
) -> Result<Edge, OperationsError> {
    let lin = Tolerance::new().linear;
    let gone = || unsupported("a side of the cavity shrinks away");
    let on_carriers = |p: Point3| -> Result<(), OperationsError> {
        for side in around {
            if side.read(p)?.0.abs() > 4.0 * slack {
                return Err(unsupported("a moved edge leaves its faces"));
            }
        }
        Ok(())
    };
    match edge.curve() {
        EdgeCurve::Line => {
            let was = topo.vertex(edge.end())?.point() - topo.vertex(edge.start())?.point();
            let along = was.normalize().map_err(|_| gone())?;
            if (b - a).dot(along) <= lin {
                return Err(gone());
            }
            for k in 1..8 {
                on_carriers(a + (b - a) * (f64::from(k) / 8.0))?;
            }
            Ok(Edge::new(from, to, EdgeCurve::Line))
        }
        EdgeCurve::Circle(circle) => {
            let (t0, t1) = crate::authoritative_edge_domain(edge, "shell cavity edge")?;
            let mid = circle.evaluate(f64::midpoint(t0, t1));
            let at = meet(around, mid, slack)? - circle.center();
            let axis = circle.normal();
            let rise = axis * at.dot(axis);
            let radial = at - rise;
            if radial.dot(mid - circle.center()) <= 0.0 || radial.length() <= lin {
                return Err(gone());
            }
            let moved = Circle3D::with_axes(
                circle.center() + rise,
                axis,
                radial.length(),
                circle.u_axis(),
                circle.v_axis(),
            )?;
            // Each end slides from the angle it had by less than half a turn.
            let slid = |t: f64, p: Point3| {
                let by = (moved.project(p) - t + PI).rem_euclid(TAU) - PI;
                t + by
            };
            let (s0, s1) = if edge.is_closed() {
                let start = slid(t0, a);
                (start, start + (t1 - t0))
            } else {
                (slid(t0, a), slid(t1, b))
            };
            let span = (s1 - s0) * (t1 - t0).signum();
            if span * moved.radius() <= lin || span > TAU + 1e-9 {
                return Err(gone());
            }
            for (t, p) in [(s0, a), (s1, b)] {
                if (moved.evaluate(t) - p).length() > 4.0 * slack {
                    return Err(unsupported("a moved arc misses its ends"));
                }
            }
            for k in 0..=16 {
                on_carriers(moved.evaluate((s1 - s0).mul_add(f64::from(k) / 16.0, s0)))?;
            }
            let mut out = Edge::new(from, to, EdgeCurve::Circle(moved));
            out.set_trim(Some((s0, s1)));
            Ok(out)
        }
        EdgeCurve::Ellipse(_)
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => Err(unsupported("an edge that is no line or circle")),
    }
}

/// Refuses a cavity that is no valid solid, crosses itself, or comes nearer
/// than the thickness to one of `walls`, the source faces that keep one:
/// read from the points of the cavity's mesh to the walls and from the points
/// of the walls' meshes to the cavity's `skin`, its faces outside the
/// openings.
fn check_cavity(
    topo: &Topology,
    solid: SolidId,
    cavity: SolidId,
    (walls, opened): (&[FaceId], &BTreeSet<FaceId>),
    skin: &[FaceId],
    thickness: f64,
) -> Result<(), OperationsError> {
    if !crate::validate::validate_solid(topo, cavity)?.is_valid() {
        return Err(unsupported("the cavity is no valid solid"));
    }
    apart::refuse_touching_skin(topo, cavity, thickness)?;
    // A mesh vertex lies on its face, whatever the deflection.
    let deflection = 0.25 * thickness;
    let inside = crate::tessellate::tessellate_solid(topo, cavity, deflection)?.positions;
    let (mesh, made_by) =
        crate::tessellate::tessellate_solid_for_boolean_with_faces(topo, solid, deflection, 0.0)?;
    let faces = solid_faces(topo, solid)?;
    let mut used = BTreeSet::new();
    for (corners, &face) in mesh.indices.chunks_exact(3).zip(&made_by) {
        if faces.get(face as usize).is_some_and(|f| walls.contains(f)) {
            used.extend(corners.iter().map(|&at| at as usize));
        }
    }
    let outside: Vec<Point3> = used.into_iter().map(|at| mesh.positions[at]).collect();
    // Two straight edges can pass nearest between their ends, where no mesh
    // has a point. Two in the plane of an opening cannot, unless the cavity's
    // mouth runs on under a wall that ends there.
    let within = straight_edges(topo, cavity, skin, |f| !skin.contains(&f))?;
    let without = straight_edges(topo, solid, walls, |f| opened.contains(&f))?;
    let asked = [
        (inside.len(), walls.len()),
        (outside.len(), skin.len()),
        (within.len(), without.len()),
    ];
    if asked
        .iter()
        .map(|(a, b)| a.saturating_mul(*b))
        .sum::<usize>()
        > MAX_DISTANCES
    {
        return Err(unsupported("too large a cavity to check its walls"));
    }
    let least = thickness - Tolerance::new().linear;
    for &(a, b, mouth) in &within {
        for &(c, d, rim) in &without {
            if !(mouth && rim) && segment_segment_distance(a, b, c, d).0 < least {
                return Err(unsupported("a wall thinner than the thickness"));
            }
        }
    }
    for (points, of, faces) in [(&inside, solid, walls), (&outside, cavity, skin)] {
        let body = remus_check::classify::BodyShells::of_solid(of);
        for &face in faces {
            let data = topo.face(face)?;
            let side = Side::new(data.surface().clone(), data.is_reversed());
            for &p in points {
                if !clear_of(topo, p, (&body, face), &side, thickness)? {
                    return Err(unsupported("a wall thinner than the thickness"));
                }
            }
        }
    }
    Ok(())
}

/// The ends of every straight edge of `faces`, faces of `solid`, each once,
/// and whether it bounds one that `opens` as well.
fn straight_edges(
    topo: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    opens: impl Fn(FaceId) -> bool,
) -> Result<Vec<(Point3, Point3, bool)>, OperationsError> {
    let beside = edge_to_face_map(topo, solid)?;
    let mut ends = Vec::new();
    for id in solid_edges(topo, solid)? {
        let edge = topo.edge(id)?;
        let around = beside
            .get(&id.index())
            .map_or(&[][..], |faces| faces.as_slice());
        if matches!(edge.curve(), EdgeCurve::Line) && around.iter().any(|f| faces.contains(f)) {
            ends.push((
                topo.vertex(edge.start())?.point(),
                topo.vertex(edge.end())?.point(),
                around.iter().any(|&f| opens(f)),
            ));
        }
    }
    Ok(ends)
}

/// Whether `p` is certainly no nearer to `face`, on the carrier `side`, than
/// the thickness less the linear tolerance.
fn clear_of(
    topo: &Topology,
    p: Point3,
    (body, face): (&remus_check::classify::BodyShells, FaceId),
    side: &Side,
    thickness: f64,
) -> Result<bool, OperationsError> {
    let lin = Tolerance::new().linear;
    let least = thickness - lin;
    // No face is nearer than its carrier.
    if side.read(p).is_ok_and(|(past, _)| past.abs() >= least) {
        return Ok(true);
    }
    // The distance can refuse, or misread, a point whose foot lies in line
    // with a side of the face's trim. Points beside it answer for it, as two
    // distances differ by no more than the step between them, and two of
    // them must agree.
    let step = 0.25 * lin;
    let (mut clear, mut near) = (0, 0);
    let mut refusal = None;
    for off in [
        Vec3::new(0.48, 0.6, 0.64),
        Vec3::new(-0.64, 0.48, -0.6),
        Vec3::new(0.6, -0.64, -0.48),
        Vec3::new(-0.36, -0.48, 0.8),
    ] {
        match remus_check::distance::point_to_face_of(
            topo,
            body,
            p + off * step,
            face,
            remus_check::distance::DistanceOptions::default(),
        ) {
            // No reading: no foot on the carrier lies on the face, so an edge
            // is nearer, and the face beyond it reads that.
            Ok(reading) if reading.is_none_or(|(d, _)| d >= least + step) => clear += 1,
            Ok(_) => near += 1,
            Err(error) => refusal = Some(error),
        }
        if clear == 2 || near == 2 {
            return Ok(clear == 2);
        }
    }
    refusal.map_or(Ok(false), |error| Err(error.into()))
}

/// Whether every opening's cavity face lies inside it, clear of its boundary:
/// every edge of an opening has a wall behind it that moves into the opening,
/// as one across a convex edge does, and no vertex lies on two openings.
fn openings_stand_alone(
    topo: &Topology,
    solid: SolidId,
    opened: &BTreeSet<FaceId>,
) -> Result<bool, OperationsError> {
    let around = faces_at_vertices(topo, solid)?;
    if around
        .values()
        .any(|faces| faces.iter().filter(|f| opened.contains(f)).count() > 1)
    {
        return Ok(false);
    }
    let beside = edge_to_face_map(topo, solid)?;
    for &open in opened {
        let face = topo.face(open)?;
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for use_ in topo.wire(wire)?.edges() {
                let edge = topo.edge(use_.edge())?;
                let (a, b) = (topo.vertex(edge.start())?, topo.vertex(edge.end())?);
                let (t0, t1) = crate::authoritative_edge_domain(edge, "shell opening edge")?;
                let mid = f64::midpoint(t0, t1);
                let at = edge
                    .curve()
                    .evaluate_with_endpoints(mid, a.point(), b.point());
                let along = edge
                    .curve()
                    .tangent_with_endpoints(mid, a.point(), b.point());
                let along = if (use_.is_forward() != face.is_reversed()) == (t1 > t0) {
                    along
                } else {
                    -along
                };
                let into = outward(topo, open, at)?.cross(along);
                for &wall in beside.get(&use_.edge().index()).into_iter().flatten() {
                    if wall != open && outward(topo, wall, at)?.dot(into) >= 0.0 {
                        return Ok(false);
                    }
                }
            }
        }
    }
    Ok(true)
}

/// `wire` run the other way round.
fn turned(topo: &mut Topology, wire: WireId) -> Result<WireId, OperationsError> {
    let source = topo.wire(wire)?;
    let closed = source.is_closed();
    let uses = source
        .edges()
        .iter()
        .rev()
        .map(|u| OrientedEdge::new(u.edge(), !u.is_forward()))
        .collect();
    Ok(topo.add_wire(Wire::new(uses, closed)?))
}

/// The source's faces and the cavity's, turned inside out, put together
/// without a boolean. An opening leaves the rim between its own loops and the
/// cavity's: one ring inside its outline and one round each of its holes.
/// With no opening the cavity is the body's inner shell.
fn joined(
    topo: &mut Topology,
    solid: SolidId,
    moved: &BTreeMap<FaceId, FaceId>,
    opened: &BTreeSet<FaceId>,
    sources: &BTreeMap<FaceId, Vec<FaceId>>,
) -> Result<(SolidId, EvolutionMap), OperationsError> {
    let (_, kept) = crate::copy::copy_solid_with_face_map(topo, solid)?;
    let mut evolution = EvolutionMap::exact();
    let candidates: Vec<usize> = opened.iter().map(|f| f.index()).collect();
    let mut outer = Vec::new();
    let mut rims = BTreeMap::new();
    for face in solid_faces(topo, solid)? {
        let to = kept
            .get(&face.index())
            .and_then(|&to| topo.face_id_from_index(to))
            .ok_or_else(|| unsupported("a face with no history"))?;
        if opened.contains(&face) {
            evolution.add_deleted(face.index());
            rims.insert(face, to);
        } else {
            evolution.add_modified(face.index(), to.index());
            outer.push(to);
        }
    }
    let mut skin = Vec::new();
    for (&face, was) in moved {
        let from = &sources[was];
        let Some(rim) = from.first().and_then(|f| rims.get(f)) else {
            // A face's wires read the other way round once it is reversed.
            let data = topo.face_mut(face)?;
            data.set_reversed(!data.is_reversed());
            for source in from {
                evolution.add_generated(source.index(), face.index());
            }
            skin.push(face);
            continue;
        };
        let rim = topo.face(*rim)?.clone();
        let data = topo.face(face)?.clone();
        if rim.inner_wires().len() != data.inner_wires().len() {
            return Err(unsupported("an opening whose holes changed"));
        }
        let mut rings = vec![(rim.outer_wire(), turned(topo, data.outer_wire())?)];
        for (&ring, &hole) in data.inner_wires().iter().zip(rim.inner_wires()) {
            rings.push((turned(topo, ring)?, hole));
        }
        for (outline, hole) in rings {
            let surface = rim.surface().clone();
            let id = topo.add_face(if rim.is_reversed() {
                Face::new_reversed(outline, vec![hole], surface)
            } else {
                Face::new(outline, vec![hole], surface)
            });
            evolution.add_unresolved(id.index(), candidates.clone());
            outer.push(id);
        }
    }
    let inner = if opened.is_empty() {
        vec![topo.add_shell(Shell::new(skin)?)]
    } else {
        outer.append(&mut skin);
        Vec::new()
    };
    let shell = topo.add_shell(Shell::new(outer)?);
    let body = topo.add_solid(Solid::new(shell, inner));
    cavity_crossing::refuse_crossing_cavity_faces(topo, &solid_faces(topo, body)?)?;
    Ok((body, evolution))
}

/// The cavity cut from the source. What is left in an opening's plane is rim.
fn cut(
    topo: &mut Topology,
    solid: SolidId,
    cavity: SolidId,
    moved: &BTreeMap<FaceId, FaceId>,
    sources: &BTreeMap<FaceId, Vec<FaceId>>,
    opened: &BTreeSet<FaceId>,
) -> Result<(SolidId, EvolutionMap), OperationsError> {
    let (body, history) = boolean_with_evolution(topo, BooleanOp::Cut, solid, cavity)?;
    let mut evolution = EvolutionMap {
        origin: history.origin,
        ..EvolutionMap::new()
    };
    let rim: Vec<usize> = opened.iter().map(|f| f.index()).collect();
    let face_at = |index: usize| {
        topo.face_id_from_index(index)
            .ok_or_else(|| unsupported("a face with no history"))
    };
    let mut pairs = Vec::new();
    for (&from, to) in &history.modified {
        for &to in to {
            pairs.push((face_at(from)?, to));
        }
    }
    // A cut of planes alone names a wall and its moved copy for each result
    // face. They lie the thickness apart, so its corners tell which it is.
    for (&to, candidates) in &history.unresolved {
        let mut on = Vec::new();
        for &from in candidates {
            if lies_on(topo, face_at(to)?, face_at(from)?)? {
                on.push(face_at(from)?);
            }
        }
        if let &[from] = on.as_slice() {
            pairs.push((from, to));
        } else {
            let mut named = BTreeSet::new();
            for &from in candidates {
                let from = face_at(from)?;
                match moved.get(&from) {
                    Some(was) => named.extend(sources[was].iter().map(|f| f.index())),
                    None => named.extend([from.index()]),
                }
            }
            evolution.add_unresolved(to, named.into_iter().collect());
        }
    }
    pairs.compact_sort_unstable_by_key(|&(from, to)| (from, to));
    for (from, to) in pairs {
        let walls = moved
            .get(&from)
            .map_or_else(Vec::new, |was| sources[was].clone());
        if opened.contains(&from) || walls.iter().any(|f| opened.contains(f)) {
            evolution.add_unresolved(to, rim.clone());
        } else if walls.is_empty() {
            evolution.add_modified(from.index(), to);
        } else {
            for source in &walls {
                evolution.add_generated(source.index(), to);
            }
        }
    }
    for face in &rim {
        evolution.add_deleted(*face);
    }
    Ok((body, evolution))
}

/// Whether every corner of `face` lies on the carrier of `other`.
fn lies_on(topo: &Topology, face: FaceId, other: FaceId) -> Result<bool, OperationsError> {
    let data = topo.face(other)?;
    let side = Side::new(data.surface().clone(), data.is_reversed());
    for use_ in topo.wire(topo.face(face)?.outer_wire())?.edges() {
        let corner = topo.vertex(topo.edge(use_.edge())?.start())?.point();
        if side.read(corner)?.0.abs() > Tolerance::new().linear {
            return Ok(false);
        }
    }
    Ok(true)
}
