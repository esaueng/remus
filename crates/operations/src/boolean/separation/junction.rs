//! Where the carriers of a boundary meet, against the edges stored for it.
//!
//! A solid's stored edges and vertices lie off its faces' carriers by what
//! their tolerances allow, and by the rounding of their numbers. Where two
//! carriers cross at a small angle, the corner they make themselves lies much
//! farther from the stored edge than either carrier does: by up to the sum of
//! both distances over the sine of the angle. However small the distance, it
//! says nothing about the corner without that angle, so no certificate that
//! reads the stored edges may pass over it as rounding: it has to charge the
//! corner itself.
//!
//! [`charge`] charges the distances over the least sine the carriers are
//! proven to cross at, along the whole of every edge and between all carriers
//! at every vertex, everywhere the corner may then lie. Where no such sine is
//! proven there is no charge, and no certificate. The one exception is a
//! smooth joint, where the carriers' outward normals agree along the whole
//! edge: neither face bounds any material past the other there, so it has no
//! corner, and wherever the carriers cross, either lies off the other by no
//! more than their distances at the edge and the turn between them. Those are
//! charged in full, so nothing is divided by the small angle either.
//!
//! A distance read from world coordinates carries their rounding, which a
//! small angle multiplies as well. [`read_nearby`] reads a copy moved next to
//! the origin, which keeps the distances and drops that rounding.
//!
//! Corners of planes alone have a closed form of their own, their distances
//! over the volume the normals span: see [`plane_corners`].

use remus_math::det_hash::DetHashMap;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{face_edges, solid_faces, solid_vertices};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;

use super::{
    PlaneUse, ROUNDING, across, distance_to_carrier, edges_deviation, magnitude, plane_junctions,
    plane_offset, plane_residual,
};
use crate::distance::exact_trim::{Frame, edge_pieces, halve, projected};

/// How many times farther than either is off their common edge the corner of
/// two carriers may lie, where their distance from it is read piece by piece.
pub(in crate::boolean) const JUNCTION: f64 = 16.0;

/// The least sine of two carriers' angle, about 7 degrees, for which
/// [`JUNCTION`] holds.
///
/// Let both signed distances be at most `d` at a point of the edge. Following
/// the least step that lowers both in proportion moves by at most `sqrt(2) d`
/// over the lesser singular value of the two unit normals, which is at least
/// `s / sqrt(2)` for a sine of `s`: `2 d / s` in all, within `16 d`. Three
/// carriers whose normals span the volume `v` take `3 d / v` by Cramer's
/// rule.
const LEAST_SINE: f64 = 2.0 / JUNCTION;

/// The most the outward normals of a smooth joint may differ.
const SMOOTH: f64 = 1e-7;

/// Pieces of edges read for one solid.
const MAX_PIECES: usize = 1 << 16;
/// Faces read at one vertex.
const MAX_AT_VERTEX: usize = 16;

/// What a solid's corners may add to its stored boundary.
#[derive(Debug, Clone, Copy)]
pub(in crate::boolean) struct Corners {
    /// How far the carriers' own corners lie from the stored edges and
    /// vertices at most, where the edges' distance from their carriers is
    /// known in closed form.
    pub(in crate::boolean) moved: f64,
    /// Whether some edge's distance from a carrier is not: its corner lies
    /// within [`JUNCTION`] times the distance at each point of it.
    pub(in crate::boolean) loose: bool,
}

/// Outward unit normals of a carrier's level sets through every point within
/// `radius` of `p`: the one at `p`, and how much any other differs from it.
/// `None` near an axis, apex or core circle, where they turn any way.
fn normals(surface: &FaceSurface, p: Point3, radius: f64) -> Option<(Vec3, f64)> {
    // A unit vector towards a point `moved` nearer turns by no more than the
    // move over the least length.
    let toward = |v: Vec3, moved: f64| {
        let length = v.length();
        let least = length - moved;
        (least > 0.0 && length.is_finite()).then(|| (v * (1.0 / length), moved / least))
    };
    let square = |v: Vec3, k: Vec3| k.cross(v.cross(k));
    let (n, turn, handled) = match surface {
        FaceSurface::Plane { normal, .. } => (normal.normalize().ok()?, 0.0, 0.0),
        FaceSurface::Cylinder(c) => {
            let d = p - c.origin();
            let q = square(d, c.axis().normalize().ok()?);
            let size = magnitude(p) + magnitude(c.origin());
            let (n, turn) = toward(q, radius + ROUNDING * size)?;
            (n, turn, 0.0)
        }
        FaceSurface::Cone(c) => {
            let k = c.axis().normalize().ok()?;
            let d = p - c.apex();
            let height = d.dot(k);
            let slip = radius + ROUNDING * (magnitude(p) + magnitude(c.apex()));
            if height.abs() <= slip {
                return None;
            }
            let (out, turn) = toward(square(d, k), slip)?;
            let (sin, cos) = c.half_angle().sin_cos();
            if !(sin > 0.0 && cos > 0.0) {
                return None;
            }
            (out * sin - k * (cos * height.signum()), turn * sin, 0.0)
        }
        FaceSurface::Sphere(s) => {
            let size = magnitude(p) + magnitude(s.center());
            let (n, turn) = toward(p - s.center(), radius + ROUNDING * size)?;
            (n, turn, 0.0)
        }
        FaceSurface::Torus(t) => {
            let k = t.z_axis().normalize().ok()?;
            let slip = radius + ROUNDING * (magnitude(p) + magnitude(t.center()));
            let d = p - t.center();
            let (out, turn) = toward(square(d, k), slip)?;
            // Past a spindle's axis the tube belongs to the far side of the
            // core circle.
            let core = |side: f64| d - out * (side * t.major_radius());
            let off = |v: Vec3| (v.length() - t.minor_radius()).abs();
            let (near, far) = (core(1.0), core(-1.0));
            let v = if off(near) <= off(far) { near } else { far };
            let (n, turn) = toward(v, slip + turn * t.major_radius())?;
            (n, turn, ROUNDING * t.major_radius() / v.length())
        }
        FaceSurface::Nurbs(_) => return None,
    };
    let turn = turn + handled + ROUNDING;
    (n.length().is_finite() && turn.is_finite()).then_some((n, turn))
}

/// How much a carrier's normal, carried along the edge by the motion that
/// slides the edge along itself, may differ from the normal there: zero for
/// a plane or wall along a line of it, and for a surface of revolution round
/// one of its own circles. `None` for anything else.
fn uneven(surface: &FaceSurface, curve: &EdgeCurve, [p, q]: [Point3; 2]) -> Option<f64> {
    let bound = match curve {
        EdgeCurve::Line => {
            let about = |o: Point3, k: Vec3| {
                let k = k.normalize().ok()?;
                let from = |x: Point3| k.cross((x - o).cross(k));
                let moved = (from(q) - from(p)).length();
                let least = from(p).length() - moved;
                (least > 0.0).then(|| 2.0 * moved / least)
            };
            match surface {
                FaceSurface::Plane { .. } => 0.0,
                FaceSurface::Cylinder(c) => about(c.origin(), c.axis())?,
                FaceSurface::Cone(c) => {
                    // A generator keeps its direction from the axis while its
                    // distance changes.
                    let k = c.axis().normalize().ok()?;
                    let (a, b) = (p - c.apex(), q - c.apex());
                    let level = a.dot(k) * b.dot(k);
                    if level.is_nan() || level <= 0.0 {
                        return None;
                    }
                    let (a, b) = (k.cross(a.cross(k)), k.cross(b.cross(k)));
                    let least = a.length().min(b.length());
                    let (a, b) = (a.normalize().ok()?, b.normalize().ok()?);
                    if !(least > 0.0 && a.dot(b) > 0.5) {
                        return None;
                    }
                    2.0 * (a - b).length()
                }
                FaceSurface::Sphere(_) | FaceSurface::Torus(_) | FaceSurface::Nurbs(_) => {
                    return None;
                }
            }
        }
        EdgeCurve::Circle(circle) => {
            let (c, a, r) = (circle.center(), circle.normal(), circle.radius());
            // A surface about its own axis: how far that axis lies from the
            // circle's over the circle, against the least distance `from` it
            // the normal is read at.
            let coaxial = |o: Point3, k: Vec3| across(c - o, k) + 2.0 * r * across(a, k);
            match surface {
                FaceSurface::Plane { normal, .. } => 2.0 * across(*normal, a) / normal.length(),
                FaceSurface::Cylinder(s) => {
                    let off = coaxial(s.origin(), s.axis());
                    4.0 * off / (r - off).max(0.0)
                }
                FaceSurface::Cone(s) => {
                    let off = coaxial(s.apex(), s.axis());
                    if (c - s.apex()).dot(s.axis()).abs() <= 2.0 * off {
                        return None;
                    }
                    4.0 * off / (r - off).max(0.0) + 2.0 * across(a, s.axis())
                }
                FaceSurface::Sphere(s) => {
                    let d = c - s.center();
                    4.0 * across(d, a) / (d.length().hypot(r) - across(d, a)).max(0.0)
                }
                FaceSurface::Torus(t) => {
                    let k = t.z_axis().normalize().ok()?;
                    let (major, minor) = (t.major_radius(), t.minor_radius());
                    let d = c - t.center();
                    let level = d.dot(k);
                    let radial = d - k * level;
                    // Round the axis: the core point goes round with it.
                    let off = coaxial(t.center(), k);
                    let parallel = 4.0 * (off + 2.0 * major * off / (r - off).max(0.0))
                        / (minor - off).max(0.0);
                    // Round the tube: every point's core point is the
                    // circle's centre, but for how far the circle lies out
                    // of the meridian plane.
                    let meridian = radial.normalize().map_or(f64::INFINITY, |out| {
                        let tilt = 2.0 * r * across(a, k.cross(out));
                        let off = (radial.length() - major).hypot(level)
                            + tilt * (1.0 + major / (major - minor).max(0.0));
                        4.0 * off / (r - off).max(0.0)
                    });
                    parallel.min(meridian)
                }
                FaceSurface::Nurbs(_) => return None,
            }
        }
        EdgeCurve::Ellipse(_)
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => return None,
    };
    (bound < LEAST_SINE).then_some(bound)
}

/// How far an edge lies from a carrier at most, where a closed form bounds
/// it.
pub(in crate::boolean) fn edge_deviation(
    topo: &Topology,
    edge: EdgeId,
    surface: &FaceSurface,
) -> Option<f64> {
    match surface {
        FaceSurface::Plane { .. } | FaceSurface::Cylinder(_) | FaceSurface::Cone(_) => {
            edges_deviation(topo, &[edge], surface, &mut Vec::new())
        }
        FaceSurface::Sphere(_) | FaceSurface::Torus(_) => {
            circle_deviation(surface, topo.edge(edge).ok()?.curve())
        }
        FaceSurface::Nurbs(_) => None,
    }
}

/// How far a circle lies from a sphere or torus at most, when it is one of
/// the torus's parallels or meridians; `None` for any other edge.
fn circle_deviation(surface: &FaceSurface, curve: &EdgeCurve) -> Option<f64> {
    let EdgeCurve::Circle(circle) = curve else {
        return None;
    };
    let (c, n, r) = (circle.center(), circle.normal(), circle.radius());
    let bound = match surface {
        FaceSurface::Sphere(sphere) => {
            let d = c - sphere.center();
            let square = d.length_squared() + r * r;
            let swing = 2.0 * r * across(d, n);
            let off = |s: f64| (s.max(0.0).sqrt() - sphere.radius()).abs();
            off(square - swing).max(off(square + swing))
        }
        FaceSurface::Torus(torus) => {
            let k = torus.z_axis().normalize().ok()?;
            let n = n.normalize().ok()?;
            let d = c - torus.center();
            let (major, minor) = (torus.major_radius(), torus.minor_radius());
            let height = d.dot(k);
            let radial = d - k * height;
            // Turned square to the axis and centred on it, a parallel.
            let parallel =
                across(d, k) + 2.0 * r * across(n, k) + ((r - major).hypot(height) - minor).abs();
            // Centred on the core circle and turned across it, a meridian.
            let meridian = radial.normalize().map_or(f64::INFINITY, |out| {
                (radial.length() - major).hypot(height)
                    + 2.0 * r * across(n, k.cross(out))
                    + (r - minor).abs()
            });
            let bound = parallel.min(meridian);
            // Anything else is measured piece by piece.
            if bound > 1e-3 * minor {
                return None;
            }
            bound
        }
        FaceSurface::Plane { .. }
        | FaceSurface::Cylinder(_)
        | FaceSurface::Cone(_)
        | FaceSurface::Nurbs(_) => return None,
    };
    let scale = ROUNDING * (magnitude(c) + r);
    // Rounding of a square root near zero is that of its square's root; a
    // sphere's circle stays a radius away from it.
    bound.is_finite().then_some(bound + 4.0 * scale)
}

/// Whether two faces lie on one and the same carrier, bit for bit.
#[allow(clippy::float_cmp)]
fn same_carrier(a: &FaceSurface, b: &FaceSurface) -> bool {
    match (a, b) {
        (FaceSurface::Cylinder(a), FaceSurface::Cylinder(b)) => {
            a.origin() == b.origin() && a.axis() == b.axis() && a.radius() == b.radius()
        }
        (FaceSurface::Cone(a), FaceSurface::Cone(b)) => {
            a.apex() == b.apex() && a.axis() == b.axis() && a.half_angle() == b.half_angle()
        }
        (FaceSurface::Sphere(a), FaceSurface::Sphere(b)) => {
            a.center() == b.center() && a.radius() == b.radius()
        }
        (FaceSurface::Torus(a), FaceSurface::Torus(b)) => {
            a.center() == b.center()
                && a.z_axis() == b.z_axis()
                && a.major_radius() == b.major_radius()
                && a.minor_radius() == b.minor_radius()
        }
        (FaceSurface::Nurbs(a), FaceSurface::Nurbs(b)) => a == b,
        (
            FaceSurface::Plane { .. }
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_),
            _,
        ) => false,
    }
}

/// One use of an edge by a face: the way it runs about the outward normal.
#[derive(Clone, Copy)]
struct Use {
    face: FaceId,
    ahead: bool,
}

/// A face's carrier, and whether the material lies on its outer side.
#[derive(Clone, Copy)]
struct Side<'a> {
    surface: &'a FaceSurface,
    reversed: bool,
}

impl<'a> Side<'a> {
    fn of(topo: &'a Topology, face: FaceId) -> Option<Self> {
        let face = topo.face(face).ok()?;
        Some(Self {
            surface: face.surface(),
            reversed: face.is_reversed(),
        })
    }

    fn is_plane(self) -> bool {
        matches!(self.surface, FaceSurface::Plane { .. })
    }

    fn is_round(self) -> bool {
        matches!(self.surface, FaceSurface::Sphere(_) | FaceSurface::Torus(_))
    }

    fn outward(self, p: Point3, radius: f64) -> Option<(Vec3, f64)> {
        normals(self.surface, p, radius).map(|(n, turn)| (if self.reversed { -n } else { n }, turn))
    }

    /// The point's distance from the carrier, rounding and all.
    fn off(self, p: Point3) -> Option<f64> {
        let size = match self.surface {
            FaceSurface::Plane { normal, d } => d.abs() / normal.length(),
            FaceSurface::Cylinder(c) => magnitude(c.origin()) + c.radius(),
            FaceSurface::Cone(c) => magnitude(c.apex()),
            FaceSurface::Sphere(s) => magnitude(s.center()) + s.radius(),
            FaceSurface::Torus(t) => magnitude(t.center()) + t.major_radius() + t.minor_radius(),
            FaceSurface::Nurbs(_) => return None,
        };
        let off = distance_to_carrier(self.surface, p)? + ROUNDING * (magnitude(p) + size);
        off.is_finite().then_some(off)
    }
}

/// How far the carriers' own corners lie from the solid's stored edges and
/// vertices at most; `None` unless every corner a curved carrier makes is
/// certified. `reach` is no less than the solid's size, whatever point of it
/// distances are read from, and each distance is widened by `lost`.
pub(in crate::boolean) fn charge(
    topo: &Topology,
    solid: SolidId,
    reach: f64,
    lost: f64,
) -> Option<Corners> {
    read(topo, solid, reach, lost, false)
}

/// [`charge`] for a reader that holds sphere and torus carriers whole: a
/// corner either of them makes lies on it, so only those of planes,
/// cylinders and cones are read.
pub(super) fn charge_walls(
    topo: &Topology,
    solid: SolidId,
    reach: f64,
    enough: f64,
) -> Option<f64> {
    let corners = read_closely(topo, solid, reach, enough, true)?;
    (!corners.loose).then_some(corners.moved)
}

/// Every corner; when they come to more than `enough`, or to nothing
/// certified, the world coordinates' own rounding may be to blame, and they
/// are read again nearby.
fn read_closely(
    topo: &Topology,
    solid: SolidId,
    reach: f64,
    enough: f64,
    walls: bool,
) -> Option<Corners> {
    let world = read(topo, solid, reach, 0.0, walls);
    if world.is_some_and(|corners| corners.moved <= enough) {
        return world;
    }
    let nearby = read_nearby(topo, solid, |topo, solid, lost| {
        read(topo, solid, reach, lost, walls)
    });
    match (world, nearby) {
        (Some(world), Some(nearby)) => Some(if nearby.moved < world.moved {
            nearby
        } else {
            world
        }),
        (one, other) => one.or(other),
    }
}

/// Whether the corners a solid's carriers make are certified to lie within
/// `room` of the ones stored for it, so that a reading of the stored boundary
/// alone holds the material to that.
///
/// For the shortcuts that take the stored boundary at its word. They keep
/// doing so where nothing measures it: a solid with a spline face is not
/// read, and an edge whose distance from a carrier has no closed form is only
/// held to its angle, at which its corner lies within [`JUNCTION`] times that
/// distance.
pub(in crate::boolean) fn corners_stay_within(topo: &Topology, solid: SolidId, room: f64) -> bool {
    let read = || {
        for face in solid_faces(topo, solid).ok()? {
            if matches!(topo.face(face).ok()?.surface(), FaceSurface::Nurbs(_)) {
                return Some(0.0);
            }
        }
        let bounds = crate::measure::conservative_solid_bounding_box(topo, solid).ok()?;
        let reach = (bounds.max - bounds.min).length();
        let curved = read_closely(topo, solid, reach, room, false)?.moved;
        Some(curved.max(plane_corners(topo, solid, reach)?))
    };
    read().is_some_and(|moved| moved <= room)
}

/// Read a copy of the solid moved next to the origin. `lost` bounds what the
/// move itself changed of any distance between its numbers.
pub(super) fn read_nearby<T>(
    topo: &Topology,
    solid: SolidId,
    read: impl FnOnce(&Topology, SolidId, f64) -> Option<T>,
) -> Option<T> {
    let first = *solid_vertices(topo, solid).ok()?.first()?;
    let mut copy = Topology::new();
    let (moved, lost) = nearby(topo, &mut copy, solid, topo.vertex(first).ok()?.point())?;
    read(&copy, moved, lost)
}

/// Copy a solid into `target` with `o` moved to the origin, and bound what
/// that changed of any distance between its numbers.
///
/// Every coordinate is one rounded difference, so it is off by its own
/// rounding there, not by that of the world's. A transform reads a plane's
/// offset again from one of its vertices, which would hide how far that lies
/// off the plane: the offsets are moved exactly instead.
pub(super) fn nearby(
    source: &Topology,
    target: &mut Topology,
    solid: SolidId,
    o: Point3,
) -> Option<(SolidId, f64)> {
    let solid = crate::copy::copy_solid_between(source, target, solid).ok()?;
    let mut planes = Vec::new();
    let mut lost = 0.0_f64;
    for face in solid_faces(target, solid).ok()? {
        if let FaceSurface::Plane { normal, d } = *target.face(face).ok()?.surface() {
            let length = normal.length();
            if !(0.5..=2.0).contains(&length) {
                return None;
            }
            let (residual, terms) = plane_residual(normal, d, o);
            let error = 64.0 * f64::EPSILON * f64::EPSILON * terms;
            lost = lost.max((4.0 * f64::EPSILON * residual.abs() + error) / length);
            let surface = FaceSurface::Plane {
                normal,
                d: -residual,
            };
            planes.push((face, surface));
        }
    }
    let back = Mat4::translation(-o.x(), -o.y(), -o.z());
    crate::transform::transform_solid(target, solid, &back).ok()?;
    for (face, surface) in planes {
        target.face_mut(face).ok()?.set_surface(surface);
    }
    let mut size = 0.0_f64;
    for vertex in solid_vertices(target, solid).ok()? {
        size = size.max(magnitude(target.vertex(vertex).ok()?.point()));
    }
    let lost = lost + 4.0 * f64::EPSILON * size;
    lost.is_finite().then_some((solid, lost))
}

/// How far the corners planes alone make lie from the vertices stored for
/// them at most: what each is off the vertex, read exactly, over the volume
/// their normals span. `None` where that is not resolved.
pub(super) fn plane_corners(topo: &Topology, solid: SolidId, reach: f64) -> Option<f64> {
    let (mut uses, mut outward) = (Vec::new(), Vec::new());
    for id in solid_faces(topo, solid).ok()? {
        let face = topo.face(id).ok()?;
        let FaceSurface::Plane { normal, d } = *face.surface() else {
            continue;
        };
        let unit = normal.normalize().ok()?;
        for edge in face_edges(topo, id).ok()? {
            let edge = topo.edge(edge).ok()?;
            for vertex in [edge.start(), edge.end()] {
                let off = plane_offset(normal, d, topo.vertex(vertex).ok()?.point())?;
                uses.push((vertex, unit, off));
                outward.push(if face.is_reversed() { -1.0 } else { 1.0 });
            }
        }
    }
    let mut bound = 0.0;
    plane_junctions(&mut flat_joints_merged(&uses, &outward, reach), &mut bound)?;
    Some(bound)
}

/// The planes at each vertex, those that run on as one through it read as
/// one, as a swept wall does from a straight run into a bend.
///
/// Turned by no more than [`SMOOTH`], and facing out of the solid the
/// same way, such planes make no corner: where exactly they cross is rounding,
/// but wherever it is, either lies off the other by no more than their
/// distances at the vertex and the turn over the solid's `reach`. Facing
/// opposite ways they are the sides of a blade, whose edge may lie anywhere.
pub(in crate::boolean) fn flat_joints_merged(
    corners: &[PlaneUse],
    outward: &[f64],
    reach: f64,
) -> Vec<PlaneUse> {
    let mut kept: Vec<PlaneUse> = Vec::with_capacity(corners.len());
    let mut at: DetHashMap<VertexId, Vec<(usize, Vec3)>> = DetHashMap::default();
    for (&(vertex, normal, off), &sense) in corners.iter().zip(outward) {
        let out = normal * sense;
        let known = at.entry(vertex).or_default();
        let turn = |n: Vec3| n.cross(out).length() + 128.0 * f64::EPSILON;
        let along = known
            .iter()
            .find(|&&(_, n)| n != out && n.dot(out) > 0.0 && turn(n) <= SMOOTH);
        if let Some(&(i, n)) = along {
            let first = kept[i].1;
            kept.push((vertex, first, off + turn(n) * reach));
        } else {
            known.push((kept.len(), out));
            kept.push((vertex, normal, off));
        }
    }
    kept
}

/// Read every corner, each distance widened by `lost`.
fn read(topo: &Topology, solid: SolidId, reach: f64, lost: f64, walls: bool) -> Option<Corners> {
    let mut uses: DetHashMap<EdgeId, Vec<Use>> = DetHashMap::default();
    let mut order = Vec::new();
    let mut at: DetHashMap<VertexId, Vec<FaceId>> = DetHashMap::default();
    for id in solid_faces(topo, solid).ok()? {
        let face = topo.face(id).ok()?;
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oriented in topo.wire(wire).ok()?.edges() {
                let known = uses.entry(oriented.edge()).or_default();
                if known.is_empty() {
                    order.push(oriented.edge());
                }
                known.push(Use {
                    face: id,
                    ahead: oriented.is_forward() != face.is_reversed(),
                });
                let edge = topo.edge(oriented.edge()).ok()?;
                for vertex in [edge.start(), edge.end()] {
                    let faces = at.entry(vertex).or_default();
                    if !faces.contains(&id) {
                        faces.push(id);
                    }
                }
            }
        }
    }
    let mut corners = Corners {
        moved: 0.0,
        loose: false,
    };
    let mut work = MAX_PIECES;
    for id in order {
        let [a, b] = uses.get(&id)?.as_slice() else {
            return None;
        };
        if a.face == b.face {
            continue;
        }
        let sides = [Side::of(topo, a.face)?, Side::of(topo, b.face)?];
        if sides.iter().all(|side| side.is_plane())
            || (walls && sides.iter().any(|side| side.is_round()))
        {
            continue;
        }
        let opposite = a.ahead != b.ahead;
        if same_carrier(sides[0].surface, sides[1].surface) {
            // One carrier running on through the edge has no corner there;
            // folded back on itself it has one anywhere.
            if !(opposite && sides[0].reversed == sides[1].reversed) {
                return None;
            }
            continue;
        }
        let measure = [reach, lost];
        at_edge(topo, id, sides, opposite, measure, &mut work, &mut corners)?;
    }
    for id in solid_vertices(topo, solid).ok()? {
        let p = topo.vertex(id).ok()?.point();
        corners.moved = corners
            .moved
            .max(at_vertex(topo, p, at.get(&id)?, lost, walls)?);
    }
    corners.moved.is_finite().then_some(corners)
}

/// Certify the corner of two carriers along the whole of an edge.
fn at_edge(
    topo: &Topology,
    id: EdgeId,
    sides: [Side<'_>; 2],
    opposite: bool,
    [reach, lost]: [f64; 2],
    work: &mut usize,
    corners: &mut Corners,
) -> Option<()> {
    let edge = topo.edge(id).ok()?;
    let off = |side: &Side<'_>| edge_deviation(topo, id, side.surface);
    let known = off(&sides[0])
        .zip(off(&sides[1]))
        .map(|(a, b)| a.max(b) + lost);
    if let Some(off) = known {
        let along = evenly(topo, edge, sides, opposite, off)?;
        let moved = match along {
            Along::Smooth(turn) => 2.0 * off + turn * reach,
            Along::Corner(moved) => moved,
            Along::Uneven => JUNCTION * off,
        };
        corners.moved = corners.moved.max(moved);
        if !matches!(along, Along::Uneven) {
            return Some(());
        }
    } else {
        corners.loose = true;
    }
    // Nothing keeps the angle along the edge: read it in balls that hold the
    // edge and wherever its corner may lie.
    let frame = Frame::at(topo.vertex(edge.start()).ok()?.point());
    let mut stack = edge_pieces(topo, id, &frame).ok().flatten()?;
    while let Some(piece) = stack.pop() {
        *work = work.checked_sub(1)?;
        let first = projected(*piece.first()?);
        let middle = first + (projected(*piece.last()?) - first) * 0.5;
        let radius = piece
            .iter()
            .map(|&p| (projected(p) - middle).length())
            .fold(0.0, f64::max)
            + frame.error;
        let middle = frame.global(middle);
        let read = || {
            let off = sides[0].off(middle)?.max(sides[1].off(middle)?) + radius + lost;
            let ball = radius + JUNCTION * known.unwrap_or(off);
            let (a, turn_a) = sides[0].outward(middle, ball)?;
            let (b, turn_b) = sides[1].outward(middle, ball)?;
            Some((a.cross(b).length(), turn_a + turn_b + ROUNDING))
        };
        if let Some((sine, turn)) = read() {
            if sine - turn >= LEAST_SINE {
                continue;
            }
            if sine + turn < LEAST_SINE {
                return None;
            }
        }
        let (low, high) = halve(&piece);
        if (projected(*low.last()?) - first).length() == 0.0 {
            return None;
        }
        stack.extend([low, high]);
    }
    Some(())
}

/// What two carriers make along an edge.
#[derive(Clone, Copy)]
enum Along {
    /// A joint with no corner: how much their normals differ at most.
    Smooth(f64),
    /// A corner, within this distance of the edge.
    Corner(f64),
    /// Nothing in closed form.
    Uneven,
}

/// A radius `r` with `need(r) <= r`, close to the least, where `need` bounds
/// how far a corner lies provided it lies within the radius given.
fn settled(need: impl Fn(f64) -> Option<f64>) -> Option<f64> {
    let least = need(0.0)?;
    [1.0625, 1.5, 4.0]
        .into_iter()
        .map(|grown| grown * least)
        .find(|&radius| radius.is_finite() && need(radius).is_some_and(|need| need <= radius))
}

/// `share` times `off` over a sine or volume no less than `size - lost`.
fn over(share: f64, off: f64, size: f64, lost: f64) -> Option<f64> {
    let least = size - lost - ROUNDING;
    (least > 0.0).then(|| share * off * (1.0 + ROUNDING) / least)
}

/// What two carriers, each within `off` of an edge, make along it, where it
/// keeps their angle; `None` when it does and that is not resolved.
fn evenly(
    topo: &Topology,
    edge: &Edge,
    sides: [Side<'_>; 2],
    opposite: bool,
    off: f64,
) -> Option<Along> {
    let start = topo.vertex(edge.start()).ok()?.point();
    let end = topo.vertex(edge.end()).ok()?.point();
    let uneven = |side: &Side<'_>| uneven(side.surface, edge.curve(), [start, end]);
    let Some((a, b)) = uneven(&sides[0]).zip(uneven(&sides[1])) else {
        return Some(Along::Uneven);
    };
    // A vertex lies near its edge's curve, not on it.
    let astray = if let EdgeCurve::Circle(circle) = edge.curve() {
        let d = start - circle.center();
        let level = d.dot(circle.normal());
        (across(d, circle.normal()) - circle.radius()).hypot(level)
    } else {
        0.0
    };
    let read = |radius: f64| {
        let (na, turn_a) = sides[0].outward(start, astray + radius)?;
        let (nb, turn_b) = sides[1].outward(start, astray + radius)?;
        Some((na, nb, turn_a + turn_b + a + b))
    };
    let (na, nb, turn) = read(0.0)?;
    let turn = (na - nb).length() + turn;
    if opposite && turn <= SMOOTH {
        return Some(Along::Smooth(turn));
    }
    let sine = na.cross(nb).length();
    settled(|radius| over(2.0, off, sine, read(radius)?.2)).map(Along::Corner)
}

/// How far the corner of all the carriers at a vertex may lie from it, once
/// certified, each distance widened by `lost`.
fn at_vertex(topo: &Topology, p: Point3, faces: &[FaceId], lost: f64, walls: bool) -> Option<f64> {
    if faces.len() > MAX_AT_VERTEX {
        return None;
    }
    let mut sides: Vec<Side<'_>> = Vec::with_capacity(faces.len());
    for &face in faces {
        let side = Side::of(topo, face)?;
        if walls && side.is_round() {
            continue;
        }
        let known =
            |s: &Side<'_>| s.reversed == side.reversed && same_carrier(s.surface, side.surface);
        if !sides.iter().any(known) {
            sides.push(side);
        }
    }
    if sides.len() < 2 || sides.iter().all(|side| side.is_plane()) {
        return Some(0.0);
    }
    let mut off = 0.0_f64;
    for side in &sides {
        off = off.max(side.off(p)? + lost);
    }
    settled(|radius| {
        // Carriers that run on as one through the vertex count once.
        let mut kept: Vec<(Vec3, f64)> = Vec::new();
        for side in &sides {
            let (n, _) = side.outward(p, 0.0)?;
            let (_, turn) = side.outward(p, radius)?;
            if let Some((_, most)) = kept
                .iter_mut()
                .find(|(other, _)| (*other - n).length() <= SMOOTH)
            {
                *most = most.max(turn + SMOOTH);
            } else {
                kept.push((n, turn));
            }
        }
        let mut moved = 2.0 * off;
        for (i, &(a, ta)) in kept.iter().enumerate() {
            for (j, &(b, tb)) in kept[..i].iter().enumerate() {
                let cross = a.cross(b);
                moved = moved.max(over(2.0, off, cross.length(), ta + tb)?);
                for &(c, tc) in &kept[..j] {
                    moved = moved.max(over(3.0, off, cross.dot(c).abs(), ta + tb + tc)?);
                }
            }
        }
        Some(moved)
    })
}

#[cfg(test)]
mod tests {
    #![allow(
        clippy::unwrap_used,
        clippy::expect_used,
        clippy::panic,
        clippy::float_cmp
    )]

    use super::*;
    use crate::boolean::{BooleanOp, boolean};
    use crate::primitives::{make_box, make_cone, make_cylinder, make_sphere, make_torus};
    use crate::transform::transform_solid;

    fn at(topo: &mut Topology, solid: SolidId, by: &Mat4) -> SolidId {
        transform_solid(topo, solid, by).unwrap();
        solid
    }

    /// Placed as built, and turned a long way out.
    fn placements() -> [Mat4; 2] {
        let out = Mat4::translation(3e4, -2e4, 1e4) * Mat4::rotation_x(0.7);
        [Mat4::identity(), out * Mat4::rotation_z(1.9)]
    }

    /// Whole corners, seams, split walls and smooth joints are certified,
    /// and charged next to nothing where nothing is off.
    #[test]
    fn exact_bodies_are_certified() {
        for by in placements() {
            let mut topo = Topology::new();
            let topo = &mut topo;
            let mut bodies = vec![
                make_cylinder(topo, 2.0, 5.0).unwrap(),
                make_cone(topo, 2.0, 0.0, 3.0).unwrap(),
                make_cone(topo, 1.0, 2.5, 3.0).unwrap(),
                make_sphere(topo, 1.5, 32).unwrap(),
                make_torus(topo, 3.0, 1.0, 32).unwrap(),
            ];
            // A box rounded all over: planes, cylinders and balls run on as
            // one along every edge and through every vertex.
            let block = make_box(topo, 4.0, 5.0, 6.0).unwrap();
            let edges = remus_topology::explorer::solid_edges(topo, block).unwrap();
            #[allow(deprecated)]
            let rounded = crate::fillet::fillet_rolling_ball(topo, block, &edges, 0.7);
            bodies.push(rounded.unwrap());
            for solid in bodies {
                at(topo, solid, &by);
                let corners = charge(topo, solid, 10.0, 0.0).unwrap();
                assert!(!corners.loose && corners.moved < 2e-7, "{corners:?}");
            }
        }
    }

    /// The top of a cylinder cut by a plane `angle` from its axis, over the
    /// plane's angle: certified down to the least sine and no farther, along
    /// the whole ellipse and at its vertex.
    #[test]
    fn a_corner_is_certified_down_to_the_least_sine() {
        let mut topo = Topology::new();
        for (sine, certified) in [(0.5, true), (0.14, true), (0.11, false), (0.01, false)] {
            let angle = f64::asin(sine);
            let length = 2.0 / angle.tan();
            let rod = make_cylinder(&mut topo, 1.0, length + 2.0).unwrap();
            let size = 4.0 * length + 8.0;
            let tool = make_box(&mut topo, size, size, size).unwrap();
            at(
                &mut topo,
                tool,
                &(Mat4::translation(-1.0, 0.0, 1.0)
                    * Mat4::rotation_y(angle - std::f64::consts::FRAC_PI_2)
                    * Mat4::translation(-0.5 * size, -0.5 * size, 0.0)),
            );
            let cut = boolean(&mut topo, BooleanOp::Cut, rod, tool).unwrap();
            assert_eq!(
                charge(&topo, cut, 10.0, 0.0).is_some(),
                certified,
                "sine {sine}"
            );
        }
    }

    /// Move the planes of `solid` facing down by `by`.
    fn lowered(topo: &mut Topology, solid: SolidId, by: f64) {
        for id in solid_faces(topo, solid).unwrap() {
            if let FaceSurface::Plane { normal, d } = *topo.face(id).unwrap().surface() {
                let d = d - by * normal.z();
                let moved = FaceSurface::Plane { normal, d };
                topo.face_mut(id).unwrap().set_surface(moved);
            }
        }
    }

    /// A cone however flat is charged where it really meets the plane of its
    /// rim, and not much more: a plane off by less than the rounding of the
    /// world coordinates too, and next to nothing for a plane that is not off.
    #[test]
    fn a_flat_cone_is_charged_by_its_angle() {
        for at in [0.0, 1e2, 1e4, 1e6] {
            for height in [2.0, 0.2, 1e-2, 1e-3, 1e-4] {
                for by in [0.0, 1e-12, 1e-10, 1e-8] {
                    let mut topo = Topology::new();
                    let cone = make_cone(&mut topo, 2.0, 0.0, height).unwrap();
                    at_x(&mut topo, cone, at);
                    lowered(&mut topo, cone, by);
                    let corner = (2.0 * by / height).hypot(by);
                    let charged = charge_walls(&topo, cone, 10.0, 0.0);
                    let label = format!("height {height}, {by} off, at {at}: {charged:?}");
                    // Out by as much as the cone is high, it is not read.
                    if charged.is_none() && 3.0 * corner > height {
                        continue;
                    }
                    let charged = charged.expect(&label);
                    let rounding = 1e-12 / height;
                    assert!(charged >= corner, "{label}");
                    assert!(charged <= 2.5 * corner + rounding, "{label}");
                }
            }
        }
    }

    fn at_x(topo: &mut Topology, solid: SolidId, x: f64) {
        at(topo, solid, &Mat4::translation(x, 0.0, 0.0));
    }

    /// A copy moved next to the origin keeps how far each plane lies off the
    /// vertices stored for it, which a transform alone would not.
    #[test]
    fn the_nearby_copy_keeps_the_deviation() {
        let mut topo = Topology::new();
        let block = make_box(&mut topo, 1.0, 2.0, 3.0).unwrap();
        let out = Mat4::translation(3e5, -2e5, 1e5) * Mat4::rotation_x(0.7);
        at(&mut topo, block, &(out * Mat4::rotation_z(1.9)));
        let off = |topo: &Topology, solid| plane_corners(topo, solid, 10.0).unwrap();
        let before = off(&topo, block);
        for id in solid_faces(&topo, block).unwrap() {
            let FaceSurface::Plane { normal, d } = *topo.face(id).unwrap().surface() else {
                panic!("a box has planar faces");
            };
            let d = d + 1e-9;
            let moved = FaceSurface::Plane { normal, d };
            topo.face_mut(id).unwrap().set_surface(moved);
        }
        let stored = off(&topo, block);
        assert!(before < 5e-10 && stored > 2.5e-9, "{before} {stored}");
        let nearby = read_nearby(&topo, block, |topo, solid, lost| {
            assert!(lost < 1e-13, "{lost}");
            Some(off(topo, solid))
        });
        assert!((nearby.unwrap() - stored).abs() < 1e-13);
    }

    /// Planes that meet at a thousandth of a radian are charged by it.
    #[test]
    fn a_shallow_roof_is_charged_by_its_angle() {
        let mut topo = Topology::new();
        let points = [
            (0.0, 0.0),
            (0.0, 1.0),
            (2.0, 0.0),
            (2.0, 1.0),
            (1.0, 0.0),
            (1.0, 1.0),
        ];
        let roof: Vec<Point3> = points
            .iter()
            .flat_map(|&(x, y)| {
                let height = 1.0 + if x == 1.0 { 1e-3 } else { 0.0 };
                [Point3::new(x, y, 0.0), Point3::new(x, y, height)]
            })
            .filter(|p| !(p.x() == 1.0 && p.z() == 0.0))
            .collect();
        let solid = crate::primitives::make_convex_hull(&mut topo, &roof).unwrap();
        assert!(plane_corners(&topo, solid, 10.0).unwrap() < 1e-11);
        for id in solid_faces(&topo, solid).unwrap() {
            if let FaceSurface::Plane { normal, d } = *topo.face(id).unwrap().surface()
                && normal.z().abs() > 0.9
                && normal.x() > 1e-6
            {
                let d = d + 1e-9;
                let moved = FaceSurface::Plane { normal, d };
                topo.face_mut(id).unwrap().set_surface(moved);
            }
        }
        // One pitch raised by 1e-9: the ridge moves by that over 2e-3.
        let moved = plane_corners(&topo, solid, 10.0).unwrap();
        assert!((4.9e-7..1.5e-6).contains(&moved), "{moved}");
    }

    /// The charge against the corner itself, whatever the angle.
    #[test]
    fn the_charge_holds_the_carriers_corner() {
        for angle in [1e-3_f64, 0.05, 0.5, 1.2] {
            for by in [1e-9, 1e-7] {
                let mut topo = Topology::new();
                let cone = make_cone(&mut topo, 2.0, 0.0, 2.0 * angle.tan()).unwrap();
                lowered(&mut topo, cone, by);
                let corner = (by / angle.tan()).hypot(by);
                let moved = charge(&topo, cone, 10.0, 0.0).unwrap().moved;
                assert!(moved >= corner, "{angle} {by}: {moved}");
                assert!(
                    moved <= 2.3 * by / angle.sin() + 1e-11 / angle,
                    "{angle} {by}: {moved}"
                );
            }
        }
    }
}
