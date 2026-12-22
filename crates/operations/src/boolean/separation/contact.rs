//! Certificates for operands that touch, read next to one another.
//!
//! - [`inside_convex_tool`]: a blank inside a convex tool of planar,
//!   cylindrical, conical and spherical faces, which it may touch (a ball
//!   inscribed in a cone, a rod standing in a cylinder of its own height);
//! - [`fills_a_gap`]: an operand whose convex hull no face of the other
//!   enters, which it may touch all round (a key in its own pocket).
//!
//! A contact is only known to the rounding of the coordinates that place
//! it, so each certificate allows that much shared material and no more.
//! Read about the world origin the allowance would grow with every number
//! handled on the way. Both operands are therefore copied and moved so the
//! contact lies near the origin, which leaves the rounding of the stored
//! coordinates to allow for, at most [`PLACED`] of their magnitude, and what
//! the stored numbers are measured to disagree by. The allowance, and with
//! it the shared material a certificate may miss, never passes
//! [`LEAST_OVERLAP`] of the linear tolerance: under `1e-9` at the default.
//! Farther out, or on larger parts, nothing is certified.
//!
//! Everything measured is charged against it: how far the stored boundaries
//! lie from their carriers, how much farther the carriers' own corners may
//! lie from the stored ones (see [`junction`]; a corner not certified leaves
//! nothing certified), and how far moving a plane shifted it.

use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::explorer::{solid_faces, solid_vertices};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

use super::junction;
use super::material::{Atom, Hull, separated_by_a_plane};
use super::{ROUNDING, across, plane_offset};

/// Rounding of placed coordinates allowed for, relative to the largest: a
/// rigid placement rounds a point by up to three units in the last place of
/// it, and a carrier's offset by as many again, in each operand.
const PLACED: f64 = 16.0 * f64::EPSILON;

/// The largest allowance, as a fraction of the linear tolerance.
const LEAST_OVERLAP: f64 = 1.0 / 128.0;

/// Faces past which an operand is not read one by one.
const MAX_FACES: usize = 256;

/// Both operands next to the origin.
struct Pair {
    topo: Topology,
    b: SolidId,
    hull_a: Hull,
    hull_b: Hull,
    /// The shared material allowed, and what of it the reading itself may
    /// be off by.
    allowed: f64,
    /// Every measured deviation, to be charged against `allowed`.
    measured: f64,
}

impl Pair {
    fn of(source: &Topology, a: SolidId, b: SolidId, linear: f64) -> Option<Self> {
        if a == b || !(linear.is_finite() && linear > 0.0) {
            return None;
        }
        let first = *solid_vertices(source, a).ok()?.first()?;
        let o = source.vertex(first).ok()?.point();
        let size = |p: Point3| p.0.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        let mut largest = size(o);
        // Moving a plane reads its offset again from one of its own
        // vertices: it shifts by no more than they lie off it.
        let mut shift = 0.0_f64;
        for solid in [a, b] {
            for vertex in solid_vertices(source, solid).ok()? {
                largest = largest.max(size(source.vertex(vertex).ok()?.point()));
            }
            for face in solid_faces(source, solid).ok()? {
                let surface = source.face(face).ok()?.surface();
                if let FaceSurface::Plane { normal, d } = surface {
                    for edge in remus_topology::explorer::face_edges(source, face).ok()? {
                        let start = source.edge(edge).ok()?.start();
                        let p = source.vertex(start).ok()?.point();
                        shift = shift.max(plane_offset(*normal, *d, p)?);
                    }
                }
            }
        }
        let limit = LEAST_OVERLAP * linear;
        if !(PLACED * largest <= limit && shift <= limit) {
            return None;
        }
        let mut topo = Topology::new();
        let back = Mat4::translation(-o.x(), -o.y(), -o.z());
        let mut moved = [a, b];
        for solid in &mut moved {
            *solid = crate::copy::copy_solid_between(source, &mut topo, *solid).ok()?;
            crate::transform::transform_solid(&mut topo, *solid, &back).ok()?;
        }
        let [a, b] = moved;
        let (hull_a, hull_b) = (Hull::of(&topo, a)?, Hull::of(&topo, b)?);
        let origin = Point3::new(0.0, 0.0, 0.0);
        let rounding = ROUNDING * (hull_a.extent(origin) + hull_b.extent(origin));
        // The carriers' own corners, too, which the hulls do not hold.
        let corner = |solid: SolidId, hull: &Hull| {
            let corners = junction::charge(&topo, solid, 2.0 * hull.extent(origin))?;
            (!corners.loose).then_some(corners.moved)
        };
        let measured = hull_a.measured.max(corner(a, &hull_a)?)
            + hull_b.measured.max(corner(b, &hull_b)?)
            + shift;
        // Numbers off by what was measured place a contact no better.
        let allowed = PLACED * largest + 2.0 * (rounding + measured);
        (allowed + rounding <= limit && measured.is_finite()).then_some(Self {
            topo,
            b,
            hull_a,
            hull_b,
            allowed,
            measured,
        })
    }
}

/// A convex set `f <= 0`, `f` no steeper than one.
enum Side {
    /// `n · x <= d`, `n` of unit length.
    Plane(Vec3, f64),
    /// Within a distance of the line through a point along a direction.
    Cylinder(Point3, Vec3, f64),
    /// `rho sin <= h cos`: the solid cone from the apex along the axis.
    Cone(Point3, Vec3, f64, f64),
    Ball(Point3, f64),
}

impl Side {
    /// An upper bound of `f` over an atom: exact for points, for balls, and
    /// for circles about the axis or square to the plane.
    fn past(&self, atom: &Atom) -> f64 {
        match *self {
            Self::Plane(n, d) => atom.support(n, Point3::new(0.0, 0.0, 0.0)) - d,
            Self::Cylinder(o, k, r) => atom.reach_from_line(o, k) - r,
            Self::Ball(c, r) => atom.reach_from_point(c) - r,
            Self::Cone(apex, k, sin, cos) => {
                // The distance from the axis at most, the height at least.
                let bound = |c: Point3, out: f64, down: f64| {
                    let d = c - apex;
                    (across(d, k) + out).mul_add(sin, -(d.dot(k) - down) * cos)
                };
                match *atom {
                    Atom::Point(p) => bound(p, 0.0, 0.0),
                    Atom::Circle {
                        center,
                        axis,
                        radius,
                    } => bound(center, radius, radius * across(k, axis)),
                    Atom::Ellipse {
                        center,
                        major,
                        minor,
                    } => bound(
                        center,
                        major.length().max(minor.length()),
                        k.dot(major).hypot(k.dot(minor)),
                    ),
                    Atom::Ball { center, radius } => bound(center, 0.0, 0.0) + radius,
                    Atom::Torus {
                        center,
                        axis,
                        major,
                        minor,
                    } => bound(center, major, major * across(k, axis)) + minor,
                }
            }
        }
    }
}

/// The sides a solid's faces bound, each the convex side of a carrier
/// holding the material beside the face; `None` when a face's material lies
/// on the other side of its carrier, or its carrier has no convex side.
fn convex_sides(topo: &Topology, solid: SolidId) -> Option<Vec<Side>> {
    let mut sides = Vec::new();
    for fid in solid_faces(topo, solid).ok()? {
        let face = topo.face(fid).ok()?;
        let reversed = face.is_reversed();
        let side = match face.surface() {
            FaceSurface::Plane { normal, d } => {
                let length = normal.length();
                if !(0.5..=2.0).contains(&length) {
                    return None;
                }
                let sign = if reversed { -1.0 } else { 1.0 } / length;
                Side::Plane(*normal * sign, d * sign)
            }
            _ if reversed => return None,
            FaceSurface::Cylinder(c) => {
                Side::Cylinder(c.origin(), c.axis().normalize().ok()?, c.radius())
            }
            FaceSurface::Sphere(s) => Side::Ball(s.center(), s.radius()),
            FaceSurface::Cone(c) => {
                // The nappe the face lies on, from its vertices.
                let k = c.axis().normalize().ok()?;
                let mut heights = (0.0_f64, 0.0_f64);
                for edge in remus_topology::explorer::face_edges(topo, fid).ok()? {
                    let edge = topo.edge(edge).ok()?;
                    for vertex in [edge.start(), edge.end()] {
                        let h = (topo.vertex(vertex).ok()?.point() - c.apex()).dot(k);
                        heights = (heights.0.min(h), heights.1.max(h));
                    }
                }
                let (sin, cos) = c.half_angle().sin_cos();
                let k = if heights.1 > -1e6 * heights.0 {
                    k
                } else if -heights.0 > 1e6 * heights.1 {
                    -k
                } else {
                    return None;
                };
                if !(sin > 0.0 && cos > 0.0) {
                    return None;
                }
                Side::Cone(c.apex(), k, sin, cos)
            }
            FaceSurface::Torus(_) | FaceSurface::Nurbs(_) => return None,
        };
        sides.push(side);
        if sides.len() > MAX_FACES {
            return None;
        }
    }
    (!sides.is_empty()).then_some(sides)
}

/// Whether the blank `a` lies inside the tool `b` but for the rounding that
/// placed them, every face of `b` bounding a convex side of its carrier.
///
/// The common part of those sides lies in `b`: a segment from a point `x`
/// outside `b` to one inside it last enters `b` through some face, where it
/// passes from the edge of that face's side into its inside. A segment that
/// starts in a convex set does not do that, so `x` lies outside that side.
/// Convex functions are greatest over a hull at its atoms, so the blank's
/// hull is read there. `b` itself must lie within its sides too, and past
/// the middle of every planar one, which a solid stored inside out does not.
pub(in crate::boolean) fn inside_convex_tool(
    topo: &Topology,
    a: SolidId,
    b: SolidId,
    linear: f64,
) -> bool {
    // The tool's faces first: they decline most tools at once.
    if convex_sides(topo, b).is_none() {
        return false;
    }
    let Some(pair) = Pair::of(topo, a, b, linear) else {
        return false;
    };
    let Some(sides) = convex_sides(&pair.topo, pair.b) else {
        return false;
    };
    sides.iter().all(|side| {
        let past = |hull: &Hull| {
            hull.atoms
                .iter()
                .map(|atom| side.past(atom))
                .fold(f64::NEG_INFINITY, f64::max)
        };
        let deep = match *side {
            Side::Plane(n, d) => {
                let origin = Point3::new(0.0, 0.0, 0.0);
                pair.hull_b.support(-n, origin) + d > 1e3 * (pair.allowed + pair.measured)
            }
            Side::Cylinder(..) | Side::Cone(..) | Side::Ball(..) => true,
        };
        deep && past(&pair.hull_b) <= pair.allowed + pair.measured
            && past(&pair.hull_a) + pair.measured <= pair.allowed
    })
}

/// Whether no face of `body` enters the convex hull of `plug` but for the
/// rounding that placed them, and `outside`, asked of a point deep in that
/// hull, proves it outside `body`.
///
/// Each face's own hull must lie past a plane from the plug's. The part of
/// the plug's hull before all those planes is convex and meets no boundary
/// of `body`, so all of it lies outside with the point.
pub(in crate::boolean) fn fills_a_gap(
    topo: &Topology,
    plug: SolidId,
    body: SolidId,
    linear: f64,
    outside: &dyn Fn(&Topology, SolidId, Point3) -> bool,
) -> bool {
    if solid_faces(topo, body).is_ok_and(|faces| faces.len() > MAX_FACES) {
        return false;
    }
    let Some(pair) = Pair::of(topo, plug, body, linear) else {
        return false;
    };
    let hull = &pair.hull_a;
    let clearance = pair.measured - pair.allowed;
    let Ok(faces) = solid_faces(&pair.topo, pair.b) else {
        return false;
    };
    if !faces.iter().all(|&face| {
        Hull::of_face(&pair.topo, face)
            .is_some_and(|of_face| separated_by_a_plane(&of_face, hull, clearance))
    }) {
        return false;
    }
    // Every separating plane passes the hull by at most the allowance, so
    // a point deeper in it than that lies before them all.
    let Some((middle, depth)) = deep_point(hull) else {
        return false;
    };
    depth > 1e3 * (pair.allowed + pair.measured) && outside(&pair.topo, pair.b, middle)
}

/// A point of the hull, and how deep it lies there at least.
///
/// The point is the mean `m` of points `v` of the hull. Along any unit `n`
/// the parts `n · (v - m)` sum to zero, so the greatest is at least half the
/// mean of their sizes, itself at least the mean of their squares over the
/// greatest distance `r` of any `v` from `m`: the depth is at least
/// `l / 2r`, `l` the least eigenvalue of the points' covariance, and `l` at
/// least four times its determinant over its trace squared.
fn deep_point(hull: &Hull) -> Option<(Point3, f64)> {
    let mut points = Vec::new();
    for atom in &hull.atoms {
        if let Atom::Point(p) = *atom {
            points.push(p);
        } else {
            for k in 0..3 {
                let mut n = [0.0; 3];
                n[k] = 1.0;
                let n = Vec3::new(n[0], n[1], n[2]);
                points.extend([atom.support_point(n), atom.support_point(-n)]);
            }
        }
    }
    let origin = Point3::new(0.0, 0.0, 0.0);
    #[allow(clippy::cast_precision_loss)]
    let share = 1.0 / points.len() as f64;
    let mean = points
        .iter()
        .fold(Vec3::new(0.0, 0.0, 0.0), |sum, &p| sum + (p - origin))
        * share;
    let middle = origin + mean;
    let mut c = [[0.0_f64; 3]; 3];
    let mut reach = 0.0_f64;
    for &p in &points {
        let d = p - middle;
        reach = reach.max(d.length());
        for (row, x) in c.iter_mut().zip(d.0) {
            for (entry, y) in row.iter_mut().zip(d.0) {
                *entry += share * x * y;
            }
        }
    }
    let trace = c[0][0] + c[1][1] + c[2][2];
    let determinant = c[0][0] * (c[1][1] * c[2][2] - c[1][2] * c[2][1])
        - c[0][1] * (c[1][0] * c[2][2] - c[1][2] * c[2][0])
        + c[0][2] * (c[1][0] * c[2][1] - c[1][1] * c[2][0]);
    // Rounding is relative to the trace cubed; flat hulls are not read.
    let depth = 4.0 * (determinant / trace / trace - 1e-12 * trace) / (2.0 * reach);
    (depth.is_finite() && depth > 0.0).then_some((middle, depth))
}
