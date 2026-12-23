//! Certified interior disjointness of two solids, for an empty intersection.
//!
//! The general pipeline cannot prove an intersection empty: a shell assembly
//! that selects no faces says only that its own classification kept none. The
//! certificates here prove from the operands' carriers and edges alone that
//! their interiors are disjoint, so the regularized intersection is empty.
//! Each one bounds an operand's material by a region that contains it:
//!
//! - its convex hull, through exact support functions of its boundary
//!   (vertices, circles, ellipses, rational edges' control points, and whole
//!   sphere and torus carriers): a direction along which one operand's
//!   support plane does not pass the other's separates them;
//! - a complete torus body, whose material lies within its tube radius of
//!   its core circle: the other operand may sit in its hole, or wholly
//!   within a ball at least a tube radius from the core;
//! - a spherical cavity of a body, whose open ball holds no material of that
//!   body: the other operand may lie wholly inside the closed ball.
//!
//! Every certificate is a *lower* bound on a clear gap, never an estimate:
//! the gap computed in a frame local to the configuration, less a bound on
//! the floating-point rounding of that evaluation (`ROUNDING` times the
//! configuration's extent in the frame), must exceed the caller's linear
//! tolerance plus each operand's boundary uncertainty. That uncertainty is
//! the largest tolerance any of its vertices or edges states, or the largest
//! measured deviation of the stored boundary from its face's
//! carrier (including joint displacement at plane intersections), whichever is greater: a vertex stored `5e-5` below its plane with
//! a `1e-4` tolerance widens its operand by `1e-4`. Where a wall meets a
//! plane or another wall, the deviation is charged over the sine of their
//! angle, whatever its size (see `widening`). Operands that touch, or
//! come within that clearance, are never certified, whatever their stored
//! numbers say: a touch within tolerance cannot be told from an overlap of
//! the same size. Anything the certificates cannot read (NURBS faces,
//! unbounded conics, non-finite data, very large boundaries) is not
//! certified, and the caller keeps its own path.

use std::cell::Cell;

use remus_math::compact_sort::CompactSort;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

use super::{
    ROUNDING, above, across, carrier_scale, distance_to_carrier, face_deviation, magnitude,
    plane_junctions, widen,
};

/// Boundary atoms past which an operand is not read (the direction search
/// evaluates every atom for every trial direction).
const MAX_ATOMS: usize = 4096;

/// Distinct candidate directions taken from each source (face normals,
/// axes, centres).
const MAX_CANDIDATE_SOURCES: usize = 32;

/// Starts refined by the direction search, and its least rotation step.
const REFINED_STARTS: usize = 3;
const LEAST_STEP: f64 = 1e-15;

/// Steps of the distance iteration.
const DISTANCE_STEPS: usize = 512;

/// Atom readings (one support function of one atom along one direction)
/// the plane search may spend on a pair of operands: about four million,
/// tens of milliseconds, whatever the size of their boundaries.
const SUPPORT_BUDGET: usize = 1 << 22;

/// A piece of an operand's boundary whose support function, greatest
/// distance from a line and greatest distance from a point have closed forms
/// (or closed-form upper bounds).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Atom {
    /// A vertex, or a control point of a rational edge with positive weights.
    Point(Point3),
    /// A whole circle; an arc lies on it.
    Circle {
        center: Point3,
        axis: Vec3,
        radius: f64,
    },
    /// A whole ellipse (`major`, `minor`: the semi-axes as vectors).
    Ellipse {
        center: Point3,
        major: Vec3,
        minor: Vec3,
    },
    /// A whole sphere carrier; a sphere face lies on it.
    Ball { center: Point3, radius: f64 },
    /// A whole torus carrier; a torus face lies on it.
    Torus {
        center: Point3,
        axis: Vec3,
        major: f64,
        minor: f64,
    },
}

/// `n · (p − o)`, for a point measured from a local origin.
fn along(n: Vec3, p: Point3, o: Point3) -> f64 {
    n.dot(p - o)
}

impl Atom {
    /// Greatest `n · (x − o)` over the atom.
    pub(super) fn support(&self, n: Vec3, o: Point3) -> f64 {
        match *self {
            Self::Point(p) => along(n, p, o),
            Self::Circle {
                center,
                axis,
                radius,
            } => along(n, center, o) + radius * across(n, axis),
            Self::Ellipse {
                center,
                major,
                minor,
            } => along(n, center, o) + n.dot(major).hypot(n.dot(minor)),
            Self::Ball { center, radius } => along(n, center, o) + radius * n.length(),
            Self::Torus {
                center,
                axis,
                major,
                minor,
            } => along(n, center, o) + major * across(n, axis) + minor * n.length(),
        }
    }

    /// The L1 magnitude of the atom's point or centre plus its radii: the
    /// size of the world coordinates a reading of it rounds.
    fn world(&self) -> f64 {
        match *self {
            Self::Point(p) => magnitude(p),
            Self::Circle { center, radius, .. } | Self::Ball { center, radius } => {
                magnitude(center) + radius
            }
            Self::Ellipse {
                center,
                major,
                minor,
            } => magnitude(center) + major.length() + minor.length(),
            Self::Torus {
                center,
                major,
                minor,
                ..
            } => magnitude(center) + major + minor,
        }
    }

    /// A point of the atom where `n · x` is greatest (any one on a tie).
    pub(super) fn support_point(&self, n: Vec3) -> Point3 {
        // The unit part of `n` square to `k`, or some unit vector square to
        // `k` when `n` runs along it. Read as `k × (n × k)`, which stays square
        // to `k` to rounding however nearly `n` runs along it (subtracting the
        // part along `k` would not), so the point stays on its circle.
        let square = |k: Vec3| {
            k.cross(n.cross(k))
                .normalize()
                .or_else(|_| k.cross(Vec3::new(1.0, 0.0, 0.0)).normalize())
                .or_else(|_| k.cross(Vec3::new(0.0, 1.0, 0.0)).normalize())
                .unwrap_or(Vec3::new(0.0, 0.0, 0.0))
        };
        let unit = n.normalize().unwrap_or(Vec3::new(0.0, 0.0, 0.0));
        match *self {
            Self::Point(p) => p,
            Self::Circle {
                center,
                axis,
                radius,
            } => center + square(axis) * radius,
            Self::Ellipse {
                center,
                major,
                minor,
            } => {
                let (x, y) = (n.dot(major), n.dot(minor));
                let length = x.hypot(y);
                if length > 0.0 {
                    center + major * (x / length) + minor * (y / length)
                } else {
                    center + major
                }
            }
            Self::Ball { center, radius } => center + unit * radius,
            Self::Torus {
                center,
                axis,
                major,
                minor,
            } => center + square(axis) * major + unit * minor,
        }
    }

    /// An upper bound of the distance from the line through `o` along `k`
    /// over the atom (exact for points, balls and circles square to `k`).
    pub(super) fn reach_from_line(&self, o: Point3, k: Vec3) -> f64 {
        match *self {
            Self::Point(p) => across(p - o, k),
            Self::Circle { center, radius, .. } => across(center - o, k) + radius,
            Self::Ellipse {
                center,
                major,
                minor,
            } => across(center - o, k) + major.length().max(minor.length()),
            Self::Ball { center, radius } => across(center - o, k) + radius,
            Self::Torus {
                center,
                major,
                minor,
                ..
            } => across(center - o, k) + major + minor,
        }
    }

    /// An upper bound of the distance from `s` over the atom (exact for
    /// points, balls and circles).
    pub(super) fn reach_from_point(&self, s: Point3) -> f64 {
        match *self {
            Self::Point(p) => (p - s).length(),
            Self::Circle {
                center,
                axis,
                radius,
            } => {
                // |P(θ) − s|² = |m − s|² + a² + 2a (m − s)·(cos θ u + sin θ v),
                // greatest where the in-plane part of m − s points along it.
                let d = center - s;
                let in_plane = across(d, axis);
                (d.length_squared() + radius * radius + 2.0 * radius * in_plane).sqrt()
            }
            Self::Ellipse {
                center,
                major,
                minor,
            } => (center - s).length() + major.length().max(minor.length()),
            Self::Ball { center, radius } => (center - s).length() + radius,
            Self::Torus {
                center,
                major,
                minor,
                ..
            } => (center - s).length() + major + minor,
        }
    }

    /// The atom's extent from `o`: every coordinate the evaluations above
    /// handle is within it.
    fn extent(&self, o: Point3) -> f64 {
        match *self {
            Self::Point(p) => (p - o).length(),
            Self::Circle { center, radius, .. } => (center - o).length() + radius,
            Self::Ellipse {
                center,
                major,
                minor,
            } => (center - o).length() + major.length() + minor.length(),
            Self::Ball { center, radius } => (center - o).length() + radius,
            Self::Torus {
                center,
                major,
                minor,
                ..
            } => (center - o).length() + major + minor,
        }
    }

    fn is_finite(&self) -> bool {
        let p = |p: Point3| p.x().is_finite() && p.y().is_finite() && p.z().is_finite();
        let v = |v: Vec3| v.x().is_finite() && v.y().is_finite() && v.z().is_finite();
        match *self {
            Self::Point(q) => p(q),
            Self::Circle {
                center,
                axis,
                radius,
            } => p(center) && v(axis) && radius.is_finite() && radius >= 0.0,
            Self::Ellipse {
                center,
                major,
                minor,
            } => p(center) && v(major) && v(minor),
            Self::Ball { center, radius } => p(center) && radius.is_finite() && radius >= 0.0,
            Self::Torus {
                center,
                axis,
                major,
                minor,
            } => {
                p(center)
                    && v(axis)
                    && major.is_finite()
                    && minor.is_finite()
                    && major >= 0.0
                    && minor >= 0.0
            }
        }
    }
}

/// A bound of one operand: atoms whose convex hull contains its material,
/// and the directions and centres the direction search starts from.
#[derive(Debug, Default)]
pub(super) struct Hull {
    pub(super) atoms: Vec<Atom>,
    /// Planar face normals and carrier axes.
    directions: Vec<Vec3>,
    /// Centres of circles, spheres and tori.
    centers: Vec<Point3>,
    /// Cone carriers `(apex, axis, half angle from the radial plane)`.
    cones: Vec<(Point3, Vec3, f64)>,
    /// How far the operand's material may lie outside the atoms' hull: the
    /// largest stated vertex or edge tolerance, or measured distance of a
    /// face's stored boundary from its carrier (see [`Hull::of`]).
    uncertainty: f64,
    /// The measured part of `uncertainty`: how far the stored boundary lies
    /// from its carriers (vertices, circles and plane junctions), without
    /// the tolerances the entities state.
    pub(super) measured: f64,
    /// A bound on the world magnitudes `measured` was read at (carrier
    /// scales plus the L1 magnitudes and radii of the atoms): its rounding
    /// is at most `ROUNDING` times this.
    world: f64,
}

fn push_unique<T: PartialEq>(items: &mut Vec<T>, item: T, cap: usize) {
    if items.len() < cap && !items.contains(&item) {
        items.push(item);
    }
}

impl Hull {
    /// Read a solid's boundary. `None` for an empty solid, a NURBS face, an
    /// unbounded conic edge, non-finite data (a tolerance included) or too
    /// large a boundary.
    ///
    /// Why the atoms bound the material: the material lies in the convex
    /// hull of its boundary. A planar face reaches its extremes along any
    /// direction (and its greatest distance from a line or a point, both
    /// convex) on its edges. So does a cylinder face, whose rulings meet the
    /// compact face in segments ending on its edges, and a cone face, whose
    /// generators end on its edges or at the apex (kept as a point). Sphere
    /// and torus faces are bounded by their whole carriers. Each edge lies on
    /// its whole circle or ellipse, between its vertices on a line, or in
    /// the hull of its control points (positive weights).
    ///
    /// The stored boundary is only known to its tolerances: a vertex may be
    /// anywhere in its ball, an edge anywhere in its tube, and a face's true
    /// boundary lies on its carrier, so as far from the stored atoms as they
    /// are from it. The material therefore lies within `uncertainty` of the
    /// atoms' hull: the largest stated vertex or edge tolerance, and the
    /// largest measured deviation of its vertices and circles (also
    /// ellipses and spline control points on planes) from its carrier.
    /// On cylinder and cone walls only lines and circles qualify.
    pub(super) fn of(topo: &Topology, solid: SolidId) -> Option<Self> {
        Self::of_boundary(
            topo,
            &remus_topology::explorer::solid_faces(topo, solid).ok()?,
            &remus_topology::explorer::solid_vertices(topo, solid).ok()?,
            &remus_topology::explorer::solid_edges(topo, solid).ok()?,
        )
    }

    /// [`Hull::of`] for one face: what holds the face, not the material. Its
    /// `measured` leaves out the solid's plane junctions.
    pub(super) fn of_face(topo: &Topology, face: remus_topology::face::FaceId) -> Option<Self> {
        let edges = remus_topology::explorer::face_edges(topo, face).ok()?;
        let mut vertices = Vec::with_capacity(edges.len());
        for &edge in &edges {
            vertices.push(topo.edge(edge).ok()?.start());
            vertices.push(topo.edge(edge).ok()?.end());
        }
        Self::of_boundary(topo, &[face], &vertices, &edges)
    }

    fn of_boundary(
        topo: &Topology,
        faces: &[remus_topology::face::FaceId],
        vertices: &[remus_topology::vertex::VertexId],
        edges: &[remus_topology::edge::EdgeId],
    ) -> Option<Self> {
        if faces.is_empty() {
            return None;
        }
        let mut hull = Self::default();
        let mut uses = Vec::new();
        for &fid in faces {
            let face = topo.face(fid).ok()?;
            let surface = face.surface();
            match surface {
                FaceSurface::Plane { normal, .. } => {
                    push_unique(&mut hull.directions, *normal, MAX_CANDIDATE_SOURCES);
                }
                FaceSurface::Cylinder(cylinder) => {
                    push_unique(&mut hull.directions, cylinder.axis(), MAX_CANDIDATE_SOURCES);
                }
                FaceSurface::Cone(cone) => {
                    if cone_face_reaches_apex(topo, fid, cone) {
                        hull.atoms.push(Atom::Point(cone.apex()));
                    }
                    push_unique(&mut hull.directions, cone.axis(), MAX_CANDIDATE_SOURCES);
                    push_unique(
                        &mut hull.cones,
                        (cone.apex(), cone.axis(), cone.half_angle()),
                        MAX_CANDIDATE_SOURCES,
                    );
                }
                FaceSurface::Sphere(sphere) => {
                    hull.atoms.push(Atom::Ball {
                        center: sphere.center(),
                        radius: sphere.radius(),
                    });
                    push_unique(&mut hull.centers, sphere.center(), MAX_CANDIDATE_SOURCES);
                }
                FaceSurface::Torus(torus) => {
                    hull.atoms.push(Atom::Torus {
                        center: torus.center(),
                        axis: torus.z_axis(),
                        major: torus.major_radius(),
                        minor: torus.minor_radius(),
                    });
                    push_unique(&mut hull.directions, torus.z_axis(), MAX_CANDIDATE_SOURCES);
                    push_unique(&mut hull.centers, torus.center(), MAX_CANDIDATE_SOURCES);
                }
                FaceSurface::Nurbs(_) => return None,
            }
            widen(
                &mut hull.measured,
                face_deviation(topo, fid, surface, &mut uses)?,
            )?;
            if let Some(scale) = carrier_scale(surface) {
                widen(&mut hull.world, scale)?;
            }
            if hull.atoms.len() > MAX_ATOMS {
                return None;
            }
        }
        plane_junctions(&mut uses, &mut hull.measured)?;
        widen(&mut hull.uncertainty, hull.measured)?;
        // Each vertex once (an edge list names every vertex at least twice).
        for &vid in vertices {
            let vertex = topo.vertex(vid).ok()?;
            hull.atoms.push(Atom::Point(vertex.point()));
            widen(&mut hull.uncertainty, vertex.tolerance())?;
            if hull.atoms.len() > MAX_ATOMS {
                return None;
            }
        }
        for &eid in edges {
            let edge = topo.edge(eid).ok()?;
            if let Some(tolerance) = edge.tolerance() {
                widen(&mut hull.uncertainty, tolerance)?;
            }
            match edge.curve() {
                EdgeCurve::Line => {}
                EdgeCurve::Circle(circle) => {
                    hull.atoms.push(Atom::Circle {
                        center: circle.center(),
                        axis: circle.normal(),
                        radius: circle.radius(),
                    });
                    push_unique(&mut hull.directions, circle.normal(), MAX_CANDIDATE_SOURCES);
                    push_unique(&mut hull.centers, circle.center(), MAX_CANDIDATE_SOURCES);
                }
                EdgeCurve::Ellipse(ellipse) => {
                    hull.atoms.push(Atom::Ellipse {
                        center: ellipse.center(),
                        major: ellipse.u_axis() * ellipse.semi_major(),
                        minor: ellipse.v_axis() * ellipse.semi_minor(),
                    });
                    push_unique(
                        &mut hull.directions,
                        ellipse.normal(),
                        MAX_CANDIDATE_SOURCES,
                    );
                    push_unique(&mut hull.centers, ellipse.center(), MAX_CANDIDATE_SOURCES);
                }
                EdgeCurve::NurbsCurve(curve) => {
                    // The control points bound the curve over its domain
                    // only: a stored trim must be an authoritative part of
                    // it (positive weights, as the convex hull property
                    // needs).
                    if edge.trim().is_some() && edge.strict_domain().is_err() {
                        return None;
                    }
                    if !curve.weights().iter().all(|w| w.is_finite() && *w > 0.0) {
                        return None;
                    }
                    hull.atoms
                        .extend(curve.control_points().iter().copied().map(Atom::Point));
                }
                EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => return None,
            }
            if hull.atoms.len() > MAX_ATOMS {
                return None;
            }
        }
        let reach = hull.atoms.iter().map(Atom::world).fold(0.0, f64::max);
        let carriers = hull.world;
        widen(&mut hull.world, carriers + reach)?;
        // Atoms are not deduplicated: a repeated one costs a reading, never
        // a wrong bound, where a search for repeats would cost the square
        // of the boundary.
        if !hull.atoms.iter().all(Atom::is_finite)
            || hull
                .directions
                .iter()
                .any(|d| !(d.x().is_finite() && d.y().is_finite() && d.z().is_finite()))
        {
            return None;
        }
        (!hull.atoms.is_empty()).then_some(hull)
    }

    pub(super) fn support(&self, n: Vec3, o: Point3) -> f64 {
        self.atoms
            .iter()
            .map(|atom| atom.support(n, o))
            .fold(f64::NEG_INFINITY, f64::max)
    }

    fn support_point(&self, n: Vec3, o: Point3) -> Point3 {
        let mut best = (f64::NEG_INFINITY, o);
        for atom in &self.atoms {
            let value = atom.support(n, o);
            if value > best.0 {
                best = (value, atom.support_point(n));
            }
        }
        best.1
    }

    pub(super) fn extent(&self, o: Point3) -> f64 {
        self.atoms
            .iter()
            .map(|atom| atom.extent(o))
            .fold(0.0, f64::max)
    }

    pub(super) fn reach_from_line(&self, o: Point3, k: Vec3) -> f64 {
        self.atoms
            .iter()
            .map(|atom| atom.reach_from_line(o, k))
            .fold(0.0, f64::max)
    }

    pub(super) fn reach_from_point(&self, s: Point3) -> f64 {
        self.atoms
            .iter()
            .map(|atom| atom.reach_from_point(s))
            .fold(0.0, f64::max)
    }

    /// Middle of the atoms' centres and points: a local origin.
    pub(super) fn middle(&self) -> Point3 {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for atom in &self.atoms {
            let p = match *atom {
                Atom::Point(p) => p,
                Atom::Circle { center, .. }
                | Atom::Ellipse { center, .. }
                | Atom::Ball { center, .. }
                | Atom::Torus { center, .. } => center,
            };
            for (i, c) in [p.x(), p.y(), p.z()].into_iter().enumerate() {
                lo[i] = lo[i].min(c);
                hi[i] = hi[i].max(c);
            }
        }
        Point3::new(
            0.5 * lo[0] + 0.5 * hi[0],
            0.5 * lo[1] + 0.5 * hi[1],
            0.5 * lo[2] + 0.5 * hi[2],
        )
    }
}

/// Whether a cone face may hold its carrier's apex, so its generators may end
/// there rather than on its edges. `false` only when the face's boundary,
/// read exactly (generators and circles about the axis), lies on one nappe
/// clear of the apex and winds round the axis zero times: on the nappe less
/// its apex, a boundary that does not wind round the apex bounds a region
/// without it. A boundary that winds round it (a pointed cone's base) or
/// anything else read keeps the apex.
pub(in crate::boolean) fn cone_face_reaches_apex(
    topo: &Topology,
    face: remus_topology::face::FaceId,
    cone: &remus_math::surfaces::ConicalSurface,
) -> bool {
    let apex = cone.apex();
    let Ok(k) = cone.axis().normalize() else {
        return true;
    };
    let (x_axis, y_axis) = (cone.x_axis(), cone.y_axis());
    let angle = |p: Point3| {
        let d = p - apex;
        d.dot(y_axis).atan2(d.dot(x_axis))
    };
    let Ok(wires) = remus_topology::explorer::face_wires(topo, face) else {
        return true;
    };
    let mut nappe = 0.0_f64;
    let mut sweep = 0.0_f64;
    for wid in wires {
        let Ok(wire) = topo.wire(wid) else {
            return true;
        };
        for oe in wire.edges() {
            let Ok(edge) = topo.edge(oe.edge()) else {
                return true;
            };
            let (Ok(v0), Ok(v1)) = (topo.vertex(edge.start()), topo.vertex(edge.end())) else {
                return true;
            };
            let (p0, p1) = (v0.point(), v1.point());
            for p in [p0, p1] {
                let d = p - apex;
                let height = d.dot(k);
                // A vertex at (or across) the apex: keep the apex.
                if !above(across(d, k), 1e-9 * d.length()) || height * nappe < 0.0 || height == 0.0
                {
                    return true;
                }
                nappe = height;
            }
            let along = match edge.curve() {
                EdgeCurve::Line => {
                    let delta = (angle(p1) - angle(p0) + std::f64::consts::PI)
                        .rem_euclid(std::f64::consts::TAU)
                        - std::f64::consts::PI;
                    // A generator keeps its angle; anything turning far is
                    // not read.
                    if delta.abs() > std::f64::consts::FRAC_PI_2 {
                        return true;
                    }
                    delta
                }
                EdgeCurve::Circle(circle) => {
                    let off_axis = across(circle.center() - apex, k);
                    let tilt = circle.normal().cross(k).length();
                    if !(off_axis <= 1e-9 * circle.radius() && tilt <= 1e-9) {
                        return true;
                    }
                    let Ok((t0, t1)) = edge.strict_domain() else {
                        return true;
                    };
                    let span = t1 - t0;
                    if !(span.is_finite()
                        && span > 0.0
                        && span <= std::f64::consts::TAU * (1.0 + 1e-12))
                    {
                        return true;
                    }
                    span * circle.normal().dot(k).signum()
                }
                EdgeCurve::Ellipse(_)
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => return true,
            };
            sweep += if oe.is_forward() { along } else { -along };
        }
    }
    // The boundary winds round the axis once about a face holding the apex,
    // and not at all about one that stops short of it (a frustum's side).
    let turns = sweep / std::f64::consts::TAU;
    turns.abs() >= 1e-6
}

/// How far past its atoms' hull a solid's material may reach: what its
/// boundary was measured to be off its carriers, or how far the corners of
/// those lie from the stored ones where a wall meets a plane or another wall
/// at an angle, whichever is more; `None` when nothing bounds the corners
/// (see [`junction`](super::junction)).
///
/// Corners are read whatever the size of the deviation: one no larger than
/// the rounding of the world coordinates moves a flat enough corner past any
/// tolerance. Planes' corners are in [`Hull::measured`] already. Of spheres
/// and tori the hull holds the whole carrier, and with it their corners.
fn widening(topo: &Topology, solid: SolidId, hull: &Hull) -> Option<f64> {
    let reach = 2.0 * hull.extent(hull.middle());
    let corners = super::junction::charge_walls(topo, solid, reach, hull.measured)?;
    Some(corners.max(hull.measured))
}

/// Whether `a` and `b` are certified apart by more than `margin` (the
/// caller's linear tolerance) plus both operands' boundary uncertainty, so
/// their regularized intersection is empty. Never for operands that touch
/// or come within that clearance: those keep the caller's own path.
pub(in crate::boolean) fn interiors_disjoint(
    topo: &Topology,
    a: SolidId,
    b: SolidId,
    margin: f64,
) -> bool {
    if a == b || !(margin.is_finite() && margin >= 0.0) {
        return false;
    }
    let (Some(hull_a), Some(hull_b)) = (Hull::of(topo, a), Hull::of(topo, b)) else {
        return false;
    };
    let clearance = margin + hull_a.uncertainty + hull_b.uncertainty;
    let pair = [(a, &hull_a), (b, &hull_b)];
    // The corners last: most operands are not apart to begin with.
    clearance.is_finite()
        && holds_apart(topo, pair, clearance)
        && widening(topo, a, &hull_a)
            .zip(widening(topo, b, &hull_b))
            .is_some_and(|(in_a, in_b)| {
                let wider = margin + hull_a.uncertainty.max(in_a) + hull_b.uncertainty.max(in_b);
                wider <= clearance || holds_apart(topo, pair, wider)
            })
}

/// Whether a plane, a torus's hole or a spherical cavity holds the operands
/// apart by more than `clearance`.
fn holds_apart(
    topo: &Topology,
    [(a, hull_a), (b, hull_b)]: [(SolidId, &Hull); 2],
    clearance: f64,
) -> bool {
    let ways = [(a, hull_b), (b, hull_a)];
    separated_by_a_plane(hull_a, hull_b, clearance)
        || ways
            .into_iter()
            .any(|(body, other)| clear_of_torus(topo, body, other, clearance))
        || ways
            .into_iter()
            .any(|(body, other)| inside_a_spherical_cavity(topo, body, other, clearance))
}

/// Whether the interiors of `a` and `b` are certified to meet by no more
/// than the rounding of the reading: the same certificates as
/// [`interiors_disjoint`], with the gap allowed down to minus that rounding
/// rather than past a positive margin, so operands that touch at a point,
/// along a line or across a face, as stored, are read as having disjoint
/// interiors. The rounding allowed is `ROUNDING` times the configuration's
/// extent and its distance from the world origin, which bounds how far
/// placing the operands rounded a contact into them. The stored boundaries
/// are charged their measured deviation from their carriers, or how far that
/// moves the corners of those (see [`widening`]), but not the tolerances
/// their entities state: a stated tolerance permits a contact to be read
/// within it, it does not move the carriers. Shared material past the rounding allowed, which
/// is at most `envelope` (a slab `5e-9` deep on a unit part at the origin, a
/// ball sunk `1e-6` into a box), is never
/// certified, and nothing is where the rounding allowed passes
/// `envelope` (a configuration so far from the origin that its coordinates'
/// spacing hides material the caller's tolerance must see).
pub(in crate::boolean) fn interiors_meet_within_rounding(
    topo: &Topology,
    a: SolidId,
    b: SolidId,
    envelope: f64,
) -> bool {
    if a == b || !(envelope.is_finite() && envelope >= 0.0) {
        return false;
    }
    let (Some(hull_a), Some(hull_b)) = (Hull::of(topo, a), Hull::of(topo, b)) else {
        return false;
    };
    let o = hull_a.middle();
    let allowance = ROUNDING * (hull_a.extent(o) + hull_b.extent(o) + magnitude(o));
    // Each certificate takes its own rounding off the gap, and each measured
    // deviation carries the rounding of its own reading: allow both back
    // once more as the contact's own.
    let permitted = ROUNDING * (hull_a.world + hull_b.world) + 2.0 * allowance;
    let clearance = hull_a.measured + hull_b.measured - permitted;
    if !(clearance.is_finite() && permitted <= envelope) {
        return false;
    }
    let pair = [(a, &hull_a), (b, &hull_b)];
    // The corners last: most operands are not apart to begin with.
    holds_apart(topo, pair, clearance)
        && widening(topo, a, &hull_a)
            .zip(widening(topo, b, &hull_b))
            .is_some_and(|(in_a, in_b)| {
                let wider = in_a + in_b - permitted;
                wider <= clearance || holds_apart(topo, pair, wider)
            })
}

/// Whether `a` is certified to lie inside `b`, but for the rounding of the
/// reading, where `b` is a convex polyhedron: one shell of planar faces,
/// every atom of its boundary on the inner side of every face's plane
/// (within the rounding and its measured deviation), so its material is
/// exactly the intersection of those half-spaces. A closed solid whose
/// boundary lies in that convex set and on its planes is the whole set.
/// `a`'s hull, widened by its measured deviation or how far that moves the
/// corners of its carriers (see [`widening`]), must then reach past no plane
/// by more than the rounding, and that rounding must stay within `envelope`. A ball touching a box face from inside is certified; one
/// poking `5e-9` out of it is not, nor a box poking `1e-6` out of another
/// `10¹⁰` from the origin, where the rounding passes the envelope.
pub(in crate::boolean) fn inside_within_rounding(
    topo: &Topology,
    a: SolidId,
    b: SolidId,
    envelope: f64,
) -> bool {
    if a == b || !(envelope.is_finite() && envelope >= 0.0) {
        return false;
    }
    let Ok(solid) = topo.solid(b) else {
        return false;
    };
    if !solid.inner_shells().is_empty() {
        return false;
    }
    let Ok(faces) = remus_topology::explorer::solid_faces(topo, b) else {
        return false;
    };
    let mut planes: Vec<(Vec3, f64)> = Vec::new();
    for fid in faces {
        let Ok(face) = topo.face(fid) else {
            return false;
        };
        let FaceSurface::Plane { normal, d } = face.surface() else {
            return false;
        };
        // The outward plane: `b`'s material lies where `n · x <= d`.
        let plane = if face.is_reversed() {
            (-*normal, -*d)
        } else {
            (*normal, *d)
        };
        if !planes.contains(&plane) {
            // A plane left out would widen the half-space intersection past
            // `b`: refuse rather than read fewer planes.
            if planes.len() >= MAX_ATOMS {
                return false;
            }
            planes.push(plane);
        }
    }
    let (Some(hull_a), Some(hull_b)) = (Hull::of(topo, a), Hull::of(topo, b)) else {
        return false;
    };
    let o = hull_b.middle();
    let rounding = ROUNDING * (hull_a.extent(o) + hull_b.extent(o) + magnitude(o));
    if planes.is_empty() || !(rounding.is_finite() && 2.0 * rounding <= envelope) {
        return false;
    }
    let origin = Point3::new(0.0, 0.0, 0.0);
    let holds = |widened: f64| {
        planes.iter().all(|&(n, d)| {
            let length = n.length();
            if !(length.is_finite() && (0.5..=2.0).contains(&length)) {
                return false;
            }
            // The plane's offset from the local origin.
            let c = d - n.dot(o - origin);
            let reach = rounding + ROUNDING * d.abs();
            // Each plane's allowance, as a distance, stays within the envelope.
            if reach.is_nan() || reach > envelope * length {
                return false;
            }
            // `b`'s whole boundary on the face's inner side, within the
            // rounding and its own deviation of the plane; and `b` not flat
            // along `n` within that band, where the face's orientation alone
            // would decide which side is material.
            let within_b = reach + hull_b.measured * length;
            if !(hull_b.support(n, o) - c <= within_b && hull_b.support(-n, o) + c > within_b) {
                return false;
            }
            let past = (hull_a.support(n, o) - c) / length;
            past.is_finite() && past + widened <= reach / length
        })
    };
    // The corners last: most operands do not lie inside to begin with.
    holds(hull_a.measured)
        && widening(topo, a, &hull_a)
            .is_some_and(|widened| widened <= hull_a.measured || holds(widened))
}

/// What a direction `n` proves beyond `clearance`: the gap
/// `−(h_A(n) + h_B(−n)) / |n|` less its rounding bound `rounding` and the
/// clearance. Positive only when the hulls, each widened by its
/// uncertainty, are apart by more than the caller's margin along `n`.
fn plane_gap(a: &Hull, b: &Hull, n: Vec3, o: Point3, rounding: f64, clearance: f64) -> Option<f64> {
    let length = n.length();
    if !(length.is_finite() && (0.5..=2.0).contains(&length)) {
        return None;
    }
    let gap = -(a.support(n, o) + b.support(-n, o)) / length;
    gap.is_finite().then_some(gap - rounding - clearance)
}

/// Directions worth trying: face normals and axes of both operands, their
/// cross products, centre-to-centre directions and their parts square to each
/// axis, and the normals of each cone along the meridian towards the other
/// operand's centres. Only the plane each one gives is ever certified, so the
/// list is a search heuristic, not part of the proof. At most `limit`.
fn candidate_directions(a: &Hull, b: &Hull, limit: usize) -> Vec<Vec3> {
    let mut out: Vec<Vec3> = Vec::new();
    let mut push = |v: Vec3| {
        if out.len() >= limit {
            return;
        }
        if let Ok(unit) = v.normalize() {
            out.push(unit);
            out.push(-unit);
        }
    };
    let center_a = a.middle();
    let center_b = b.middle();
    let centers = |hull: &Hull, middle: Point3| {
        let mut c = hull.centers.clone();
        c.push(middle);
        c
    };
    let centers_a = centers(a, center_a);
    let centers_b = centers(b, center_b);
    let axes: Vec<Vec3> = a.directions.iter().chain(&b.directions).copied().collect();
    for &d in &axes {
        push(d);
    }
    for &da in &a.directions {
        for &db in &b.directions {
            push(da.cross(db));
        }
    }
    for &ca in &centers_a {
        for &cb in &centers_b {
            let d = cb - ca;
            push(d);
            for &k in &axes {
                let k_len2 = k.length_squared();
                if k_len2 > 0.0 {
                    push(d - k * (d.dot(k) / k_len2));
                }
            }
        }
    }
    for (cones, others) in [(&a.cones, &centers_b), (&b.cones, &centers_a)] {
        for &(apex, axis, half_angle) in cones {
            let Ok(k) = axis.normalize() else { continue };
            for &s in others {
                let d = s - apex;
                let Ok(w) = (d - k * d.dot(k)).normalize() else {
                    continue;
                };
                let (sin, cos) = half_angle.sin_cos();
                push(w * sin - k * cos);
                push(w * sin + k * cos);
            }
        }
    }
    out
}

/// Turn the unit `n` by `angle` towards the unit `t` square to it.
fn turned(n: Vec3, t: Vec3, angle: f64) -> Vec3 {
    let (sin, cos) = angle.sin_cos();
    n * cos + t * sin
}

/// Pattern search for a better separating direction near `start`.
fn refine(gap: &impl Fn(Vec3) -> Option<f64>, start: Vec3, start_gap: f64) -> f64 {
    let mut n = start;
    let mut best = start_gap;
    let mut step = 0.05_f64;
    let mut evaluations = 0_usize;
    while step >= LEAST_STEP && evaluations < 2000 {
        let seed = if n.x().abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        let Ok(t1) = n.cross(seed).normalize() else {
            break;
        };
        let t2 = n.cross(t1);
        let half = std::f64::consts::FRAC_1_SQRT_2;
        let mut improved = false;
        for t in [
            t1,
            -t1,
            t2,
            -t2,
            (t1 + t2) * half,
            (t1 - t2) * half,
            (t2 - t1) * half,
            -(t1 + t2) * half,
        ] {
            let Ok(trial) = turned(n, t, step).normalize() else {
                continue;
            };
            evaluations += 1;
            if let Some(g) = gap(trial)
                && g > best
            {
                best = g;
                n = trial;
                improved = true;
                break;
            }
        }
        if !improved {
            step *= 0.5;
        }
    }
    best
}

/// The point of least length in the convex hull of `points` (at most four),
/// with the points its convex combination uses. Each subset's affine
/// projection of the origin is solved by Cramer's rule; the least among those
/// with no negative weight is the hull's least point.
fn least_point(points: &[Vec3]) -> Option<(Vec3, Vec<Vec3>)> {
    let count = points.len();
    let mut best: Option<(f64, Vec3, Vec<Vec3>)> = None;
    for mask in 1_usize..(1 << count) {
        let chosen: Vec<Vec3> = (0..count)
            .filter(|i| mask & (1 << i) != 0)
            .map(|i| points[i])
            .collect();
        let Some(weights) = affine_weights(&chosen) else {
            continue;
        };
        if weights.iter().any(|&w| w.is_nan() || w < 0.0) {
            continue;
        }
        let point = chosen
            .iter()
            .zip(&weights)
            .fold(Vec3::new(0.0, 0.0, 0.0), |sum, (&p, &w)| sum + p * w);
        let length2 = point.length_squared();
        if best.as_ref().is_none_or(|b| length2 < b.0) {
            let used = chosen
                .iter()
                .zip(&weights)
                .filter(|&(_, &w)| w > 0.0)
                .map(|(&p, _)| p)
                .collect();
            best = Some((length2, point, used));
        }
    }
    best.map(|(_, point, used)| (point, used))
}

/// The weights (summing to one) of the origin's projection onto the affine
/// hull of `points`, or `None` when the points are affinely dependent.
fn affine_weights(points: &[Vec3]) -> Option<Vec<f64>> {
    let p0 = points[0];
    let q: Vec<Vec3> = points[1..].iter().map(|&p| p - p0).collect();
    // Minimise |p0 + Σ μᵢ qᵢ|²: the Gram system G μ = −Qᵀ p0.
    let rhs: Vec<f64> = q.iter().map(|qi| -qi.dot(p0)).collect();
    let gram = |i: usize, j: usize| q[i].dot(q[j]);
    let mu: Vec<f64> = match q.len() {
        0 => Vec::new(),
        1 => {
            let g = gram(0, 0);
            if !above(g, 0.0) {
                return None;
            }
            vec![rhs[0] / g]
        }
        2 => {
            let (a, b, d) = (gram(0, 0), gram(0, 1), gram(1, 1));
            let det = a * d - b * b;
            if !above(det, f64::EPSILON * a * d) {
                return None;
            }
            vec![
                (d * rhs[0] - b * rhs[1]) / det,
                (a * rhs[1] - b * rhs[0]) / det,
            ]
        }
        3 => {
            let m = [
                [gram(0, 0), gram(0, 1), gram(0, 2)],
                [gram(1, 0), gram(1, 1), gram(1, 2)],
                [gram(2, 0), gram(2, 1), gram(2, 2)],
            ];
            let det3 = |m: [[f64; 3]; 3]| {
                m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
                    - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                    + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
            };
            let det = det3(m);
            if !above(det, f64::EPSILON * m[0][0] * m[1][1] * m[2][2]) {
                return None;
            }
            (0..3)
                .map(|column| {
                    let mut replaced = m;
                    for (row, value) in replaced.iter_mut().zip(&rhs) {
                        row[column] = *value;
                    }
                    det3(replaced) / det
                })
                .collect()
        }
        _ => return None,
    };
    let first = 1.0 - mu.iter().sum::<f64>();
    let weights: Vec<f64> = std::iter::once(first).chain(mu).collect();
    weights.iter().all(|w| w.is_finite()).then_some(weights)
}

/// What the distance iteration found.
enum Distance {
    /// A direction whose plane `gap` certifies.
    Separated,
    /// The origin inside a tetrahedron of difference points: the hulls
    /// overlap, or come within the difference points' rounding of it, and no
    /// plane clears a positive clearance past that rounding.
    Overlapping,
    /// Neither, within the steps or the budget.
    Unknown,
}

/// The Gilbert–Johnson–Keerthi distance iteration on the difference `B − A`
/// of the hulls, from `start`: a simplex of at most four points of the
/// difference (`difference(v)` is one extreme opposite `v`), its least point
/// the current estimate, and the point opposite that estimate added each
/// step. Each estimate's direction is tried as a separating plane; only the
/// plane, checked by `gap`, is the certificate, so the iteration's own
/// rounding never decides a separation. An origin enclosed in the difference
/// only ever declines.
fn distance_iteration(
    difference: &impl Fn(Vec3) -> Option<Vec3>,
    start: Vec3,
    gap: &impl Fn(Vec3) -> Option<f64>,
) -> Distance {
    let Some(mut x) = difference(start) else {
        return Distance::Unknown;
    };
    let mut simplex = vec![x];
    for _ in 0..DISTANCE_STEPS {
        let length2 = x.length_squared();
        if !length2.is_finite() || length2 == 0.0 {
            return Distance::Unknown;
        }
        match gap(x * (1.0 / length2.sqrt())) {
            Some(g) if g > 0.0 => return Distance::Separated,
            Some(_) => {}
            None => return Distance::Unknown,
        }
        let Some(w) = difference(x) else {
            return Distance::Unknown;
        };
        // `x · (x − w)` bounds how far the estimate is from the least point.
        if !above(x.dot(x - w), f64::EPSILON * length2) || simplex.len() >= 4 {
            return Distance::Unknown;
        }
        simplex.push(w);
        let Some((next, used)) = least_point(&simplex) else {
            return Distance::Unknown;
        };
        if used.len() == 4 {
            return Distance::Overlapping;
        }
        if !above(length2, next.length_squared()) {
            return Distance::Unknown;
        }
        x = next;
        simplex = used;
    }
    Distance::Unknown
}

/// A plane along which the operands' convex hulls, each widened by its
/// uncertainty, are apart by more than `clearance` less the uncertainties
/// (the caller's margin), after the evaluation's rounding is taken off.
pub(super) fn separated_by_a_plane(a: &Hull, b: &Hull, clearance: f64) -> bool {
    let o = a.middle();
    let o = Point3::new(
        0.5 * o.x() + 0.5 * b.middle().x(),
        0.5 * o.y() + 0.5 * b.middle().y(),
        0.5 * o.z() + 0.5 * b.middle().z(),
    );
    let rounding = ROUNDING * (a.extent(o) + b.extent(o));
    if !rounding.is_finite() {
        return false;
    }
    // Every reading of both hulls' support functions is charged to one
    // budget; past it, nothing more is read and nothing is certified.
    let cost = a.atoms.len() + b.atoms.len();
    let spent = Cell::new(0_usize);
    let charge = || {
        let total = spent.get() + cost;
        spent.set(total);
        total <= SUPPORT_BUDGET
    };
    let gap = |n: Vec3| {
        if charge() {
            plane_gap(a, b, n, o, rounding, clearance)
        } else {
            None
        }
    };
    let difference = |v: Vec3| charge().then(|| b.support_point(-v, o) - a.support_point(v, o));
    // The distance iteration first, from the centres' direction: it either
    // finds a plane, or encloses the origin in the hulls' difference (they
    // overlap, or come within its rounding of it: either way no plane can
    // clear the clearance), or leaves the question to the closed-form
    // directions.
    let start = b.middle() - a.middle();
    let start = if start.length_squared() > 0.0 {
        start
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    match distance_iteration(&difference, start, &gap) {
        Distance::Separated => return true,
        // Hulls that touch enclose the origin within the iteration's
        // rounding; only a positive clearance makes that conclusive.
        Distance::Overlapping if clearance >= 0.0 => return false,
        Distance::Overlapping | Distance::Unknown => {}
    }
    let mut scored: Vec<(f64, Vec3)> = Vec::new();
    for n in candidate_directions(a, b, SUPPORT_BUDGET / cost.max(1)) {
        match gap(n) {
            Some(g) if g > 0.0 => return true,
            Some(g) => scored.push((g, n)),
            None if spent.get() > SUPPORT_BUDGET => return false,
            None => {}
        }
    }
    scored.compact_sort_by(|x, y| y.0.total_cmp(&x.0));
    if let Some(&(_, best)) = scored.first()
        && matches!(
            distance_iteration(&difference, best, &gap),
            Distance::Separated
        )
    {
        return true;
    }
    scored
        .iter()
        .take(REFINED_STARTS)
        .any(|&(g, n)| refine(&gap, n, g) > 0.0)
}

/// The carrier `(centre, axis, major, minor)` of a body whose every face lies
/// on one torus. A bounded region whose boundary lies on a torus surface is
/// within the solid torus, so its material is within the tube radius of the
/// core circle.
fn torus_body(topo: &Topology, solid: SolidId) -> Option<(Point3, Vec3, f64, f64)> {
    let faces = remus_topology::explorer::solid_faces(topo, solid).ok()?;
    let mut carrier = None;
    for fid in faces {
        let FaceSurface::Torus(torus) = topo.face(fid).ok()?.surface() else {
            return None;
        };
        let this = (
            torus.center(),
            torus.z_axis(),
            torus.major_radius(),
            torus.minor_radius(),
        );
        match carrier {
            None => carrier = Some(this),
            Some(seen) if seen == this => {}
            Some(_) => return None,
        }
    }
    carrier
}

/// The other operand lies in the torus body's hole, or within a ball a tube
/// radius clear of its core circle, by more than `clearance` after the
/// rounding of the reading is taken off.
fn clear_of_torus(topo: &Topology, body: SolidId, other: &Hull, clearance: f64) -> bool {
    let Some((c, k, major, minor)) = torus_body(topo, body) else {
        return false;
    };
    let atom = Atom::Torus {
        center: c,
        axis: k,
        major,
        minor,
    };
    if !atom.is_finite() || minor > major {
        return false;
    }
    let k_len = k.length();
    if !(k_len > 0.5 && k_len < 2.0) {
        return false;
    }
    let rounding = ROUNDING * (other.extent(c) + major + minor);
    // The hole: every point of the other operand is nearer the axis than the
    // torus material comes to it, by more than the clearance.
    let hole = major - minor - other.reach_from_line(c, k) - rounding;
    if hole.is_finite() && hole > clearance {
        return true;
    }
    // A ball about one of the other operand's centres holding all of it,
    // a tube radius clear of the core circle.
    let mut centers = other.centers.clone();
    centers.push(other.middle());
    centers.into_iter().any(|s| {
        let reach = other.reach_from_point(s);
        let d = s - c;
        let height = d.dot(k) / k_len;
        let radial = across(d, k);
        let to_core = (radial - major).hypot(height);
        let rounding = ROUNDING * (d.length() + major + minor + reach);
        let gap = to_core - reach - minor - rounding;
        gap.is_finite() && gap > clearance
    })
}

/// The other operand lies wholly inside a spherical cavity of `body`.
///
/// The cavity's faces all lie on one sphere and face its centre (the void is
/// inside), and every other face's carrier is certified (its distance from
/// the centre, less its rounding) not to enter the open ball, so the open
/// ball holds no boundary of the body and is void throughout. The other
/// operand must lie within the ball by more than `clearance`, after the
/// rounding of its reach is taken off.
fn inside_a_spherical_cavity(topo: &Topology, body: SolidId, other: &Hull, clearance: f64) -> bool {
    let Ok(solid) = topo.solid(body) else {
        return false;
    };
    for &shell_id in solid.inner_shells() {
        let Ok(shell) = topo.shell(shell_id) else {
            return false;
        };
        let mut ball = None;
        let mut is_cavity = !shell.faces().is_empty();
        for &fid in shell.faces() {
            let Ok(face) = topo.face(fid) else {
                return false;
            };
            let FaceSurface::Sphere(sphere) = face.surface() else {
                is_cavity = false;
                break;
            };
            let this = (sphere.center(), sphere.radius());
            if !face.is_reversed() || ball.is_some_and(|seen| seen != this) {
                is_cavity = false;
                break;
            }
            ball = Some(this);
        }
        let (true, Some((center, radius))) = (is_cavity, ball) else {
            continue;
        };
        if !(Atom::Ball { center, radius }).is_finite() {
            continue;
        }
        let inside =
            radius - other.reach_from_point(center) - ROUNDING * (other.extent(center) + radius);
        if !(inside.is_finite() && inside > clearance) {
            continue;
        }
        let Ok(faces) = remus_topology::explorer::solid_faces(topo, body) else {
            return false;
        };
        // The carrier distances below are read about the world origin (a
        // plane's offset is stored there), so their rounding follows the
        // cavity's distance from it as well as the carriers' sizes.
        let walls_clear = faces.iter().all(|&fid| {
            if shell.faces().contains(&fid) {
                return true;
            }
            let Ok(face) = topo.face(fid) else {
                return false;
            };
            let surface = face.surface();
            match (distance_to_carrier(surface, center), carrier_scale(surface)) {
                (Some(distance), Some(scale)) => {
                    distance - ROUNDING * (magnitude(center) + radius + scale) >= radius
                }
                _ => false,
            }
        });
        if walls_clear {
            return true;
        }
    }
    false
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use super::{inside_within_rounding, interiors_disjoint};
    use crate::primitives::{make_box, make_cylinder, make_sphere, make_torus};
    use crate::transform::transform_solid;
    use remus_math::mat::Mat4;
    use remus_math::vec::Point3;
    use remus_topology::{SolidId, Topology};

    const TOL: f64 = 1e-7;

    /// The certificate in both operand orders.
    fn both(topo: &Topology, a: SolidId, b: SolidId) -> [bool; 2] {
        [
            interiors_disjoint(topo, a, b, TOL),
            interiors_disjoint(topo, b, a, TOL),
        ]
    }

    fn placed_box(topo: &mut Topology, size: [f64; 3], at: [f64; 3]) -> SolidId {
        let s = make_box(topo, size[0], size[1], size[2]).unwrap();
        transform_solid(topo, s, &Mat4::translation(at[0], at[1], at[2])).unwrap();
        s
    }

    fn place(topo: &mut Topology, solids: &[SolidId], m: &Mat4) {
        for &s in solids {
            transform_solid(topo, s, m).unwrap();
        }
    }

    /// The review's witness: a bar `2e7` long and a unit box sunk
    /// `1.2e-7` into its top. A rounding allowance of `32 ε` times the
    /// extent (about `1.4e-7` there) once certified this overlap empty;
    /// the rounding bound is now taken off the gap, never added to it.
    #[test]
    fn long_bar_overlap_below_the_rounding_scale_is_never_certified() {
        for (z, expect) in [
            (1.0 - 1.2e-7, false),
            (1.0 - f64::EPSILON, false),
            (1.0, false),
            (1.0 + f64::EPSILON, false),
            (1.0 + 2e-7, false),
            (1.0 + 1e-3, true),
        ] {
            for turn in [None, Some(Mat4::rotation_x(0.31) * Mat4::rotation_z(-0.47))] {
                let mut topo = Topology::new();
                let bar = placed_box(&mut topo, [2e7, 1.0, 1.0], [0.0, 0.0, 0.0]);
                let unit = placed_box(&mut topo, [1.0, 1.0, 1.0], [5.0, 0.0, z]);
                if let Some(m) = &turn {
                    place(&mut topo, &[bar, unit], m);
                }
                assert_eq!(
                    both(&topo, bar, unit),
                    [expect; 2],
                    "z {z}, turned {}",
                    turn.is_some()
                );
            }
        }
    }

    /// A box whose top vertices are stored `5e-5` below its top plane
    /// `z = 1`: its material reaches the plane, so a box from `1 − 2e-5`
    /// overlaps it, though the stored vertices leave a gap of `3e-5`.
    /// Whether the vertices state a `1e-4` tolerance or keep the default,
    /// the certificate widens the box by the larger of that and their
    /// measured distance from the plane: a box from `1 + 4e-5` is `9e-5`
    /// from the stored vertices, clear of the measured `5e-5` but not of
    /// the stated `1e-4`.
    #[test]
    fn loose_vertices_widen_their_operand() {
        for loosen in [true, false] {
            for (start, expect) in [
                (1.0 - 2e-5, false),
                (1.0 + 4e-5, !loosen),
                (1.0 + 2e-4, true),
            ] {
                let mut topo = Topology::new();
                let a = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
                for vid in remus_topology::explorer::solid_vertices(&topo, a).unwrap() {
                    let vertex = topo.vertex_mut(vid).unwrap();
                    let p = vertex.point();
                    if p.z() > 0.5 {
                        vertex.set_point(Point3::new(p.x(), p.y(), 1.0 - 5e-5));
                        if loosen {
                            vertex.set_tolerance(1e-4).unwrap();
                        }
                    }
                }
                let b = placed_box(&mut topo, [1.0, 1.0, 1.0], [0.2, 0.3, start]);
                assert_eq!(
                    both(&topo, a, b),
                    [expect; 2],
                    "start {start}, loosened {loosen}"
                );
            }
        }
    }

    /// An edge's own tolerance widens its operand too.
    #[test]
    fn a_loose_edge_widens_its_operand() {
        for (tolerance, expect) in [(None, true), (Some(1e-3), false)] {
            let mut topo = Topology::new();
            let a = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
            let edge = remus_topology::explorer::solid_edges(&topo, a).unwrap()[0];
            topo.edge_mut(edge)
                .unwrap()
                .set_tolerance(tolerance)
                .unwrap();
            let b = placed_box(&mut topo, [1.0, 1.0, 1.0], [0.0, 0.0, 1.0 + 5e-4]);
            assert_eq!(both(&topo, a, b), [expect; 2], "{tolerance:?}");
        }
    }

    /// A caller's margin that is not a finite non-negative length certifies
    /// nothing; a larger one than the gap declines.
    #[test]
    fn the_margin_must_be_a_length_and_is_honoured() {
        let mut topo = Topology::new();
        let a = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        let b = placed_box(&mut topo, [1.0, 1.0, 1.0], [0.0, 0.0, 1.001]);
        assert!(interiors_disjoint(&topo, a, b, TOL));
        for margin in [f64::NAN, -1e-7, f64::INFINITY, 2e-3] {
            assert!(!interiors_disjoint(&topo, a, b, margin), "{margin}");
            assert!(!interiors_disjoint(&topo, b, a, margin), "{margin}");
        }
        assert!(!interiors_disjoint(&topo, a, a, TOL));
    }

    /// A rod in a torus's hole and a ball on its axis touching the tube:
    /// certified only once clear of the tube by more than the clearance.
    #[test]
    fn torus_hole_and_ball_need_a_clear_gap() {
        let (major, minor) = (5.0, 1.5);
        for (shrink, expect) in [(1e-3, true), (1e-9, false), (0.0, false), (-1e-6, false)] {
            let mut topo = Topology::new();
            let torus = make_torus(&mut topo, major, minor, 32).unwrap();
            let rod = make_cylinder(&mut topo, major - minor - shrink, 6.0).unwrap();
            place(&mut topo, &[rod], &Mat4::translation(0.0, 0.0, -3.0));
            assert_eq!(both(&topo, torus, rod), [expect; 2], "rod shrunk {shrink}");
        }
        // Centre (0, 0, 3) is 5 from the core circle of radius 4.
        for (shrink, expect) in [(1e-3, true), (1e-9, false), (0.0, false), (-1e-6, false)] {
            let mut topo = Topology::new();
            let torus = make_torus(&mut topo, 4.0, 1.0, 32).unwrap();
            let ball = make_sphere(&mut topo, 4.0 - shrink, 32).unwrap();
            place(&mut topo, &[ball], &Mat4::translation(0.0, 0.0, 3.0));
            assert_eq!(
                both(&topo, torus, ball),
                [expect; 2],
                "ball shrunk {shrink}"
            );
        }
    }

    /// A ball in a spherical cavity: certified only when clear of the wall
    /// by more than the clearance.
    #[test]
    fn spherical_cavity_needs_a_clear_gap() {
        use crate::boolean::{BooleanOp, boolean_with_context};
        use remus_math::context::{FallbackPolicy, OperationContext};
        let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
        for (offset, expect) in [
            (0.0, true),
            (2.0 - 1e-3, true),
            (2.0 - 1e-9, false),
            (2.0, false),
            (2.0 + 1e-6, false),
        ] {
            let mut topo = Topology::new();
            let block = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
            let void = make_sphere(&mut topo, 3.0, 32).unwrap();
            place(&mut topo, &[void], &Mat4::translation(5.0, 5.0, 5.0));
            let hollow = boolean_with_context(&mut topo, BooleanOp::Cut, block, void, &ctx)
                .unwrap()
                .solid;
            let ball = make_sphere(&mut topo, 1.0, 32).unwrap();
            place(
                &mut topo,
                &[ball],
                &Mat4::translation(5.0 + offset, 5.0, 5.0),
            );
            assert_eq!(both(&topo, hollow, ball), [expect; 2], "offset {offset}");
        }
    }

    // Both circles pass through the original seam at x = 1. Their other
    // extrema move to x = -0.998, although the cylindrical wall still
    // reaches x = -1. No separating plane can rely on the seam alone.
    #[test]
    fn displaced_circular_rims_cannot_shrink_the_wall_extent() {
        use remus_math::curves::Circle3D;
        use remus_math::vec::Vec3;
        use remus_topology::edge::EdgeCurve;
        let mut topo = Topology::new();
        for rod in [
            make_cylinder(&mut topo, 1., 1.).unwrap(),
            crate::primitives::make_cone(&mut topo, 1., 0.8, 1.).unwrap(),
        ] {
            let mut moved = 0;
            for id in remus_topology::explorer::solid_edges(&topo, rod).unwrap() {
                let edge = topo.edge_mut(id).unwrap();
                let EdgeCurve::Circle(circle) = edge.curve() else {
                    continue;
                };
                let trim = edge.trim();
                let rim = Circle3D::with_axes(
                    circle.center() + Vec3::new(0.001, 0., 0.),
                    circle.normal(),
                    circle.radius() - 0.001,
                    circle.u_axis(),
                    circle.v_axis(),
                )
                .unwrap();
                edge.set_curve(EdgeCurve::Circle(rim));
                edge.set_trim(trim);
                moved += 1;
            }
            assert_eq!(moved, 2);
            for (x, apart) in [(-1.999, false), (-2.01, true)] {
                // The frustum also reaches past x = -0.999 at this height.
                let slab = placed_box(&mut topo, [1., 0.2, 0.001], [x, -0.1, 0.001]);
                assert_eq!(both(&topo, rod, slab), [apart; 2], "slab at {x}");
            }
            // Re-encode the displaced rims. Until we can bound their
            // full wall residual, leave these wires to the ordinary path.
            for spline in [false, true] {
                let mut copy = topo.clone();
                for id in remus_topology::explorer::solid_edges(&copy, rod).unwrap() {
                    let edge = copy.edge_mut(id).unwrap();
                    let EdgeCurve::Circle(c) = edge.curve() else {
                        continue;
                    };
                    let (curve, trim) = if spline {
                        let (a, b) = edge.trim().unwrap();
                        let curve = remus_geometry::convert::circle_to_nurbs(c, a, b).unwrap();
                        let domain = curve.domain();
                        (EdgeCurve::NurbsCurve(curve), Some(domain))
                    } else {
                        let ellipse = remus_math::curves::Ellipse3D::new_with_ref(
                            c.center(),
                            c.normal(),
                            c.radius(),
                            c.radius(),
                            c.u_axis(),
                        )
                        .unwrap();
                        (EdgeCurve::Ellipse(ellipse), edge.trim())
                    };
                    edge.set_curve(curve);
                    edge.set_trim(trim);
                }
                let slab = placed_box(&mut copy, [1., 0.2, 0.001], [-1.999, -0.1, 0.001]);
                assert_eq!(both(&copy, rod, slab), [false; 2], "spline={spline}");
                assert!(super::Hull::of(&copy, rod).is_none());
            }
        }
    }

    /// At a shallow plane/wall crossing a small wall residual can
    /// displace the ruling by far more than the vertex tolerance. The two
    /// trimmed cap arcs supply *whole* disks to every support test.
    #[test]
    fn shallow_trimmed_cylinder_keeps_the_full_rim_extents() {
        use crate::boolean::{BooleanOp, boolean};
        let mut topo = Topology::new();
        let cylinder = make_cylinder(&mut topo, 1., 2.).unwrap();
        let height: f64 = 0.999;
        let x = (1. - height * height).sqrt();
        let cut = placed_box(&mut topo, [4., 1., 4.], [-2., height, -1.]);
        let cap = boolean(&mut topo, BooleanOp::Intersect, cylinder, cut).unwrap();
        let mut moved = 0;
        for id in remus_topology::explorer::solid_vertices(&topo, cap).unwrap() {
            let vertex = topo.vertex_mut(id).unwrap();
            let p = vertex.point();
            if (p.x() - x).abs() < TOL && (p.y() - height).abs() < TOL {
                vertex.set_point(Point3::new(x - 1e-4, height, p.z()));
                vertex.set_tolerance(5e-6).unwrap();
                moved += 1;
            }
        }
        assert_eq!(moved, 2);
        let slab = placed_box(&mut topo, [1., 1., 1.], [x - 5e-5, 0.5, 0.5]);
        let hull = super::Hull::of(&topo, cap).unwrap();
        assert!(
            hull.atoms
                .iter()
                .any(|a| matches!(a, super::Atom::Circle { .. }))
        );
        assert_eq!(both(&topo, cap, slab), [false; 2]);
    }

    /// The convex-tool certificate's envelope: a sixteenth of `TOL`.
    const ENVELOPE: f64 = TOL / 16.0;

    /// Stores every face of `solid` the predicate picks as its reversed
    /// twin: the plane `(−n, −d)` with the face flagged reversed, the same
    /// material read the other way round.
    fn store_reversed(
        topo: &mut Topology,
        solid: SolidId,
        pick: impl Fn(remus_math::vec::Vec3) -> bool,
    ) {
        use remus_topology::face::FaceSurface;
        for fid in remus_topology::explorer::solid_faces(topo, solid).unwrap() {
            let FaceSurface::Plane { normal, d } = topo.face(fid).unwrap().surface().clone() else {
                panic!("a box has planar faces");
            };
            if !pick(normal) {
                continue;
            }
            let face = topo.face_mut(fid).unwrap();
            face.set_surface(FaceSurface::Plane {
                normal: -normal,
                d: -d,
            });
            face.set_reversed(true);
        }
    }

    /// A box inside a box, touching its wall from inside, and poking
    /// `1e-6` out of it, with the tool's faces stored as built or every one
    /// reversed: each face's material side is read from its orientation, so
    /// the answers are the same either way.
    #[test]
    fn convex_tool_reads_each_face_by_its_orientation() {
        for reversed in [false, true] {
            let mut topo = Topology::new();
            let tool = placed_box(&mut topo, [4.0; 3], [0.0; 3]);
            if reversed {
                store_reversed(&mut topo, tool, |_| true);
            }
            let inner = placed_box(&mut topo, [1.0; 3], [1.0; 3]);
            let touching = placed_box(&mut topo, [1.0; 3], [3.0, 1.0, 1.0]);
            let poking = placed_box(&mut topo, [1.0; 3], [3.0 + 1e-6, 1.0, 1.0]);
            assert!(inside_within_rounding(&topo, inner, tool, ENVELOPE));
            assert!(inside_within_rounding(&topo, touching, tool, ENVELOPE));
            assert!(!inside_within_rounding(&topo, poking, tool, ENVELOPE));
        }
    }

    /// The review's witness: a tool `1e-15` thick, flat within the
    /// rounding, its bottom face stored reversed. Reading the material side
    /// of each plane from where the tool lies once took the bottom face's
    /// material as `z ≤ 0`, so a unit box below the slab, outside it but
    /// for the shared face, was certified inside. A tool flat along a
    /// face's normal is now never read.
    #[test]
    fn a_tool_flat_within_the_rounding_is_never_read() {
        for reversed in [false, true] {
            let mut topo = Topology::new();
            let tool = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
            transform_solid(&mut topo, tool, &Mat4::scale(1.0, 1.0, 1e-15)).unwrap();
            if reversed {
                store_reversed(&mut topo, tool, |n| n.z() < -0.5);
            }
            let below = placed_box(&mut topo, [1.0; 3], [0.0, 0.0, -1.0]);
            assert!(
                !inside_within_rounding(&topo, below, tool, ENVELOPE),
                "reversed {reversed}"
            );
        }
    }

    /// Points spread over a sphere of radius 10 (a Fibonacci lattice).
    fn sphere_points(n: usize) -> Vec<Point3> {
        let golden = std::f64::consts::PI * (3.0 - 5.0_f64.sqrt());
        (0..n)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let (i, n) = (i as f64, n as f64);
                let z = 1.0 - 2.0 * (i + 0.5) / n;
                let r = (1.0 - z * z).sqrt();
                let a = golden * i;
                Point3::new(10.0 * r * a.cos(), 10.0 * r * a.sin(), 10.0 * z)
            })
            .collect()
    }

    /// The review's witness: a triangulated convex tool with more face
    /// planes than the certificate reads (2 100 vertices, about 4 200
    /// faces) once had its planes past the cap dropped, widening the
    /// half-space intersection past the tool. It is now refused, while a
    /// tool under the cap still certifies a box well inside it.
    #[test]
    fn a_tool_with_more_planes_than_the_cap_is_never_read() {
        for (points, expect) in [(400, true), (2100, false)] {
            let mut topo = Topology::new();
            let tool =
                crate::primitives::make_convex_hull(&mut topo, &sphere_points(points)).unwrap();
            let faces = remus_topology::explorer::solid_faces(&topo, tool)
                .unwrap()
                .len();
            assert_eq!(faces > super::MAX_ATOMS, !expect, "{faces} faces");
            let inner = placed_box(&mut topo, [1.0; 3], [-0.5; 3]);
            assert_eq!(
                inside_within_rounding(&topo, inner, tool, ENVELOPE),
                expect,
                "{points} points"
            );
        }
    }
}
