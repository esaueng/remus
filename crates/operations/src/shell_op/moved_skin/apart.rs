//! Proof that the skin of a moved cavity does not pass through itself.
//!
//! Every pair of its faces is searched, whatever their carriers. One face's
//! carrier is cut into cells of its own parameters, and a cell is done with
//! once one of these holds for all of it:
//!
//! - it lies off the other carrier: the signed distance to a carrier changes
//!   by no more than the step taken, and to second order by no more than its
//!   slope at the cell's centre and the curvatures of both carriers allow;
//! - it lies outside its own face, or what it could meet lies outside the
//!   other: no edge of the face reaches it, and its centre is outside;
//! - it lies within [`NEAR`] of a vertex or edge the two faces share.
//!
//! Any other cell is halved, down to a floor and within a budget, past which
//! the pair counts as crossing: what is not proven apart is refused. Edges
//! here are lines and circles, so distances to a trim are closed forms.

use std::f64::consts::TAU;

use remus_check::classify::{BodyShells, PreparedFaceTrim};
use remus_math::frame::Frame3;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;

use super::super::unsupported;
use super::{Side, TANGENT};
use crate::OperationsError;

/// Part of the thickness round a shared vertex or edge that is not searched:
/// there the two faces are as good as their tangent planes.
const NEAR: f64 = 1e-2;
/// Cells one cavity may take.
const MAX_CELLS: usize = 4_000_000;
/// Part of a carrier's radius within which a face's nearest edge tells its
/// inside from its outside.
const LOCAL: f64 = 0.4;

/// An edge of a face, run with the face on its left.
struct Bound {
    id: EdgeId,
    curve: Curve,
    ends: [Point3; 2],
    /// Whether the face runs it from `ends[1]` to `ends[0]`.
    back: bool,
}

enum Curve {
    Line,
    /// A circle's centre, axis, in-plane axes and radius, and the angles run.
    Arc {
        centre: Point3,
        axes: [Vec3; 3],
        radius: f64,
        from: f64,
        span: f64,
    },
}

impl Bound {
    /// The point of the edge nearest `p`, and the edge's direction there.
    fn nearest(&self, p: Point3) -> (Point3, Vec3) {
        let [a, b] = self.ends;
        let sign = if self.back { -1.0 } else { 1.0 };
        match &self.curve {
            Curve::Line => {
                let along = b - a;
                let t = (p - a).dot(along) / along.dot(along).max(f64::MIN_POSITIVE);
                (a + along * t.clamp(0.0, 1.0), along * sign)
            }
            Curve::Arc {
                centre,
                axes: [u, v, _],
                radius,
                from,
                span,
            } => {
                let out = p - *centre;
                let angle = out.dot(*v).atan2(out.dot(*u));
                let at = |t: f64| {
                    let (sin, cos) = t.sin_cos();
                    (
                        *centre + (*u * cos + *v * sin) * *radius,
                        (*v * cos - *u * sin) * (sign * span.signum()),
                    )
                };
                // How far past the start, the way the arc runs.
                let past = ((angle - from) * span.signum()).rem_euclid(TAU);
                if past <= span.abs() {
                    return at(angle);
                }
                let (start, end) = (at(*from), at(from + span));
                if (start.0 - p).length() <= (end.0 - p).length() {
                    start
                } else {
                    end
                }
            }
        }
    }
}

/// A face of the cavity: its carrier, read along the carrier's own normal,
/// its trim, and the parameters it lies within.
struct Patch<'a> {
    side: Side,
    bounds: Vec<Bound>,
    vertices: Vec<VertexId>,
    edges: Vec<EdgeId>,
    trim: PreparedFaceTrim<'a>,
    domain: [(f64, f64); 2],
    /// Axes a plane is measured along, and the point they start from.
    frame: (Point3, Vec3, Vec3),
}

/// A carrier's point at the centre of a cell, its derivatives there, and the
/// most each first and second derivative comes to over the cell.
struct Jet {
    at: Point3,
    d: [Vec3; 2],
    first: [f64; 2],
    second: [f64; 3],
}

impl<'a> Patch<'a> {
    fn new(
        topo: &'a Topology,
        body: &'a BodyShells,
        face: FaceId,
    ) -> Result<Self, OperationsError> {
        let data = topo.face(face)?;
        let side = Side::new(data.surface().clone(), false);
        let mut uses: Vec<Bound> = Vec::new();
        let (mut vertices, mut edges) = (Vec::new(), Vec::new());
        for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
            for use_ in topo.wire(wire)?.edges() {
                let id = use_.edge();
                let edge = topo.edge(id)?;
                vertices.extend([edge.start(), edge.end()]);
                if edges.contains(&id) {
                    // A seam, run both ways, bounds nothing.
                    uses.retain(|b| b.id != id);
                    continue;
                }
                edges.push(id);
                let ends = [
                    topo.vertex(edge.start())?.point(),
                    topo.vertex(edge.end())?.point(),
                ];
                let curve = match edge.curve() {
                    EdgeCurve::Line => Curve::Line,
                    EdgeCurve::Circle(c) => {
                        let (t0, t1) = crate::authoritative_edge_domain(edge, "cavity edge")?;
                        Curve::Arc {
                            centre: c.center(),
                            axes: [c.u_axis(), c.v_axis(), c.normal()],
                            radius: c.radius(),
                            from: t0,
                            span: t1 - t0,
                        }
                    }
                    EdgeCurve::Ellipse(_)
                    | EdgeCurve::NurbsCurve(_)
                    | EdgeCurve::Hyperbola(_)
                    | EdgeCurve::Parabola(_) => {
                        return Err(unsupported("an edge that is no line or circle"));
                    }
                };
                uses.push(Bound {
                    id,
                    curve,
                    ends,
                    back: !use_.is_forward(),
                });
            }
        }
        vertices.dedup();
        let origin = topo
            .vertex(*vertices.first().ok_or_else(|| unsupported("a bare face"))?)?
            .point();
        let axes = side.plane_axes()?;
        let mut patch = Self {
            side,
            bounds: uses,
            vertices,
            edges,
            trim: PreparedFaceTrim::of_body(topo, body, face)?,
            domain: [(0.0, TAU); 2],
            frame: (origin, axes[0], axes[1]),
        };
        patch.domain = patch.extent(topo)?;
        Ok(patch)
    }

    /// Parameters no point of the face lies outside.
    fn extent(&self, topo: &Topology) -> Result<[(f64, f64); 2], OperationsError> {
        // Every point of a face on a plane, cylinder or cone lies between
        // the extremes of its edges, along each of these.
        let mut along: [Option<(Point3, Vec3)>; 2] = [None, None];
        match &self.side.surface {
            FaceSurface::Plane { .. } => {
                let (o, u, v) = self.frame;
                along = [Some((o, u)), Some((o, v))];
            }
            FaceSurface::Cylinder(c) => along[1] = Some((c.origin(), c.axis())),
            FaceSurface::Cone(c) => along[1] = Some((c.apex(), c.axis())),
            FaceSurface::Sphere(_) | FaceSurface::Torus(_) => {}
            FaceSurface::Nurbs(_) => return Err(unsupported("a freeform face")),
        }
        let mut domain = [(0.0, TAU); 2];
        for (span, along) in domain.iter_mut().zip(along) {
            let Some((o, axis)) = along else { continue };
            let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
            let mut hold = |t: f64, by: f64| {
                low = low.min(t - by);
                high = high.max(t + by);
            };
            for &vertex in &self.vertices {
                hold((topo.vertex(vertex)?.point() - o).dot(axis), 0.0);
            }
            for bound in &self.bounds {
                if let Curve::Arc {
                    centre,
                    axes: [u, v, _],
                    radius,
                    ..
                } = &bound.curve
                {
                    let by = radius * u.dot(axis).hypot(v.dot(axis));
                    hold((*centre - o).dot(axis), by);
                }
            }
            let slack = 1e-9 * (high - low);
            *span = (low - slack, high + slack);
        }
        if let FaceSurface::Cone(c) = &self.side.surface {
            // Along the generators, from the apex.
            let rise = 1.0 / c.half_angle().sin();
            domain[1] = (domain[1].0.max(0.0) * rise, domain[1].1 * rise);
        }
        if let FaceSurface::Sphere(_) = &self.side.surface {
            domain[1] = (-0.25 * TAU, 0.25 * TAU);
        }
        Ok(domain)
    }

    fn jet(&self, [u, v]: [f64; 2], dv: f64) -> Result<Jet, OperationsError> {
        let (sin, cos) = u.sin_cos();
        let turn = |x: Vec3, y: Vec3| (x * cos + y * sin, y * cos - x * sin);
        Ok(match &self.side.surface {
            FaceSurface::Plane { .. } => {
                let (o, a, b) = self.frame;
                Jet {
                    at: o + a * u + b * v,
                    d: [a, b],
                    first: [1.0, 1.0],
                    second: [0.0; 3],
                }
            }
            FaceSurface::Cylinder(c) => {
                let (out, round) = turn(c.x_axis(), c.y_axis());
                let r = c.radius();
                Jet {
                    at: c.origin() + out * r + c.axis() * v,
                    d: [round * r, c.axis()],
                    first: [r, 1.0],
                    second: [r, 0.0, 0.0],
                }
            }
            FaceSurface::Cone(c) => {
                let (out, round) = turn(c.x_axis(), c.y_axis());
                let (rise, run) = c.half_angle().sin_cos();
                let r = (v + dv) * run;
                Jet {
                    at: c.apex() + (out * run + c.axis() * rise) * v,
                    d: [round * (v * run), out * run + c.axis() * rise],
                    first: [r, 1.0],
                    second: [r, run, 0.0],
                }
            }
            FaceSurface::Sphere(s) => {
                let (out, round) = turn(s.x_axis(), s.y_axis());
                let (up, level) = v.sin_cos();
                let r = s.radius();
                Jet {
                    at: s.center() + (out * level + s.z_axis() * up) * r,
                    d: [round * (r * level), (s.z_axis() * level - out * up) * r],
                    first: [r, r],
                    second: [r; 3],
                }
            }
            FaceSurface::Torus(t) => {
                let (out, round) = turn(t.x_axis(), t.y_axis());
                let (up, level) = v.sin_cos();
                let r = t.minor_radius();
                let ring = t.major_radius() + r;
                Jet {
                    at: t.center() + out * (t.major_radius() + r * level) + t.z_axis() * (r * up),
                    d: [
                        round * (t.major_radius() + r * level),
                        (t.z_axis() * level - out * up) * r,
                    ],
                    first: [ring, r],
                    second: [ring, r, r],
                }
            }
            FaceSurface::Nurbs(_) => return Err(unsupported("a freeform face")),
        })
    }

    /// Whether the face certainly holds nothing within `reach` of `p`, a
    /// point on its carrier.
    fn clear_of(&self, p: Point3, reach: f64) -> Result<bool, OperationsError> {
        let mut best: Option<(f64, Point3)> = None;
        for bound in &self.bounds {
            let (at, _) = bound.nearest(p);
            let far = (at - p).length();
            if far <= reach {
                return Ok(false);
            }
            if best.is_none_or(|(least, _)| far < least) {
                best = Some((far, at));
            }
        }
        // A face with no edge but a seam is its whole carrier.
        let Some((far, at)) = best else {
            return Ok(false);
        };
        // Within this the carrier's part of a ball round `p` is one piece.
        let local = LOCAL * self.side.bend(p);
        if reach > local {
            return Ok(false);
        }
        if far > local {
            return Ok(self.trim.contains(p).is_ok_and(|inside| !inside));
        }
        // Into the face, across every edge that comes this near at `at`.
        let (_, normal) = self.side.read(p)?;
        let mut into = Vec3::new(0.0, 0.0, 0.0);
        for bound in &self.bounds {
            let (near, along) = bound.nearest(p);
            if (near - at).length() <= 1e-6 * far {
                let across = normal.cross(along).normalize();
                into += across.map_err(|_| unsupported("an edge of no length"))?;
            }
        }
        Ok((p - at).dot(into) < -1e-3 * far)
    }
}

impl Side {
    /// Two axes across a plane's normal.
    fn plane_axes(&self) -> Result<[Vec3; 2], OperationsError> {
        let FaceSurface::Plane { normal, .. } = &self.surface else {
            return Ok([Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)]);
        };
        let frame = Frame3::from_normal(Point3::new(0.0, 0.0, 0.0), *normal)?;
        Ok([frame.x, frame.y])
    }

    /// The least distance from `p` to a point where the distance to the
    /// carrier has no gradient: its curvatures there are at most the inverse.
    fn bend(&self, p: Point3) -> f64 {
        let radial = |o: Point3, axis: Vec3| (p - o).cross(axis).length();
        match &self.surface {
            FaceSurface::Plane { .. } => f64::INFINITY,
            FaceSurface::Cylinder(c) => radial(c.origin(), c.axis()),
            FaceSurface::Cone(c) => radial(c.apex(), c.axis()),
            FaceSurface::Sphere(s) => (p - s.center()).length(),
            FaceSurface::Torus(t) => {
                let out = radial(t.center(), t.z_axis());
                let up = (p - t.center()).dot(t.z_axis());
                out.min((out - t.major_radius()).hypot(up))
            }
            FaceSurface::Nurbs(_) => 0.0,
        }
    }

    /// The direction and a point of the carrier's axis.
    fn axis(&self) -> Option<(Point3, Vec3)> {
        match &self.surface {
            FaceSurface::Cylinder(c) => Some((c.origin(), c.axis())),
            FaceSurface::Cone(c) => Some((c.apex(), c.axis())),
            FaceSurface::Torus(t) => Some((t.center(), t.z_axis())),
            FaceSurface::Plane { .. } | FaceSurface::Sphere(_) | FaceSurface::Nurbs(_) => None,
        }
    }
}

/// Whether two carriers meet nowhere but on the one line or circle that holds
/// the edge they share, through `at`.
fn meet_once(a: &Side, b: &Side, at: Point3) -> Result<bool, OperationsError> {
    use FaceSurface as S;

    let lin = Tolerance::new().linear;
    let tangent = || -> Result<bool, OperationsError> {
        Ok(a.read(at)?.1.cross(b.read(at)?.1).length() < TANGENT)
    };
    // Turned about one axis, or square to it, they meet where their sections
    // in a plane through it do.
    let square = |plane: &Vec3, other: &Side| {
        other
            .axis()
            .is_some_and(|(_, axis)| axis.cross(*plane).length() < 1e-9)
    };
    let coaxial = |a: &Side, b: &Side| {
        a.axis().zip(b.axis()).is_some_and(|((o, u), (p, v))| {
            u.cross(v).length() < 1e-9 && (p - o).cross(u).length() < lin
        })
    };
    let on_axis = |ball: Point3, other: &Side| {
        other
            .axis()
            .is_some_and(|(o, u)| (ball - o).cross(u).length() < lin)
    };
    Ok(match (&a.surface, &b.surface) {
        (S::Plane { .. }, S::Plane { .. } | S::Sphere(_))
        | (S::Sphere(_), S::Plane { .. } | S::Sphere(_)) => true,
        (S::Plane { normal, .. }, S::Cylinder(_) | S::Cone(_)) => square(normal, b) || tangent()?,
        (S::Cylinder(_) | S::Cone(_), S::Plane { normal, .. }) => square(normal, a) || tangent()?,
        (S::Plane { normal, .. }, S::Torus(_)) => square(normal, b) && tangent()?,
        (S::Torus(_), S::Plane { normal, .. }) => square(normal, a) && tangent()?,
        (S::Cylinder(c), S::Cylinder(d)) => c.axis().cross(d.axis()).length() < 1e-9 && tangent()?,
        (S::Cone(_), S::Cone(_) | S::Cylinder(_)) | (S::Cylinder(_), S::Cone(_)) => coaxial(a, b),
        (S::Sphere(s), S::Cylinder(_) | S::Cone(_) | S::Torus(_)) => {
            on_axis(s.center(), b) && tangent()?
        }
        (S::Cylinder(_) | S::Cone(_) | S::Torus(_), S::Sphere(s)) => {
            on_axis(s.center(), a) && tangent()?
        }
        (S::Torus(_), S::Cylinder(_) | S::Cone(_) | S::Torus(_))
        | (S::Cylinder(_) | S::Cone(_), S::Torus(_)) => coaxial(a, b) && tangent()?,
        (S::Nurbs(_), _) | (_, S::Nurbs(_)) => false,
    })
}

/// Refuses a cavity two of whose faces are not proven to meet only where they
/// share an edge or a vertex.
pub(super) fn refuse_touching_skin(
    topo: &Topology,
    cavity: SolidId,
    thickness: f64,
) -> Result<(), OperationsError> {
    let body = BodyShells::of_solid(cavity);
    let patches = solid_faces(topo, cavity)?
        .into_iter()
        .map(|face| Patch::new(topo, &body, face))
        .collect::<Result<Vec<_>, _>>()?;
    let mut budget = MAX_CELLS;
    for (i, a) in patches.iter().enumerate() {
        for b in &patches[i + 1..] {
            if !apart(topo, a, b, NEAR * thickness, &mut budget)? {
                return Err(unsupported("cavity faces not proven clear of each other"));
            }
        }
    }
    Ok(())
}

fn apart(
    topo: &Topology,
    a: &Patch<'_>,
    b: &Patch<'_>,
    near: f64,
    budget: &mut usize,
) -> Result<bool, OperationsError> {
    let lin = Tolerance::new().linear;
    let mut hinges: Vec<&Bound> = Vec::new();
    for bound in a.bounds.iter().filter(|x| b.edges.contains(&x.id)) {
        let at = match &bound.curve {
            Curve::Line => bound.ends[0] + (bound.ends[1] - bound.ends[0]) * 0.5,
            Curve::Arc {
                centre,
                axes: [u, v, _],
                radius,
                from,
                span,
            } => {
                let (sin, cos) = span.mul_add(0.5, *from).sin_cos();
                *centre + (*u * cos + *v * sin) * *radius
            }
        };
        if meet_once(&a.side, &b.side, at)? {
            return Ok(true);
        }
        hinges.push(bound);
    }
    let mut corners = Vec::new();
    for vertex in a.vertices.iter().filter(|v| b.vertices.contains(v)) {
        corners.push(topo.vertex(*vertex)?.point());
    }

    let half = |(low, high): (f64, f64)| 0.5 * (high - low);
    let mut stack = vec![(
        a.domain.map(|(low, high)| f64::midpoint(low, high)),
        a.domain.map(half),
    )];
    while let Some((c, d)) = stack.pop() {
        if *budget == 0 {
            return Ok(false);
        }
        *budget -= 1;
        let jet = a.jet(c, d[1])?;
        let step = [jet.first[0] * d[0], jet.first[1] * d[1]];
        let reach = step[0] + step[1];
        let settled = 'cell: {
            let shared = |p: Point3| (p - jet.at).length() + reach <= near;
            if corners.iter().any(|&p| shared(p))
                || hinges.iter().any(|h| shared(h.nearest(jet.at).0))
            {
                break 'cell true;
            }
            // On the other carrier's axis there is no distance to read.
            let Ok((past, normal)) = b.side.read(jet.at) else {
                break 'cell false;
            };
            if past.abs() > reach + lin {
                break 'cell true;
            }
            let bend = b.side.bend(jet.at) - reach;
            if bend > 0.0 {
                let slope = normal.dot(jet.d[0]).abs() * d[0] + normal.dot(jet.d[1]).abs() * d[1];
                let [uu, uv, vv] = jet.second;
                let curve = reach * reach / bend
                    + uu * d[0] * d[0]
                    + 2.0 * uv * d[0] * d[1]
                    + vv * d[1] * d[1];
                if past.abs() > slope + 0.5 * curve + lin {
                    break 'cell true;
                }
            }
            a.clear_of(jet.at, reach + lin)?
                || b.clear_of(jet.at - normal * past, reach + past.abs() + lin)?
        };
        if settled {
            continue;
        }
        if reach <= lin {
            return Ok(false);
        }
        let k = usize::from(step[1] > step[0]);
        for sign in [-1.0, 1.0] {
            let (mut c, mut d) = (c, d);
            d[k] *= 0.5;
            c[k] += sign * d[k];
            stack.push((c, d));
        }
    }
    Ok(true)
}
