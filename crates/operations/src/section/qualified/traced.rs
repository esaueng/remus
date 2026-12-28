//! The general section of a solid with analytic faces, used where the
//! recognisers beside it decline.
//!
//! A node is a point where an edge crosses the plane. Every crossing is
//! isolated (`roots`), and the side of the plane each end vertex is on fixes
//! how many there are and which way each one goes. On every face the plane's
//! curve is known in closed form, as a torus chart, or as a spline wall's
//! profile moved along the wall (`branch`, `sweep`), and the face's nodes cut
//! it into stretches. A face lies on the left of its boundary, so whether an
//! edge rises or falls through the plane says which side of the node the face
//! is on; no angle is compared. Nodes along a curve
//! must alternate between entering and leaving. The two faces of an edge read
//! its node opposite ways, so the stretches close into loops by construction,
//! with the material on their left, and the area is the sum of the signed
//! loop areas.
//!
//! A closed curve that meets no edge is on its face or off it as a whole: the
//! boundary point nearest to a point of it tells, by the side it is seen from.
//!
//! A vertex on the plane within rounding counts as above it, and then as
//! below: the two limits of a cut moved off the vertex. They must give the
//! same section. Anything else is refused: a tangency, a curved edge or a
//! torn boundary in the plane, a carrier without a closed-form section.
//!
//! Near a tangency the least error in height moves the section far. Every
//! stretch is charged the height its carrier may be off, over the slope
//! between carrier and plane; an area or a deflection that cannot bear the
//! charge is refused.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use remus_math::surfaces::CylindricalSurface;
use remus_topology::edge::EdgeId;
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::WireId;

use super::{
    BodyClass, CompactSort, Cut, EdgeCurve, FaceId, FaceSurface, LoopOutline, Point3, Result,
    SolidId, TAU, Tolerance, Topology, Vec3, unsupported,
};

mod branch;
mod piece;
mod roots;
mod sweep;
#[cfg(test)]
mod tests;

use branch::Branch;
use piece::Seg;
use roots::{Crossings, Ends};
use sweep::Sweep;

/// The boundary samples read to place the stretches of one section.
const MAX_WORK: usize = 1 << 26;

/// The largest error of an answered area, over the area.
const AREA_ERROR: f64 = 1e-7;

/// The cutting plane, measured from a vertex of the body.
struct Plane {
    base: Point3,
    offset: f64,
    normal: Vec3,
    /// How far rounding moves a point placed on the body, and with it a
    /// height or a distance read there.
    noise: f64,
    /// How far rounding moves the plane's height at the body. Coordinates
    /// along the plane, however large, do not enter it.
    depth: f64,
    /// More than the distance between any two of the body's vertices.
    size: f64,
}

impl Plane {
    fn height(&self, p: Point3) -> f64 {
        self.offset + (p - self.base).dot(self.normal)
    }

    /// The band around zero in which the height of a carrier's own point is
    /// not certain, for a point that may lie far from the body.
    fn band_at(&self, p: Point3) -> f64 {
        4. * (self.noise + 4. * f64::EPSILON * (p - self.base).length())
    }

    /// How far rounding moves the plane against a carrier read from `p`. A
    /// far point counts whichever way it lies: a cone's angle rounds too, and
    /// moves its wall by the distance from the apex.
    fn blur_at(&self, p: Point3) -> f64 {
        self.depth + 4. * f64::EPSILON * (p - self.base).length()
    }
}

/// The size of the terms of `n · d`, which their sum rounds by.
fn terms(n: Vec3, d: [f64; 3]) -> f64 {
    n.0.into_iter().zip(d).map(|(n, d)| (n * d).abs()).sum()
}

/// Faces on one carrier with one outward side: a face split by a seam or an
/// imprint is one patch, and the edges inside it bound nothing.
struct Patch<'a> {
    /// The carrier as its first face stores it.
    stored: &'a FaceSurface,
    /// The same, a cylinder's origin moved along its axis to the face.
    surface: Cow<'a, FaceSurface>,
    /// What a spline carrier sweeps, if it is a straight sweep.
    wall: Option<Rc<Sweep>>,
    faces: Vec<FaceId>,
    /// Whether the material normal is opposite to the carrier's.
    reversed: bool,
    /// The nodes on it, and whether the section enters the patch there.
    nodes: Vec<(usize, bool)>,
}

struct Node {
    p: Point3,
    error: f64,
}

/// The height of every vertex, and the band around zero its rounding and its
/// edges' end gaps leave undecided.
type Heights = BTreeMap<VertexId, (f64, f64)>;

struct EdgeUse {
    patch: usize,
    /// Whether the patch's effective boundary runs along the edge.
    forward: bool,
}

/// What the uncertain heights of the carriers do to a section.
#[derive(Clone, Copy, Default)]
struct Drift {
    /// The area swept as every carrier moves against the plane by its blur,
    /// and every node by its error.
    area: f64,
    /// The farthest a point of the section moves.
    side: f64,
}

struct Piece<'a> {
    from: usize,
    to: usize,
    segs: Vec<Seg<'a>>,
}

/// A traced section: closed loops with the material on their left.
struct Traced<'a> {
    loops: Vec<Vec<Seg<'a>>>,
    normal: Vec3,
    /// The largest position error of a node.
    error: f64,
    noise: f64,
    drift: Drift,
}

fn distance_and_normal(surface: &FaceSurface, p: Point3) -> Option<(f64, Vec3)> {
    let (d, n) = match surface {
        FaceSurface::Plane { normal, d } => {
            let length = normal.length();
            let dot = (p - Point3::new(0., 0., 0.)).dot(*normal);
            ((dot - d) / length, *normal * (1. / length))
        }
        FaceSurface::Cylinder(s) => {
            let q = p - s.origin();
            let radial = q - s.axis() * q.dot(s.axis());
            let length = radial.length();
            (length - s.radius(), radial * (1. / length))
        }
        FaceSurface::Cone(s) => {
            let q = p - s.apex();
            let z = q.dot(s.axis());
            let radial = q - s.axis() * z;
            let length = radial.length();
            let (sin, cos) = s.half_angle().sin_cos();
            (
                length * sin - z.abs() * cos,
                radial * (sin / length) - s.axis() * (cos * z.signum()),
            )
        }
        FaceSurface::Sphere(s) => {
            let q = p - s.center();
            let length = q.length();
            (length - s.radius(), q * (1. / length))
        }
        FaceSurface::Torus(s) => {
            let q = p - s.center();
            let z = q.dot(s.z_axis());
            let radial = q - s.z_axis() * z;
            let length = radial.length();
            let spine = radial * (s.major_radius() / length);
            let tube = q - spine;
            let reach = tube.length();
            (reach - s.minor_radius(), tube * (1. / reach))
        }
        FaceSurface::Nurbs(_) => return None,
    };
    (d.is_finite() && n.0.into_iter().all(f64::is_finite)).then_some((d, n))
}

/// The least radius of curvature near a point of the carrier.
fn bend(surface: &FaceSurface, p: Point3) -> f64 {
    match surface {
        FaceSurface::Plane { .. } => f64::INFINITY,
        FaceSurface::Cylinder(s) => s.radius(),
        FaceSurface::Cone(s) => (p - s.apex()).cross(s.axis()).length(),
        FaceSurface::Sphere(s) => s.radius(),
        FaceSurface::Torus(s) => s
            .minor_radius()
            .min((s.major_radius() - s.minor_radius()).abs()),
        FaceSurface::Nurbs(_) => 0.,
    }
}

fn same_carrier(a: &FaceSurface, b: &FaceSurface) -> bool {
    let number = |a: f64, b: f64| a.to_bits() == b.to_bits();
    let point = |a: Point3, b: Point3| a.0.map(f64::to_bits) == b.0.map(f64::to_bits);
    let vector = |a: Vec3, b: Vec3| a.0.map(f64::to_bits) == b.0.map(f64::to_bits);
    match (a, b) {
        (FaceSurface::Plane { normal: m, d }, FaceSurface::Plane { normal: n, d: e }) => {
            vector(*m, *n) && number(*d, *e)
        }
        (FaceSurface::Cylinder(a), FaceSurface::Cylinder(b)) => {
            point(a.origin(), b.origin())
                && vector(a.axis(), b.axis())
                && number(a.radius(), b.radius())
        }
        (FaceSurface::Cone(a), FaceSurface::Cone(b)) => {
            point(a.apex(), b.apex())
                && vector(a.axis(), b.axis())
                && number(a.half_angle(), b.half_angle())
        }
        (FaceSurface::Sphere(a), FaceSurface::Sphere(b)) => {
            point(a.center(), b.center()) && number(a.radius(), b.radius())
        }
        (FaceSurface::Torus(a), FaceSurface::Torus(b)) => {
            point(a.center(), b.center())
                && vector(a.z_axis(), b.z_axis())
                && number(a.major_radius(), b.major_radius())
                && number(a.minor_radius(), b.minor_radius())
        }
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

/// A carrier read from beside its face. A cylinder's origin can be stored
/// anywhere along its axis, and every distance from there rounds by its size.
fn beside<'a>(
    topo: &Topology,
    wire: WireId,
    surface: &'a FaceSurface,
) -> Result<Cow<'a, FaceSurface>> {
    let FaceSurface::Cylinder(s) = surface else {
        return Ok(Cow::Borrowed(surface));
    };
    let Some(first) = topo.wire(wire)?.edges().first() else {
        return Err(unsupported("open section trim"));
    };
    let p = topo.vertex(topo.edge(first.edge())?.start())?.point();
    let near = CylindricalSurface::with_ref_dir(
        branch::axis_point(s, p),
        s.axis(),
        s.radius(),
        s.x_axis(),
    )?;
    Ok(Cow::Owned(FaceSurface::Cylinder(near)))
}

/// The body as the trace reads it: patches, the edges between them, and the
/// vertices with their heights.
struct Body<'a> {
    topo: &'a Topology,
    plane: Plane,
    patches: Vec<Patch<'a>>,
    edges: BTreeMap<EdgeId, [EdgeUse; 2]>,
    /// The edges inside a patch.
    seams: Vec<(EdgeId, usize)>,
    heights: Heights,
}

impl<'a> Body<'a> {
    fn read(cut: &Cut, topo: &'a Topology, solid: SolidId) -> Result<Self> {
        let body = topo.solid(solid)?;
        let mut patches: Vec<Patch<'a>> = Vec::new();
        let mut uses: BTreeMap<EdgeId, Vec<EdgeUse>> = BTreeMap::new();
        for shell in std::iter::once(body.outer_shell()).chain(body.inner_shells().iter().copied())
        {
            let shell = topo.shell(shell)?;
            if shell.body_class() != BodyClass::Solid {
                return Err(unsupported("section of an open shell"));
            }
            for &id in shell.faces() {
                let face = topo.face(id)?;
                let known = patches.iter().position(|p| {
                    p.reversed == face.is_reversed() && same_carrier(p.stored, face.surface())
                });
                let patch = if let Some(patch) = known {
                    patch
                } else {
                    let wall = match face.surface() {
                        FaceSurface::Nurbs(s) => Sweep::read(s).map(Rc::new),
                        FaceSurface::Plane { .. }
                        | FaceSurface::Cylinder(_)
                        | FaceSurface::Cone(_)
                        | FaceSurface::Sphere(_)
                        | FaceSurface::Torus(_) => None,
                    };
                    patches.push(Patch {
                        stored: face.surface(),
                        wall,
                        surface: beside(topo, face.outer_wire(), face.surface())?,
                        faces: Vec::new(),
                        reversed: face.is_reversed(),
                        nodes: Vec::new(),
                    });
                    patches.len() - 1
                };
                patches[patch].faces.push(id);
                for wire in
                    std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
                {
                    let wire = topo.wire(wire)?;
                    let edges = wire.edges();
                    if !wire.is_closed() || edges.is_empty() {
                        return Err(unsupported("open section trim"));
                    }
                    for (oe, next) in edges.iter().zip(edges.iter().cycle().skip(1)) {
                        if oe.oriented_end(topo.edge(oe.edge())?)
                            != next.oriented_start(topo.edge(next.edge())?)
                        {
                            return Err(unsupported("disconnected section trim"));
                        }
                        uses.entry(oe.edge()).or_default().push(EdgeUse {
                            patch,
                            forward: oe.is_forward() != face.is_reversed(),
                        });
                    }
                }
            }
        }
        let mut edges = BTreeMap::new();
        for (edge, uses) in uses {
            let Ok(pair) = <[EdgeUse; 2]>::try_from(uses) else {
                return Err(unsupported("section edge without two faces"));
            };
            if pair[0].forward == pair[1].forward {
                return Err(unsupported("section edge used one way twice"));
            }
            edges.insert(edge, pair);
        }
        let (plane, heights) = measure(cut, topo, &edges, &patches)?;
        let seams = edges
            .iter()
            .filter(|(_, pair)| pair[0].patch == pair[1].patch)
            .map(|(&edge, pair)| (edge, pair[0].patch))
            .collect();
        edges.retain(|_, pair| pair[0].patch != pair[1].patch);
        Ok(Self {
            topo,
            plane,
            patches,
            edges,
            seams,
            heights,
        })
    }

    /// The nodes of the cut that leaves vertices on the plane `above` it.
    fn nodes(&mut self, above: bool) -> Result<Vec<Node>> {
        for patch in &mut self.patches {
            patch.nodes.clear();
        }
        let mut nodes = Vec::new();
        for (&id, pair) in &self.edges {
            let edge = self.topo.edge(id)?;
            let ids = [edge.start(), edge.end()];
            let points = [
                self.topo.vertex(ids[0])?.point(),
                self.topo.vertex(ids[1])?.point(),
            ];
            let read = ids.map(|v| self.heights.get(&v).copied().unwrap_or((f64::NAN, 0.)));
            let on = read.map(|(h, band)| h.abs() <= band);
            let ends = Ends {
                above: [0, 1].map(|i| if on[i] { above } else { read[i].0 > 0. }),
                on,
                band: 2. * read[0].1.max(read[1].1),
            };
            let domain = edge
                .strict_domain()
                .map_err(|_| unsupported("section edge without a parameter range"))?;
            let height = |p: Point3| self.plane.height(p);
            let n = self.plane.normal;
            let found = match edge.curve() {
                EdgeCurve::Line => roots::line(read.map(|(h, _)| h), ends)?,
                EdgeCurve::Circle(c) => roots::conic(
                    height(c.center()),
                    c.u_axis().dot(n) * c.radius(),
                    c.v_axis().dot(n) * c.radius(),
                    domain,
                    ends,
                )?,
                EdgeCurve::Ellipse(c) => roots::conic(
                    height(c.center()),
                    c.u_axis().dot(n) * c.semi_major(),
                    c.v_axis().dot(n) * c.semi_minor(),
                    domain,
                    ends,
                )?,
                EdgeCurve::NurbsCurve(c) => roots::spline(c, domain, ends, height)?,
                EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
                    return Err(unsupported("unqualified section edge curve"));
                }
            };
            let Crossings { interior, ends } = found;
            let crossings = interior
                .into_iter()
                .map(|root| {
                    let p = edge
                        .curve()
                        .evaluate_with_endpoints(root.t, points[0], points[1]);
                    (p, root.t, root.rises)
                })
                .chain([0, 1].into_iter().filter_map(|i| {
                    ends[i].map(|rises| (points[i], [domain.0, domain.1][i], rises))
                }))
                .collect::<Vec<_>>();
            for (p, t, rises) in crossings {
                let tangent = edge.curve().tangent_with_endpoints(t, points[0], points[1]);
                let patches = [0, 1].map(|i| &self.patches[pair[i].patch]);
                nodes.push(self.node(p, tangent, patches)?);
                for side in pair {
                    // The patch is left of its boundary. Along n × m it is
                    // entered where that boundary falls through the plane.
                    let enters = rises != side.forward;
                    self.patches[side.patch]
                        .nodes
                        .push((nodes.len() - 1, enters));
                }
            }
        }
        Ok(nodes)
    }

    /// Place a crossing where the plane and both carriers meet. A fitted or
    /// imported edge only runs near them. Where the carriers meet at a
    /// grazing angle the edge's own point stands, with its distance to them
    /// as its error.
    fn node(&self, start: Point3, tangent: Vec3, patches: [&Patch<'_>; 2]) -> Result<Node> {
        let lost = || unsupported("section edge off its faces");
        let n = self.plane.normal;
        let read = |p: Point3| -> Option<[(f64, Vec3); 2]> {
            Some([
                patches[0].distance_and_normal(p)?,
                patches[1].distance_and_normal(p)?,
            ])
        };
        let start = start - n * self.plane.height(start);
        let first = read(start).ok_or_else(lost)?;
        let off = first[0].0.abs().max(first[1].0.abs());
        let slope = (tangent.dot(n) / tangent.length()).abs();
        if off.is_nan() || off > adrift(self.plane.size) || slope.is_nan() || slope <= 0. {
            return Err(lost());
        }
        let noise = self.plane.noise;
        let edge_error = (off + 4. * noise) / slope;
        let turn = first[0].1.cross(first[1].1);
        let det = turn.dot(n).abs();
        let radius = patches[0].bend(start).min(patches[1].bend(start));
        let limit = 16. * (off + 4. * noise) / det;
        if turn.length() > 1e-6 && limit <= 0.1 * slope * radius {
            let mut p = start;
            for _ in 0..4 {
                let [(da, a), (db, b)] = read(p).ok_or_else(lost)?;
                let h = self.plane.height(p);
                let det = n.dot(a.cross(b));
                let step = (a.cross(b) * h + b.cross(n) * da + n.cross(a) * db) * (-1. / det);
                p = p + step;
                if step.length() <= 4. * noise {
                    break;
                }
            }
            let settled = read(p).is_some_and(|[a, b]| a.0.abs().max(b.0.abs()) <= 8. * noise)
                && self.plane.height(p).abs() <= 8. * noise;
            if settled && (p - start).length() <= limit {
                return Ok(Node {
                    p,
                    error: 8. * noise / det,
                });
            }
        }
        Ok(Node {
            p: start,
            error: edge_error,
        })
    }
}

/// The plane relative to the body, and the height of every vertex with the
/// band its rounding and its edges' end gaps leave undecided.
fn measure(
    cut: &Cut,
    topo: &Topology,
    edges: &BTreeMap<EdgeId, [EdgeUse; 2]>,
    patches: &[Patch<'_>],
) -> Result<(Plane, Heights)> {
    let mut gaps: BTreeMap<VertexId, f64> = BTreeMap::new();
    let mut widest = 0_f64;
    for &id in edges.keys() {
        let edge = topo.edge(id)?;
        let points = [edge.start(), edge.end()].map(|v| topo.vertex(v).map(Vertex::point));
        let [a, b] = points;
        let (a, b) = (a?, b?);
        let (from, to) = edge
            .strict_domain()
            .map_err(|_| unsupported("section edge without a parameter range"))?;
        for (v, t, p) in [(edge.start(), from, a), (edge.end(), to, b)] {
            let gap = (edge.curve().evaluate_with_endpoints(t, a, b) - p).length();
            let vertex = topo.vertex(v)?.tolerance();
            let stated = edge.effective_tolerance(vertex).max(vertex);
            widest = widest.max(gap - 2. * stated.clamp(Tolerance::new().linear, 1e-5));
            if gap.is_nan() {
                return Err(unsupported("section edge off its vertex"));
            }
            let entry = gaps.entry(v).or_default();
            *entry = entry.max(gap);
        }
    }
    let base = match gaps.keys().next() {
        Some(&v) => topo.vertex(v)?.point(),
        None => return Err(unsupported("section of a body without edges")),
    };
    let (mut size, mut reach) = (0_f64, [0_f64; 3]);
    for &v in gaps.keys() {
        let p = topo.vertex(v)?.point();
        size = size.max(2. * (p - base).length());
        for (reach, x) in reach.iter_mut().zip(p.0) {
            *reach = reach.max(x.abs());
        }
    }
    for &id in edges.keys() {
        match topo.edge(id)?.curve() {
            EdgeCurve::Circle(c) => {
                size = size.max(2. * ((c.center() - base).length() + c.radius()));
            }
            EdgeCurve::Ellipse(c) => {
                size = size.max(2. * ((c.center() - base).length() + c.semi_major()));
            }
            EdgeCurve::NurbsCurve(c) => {
                for p in c.control_points() {
                    size = size.max(2. * (*p - base).length());
                }
            }
            EdgeCurve::Line | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {}
        }
    }
    // A closed carrier can reach past every edge.
    for patch in patches {
        let (center, radius) = match &*patch.surface {
            FaceSurface::Sphere(s) => (s.center(), s.radius()),
            FaceSurface::Torus(s) => (s.center(), s.major_radius() + s.minor_radius()),
            FaceSurface::Plane { .. }
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Nurbs(_) => continue,
        };
        size = size.max(2. * ((center - base).length() + radius));
    }
    if widest > 1e-6 * size {
        return Err(unsupported("section edge off its vertex"));
    }
    let n = cut.supplied_normal;
    let scale = n.0.into_iter().map(f64::abs).fold(0., f64::max);
    let norm = Vec3::new(n.x() / scale, n.y() / scale, n.z() / scale).length();
    let plane = Plane {
        base,
        offset: cut.plane_residual(base)? / scale / norm,
        normal: cut.normal,
        noise: f64::EPSILON * (2. * reach.into_iter().fold(0., f64::max) + 4. * size),
        depth: f64::EPSILON * (2. * terms(cut.normal, reach) + 4. * size),
        size,
    };
    if !(plane.offset.is_finite() && size > 0. && plane.noise.is_finite())
        || plane.noise > 1e-6 * size
    {
        return Err(unsupported("section below the resolution of its body"));
    }
    // A fitted edge strays from its faces. Closer to the plane than that, it
    // does not tell whether its faces reach the plane.
    let mut heights = BTreeMap::new();
    for (&id, pair) in edges {
        let edge = topo.edge(id)?;
        if pair[0].patch != pair[1].patch {
            let patches = [0, 1].map(|i| &patches[pair[i].patch]);
            let stray = 4. * stray(topo, id, patches, size)?;
            for v in [edge.start(), edge.end()] {
                let entry = gaps.entry(v).or_default();
                *entry = entry.max(stray);
            }
        }
    }
    for (&v, gap) in &gaps {
        let h = plane.height(topo.vertex(v)?.point());
        if !h.is_finite() {
            return Err(unsupported("nonfinite section vertex"));
        }
        heights.insert(v, (h, 4. * plane.noise + gap));
    }
    Ok((plane, heights))
}

/// How far an edge runs from its two carriers, over samples of it.
fn stray(topo: &Topology, id: EdgeId, patches: [&Patch<'_>; 2], size: f64) -> Result<f64> {
    let mut worst = 0_f64;
    for (_, p) in edge_samples(topo, id, 8)? {
        for patch in patches {
            if let Some((d, _)) = patch.distance_and_normal(p) {
                worst = worst.max(d.abs());
            }
        }
    }
    if worst > adrift(size) {
        return Err(unsupported("section edge off its faces"));
    }
    Ok(worst)
}

/// Points along an edge with their parameters: `turn` steps over a conic,
/// half as many over every knot span of a spline, a quarter over a line.
fn edge_samples(topo: &Topology, id: EdgeId, turn: u32) -> Result<Vec<(f64, Point3)>> {
    let edge = topo.edge(id)?;
    let (a, b) = (
        topo.vertex(edge.start())?.point(),
        topo.vertex(edge.end())?.point(),
    );
    let (from, to) = edge
        .strict_domain()
        .map_err(|_| unsupported("section edge without a parameter range"))?;
    let mut stops = vec![from, to];
    let steps = match edge.curve() {
        EdgeCurve::NurbsCurve(c) => {
            let (low, high) = (from.min(to), from.max(to));
            stops.extend(c.knots().iter().filter(|k| **k > low && **k < high));
            turn / 2
        }
        EdgeCurve::Circle(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => turn,
        EdgeCurve::Line => turn / 4,
    };
    stops.compact_sort_by(f64::total_cmp);
    let mut points = Vec::new();
    for pair in stops.windows(2) {
        for i in 0..=steps {
            let t = pair[0] + (pair[1] - pair[0]) * f64::from(i) / f64::from(steps);
            points.push((t, edge.curve().evaluate_with_endpoints(t, a, b)));
        }
    }
    Ok(points)
}

/// How far an edge may stray before the body no longer means anything. A
/// scaled body carries its edges' fitting error along.
fn adrift(size: f64) -> f64 {
    1e-5_f64.max(1e-6 * size)
}

impl Patch<'_> {
    fn outward(&self, normal: Vec3) -> Vec3 {
        if self.reversed { -normal } else { normal }
    }

    fn distance_and_normal(&self, p: Point3) -> Option<(f64, Vec3)> {
        match &self.wall {
            Some(wall) => wall.distance_and_normal(p),
            None => distance_and_normal(&self.surface, p),
        }
    }

    fn bend(&self, p: Point3) -> f64 {
        match &self.wall {
            Some(wall) => wall.bend(p),
            None => bend(&self.surface, p),
        }
    }

    fn normal(&self, p: Point3) -> Result<Vec3> {
        self.distance_and_normal(p)
            .map(|(_, n)| self.outward(n))
            .ok_or_else(|| unsupported("unresolved section face normal"))
    }

    /// Check a patch without a section: a face is connected, so one with
    /// vertices on both sides of the plane has lost its curve.
    fn uncut(&self, body: &Body<'_>) -> Result<()> {
        for &face in &self.faces {
            let mut sides = [false; 2];
            for v in face_vertices(body.topo, face)? {
                if let Some(&(h, band)) = body.heights.get(&v) {
                    sides[0] |= h < -band;
                    sides[1] |= h > band;
                }
            }
            if sides == [true, true] {
                return Err(unsupported("missing section between separated vertices"));
            }
        }
        Ok(())
    }

    /// Every curve the plane cuts from the carrier.
    fn branches(&self, body: &Body<'_>) -> Result<Vec<Branch>> {
        let cut = &body.plane;
        Ok(match &*self.surface {
            FaceSurface::Plane { normal, .. } => {
                // No node means no crossing: a line leaves every face.
                if self.nodes.is_empty() {
                    Vec::new()
                } else {
                    vec![branch::plane(cut, self.outward(*normal))?]
                }
            }
            FaceSurface::Cylinder(s) => branch::cylinder(cut, s)?,
            FaceSurface::Sphere(s) => branch::sphere(cut, s)?,
            FaceSurface::Torus(s) => branch::torus_sections(cut, s)?,
            FaceSurface::Cone(s) => {
                let mut sides = [false; 2];
                for &face in &self.faces {
                    for v in face_vertices(body.topo, face)? {
                        let z = (body.topo.vertex(v)?.point() - s.apex()).dot(s.axis());
                        if z.abs() > (1e-6 * cut.size.min(1.)).max(16. * cut.noise) {
                            sides[usize::from(z > 0.)] = true;
                        }
                    }
                }
                match sides {
                    [false, true] => branch::cone(cut, s, 1.)?,
                    [true, false] => branch::cone(cut, s, -1.)?,
                    [true, true] | [false, false] => {
                        return Err(unsupported("section face on both nappes of its cone"));
                    }
                }
                .into_iter()
                .collect()
            }
            FaceSurface::Nurbs(s) => {
                // Clear of the plane if its control net is.
                let (mut sides, mut clear) = ([false; 2], self.nodes.is_empty());
                for (row, weights) in s.control_points().iter().zip(s.weights()) {
                    for (p, w) in row.iter().zip(weights) {
                        let h = cut.height(*p);
                        clear &= *w > 0. && h.abs() > cut.band_at(*p) + Tolerance::new().linear;
                        sides[usize::from(h > 0.)] = true;
                    }
                }
                if clear && sides != [true, true] {
                    Vec::new()
                } else {
                    let wall = self.wall.as_ref();
                    vec![
                        wall.and_then(|wall| branch::sweep(cut, wall))
                            .ok_or_else(|| unsupported("section of a freeform face"))?,
                    ]
                }
            }
        })
    }
}

fn face_vertices(topo: &Topology, face: FaceId) -> Result<BTreeSet<VertexId>> {
    let face = topo.face(face)?;
    let mut found = BTreeSet::new();
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oe in topo.wire(wire)?.edges() {
            let edge = topo.edge(oe.edge())?;
            found.extend([edge.start(), edge.end()]);
        }
    }
    Ok(found)
}

/// One edge of a patch's boundary.
struct Rim<'a> {
    curve: &'a EdgeCurve,
    ends: [Point3; 2],
    samples: Vec<(f64, Point3)>,
    /// Whether the patch's effective boundary runs with the parameter.
    forward: bool,
    /// How far its position is uncertain.
    band: f64,
}

/// Membership of points of the carrier on a patch, from the boundary point
/// nearest to them. On an analytic carrier the points within a distance of a
/// given one are connected, so no boundary lies between the two, and the side
/// of the boundary the point is on there is its side. A spline wall can fold
/// back beside itself: what lies across a fold tells nothing.
struct Rims<'a, 'p> {
    patch: &'p Patch<'a>,
    edges: Vec<Rim<'a>>,
    noise: f64,
}

impl<'a, 'p> Rims<'a, 'p> {
    fn new(body: &'p Body<'a>, index: usize) -> Result<Self> {
        let topo = body.topo;
        let mut edges = Vec::new();
        for (&id, pair) in &body.edges {
            let Some(side) = pair.iter().find(|side| side.patch == index) else {
                continue;
            };
            let edge = topo.edge(id)?;
            let ids = [edge.start(), edge.end()];
            let (from, to) = edge
                .strict_domain()
                .map_err(|_| unsupported("section edge without a parameter range"))?;
            let band = |v: VertexId| body.heights.get(&v).map_or(f64::NAN, |h| h.1);
            edges.push(Rim {
                curve: edge.curve(),
                ends: [topo.vertex(ids[0])?.point(), topo.vertex(ids[1])?.point()],
                samples: edge_samples(topo, id, 32)?,
                forward: side.forward == (from < to),
                band: band(ids[0]).max(band(ids[1])),
            });
        }
        Ok(Self {
            patch: &body.patches[index],
            edges,
            noise: body.plane.noise,
        })
    }

    /// The sample distances one membership test reads.
    fn work(&self) -> usize {
        self.edges.iter().map(|rim| rim.samples.len()).sum()
    }

    /// `None` too near the boundary, or where the nearest point is a corner
    /// whose edges disagree.
    fn contains(&self, p: Point3) -> Option<bool> {
        // A patch without a boundary is its whole carrier.
        if self.edges.is_empty() {
            return Some(true);
        }
        // Fitted edges meet in a corner only within their bands: read both.
        let band = self.edges.iter().fold(self.noise, |b, rim| b.max(rim.band));
        let mut bound = f64::INFINITY;
        let mut minima = Vec::new();
        for rim in &self.edges {
            let far: Vec<f64> = rim.samples.iter().map(|(_, q)| (p - *q).length()).collect();
            for (i, &d) in far.iter().enumerate() {
                let (low, high) = (i.saturating_sub(1), (i + 1).min(far.len() - 1));
                if far[low] < d || far[high] < d {
                    continue;
                }
                let q = rim.samples[i].1;
                let step = (rim.samples[low].1 - q)
                    .length()
                    .max((rim.samples[high].1 - q).length());
                bound = bound.min(d);
                minima.push((d - step, rim, rim.samples[low].0, rim.samples[high].0));
            }
        }
        let mut nearest = Vec::new();
        for (least, rim, low, high) in minima {
            if least <= bound + 16. * band {
                let (t, d) = rim.nearest(p, low, high);
                bound = bound.min(d);
                nearest.push((d, rim, t));
            }
        }
        if bound <= 32. * band {
            return None;
        }
        // The ends of edges met in a corner: leaving it, and arriving.
        let mut corner = [None, None];
        let mut side = None;
        let mut agree = |inside: bool| side.replace(inside).is_none_or(|old| old == inside);
        for (d, rim, t) in nearest {
            if d > bound * (1. + 1e-7) + 16. * band {
                continue;
            }
            let q = rim.at(t);
            if self
                .patch
                .wall
                .as_ref()
                .is_some_and(|wall| !wall.joins(p, q))
            {
                return None;
            }
            let tangent = rim
                .curve
                .tangent_with_endpoints(t, rim.ends[0], rim.ends[1]);
            let along = tangent * (if rim.forward { 1. } else { -1. } / tangent.length());
            let normal = self.patch.normal(q).ok()?;
            let v = p - q;
            if let Some(high) = rim.end(t, q, 1e-6 * bound + band) {
                let slot = &mut corner[usize::from(high == rim.forward)];
                if slot.replace((along, normal, v)).is_some() {
                    return None;
                }
                continue;
            }
            let across = v.dot(normal.cross(along));
            if across.abs() <= 0.01 * d
                || across.abs() <= 2. * v.dot(along).abs()
                || !agree(across > 0.)
            {
                return None;
            }
        }
        match corner {
            [None, None] => {}
            [Some((leaving, normal, v)), Some((arriving, ..))] => {
                // The patch fills the turn from the edge that leaves the
                // corner round to the one that arrives.
                let left = normal.cross(leaving);
                let turn = |w: Vec3| w.dot(left).atan2(w.dot(leaving)).rem_euclid(TAU);
                let (to, end) = (turn(v), turn(-arriving));
                let flat = (v - normal * v.dot(normal)).length();
                if flat <= 0.01 * bound || !(1e-3..=TAU - 1e-3).contains(&end) {
                    return None;
                }
                if (to - end).abs() <= 1e-3 || !agree(to < end) {
                    return None;
                }
            }
            [Some(_), None] | [None, Some(_)] => return None,
        }
        side
    }

    /// Whether a closed branch that meets no edge lies on the patch.
    fn holds(&self, branch: &Branch) -> Result<bool> {
        let mut votes = [0; 2];
        for p in branch.spread(11) {
            if let Some(inside) = self.contains(p) {
                votes[usize::from(inside)] += 1;
            }
        }
        match votes {
            [n, 0] if n >= 3 => Ok(false),
            [0, n] if n >= 3 => Ok(true),
            _ => Err(unsupported("undecided section curve")),
        }
    }
}

impl Rim<'_> {
    /// Which end of the edge a point of it is at, if any: whether the last.
    fn end(&self, t: f64, q: Point3, reach: f64) -> Option<bool> {
        let (first, last) = (self.samples.first()?, self.samples.last()?);
        let at = [first, last].map(|(_, end)| (q - *end).length() <= reach);
        match at {
            [false, false] => None,
            [true, false] => Some(false),
            [false, true] => Some(true),
            // A closed edge.
            [true, true] => Some(last.0 - t < t - first.0),
        }
    }

    fn at(&self, t: f64) -> Point3 {
        self.curve
            .evaluate_with_endpoints(t, self.ends[0], self.ends[1])
    }

    /// The parameter nearest to a point between two samples either side of
    /// the nearest one, and its distance.
    fn nearest(&self, p: Point3, mut low: f64, mut high: f64) -> (f64, f64) {
        let far = |t: f64| (p - self.at(t)).length();
        for _ in 0..48 {
            let third = (high - low) / 3.;
            if far(low + third) <= far(high - third) {
                high -= third;
            } else {
                low += third;
            }
        }
        let t = 0.5 * (low + high);
        (t, far(t))
    }
}

/// Nodes at one place along a branch: one crossing, or an entry and an exit
/// closer than their positions are known.
enum Stop {
    One(usize, bool),
    Pair { enters: usize, leaves: usize },
}

/// One branch of one patch with its nodes.
struct Tracer<'b, 'c> {
    normal: Vec3,
    branch: &'b Branch,
    nodes: &'c [Node],
    rims: &'c Rims<'c, 'c>,
    reach: f64,
    /// Whether the material is left of the branch as its key increases.
    ahead: bool,
}

impl<'b> Tracer<'b, '_> {
    fn stops(&self, on: &[(usize, bool)]) -> Result<Vec<Stop>> {
        let branch = self.branch;
        let mut order = Vec::with_capacity(on.len());
        for &(i, enters) in on {
            let p = self.nodes[i].p;
            if !branch.resolves(p) {
                return Err(unsupported("section crossing at a fold"));
            }
            order.push((branch.key(p), i, enters == self.ahead));
        }
        order.compact_sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        // Start a closed branch after its widest gap.
        if let Some(period) = branch.period() {
            let mut widest = (0., 0);
            for i in 0..order.len() {
                let last = if i == 0 {
                    order[order.len() - 1].0 - period
                } else {
                    order[i - 1].0
                };
                if order[i].0 - last > widest.0 {
                    widest = (order[i].0 - last, i);
                }
            }
            for entry in &mut order[..widest.1] {
                entry.0 += period;
            }
            order.rotate_left(widest.1);
        }
        let together = |a: usize, b: usize| {
            let (a, b) = (&self.nodes[a], &self.nodes[b]);
            (a.p - b.p).length() <= a.error + b.error + self.reach
        };
        let mut stops = Vec::new();
        let mut i = 0;
        while i < order.len() {
            let (key, a, enters) = order[i];
            let Some(&(next, b, other)) = order.get(i + 1) else {
                stops.push(Stop::One(a, enters));
                break;
            };
            if together(a, b) {
                if enters == other || order.get(i + 2).is_some_and(|&(_, c, _)| together(b, c)) {
                    return Err(unsupported("unresolved section crossings"));
                }
                stops.push(if enters {
                    Stop::Pair {
                        enters: a,
                        leaves: b,
                    }
                } else {
                    Stop::Pair {
                        enters: b,
                        leaves: a,
                    }
                });
                i += 2;
                continue;
            }
            let scale = branch
                .scale(self.nodes[a].p)
                .min(branch.scale(self.nodes[b].p));
            let blur = (self.nodes[a].error + self.nodes[b].error + self.reach) / scale;
            if blur.is_nan() || next - key <= blur {
                return Err(unsupported("unresolved section crossings"));
            }
            stops.push(Stop::One(a, enters));
            i += 1;
        }
        Ok(stops)
    }

    /// How far the stretch may be off. A carrier `blur` higher moves the
    /// section by `blur` over the slope between carrier and plane, which is
    /// without bound as the plane comes to touch the carrier.
    fn drift(&self, segs: &[Seg<'_>], ends: Option<[usize; 2]>, total: &mut Drift) -> Result<()> {
        let blur = 2. * self.branch.blur;
        let shift = |p: Point3| -> Result<f64> {
            let m = self.rims.patch.normal(p)?;
            let shift = blur * m.dot(self.normal).abs() / m.cross(self.normal).length();
            if shift.is_finite() {
                Ok(shift)
            } else {
                Err(unsupported("cutting plane touches a section carrier"))
            }
        };
        let mut length = 0.;
        for seg in segs {
            let points = seg.spread();
            let shifts = points
                .iter()
                .map(|p| shift(*p))
                .collect::<Result<Vec<_>>>()?;
            total.side = shifts.iter().copied().fold(total.side, f64::max);
            if let Seg::Line(a, b) = seg {
                let step = (*b - *a).length();
                length += step;
                total.area += step * shifts.iter().sum::<f64>();
            }
            for (p, s) in points.windows(2).zip(shifts.windows(2)) {
                let step = (p[1] - p[0]).length();
                length += step;
                total.area += step * s[0].max(s[1]);
            }
        }
        for p in self.branch.flats(self.normal) {
            let on =
                ends.is_none_or(|[a, b]| self.branch.passes(self.nodes[a].p, self.nodes[b].p, p));
            if on {
                total.side = total.side.max(shift(p)?);
            }
        }
        if let Some(ends) = ends {
            // An end that moves turns the stretch about the other.
            total.area += ends.map(|i| self.nodes[i].error).iter().sum::<f64>() * 0.5 * length;
        } else if let Some(arc @ (Seg::Conic(_) | Seg::Spline(_))) = segs.first() {
            // The joints of a whole conic or profile round along the plane. A
            // torus loop is read from its centre, where what its joints round
            // by cancels.
            let p = arc.start().0.into_iter().zip(self.normal.0);
            let flat = p.map(|(x, n)| x * x * (1. - n * n).max(0.)).sum::<f64>();
            total.area += f64::EPSILON * flat.sqrt() * length;
        }
        Ok(())
    }

    fn piece(&self, from: usize, to: usize, drift: &mut Drift) -> Result<Piece<'b>> {
        let (a, b) = (self.nodes[from].p, self.nodes[to].p);
        let segs = self.branch.between(a, b, self.reach)?;
        // A second reading of a long stretch, independent of the windings.
        if let Some(seg) = segs.get(segs.len() / 2)
            && self.rims.contains(seg.middle()) == Some(false)
        {
            return Err(unsupported("section stretch off its face"));
        }
        self.drift(&segs, Some([from, to]), drift)?;
        Ok(self.turned(Piece { from, to, segs }))
    }

    fn turned(&self, piece: Piece<'b>) -> Piece<'b> {
        if self.ahead {
            return piece;
        }
        Piece {
            from: piece.to,
            to: piece.from,
            segs: piece.segs.into_iter().rev().map(Seg::reversed).collect(),
        }
    }

    fn run(
        &self,
        on: &[(usize, bool)],
        pieces: &mut Vec<Piece<'b>>,
        drift: &mut Drift,
    ) -> Result<()> {
        let broken = || unsupported("section crossings do not alternate");
        let stops = self.stops(on)?;
        let closed = self.branch.period().is_some();
        let first = stops.iter().find_map(|stop| match stop {
            Stop::One(_, enters) => Some(!enters),
            Stop::Pair { .. } => None,
        });
        let outside = match first {
            Some(inside) if !closed && inside => return Err(broken()),
            Some(inside) => !inside,
            None if !closed => true,
            None => !self.rims.holds(self.branch)?,
        };
        // `open` is the entry the current stretch began at; on a closed
        // branch that starts inside, `last` waits for the final entry.
        let (mut inside, mut open, mut last) = (!outside, None, None);
        if closed && inside && stops.len() == 1 {
            return Err(unsupported("section curve closing on a corner"));
        }
        for stop in &stops {
            let (leaves, enters) = match *stop {
                Stop::One(i, true) if !inside => (None, Some(i)),
                Stop::One(i, false) if inside => (Some(i), None),
                Stop::One(..) => return Err(broken()),
                Stop::Pair { enters, leaves } if inside => (Some(leaves), Some(enters)),
                Stop::Pair { enters, leaves } => {
                    // Clear of the face but for a corner: an empty stretch.
                    pieces.push(self.turned(Piece {
                        from: enters,
                        to: leaves,
                        segs: Vec::new(),
                    }));
                    continue;
                }
            };
            if let Some(leaves) = leaves {
                match open.take() {
                    Some(from) => pieces.push(self.piece(from, leaves, drift)?),
                    None => last = Some(leaves),
                }
            }
            inside = enters.is_some();
            open = enters;
        }
        match (open, last) {
            (None, None) => Ok(()),
            (Some(from), Some(to)) if closed => {
                pieces.push(self.piece(from, to, drift)?);
                Ok(())
            }
            _ => Err(broken()),
        }
    }
}

/// Trace every patch's branches and hand the closed section to `finish`,
/// which reads it before the branches it borrows are gone.
fn trace<T>(
    body: &mut Body<'_>,
    above: bool,
    finish: impl FnOnce(&Traced<'_>) -> Result<T>,
) -> Result<T> {
    let nodes = body.nodes(above)?;
    let body = &*body;
    let mut branches = Vec::with_capacity(body.patches.len());
    for patch in &body.patches {
        branches.push(patch.branches(body)?);
    }
    let mut pieces = Vec::new();
    let mut loops: Vec<Vec<Seg<'_>>> = Vec::new();
    let mut work = 0;
    let mut drift = Drift::default();
    for (index, (patch, branches)) in body.patches.iter().zip(&branches).enumerate() {
        let before = pieces.len() + loops.len();
        if branches.is_empty() {
            if patch.nodes.is_empty() {
                patch.uncut(body)?;
                continue;
            }
            return Err(unsupported("section crossing off its carrier's section"));
        }
        let rims = Rims::new(body, index)?;
        let mut seams = Vec::new();
        for &(seam, _) in body.seams.iter().filter(|(_, on)| *on == index) {
            let straight = matches!(body.topo.edge(seam)?.curve(), EdgeCurve::Line);
            seams.push((straight, edge_samples(body.topo, seam, 16)?));
        }
        let asked: usize = seams.iter().map(|(_, seam)| seam.len()).sum();
        work += rims.work() * (patch.nodes.len() / 2 + 11 * branches.len() + asked);
        if work > MAX_WORK {
            return Err(unsupported("section past its work limit"));
        }
        for (straight, seam) in seams {
            // A ruling may run on across an opening, but not only there. An
            // arc that leaves its face runs the wrong way round.
            let mut read = seam.into_iter().filter_map(|(_, p)| rims.contains(p));
            let lost = if straight {
                let first = read.next();
                first == Some(false) && !read.any(|inside| inside)
            } else {
                read.any(|inside| !inside)
            };
            if lost {
                return Err(unsupported("section seam off its face"));
            }
        }
        let mut on = vec![Vec::new(); branches.len()];
        for &(i, enters) in &patch.nodes {
            let at = branch::nearest(branches, nodes[i].p)
                .ok_or_else(|| unsupported("section crossing off its carrier's section"))?;
            on[at].push((i, enters));
        }
        for (branch, on) in branches.iter().zip(&on) {
            let sample = on.iter().map(|&(i, _)| nodes[i].p);
            let spread = if on.is_empty() {
                branch.spread(8)
            } else {
                Vec::new()
            };
            if on.is_empty() && spread.is_empty() {
                continue;
            }
            let ahead = left_of(body, patch, branch, sample.chain(spread))?;
            let tracer = Tracer {
                normal: body.plane.normal,
                branch,
                nodes: &nodes,
                rims: &rims,
                reach: 16. * body.plane.noise,
                ahead,
            };
            if !on.is_empty() {
                tracer.run(on, &mut pieces, &mut drift)?;
                continue;
            }
            if rims.holds(branch)? {
                let mut whole = branch.whole()?;
                tracer.drift(&whole, None, &mut drift)?;
                if !ahead {
                    whole = whole.into_iter().rev().map(Seg::reversed).collect();
                }
                loops.push(whole);
            }
        }
        if pieces.len() + loops.len() == before {
            patch.uncut(body)?;
        }
    }
    join(pieces, nodes.len(), &mut loops)?;
    finish(&Traced {
        loops,
        normal: body.plane.normal,
        error: nodes.iter().map(|n| n.error).fold(0., f64::max),
        noise: body.plane.noise,
        drift,
    })
}

/// Whether `n × m`, which keeps the material on its left, runs with the
/// branch's key. The two are parallel, so any clear sample decides.
fn left_of(
    body: &Body<'_>,
    patch: &Patch<'_>,
    branch: &Branch,
    samples: impl Iterator<Item = Point3>,
) -> Result<bool> {
    let mut best = (0., 0.);
    for p in samples {
        let Ok(m) = patch.normal(p) else { continue };
        let left = body.plane.normal.cross(m);
        let along = branch.direction(p);
        let value = left.dot(along) / along.length();
        if value.abs() > best.0 {
            best = (value.abs(), value);
        }
    }
    if best.0 <= 1e-9 {
        return Err(unsupported("unresolved section direction"));
    }
    Ok(best.1 > 0.)
}

/// Chain the pieces: each node begins one and ends one.
fn join<'a>(pieces: Vec<Piece<'a>>, count: usize, loops: &mut Vec<Vec<Seg<'a>>>) -> Result<()> {
    let open = || unsupported("open or branching section");
    let mut from: Vec<Option<Piece<'a>>> = (0..count).map(|_| None).collect();
    let mut ends = vec![false; count];
    for piece in pieces {
        if std::mem::replace(&mut ends[piece.to], true) {
            return Err(open());
        }
        let at = piece.from;
        if from[at].replace(piece).is_some() {
            return Err(open());
        }
    }
    if ends.contains(&false) {
        return Err(open());
    }
    for start in 0..count {
        let mut segs = Vec::new();
        let mut at = start;
        while let Some(piece) = from[at].take() {
            at = piece.to;
            segs.extend(piece.segs);
        }
        if at != start {
            return Err(open());
        }
        if !segs.is_empty() {
            loops.push(segs);
        }
    }
    Ok(())
}

impl Traced<'_> {
    /// The signed area of every loop, unchecked.
    fn sum(&self) -> Result<f64> {
        let mut total = 0.;
        for segs in &self.loops {
            let origin = segs.first().map_or(Point3::new(0., 0., 0.), Seg::start);
            for seg in segs {
                let (a, b) = (seg.start() - origin, seg.end() - origin);
                total += 0.5 * a.cross(b).dot(self.normal) + seg.bulge(self.normal)?.0;
            }
        }
        Ok(total)
    }

    fn area(&self) -> Result<f64> {
        let mut total = 0.;
        let (mut length, mut values) = (0., Vec::with_capacity(self.loops.len()));
        // What the carriers' heights, the quadrature and the sums may be off.
        let mut off = self.drift.area;
        for segs in &self.loops {
            let origin = segs.first().map_or(Point3::new(0., 0., 0.), Seg::start);
            let mut value = 0.;
            for seg in segs {
                let (a, b) = (seg.start() - origin, seg.end() - origin);
                let chord = 0.5 * a.cross(b).dot(self.normal);
                let (bulge, spread) = seg.bulge(self.normal)?;
                value += chord + bulge;
                off += spread + 8. * f64::EPSILON * (a.length() * b.length() + bulge.abs());
                length += seg.reach();
            }
            values.push(value);
            total += value;
        }
        if self.loops.is_empty() {
            return Ok(0.);
        }
        if !(total.is_finite() && total > 0. && off <= AREA_ERROR * total) {
            return Err(unsupported("unresolved section area"));
        }
        self.nested(&values, length)?;
        Ok(total)
    }

    /// Loops turn by their depth: outlines one way, holes the other. A lost
    /// or inverted loop breaks the rule.
    fn nested(&self, values: &[f64], length: f64) -> Result<()> {
        if values.len() < 2 {
            return if values.iter().all(|v| *v > 0.) {
                Ok(())
            } else {
                Err(unsupported("inverted section loop"))
            };
        }
        let mut outlines = Vec::with_capacity(values.len());
        for segs in &self.loops {
            let mut polygon: Vec<Point3> = segs.first().map(Seg::start).into_iter().collect();
            for seg in segs {
                seg.sample(1e-5 * length, &mut polygon)?;
            }
            polygon.pop();
            let lines = polygon
                .iter()
                .copied()
                .zip(polygon.iter().copied().cycle().skip(1))
                .collect();
            outlines.push(LoopOutline {
                polygon,
                lines,
                arcs: Vec::new(),
            });
        }
        for (i, (outline, value)) in outlines.iter().zip(values).enumerate() {
            let Some(&p) = outline.polygon.first() else {
                return Err(unsupported("empty section loop"));
            };
            let depth = outlines
                .iter()
                .enumerate()
                .filter(|(j, other)| *j != i && other.contains(p, self.normal))
                .count();
            if (depth % 2 == 0) != (*value > 0.) {
                return Err(unsupported("inconsistent section nesting"));
            }
        }
        Ok(())
    }

    /// One polyline per straight stretch or run of curved ones.
    fn sample(&self, tolerance: f64) -> Result<Vec<Vec<Point3>>> {
        // The nodes' error is charged once at each end.
        let budget = tolerance - 2. * self.error - 16. * self.noise - self.drift.side;
        if budget.is_nan() || budget <= 0. {
            return Err(unsupported("section join exceeds deflection budget"));
        }
        self.area()?;
        let mut result = Vec::new();
        for segs in &self.loops {
            let mut run: Vec<Point3> = Vec::new();
            for (i, seg) in segs.iter().enumerate() {
                let straight = matches!(seg, Seg::Line(..));
                let continues = i > 0 && !straight && !matches!(segs[i - 1], Seg::Line(..));
                if !continues {
                    if !run.is_empty() {
                        result.push(std::mem::take(&mut run));
                    }
                    run.push(seg.start());
                }
                seg.sample(budget, &mut run)?;
            }
            if !run.is_empty() {
                result.push(run);
            }
        }
        Ok(result)
    }

    /// The start, middle and end of every stretch long enough to see.
    fn marks(&self, blur: f64) -> Vec<[Point3; 3]> {
        self.loops
            .iter()
            .flatten()
            .filter(|seg| seg.reach() > blur)
            .map(|seg| [seg.start(), seg.middle(), seg.end()])
            .collect()
    }
}

impl Cut {
    fn traced<T>(
        &self,
        topo: &Topology,
        solid: SolidId,
        read: impl Fn(&Traced<'_>) -> Result<T>,
    ) -> Result<T> {
        let mut body = Body::read(self, topo, solid)?;
        let on = body.heights.values().any(|(h, band)| h.abs() <= *band);
        if !on {
            return trace(&mut body, true, read);
        }
        // A vertex within rounding of the plane, but off it, has a section of
        // its own: too small to measure, it is no certified miss either.
        let off = body
            .heights
            .values()
            .any(|(h, band)| h.abs() <= *band && *h != 0.);
        // Both limits must leave the same outline, stretch by stretch, and
        // what is too short to compare must not count.
        let blur = 1e-9 * body.plane.size + 64. * body.plane.noise;
        let marked = |t: &Traced<'_>| {
            let blur = blur + 4. * t.error;
            Ok((t.marks(blur), blur, t.sum()?))
        };
        let (below, wide, under) = trace(&mut body, false, |t| marked(t))?;
        trace(&mut body, true, |t| {
            let (above, blur, over) = marked(t)?;
            let blur = blur.max(wide);
            let mut free: Vec<bool> = vec![true; below.len()];
            let same = above.len() == below.len()
                && above.iter().all(|a| {
                    let twin = below.iter().enumerate().position(|(i, b)| {
                        free[i] && a.iter().zip(b).all(|(p, q)| (*p - *q).length() <= blur)
                    });
                    twin.is_some_and(|i| std::mem::replace(&mut free[i], false))
                });
            let agree =
                (over - under).abs() <= AREA_ERROR * over.min(under) && !(off && over == 0.);
            if !(same && agree) {
                return Err(unsupported("section differs either side of the plane"));
            }
            read(t)
        })
    }

    // The method path would name one lifetime where `read` needs any.
    #[allow(clippy::redundant_closure_for_method_calls)]
    pub(super) fn traced_area(&self, topo: &Topology, solid: SolidId) -> Result<f64> {
        self.traced(topo, solid, |t| t.area())
    }

    pub(super) fn traced_curves(
        &self,
        topo: &Topology,
        solid: SolidId,
        tolerance: f64,
    ) -> Result<Vec<Vec<Point3>>> {
        self.traced(topo, solid, |t| t.sample(tolerance))
    }
}
