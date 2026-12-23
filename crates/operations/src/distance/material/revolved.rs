//! Closed-form minima between finite solids of revolution on parallel axes.
//!
//! A certified body is a cylinder, frustum or pointed cone: one oriented
//! wall face and complete circular planar caps, all on one axis. It is the
//! convex hull of two coaxial disks (one possibly a point). For two such
//! bodies on parallel axes the cross-sections at any two stations are disks
//! whose nearest points lie in the plane through both axes. The minimum is
//! therefore the distance between two convex meridian polygons in that plane.
//! Every other layout returns `None` and keeps the general route.

use super::{Body, DistanceResult, OperationsError, common, unresolved};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::FaceSurface;
use std::f64::consts::TAU;

/// Coordinates in the meridian plane: station along the axis, then offset
/// across it.
type P2 = [f64; 2];

// Scale floating point allowances by the magnitudes involved, but
// keep carrier and cap residuals within the geometric tolerance.
pub(super) const ROUNDING: f64 = 256.0 * f64::EPSILON;

pub(super) struct Frustum {
    /// Rim centres, lower station first.
    pub(super) centres: [Point3; 2],
    pub(super) radii: [f64; 2],
    pub(super) height: f64,
    pub(super) axis: Vec3,
    pub(super) x_axis: Vec3,
    /// World magnitude plus extent: the scale of every rounding here.
    pub(super) scale: f64,
}

struct Rim {
    centre: Point3,
    radius: f64,
    /// Outward cap normal. The apex of a pointed cone has none.
    outward: Option<Vec3>,
}

pub(super) fn magnitude(p: Point3) -> f64 {
    p.x().abs().max(p.y().abs()).max(p.z().abs())
}

impl Frustum {
    /// Recognize the body from its own carriers. Each rim must lie on the
    /// wall and on its cap's plane within the rounding of their stored
    /// numbers, and every outward normal must point away from the material.
    #[allow(clippy::too_many_lines)]
    pub(super) fn certify(
        topo: &Topology,
        body: &Body<'_>,
    ) -> Result<Option<Self>, OperationsError> {
        // `supports_interior` excludes cavities, reversed curved faces and
        // freeform faces. A frustum has its wall and at most two caps.
        if !body.supports_interior || !(2..=3).contains(&body.faces.len()) {
            return Ok(None);
        }
        let mut wall = None;
        let mut caps = Vec::with_capacity(2);
        for face in &body.faces {
            if !face.inner_wires().is_empty() {
                return Ok(None);
            }
            match face.surface() {
                FaceSurface::Plane { normal, d } => {
                    let [oe] = topo.wire(face.outer_wire())?.edges() else {
                        return Ok(None);
                    };
                    let edge = topo.edge(oe.edge())?;
                    let EdgeCurve::Circle(circle) = edge.curve() else {
                        return Ok(None);
                    };
                    let Ok((t0, t1)) = edge.strict_domain() else {
                        return Ok(None);
                    };
                    // A full turn either way round.
                    if !edge.is_closed() || ((t1 - t0).abs() - TAU).abs() > 4.0 * f64::EPSILON * TAU
                    {
                        return Ok(None);
                    }
                    let length = normal.length();
                    if !length.is_finite() || length == 0.0 || !d.is_finite() {
                        return Ok(None);
                    }
                    let unit = *normal * (1.0 / length);
                    caps.push((circle.clone(), unit, d / length, face.is_reversed()));
                }
                FaceSurface::Cylinder(_) | FaceSurface::Cone(_) => {
                    if face.is_reversed() || wall.replace(face.surface()).is_some() {
                        return Ok(None);
                    }
                }
                FaceSurface::Sphere(_) | FaceSurface::Torus(_) | FaceSurface::Nurbs(_) => {
                    return Ok(None);
                }
            }
        }
        let (base, axis, x_axis) = match wall {
            Some(FaceSurface::Cylinder(c)) if caps.len() == 2 => (c.origin(), c.axis(), c.x_axis()),
            Some(FaceSurface::Cone(c)) if !caps.is_empty() => (c.apex(), c.axis(), c.x_axis()),
            Some(
                FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Plane { .. }
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_)
                | FaceSurface::Nurbs(_),
            )
            | None => return Ok(None),
        };
        let (Ok(axis), Ok(x_axis)) = (axis.normalize(), x_axis.normalize()) else {
            return Ok(None);
        };
        let mut rims = Vec::with_capacity(2);
        for (circle, unit, offset, reversed) in caps {
            let centre = circle.center();
            let radius = circle.radius();
            let v = centre - base;
            let station = v.dot(axis);
            // On a nearly cylindrical cone the virtual apex can be far
            // beyond the body. Its distance must never excuse a tilted or
            // displaced cap. Bound each independent residual so their sum
            // fits the linear tolerance.
            let limit = Tolerance::new().linear * 0.25;
            let band =
                (ROUNDING * (magnitude(centre) + magnitude(base) + radius + v.length())).min(limit);
            let cap_band = (ROUNDING * (magnitude(centre) + radius + offset.abs())).min(limit);
            let on_carrier = match wall {
                Some(FaceSurface::Cylinder(c)) => (radius - c.radius()).abs() <= band,
                // Upper nappe only: the rim's own point lies on the generator
                // `rho sin a = h cos a` of the stored cone.
                Some(FaceSurface::Cone(c)) => {
                    let (sin, cos) = c.half_angle().sin_cos();
                    station > 0.0 && (radius * sin - station * cos).abs() <= band
                }
                Some(
                    FaceSurface::Plane { .. }
                    | FaceSurface::Sphere(_)
                    | FaceSurface::Torus(_)
                    | FaceSurface::Nurbs(_),
                )
                | None => false,
            };
            let plane = unit.dot(centre - Point3::new(0.0, 0.0, 0.0)) - offset;
            if !radius.is_finite()
                || radius <= 0.0
                || !on_carrier
                || (v - axis * station).length() > band
                || circle.normal().cross(axis).length() * radius > cap_band
                || unit.cross(axis).length() * radius > cap_band
                || plane.abs() > cap_band
            {
                return Ok(None);
            }
            rims.push(Rim {
                centre,
                radius,
                outward: Some(if reversed { -unit } else { unit }),
            });
        }
        // A pointed cone closes at a vertex on its apex.
        if rims.len() == 1 {
            let apex = base;
            let band = (ROUNDING * (magnitude(apex) + rims[0].radius)).min(Tolerance::new().linear);
            if !body.vertices.iter().any(|&p| (p - apex).length() <= band) {
                return Ok(None);
            }
            rims.push(Rim {
                centre: apex,
                radius: 0.0,
                outward: None,
            });
        }
        let [mut lower, mut upper] = <[Rim; 2]>::try_from(rims).map_err(|_| unresolved())?;
        if (upper.centre - lower.centre).dot(axis) < 0.0 {
            std::mem::swap(&mut lower, &mut upper);
        }
        let height = (upper.centre - lower.centre).dot(axis);
        let scale = magnitude(lower.centre).max(magnitude(upper.centre))
            + height
            + lower.radius.max(upper.radius);
        // Caps face away from the material: down at the lower station and
        // up at the upper one.
        if !scale.is_finite()
            || height <= ROUNDING * scale
            || lower.outward.is_some_and(|n| n.dot(axis) >= 0.0)
            || upper.outward.is_some_and(|n| n.dot(axis) <= 0.0)
        {
            return Ok(None);
        }
        Ok(Some(Self {
            centres: [lower.centre, upper.centre],
            radii: [lower.radius, upper.radius],
            height,
            axis,
            x_axis,
            scale,
        }))
    }

    fn reversed(self) -> Self {
        Self {
            centres: [self.centres[1], self.centres[0]],
            radii: [self.radii[1], self.radii[0]],
            axis: -self.axis,
            ..self
        }
    }

    /// Strictly inside, by more than `band`.
    fn contains(&self, p: Point3, band: f64) -> bool {
        let v = p - self.centres[0];
        let station = v.dot(self.axis);
        let rho = (v - self.axis * station).length();
        let [r0, r1] = self.radii;
        station > band
            && station < self.height - band
            && rho < r0 + (r1 - r0) * (station / self.height) - band
    }
}

/// The exact minimum for two certified frustums on parallel axes.
///
/// # Errors
/// Refuses a certified pair whose contact cannot be resolved.
#[allow(clippy::float_cmp)] // A coincident pair must be the same point exactly.
pub(super) fn parallel_pair(
    topo: &Topology,
    a: &Body<'_>,
    b: &Body<'_>,
) -> Result<Option<DistanceResult>, OperationsError> {
    let Some(fa) = Frustum::certify(topo, a)? else {
        return Ok(None);
    };
    let Some(mut fb) = Frustum::certify(topo, b)? else {
        return Ok(None);
    };
    let u = fa.axis;
    if u.dot(fb.axis) < 0.0 {
        fb = fb.reversed();
    }
    let w = fb.centres[0] - fa.centres[0];
    let band = ROUNDING * (fa.scale + fb.scale);
    // A residual tilt moves B off the shared meridian plane by at most
    // its sine times the reach. Require that within the rounding band.
    let reach = w.length() + fa.scale + fb.scale;
    let tilt = u.cross(fb.axis).length();
    if !(band.is_finite() && reach.is_finite() && tilt * reach <= band) {
        return Ok(None);
    }
    let station = w.dot(u);
    let across = w - u * station;
    let offset = across.length();
    // Any direction square to the axis keeps each lifted witness in its
    // own body, since both are symmetric about their axes. A rounded
    // offset near zero has no reliable direction: remove its axial part
    // twice so no witness slides along the axis.
    let square = |v: Vec3| {
        let once = v - u * v.dot(u);
        once - u * once.dot(u)
    };
    let direction = square(across)
        .normalize()
        .or_else(|_| square(fa.x_axis).normalize())
        .map_err(|_| unresolved())?;
    let pa = meridian([0.0, fa.height], fa.radii, 0.0);
    let pb = meridian([station, station + fb.height], fb.radii, offset);
    // Each witness is placed from its own body's rim and axis.
    let lift_a = |q: P2| fa.centres[0] + u * q[0] + direction * q[1];
    let lift_b = |q: P2| fb.centres[0] + fb.axis * (q[0] - station) + direction * (q[1] - offset);

    // Two facing cone tips have no cap normal along their axis.
    // Their side normals see only a small fraction of the gap, so
    // include the axial projection explicitly as a separating axis.
    let axial_gap = (station - fa.height).max(-(station + fb.height));
    if axial_gap > band || separation(&pa, &pb) > band {
        let (qa, qb) = closest_pair(&pa, &pb);
        return witnessed(lift_a(qa), lift_b(qb)).map(Some);
    }
    let overlap = clip(&pa, &pb);
    if overlap.len() >= 3 {
        let c = centroid(&overlap);
        let p = lift_a(c);
        if depth(c, &pa) > band
            && depth(c, &pb) > band
            && fa.contains(p, band)
            && fb.contains(p, band)
        {
            return Ok(Some(common(p)));
        }
    }
    // Contact within rounding. Both witnesses remain in their own bodies;
    // a coincident pair also lies in both closed polygons.
    let mut pair = closest_pair(&pa, &pb);
    if !overlap.is_empty() {
        let c = average(&overlap);
        let clamped = (clamp(c, &pa), clamp(c, &pb));
        if dist(clamped.0, clamped.1) < dist(pair.0, pair.1) {
            pair = clamped;
        }
    }
    let (qa, qb) = pair;
    if qa == qb && depth(qa, &pa) >= 0.0 && depth(qb, &pb) >= 0.0 {
        return Ok(Some(common(lift_a(qa))));
    }
    let hit = witnessed(lift_a(qa), lift_b(qb))?;
    if hit.distance <= 4.0 * band {
        Ok(Some(hit))
    } else {
        Err(unresolved())
    }
}

pub(super) fn witnessed(
    point_a: Point3,
    point_b: Point3,
) -> Result<DistanceResult, OperationsError> {
    let distance = (point_b - point_a).length();
    if !distance.is_finite() || !point_a.0.iter().chain(&point_b.0).all(|x| x.is_finite()) {
        return Err(unresolved());
    }
    Ok(DistanceResult {
        distance,
        point_a,
        point_b,
    })
}

/// Counterclockwise meridian section, both sides of the axis. A rim of
/// radius zero contributes one vertex.
pub(super) fn meridian(stations: [f64; 2], radii: [f64; 2], offset: f64) -> Vec<P2> {
    let mut polygon = Vec::with_capacity(4);
    for q in [
        [stations[0], offset - radii[0]],
        [stations[1], offset - radii[1]],
        [stations[1], offset + radii[1]],
        [stations[0], offset + radii[0]],
    ] {
        if polygon.last() != Some(&q) && polygon.first() != Some(&q) {
            polygon.push(q);
        }
    }
    polygon
}

fn sub(p: P2, q: P2) -> P2 {
    [p[0] - q[0], p[1] - q[1]]
}

fn dot(p: P2, q: P2) -> f64 {
    p[0].mul_add(q[0], p[1] * q[1])
}

fn dist(p: P2, q: P2) -> f64 {
    let d = sub(p, q);
    d[0].hypot(d[1])
}

/// Edges with unit outward normals of a counterclockwise polygon.
fn edges(polygon: &[P2]) -> impl Iterator<Item = (P2, P2, P2)> + '_ {
    (0..polygon.len()).filter_map(|i| {
        let (p, q) = (polygon[i], polygon[(i + 1) % polygon.len()]);
        let d = sub(q, p);
        let length = d[0].hypot(d[1]);
        (length > 0.0).then(|| (p, q, [d[1] / length, -d[0] / length]))
    })
}

/// Largest separating gap over every edge normal of both polygons. For
/// convex polygons a positive value certifies them disjoint.
fn separation(a: &[P2], b: &[P2]) -> f64 {
    [(a, b), (b, a)]
        .into_iter()
        .flat_map(|(x, y)| {
            edges(x).map(move |(p, _, n)| {
                y.iter()
                    .map(|&v| dot(n, sub(v, p)))
                    .fold(f64::INFINITY, f64::min)
            })
        })
        .fold(f64::NEG_INFINITY, f64::max)
}

/// Least inward distance to the edges' lines; positive strictly inside.
fn depth(v: P2, polygon: &[P2]) -> f64 {
    edges(polygon)
        .map(|(p, _, n)| -dot(n, sub(v, p)))
        .fold(f64::INFINITY, f64::min)
}

fn on_segment(v: P2, p: P2, q: P2) -> P2 {
    let d = sub(q, p);
    let t = (dot(sub(v, p), d) / dot(d, d)).clamp(0.0, 1.0);
    [d[0].mul_add(t, p[0]), d[1].mul_add(t, p[1])]
}

/// For disjoint convex polygons the minimum joins a vertex to an edge.
fn closest_pair(a: &[P2], b: &[P2]) -> (P2, P2) {
    let mut best = (a[0], b[0]);
    let mut least = dist(a[0], b[0]);
    for &v in a {
        for (p, q, _) in edges(b) {
            let w = on_segment(v, p, q);
            if dist(v, w) < least {
                least = dist(v, w);
                best = (v, w);
            }
        }
    }
    for &v in b {
        for (p, q, _) in edges(a) {
            let w = on_segment(v, p, q);
            if dist(w, v) < least {
                least = dist(w, v);
                best = (w, v);
            }
        }
    }
    best
}

/// The polygon itself when inside, else its nearest boundary point.
pub(super) fn clamp(v: P2, polygon: &[P2]) -> P2 {
    if depth(v, polygon) >= 0.0 {
        return v;
    }
    edges(polygon)
        .map(|(p, q, _)| on_segment(v, p, q))
        .min_by(|x, y| dist(v, *x).total_cmp(&dist(v, *y)))
        .unwrap_or(v)
}

/// Sutherland–Hodgman: `a` clipped to the convex polygon `b`.
fn clip(a: &[P2], b: &[P2]) -> Vec<P2> {
    let mut output = a.to_vec();
    for (p, _, n) in edges(b) {
        let input = std::mem::take(&mut output);
        let side = |v: P2| dot(n, sub(v, p));
        for (i, &end) in input.iter().enumerate() {
            let start = input[(i + input.len() - 1) % input.len()];
            let (s, e) = (side(start), side(end));
            if (s <= 0.0) != (e <= 0.0) {
                let t = s / (s - e);
                output.push([
                    (end[0] - start[0]).mul_add(t, start[0]),
                    (end[1] - start[1]).mul_add(t, start[1]),
                ]);
            }
            if e <= 0.0 {
                output.push(end);
            }
        }
        if output.is_empty() {
            break;
        }
    }
    output
}

fn average(polygon: &[P2]) -> P2 {
    let n = polygon.len() as f64;
    let first = polygon[0];
    let sum = polygon.iter().fold([0.0, 0.0], |s, &v| {
        let d = sub(v, first);
        [s[0] + d[0], s[1] + d[1]]
    });
    [first[0] + sum[0] / n, first[1] + sum[1] / n]
}

/// Area centroid, relative to the first vertex for accuracy.
fn centroid(polygon: &[P2]) -> P2 {
    let first = polygon[0];
    let (mut area, mut cx, mut cy) = (0.0, 0.0, 0.0);
    for i in 1..polygon.len().saturating_sub(1) {
        let (p, q) = (sub(polygon[i], first), sub(polygon[i + 1], first));
        let cross = p[0].mul_add(q[1], -(p[1] * q[0]));
        area += cross;
        cx += cross * (p[0] + q[0]);
        cy += cross * (p[1] + q[1]);
    }
    if area.abs() > 0.0 && area.is_finite() {
        [first[0] + cx / (3.0 * area), first[1] + cy / (3.0 * area)]
    } else {
        average(polygon)
    }
}
