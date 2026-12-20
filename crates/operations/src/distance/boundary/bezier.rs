//! Native, surface-near queries on full rational Bézier patches.
use super::{
    EdgeCurve, FaceId, FaceSurface, Foot, Hit, OperationsError, Patch, Point3, Tolerance, Topology,
    Vec3, unresolved, unsupported,
};
use remus_math::nurbs::{
    NurbsCurve, NurbsSurface, project_point_to_curve, project_point_to_surface,
};
use remus_topology::EdgeId;

mod proof;
mod trim;
use proof::Net;

pub(super) const REACH: f64 = 10. * Tolerance::new().linear;

pub(super) enum Geometry {
    Patch(Net, f64),
    Plane,
}

pub(super) fn prepare(topo: &Topology, patches: &mut [Patch]) -> Result<(), OperationsError> {
    let mut sides = Vec::<EdgeId>::new();
    for patch in &mut *patches {
        if let FaceSurface::Nurbs(s) = topo.face(patch.id)?.surface() {
            let (edges, error) = trim::surface(topo, patch.id, s)?;
            let net = Net::new(s);
            let regular = if edges.len() == 3 {
                Net::regular_to_tip(s)
            } else {
                net.regular()
            };
            if !regular {
                return Err(unsupported());
            }
            patch.extra = Some(Geometry::Patch(net, error));
            sides.extend(edges);
        }
    }
    for patch in patches {
        if let Some(band) = &patch.band
            && band.rims.len() > 2
        {
            trim::stripe(topo, patch.id, &sides)?;
        }
        if matches!(patch.extra, Some(Geometry::Plane)) {
            trim::plane(topo, patch.id, &sides)?;
        }
    }
    Ok(())
}

// Error-free TwoDiff. Preparation bounds every pole against overflow.
fn step(a: Point3, b: Point3) -> (Vec3, Vec3) {
    let d = b - a;
    let part = b - d;
    (d, (b - (part + d)) + (part - a))
}

pub(super) fn curvatures(
    s: &NurbsSurface,
    hit: &Hit,
    reversed: bool,
) -> Result<[f64; 2], OperationsError> {
    // Differentiate about the foot. In world coordinates the quotient
    // rule subtracts large placement terms, enough to make the smaller
    // curvature disagree across a smooth join. Translate each axis
    // only if all its pole differences are exact. Losing a low bit
    // could erase a real second difference on that axis.
    let mut origin = hit.point;
    for &pole in s.control_points().iter().flatten() {
        let (_, tail) = step(origin, pole);
        for (offset, residual) in origin.0.iter_mut().zip(tail.0) {
            if residual != 0. {
                *offset = 0.;
            }
        }
    }
    let net = s
        .control_points()
        .iter()
        .map(|row| {
            row.iter()
                .map(|&q| {
                    let d = q - origin;
                    Point3::new(d.x(), d.y(), d.z())
                })
                .collect()
        })
        .collect();
    let local = s.with_control_points(net)?;
    let k = remus_math::nurbs::curvature::surface_curvature(&local, hit.u, hit.v)?;
    if !k.k1.is_finite() || !k.k2.is_finite() {
        return Err(unresolved());
    }
    let pair = if reversed {
        [-k.k2, -k.k1]
    } else {
        [k.k1, k.k2]
    };
    if linear_extrusion(s) {
        // The ruling has exactly zero curvature. Recover the other
        // eigenvalue from the oriented trace to avoid cancellation.
        let trace = pair[0] + pair[1];
        if !trace.is_finite() {
            return Err(unresolved());
        }
        return Ok([trace.max(0.), trace.min(0.)]);
    }
    Ok(pair)
}

// Equal weights along an axis and one common control-point step
// give S(u,v) = C(u) + v D (or the transpose) by Bernstein linear
// precision. The mixed and axial second derivatives vanish identically.
fn linear_extrusion(s: &NurbsSurface) -> bool {
    // Distinct exact steps can round to the same vector.
    let points = s.control_points();
    let weights = s.weights();
    [(1, 0), (0, 1)].into_iter().any(|(du, dv)| {
        let delta = step(points[0][0], points[du][dv]);
        (0..points.len() - du).all(|i| {
            (0..points[0].len() - dv).all(|j| {
                weights[i][j].to_bits() == weights[i + du][j + dv].to_bits()
                    && step(points[i][j], points[i + du][j + dv]) == delta
            })
        })
    })
}

// First-order optimality on the closed interval, including outward
// gradients at a constrained minimum. Test in length units.
fn stationary(t: f64, d: Vec3, r: Vec3, error: f64) -> bool {
    let g = d.dot(r);
    (0.0..=1.).contains(&t)
        && d.length() > Tolerance::new().linear
        && (g.abs() <= error * d.length()
            || (t == 0. && g > 0.)
            || (t.to_bits() == 1f64.to_bits() && g < 0.))
}

fn candidate(s: &NurbsSurface, p: Point3, error: f64) -> Option<(Point3, [f64; 2])> {
    let seed = project_point_to_surface(s, p, error).ok();
    let (mut u, mut v) = seed.map_or((0.5, 0.5), |h| (h.u, h.v));
    // The ordinary projector need not solve along an active side. Refit
    // the free coordinate after clamping, then check both KKT conditions.
    for _ in 0..24 {
        let point = s.evaluate(u, v);
        let r = point - p;
        let d = s.derivatives(u, v, 1);
        let (x, y) = (d[1][0], d[0][1]);
        let (a, b, c) = (x.dot(x), x.dot(y), y.dot(y));
        let (g, h) = (x.dot(r), y.dot(r));
        let det = a * c - b * b;
        if !det.is_finite() || det <= 1e-8 * a * c {
            return None;
        }
        if stationary(u, x, r, error) && stationary(v, y, r, error) {
            return Some((point, [u, v]));
        }
        let mut du = (b * h - c * g) / det;
        let mut dv = if (0.0..=1.).contains(&(u + du)) {
            (b * g - a * h) / det
        } else {
            du = (u + du).clamp(0., 1.) - u;
            -(h + b * du) / c
        };
        if !(0.0..=1.).contains(&(v + dv)) {
            dv = (v + dv).clamp(0., 1.) - v;
            du = -(g + b * dv) / a;
        }
        u = (u + du).clamp(0., 1.);
        v = (v + dv).clamp(0., 1.);
    }
    None
}

impl Geometry {
    pub(super) fn project(
        &self,
        topo: &Topology,
        id: FaceId,
        p: Point3,
    ) -> Result<Option<Hit>, OperationsError> {
        let surface = topo.face(id)?.surface();
        let (point, [u, v]) = match (self, surface) {
            (Self::Patch(net, error), FaceSurface::Nurbs(s)) => {
                let limit = REACH + error;
                if net.outside(p, limit) {
                    return Ok(None);
                }
                // A distant row of poles must not enlarge the residual
                // allowed for an on-axis contact near the origin.
                let local = error.min(trim::scale([p].into_iter())?);
                if let Some((point, uv)) = candidate(s, p, local)
                    && (point - p).length() <= limit
                {
                    if !net.certify(p, (point - p).length() + error, Some(uv)) {
                        return Err(unresolved());
                    }
                    (point, uv)
                } else if net.certify(p, limit, None) {
                    return Ok(None);
                } else {
                    return Err(unresolved());
                }
            }
            (Self::Plane, FaceSurface::Plane { normal, d }) => {
                let Some(q) = plane(topo, id, p, *normal, *d)? else {
                    return Ok(None);
                };
                (q, [0., 0.])
            }
            (Self::Patch(..), FaceSurface::Plane { .. })
            | (Self::Plane, FaceSurface::Nurbs(_))
            | (
                _,
                FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_),
            ) => return Err(unsupported()),
        };
        let distance = (point - p).length();
        if !distance.is_finite() {
            return Err(unresolved());
        }
        Ok(Some(Hit {
            id,
            point,
            distance,
            u,
            v,
            kind: Foot::Regular,
        }))
    }
}

fn plane(
    topo: &Topology,
    id: FaceId,
    p: Point3,
    n: Vec3,
    d: f64,
) -> Result<Option<Point3>, OperationsError> {
    let q = p - n * (crate::dot_normal_point(n, p) - d);
    let error = trim::scale([p, q].into_iter())?;
    let mut angle = 0.;
    let mut arcs = Vec::new();
    let mut closest = None;
    let mut best = REACH + error;
    for oe in topo.wire(topo.face(id)?.outer_wire())?.edges() {
        let e = topo.edge(oe.edge())?;
        let a = topo.vertex(oe.oriented_start(e))?.point();
        let b = topo.vertex(oe.oriented_end(e))?.point();
        let foot = match e.curve() {
            EdgeCurve::Line => {
                let v = b - a;
                let x = a + v * ((q - a).dot(v) / v.dot(v)).clamp(0., 1.);
                angle += n.dot((a - q).cross(b - q)).atan2((a - q).dot(b - q));
                x
            }
            EdgeCurve::NurbsCurve(c) => {
                let net = Net::curve(c);
                let hit = project_point_to_curve(c, q, error)?;
                if hit.distance <= error {
                    return Ok(Some(hit.point));
                }
                let forward = oe.is_forward() == matches!(e.trim(), Some((0., 1.)));
                let (start, end) = if forward { (a, b) } else { (b, a) };
                let change = net
                    .angle(q, n, start, end, error, 0)
                    .ok_or_else(unresolved)?;
                angle += if forward { change } else { -change };
                arcs.push((net, c, hit));
                continue;
            }
            EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::Hyperbola(_) => return Err(unsupported()),
        };
        let gap = (foot - q).length();
        if gap <= error {
            return Ok(Some(foot));
        }
        if gap <= best {
            closest = Some(foot);
            best = gap;
        }
    }
    // Inside, the support foot already minimizes distance. A trim
    // can have a continuum of nearest points (a concentric arc).
    if (angle.abs() - std::f64::consts::TAU).abs() < Tolerance::new().angular {
        return Ok(Some(q));
    }
    if !angle.is_finite() || angle.abs() >= Tolerance::new().angular {
        return Err(unresolved());
    }
    for (net, c, hit) in arcs {
        if hit.distance > best && net.certify(q, best, None) {
            continue;
        }
        let t = hit.parameter;
        if !stationary(t, c.derivatives2(t)[1], hit.point - q, error)
            || !net.certify(q, hit.distance + error, Some([t, 0.]))
        {
            return Err(unresolved());
        }
        if hit.distance <= best {
            closest = Some(hit.point);
            best = hit.distance;
        }
    }
    Ok(closest)
}

#[cfg(test)]
mod tests;
