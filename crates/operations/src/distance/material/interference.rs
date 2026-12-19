//! Pair measurements on closed material, without editing the caller's arena.

use super::{
    Body, FaceSurface, OperationsError, SolidId, Topology, inside_polyhedron,
    point_to_material_distance, prepared_distance, solid_to_solid_distance,
};
use crate::measure::{MASS_PROPERTIES_GAUSS_ORDER, faces_signed_volume};
use remus_check::distance::complete_sphere;
use remus_math::aabb::Aabb3;
use remus_math::analytic_intersection::sphere_power_at;
use remus_math::predicates::orient3d;
use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::explorer::solid_faces;
use std::f64::consts::PI;

/// Resolve the pair directly or request an exact intersection. For identity
/// the operand itself already represents the intersection.
pub fn direct_interference(
    topo: &Topology,
    a: SolidId,
    b: SolidId,
) -> Result<Option<(f64, f64)>, OperationsError> {
    let left = Body::prepare(topo, a)?;
    let sa = complete_sphere(topo, a)?;
    if a == b {
        return sa.map(|s| balls(&s, &s)).transpose();
    }
    let right = Body::prepare(topo, b)?;
    match (sa, complete_sphere(topo, b)?) {
        (Some(x), Some(y)) => return balls(&x, &y).map(Some),
        (Some(s), None) => return ball_against(topo, &s, b, &right),
        (None, Some(s)) => return ball_against(topo, &s, a, &left),
        (None, None) => {}
    }

    if left
        .faces
        .iter()
        .chain(&right.faces)
        .all(|f| matches!(f.surface(), FaceSurface::Plane { .. }))
    {
        let gap = solid_to_solid_distance(topo, a, b)?.distance;
        let bounds = |body: &Body<'_>| {
            Aabb3::try_from_points(body.vertices.iter().copied())
                .ok_or(OperationsError::ExactOnlyUnattainable)
        };
        let (x, y) = (bounds(&left)?, bounds(&right)?);
        // For straight edges these boxes enclose all the material. Disjoint
        // boxes exclude containment without building either triangle fan.
        if !x.intersects(y) {
            return if gap > 0.0 {
                Ok(Some((0.0, gap)))
            } else {
                Err(OperationsError::ExactOnlyUnattainable)
            };
        }
        if gap > 0.0 {
            return disjoint_boundaries(topo, [(a, &right), (b, &left)], gap).map(Some);
        }
        // A common point on a separating coordinate plane proves contact,
        // including where the regularized boolean would have no solid.
        if (0..3).any(|i| x.max.0[i] <= y.min.0[i] || y.max.0[i] <= x.min.0[i])
            || supporting_plane(topo, &left, &right)?
        {
            return Ok(Some((0.0, 0.0)));
        }
    } else {
        let gap = prepared_distance(topo, a, b, &left, &right)?.distance;
        if gap > 0.0 {
            return Ok(Some((0.0, gap)));
        }
    }

    Ok(None)
}

// The boundary minimum has already certified contact. A shared
// supporting plane rules out any positive volume. Use the sign of
// the stored vertices, independent of rounded face normals. Testing
// both strict sides also excludes degenerate fan triangles.
fn supporting_plane(topo: &Topology, a: &Body<'_>, b: &Body<'_>) -> Result<bool, OperationsError> {
    let left = a.triangles(topo)?;
    let right = b.triangles(topo)?;
    for [p, q, r] in left.into_iter().chain(right) {
        let side = |body: &Body<'_>| {
            let mut sign = 0;
            for &v in &body.vertices {
                let det = orient3d(p, q, r, v);
                if !det.is_finite() {
                    return 0;
                }
                if det == 0.0 {
                    continue;
                }
                let next = if det < 0.0 { -1 } else { 1 };
                if sign == -next {
                    return 0;
                }
                sign = next;
            }
            sign
        };
        let first = side(a);
        if first != 0 && side(b) == -first {
            return Ok(true);
        }
    }
    Ok(false)
}

fn overlap(volume: f64) -> Result<(f64, f64), OperationsError> {
    if volume.is_finite() && volume > 0.0 {
        Ok((volume, 0.0))
    } else {
        Err(OperationsError::ExactOnlyUnattainable)
    }
}

// With a positive boundary minimum, membership in the other body is
// constant on each connected boundary component. Keep precisely the faces
// in the other material in both directions. This handles multiple lumps
// per shell, including a cavity of one operand inside the other operand.
fn disjoint_boundaries(
    topo: &Topology,
    pairs: [(SolidId, &Body<'_>); 2],
    gap: f64,
) -> Result<(f64, f64), OperationsError> {
    let mut kept = Vec::new();
    for (source, target) in pairs {
        let triangles = target.triangles(topo)?;
        for id in solid_faces(topo, source)? {
            let wire = topo.wire(topo.face(id)?.outer_wire())?;
            let edge = wire
                .edges()
                .first()
                .ok_or(OperationsError::ExactOnlyUnattainable)?;
            let point = topo.vertex(topo.edge(edge.edge())?.start())?.point();
            if inside_polyhedron(&triangles, point)? {
                kept.push(id);
            }
        }
    }
    if kept.is_empty() {
        return Ok((0.0, gap));
    }
    overlap(
        faces_signed_volume(topo, &kept, MASS_PROPERTIES_GAUSS_ORDER)
            .ok_or(OperationsError::ExactOnlyUnattainable)?,
    )
}

// Expanding a point into a ball reduces its clearance by exactly the
// radius, down to zero. A strict penetration still needs the shared volume.
fn ball_against(
    topo: &Topology,
    ball: &SphericalSurface,
    other: SolidId,
    body: &Body<'_>,
) -> Result<Option<(f64, f64)>, OperationsError> {
    let p = ball.center();
    let nearest = point_to_material_distance(topo, p, other)?;
    let mut gap = nearest.distance - ball.radius();
    // Projection error can scale with the wall radius, even for a
    // small ball. Prefer the radial calculation for every qualified
    // exterior point, before comparing with the ball radius.
    if nearest.distance > 0.0
        && let Some(g) = cylinder_gap(body, ball)?
    {
        gap = g;
    } else if gap.abs() <= 32.0 * f64::EPSILON * ball.radius() {
        // The coordinates of a projected foot may have rounded. Only
        // take their exact power at a stored polyhedron vertex or an
        // unchanged, axis-normal planar foot. Otherwise use the carrier.
        if body
            .faces
            .iter()
            .all(|f| matches!(f.surface(), FaceSurface::Plane { .. }))
            && (body.vertices.contains(&nearest.point_b)
                || (0..3)
                    .filter(|&i| (p.0[i] - nearest.point_b.0[i]).abs() > 0.0)
                    .count()
                    == 1)
        {
            gap = radial_gap(p, nearest.point_b, nearest.distance, ball.radius(), 0.0)?;
        } else {
            return Err(OperationsError::ExactOnlyUnattainable);
        }
    }
    Ok((gap >= 0.0).then_some((0.0, gap)))
}

// A positive point distance on a cylinder above already requires the
// complete revolution with two circular rims. Between those rims, an
// axis-aligned wall admits an exact radial comparison without forming
// the rounded wall projection. Beyond them the rim or cap is closer.
fn cylinder_gap(body: &Body<'_>, ball: &SphericalSurface) -> Result<Option<f64>, OperationsError> {
    let Some(c) = body.faces.iter().find_map(|f| match f.surface() {
        FaceSurface::Cylinder(c) => Some(c),
        FaceSurface::Plane { .. }
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_)
        | FaceSurface::Nurbs(_) => None,
    }) else {
        return Ok(None);
    };
    let Some(i) = c
        .axis()
        .0
        .iter()
        .position(|x| x.abs().to_bits() == 1.0_f64.to_bits())
    else {
        return Ok(None);
    };
    if (0..3).any(|j| j != i && c.axis().0[j] != 0.0) {
        return Ok(None);
    }
    let p = ball.center();
    let mut center = c.origin();
    center.0[i] = p.0[i];
    let lo = body
        .vertices
        .iter()
        .map(|v| v.0[i])
        .fold(f64::INFINITY, f64::min);
    let hi = body
        .vertices
        .iter()
        .map(|v| v.0[i])
        .fold(f64::NEG_INFINITY, f64::max);
    if p.0[i] < lo || p.0[i] > hi {
        let power = sphere_power_at(p, center, Vec3::new(0., 0., 0.), c.radius())
            .ok_or(OperationsError::ExactOnlyUnattainable)?;
        if power > 0.0 {
            // The closest point is on the circular rim. Neither the
            // infinite wall nor the cap plane certifies this contact.
            return Ok(None);
        }
        let mut foot = p;
        foot.0[i] = p.0[i].clamp(lo, hi);
        return radial_gap(p, foot, (p - foot).length(), ball.radius(), 0.0).map(Some);
    }
    radial_gap(
        p,
        center,
        (p - center).length(),
        c.radius().max(ball.radius()),
        c.radius().min(ball.radius()),
    )
    .map(Some)
}

// Subtracting a radius from a rounded norm can turn a short
// clearance into contact. In that band rationalize the difference
// using the exact-sign power of the stored points. Preserve the tail
// of the radius sum as well (large >= small). Refuse an unresolved
// cancellation against that tail instead of certifying a zero gap.
fn radial_gap(
    p: Point3,
    q: Point3,
    distance: f64,
    large: f64,
    small: f64,
) -> Result<f64, OperationsError> {
    let approx = (distance - large) - small;
    if approx.abs() > 32.0 * f64::EPSILON * large {
        return Ok(approx);
    }
    let radius = large + small;
    let tail = small - (radius - large);
    let power = sphere_power_at(p, q, Vec3::new(0., 0., 0.), radius)
        .ok_or(OperationsError::ExactOnlyUnattainable)?;
    let residual = (-2.0 * radius).mul_add(tail, power) - tail * tail;
    if tail != 0.0 && residual.abs() <= 8.0 * f64::EPSILON * power.abs() {
        return Err(OperationsError::ExactOnlyUnattainable);
    }
    let gap = residual / (distance + radius);
    if !gap.is_finite() || (gap == 0.0 && residual != 0.0) {
        return Err(OperationsError::ExactOnlyUnattainable);
    }
    Ok(gap)
}

fn balls(a: &SphericalSurface, b: &SphericalSurface) -> Result<(f64, f64), OperationsError> {
    let delta = a.center() - b.center();
    let d = delta.x().hypot(delta.y()).hypot(delta.z());
    if !d.is_finite() {
        return Err(OperationsError::ExactOnlyUnattainable);
    }
    let large = a.radius().max(b.radius());
    let small = a.radius().min(b.radius());
    let gap = radial_gap(a.center(), b.center(), d, large, small)?;
    if gap >= 0.0 {
        return Ok((0.0, gap));
    }
    if d - large <= -small {
        return overlap(4.0 * PI / 3.0 * small.powi(3));
    }
    // The radical plane splits the lens into two caps. Factor their
    // heights to avoid subtracting nearly equal squared radii.
    let depth = -gap;
    let diff = large - small;
    let cap = |r: f64, h: f64| PI * h * h * (r - h / 3.0);
    let h = 0.5 * depth * ((d - diff) / d);
    let k = 0.5 * depth * (1.0 + diff / d);
    overlap(cap(large, h) + cap(small, k))
}
