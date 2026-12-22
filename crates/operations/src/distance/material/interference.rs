//! Pair measurements on closed material, without editing the caller's arena.

use super::{
    Body, FaceSurface, OperationsError, SolidId, Topology, inside_polyhedron,
    point_to_material_distance, prepared_distance, solid_to_solid_distance,
};
use crate::measure::{MASS_PROPERTIES_GAUSS_ORDER, faces_signed_volume};
use remus_check::distance::complete_sphere;
use remus_math::aabb::Aabb3;
use remus_math::analytic_intersection::sphere_power_at;
use remus_math::compact_sort::CompactSort;
use remus_math::predicates::orient3d;
use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::explorer::solid_faces;
use std::f64::consts::PI;

#[cfg(test)]
mod tests;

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
                .ok_or(OperationsError::ExactOnlyUnattainable { cause: None })
        };
        let (x, y) = (bounds(&left)?, bounds(&right)?);
        // For straight edges these boxes enclose all the material. Disjoint
        // boxes exclude containment without building either triangle fan.
        if !x.intersects(y) {
            return if gap > 0.0 {
                Ok(Some((0.0, gap)))
            } else {
                Err(OperationsError::ExactOnlyUnattainable { cause: None })
            };
        }
        if gap > 0.0 {
            return disjoint_boundaries(topo, [(a, &right), (b, &left)], gap).map(Some);
        }
        // A common point on a separating coordinate plane proves contact,
        // including where the regularized boolean would have no solid.
        if (0..3).any(|i| x.max.0[i] <= y.min.0[i] || y.max.0[i] <= x.min.0[i])
            || supporting_plane(topo, (&left, x), (&right, y))?
        {
            return Ok(Some((0.0, 0.0)));
        }
    } else {
        let gap = match prepared_distance(topo, a, b, &left, &right) {
            Ok(hit) => hit.distance,
            // Only a certified gap settles the pair here: contact and overlap
            // without a closed form stay refused.
            Err(error) => match super::certified::pair(topo, a, b) {
                Ok(Some(hit)) if hit.distance > 0.0 => hit.distance,
                Ok(_) | Err(_) => return Err(error),
            },
        };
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
fn supporting_plane(
    topo: &Topology,
    (a, x): (&Body<'_>, Aabb3),
    (b, y): (&Body<'_>, Aabb3),
) -> Result<bool, OperationsError> {
    let left = a.triangles(topo)?;
    let right = b.triangles(topo)?;
    if left
        .into_iter()
        .chain(right)
        .any(|plane| separates(plane, a, b))
    {
        return Ok(true);
    }
    Ok(separating_corners((a, x), (b, y)))
}

// Whether the plane through three stored points holds every vertex of one
// body on its closed side and every vertex of the other on the opposite
// closed side, each body with at least one vertex strictly off the plane.
// The signs are exact, so the hulls of the vertices, which hold all the
// material of a straight-edged polyhedron, share no interior point.
fn separates([p, q, r]: [Point3; 3], a: &Body<'_>, b: &Body<'_>) -> bool {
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
    first != 0 && side(b) == -first
}

/// Vertices of each body, nearest the other body's box first, tried as
/// corners of a separating plane.
const NEAR_VERTICES: usize = 8;

// Placing two parts face to face rounds each stored vertex on its own, so
// neither body need have a face whose fan triangle the other body's
// vertices respect. A plane through any three stored vertices, of either
// body or of both, certifies contact as exactly as a fan triangle does.
// Should two vertex sets, neither flat, admit a separating plane, one
// passes through three of their points (an extreme ray of the cone of
// separating planes), so trying every triple of the vertices nearest the
// contact finds it when its vertices are among them. Bodies of at most
// `NEAR_VERTICES` vertices each (blocks, wedges) have every triple tried,
// at most 560 planes: a pair of blocks refused here shares interior points
// of its vertex hulls. Larger bodies try only their nearest vertices, so
// a missed plane refuses. Nothing here widens a plane: material shared by
// any margin, however thin, is never read as contact. Rounding that tilts
// faces into each other leaves no separating plane, and the pair goes on
// to the exact intersection, which measures it or refuses.
fn separating_corners((a, x): (&Body<'_>, Aabb3), (b, y): (&Body<'_>, Aabb3)) -> bool {
    let near = |body: &Body<'_>, other: Aabb3| {
        let mut order: Vec<(f64, usize)> = body
            .vertices
            .iter()
            .enumerate()
            .map(|(i, &v)| (other.distance_squared_to_point(v), i))
            .collect();
        // The order only chooses which corners are tried; it decides nothing.
        order.compact_sort_by(|s, t| s.0.total_cmp(&t.0).then(s.1.cmp(&t.1)));
        order
            .into_iter()
            .take(NEAR_VERTICES)
            .map(|(_, i)| body.vertices[i])
            .collect::<Vec<_>>()
    };
    let corners = [near(a, y), near(b, x)].concat();
    let n = corners.len();
    (0..n).any(|i| {
        (i + 1..n)
            .any(|j| (j + 1..n).any(|k| separates([corners[i], corners[j], corners[k]], a, b)))
    })
}

fn overlap(volume: f64) -> Result<(f64, f64), OperationsError> {
    if volume.is_finite() && volume > 0.0 {
        Ok((volume, 0.0))
    } else {
        Err(OperationsError::ExactOnlyUnattainable { cause: None })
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
                .ok_or(OperationsError::ExactOnlyUnattainable { cause: None })?;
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
            .ok_or(OperationsError::ExactOnlyUnattainable { cause: None })?,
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
            return Err(OperationsError::ExactOnlyUnattainable { cause: None });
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
            .ok_or(OperationsError::ExactOnlyUnattainable { cause: None })?;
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
        .ok_or(OperationsError::ExactOnlyUnattainable { cause: None })?;
    let residual = (-2.0 * radius).mul_add(tail, power) - tail * tail;
    if tail != 0.0 && residual.abs() <= 8.0 * f64::EPSILON * power.abs() {
        return Err(OperationsError::ExactOnlyUnattainable { cause: None });
    }
    let gap = residual / (distance + radius);
    if !gap.is_finite() || (gap == 0.0 && residual != 0.0) {
        return Err(OperationsError::ExactOnlyUnattainable { cause: None });
    }
    Ok(gap)
}

fn balls(a: &SphericalSurface, b: &SphericalSurface) -> Result<(f64, f64), OperationsError> {
    let delta = a.center() - b.center();
    let d = delta.x().hypot(delta.y()).hypot(delta.z());
    if !d.is_finite() {
        return Err(OperationsError::ExactOnlyUnattainable { cause: None });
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
