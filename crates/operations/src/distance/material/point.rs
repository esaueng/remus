//! Point projection on closed material.

use super::{
    Body, DistanceResult, FaceSurface, OperationsError, Point3, SolidId, Topology, common,
    unresolved,
};
use remus_math::vec::Vec3;
use remus_topology::edge::EdgeCurve;

/// Closest material point on a valid oriented solid.
///
/// Interior points project to themselves. Supports straight-edged planar
/// shells with holes and cavities, balls, ring tori, and full native
/// cylinders and cones. Additional interiors may be certified by all of
/// their oriented face supports. Native builds bound the distance to any
/// other trimmed boundary globally, to within 2.5e-8 plus how far its
/// stored edges stray from their faces (at most 1e-7).
///
/// # Errors
/// Refuses unsupported minima, nonfinite inputs or unresolved membership.
pub fn point_to_material_distance(
    topo: &Topology,
    point: Point3,
    solid_id: SolidId,
) -> Result<DistanceResult, OperationsError> {
    points_to_material_distance(topo, &[point], solid_id)?
        .pop()
        .ok_or_else(unresolved)
}

/// Project a batch onto closed material, preserving input order.
///
/// The batch shares the oriented supports, planar triangle fans, distance
/// bounds and scratch storage, or a single analytic profile.
///
/// # Errors
/// As for [`point_to_material_distance`]. An unresolved point fails the batch.
pub fn points_to_material_distance(
    topo: &Topology,
    points: &[Point3],
    solid_id: SolidId,
) -> Result<Vec<DistanceResult>, OperationsError> {
    if points.iter().any(|p| !p.0.iter().all(|x| x.is_finite())) {
        return Err(unresolved());
    }
    let body = Body::prepare(topo, solid_id)?;
    let results = closed_form(topo, points, solid_id, &body);
    // Bodies without a closed form: a global bound over the whole trimmed
    // boundary, met by a proven point of it. Whatever it leaves open keeps
    // the refusal.
    #[cfg(not(target_arch = "wasm32"))]
    if results.is_err()
        && let Ok(Some(found)) = super::certified::points(topo, points, solid_id)
    {
        return Ok(found);
    }
    results
}

fn closed_form(
    topo: &Topology,
    points: &[Point3],
    solid_id: SolidId,
    body: &Body<'_>,
) -> Result<Vec<DistanceResult>, OperationsError> {
    if body
        .faces
        .iter()
        .all(|f| matches!(f.surface(), FaceSurface::Plane { .. }))
    {
        let triangles = body.triangles(topo)?;
        let prepared = remus_check::distance::PreparedDistanceSolid::prepare(topo, solid_id)?;
        let mut scratch = remus_check::distance::DistanceScratch::new();
        return points
            .iter()
            .map(|&point| {
                let hit = prepared.query(point, &mut scratch)?;
                if hit.distance == 0.0 || super::inside_polyhedron(&triangles, point)? {
                    Ok(common(point))
                } else {
                    result(point, hit.point_b)
                }
            })
            .collect();
    }
    if !body.supports_interior {
        return Err(unresolved());
    }
    // A closed shell lying entirely on one regular connected carrier
    // covers it. No face-trim or synthetic seam projection is necessary.
    if let FaceSurface::Sphere(s) = body.faces[0].surface()
        && body.faces.iter().all(|f| {
            matches!(f.surface(),FaceSurface::Sphere(other)
            if s.center()==other.center() && s.radius().to_bits()==other.radius().to_bits())
        })
    {
        return points
            .iter()
            .map(|&p| ball(p, s.center(), Vec3::new(0.0, 0.0, 0.0), s.radius()))
            .collect();
    }
    if let FaceSurface::Torus(t) = body.faces[0].surface() {
        return points
            .iter()
            .map(|&p| ball(p, t.center(), super::tube_offset(t, p), t.minor_radius()))
            .collect();
    }
    let profile = revolution(topo, body);
    points
        .iter()
        .map(|&p| {
            if body.strictly_inside(p) {
                return Ok(common(p));
            }
            let project = profile.as_ref().map_err(|_| unresolved())?;
            project(p)
        })
        .collect()
}

fn ball(
    point: Point3,
    center: Point3,
    offset: Vec3,
    radius: f64,
) -> Result<DistanceResult, OperationsError> {
    let (base, tail) = two_sum(center - Point3::new(0.0, 0.0, 0.0), offset);
    let (diff, low) = two_sum(point - Point3::new(0.0, 0.0, 0.0), -base);
    let (shifted, residual) = two_sum(diff, -tail);
    let v = shifted + (low + residual);
    let length = v.length();
    if !radius.is_finite() || radius <= 0.0 || !length.is_finite() {
        return Err(unresolved());
    }
    // A rounded subtraction or norm can absorb an entire clearance. In
    // that band determine membership by sphere power, then measure a
    // short gap from the query instead of subtracting two large lengths.
    let band = 32.0 * f64::EPSILON * radius;
    if (length - radius).abs() <= band {
        let power = |p| {
            remus_math::analytic_intersection::sphere_power_at(p, center, offset, radius)
                .ok_or_else(unresolved)
        };
        let signed = power(point)?;
        if signed <= 0.0 {
            return Ok(common(point));
        }
        let gap = signed / (length + radius);
        let hit = result(point, point - v.normalize()? * gap)?;
        let tolerance = remus_math::tolerance::Tolerance::new().linear;
        if hit.distance == 0.0
            || (hit.distance - gap).abs() > tolerance
            || power(hit.point_b)?.abs() > 2.0 * radius * tolerance
        {
            return Err(unresolved());
        }
        return Ok(hit);
    }
    if length <= radius {
        return Ok(common(point));
    }
    place(point, center, offset, v.normalize()? * radius)
}

// Round only the final witness into the world frame. Check the return
// translation against the local projection: a large placement may swallow
// even an entire radius. In that case no such witness can be returned.
// Keep the offset and displacement separate through this check. On a
// thin torus even the *local* sum may lose the entire tube radius.
fn place(
    point: Point3,
    origin: Point3,
    offset: Vec3,
    local: Vec3,
) -> Result<DistanceResult, OperationsError> {
    // Accumulate origin and offset first, retaining their rounding errors.
    // Either pair may cancel. Reconstructing the residual by subtracting
    // the origin from the rounded witness would lose a small displacement.
    let (base, low) = two_sum(origin - Point3::new(0.0, 0.0, 0.0), offset);
    let (high, tail) = two_sum(base, local);
    let (delta, remainder) = two_sum(low, tail);
    let (world, error) = two_sum(high, delta);
    let residual = error + remainder;
    let tolerance = remus_math::tolerance::Tolerance::new().linear;
    let roundoff = 32.0 * f64::EPSILON * local.length().max(1.0);
    let loss = residual.length();
    if !loss.is_finite() || loss > tolerance {
        return Err(unresolved());
    }
    // Ordinary placements permit world-coordinate rounding. Where the
    // world grid itself is coarser than the modeling tolerance, qualify
    // each affected coordinate against the local displacement instead.
    for (coordinate, error) in world.0.into_iter().zip(residual.0) {
        if coordinate.abs().next_up() - coordinate.abs() > tolerance && error.abs() > roundoff {
            return Err(unresolved());
        }
    }
    result(point, Point3::new(0.0, 0.0, 0.0) + world)
}

// Error-free componentwise addition for finite, non-overflowing coordinates.
fn two_sum(a: Vec3, b: Vec3) -> (Vec3, Vec3) {
    let sum = a + b;
    let b_part = sum - a;
    (sum, (a - (sum - b_part)) + (b - b_part))
}

fn result(point: Point3, target: Point3) -> Result<DistanceResult, OperationsError> {
    let distance = (point - target).length();
    if !distance.is_finite() {
        return Err(unresolved());
    }
    Ok(DistanceResult {
        distance,
        point_a: point,
        point_b: target,
    })
}

// For a full solid of revolution a nearest point has the query's
// azimuth. The meridian section has two disks (one possibly a point)
// and a straight generator. Include both ends of the generator.
fn revolution(
    topo: &Topology,
    body: &Body<'_>,
) -> Result<impl Fn(Point3) -> Result<DistanceResult, OperationsError>, OperationsError> {
    let mut rims = Vec::new();
    let mut wall = None;
    for face in &body.faces {
        if !face.inner_wires().is_empty() {
            return Err(unresolved());
        }
        match face.surface() {
            FaceSurface::Plane { .. } => {
                let [oe] = topo.wire(face.outer_wire())?.edges() else {
                    return Err(unresolved());
                };
                let edge = topo.edge(oe.edge())?;
                let EdgeCurve::Circle(circle) = edge.curve() else {
                    return Err(unresolved());
                };
                let (a, b) = edge.strict_domain().map_err(|_| unresolved())?;
                if !edge.is_closed()
                    || ((b - a).abs() - std::f64::consts::TAU).abs() > 64.0 * f64::EPSILON
                {
                    return Err(unresolved());
                }
                rims.push((circle.center(), circle.radius()));
            }
            surface @ (FaceSurface::Cylinder(_) | FaceSurface::Cone(_)) => {
                if wall.replace(surface).is_some() {
                    return Err(unresolved());
                }
            }
            FaceSurface::Sphere(_) | FaceSurface::Nurbs(_) | FaceSurface::Torus(_) => {
                return Err(unresolved());
            }
        }
    }
    let (axis, x, y) = match wall {
        Some(FaceSurface::Cylinder(c)) => (c.axis(), c.x_axis(), c.y_axis()),
        Some(FaceSurface::Cone(c)) => {
            if rims.len() == 1 {
                rims.push((c.apex(), 0.0));
            }
            (c.axis(), c.x_axis(), c.y_axis())
        }
        None
        | Some(
            FaceSurface::Sphere(_)
            | FaceSurface::Nurbs(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Plane { .. },
        ) => return Err(unresolved()),
    };
    let &[(a, r), (b, s)] = rims.as_slice() else {
        return Err(unresolved());
    };
    // Two circular sections of the same cylinder or cone are normal to
    // its axis. The single connected wall closes the space between them.
    let span = b - a;
    let height = span.dot(axis);
    if !height.is_finite() || height == 0.0 {
        return Err(unresolved());
    }
    Ok(move |point: Point3| {
        let v = point - a;
        let station = v.dot(axis) / height;
        let rho = v.dot(x).hypot(v.dot(y));
        if (0.0..=1.0).contains(&station) && rho <= r + (s - r) * station {
            return Ok(common(point));
        }
        let (sin, cos) = v.dot(y).atan2(v.dot(x)).sin_cos();
        let radial = x * cos + y * sin;
        if station <= 0.0 && rho <= r {
            return place(point, a, Vec3::new(0.0, 0.0, 0.0), radial * rho);
        }
        if station >= 1.0 && rho <= s {
            return place(point, b, Vec3::new(0.0, 0.0, 0.0), radial * rho);
        }
        let start = radial * r;
        let generator = span + radial * s - start;
        let t = (v - start).dot(generator) / generator.length_squared();
        let t = t.clamp(0.0, 1.0);
        place(point, a, span * t, radial * (r + (s - r) * t))
    })
}
