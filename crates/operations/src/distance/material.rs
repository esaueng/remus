//! Clearance of closed sets. A boundary minimum is an upper bound until
//! containment has been excluded in *both* directions.

use super::{DistanceResult, solid_to_solid_distance};
use crate::OperationsError;
use remus_math::predicates::{orient2d, orient3d};
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::explorer::{solid_faces, solid_vertices};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;

#[cfg(not(target_arch = "wasm32"))]
mod cavity;
#[cfg(not(target_arch = "wasm32"))]
mod certified;
#[cfg(not(target_arch = "wasm32"))]
mod convex;
#[cfg(not(target_arch = "wasm32"))]
pub(super) mod interference;
mod point;
#[cfg(not(target_arch = "wasm32"))]
mod prism;
mod revolved;
pub use point::{point_to_material_distance, points_to_material_distance};

#[cfg(test)]
mod tests;

fn unresolved() -> OperationsError {
    remus_check::CheckError::DistanceFailed("material containment unresolved".into()).into()
}

fn common(point: Point3) -> DistanceResult {
    DistanceResult {
        distance: 0.0,
        point_a: point,
        point_b: point,
    }
}

/// Minimum distance between closed material sets of valid oriented solids.
///
/// A shared point (including a point in both interiors) witnesses zero.
/// A separated pair returns the boundary minimum after excluding containment.
///
/// Pairs without a closed form are searched on native builds: the answer is
/// a proven pair of points no more than 2.5e-8 (a quarter of the linear
/// tolerance) above a lower bound over both whole boundaries, plus how far
/// the stored edges stray from their faces, at most 1e-7 on each body.
/// Bodies whose edges stray farther keep the refusal. There zero is only
/// ever a proven common point: bodies that rounding cannot tell from touching
/// are refused without one.
///
/// # Errors
/// Refuses unsupported global minima or unresolved containment. A failed
/// interior search never establishes separation.
pub fn material_distance(
    topo: &Topology,
    solid_a: SolidId,
    solid_b: SolidId,
) -> Result<DistanceResult, OperationsError> {
    let a = Body::prepare(topo, solid_a)?;
    let b = Body::prepare(topo, solid_b)?;
    let result = prepared_distance(topo, solid_a, solid_b, &a, &b);
    // Straight spline prisms (planar caps, freeform walls) have no certified
    // boundary minimum. Only after that refusal, a proven common interior
    // point settles overlap. Anything unproven keeps the original refusal.
    #[cfg(not(target_arch = "wasm32"))]
    if result.is_err()
        && let Ok(Some(p)) = prism::shared_interior(topo, (solid_a, &a), (solid_b, &b))
    {
        return Ok(common(p));
    }
    // Any other pair: a global bound over both trimmed boundaries, met by a
    // proven pair of points. A pair it leaves open keeps the refusal too.
    #[cfg(not(target_arch = "wasm32"))]
    if result.is_err()
        && let Ok(Some(hit)) = certified::pair(topo, solid_a, solid_b)
    {
        return Ok(hit.result);
    }
    result
}

fn prepared_distance(
    topo: &Topology,
    solid_a: SolidId,
    solid_b: SolidId,
    a: &Body<'_>,
    b: &Body<'_>,
) -> Result<DistanceResult, OperationsError> {
    for (source, target) in [(a, b), (b, a)] {
        for &p in &source.vertices {
            if target.strictly_inside(p) {
                return Ok(common(p));
            }
        }
    }
    // Cylinders, frustums and cones on parallel axes have a closed-form
    // minimum. Settle them before the iterative interior search.
    if let Some(hit) = revolved::parallel_pair(topo, a, b)? {
        return Ok(hit);
    }
    if let Some(p) = shared_interior(a, b) {
        return Ok(common(p));
    }
    // Curved convex pairs, and a ball beside a ring torus, have certified
    // closed-form or support-function minima the boundary search lacks.
    // The general refusal stands wherever that certificate does not close.
    let boundary = match solid_to_solid_distance(topo, solid_a, solid_b) {
        Ok(boundary) => boundary,
        Err(error) => {
            #[cfg(not(target_arch = "wasm32"))]
            if let Some(hit) = convex::separated_pair(topo, (solid_a, a), (solid_b, b))? {
                return Ok(hit);
            }
            // A ball floating in a spherical cavity of the other body.
            #[cfg(not(target_arch = "wasm32"))]
            if let Some(hit) = cavity::ball_in_cavity(topo, (solid_a, a), (solid_b, b))? {
                return Ok(hit);
            }
            return Err(error);
        }
    };
    if boundary.distance == 0.0 {
        return Ok(boundary);
    }

    // A positive, certified boundary minimum for two spherical shells
    // means they are complete and either nested or externally disjoint.
    // The smaller ball's centre distinguishes the two, even when a rim
    // vertex lies less than one linear tolerance from the other sphere.
    if let (FaceSurface::Sphere(sa), FaceSurface::Sphere(sb)) =
        (a.faces[0].surface(), b.faces[0].surface())
    {
        let (small, large) = if sa.radius() <= sb.radius() {
            (sa, sb)
        } else {
            (sb, sa)
        };
        // Avoid unscaled squared products at extreme sizes. Only the
        // narrow rounding band needs an exact sign.
        let d = small.center() - large.center();
        let separation = d.x().hypot(d.y()).hypot(d.z());
        let gap = separation - large.radius();
        let bound = 32.0 * f64::EPSILON * large.radius();
        if gap.abs() > bound {
            return Ok(if gap.is_sign_negative() {
                common(small.center())
            } else {
                boundary
            });
        }
        // At the exponent ceiling, bring the radius and the nearly
        // equal separation below 2^480 before squaring. Preserve every
        // stored coordinate through the power-of-two change of units.
        let scale = if large.radius() > 2.0_f64.powi(480) {
            2.0_f64.powi(-544)
        } else {
            1.0
        };
        let scaled = |p: Point3| {
            let mut q = p;
            for v in &mut q.0 {
                let x = *v * scale;
                if (x / scale).to_bits() != v.to_bits() {
                    return Err(unresolved());
                }
                *v = x;
            }
            Ok(q)
        };
        let power = remus_math::analytic_intersection::sphere_power_at(
            scaled(small.center())?,
            scaled(large.center())?,
            Vec3::new(0.0, 0.0, 0.0),
            large.radius() * scale,
        )
        .ok_or_else(unresolved)?;
        return Ok(if power <= 0.0 {
            common(small.center())
        } else {
            boundary
        });
    }

    // Disjoint boundaries: membership is constant on each connected
    // component. Cover all components (including every cavity) by testing
    // their vertices. Overlap would put some boundary in the other body.
    for (source, target) in [(a, b), (b, a)] {
        let triangles = target.triangles(topo)?;
        for &p in &source.vertices {
            if inside_polyhedron(&triangles, p)? {
                return Ok(common(p));
            }
        }
    }
    Ok(boundary)
}

struct Body<'a> {
    faces: Vec<&'a Face>,
    vertices: Vec<Point3>,
    supports_interior: bool,
}

impl<'a> Body<'a> {
    fn prepare(topo: &'a Topology, id: SolidId) -> Result<Self, OperationsError> {
        let solid = topo.solid(id)?;
        for sid in std::iter::once(solid.outer_shell()).chain(solid.inner_shells().iter().copied())
        {
            let shell = topo.shell(sid)?;
            if shell.is_empty() {
                return Err(unresolved());
            }
            remus_topology::validation::validate_shell_closed(shell, topo)?;
        }
        let faces = solid_faces(topo, id)?
            .into_iter()
            .map(|fid| topo.face(fid))
            .collect::<Result<Vec<_>, _>>()?;
        let vertices = solid_vertices(topo, id)?
            .into_iter()
            .map(|vid| topo.vertex(vid).map(remus_topology::vertex::Vertex::point))
            .collect::<Result<Vec<_>, _>>()?;
        if vertices.is_empty() || vertices.iter().any(|p| !p.0.iter().all(|x| x.is_finite())) {
            return Err(unresolved());
        }
        let supports_interior = solid.inner_shells().is_empty()
            && faces.iter().all(|f| match f.surface() {
                FaceSurface::Plane { .. } => true,
                FaceSurface::Nurbs(_) => false,
                FaceSurface::Torus(t) => {
                    faces.len() == 1
                        && !f.is_reversed()
                        && t.major_radius().is_finite()
                        && t.major_radius() > t.minor_radius()
                        && t.minor_radius() > 0.0
                        && native_torus(topo, f)
                }
                FaceSurface::Cylinder(_) | FaceSurface::Sphere(_) | FaceSurface::Cone(_) => {
                    !f.is_reversed()
                }
            });
        Ok(Self {
            faces,
            vertices,
            supports_interior,
        })
    }

    // For a closed oriented boundary, a point on the strict inward side
    // of every tangent plane must be inside: any transverse ray from there
    // through a face interior can only exit, never enter. The inward regions
    // of balls, cylinders and forward cones satisfy every such plane. A
    // complete ring torus is handled separately by its tube inequality.
    fn strictly_inside(&self, p: Point3) -> bool {
        self.supports_interior
            && self.faces.iter().all(|face| {
                let (gap, _, margin) = constraint(face, p);
                gap.is_finite() && gap < -margin
            })
    }

    fn triangles(&self, topo: &Topology) -> Result<Vec<[Point3; 3]>, OperationsError> {
        let mut triangles = Vec::new();
        for f in &self.faces {
            if !matches!(f.surface(), FaceSurface::Plane { .. }) {
                return Err(unresolved());
            }
            for wid in std::iter::once(f.outer_wire()).chain(f.inner_wires().iter().copied()) {
                let edges = topo.wire(wid)?.edges();
                let mut points = Vec::with_capacity(edges.len());
                for oe in edges {
                    let e = topo.edge(oe.edge())?;
                    if !matches!(e.curve(), remus_topology::edge::EdgeCurve::Line) {
                        return Err(unresolved());
                    }
                    points.push(
                        topo.vertex(if oe.is_forward() { e.start() } else { e.end() })?
                            .point(),
                    );
                }
                // Modulo two, triangle fans cancel outside concavities
                // and inner wires subtract holes, regardless of winding.
                for i in 2..points.len() {
                    triangles.push([points[0], points[i - 1], points[i]]);
                }
            }
        }
        Ok(triangles)
    }
}

fn inside_polyhedron(triangles: &[[Point3; 3]], p: Point3) -> Result<bool, OperationsError> {
    let mut inside = false;
    for &[a, b, c] in triangles {
        inside ^= crosses(a, b, c, p)?;
    }
    Ok(inside)
}

// A native torus has one fundamental polygon with two opposed pairs
// of seam uses at a single vertex. A cropped patch is insufficient.
pub fn native_torus(topo: &Topology, face: &Face) -> bool {
    let Ok(wire) = topo.wire(face.outer_wire()) else {
        return false;
    };
    let [a, b, c, d] = wire.edges() else {
        return false;
    };
    let (Ok(u), Ok(v)) = (topo.edge(a.edge()), topo.edge(b.edge())) else {
        return false;
    };
    face.inner_wires().is_empty()
        && wire.is_closed()
        && a.edge() != b.edge()
        && a.edge() == c.edge()
        && b.edge() == d.edge()
        && a.is_forward() != c.is_forward()
        && b.is_forward() != d.is_forward()
        && u.is_closed()
        && v.is_closed()
        && u.start() == v.start()
        && [u, v]
            .iter()
            .all(|e| matches!(e.curve(), remus_topology::edge::EdgeCurve::Line))
}

// Positive Z ray, with projected point perturbed by (+epsilon,+epsilon²)
// to assign shared edges consistently. The ray origin is off the boundary.
#[allow(clippy::float_cmp)] // Exact equality breaks projected ties.
fn crosses(a: Point3, b: Point3, c: Point3, p: Point3) -> Result<bool, OperationsError> {
    let xy = |p: Point3| Point2::new(p.x(), p.y());
    let orientation = orient2d(xy(a), xy(b), xy(c));
    if !orientation.is_finite() {
        return Err(unresolved());
    }
    if orientation == 0.0 {
        return Ok(false);
    }
    for (u, v) in [(a, b), (b, c), (c, a)] {
        let side = orient2d(xy(u), xy(v), xy(p));
        if !side.is_finite() {
            return Err(unresolved());
        }
        let positive = if side == 0.0 {
            u.y() > v.y() || (u.y() == v.y() && v.x() > u.x())
        } else {
            side > 0.0
        };
        if positive != (orientation > 0.0) {
            return Ok(false);
        }
    }
    let height = orient3d(a, b, c, p);
    if height == 0.0 || !height.is_finite() {
        return Err(unresolved());
    }
    Ok((height > 0.0) == (orientation > 0.0))
}

// Use the stored ring frame. Normalizing the residual after removing the
// axial component can point along the axis when the residual is roundoff.
fn tube_offset(t: &remus_math::surfaces::ToroidalSurface, p: Point3) -> Vec3 {
    let v = p - t.center();
    let (sin, cos) = v.dot(t.y_axis()).atan2(v.dot(t.x_axis())).sin_cos();
    (t.x_axis() * cos + t.y_axis() * sin) * t.major_radius()
}

// Signed carrier residual, outward direction and arithmetic exclusion band.
// Keep a generous rounding allowance for far placements, including remote
// cone apices. The band can only refuse an interior witness.
fn constraint(face: &Face, p: Point3) -> (f64, Vec3, f64) {
    let zero = Point3::new(0.0, 0.0, 0.0);
    let unit = |v: Vec3| v.normalize().unwrap_or(Vec3::new(0.0, 0.0, 0.0));
    let (gap, normal, scale) = match face.surface() {
        FaceSurface::Plane { normal, d } => {
            let n = if face.is_reversed() {
                -*normal
            } else {
                *normal
            };
            let gap = normal.dot(p - zero) - d;
            (if face.is_reversed() { -gap } else { gap }, n, d.abs())
        }
        FaceSurface::Sphere(s) => {
            let v = p - s.center();
            (v.length() - s.radius(), unit(v), v.length() + s.radius())
        }
        FaceSurface::Cylinder(c) => {
            let v = p - c.origin();
            let radial = v - c.axis() * v.dot(c.axis());
            (
                radial.length() - c.radius(),
                unit(radial),
                v.length() + c.radius(),
            )
        }
        FaceSurface::Cone(c) => {
            let v = p - c.apex();
            let h = v.dot(c.axis());
            let radial = v - c.axis() * h;
            let (sin, cos) = c.half_angle().sin_cos();
            (
                radial.length() * sin - h * cos,
                unit(radial) * sin - c.axis() * cos,
                v.length(),
            )
        }
        FaceSurface::Torus(t) => {
            let v = p - t.center();
            let tube = v - tube_offset(t, p);
            (
                tube.length() - t.minor_radius(),
                unit(tube),
                v.length() + t.major_radius(),
            )
        }
        FaceSurface::Nurbs(_) => return (f64::NAN, Vec3::new(1.0, 0.0, 0.0), f64::INFINITY),
    };
    (
        gap,
        normal,
        256.0 * f64::EPSILON * (1.0 + scale + (p - zero).length()),
    )
}

// A shallow crossing of two rods need not contain either midpoint or
// any vertex. Their common normal gives a useful seed even for unequal
// radii. Axis spans from vertices only propose stations, never trim bounds.
fn spine(body: &Body<'_>) -> Option<(Point3, Point3, f64)> {
    for f in &body.faces {
        match f.surface() {
            FaceSurface::Sphere(s) => return Some((s.center(), s.center(), s.radius())),
            FaceSurface::Cylinder(c) => {
                let axis = c.axis();
                let origin = c.origin();
                let (lo, hi) = body
                    .vertices
                    .iter()
                    .map(|&v| (v - origin).dot(axis))
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), h| {
                        (lo.min(h), hi.max(h))
                    });
                return Some((origin + axis * lo, origin + axis * hi, c.radius()));
            }
            FaceSurface::Plane { .. }
            | FaceSurface::Torus(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Nurbs(_) => {}
        }
    }
    None
}

fn normal_seed(a: &Body<'_>, b: &Body<'_>) -> Option<Point3> {
    let (a0, a1, ra) = spine(a)?;
    let (b0, b1, rb) = spine(b)?;
    if ![a1 - a0, b1 - b0, a0 - b0]
        .iter()
        .all(|v| v.length().is_finite())
    {
        return None;
    }
    let (_, x, y) = remus_geometry::extrema::segment_segment_distance(a0, a1, b0, b1);
    Some(x + (y - x) * (ra / (ra + rb)))
}

// Cyclic projections propose candidates only. Strict membership is checked
// from scratch against both unmodified bodies before accepting any point.
fn shared_interior(a: &Body<'_>, b: &Body<'_>) -> Option<Point3> {
    if !a.supports_interior || !b.supports_interior {
        return None;
    }
    let mean = |body: &Body<'_>| {
        let start = body.vertices[0];
        let midpoint = start
            + body
                .vertices
                .iter()
                .fold(Vec3::new(0.0, 0.0, 0.0), |sum, &v| sum + (v - start))
                * (1.0 / body.vertices.len() as f64);
        // Closed circular rims contribute a single seam vertex. Remove its
        // radial bias before trying the midpoint of the two axis stations.
        for f in &body.faces {
            match f.surface() {
                FaceSurface::Sphere(s) => return s.center(),
                FaceSurface::Cylinder(c) => {
                    return c.origin() + c.axis() * (midpoint - c.origin()).dot(c.axis());
                }
                FaceSurface::Cone(c) => {
                    return c.apex() + c.axis() * (midpoint - c.apex()).dot(c.axis());
                }
                FaceSurface::Plane { .. } | FaceSurface::Torus(_) | FaceSurface::Nurbs(_) => {}
            }
        }
        midpoint
    };
    let (x, y) = (mean(a), mean(b));
    for mut p in normal_seed(a, b)
        .into_iter()
        .chain([x + (y - x) * 0.5, x, y])
    {
        for _ in 0..48 {
            if a.strictly_inside(p) && b.strictly_inside(p) {
                return Some(p);
            }
            for f in a.faces.iter().chain(&b.faces) {
                let (gap, n, margin) = constraint(f, p);
                if gap >= -margin {
                    p = p - n * (gap + 4.0 * margin);
                }
            }
        }
    }
    None
}
