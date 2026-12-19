//! Native all-hit queries. A parity vote can discard an even pair or
//! replace a difficult ray. Neither operation preserves distances.

use remus_math::analytic_intersection::intersect_line_torus_contacts;
use remus_math::bvh::Bvh;
use remus_math::compact_sort::CompactSort;
use remus_math::intersect::ContactKind;
use remus_math::ray::RayHit;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use super::{CapHolesRead, PreparedFaceTrim, cylinder_cap_band::CylinderCapBand, ray_surface};
use crate::CheckError;
use crate::distance::{edge, face_bounds::FaceBound, plane_trim::PlanarTrim};

fn refused(message: &str) -> CheckError {
    CheckError::ClassificationFailed(message.into())
}

/// Sorted forward distances to the trimmed faces of a solid, one list per
/// input ray in order.
///
/// Directions need not be normalized. Distances are in model length units,
/// excluding the origin. Shared edges and vertices can
/// contribute once per incident face. Isolated touches may be omitted.
///
/// Supports planar faces, spherical caps, cylindrical and conical patches
/// and ring tori with supported trims. Includes all cavity shells.
///
/// # Errors
///
/// Refuses the batch on invalid topology, non-finite or zero directions,
/// non-finite origins, unsupported surfaces or trims (including freeform
/// faces), overlaps and unresolved root or trim decisions.
pub fn solid_ray_distances(
    topo: &Topology,
    solid: SolidId,
    rays: &[(Point3, Vec3)],
) -> Result<Vec<Vec<f64>>, CheckError> {
    if rays.is_empty() {
        topo.solid(solid)?;
        return Ok(Vec::new());
    }
    let mut faces = Vec::new();
    let mut bounds = Vec::new();
    let mut mandatory = Vec::new();
    for id in solid_faces(topo, solid)? {
        let surface = topo.face(id)?.surface();
        let trim = Trim::prepare(topo, id, surface)?;
        let bound = FaceBound::build(topo, id)?;
        if bound.prunable {
            bounds.push((faces.len(), bound.aabb.expanded(Tolerance::new().linear)));
        } else {
            // In particular a cylinder or cone can bulge past its edges.
            mandatory.push(faces.len());
        }
        faces.push((id, surface, trim));
    }
    let bvh = Bvh::build(&bounds);
    let mut candidates = Vec::new();
    rays.iter()
        .map(|&(origin, direction)| {
            let ray = Ray::new(origin, direction)?;
            bvh.query_ray_into(origin, ray.unit, &mut candidates);
            let mut distances = Vec::new();
            for &index in candidates.iter().chain(&mandatory) {
                let (id, surface, trim) = &faces[index];
                ray.intersect(topo, *id, surface, |t| {
                    if !t.is_finite() {
                        return Err(refused("non-finite ray distance"));
                    }
                    if t > 0.0 {
                        let point = origin + ray.unit * t;
                        if !point.0.into_iter().all(f64::is_finite) {
                            return Err(refused("non-finite ray hit"));
                        }
                        if trim.contains(topo, *id, point, t, &ray)? {
                            distances.push(t);
                        }
                    }
                    Ok(())
                })?;
            }
            distances.compact_sort_unstable_by(f64::total_cmp);
            Ok(distances)
        })
        .collect()
}

struct Ray {
    origin: Point3,
    unit: Vec3,
    scaled: Vec3,
}

impl Ray {
    fn new(origin: Point3, direction: Vec3) -> Result<Self, CheckError> {
        if !origin.0.into_iter().chain(direction.0).all(f64::is_finite) {
            return Err(refused("non-finite ray"));
        }
        // Slab tests and the quadric solvers cannot distinguish adjacent
        // crossings at model tolerance once coordinate spacing exceeds it.
        if origin
            .0
            .into_iter()
            .any(|x| x.abs().next_up() - x.abs() > Tolerance::new().linear)
        {
            return Err(refused("ray origin exceeds model resolution"));
        }
        // Divide componentwise, even when the reciprocal would overflow.
        let scale = direction.0.into_iter().map(f64::abs).fold(0.0, f64::max);
        if scale == 0.0 {
            return Err(refused("zero ray direction"));
        }
        let unit = Vec3::new(
            direction.x() / scale,
            direction.y() / scale,
            direction.z() / scale,
        )
        .normalize()?;
        if (0..3).any(|i| direction.0[i] != 0.0 && unit.0[i] == 0.0) {
            return Err(refused("ray direction component underflow"));
        }
        // A common power of two retains the input line for compensated
        // evaluation near a cap rim. Normalizing can rotate a distant
        // ray enough to put the reconstructed crossing on the other cap.
        let power = f64::from_bits(scale.to_bits() & 0x7ff0_0000_0000_0000).max(f64::MIN_POSITIVE);
        let scaled = Vec3::new(
            direction.x() / power,
            direction.y() / power,
            direction.z() / power,
        );
        Ok(Self {
            origin,
            unit,
            scaled,
        })
    }

    // Re-anchor the supplied line at the approximate root, on the
    // scale of the ball. Keep the low part of origin - center and fuse
    // the cancellation with the travel. One Newton correction removes
    // the residual along the line. Decline an ill-conditioned update.
    fn local_sphere_hit(
        &self,
        distance: f64,
        center: Point3,
        radius: f64,
    ) -> Result<Vec3, CheckError> {
        let parameter = distance / self.scaled.length();
        let component = |i: usize| {
            let a = self.origin.0[i];
            let b = -center.0[i];
            let high = a + b;
            let part = high - a;
            let low = (a - (high - part)) + (b - part);
            self.scaled.0[i].mul_add(parameter, high) + low
        };
        let q = Vec3::new(component(0), component(1), component(2));
        let slope = q.dot(self.unit);
        let correction = (radius - q.length()) * (radius / slope);
        if !correction.is_finite() || correction.abs() > 0.25 * slope.abs() {
            return Err(refused("unresolved sphere rim crossing"));
        }
        let local = q + self.unit * correction;
        if (local.length() - radius).abs() > 16.0 * f64::EPSILON * radius {
            return Err(refused("unresolved sphere rim residual"));
        }
        Ok(local)
    }

    fn intersect(
        &self,
        topo: &Topology,
        id: FaceId,
        surface: &FaceSurface,
        mut accept: impl FnMut(f64) -> Result<(), CheckError>,
    ) -> Result<(), CheckError> {
        let (o, d) = (self.origin, self.unit);
        let roots = match surface {
            FaceSurface::Plane { normal, d: offset } => {
                let denominator = normal.dot(d);
                let numerator = offset - normal.dot(Vec3::new(o.x(), o.y(), o.z()));
                if denominator == 0.0 {
                    return if numerator == 0.0 && !self.misses_disk(topo, id)? {
                        Err(refused("ray lies in a face plane"))
                    } else {
                        Ok(())
                    };
                }
                return accept(numerator / denominator);
            }
            FaceSurface::Torus(torus) => {
                // Even an odd contact can contain three roots. Use the
                // isolation certificate rather than interpreting its parity.
                for contact in intersect_line_torus_contacts(torus, o, d) {
                    if contact.t_hi < 0.0 {
                        continue;
                    }
                    if !contact.resolved {
                        return Err(refused("unresolved line-torus contact"));
                    }
                    accept(contact.t)?;
                }
                return Ok(());
            }
            FaceSurface::Cylinder(c) => {
                // The parity solver treats directions within rounding of
                // parallel as axial. A long wall could still be crossed.
                let axis = c.axis();
                if (d - axis * d.dot(axis)).length() <= 64.0 * f64::EPSILON * d.length()
                    && d != axis
                    && d != -axis
                {
                    return Err(refused("unresolved nearly axial cylinder ray"));
                }
                ray_surface::ray_cylinder(o, d, c)
            }
            FaceSurface::Cone(c) => {
                // An exact coordinate-axis ray on the cone axis meets the
                // double cone only at its apex. Trim it like any other root
                // (the virtual apex of a frustum is outside the face).
                let delta = c.apex() - o;
                if (d == c.axis() || d == -c.axis())
                    && d.0.iter().filter(|&&x| x != 0.0).count() == 1
                    && delta == d * delta.dot(d)
                {
                    return accept(delta.dot(d));
                }
                ray_surface::ray_cone(o, d, c)
            }
            FaceSurface::Sphere(s) => ray_surface::ray_sphere(o, d, s),
            FaceSurface::Nurbs(_) => return Err(refused("freeform ray intersection")),
        };
        for &hit in roots.iter() {
            if hit.kind == ContactKind::Transversal {
                accept(hit.t)?;
            } else if !self.can_omit(surface, hit) {
                if let FaceSurface::Cone(cone) = surface
                    && hit.spread.is_finite()
                    && self.outside_cone_band(topo, id, cone.apex(), cone.axis(), hit)?
                {
                    continue;
                }
                return Err(refused("unresolved ray-quadric contact"));
            }
        }
        Ok(())
    }

    // A coplanar ray outside a round cap has no interval of overlap.
    // Use the enclosing ball so this proof is independent of holes.
    fn misses_disk(&self, topo: &Topology, id: FaceId) -> Result<bool, CheckError> {
        use crate::distance::plane_trim::{CompleteConic, complete_conic_cycle};
        let wire = topo.wire(topo.face(id)?.outer_wire())?;
        if !wire.is_closed() {
            return Ok(false);
        }
        let Some(CompleteConic::Circle(circle)) =
            complete_conic_cycle(topo, wire.edges().iter().copied(), false)?
        else {
            return Ok(false);
        };
        let v = circle.center() - self.origin;
        let closest = v - self.unit * v.dot(self.unit).max(0.0);
        let margin = 64.0 * f64::EPSILON * v.length() + Tolerance::new().linear;
        Ok(closest.length() > circle.radius() + margin)
    }

    // The cone solver retains a finite root window for an ambiguous
    // apex contact. Only discard the entire window if it is separated
    // from the trimmed wall. Axial height is linear along a generator,
    // and its range on a rim is bounded by the whole circle's range.
    fn outside_cone_band(
        &self,
        topo: &Topology,
        id: FaceId,
        apex: Point3,
        axis: Vec3,
        hit: RayHit,
    ) -> Result<bool, CheckError> {
        let origin = self.origin - apex;
        let height = origin.dot(axis) + hit.t * self.unit.dot(axis);
        let margin = hit.spread * 2.0
            + Tolerance::new().linear
            + 128.0 * f64::EPSILON * (origin.length() + hit.t.abs());
        if !height.is_finite() || !margin.is_finite() {
            return Ok(false);
        }
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        let mut include = |point: Point3, radius: f64| {
            let v = point - apex;
            let h = v.dot(axis);
            let error = 64.0 * f64::EPSILON * v.length();
            lo = lo.min(h - radius - error);
            hi = hi.max(h + radius + error);
        };
        for oe in topo.wire(topo.face(id)?.outer_wire())?.edges() {
            let edge = topo.edge(oe.edge())?;
            include(topo.vertex(edge.start())?.point(), 0.0);
            include(topo.vertex(edge.end())?.point(), 0.0);
            match edge.curve() {
                EdgeCurve::Circle(c) => include(
                    c.center(),
                    c.radius() * (axis.cross(c.normal()).length() + 64.0 * f64::EPSILON),
                ),
                EdgeCurve::Line => {}
                EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => return Ok(false),
            }
        }
        Ok(lo <= hi && (height + margin < lo || height - margin > hi))
    }

    fn can_omit(&self, surface: &FaceSurface, hit: RayHit) -> bool {
        if hit.t + hit.spread < 0.0 {
            return true;
        }
        if hit.kind != ContactKind::Tangential {
            return false;
        }
        // A coordinate constant on the line can prove a supporting-plane
        // graze. Otherwise the solver's tangency band could hide a chord.
        let (center, radius, axis) = match surface {
            FaceSurface::Sphere(s) => (s.center(), s.radius(), None),
            FaceSurface::Cylinder(c) => (c.origin(), c.radius(), Some(c.axis())),
            FaceSurface::Plane { .. }
            | FaceSurface::Cone(_)
            | FaceSurface::Nurbs(_)
            | FaceSurface::Torus(_) => return false,
        };
        (0..3).any(|i| {
            if self.unit.0[i] != 0.0 || axis.is_some_and(|a| a.0[i] != 0.0) {
                return false;
            }
            let (a, b) = (self.origin.0[i], center.0[i]);
            let (hi, lo) = (a.max(b), a.min(b));
            // FastTwoSum of hi and -lo in descending magnitude order.
            let (x, y) = if hi.abs() >= lo.abs() {
                (hi, -lo)
            } else {
                (-lo, hi)
            };
            let sum = x + y;
            sum > radius || (sum >= radius && y - (sum - x) >= 0.0)
        })
    }
}

enum Trim<'a> {
    Plane(Box<PlanarTrim>),
    Cap(Point3, Vec3, f64),
    Band(CylinderCapBand),
    Chart(Box<PreparedFaceTrim<'a>>),
    WholeTorus,
}

impl<'a> Trim<'a> {
    fn prepare(topo: &'a Topology, id: FaceId, surface: &FaceSurface) -> Result<Self, CheckError> {
        match surface {
            FaceSurface::Nurbs(_) => return Err(refused("unsupported freeform ray intersection")),
            FaceSurface::Plane { normal, .. } => {
                let trim = PlanarTrim::build(topo, id, *normal)?;
                if !trim.supports_cylinder_cap() {
                    return Err(refused("unsupported planar ray trim"));
                }
                return Ok(Self::Plane(Box::new(trim)));
            }
            FaceSurface::Sphere(s) => {
                let trim = super::FaceTrimData::build(topo, id)?;
                let (p, n, sign) = super::sphere_cap_plane(topo, id, &trim, s)?
                    .ok_or_else(|| refused("unsupported spherical ray trim"))?;
                return Ok(Self::Cap(p, n, sign));
            }
            FaceSurface::Cylinder(c) => {
                if let Some(band) = CylinderCapBand::read(topo, id, c) {
                    return Ok(Self::Band(band));
                }
            }
            FaceSurface::Torus(t) => {
                if t.minor_radius() >= t.major_radius() {
                    return Err(refused("only ring tori support ray distances"));
                }
                if whole_torus(topo, id)? {
                    return Ok(Self::WholeTorus);
                }
            }
            FaceSurface::Cone(_) => {}
        }
        let trim = PreparedFaceTrim::new(topo, id)?;
        prepare_chart(&trim, surface)?;
        Ok(Self::Chart(Box::new(trim)))
    }

    fn contains(
        &self,
        topo: &Topology,
        id: FaceId,
        point: Point3,
        distance: f64,
        ray: &Ray,
    ) -> Result<bool, CheckError> {
        let inside = match self {
            Self::Plane(trim) => trim.contains_cylinder_cap(point),
            Self::Band(band) => Ok(band.contains(point)),
            Self::Chart(trim) => trim.contains(point),
            Self::WholeTorus => return Ok(true),
            Self::Cap(p, n, sign) => {
                let FaceSurface::Sphere(s) = topo.face(id)?.surface() else {
                    return Err(refused("invalid spherical cap"));
                };
                // Only recompute near the rim, where a distant root can
                // round onto the wrong side of the cap plane.
                let side = (point - *p).dot(*n) * *sign;
                let scale = distance + s.radius() + (point - *p).length();
                // For an axis-normal rim crossed at constant height the
                // sign is just an ordered comparison of stored values.
                // No sphere root, however distant, affects that sign.
                let fixed_axis = n.0.iter().filter(|&&x| x != 0.0).count() == 1
                    && (0..3).all(|i| n.0[i] == 0.0 || ray.scaled.0[i] == 0.0);
                if !fixed_axis && side.abs() <= 128.0 * f64::EPSILON * scale {
                    let local = ray.local_sphere_hit(distance, s.center(), s.radius())?;
                    let v = local - (*p - s.center());
                    let error = 32.0 * f64::EPSILON * s.radius();
                    if v.dot(*n) * *sign < -error {
                        return Ok(false);
                    }
                } else if side < 0.0 {
                    return Ok(false);
                }
                super::sphere_cap_contains(
                    topo,
                    id,
                    (*p, *n, *sign),
                    &mut CapHolesRead::Unread,
                    point,
                    s,
                )?
                .ok_or_else(|| refused("unresolved cap trim"))
            }
        };
        if matches!(inside, Ok(true)) {
            return Ok(true);
        }
        // Winding tests are half open. At a shared edge *both* incident
        // faces can exclude the same point. Test the actual edge interval.
        let face = topo.face(id)?;
        let scale = point.0.into_iter().map(f64::abs).fold(distance, f64::max);
        let rounding = (64.0 * f64::EPSILON * scale).min(Tolerance::new().linear);
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oe in topo.wire(wire)?.edges() {
                let edge_id = oe.edge();
                let on_edge = match topo.edge(edge_id)?.curve() {
                    // Only complete ellipses reach the planar and band predicates.
                    EdgeCurve::Ellipse(e) => {
                        (e.evaluate(e.project(point)) - point).length() <= rounding
                    }
                    EdgeCurve::Line
                    | EdgeCurve::Circle(_)
                    | EdgeCurve::NurbsCurve(_)
                    | EdgeCurve::Hyperbola(_)
                    | EdgeCurve::Parabola(_) => {
                        edge::point_to_edge(topo, point, edge_id)?.0 <= rounding
                    }
                };
                if on_edge {
                    return Ok(true);
                }
            }
        }
        inside
    }
}

/// The two collapsed seam edges of the native torus, each used both ways.
fn whole_torus(topo: &Topology, id: FaceId) -> Result<bool, CheckError> {
    let face = topo.face(id)?;
    let wire = topo.wire(face.outer_wire())?;
    let [a, b, c, d] = wire.edges() else {
        return Ok(false);
    };
    let first = topo.edge(a.edge())?;
    let second = topo.edge(b.edge())?;
    Ok(face.inner_wires().is_empty()
        && wire.is_closed()
        && a.edge() != b.edge()
        && a.edge() == c.edge()
        && b.edge() == d.edge()
        && a.is_forward() != c.is_forward()
        && b.is_forward() != d.is_forward()
        && [first, second].iter().all(|edge| {
            edge.start() == first.start()
                && edge.end() == first.start()
                && matches!(edge.curve(), EdgeCurve::Line)
        }))
}

/// Restrict the prepared UV polygon to trims that are straight in the
/// chart. In particular an oblique cylinder section must qualify as a
/// cap band above, never as an inscribed polygon.
fn prepare_chart(trim: &PreparedFaceTrim<'_>, surface: &FaceSurface) -> Result<(), CheckError> {
    let topo = trim.topo;
    let face = topo.face(trim.face_id)?;
    let toroidal = matches!(surface, FaceSurface::Torus(_));
    for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        for oe in topo.wire(wire)?.edges() {
            let edge = topo.edge(oe.edge())?;
            edge.strict_domain()
                .map_err(crate::error::edge_domain_validation)?;
            match edge.curve() {
                EdgeCurve::Line if !toroidal => {}
                EdgeCurve::Circle(circle) => {
                    let axis = match surface {
                        FaceSurface::Cylinder(c) => c.axis(),
                        FaceSurface::Cone(c) => c.axis(),
                        FaceSurface::Torus(t) => t.z_axis(),
                        FaceSurface::Plane { .. }
                        | FaceSurface::Sphere(_)
                        | FaceSurface::Nurbs(_) => return Err(refused("invalid ray trim chart")),
                    };
                    let normal = circle.normal();
                    let angular = Tolerance::new().angular;
                    if normal.cross(axis).length() > angular
                        && !(toroidal && normal.dot(axis).abs() <= angular)
                    {
                        return Err(refused("non-isoparametric circular ray trim"));
                    }
                }
                EdgeCurve::Line
                | EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => return Err(refused("unsupported ray trim curve")),
            }
        }
    }
    let pole = matches!(surface, FaceSurface::Cone(_)).then_some(super::CONE_APEX_V);
    let uv = trim.cache.analytic_uv_trim.get_or_init(|| {
        super::AnalyticUvTrim::build(
            &trim.trim,
            &|p| surface.project_point(p).unwrap_or((f64::NAN, f64::NAN)),
            toroidal,
            pole,
        )
    });
    let period = Some(std::f64::consts::TAU);
    if uv.uv_boundary.is_none()
        || uv.uv_boundary.iter().chain(&uv.holes).any(|path| {
            path.iter().any(|(u, v)| !u.is_finite() || !v.is_finite())
                || super::uv_boundary_is_degenerate(path)
                || super::uv_loop_wraps(path, period, if toroidal { period } else { None })
        })
    {
        return Err(refused("unresolved periodic ray trim"));
    }
    Ok(())
}
