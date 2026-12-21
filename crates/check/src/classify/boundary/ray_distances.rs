//! Native all-hit queries. A parity vote can discard an even pair or
//! replace a difficult ray. Neither operation preserves distances.

use std::cell::OnceCell;

use remus_math::analytic_intersection::{LineTorusContact, intersect_line_torus_contacts};
use remus_math::bvh::Bvh;
use remus_math::compact_sort::CompactSort;
use remus_math::context::OperationContext;
use remus_math::intersect::ContactKind;
use remus_math::nurbs::{NurbsCurve, reuse::bound_curve_position};
use remus_math::predicates::orient2d;
use remus_math::ray::RayHit;
use remus_math::surfaces::ToroidalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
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
/// Supports planar faces, qualified spherical trims, cylindrical and conical patches,
/// ring tori with supported trims, spindle torus patches bounded by parallels
/// and meridians and certified to lie on one sheet, whole bilinear patches, ruled
/// quadratic bands with qualified constant-u sections, straight variable-radius
/// fillet bands, smooth circular loft bands, complete rational Bézier
/// patches with qualified boundary curves, and polynomial ruled walls of
/// cubic or higher degree trimmed by lines and splines lying on them, as
/// spline profiles are extruded and cut. Includes all cavity shells.
///
/// # Errors
///
/// Refuses the batch on invalid topology, non-finite or zero directions,
/// non-finite origins, unsupported surfaces or trims,
/// overlaps and unresolved root or trim decisions.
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
    let mut adjacency = None;
    rays.iter()
        .map(|&(origin, direction)| {
            let ray = Ray::new(origin, direction)?;
            bvh.query_ray_into(origin, ray.unit, &mut candidates);
            let mut distances = Vec::new();
            let mut accept = |t: f64, face: Option<(FaceId, &Trim<'_>)>| {
                if !t.is_finite() {
                    return Err(refused("non-finite ray distance"));
                }
                if t > 0.0 {
                    let point = origin + ray.unit * t;
                    if !point.0.into_iter().all(f64::is_finite) {
                        return Err(refused("non-finite ray hit"));
                    }
                    if let Some((id, trim)) = face
                        && !trim.contains(topo, id, point, t, &ray)?
                    {
                        return Ok(());
                    }
                    distances.push(t);
                }
                Ok(())
            };
            let mut seams = Vec::new();
            for &index in candidates.iter().chain(&mandatory) {
                let (id, surface, trim) = &faces[index];
                ray.intersect(topo, *id, surface, trim, &mut seams, |t| {
                    accept(t, Some((*id, trim)))
                })?;
            }
            if !seams.is_empty() {
                let index = match &adjacency {
                    Some(index) => index,
                    None => adjacency.insert(AdjacencyIndex::build(topo, solid)?),
                };
                patches::joined_hits(index, seams, |t| accept(t, None))?;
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
        trim: &Trim<'_>,
        seams: &mut Vec<patches::Seam>,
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
                    // A spindle's quartic also meets the other sheet.
                    if let Trim::Spindle(_, sheet) = trim
                        && !sheet.holds(self, torus, &contact)?
                    {
                        continue;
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
            FaceSurface::Nurbs(s) => {
                let section = match trim {
                    Trim::Patch(section) => *section,
                    // Every root on the whole patch; the chart trim
                    // keeps those inside the face.
                    Trim::Prism(_) => patches::Domain::Band(None),
                    _ => return Err(refused("invalid patch trim")),
                };
                if let Some(rim) = patches::intersect(self, s, section, accept)? {
                    seams.push(rim.bind(topo, id, s, self)?);
                }
                return Ok(());
            }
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

    fn on_cap_side(
        &self,
        point: Point3,
        distance: f64,
        s: &remus_math::surfaces::SphericalSurface,
        p: Point3,
        n: Vec3,
        sign: f64,
    ) -> Result<bool, CheckError> {
        // Only recompute near the rim, where a distant root can
        // round onto the wrong side of the cap plane.
        let side = (point - p).dot(n) * sign;
        let scale = distance + s.radius() + (point - p).length();
        // For an axis-normal rim crossed at constant height the
        // sign is just an ordered comparison of stored values.
        // No sphere root, however distant, affects that sign.
        let fixed_axis = n.0.iter().filter(|&&x| x != 0.0).count() == 1
            && (0..3).all(|i| n.0[i] == 0.0 || self.scaled.0[i] == 0.0);
        if !fixed_axis && side.abs() <= 128.0 * f64::EPSILON * scale {
            let local = self.local_sphere_hit(distance, s.center(), s.radius())?;
            let result = sphere_side(self, s.center(), s.radius(), p, n, local.dot(self.unit))
                .ok_or_else(|| refused("unresolved sphere rim side"))?;
            return Ok(result * sign >= 0.);
        } else if side < 0.0 {
            return Ok(false);
        }
        Ok(true)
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

// Exact signs are only needed when an individual crossing is within
// rounding distance of a support plane. Grow a nonoverlapping expansion
// by TwoSum, keeping both parts of a product. Decline products whose
// low part may underflow. No rounding band can decide rim ownership.
#[derive(Default)]
struct Terms(Vec<f64>);

impl Terms {
    fn add(&mut self, mut x: f64) -> Option<()> {
        let mut kept = 0;
        for i in 0..self.0.len() {
            let y = self.0[i];
            let sum = x + y;
            if !sum.is_finite() {
                return None;
            }
            let v = sum - x;
            let e = (x - (sum - v)) + (y - v);
            if e != 0. {
                self.0[kept] = e;
                kept += 1;
            }
            x = sum;
        }
        self.0.truncate(kept);
        if x != 0. {
            self.0.push(x);
        }
        Some(())
    }

    fn product(&mut self, a: f64, b: f64) -> Option<()> {
        if a == 0. || b == 0. {
            return Some(());
        }
        let high = a * b;
        if !high.is_finite() || high.abs() < 2_f64.powi(-960) {
            return None;
        }
        self.add(high)?;
        self.add(a.mul_add(b, -high))
    }

    fn accumulate(&mut self, a: &Self, b: &Self, sign: f64) -> Option<()> {
        for &x in &a.0 {
            for &y in &b.0 {
                self.product(sign * x, y)?;
            }
        }
        Some(())
    }

    fn sign(&self) -> f64 {
        self.0.last().map_or(0., |x| x.signum())
    }
}

// For t = (-B ± sqrt(B²-AC))/A, the plane value at the root
// has the sign of (A*H-B*G) ± G*sqrt(B²-AC), where H and G
// are the plane value at the origin and its derivative along the ray.
// Square only when the two terms have opposite signs.
fn sphere_side(
    ray: &Ray,
    center: Point3,
    radius: f64,
    plane: Point3,
    normal: Vec3,
    slope: f64,
) -> Option<f64> {
    let (mut a, mut b, mut c, mut h, mut g) = (
        Terms::default(),
        Terms::default(),
        Terms::default(),
        Terms::default(),
        Terms::default(),
    );
    c.product(-radius, radius)?;
    for i in 0..3 {
        let (o, d, n) = (ray.origin.0[i], ray.scaled.0[i], normal.0[i]);
        let mut delta = Terms::default();
        delta.add(o)?;
        delta.add(-center.0[i])?;
        a.product(d, d)?;
        for &term in &delta.0 {
            b.product(term, d)?;
        }
        c.accumulate(&delta, &delta, 1.)?;
        h.product(o, n)?;
        h.product(-plane.0[i], n)?;
        g.product(d, n)?;
    }
    let mut left = Terms::default();
    left.accumulate(&a, &h, 1.)?;
    left.accumulate(&b, &g, -1.)?;
    let right = slope.signum() * g.sign();
    if right == 0. || left.sign() * right > 0. {
        return Some(left.sign());
    }
    let mut disc = Terms::default();
    disc.accumulate(&b, &b, 1.)?;
    disc.accumulate(&a, &c, -1.)?;
    if disc.sign() <= 0. {
        return None;
    }
    if left.sign() == 0. {
        return Some(right);
    }
    let mut square = Terms::default();
    square.accumulate(&g, &g, 1.)?;
    let mut diff = Terms::default();
    diff.accumulate(&left, &left, 1.)?;
    diff.accumulate(&square, &disc, -1.)?;
    Some(left.sign() * diff.sign())
}

// A simple triangle of three minor great-circle arcs contained in
// an open hemisphere is convex. Its opposite vertex fixes the interior
// side of each support. This lets exact root signs settle even rays
// closer to a side than the uncertainty of a projected winding test.
// Only call after GreatCircleTrim has certified the loop and hemisphere.
fn triangle_planes(
    topo: &Topology,
    id: FaceId,
    center: Point3,
    radius: f64,
) -> Result<Option<Vec<(Point3, Vec3)>>, CheckError> {
    let edges = topo.wire(topo.face(id)?.outer_wire())?.edges();
    if edges.len() != 3 {
        return Ok(None);
    }
    let mut planes = Vec::with_capacity(3);
    for oe in edges {
        let edge = topo.edge(oe.edge())?;
        let EdgeCurve::Circle(c) = edge.curve() else {
            return Ok(None);
        };
        let (a, b) = edge
            .strict_domain()
            .map_err(crate::error::edge_domain_validation)?;
        if c.center() != center || (b - a).abs() >= std::f64::consts::PI {
            return Ok(None);
        }
        let mut side = None;
        for other in edges {
            let v = topo.edge(other.edge())?;
            for vertex in [v.start(), v.end()] {
                if vertex != edge.start() && vertex != edge.end() {
                    let gap = (topo.vertex(vertex)?.point() - center).dot(c.normal());
                    if gap.abs() <= (128. * f64::EPSILON * radius).max(Tolerance::new().linear) {
                        return Ok(None);
                    }
                    side = Some(gap.signum());
                }
            }
        }
        let Some(sign) = side else {
            return Ok(None);
        };
        planes.push((center, c.normal() * sign));
    }
    Ok(Some(planes))
}

enum Trim<'a> {
    Plane(Box<PlanarTrim>),
    BoundedPlane(Box<BoundedPlane<'a>>),
    Cap(Point3, Vec3, f64),
    GreatCircles(Box<super::GreatCircleTrim>),
    HalfSpaces(Vec<(Point3, Vec3)>),
    CircularArcs(Box<super::sphere_arcs::SphereArcTrim>),
    Stereographic(Box<super::sphere_stereo::StereoTrim>),
    Band(CylinderCapBand),
    Chart(Box<PreparedFaceTrim<'a>>),
    Spindle(Box<PreparedFaceTrim<'a>>, SpindleSheet),
    Wall(Box<WallTrim>),
    TorusBand(Box<TorusBand>),
    Sections(Box<torus_sections::Trim>),
    WholeTorus,
    Patch(patches::Domain),
    Prism(Box<patches::Prism>),
}

impl<'a> Trim<'a> {
    fn prepare(topo: &'a Topology, id: FaceId, surface: &FaceSurface) -> Result<Self, CheckError> {
        match surface {
            FaceSurface::Nurbs(s) => {
                // A ruled spline wall trimmed by lines and splines on it
                // is read in its own chart when no stricter reading of
                // the whole patch applies.
                return match patches::qualify(topo, id, s) {
                    Ok(domain) => Ok(Self::Patch(domain)),
                    Err(error) => match patches::Prism::read(topo, id, s)? {
                        Some(prism) => Ok(Self::Prism(Box::new(prism))),
                        None => Err(error),
                    },
                };
            }
            FaceSurface::Plane { normal, d } => {
                let trim = PlanarTrim::build(topo, id, *normal)?;
                if !trim.supports_cylinder_cap() {
                    return BoundedPlane::build(topo, id, *normal, *d)
                        .map(|plane| Self::BoundedPlane(Box::new(plane)));
                }
                return Ok(Self::Plane(Box::new(trim)));
            }
            FaceSurface::Sphere(s) => {
                let trim = super::FaceTrimData::build(topo, id)?;
                if let Some((p, n, sign)) = super::sphere_cap_plane(topo, id, &trim, s)? {
                    return Ok(Self::Cap(p, n, sign));
                }
                // Use the same qualified spherical domains as the boundary
                // classifier. Parity voting and an unbounded chord polygon
                // cannot certify individual ray hits.
                if let Some(trim) = super::GreatCircleTrim::build(topo, id, s)? {
                    if let Some(planes) = triangle_planes(topo, id, s.center(), s.radius())? {
                        return Ok(Self::HalfSpaces(planes));
                    }
                    return Ok(Self::GreatCircles(Box::new(trim)));
                }
                if let Some(planes) = super::sphere_circle_patch_constraints(topo, id, s)? {
                    return Ok(Self::HalfSpaces(planes));
                }
                if let Some(arcs) = super::sphere_arcs::SphereArcTrim::build(topo, id, s)? {
                    return Ok(Self::CircularArcs(Box::new(arcs)));
                }
                if let super::sphere_stereo::StereoReading::Chart(chart) =
                    super::sphere_stereo::StereoTrim::build(topo, id, s)?
                {
                    return Ok(Self::Stereographic(Box::new(chart)));
                }
                return Err(refused("unsupported spherical ray trim"));
            }
            FaceSurface::Cylinder(c) => {
                if let Some(band) = CylinderCapBand::read(topo, id, c) {
                    return Ok(Self::Band(band));
                }
                if let Some(wall) = WallTrim::read(
                    topo,
                    id,
                    c.origin(),
                    c.axis(),
                    WallCarrier::Cylinder(c.radius()),
                )? {
                    return Ok(Self::Wall(Box::new(wall)));
                }
            }
            FaceSurface::Torus(t) => {
                if t.minor_radius() > t.major_radius() {
                    let sheet = SpindleSheet::read(topo, id, t)?;
                    let trim = PreparedFaceTrim::new(topo, id)?;
                    prepare_chart(&trim, surface)?;
                    // The chart the trim was read in must be that sheet's.
                    if trim
                        .cache
                        .analytic_uv_trim
                        .get()
                        .is_none_or(|uv| uv.inner_spindle != (sheet.sign < 0.))
                        || !spindle_chart_resolved(t, &trim.trim, sheet.sign < 0.)
                    {
                        return Err(refused("unresolved spindle torus sheet"));
                    }
                    return Ok(Self::Spindle(Box::new(trim), sheet));
                }
                if t.minor_radius() >= t.major_radius() {
                    return Err(refused("horn tori do not support ray distances"));
                }
                if whole_torus(topo, id)? {
                    return Ok(Self::WholeTorus);
                }
                if let Some(band) = TorusBand::read(topo, id, t)? {
                    return Ok(Self::TorusBand(Box::new(band)));
                }
                if let Some(trim) = torus_sections::Trim::read(topo, id, t)? {
                    return Ok(Self::Sections(Box::new(trim)));
                }
            }
            FaceSurface::Cone(c) => {
                if let Some(wall) = WallTrim::read(
                    topo,
                    id,
                    c.apex(),
                    c.axis(),
                    WallCarrier::Cone(c.half_angle()),
                )? {
                    return Ok(Self::Wall(Box::new(wall)));
                }
            }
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
            Self::Plane(trim) => match trim.contains_cylinder_cap(point) {
                Err(CheckError::DistanceFailed(_)) => trim.retry_cap_contains(topo, id, point),
                result => result,
            },
            // This path tests the actual interval, including its boundary.
            // The common edge fallback below assumes complete ellipses.
            Self::BoundedPlane(trim) => return trim.contains(point, distance, ray),
            Self::Band(band) => Ok(band.contains(point)),
            Self::Chart(trim) | Self::Spindle(trim, _) => trim.contains(point),
            Self::Wall(wall) => return wall.contains(topo, point, distance, ray.unit),
            Self::Sections(trim) => return trim.contains(point, distance, ray),
            Self::TorusBand(band) => {
                let FaceSurface::Torus(t) = topo.face(id)?.surface() else {
                    return Err(refused("invalid torus band"));
                };
                return band.contains(t, point, distance, ray);
            }
            Self::WholeTorus | Self::Patch(_) => return Ok(true),
            Self::Prism(prism) => return prism.contains(point, distance, ray),
            Self::GreatCircles(trim) => {
                let FaceSurface::Sphere(s) = topo.face(id)?.surface() else {
                    return Err(refused("invalid spherical trim"));
                };
                // Let the winding decide arbitrarily close misses. The
                // common closed-edge path below handles exact incidences.
                trim.contains(point, s, f64::MIN_POSITIVE * s.radius())
                    .ok_or_else(|| refused("unresolved great-circle ray trim"))
            }
            Self::HalfSpaces(planes) => {
                let FaceSurface::Sphere(s) = topo.face(id)?.surface() else {
                    return Err(refused("invalid spherical trim"));
                };
                for &(p, n) in planes {
                    if !ray.on_cap_side(point, distance, s, p, n, 1.)? {
                        return Ok(false);
                    }
                }
                Ok(true)
            }
            Self::CircularArcs(trim) => trim
                .contains(point)
                .ok_or_else(|| refused("unresolved spherical arc ray trim")),
            Self::Stereographic(trim) => trim
                .contains(point)
                .ok_or_else(|| refused("unresolved stereographic ray trim")),
            Self::Cap(p, n, sign) => {
                let FaceSurface::Sphere(s) = topo.face(id)?.surface() else {
                    return Err(refused("invalid spherical cap"));
                };
                if !ray.on_cap_side(point, distance, s, *p, *n, *sign)? {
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
                let edge = topo.edge(edge_id)?;
                if matches!(edge.curve(), EdgeCurve::Line) {
                    let a = topo.vertex(edge.start())?.point();
                    let b = topo.vertex(edge.end())?.point();
                    if (0..3).any(|i| {
                        ray.scaled.0[i] == 0.
                            && (a.0[i] - b.0[i]).abs() <= 0.
                            && (point.0[i] - a.0[i]).abs() > 0.
                    }) {
                        continue;
                    }
                }
                let on_edge = match edge.curve() {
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
                    if let (FaceSurface::Sphere(s), EdgeCurve::Circle(circle)) =
                        (face.surface(), edge.curve())
                    {
                        let p = circle.center();
                        let n = circle.normal();
                        if !ray.on_cap_side(point, distance, s, p, n, 1.)?
                            || !ray.on_cap_side(point, distance, s, p, n, -1.)?
                        {
                            continue;
                        }
                    }
                    return Ok(true);
                }
            }
        }
        inside
    }
}

/// Native ray-only extension for loops outside the cap predicate. Project
/// by dropping the largest normal component. This is one-to-one on the
/// plane, never magnifies distances and keeps shared vertices bit-identical.
struct BoundedPlane<'a> {
    axes: [usize; 2],
    loops: Vec<Vec<PlanarSpan<'a>>>,
}

impl<'a> BoundedPlane<'a> {
    fn build(topo: &'a Topology, id: FaceId, normal: Vec3, d: f64) -> Result<Self, CheckError> {
        let offset = d / normal.length();
        let normal = normal.normalize()?;
        let drop = (0..3).fold(0, |i, j| {
            if normal.0[i].abs() >= normal.0[j].abs() {
                i
            } else {
                j
            }
        });
        let face = topo.face(id)?;
        let mut loops = Vec::new();
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wire)?;
            let edges = wire.edges();
            if !wire.is_closed() || edges.is_empty() {
                return Err(refused("open planar ray trim"));
            }
            let mut spans = Vec::with_capacity(edges.len());
            let last = edges[edges.len() - 1];
            let mut previous = last.oriented_end(topo.edge(last.edge())?);
            for &oe in edges {
                let edge = topo.edge(oe.edge())?;
                if previous != oe.oriented_start(edge) {
                    return Err(refused("disconnected planar ray trim"));
                }
                previous = oe.oriented_end(edge);
                spans.push(PlanarSpan::from_edge(topo, edge, normal, offset)?);
            }
            if spans.len() < 3 && spans.iter().all(|span| edge::is_linear_curve(span.curve)) {
                return Err(refused("degenerate planar ray trim"));
            }
            loops.push(spans);
        }
        Ok(Self {
            axes: [(drop + 1) % 3, (drop + 2) % 3],
            loops,
        })
    }

    fn contains(&self, point: Point3, distance: f64, ray: &Ray) -> Result<bool, CheckError> {
        // Only the two projected coordinates can affect planar winding.
        // In particular, moving the ray origin far along a dropped axis
        // cannot widen the rim in the other two coordinates.
        let scale = self
            .axes
            .into_iter()
            .map(|i| point.0[i].abs() + distance * ray.unit.0[i].abs())
            .fold(0., f64::max);
        let rounding = (64.0 * f64::EPSILON * scale).min(Tolerance::new().linear);
        let mut material = false;
        for (i, boundary) in self.loops.iter().enumerate() {
            let mut inside = false;
            for span in boundary {
                let mut budget = 1024;
                match span.crossing(point, self.axes, rounding, 0, &mut budget)? {
                    PlanarCrossing::Boundary => return Ok(true),
                    PlanarCrossing::Parity(odd) => inside ^= odd,
                }
            }
            if i == 0 && !inside {
                return Ok(false);
            }
            material ^= inside;
        }
        Ok(material)
    }
}

/// The poles of `n` whose basis functions are nonzero somewhere in
/// `(lo, hi)`: pole `j` acts exactly on `(k_j, k_{j+p+1})`. With positive
/// weights the curve over the open trim, and so its limits at both ends,
/// lies in their hull. A trim outside the knot domain keeps every pole.
fn trimmed_poles(n: &NurbsCurve, lo: f64, hi: f64) -> &[Point3] {
    let (poles, knots, p) = (n.control_points(), n.knots(), n.degree());
    let m = poles.len();
    if knots.len() != m + p + 1 || !(knots[p] <= lo && lo < hi && hi <= knots[m]) {
        return poles;
    }
    let first = knots.partition_point(|&k| k <= lo).saturating_sub(p + 1);
    let end = knots.partition_point(|&k| k < hi).min(m);
    // Nonempty: lo < hi lie in [k_p, k_m], so some span of positive
    // length meets the trim and its p + 1 poles are kept.
    poles
        .get(first..end)
        .filter(|s| !s.is_empty())
        .unwrap_or(poles)
}

enum PlanarCrossing {
    Boundary,
    Parity(bool),
}

/// A chord and a bound on the distance of the *whole* trimmed curve
/// from it. Children are shared between the rays of this batch.
struct PlanarSpan<'a> {
    curve: &'a EdgeCurve,
    lo: f64,
    hi: f64,
    a: Point3,
    b: Point3,
    radius: f64,
    halves: OnceCell<Option<Box<[Self; 2]>>>,
}

impl<'a> PlanarSpan<'a> {
    fn from_edge(
        topo: &Topology,
        edge: &'a Edge,
        normal: Vec3,
        offset: f64,
    ) -> Result<Self, CheckError> {
        let (u, v) = edge
            .strict_domain()
            .map_err(crate::error::edge_domain_validation)?;
        let start = topo.vertex(edge.start())?;
        let end = topo.vertex(edge.end())?;
        let tol = edge.effective_tolerance(start.tolerance().max(end.tolerance()));
        let (a, b) = (start.point(), end.point());
        let curve = edge.curve();
        // A stored trim follows the edge's own sense. Parity is
        // independent of both that sense and the coedge orientation.
        let (lo, hi, mut p, mut q) = if u < v { (u, v, a, b) } else { (v, u, b, a) };
        if edge.is_closed() && matches!(curve, EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_)) {
            // The arbitrary seam vertex need not be at parameter lo.
            p = curve.evaluate_with_endpoints(lo, a, b);
            q = p;
        }
        let on_plane =
            |p: Point3| (Vec3::new(p.x(), p.y(), p.z()).dot(normal) - offset).abs() <= tol;
        // A small angle alone can still carry a long conic well
        // outside the face tolerance. Bound the residual over the whole
        // interval by the carrier offset plus the amplitude along the
        // face normal. On an eccentric ellipse only one of the axes
        // might project onto the normal.
        let conic = |center: Point3, n: Vec3, excursion: f64| {
            let shift = (Vec3::new(center.x(), center.y(), center.z()).dot(normal) - offset).abs();
            n.cross(normal).length() <= Tolerance::new().angular && shift + excursion <= tol
        };
        let t = lo.abs().max(hi.abs());
        let planar = match curve {
            EdgeCurve::Line => true,
            EdgeCurve::Circle(c) => conic(
                c.center(),
                c.normal(),
                c.radius() * c.normal().cross(normal).length(),
            ),
            EdgeCurve::Ellipse(e) => {
                let u = e.semi_major() * e.u_axis().dot(normal);
                let v = e.semi_minor() * e.v_axis().dot(normal);
                conic(e.center(), e.normal(), u.hypot(v))
            }
            EdgeCurve::Hyperbola(h) => conic(
                h.center(),
                h.normal(),
                h.semi_major() * h.u_axis().dot(normal).abs() * t.cosh()
                    + h.semi_minor() * h.v_axis().dot(normal).abs() * t.sinh(),
            ),
            EdgeCurve::Parabola(p) => conic(
                p.vertex(),
                p.normal(),
                t * p.u_axis().dot(normal).abs()
                    + t * t * p.axis_dir().dot(normal).abs() / (4. * p.focal_length()),
            ),
            // Positive weights keep the trimmed spline inside the hull of
            // the poles whose basis functions it uses. A trim of a longer
            // carrier (one walked rail shared by several faces' edges)
            // never reaches the poles beyond it.
            EdgeCurve::NurbsCurve(n) => trimmed_poles(n, lo, hi).iter().copied().all(on_plane),
        };
        if !(tol.is_finite()
            && planar
            && on_plane(p)
            && on_plane(q)
            && (curve.evaluate_with_endpoints(lo, p, q) - p).length() <= tol
            && (curve.evaluate_with_endpoints(hi, p, q) - q).length() <= tol)
        {
            return Err(refused("unresolved planar trim placement"));
        }
        Self::new(curve, lo, hi, p, q).ok_or_else(|| refused("unbounded planar ray trim"))
    }

    fn new(curve: &'a EdgeCurve, lo: f64, hi: f64, a: Point3, b: Point3) -> Option<Self> {
        let t = lo.abs().max(hi.abs());
        // Linear interpolation error <= max |C''| (hi-lo)^2 / 8.
        // Include the displacement to the shared topology vertices, so
        // the chords form a closed loop even across sewn endpoints.
        let conic = |second: f64, scale: f64| {
            let gap = (curve.evaluate_with_endpoints(lo, a, b) - a)
                .length()
                .max((curve.evaluate_with_endpoints(hi, a, b) - b).length());
            let deviation = (hi - lo).powi(2) * (second / 8.0);
            let magnitude =
                a.0.into_iter()
                    .chain(b.0)
                    .map(f64::abs)
                    .fold(scale, f64::max);
            let error = 64.0 * f64::EPSILON * (magnitude + deviation);
            deviation + gap + error
        };
        let radius = match curve {
            EdgeCurve::Line => 0.0,
            EdgeCurve::Circle(c) => conic(c.radius(), c.radius()),
            EdgeCurve::Ellipse(e) => conic(e.semi_major() + e.semi_minor(), e.semi_major()),
            EdgeCurve::Hyperbola(h) => {
                let reach = (h.semi_major() + h.semi_minor()) * t.cosh();
                conic(reach, reach)
            }
            EdgeCurve::Parabola(p) => {
                conic(0.5 / p.focal_length(), t + t * t / (4.0 * p.focal_length()))
            }
            EdgeCurve::NurbsCurve(n) => {
                // The rational Bernstein comparison encloses every native
                // knot span, including partial first and last spans.
                let chord =
                    NurbsCurve::new(1, vec![lo, lo, hi, hi], vec![a, b], vec![1.0; 2]).ok()?;
                bound_curve_position(n, &chord, (lo, hi), 1_000_000, &OperationContext::new())
                    .ok()
                    .or_else(|| patches::chord_error(n, lo, hi, a, b))?
            }
        };
        (radius.is_finite() && radius >= 0.0).then(|| Self {
            curve,
            lo,
            hi,
            a,
            b,
            radius,
            halves: OnceCell::new(),
        })
    }

    fn split(&self) -> Option<Box<[Self; 2]>> {
        // Split at a native knot first. Even a span only a few parameter
        // spacings wide can carry an entire feature in model space.
        let mut mid = self.lo.midpoint(self.hi);
        if let EdgeCurve::NurbsCurve(n) = self.curve {
            let knots = n.knots();
            let start = knots.partition_point(|&u| u <= self.lo);
            let end = knots.partition_point(|&u| u < self.hi);
            if start < end {
                mid = knots[start.midpoint(end)];
            }
        }
        if mid <= self.lo || mid >= self.hi {
            return None;
        }
        let p = self.curve.evaluate_with_endpoints(mid, self.a, self.b);
        Some(Box::new([
            Self::new(self.curve, self.lo, mid, self.a, p)?,
            Self::new(self.curve, mid, self.hi, p, self.b)?,
        ]))
    }

    fn crossing(
        &self,
        point: Point3,
        [x, y]: [usize; 2],
        rounding: f64,
        depth: usize,
        budget: &mut usize,
    ) -> Result<PlanarCrossing, CheckError> {
        let project = |p: Point3| Point2::new(p.0[x], p.0[y]);
        let (p, a, b) = (project(point), project(self.a), project(self.b));
        let chord = b - a;
        let len2 = chord.length_squared();
        if !len2.is_finite() || (len2 < f64::MIN_POSITIVE && a != b) {
            return Err(refused("unresolved planar chord length"));
        }
        let s = if len2 == 0.0 {
            0.0
        } else {
            ((p - a).dot(chord) / len2).clamp(0.0, 1.0)
        };
        let distance = ((p - a) - chord * s).length();
        if !distance.is_finite() {
            return Err(refused("unresolved planar chord distance"));
        }
        let error = 64.0 * f64::EPSILON * ((p - a).length() + len2.sqrt());
        // The straight-line homotopy to the chord misses the query.
        // Hence replacing this span preserves the winding of the loop.
        if distance > self.radius + error + rounding {
            if (a.y() > p.y()) == (b.y() > p.y()) {
                return Ok(PlanarCrossing::Parity(false));
            }
            let side = orient2d(a, b, p);
            if !side.is_finite() || side == 0.0 {
                return Err(refused("unresolved planar chord side"));
            }
            return Ok(PlanarCrossing::Parity((b.y() > a.y()) == (side > 0.0)));
        }
        // A chord is never a boundary witness. Test a point of the actual
        // interval, also retaining sewn vertices on the closed rim.
        let t = (self.hi - self.lo)
            .mul_add(s, self.lo)
            .clamp(self.lo, self.hi);
        if (point - self.a).length() <= rounding
            || (point - self.b).length() <= rounding
            || (point - self.curve.evaluate_with_endpoints(t, self.a, self.b)).length() <= rounding
        {
            return Ok(PlanarCrossing::Boundary);
        }
        if depth >= 48 || *budget == 0 || matches!(self.curve, EdgeCurve::Line) {
            return Err(refused("unresolved planar ray crossing"));
        }
        *budget -= 1;
        let halves = self
            .halves
            .get_or_init(|| self.split())
            .as_ref()
            .ok_or_else(|| refused("unresolved planar ray subdivision"))?;
        let mut odd = false;
        for half in halves.iter() {
            match half.crossing(point, [x, y], rounding, depth + 1, budget)? {
                PlanarCrossing::Boundary => return Ok(PlanarCrossing::Boundary),
                PlanarCrossing::Parity(parity) => odd ^= parity,
            }
        }
        Ok(PlanarCrossing::Parity(odd))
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
        // The containment queries read a torus in the chart of its sheet.
        if let FaceSurface::Torus(t) = surface {
            let inner = super::inner_spindle_trim(t, &trim.trim, None);
            let chart = if inner {
                super::torus_inner_uv
            } else {
                super::torus_uv
            };
            let mut uv = super::AnalyticUvTrim::build(
                &trim.trim,
                &|p| chart(t, p),
                true,
                super::torus_pole(t),
            );
            uv.inner_spindle = inner;
            return uv;
        }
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

/// Whether a spindle face's trim polygons read true in its sheet's chart.
/// Each sample must lie certainly on that sheet: across the singular axis
/// the chart turns its `u` a half turn. Its `u` is then certain to `e / ρ`,
/// with `e` the rounding of its position (a few units in the last place of
/// its coordinates, from evaluating its circle) and of the chart's offset
/// and dot products (a few of the torus's size), so long as `e` is under an
/// eighth of `ρ`, where that linear bound holds. The chart polygon joins
/// samples `a`, `b` with straight edges, so these errors move an edge by at
/// most `moved = e (1 + (|ρ_a − ρ_b| / 4 + sag) / min ρ)` in space (`ρ`
/// along the edge within its ends' chord and the arc's sagitta
/// `|a − b|² / 8 r`). Between them the trim is a meridian or a parallel,
/// each running monotonely in `u` and `v`, so the edge strays from it by
/// at most `ρ_max |Δu|` matched at its `v` (`ρ_max` the most `ρ` over the
/// edge's `v` range), the rounding of the `Δu` read adding another
/// `moved`, or `r |Δv|` matched at its `u`. A meridian moved off its plane
/// within its tolerance turns its `u` by up to a quarter turn beside a
/// singular point. Together these must stay within the linear tolerance;
/// beside a singular point, where `u` is not read at all, they do not.
fn spindle_chart_resolved(t: &ToroidalSurface, trim: &super::FaceTrimData, inner: bool) -> bool {
    use std::f64::consts::{PI, TAU};
    let magnitude = |p: Point3| p.0.into_iter().map(f64::abs).fold(0., f64::max);
    let (centre, axis, minor) = (t.center(), t.z_axis(), t.minor_radius());
    let size = t.major_radius() + minor;
    let chart = if inner {
        super::torus_inner_uv
    } else {
        super::torus_uv
    };
    // (point, distance from the axis, rounding of its offset, chart
    // point), on the sheet.
    let read = |p: Point3| {
        let residual = super::spindle_residual(t, p);
        let d = p - centre;
        let rho = (d - axis * d.dot(axis)).length();
        let e = 2. * f64::EPSILON * (magnitude(p) + magnitude(centre)) + 32. * f64::EPSILON * size;
        (residual != 0. && (residual < 0.) == inner && rho > 8. * e)
            .then(|| (p, rho, e, chart(t, p)))
    };
    // The angle between two chart coordinates, across the period.
    let turn = |a: f64, b: f64| ((b - a + PI).rem_euclid(TAU) - PI).abs();
    std::iter::once(&trim.outer).chain(&trim.holes).all(|path| {
        let points: Option<Vec<_>> = path.iter().map(|&p| read(p)).collect();
        points.is_some_and(|points| {
            points.iter().zip(points.iter().cycle().skip(1)).all(
                |(&(a, ra, ea, (ua, va)), &(b, rb, eb, (ub, vb)))| {
                    let e = ea.max(eb);
                    let sag = (a - b).length_squared() / (8. * minor);
                    let moved = e * (1. + (0.25 * (ra - rb).abs() + sag) / ra.min(rb));
                    let dv = turn(va, vb);
                    let along = (0.5 * minor * dv).mul_add(dv, ra.max(rb)) * turn(ua, ub);
                    let strays = (moved + along).min(minor.mul_add(dv, 2. * e));
                    moved + strays <= Tolerance::new().linear
                },
            )
        })
    })
}

/// The sheet of a spindle torus a face lies on. At a point of either sheet
/// `|p - centre|² - (r² - R²) = 2 R s`, with `s = R + r cos(v)` the signed
/// parallel radius, so this residual's sign names the sheet and its size
/// bounds the distance from the singular axis.
struct SpindleSheet {
    /// `+1` where `s > 0`, `-1` on the sheet across the axis.
    sign: f64,
    /// A lower bound on the residual's magnitude over the whole face.
    clearance: f64,
    /// Zero, or the reach about the singular point `pole` within which
    /// the boundary may pass to the other sheet: no root there is decided.
    singular: f64,
    /// The singular point the boundary may pass through: `+1` above the
    /// centre along the axis, `-1` below it, `0` either (unused when
    /// `singular` is zero).
    pole: f64,
}

/// One boundary circle's reading for [`SpindleSheet::read`]: the range of
/// the stated arc's residual, the error charged to it, the range of its
/// height along the axis, the edge tolerance, the wire it belongs to and a
/// lower bound on its distance from either singular point.
struct SheetArc {
    least: f64,
    most: f64,
    error: f64,
    low: f64,
    high: f64,
    tol: f64,
    wire: usize,
    clear: f64,
}

/// A lower bound on the distance from `point` to the arc `[a, b]` of
/// `circle`. Off the arc's angular range, the squared distance
/// `h² + ρ² + r² − 2 r ρ cos(θ − θ_p)` is least at an end; otherwise, or
/// where the point's angle is not certain, the whole circle's distance
/// `hypot(ρ − r, h)` bounds it.
fn arc_clearance(circle: &remus_math::curves::Circle3D, a: f64, b: f64, point: Point3) -> f64 {
    use std::f64::consts::TAU;
    let magnitude = |p: Point3| p.0.into_iter().map(f64::abs).fold(0., f64::max);
    let radius = circle.radius();
    let w = point - circle.center();
    let h = w.dot(circle.normal());
    let (x, y) = (w.dot(circle.u_axis()), w.dot(circle.v_axis()));
    let rho = x.hypot(y);
    let whole = (rho - radius).hypot(h);
    let scale = magnitude(point) + magnitude(circle.center()) + radius;
    // The point's angle about the circle, uncertain by the rounding of its
    // offset over its distance from the circle's axis, and the domain's.
    let slack = 16. * f64::EPSILON * (scale / rho + a.abs() + b.abs() + TAU);
    let distance = if slack.is_nan() || slack >= 0.25 || b - a + 2. * slack >= TAU {
        whole
    } else {
        let angle = y.atan2(x);
        if (angle - (a - slack)).rem_euclid(TAU) <= b - a + 2. * slack {
            whole
        } else {
            (point - circle.evaluate(a))
                .length()
                .min((point - circle.evaluate(b)).length())
        }
    };
    distance - 64. * f64::EPSILON * scale
}

/// The range of `base + amplitude cos(angle - phase)` over `[a, b]`.
fn sinusoid_range(base: f64, amplitude: f64, phase: f64, a: f64, b: f64) -> (f64, f64) {
    use std::f64::consts::{PI, TAU};
    let at = |angle: f64| amplitude.mul_add((angle - phase).cos(), base);
    let (mut least, mut most) = (at(a).min(at(b)), at(a).max(at(b)));
    if b - a >= TAU || (phase - a).rem_euclid(TAU) <= b - a {
        most = base + amplitude;
    }
    if b - a >= TAU || (phase + PI - a).rem_euclid(TAU) <= b - a {
        least = base - amplitude;
    }
    (least, most)
}

impl SpindleSheet {
    // Along a circle the residual is a sinusoid of the circle angle, so its
    // range over each trimmed arc is closed form. Charge the edge tolerance,
    // which separates the curve from the surface the trim bounds. The sign
    // is v-monotone within a sheet, so a boundary that keeps one sign with
    // a margin confines a non-wrapping chart region, interior included.
    fn read(topo: &Topology, id: FaceId, t: &ToroidalSurface) -> Result<Self, CheckError> {
        let unresolved = || refused("unresolved spindle torus sheet");
        let magnitude = |p: Point3| p.0.into_iter().map(f64::abs).fold(0., f64::max);
        let divider = (t.minor_radius() - t.major_radius()) * (t.minor_radius() + t.major_radius());
        let face = topo.face(id)?;
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        let mut arcs = Vec::new();
        // The singular points, `±h` along the axis from the centre.
        let height = divider.sqrt();
        let poles = [
            t.center() + t.z_axis() * height,
            t.center() - t.z_axis() * height,
        ];
        let wires = std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied());
        for (index, wire) in wires.enumerate() {
            for oe in topo.wire(wire)?.edges() {
                let edge = topo.edge(oe.edge())?;
                let EdgeCurve::Circle(circle) = edge.curve() else {
                    return Err(unresolved());
                };
                let (a, b) = edge
                    .strict_domain()
                    .map_err(crate::error::edge_domain_validation)?;
                let (a, b) = (a.min(b), a.max(b));
                let vertex = topo
                    .vertex(edge.start())?
                    .tolerance()
                    .max(topo.vertex(edge.end())?.tolerance());
                let tol = edge.effective_tolerance(vertex);
                let q = circle.center() - t.center();
                let radius = circle.radius();
                let (x, y) = (q.dot(circle.u_axis()), q.dot(circle.v_axis()));
                let base = q.length_squared() + radius * radius - divider;
                let amplitude = 2. * radius * x.hypot(y);
                let phase = y.atan2(x);
                let (least, most) = sinusoid_range(base, amplitude, phase, a, b);
                let reach = q.length() + radius;
                let placed =
                    16. * f64::EPSILON * (magnitude(circle.center()) + magnitude(t.center()));
                let error = 2. * reach * (tol + placed)
                    + tol * tol
                    + 64.
                        * f64::EPSILON
                        * (reach * reach + divider.abs() + amplitude * (1. + a.abs() + b.abs()));
                lo = lo.min(least - error);
                hi = hi.max(most + error);
                // The arc's height along the axis, from the torus centre.
                let axis = t.z_axis();
                let (zu, zv) = (circle.u_axis().dot(axis), circle.v_axis().dot(axis));
                let (low, high) =
                    sinusoid_range(q.dot(axis), radius * zu.hypot(zv), zv.atan2(zu), a, b);
                let clear = poles
                    .iter()
                    .map(|&pole| arc_clearance(circle, a, b, pole))
                    .fold(f64::INFINITY, f64::min);
                arcs.push(SheetArc {
                    least,
                    most,
                    error,
                    low,
                    high,
                    tol,
                    wire: index,
                    clear,
                });
            }
        }
        if !(lo.is_finite() && hi.is_finite()) {
            return Err(unresolved());
        }
        if lo > 0. {
            Ok(Self {
                sign: 1.,
                clearance: lo,
                singular: 0.,
                pole: 0.,
            })
        } else if hi < 0. {
            Ok(Self {
                sign: -1.,
                clearance: -hi,
                singular: 0.,
                pole: 0.,
            })
        } else {
            Self::beside_singular_point(t, &arcs).ok_or_else(unresolved)
        }
    }

    // A boundary that passes near a singular point, where the sheets close
    // in on each other faster than the edge tolerance can tell them apart
    // (a crease round a hair wider than the rounds beside it leaves a torus
    // of ring radius a few microns). Off the sheet's own boundary only at
    // the stated arcs' points whose residual is within their error, the
    // face is on the one sheet its other points name. Those points of the
    // true boundary, within the edge tolerance of the stated arcs, have
    // `|2 R s| ≤ 2 error`, so they lie within a reach of a singular point
    // that follows from `s` alone. Where they gather about only one of the
    // two singular points, a face may cross to the other sheet only inside
    // that reach of that point (the boundary keeps clear of the other, so
    // the face does not reach it). No root within that reach is decided,
    // and no root anywhere is decided from the clearance.
    fn beside_singular_point(t: &ToroidalSurface, arcs: &[SheetArc]) -> Option<Self> {
        let (major, minor) = (t.major_radius(), t.minor_radius());
        let positive = arcs.iter().any(|arc| arc.most - arc.error > 0.);
        let negative = arcs.iter().any(|arc| arc.least + arc.error < 0.);
        if positive == negative || major.is_nan() || major <= 0. {
            return None;
        }
        let sign = if positive { 1. } else { -1. };
        // The two sheets meet only at the singular points, so a boundary
        // curve passes from one to the other only through one of them. Each
        // true boundary curve lies within its edge tolerance of its stated
        // arc: where every stated arc stays farther than that from both
        // singular points, each wire keeps the sheet of its own points whose
        // residual is certain. When every wire has one, all on the named
        // sheet, the face lies on that sheet alone (its chart region, which
        // does not wrap, holds neither singular point), so a root whose
        // sheet is certain is decided by it, even beside a singular point.
        let named = |arc: &SheetArc| {
            if positive {
                arc.most - arc.error > 0.
            } else {
                arc.least + arc.error < 0.
            }
        };
        let wires = arcs.iter().map(|arc| arc.wire + 1).max().unwrap_or(0);
        if arcs
            .iter()
            .all(|arc| arc.clear > arc.tol * 64_f64.mul_add(f64::EPSILON, 1.))
            && (0..wires).all(|w| arcs.iter().any(|arc| arc.wire == w && named(arc)))
        {
            return Some(Self {
                sign,
                clearance: 0.,
                singular: 0.,
                pole: 0.,
            });
        }
        // The arcs with a point whose residual's sign is not certain.
        let unsure = |arc: &&SheetArc| {
            if positive {
                arc.least - arc.error <= 0.
            } else {
                arc.most + arc.error >= 0.
            }
        };
        let (mut error, mut tol) = (0_f64, 0_f64);
        for arc in arcs.iter().filter(unsure) {
            error = error.max(arc.error);
            tol = tol.max(arc.tol);
        }
        // `h` is the singular points' height above and below the centre.
        // On the torus `|S - p|² = s² + (|z| - h)²` with
        // `||z| - h| ≤ |s| (|s| + 2 R) / h`.
        let height = ((minor - major) * (minor + major)).sqrt();
        let s = error / major;
        let reach = (s * ((s + 2. * major) / height).hypot(1.) + tol)
            * 64_f64.mul_add(f64::EPSILON, 1.)
            + 64. * f64::EPSILON * (minor + major);
        if !(reach.is_finite() && reach <= 0.25 * height) {
            return None;
        }
        // Each such point is within `reach` of `±h`: name the one.
        let rounding = 64. * f64::EPSILON * (minor + major);
        let (mut above, mut below) = (false, false);
        for arc in arcs.iter().filter(unsure) {
            above |= arc.high + rounding >= height - reach;
            below |= arc.low - rounding <= reach - height;
        }
        if above && below {
            return None;
        }
        Some(Self {
            sign,
            clearance: 0.,
            singular: reach,
            pole: if above {
                1.
            } else if below {
                -1.
            } else {
                0.
            },
        })
    }

    // The exact root lies in the contact's window. Charge its width and the
    // rounding of the reconstructed point, so a resolved sign is the root's.
    // Near the axis, where the sheets meet, a face clear of it has no root.
    fn holds(
        &self,
        ray: &Ray,
        t: &ToroidalSurface,
        contact: &LineTorusContact,
    ) -> Result<bool, CheckError> {
        let magnitude = |p: Point3| p.0.into_iter().map(f64::abs).fold(0., f64::max);
        let point = ray.origin + ray.unit * contact.t;
        let d = point - t.center();
        let divider = (t.minor_radius() - t.major_radius()) * (t.minor_radius() + t.major_radius());
        let residual = d.length_squared() - divider;
        let delta = (contact.t_hi - contact.t_lo).abs()
            + 16.
                * f64::EPSILON
                * (magnitude(ray.origin)
                    + contact.t.abs()
                    + magnitude(point)
                    + magnitude(t.center()));
        let error = 2. * d.length() * delta
            + delta * delta
            + 8. * f64::EPSILON * (d.length_squared() + divider.abs());
        if !residual.is_finite() || !error.is_finite() {
            return Err(refused("unresolved spindle torus sheet"));
        }
        // Near the singular point its boundary approaches, the face may
        // cross to the other sheet. Its boundary keeps clear of the other.
        if self.singular > 0. {
            let z = d.dot(t.z_axis());
            let s = (d - t.z_axis() * z).length();
            let height = divider.sqrt();
            let from = if self.pole == 0. {
                s.hypot(z.abs() - height)
            } else {
                s.hypot(z - self.pole * height)
            };
            if !from.is_finite()
                || from
                    <= self.singular + delta + 64. * f64::EPSILON * (d.length() + t.minor_radius())
            {
                return Err(refused("unresolved spindle torus sheet"));
            }
        }
        if residual.abs() > error {
            return Ok((residual > 0.) == (self.sign > 0.));
        }
        if self.clearance > 2. * error {
            return Ok(false);
        }
        Err(refused("unresolved spindle torus sheet"))
    }
}

/// A positive-weight rational Bézier in coordinates relative to the axis
/// origin. Keeping Euclidean points lets adjacent spans share *identical*
/// ends even when their homogeneous scales differ.
#[derive(Clone, Copy)]
struct Control {
    point: Vec3,
    weight: f64,
}

impl Control {
    fn blend(self, other: Self, left: f64, t: f64) -> Self {
        let a = left * self.weight;
        let b = t * other.weight;
        Self {
            point: self.point * (a / (a + b)) + other.point * (b / (a + b)),
            weight: a + b,
        }
    }
}

/// One clipped knot span at a time, as in the loop nesting proof. The
/// blossom at a repeated p-i times and b repeated i times gives control i.
/// Reading just the active window avoids whole-curve knot insertion for
/// each span of a long fitted section.
fn wall_spline(
    curve: &NurbsCurve,
    origin: Point3,
    lo: f64,
    hi: f64,
) -> Result<Vec<Vec<Control>>, CheckError> {
    curve.validate()?;
    let p = curve.degree();
    let knots = curve.knots();
    if p == 0
        || p > 32
        || knots.windows(2).any(|k| k[0] > k[1])
        || !(knots[knots.len() - 1] - knots[0]).is_finite()
    {
        return Err(refused("unsupported ray trim spline"));
    }
    let mut pieces = Vec::new();
    for k in p..curve.control_points().len() {
        let (a, b) = (knots[k].max(lo), knots[k + 1].min(hi));
        if a >= b {
            continue;
        }
        let scale = curve.weights()[k - p..=k]
            .iter()
            .copied()
            .fold(0., f64::max);
        let window: Vec<_> = (k - p..=k)
            .map(|i| Control {
                point: curve.control_points()[i] - origin,
                weight: curve.weights()[i] / scale,
            })
            .collect();
        if window
            .iter()
            .any(|c| !c.weight.is_normal() || c.weight <= 0.0)
        {
            return Err(refused("unresolved ray trim weights"));
        }
        let mut piece = Vec::with_capacity(p + 1);
        let mut work = window.clone();
        for i in 0..=p {
            work.copy_from_slice(&window);
            for level in 1..=p {
                let t = if level <= p - i { a } else { b };
                for j in (level..=p).rev() {
                    let g = k - p + j;
                    // Computing one coefficient as 1 minus the other
                    // loses an endpoint term that a large weight amplifies.
                    let upper = knots[g + p + 1 - level];
                    let width = upper - knots[g];
                    let alpha = (t - knots[g]) / width;
                    let beta = (upper - t) / width;
                    if !(0.0..=1.0).contains(&alpha) || !(0.0..=1.0).contains(&beta) {
                        return Err(refused("unresolved ray trim knot"));
                    }
                    work[j] = work[j - 1].blend(work[j], beta, alpha);
                }
            }
            piece.push(work[p]);
        }
        pieces.push(piece);
    }
    Ok(pieces)
}

/// The circular/elliptical arc's middle control is the intersection of
/// its end tangents, with weight cos(half sweep). Split before a half turn
/// so all weights are positive. A hyperbola uses cosh in place of cos.
fn wall_pieces(
    curve: &EdgeCurve,
    origin: Point3,
    start: Point3,
    end: Point3,
    lo: f64,
    hi: f64,
) -> Result<Vec<Vec<Control>>, CheckError> {
    let unit = |p| Control {
        point: p - origin,
        weight: 1.0,
    };
    let count = match curve {
        EdgeCurve::Line => return Ok(vec![vec![unit(start), unit(end)]]),
        EdgeCurve::NurbsCurve(n) => return wall_spline(n, origin, lo, hi),
        EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) => 4,
        EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => 1,
    };
    let mut pieces = Vec::new();
    let mut a = lo;
    for i in 1..=count {
        let b = if i == count {
            hi
        } else {
            (hi - lo).mul_add(f64::from(i) / f64::from(count), lo)
        };
        if b <= a {
            return Err(refused("unresolved ray trim interval"));
        }
        let half = (b - a) * 0.5;
        let at = |t| unit(curve.evaluate_with_endpoints(t, start, end));
        let first = at(a);
        // Start tangent avoids rounding the middle parameter onto an end
        // of an arc stored many turns from zero.
        let elliptic = |derivative: Vec3| Control {
            point: first.point + derivative * half.tan(),
            weight: half.cos(),
        };
        let control = match curve {
            EdgeCurve::Circle(c) => elliptic(c.tangent(a) * c.radius()),
            EdgeCurve::Ellipse(e) => elliptic(e.tangent(a)),
            EdgeCurve::Hyperbola(h) => Control {
                point: h.tangent_intersection(a, b) - origin,
                weight: half.cosh(),
            },
            EdgeCurve::Parabola(p) => unit(p.tangent_intersection(a, b)),
            EdgeCurve::Line | EdgeCurve::NurbsCurve(_) => {
                return Err(refused("invalid ray trim conic"));
            }
        };
        pieces.push(vec![first, control, at(b)]);
        a = b;
    }
    Ok(pieces)
}

struct WallPiece {
    control: Vec<Control>,
    edge: EdgeId,
    error: f64,
}

enum WallCarrier {
    Cylinder(f64),
    Cone(f64),
}

struct WallTrim {
    origin: Point3,
    axis: Vec3,
    carrier: WallCarrier,
    pieces: Vec<WallPiece>,
}

impl WallTrim {
    fn read(
        topo: &Topology,
        id: FaceId,
        origin: Point3,
        axis: Vec3,
        carrier: WallCarrier,
    ) -> Result<Option<Self>, CheckError> {
        let face = topo.face(id)?;
        let wires = std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied());
        let mut curved = false;
        for wire in wires.clone() {
            for oe in topo.wire(wire)?.edges() {
                let edge = topo.edge(oe.edge())?;
                curved |= match edge.curve() {
                    EdgeCurve::Line => false,
                    EdgeCurve::Circle(c) => {
                        c.normal().cross(axis).length() > Tolerance::new().angular
                    }
                    EdgeCurve::Ellipse(_)
                    | EdgeCurve::Hyperbola(_)
                    | EdgeCurve::Parabola(_)
                    | EdgeCurve::NurbsCurve(_) => true,
                };
            }
        }
        if !curved {
            return Ok(None);
        }
        let mut wall = Self {
            origin,
            axis,
            carrier,
            pieces: Vec::new(),
        };
        for wire in wires {
            let wire = topo.wire(wire)?;
            let Some(last) = wire.edges().last() else {
                return Err(refused("empty ray trim wire"));
            };
            let mut previous = last.oriented_end(topo.edge(last.edge())?);
            for oe in wire.edges() {
                let edge = topo.edge(oe.edge())?;
                if !wire.is_closed() || oe.oriented_start(edge) != previous {
                    return Err(refused("open ray trim wire"));
                }
                previous = oe.oriented_end(edge);
                let (a, b) = edge
                    .strict_domain()
                    .map_err(crate::error::edge_domain_validation)?;
                // The two traversals of a seam cancel, including for a hit
                // on the seam itself. A seam is not a physical trim.
                if wire
                    .edges()
                    .iter()
                    .any(|other| other.edge() == oe.edge() && other.is_forward() != oe.is_forward())
                {
                    continue;
                }
                wall.add_edge(topo, oe.edge(), a, b)?;
            }
        }
        if wall.pieces.is_empty() {
            return Err(refused("empty curved ray trim"));
        }
        Ok(Some(wall))
    }

    fn add_edge(&mut self, topo: &Topology, id: EdgeId, a: f64, b: f64) -> Result<(), CheckError> {
        let edge = topo.edge(id)?;
        let (start, end) = (topo.vertex(edge.start())?, topo.vertex(edge.end())?);
        let tol = edge.effective_tolerance(start.tolerance().max(end.tolerance()));
        let fit = match edge.curve() {
            EdgeCurve::NurbsCurve(_) => tol,
            EdgeCurve::Circle(c)
                if c.normal().cross(self.axis).length() > Tolerance::new().angular =>
            {
                // A far rigid placement can tilt a rim past the angular
                // threshold. Bound the whole circle's radial displacement
                // by the centre offset, radius mismatch and maximal tilt.
                let offset = c.center() - self.origin;
                let lateral = offset.cross(self.axis).length();
                let tilt = c.radius() * c.normal().cross(self.axis).length();
                let (deviation, message) = match self.carrier {
                    WallCarrier::Cylinder(radius) => (
                        lateral + (radius - c.radius()).abs() + tilt,
                        "unresolved cylinder rim",
                    ),
                    WallCarrier::Cone(angle) => {
                        // Rotate the circle to the nearer axial normal.
                        // The maximum displacement is 2r sin(theta/2),
                        // bounded by sqrt(2) r sin(theta) for theta <= pi/2.
                        // Recenter on the axis, then project the meridian
                        // point (radius, |height|) onto the generator. The
                        // angle is measured from the radial plane.
                        let height = offset.dot(self.axis).abs();
                        let (sin, cos) = angle.sin_cos();
                        let residual = (c.radius() * sin - height * cos).abs();
                        let arithmetic = 64. * f64::EPSILON * (offset.length() + c.radius());
                        (
                            lateral + std::f64::consts::SQRT_2 * tilt + residual + arithmetic,
                            "unresolved cone rim",
                        )
                    }
                };
                if !deviation.is_finite() || deviation > tol {
                    return Err(refused(message));
                }
                deviation
            }
            EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::Line => 0.0,
        };
        WallPiece::append(&mut self.pieces, topo, id, self.origin, (a, b), fit)
    }
}

impl WallPiece {
    fn append(
        out: &mut Vec<Self>,
        topo: &Topology,
        id: EdgeId,
        origin: Point3,
        (a, b): (f64, f64),
        fit: f64,
    ) -> Result<(), CheckError> {
        let edge = topo.edge(id)?;
        let (start, end) = (topo.vertex(edge.start())?, topo.vertex(edge.end())?);
        let tol = edge.effective_tolerance(start.tolerance().max(end.tolerance()));
        let (first, last) = if a < b {
            (start.point(), end.point())
        } else {
            (end.point(), start.point())
        };
        let pieces = wall_pieces(edge.curve(), origin, first, last, a.min(b), a.max(b))?;
        let count = pieces.len();
        if count == 0 || !tol.is_finite() || tol < 0.0 {
            return Err(refused("invalid curved ray trim"));
        }
        let mut joint = first - origin;
        for (i, mut control) in pieces.into_iter().enumerate() {
            let n = control.len() - 1;
            let next = if i + 1 == count {
                last - origin
            } else {
                control[n].point
            };
            let gap = (joint - control[0].point)
                .length()
                .max((next - control[n].point).length());
            let mut scale = origin.0.into_iter().map(f64::abs).fold(0., f64::max);
            for c in &control {
                if !c.point.length().is_finite() || !c.weight.is_normal() || c.weight <= 0.0 {
                    return Err(refused("invalid ray trim control"));
                }
                scale = scale.max(c.point.length());
            }
            // The same topological vertex supplies the half-open sign on
            // both sides of a join. Moving either end by at most gap moves
            // the rational curve by at most gap, by positivity.
            // Allow for the blossom and up to MAX_BISECTIONS de Casteljau
            // triangles, each of degree n in convex combinations.
            let levels =
                (MAX_BISECTIONS + 1) * u32::try_from(n).map_err(|_| refused("ray trim degree"))?;
            let rounding = (128.0 + 8.0 * f64::from(levels)) * f64::EPSILON * scale;
            if gap > tol.max(start.tolerance()).max(end.tolerance()) + rounding {
                return Err(refused("disconnected curved ray trim"));
            }
            control[0].point = joint;
            control[n].point = next;
            joint = next;
            out.push(Self {
                control,
                edge: id,
                error: rounding + gap + fit,
            });
        }
        Ok(())
    }
}

impl WallTrim {
    fn contains(
        &self,
        topo: &Topology,
        point: Point3,
        distance: f64,
        direction: Vec3,
    ) -> Result<bool, CheckError> {
        let q = point - self.origin;
        // Walk *away* from the apex. A drilled cone can have a doubled
        // seam to its tip, with every physical boundary farther down the
        // cone than the hit. Casting across the apex would switch nappes.
        let axis = if self.axis.dot(q) < 0.0 {
            -self.axis
        } else {
            self.axis
        };
        let height = axis.dot(q);
        let tangent = axis.cross(q);
        let radius = tangent.length();
        let base = 64.0
            * f64::EPSILON
            * (distance + q.length() + point.0.into_iter().map(f64::abs).fold(0., f64::max));
        let conical = matches!(self.carrier, WallCarrier::Cone(_));
        let (normal, rounding, angular) = if conical && point == self.origin {
            // The exact axial apex hit has no preferred azimuth. Any
            // ruling works unless the boundary reaches the apex itself.
            (
                remus_math::frame::Frame3::from_normal(self.origin, axis)?.x,
                base,
                0.0,
            )
        } else {
            let normal = tangent.normalize()?;
            let radial = normal.cross(axis);
            let surface_normal = if conical {
                (radial * height - axis * radius).normalize()?
            } else {
                radial
            };
            // Grazing roots amplify position error along the ray.
            let rounding = base / surface_normal.dot(direction).abs();
            if !rounding.is_finite() || radius <= rounding || (conical && height <= rounding) {
                return Err(refused("unresolved ray trim at axis"));
            }
            (normal, rounding, rounding / radius)
        };
        let cut = Ruling {
            axis,
            normal,
            radial: normal.cross(axis),
            height,
        };
        let mut inside = false;
        for piece in &self.pieces {
            let error = piece.error + rounding;
            let Some(crosses) = cut.crosses(&piece.control, error, angular, 0) else {
                // Only an actual boundary witness can resolve an ambiguous
                // ruling. In particular a fitted section has no exact side
                // inside its fit band.
                let edge = topo.edge(piece.edge)?;
                if matches!(edge.curve(), EdgeCurve::Line | EdgeCurve::Circle(_))
                    && edge::point_to_edge(topo, point, piece.edge)?.0 == 0.0
                {
                    return Ok(true);
                }
                return Err(refused("unresolved curved ray trim contact"));
            };
            inside ^= crosses;
        }
        Ok(inside)
    }
}

/// Cast from the hit along its ruling toward +infinity. On either wall
/// this is a vertical ray in (azimuth, height), but no angle is unwrapped.
/// A crossing is a zero of normal.p with radial.p > 0 and axis.p > height.
/// These three affine tests bound the *whole* positive control hull. When
/// both inequalities hold throughout, endpoint signs alone give parity,
/// even for tangencies and multiple roots. Otherwise bisect or abstain.
struct Ruling {
    axis: Vec3,
    normal: Vec3,
    radial: Vec3,
    height: f64,
}

const MAX_BISECTIONS: u32 = 48;

impl Ruling {
    fn crosses(&self, control: &[Control], error: f64, angular: f64, depth: u32) -> Option<bool> {
        let mut positive = true;
        let mut negative = true;
        let mut behind = true;
        let mut below = true;
        let mut eligible = true;
        for c in control {
            let side = self.normal.dot(c.point);
            let radial = self.radial.dot(c.point);
            let height = self.axis.dot(c.point) - self.height;
            let margin = error + angular * c.point.length();
            positive &= side > margin;
            negative &= side < -margin;
            behind &= radial < -margin;
            below &= height < -error;
            eligible &= radial > margin && height > error;
        }
        if positive || negative || behind || below {
            return Some(false);
        }
        if eligible {
            let sign = |c: &Control| self.normal.dot(c.point) > 0.0;
            return Some(sign(control.first()?) != sign(control.last()?));
        }
        if depth >= MAX_BISECTIONS {
            return None;
        }
        let (left, right) = bisect_controls(control)?;
        // Traversal direction is immaterial to parity.
        Some(
            self.crosses(&left, error, angular, depth + 1)?
                ^ self.crosses(&right, error, angular, depth + 1)?,
        )
    }
}

/// Both halves start at the original endpoints and run to the midpoint.
fn bisect_controls(control: &[Control]) -> Option<(Vec<Control>, Vec<Control>)> {
    let mut work = control.to_vec();
    let mut left = vec![*control.first()?];
    let mut right = vec![*control.last()?];
    for n in (1..control.len()).rev() {
        for j in 0..n {
            work[j] = work[j].blend(work[j + 1], 0.5, 0.5);
        }
        left.push(work[0]);
        right.push(work[n - 1]);
    }
    Some((left, right))
}

/// Closed fitted sections on a ring torus. Work on a cylinder cut through
/// a proved gap in azimuth, leaving the tube angle periodic. No sampled
/// polygon or assumption that the section is a single-valued graph.
mod torus_sections {
    use super::{
        CheckError, Control, EdgeCurve, FaceId, MAX_BISECTIONS, Point3, Ray, Topology,
        ToroidalSurface, Vec3, WallPiece, bisect_controls, refused,
    };
    use remus_math::compact_sort::CompactSort;
    use remus_topology::wire::OrientedEdge;
    use std::f64::consts::{PI, TAU};

    fn wrap(angle: f64) -> f64 {
        (angle + PI).rem_euclid(TAU) - PI
    }

    struct Chart {
        u: f64,
        v: f64,
        du: f64,
        dv: f64,
    }

    impl Chart {
        // Both projections (x,y) and (hypot(x,y)-R,z) are nonexpanding.
        // A ball of radius b about the first control therefore subtends
        // at most asin(b/r) in each chart. Charge the departure from the
        // carrier too: distance to the tube is itself 1-Lipschitz.
        fn enclose(t: &ToroidalSurface, p: Vec3, radius: f64, error: f64) -> Option<Self> {
            let x = p.dot(t.x_axis());
            let y = p.dot(t.y_axis());
            let z = p.dot(t.z_axis());
            let rho = x.hypot(y);
            let radial = rho - t.major_radius();
            let tube = radial.hypot(z);
            let b = 2. * radius
                + error
                + (tube - t.minor_radius()).abs()
                + 128. * f64::EPSILON * t.major_radius();
            // Stay away from both projection poles, and keep even a
            // straddling span clear of the opposite angle's branch cut.
            if !b.is_finite() || b >= 0.5 * rho.min(tube) {
                return None;
            }
            Some(Self {
                u: y.atan2(x),
                v: z.atan2(radial),
                du: (b / rho).asin(),
                dv: (b / tube).asin(),
            })
        }

        fn hull(t: &ToroidalSurface, control: &[Control], error: f64) -> Option<Self> {
            let p = control.first()?.point;
            let radius = control
                .iter()
                .map(|c| (c.point - p).length())
                .fold(0., f64::max);
            Self::enclose(t, p, radius, error)
        }

        // Signed intersections with a constant-v line, regardless of u.
        // Shared endpoints have identical half-open signs. Multiple roots
        // and tangencies within the span cancel in the signed count.
        fn step(&self, t: &ToroidalSurface, control: &[Control], v: f64) -> Option<i32> {
            let a = wrap(self.v - v);
            if a.abs() > self.dv {
                return Some(0);
            }
            let p = control.last()?.point;
            let r = p.dot(t.x_axis()).hypot(p.dot(t.y_axis())) - t.major_radius();
            let b = wrap(p.dot(t.z_axis()).atan2(r) - v);
            Some(i32::from(b > 0.) - i32::from(a > 0.))
        }

        fn crossings(
            &self,
            t: &ToroidalSurface,
            control: &[Control],
            error: f64,
            hit: &Self,
            depth: u32,
        ) -> Option<i32> {
            if wrap(self.v - hit.v).abs() > self.dv + hit.dv {
                return Some(0);
            }
            let d = wrap(self.u - hit.u);
            if d.abs() > self.du + hit.du {
                return if d > 0. {
                    self.step(t, control, hit.v)
                } else {
                    Some(0)
                };
            }
            if depth >= MAX_BISECTIONS {
                return None;
            }
            let (left, right) = bisect_controls(control)?;
            let count =
                |c: &[Control]| Self::hull(t, c, error)?.crossings(t, c, error, hit, depth + 1);
            // The second half runs backwards.
            Some(count(&left)? - count(&right)?)
        }
    }

    // For positive rational weights the tangent is a positive combination
    // of forward control differences: differentiate the quotient and pair
    // Bernstein terms i < j (each coefficient contains j-i). Bound the
    // chart differential on the whole convex hull. A common strict sign
    // proves injectivity, including between the knots of a fitted rim.
    fn directions(t: &ToroidalSurface, piece: &WallPiece) -> u8 {
        use super::super::spherical_trim_math::{I, dot, sub, vector};
        let local = |c: &Control| {
            let p = vector(c.point).map(|v| {
                v.add(I {
                    lo: -piece.error,
                    hi: piece.error,
                })
            });
            [t.x_axis(), t.y_axis(), t.z_axis()].map(|axis| dot(p, vector(axis)))
        };
        let points: Vec<_> = piece.control.iter().map(local).collect();
        let [x, y, z] = points.iter().fold(points[0], |bounds, p| {
            std::array::from_fn(|i| I {
                lo: bounds[i].lo.min(p[i].lo),
                hi: bounds[i].hi.max(p[i].hi),
            })
        });
        let square = |v: I| v.abs().mul(v.abs());
        let rho2 = square(x).add(square(y));
        if !rho2.finite() || rho2.lo <= 0. {
            return 0;
        }
        let rho = I {
            lo: rho2.lo.sqrt().next_down(),
            hi: rho2.hi.sqrt().next_up(),
        };
        let r = rho.sub(I::point(t.major_radius()));
        let tube2 = square(r).add(square(z));
        if !tube2.finite() || tube2.lo <= 0. {
            return 0;
        }
        // Scale both angle derivatives by the same positive rho² tube².
        // Include diagonals so a right-angle join can be certified too.
        points.windows(2).fold(u8::MAX, |mask, pair| {
            let [dx, dy, dz] = sub(pair[1], pair[0]);
            let du = x.mul(dy).sub(y.mul(dx)).mul(tube2);
            let dv = r
                .mul(rho)
                .mul(dz)
                .sub(z.mul(x.mul(dx).add(y.mul(dy))))
                .mul(rho);
            mask & [dv, du, du.add(dv), du.sub(dv)]
                .into_iter()
                .enumerate()
                .fold(0, |bits, (i, d)| {
                    let sign = u8::from(d.lo > 0.) | (u8::from(d.hi < 0.) << 1);
                    bits | (sign << (2 * i))
                })
        })
    }

    struct Span {
        chart: Chart,
        piece: WallPiece,
        depth: u32,
        directions: u8,
    }

    // Bound both the number of generated spans and the work spent
    // separating nearby pieces. Depth alone permits an exponential tree.
    const MAX_SPANS: usize = 65_536;
    const MAX_PAIRS: usize = 1_000_000;

    impl Span {
        fn append(
            t: &ToroidalSurface,
            piece: WallPiece,
            depth: u32,
            out: &mut Vec<Self>,
        ) -> Option<()> {
            if out.len() >= MAX_SPANS {
                return None;
            }
            if let Some(chart) = Chart::hull(t, &piece.control, piece.error) {
                let directions = directions(t, &piece);
                if directions != 0 {
                    out.push(Self {
                        chart,
                        piece,
                        depth,
                        directions,
                    });
                    return Some(());
                }
            }
            if depth >= MAX_BISECTIONS {
                return None;
            }
            let (left, mut right) = bisect_controls(&piece.control)?;
            right.reverse();
            for control in [left, right] {
                Self::append(t, WallPiece { control, ..piece }, depth + 1, out)?;
            }
            Some(())
        }
    }

    // At a join, a common increasing coordinate in the local lift proves
    // that only the shared endpoint coincides. For every other pair prove
    // disjointness modulo both periods, refining overlapping boxes as needed.
    fn disjoint(t: &ToroidalSurface, a: &Span, b: &Span, budget: &mut usize) -> Option<()> {
        *budget = budget.checked_sub(1)?;
        if wrap(a.chart.u - b.chart.u).abs() > a.chart.du + b.chart.du
            || wrap(a.chart.v - b.chart.v).abs() > a.chart.dv + b.chart.dv
        {
            return Some(());
        }
        let (a, b) = if a.chart.du + a.chart.dv >= b.chart.du + b.chart.dv {
            (a, b)
        } else {
            (b, a)
        };
        if a.depth >= MAX_BISECTIONS {
            return None;
        }
        let (left, right) = bisect_controls(&a.piece.control)?;
        for control in [left, right] {
            let chart = Chart::hull(t, &control, a.piece.error)?;
            let half = Span {
                chart,
                piece: WallPiece { control, ..a.piece },
                depth: a.depth + 1,
                directions: 0,
            };
            disjoint(t, &half, b, budget)?;
        }
        Some(())
    }

    fn simple(t: &ToroidalSurface, spans: &[Span], turn: i32, center: f64) -> Option<()> {
        // One strictly monotone turn already gives an embedding in the
        // periodic tube coordinate, regardless of the azimuth variation.
        if turn.abs() == 1 && spans.iter().fold(3, |m, s| m & s.directions) != 0 {
            return Some(());
        }
        let mut budget = MAX_PAIRS;
        let mut order = Vec::with_capacity(spans.len());
        for (i, s) in spans.iter().enumerate() {
            if s.directions & spans[(i + 1) % spans.len()].directions == 0 {
                return None;
            }
            let u = wrap(s.chart.u - center);
            order.push((u - s.chart.du, u + s.chart.du, i));
        }
        order.compact_sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        for (k, &(_, hi, i)) in order.iter().enumerate() {
            for &(lo, _, j) in &order[k + 1..] {
                if lo > hi {
                    break;
                }
                if i.abs_diff(j) != 1 && i.abs_diff(j) != spans.len() - 1 {
                    disjoint(t, &spans[i], &spans[j], &mut budget)?;
                }
            }
        }
        Some(())
    }

    struct Rim {
        spans: Vec<Span>,
        center: f64,
        half: f64,
        sense: i32,
        turn: i32,
    }

    impl Rim {
        fn read(
            topo: &Topology,
            t: &ToroidalSurface,
            oe: OrientedEdge,
        ) -> Result<Self, CheckError> {
            let e = topo.edge(oe.edge())?;
            let (a, b) = e
                .strict_domain()
                .map_err(crate::error::edge_domain_validation)?;
            // The curve must close before endpoint adjustment. Otherwise a short retrace
            // can disappear when both ends are replaced by one vertex.
            // Full clamped splines interpolate their end poles. Exclude
            // discontinuous interior knots for the same reason.
            let EdgeCurve::NurbsCurve(curve) = e.curve() else {
                return Err(refused("unsupported torus section"));
            };
            curve.validate()?;
            let knots = curve.knots();
            let poles = curve.control_points();
            let p = curve.degree();
            let (lo, hi) = curve.domain();
            #[expect(clippy::float_cmp, reason = "Knot multiplicities are exact")]
            if (a.min(b), a.max(b)) != (lo, hi)
                || poles.first() != poles.last()
                || knots[..=p].iter().any(|&x| x != lo)
                || knots[poles.len()..].iter().any(|&x| x != hi)
                || knots[p + 1] == lo
                || knots[poles.len() - 1] == hi
                || knots[p + 1..poles.len()]
                    .windows(p + 1)
                    .any(|w| w[0] == w[p])
            {
                return Err(refused("unresolved torus section closure"));
            }
            let tol = e.effective_tolerance(topo.vertex(e.start())?.tolerance());
            let mut pieces = Vec::new();
            WallPiece::append(&mut pieces, topo, oe.edge(), t.center(), (a, b), tol)?;
            let sense = if (b > a) == oe.is_forward() { 1 } else { -1 };
            let mut spans = Vec::new();
            let mut turn = 0;
            let (mut lo, mut hi) = (0_f64, 0_f64);
            let mut base = None;
            let unresolved = || refused("unresolved torus section simplicity");
            for piece in pieces {
                Span::append(t, piece, 0, &mut spans).ok_or_else(unresolved)?;
            }
            for Span { chart, piece, .. } in &spans {
                let u = wrap(chart.u - *base.get_or_insert(chart.u));
                lo = lo.min(u - chart.du);
                hi = hi.max(u + chart.du);
                turn += sense
                    * chart
                        .step(t, &piece.control, 0.)
                        .ok_or_else(|| refused("empty torus section"))?;
            }
            // A single azimuth chart must contain the entire loop.
            if hi - lo >= PI {
                return Err(refused("unresolved torus section extent"));
            }
            let center = base.ok_or_else(|| refused("empty torus section"))? + (lo + hi) * 0.5;
            simple(t, &spans, turn, center).ok_or_else(unresolved)?;
            Ok(Self {
                spans,
                center,
                half: (hi - lo) * 0.5,
                sense,
                turn,
            })
        }

        fn winding(&self, t: &ToroidalSurface, hit: &Chart) -> Option<i32> {
            if 2. * self.half + hit.du >= PI {
                return None;
            }
            let mut count = 0;
            for Span {
                chart,
                piece,
                depth,
                ..
            } in &self.spans
            {
                count += chart.crossings(t, &piece.control, piece.error, hit, *depth)?;
            }
            Some(self.sense * count)
        }

        // Zero net turns alone could describe a retraced curve or the
        // opposite side of a pocket. Require a witness with the correct
        // signed winding. The mean direction only proposes the witness.
        fn pocket(&self, t: &ToroidalSurface, hole: bool) -> bool {
            let (mut y, mut x) = (0., 0.);
            for Span { chart, .. } in &self.spans {
                let (s, c) = chart.v.sin_cos();
                y += s;
                x += c;
            }
            let witness = Chart {
                u: self.center,
                v: y.atan2(x),
                du: 0.,
                dv: 0.,
            };
            self.turn == 0 && self.winding(t, &witness) == Some(if hole { -1 } else { 1 })
        }
    }

    pub(super) struct Trim {
        torus: ToroidalSurface,
        rims: Vec<Rim>,
        full: bool,
    }

    impl Trim {
        pub(super) fn read(
            topo: &Topology,
            id: FaceId,
            t: &ToroidalSurface,
        ) -> Result<Option<Self>, CheckError> {
            let face = topo.face(id)?;
            let mut rims = Vec::new();
            let mut full = false;
            for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                let wire = topo.wire(wid)?;
                let edges = wire.edges();
                let [oe] = edges else {
                    if wid != face.outer_wire()
                        || face.inner_wires().is_empty()
                        || !wire.is_closed()
                        || !super::super::paired_seams(topo, t, edges)?
                    {
                        return Ok(None);
                    }
                    full = true;
                    continue;
                };
                let edge = topo.edge(oe.edge())?;
                if !wire.is_closed()
                    || !edge.is_closed()
                    || !matches!(edge.curve(), EdgeCurve::NurbsCurve(_))
                {
                    return Ok(None);
                }
                rims.push(Rim::read(topo, t, *oe)?);
            }
            if rims.is_empty() {
                return Ok(None);
            }
            for (i, rim) in rims.iter().enumerate() {
                if rims[..i]
                    .iter()
                    .any(|other| wrap(rim.center - other.center).abs() <= rim.half + other.half)
                {
                    return Err(refused("overlapping torus section extents"));
                }
            }
            match rims.as_slice() {
                [a, b] if !full && a.turn.abs() == 1 && a.turn == -b.turn => {
                    if a.turn > 0 {
                        rims.swap(0, 1);
                    }
                }
                _ if (full || rims.len() == 1) && rims.iter().all(|r| r.pocket(t, full)) => {}
                _ => return Err(refused("unresolved torus section winding")),
            }
            Ok(Some(Self {
                torus: t.clone(),
                rims,
                full,
            }))
        }

        pub(super) fn contains(
            &self,
            point: Point3,
            distance: f64,
            ray: &Ray,
        ) -> Result<bool, CheckError> {
            let t = &self.torus;
            let p = point - t.center();
            let radial = p - t.z_axis() * p.dot(t.z_axis());
            let normal = (p - radial.normalize()? * t.major_radius()).normalize()?;
            let error = 128.
                * f64::EPSILON
                * (distance
                    + t.major_radius()
                    + t.center().0.into_iter().map(f64::abs).fold(0., f64::max))
                / normal.dot(ray.unit).abs();
            let unresolved = || refused("unresolved torus section contact");
            let hit = Chart::enclose(t, p, 0., error).ok_or_else(unresolved)?;
            // With the material on the left, a -v rim enters the band
            // along +u and a +v rim leaves it. Inside a rim's extent count
            // toward its right edge, where the material side is known.
            let mut local = None;
            for rim in &self.rims {
                if wrap(hit.u - rim.center).abs() <= rim.half + hit.du {
                    if local.is_some() {
                        return Err(unresolved());
                    }
                    let value = i32::from(self.full || rim.turn < 0)
                        + rim.winding(t, &hit).ok_or_else(unresolved)?;
                    local = Some(match value {
                        0 => false,
                        1 => true,
                        _ => return Err(unresolved()),
                    });
                }
            }
            if let Some(inside) = local {
                return Ok(inside);
            }
            if let [start, end] = self.rims.as_slice()
                && start.turn < 0
            {
                return Ok((hit.u - start.center).rem_euclid(TAU)
                    < (end.center - start.center).rem_euclid(TAU));
            }
            Ok(self.full)
        }
    }
}

/// Two complete meridians (or two complete parallels) bound two possible
/// bands. The surface's own (u, v) frame keeps the material to the left
/// of each traversal, even on a face whose normal flag was reversed.
struct TorusBand {
    circles: Vec<remus_math::curves::Circle3D>,
    meridians: bool,
    start: Vec3,
    end: Vec3,
    error: f64,
}

impl TorusBand {
    fn read(topo: &Topology, id: FaceId, t: &ToroidalSurface) -> Result<Option<Self>, CheckError> {
        use crate::distance::plane_trim::{CompleteConic, complete_conic_cycle};
        let face = topo.face(id)?;
        let [inner] = face.inner_wires() else {
            return Ok(None);
        };
        let z = t.z_axis();
        let major = t.major_radius();
        let minor = t.minor_radius();
        let error = 128.0
            * f64::EPSILON
            * (major + t.center().0.into_iter().map(f64::abs).fold(0., f64::max));
        let mut rims = Vec::new();
        let mut circles = Vec::with_capacity(2);
        for wire in [face.outer_wire(), *inner] {
            let wire = topo.wire(wire)?;
            let Some(CompleteConic::Circle(c)) =
                complete_conic_cycle(topo, wire.edges().iter().copied(), true)?
            else {
                return Ok(None);
            };
            circles.push(c.clone());
            let first = wire.edges()[0];
            let (a, b) = topo
                .edge(first.edge())?
                .strict_domain()
                .map_err(crate::error::edge_domain_validation)?;
            let normal = if (b > a) == first.is_forward() {
                c.normal()
            } else {
                -c.normal()
            };
            let d = c.center() - t.center();
            let height = d.dot(z);
            let radial = d - z * height;
            if !wire.is_closed() || !error.is_finite() {
                return Err(refused("invalid torus trim"));
            }
            if normal.cross(z).length() * c.radius() <= error
                && radial.length() <= error
                && ((c.radius() - major).hypot(height) - minor).abs() <= error
            {
                // +u has the band on its +v side.
                rims.push((
                    false,
                    normal.dot(z) > 0.0,
                    Vec3::new(c.radius() - major, height, 0.0),
                ));
            } else if normal.cross(z.cross(radial)).length() <= error
                && height.abs() <= error
                && (radial.length() - major).abs() <= error
                && (c.radius() - minor).abs() <= error
            {
                // -v has the band on its +u side.
                rims.push((true, normal.dot(z.cross(radial)) > 0.0, radial));
            } else {
                return Err(refused("unresolved torus trim circle"));
            }
        }
        let (meridians, forward, a) = rims[0];
        let (other, backward, b) = rims[1];
        if meridians != other || forward == backward || (b - a).length() <= 2.0 * error {
            return Err(refused("unresolved torus band orientation"));
        }
        let (start, end) = if forward { (a, b) } else { (b, a) };
        Ok(Some(Self {
            circles,
            meridians,
            start,
            end,
            error,
        }))
    }

    fn contains(
        &self,
        t: &ToroidalSurface,
        point: Point3,
        distance: f64,
        ray: &Ray,
    ) -> Result<bool, CheckError> {
        let d = point - t.center();
        let height = d.dot(t.z_axis());
        let radial = d - t.z_axis() * height;
        let (axis, p) = if self.meridians {
            (t.z_axis(), radial)
        } else {
            (
                Vec3::new(0., 0., 1.),
                Vec3::new(radial.length() - t.major_radius(), height, 0.),
            )
        };
        let angle = |a: Vec3, b: Vec3| axis.dot(a.cross(b)).atan2(a.dot(b));
        let span = angle(self.start, self.end).rem_euclid(std::f64::consts::TAU);
        let from_start = angle(self.start, p);
        let to_end = angle(p, self.end);
        let clearance = from_start.abs().min(to_end.abs()) * p.length().min(self.start.length());
        let surface_normal = (d - radial.normalize()? * t.major_radius()).normalize()?;
        let margin =
            (self.error + 64.0 * f64::EPSILON * distance) / surface_normal.dot(ray.unit).abs();
        if !clearance.is_finite() || !margin.is_finite() {
            return Err(refused("unresolved torus band contact"));
        }
        if clearance <= margin {
            // A complete circular rim is the section of the sphere
            // about its center by its own plane. The exact plane sign
            // at the corresponding sphere root must vanish. Proximity
            // alone is insufficient, even for a resolved torus hit.
            for c in &self.circles {
                let delta = point - c.center();
                let slope = delta.dot(ray.unit);
                if (delta.length() - c.radius()).abs() <= margin
                    && delta.dot(c.normal()).abs() <= margin
                    && slope.abs() > margin
                    && sphere_side(ray, c.center(), c.radius(), c.center(), c.normal(), slope)
                        .is_some_and(|sign| sign == 0.)
                {
                    return Ok(true);
                }
            }
            return Err(refused("unresolved torus band contact"));
        }
        Ok(from_start.rem_euclid(std::f64::consts::TAU) < span)
    }
}

#[cfg(test)]
#[test]
fn rational_wall_keeps_the_short_endpoint_factor() -> Result<(), CheckError> {
    let curve = NurbsCurve::new(
        1,
        vec![-1., -1., 1., 1.],
        vec![Point3::new(1., 0., 0.), Point3::new(1., 0., 1.)],
        vec![2_f64.powi(54), 1.],
    )?;
    let pieces = wall_spline(&curve, Point3::new(0., 0., 0.), 1_f64.next_down(), 1.)?;
    assert_eq!(pieces.len(), 1);
    assert!((pieces[0][0].point.z() - 0.5).abs() <= f64::EPSILON);
    assert!((pieces[0][1].point.z() - 1.).abs() <= f64::EPSILON);
    Ok(())
}

// The sheet of a spindle root is read from its whole window. Near the axis,
// where the sheets meet, only the face's own clearance may reject it.
#[cfg(test)]
#[test]
fn spindle_sheet_is_read_from_the_whole_root_window() -> Result<(), CheckError> {
    let t = ToroidalSurface::new(Point3::new(0., 0., 0.), 0.3, 2.)?;
    let ray = Ray::new(Point3::new(1., 0., -5.), Vec3::new(0., 0., 1.))?;
    let contact = |t_lo: f64, t_hi: f64| LineTorusContact {
        t: t_lo.midpoint(t_hi),
        t_lo,
        t_hi,
        kind: ContactKind::Transversal,
        resolved: true,
        roots: 1,
    };
    // At x = 1 the positive sheet is at z = ±sqrt(4 - 0.7²), the other at
    // ±sqrt(4 - 1.3²). The residual is 2 R s = ±0.6.
    let outer = 5. - (4_f64 - 0.49).sqrt();
    let inner = 5. - (4_f64 - 1.69).sqrt();
    let positive = SpindleSheet {
        sign: 1.,
        clearance: 0.1,
        singular: 0.,
        pole: 0.,
    };
    let negative = SpindleSheet {
        sign: -1.,
        clearance: 0.1,
        singular: 0.,
        pole: 0.,
    };
    assert!(positive.holds(&ray, &t, &contact(outer, outer))?);
    assert!(!negative.holds(&ray, &t, &contact(outer, outer))?);
    assert!(!positive.holds(&ray, &t, &contact(inner, inner))?);
    assert!(negative.holds(&ray, &t, &contact(inner, inner))?);
    // A window reaching across both sheets does not name one.
    assert!(positive.holds(&ray, &t, &contact(outer, inner)).is_err());
    // A root at the singular point, where 2 R s vanishes, is off a face
    // that keeps clear of the axis by more than its window, else refused.
    let axial = Ray::new(Point3::new(0., 0., -5.), Vec3::new(0., 0., 1.))?;
    let cusp = 5. - (4_f64 - 0.09).sqrt();
    let near = contact(cusp - 1e-12, cusp + 1e-12);
    assert!(!positive.holds(&axial, &t, &near)?);
    let tight = SpindleSheet {
        sign: 1.,
        clearance: 1e-12,
        singular: 0.,
        pole: 0.,
    };
    assert!(tight.holds(&axial, &t, &near).is_err());
    Ok(())
}

/// Whole degree-(1,1) loft quads and degree-(1,2) bands. Each quadratic
/// span is a Bézier patch (double interior knots). Straight variable
/// fillets use degree (2,3) with triple spine knots. Circular lofts use
/// degree (3,2) with double quarter-turn knots. Other higher-order charts
/// have a single clamped span in each direction. No surface projection
/// or sampled trim is used to decide membership.
mod patches {
    use super::super::spherical_trim_math::{
        I, V, cross, difference, dot, norm1, scale, sub, vector,
    };
    use super::{
        AdjacencyIndex, CheckError, EdgeCurve, EdgeId, FaceId, Ray, Tolerance, Topology, refused,
    };
    use remus_geometry::convert::circle_to_nurbs_with_segments;
    use remus_math::curves2d::Curve2D;
    use remus_math::nurbs::{NurbsCurve, NurbsSurface};
    use remus_math::vec::{Point2, Point3, Vec3};
    use remus_topology::vertex::VertexId;

    // A row represented by the actual edge, in increasing surface v.
    // A shorter stored trim is not a whole row even on the same carrier.
    fn row_matches(
        s: &NurbsSurface,
        row: usize,
        edge: &remus_topology::edge::Edge,
        forward: bool,
    ) -> bool {
        let Ok((a, b)) = edge.strict_domain() else {
            return false;
        };
        let matches = |c: &NurbsCurve| {
            c.degree() == 2
                && c.knots() == s.knots_v()
                && c.control_points() == s.control_points()[row]
                && c.weights() == s.weights()[row]
        };
        match edge.curve() {
            EdgeCurve::Circle(circle) => {
                let (start, end) = if forward { (a, b) } else { (b, a) };
                let spans = (s.control_points()[row].len() - 1) / 2;
                circle_to_nurbs_with_segments(circle, start, end, spans).is_ok_and(|c| matches(&c))
            }
            EdgeCurve::NurbsCurve(c) if c.validate().is_ok() => {
                let (lo, hi) = c.domain();
                if !((a, b) == (lo, hi) || (a, b) == (hi, lo)) {
                    return false;
                }
                if forward == (a < b) {
                    matches(c)
                } else {
                    matches(&c.reversed())
                }
            }
            EdgeCurve::Line
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::NurbsCurve(_) => false,
        }
    }

    // A native stripe carries four complete isocurves in the increasing
    // parameter direction. The oriented pcurve range supplies the winding.
    // Check both representations, including every interior pole and weight.
    fn stripe_edge(
        s: &NurbsSurface,
        edge: &remus_topology::edge::Edge,
        pc: &remus_topology::pcurve::PCurve,
        forward: bool,
        from: (usize, usize),
        to: (usize, usize),
    ) -> bool {
        let EdgeCurve::NurbsCurve(curve) = edge.curve() else {
            return false;
        };
        let Curve2D::Line(line) = pc.curve() else {
            return false;
        };
        let along_u = from.0 != to.0;
        let (degree, knots, origin, direction) = if along_u {
            (
                2,
                s.knots_u(),
                Point2::new(0., f64::from(from.1 != 0)),
                remus_math::vec::Vec2::new(1., 0.),
            )
        } else {
            (
                3,
                s.knots_v(),
                Point2::new(f64::from(from.0 != 0), 0.),
                remus_math::vec::Vec2::new(0., 1.),
            )
        };
        let range = if from < to { (0., 1.) } else { (1., 0.) };
        let trim = if forward { range } else { (range.1, range.0) };
        curve.validate().is_ok()
            && edge.strict_domain().is_ok_and(|domain| domain == trim)
            && (pc.t_start(), pc.t_end()) == range
            && line.origin() == origin
            && line.direction() == direction
            && curve.degree() == degree
            && curve.knots() == knots
            && curve
                .control_points()
                .iter()
                .zip(curve.weights())
                .enumerate()
                .all(|(i, (p, w))| {
                    let (r, c) = if along_u { (i, from.1) } else { (from.0, i) };
                    *p == s.control_points()[r][c] && w.to_bits() == s.weights()[r][c].to_bits()
                })
    }

    #[derive(Clone, Copy)]
    pub(super) enum Domain {
        Band(Option<Section>),
        Complete,
    }

    #[derive(Clone, Copy)]
    pub(super) struct Section {
        row: usize,
        u: I,
        end_error: [f64; 2],
    }

    fn junction(vertex: Point3, pole: Point3) -> bool {
        let scale = vertex.0.into_iter().map(f64::abs).fold(1., f64::max);
        let error = (vertex - pole).length();
        error.is_finite() && error <= (64. * f64::EPSILON * scale).min(Tolerance::new().linear)
    }

    // A transverse plane split keeps the original surface but authors a
    // complete interior iso-curve by interpolating corresponding poles.
    // Invert that construction, including its rounding. Each coordinate
    // is monotone in u, so binary search on positive float encodings finds
    // the first fraction that reaches every target. Require exact replay.
    fn section(
        s: &NurbsSurface,
        edge: &remus_topology::edge::Edge,
        forward: bool,
        vertices: [Point3; 2],
    ) -> Option<(I, [f64; 2])> {
        let EdgeCurve::NurbsCurve(c) = edge.curve() else {
            return None;
        };
        let (a, b) = edge.strict_domain().ok()?;
        if c.validate().is_err()
            || c.degree() != 2
            || c.control_points().len() != 3
            || (a.min(b), a.max(b)) != c.domain()
            || s.weights()[0] != s.weights()[1]
        {
            return None;
        }
        let reversed;
        let c = if forward == (a < b) {
            c
        } else {
            reversed = c.reversed();
            &reversed
        };
        let poles = c.control_points();
        if c.knots() != s.knots_v()
            || c.weights() != s.weights()[0]
            || !junction(vertices[0], poles[0])
            || !junction(vertices[1], poles[2])
        {
            return None;
        }
        let pairs = s.control_points()[0]
            .iter()
            .zip(&s.control_points()[1])
            .zip(poles);
        let mut lo = 0;
        let mut hi = 1_f64.to_bits();
        while lo < hi {
            let mid = lo.midpoint(hi);
            if pairs.clone().any(|((&p, &q), &r)| {
                let at = p + (q - p) * f64::from_bits(mid);
                (0..3).any(|k| {
                    if q.0[k] >= p.0[k] {
                        at.0[k] < r.0[k]
                    } else {
                        at.0[k] > r.0[k]
                    }
                })
            }) {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        let fraction = f64::from_bits(lo);
        // Equal paired weights make u affine. Positive basis weights
        // bound the entire section's displacement by the largest pole
        // residual, and each ruling's advance in a common direction by
        // the smallest pole advance. Charge rounded junctions too.
        let delta = s.control_points()[1][0] - s.control_points()[0][0];
        let k = (0..3).max_by(|&i, &j| delta.0[i].abs().total_cmp(&delta.0[j].abs()))?;
        let mut advance = f64::INFINITY;
        let mut error = 0_f64;
        let junctions = [vertices[0], poles[1], vertices[1]];
        for (((&p, &q), &r), vertex) in pairs.zip(junctions) {
            let d = difference(q, p);
            if !away(d[k]) || (d[k].lo > 0.) != (delta.0[k] > 0.) || p + (q - p) * fraction != r {
                return None;
            }
            advance = advance.min(d[k].abs().lo);
            let offset = scale(d, I::point(fraction));
            for point in [r, vertex] {
                error = error.max(norm1(sub(difference(point, p), offset)).hi);
            }
        }
        if error > Tolerance::new().linear {
            return None;
        }
        let radius = I::point(error).div_positive(advance).hi;
        let u = I::point(fraction).add(I {
            lo: -radius,
            hi: radius,
        });
        // A rounded junction may displace the straight ruling in a
        // transverse direction too. Its far endpoint is fixed, so the
        // junction error bounds the displacement over the entire edge.
        let end_error = [0, 1].map(|i| {
            if vertices[i] == poles[i * 2] {
                0.
            } else {
                error
            }
        });
        (u.lo > 0. && u.hi < 1.).then_some((u, end_error))
    }

    const MAX_DEGREE: usize = 32;

    fn tensor_chart(s: &NurbsSurface) -> bool {
        !matches!((s.degree_u(), s.degree_v()), (1, 1 | 2) | (2, 3))
    }

    fn clamped(degree: usize, knots: &[f64]) -> bool {
        degree <= MAX_DEGREE
            && knots.len() == 2 * (degree + 1)
            && knots[..=degree].iter().all(|&x| x == 0.)
            && knots[degree + 1..]
                .iter()
                .all(|&x| x.to_bits() == 1_f64.to_bits())
    }

    // Homogeneous boundary controls relative to a nearby vertex, so the
    // certificate measures the local discrepancy even after placement.
    fn pole(p: Point3, w: f64, origin: Point3) -> H {
        let w = I::point(w);
        let [x, y, z] = scale(difference(p, origin), w);
        [x, y, z, w]
    }

    // Restrict a clamped rational curve to the directed trim. Control i
    // is its blossom at n-i copies of a and i copies of b.
    fn trimmed(c: &NurbsCurve, a: f64, b: f64, origin: Point3) -> Vec<H> {
        let mut net: Vec<_> = c
            .control_points()
            .iter()
            .zip(c.weights())
            .map(|(&p, &w)| pole(p, w, origin))
            .collect();
        if a.min(b) == 0. && a.max(b).to_bits() == 1_f64.to_bits() {
            if a > b {
                net.reverse();
            }
            return net;
        }
        let n = c.degree();
        (0..=n)
            .map(|i| {
                let mut work = net.clone();
                for level in 0..n {
                    let t = I::point(if level < i { b } else { a });
                    for j in 0..n - level {
                        work[j] = std::array::from_fn(|k| {
                            work[j][k]
                                .mul(I::point(1.).sub(t))
                                .add(work[j + 1][k].mul(t))
                        });
                    }
                }
                work[0]
            })
            .collect()
    }

    // Polar form of (cos t, sin t, 1) in half-angle coordinates.
    // The mixed pole has direction (a+b)/2 and weight cos((b-a)/2).
    fn arc(c: &remus_math::curves::Circle3D, a: f64, b: f64, origin: Point3) -> Option<Vec<H>> {
        use super::super::spherical_trim_math::{add, sin_cos};
        if (b - a).abs() >= std::f64::consts::PI {
            return None;
        }
        let half = |x: f64| {
            (((x * 0.5) * 2.).to_bits() == x.to_bits())
                .then(|| sin_cos(x * 0.5))
                .flatten()
        };
        let (sa, ca) = half(a)?;
        let (sb, cb) = half(b)?;
        let control = |(sin, cos, w): (I, I, I)| {
            let radial = add(
                scale(vector(c.u_axis()), cos),
                scale(vector(c.v_axis()), sin),
            );
            let [x, y, z] = add(
                scale(difference(c.center(), origin), w),
                scale(radial, I::point(c.radius())),
            );
            [x, y, z, w]
        };
        let end = |x| sin_cos(x).map(|(s, c)| control((s, c, I::point(1.))));
        let middle = control((
            sa.mul(cb).add(ca.mul(sb)),
            ca.mul(cb).sub(sa.mul(sb)),
            ca.mul(cb).add(sa.mul(sb)),
        ));
        Some(vec![end(a)?, middle, end(b)?])
    }

    fn position(h: H) -> [I; 3] {
        [0, 1, 2].map(|i| divide(h[i], h[3]))
    }

    // Matching endpoint speeds proposes a positive projective change of
    // parameter t -> rt/(1-t+rt). It multiplies control i by r^i, and is
    // bijective on the closed interval. Only the whole-curve bound below
    // can accept a proposal.
    fn speed(p: &[H]) -> f64 {
        let diff = sub(position(p[1]), position(p[0]));
        let mid = |x: I| x.lo.midpoint(x.hi);
        (p.len() - 1) as f64 * mid(p[1][3]) / mid(p[0][3]) * mid(dot(diff, diff)).sqrt()
    }

    // Compare the two homogeneous curves A and B by bounding every
    // coefficient of A.xyz B.w - B.xyz A.w against that of A.w B.w.
    // Positive Bernstein functions preserve the inequality everywhere.
    // The common binomial divisor cancels from both sides.
    fn deviation(side: &[H], edge: &[H], ratio: f64) -> f64 {
        use super::super::spherical_trim_math::add;
        if !ratio.is_finite() || ratio <= 0. {
            return f64::INFINITY;
        }
        let factors = |n: usize, r: f64| {
            let mut f = vec![I::point(1.)];
            for i in 1..=n {
                f.push(
                    f[i - 1]
                        .mul(I::point(r))
                        .mul(I::point((n + 1 - i) as f64))
                        .div_positive(i as f64),
                );
            }
            f
        };
        let left = factors(side.len() - 1, 1.);
        let right = factors(edge.len() - 1, ratio);
        let mut sums = vec![([I::point(0.); 3], I::point(0.)); side.len() + edge.len() - 1];
        for (i, a) in side.iter().enumerate() {
            for (j, b) in edge.iter().enumerate() {
                let f = left[i].mul(right[j]);
                let (delta, w) = &mut sums[i + j];
                let d = std::array::from_fn(|k| a[k].mul(b[3]).sub(b[k].mul(a[3])));
                *delta = add(*delta, scale(d, f));
                *w = w.add(f.mul(a[3]).mul(b[3]));
            }
        }
        sums.into_iter()
            .map(|(d, w)| norm1(d).div_positive(w.lo).hi)
            .fold(0., f64::max)
    }

    // The general spline certificate stops at degree 12. On a single
    // Bézier span use the same homogeneous comparison as for patch sides.
    pub(super) fn chord_error(
        c: &NurbsCurve,
        lo: f64,
        hi: f64,
        a: Point3,
        b: Point3,
    ) -> Option<f64> {
        if c.validate().is_err() || !clamped(c.degree(), c.knots()) || lo < 0. || hi > 1. {
            return None;
        }
        Some(deviation(
            &trimmed(c, lo, hi, a),
            &[pole(a, 1., a), pole(b, 1., a)],
            1.,
        ))
    }

    // A smooth circular loft has four quadratic arcs around the band and
    // a single cubic in height. The two uses of its seam must account for
    // both ends of the angular parameter, including the rounded last pole.
    fn circular_loft(topo: &Topology, id: FaceId, s: &NurbsSurface) -> Result<bool, CheckError> {
        use std::f64::consts::{FRAC_PI_2, TAU};
        let wire = topo.wire(topo.face(id)?.outer_wire())?;
        let [end, down, start, up] = wire.edges() else {
            return Ok(false);
        };
        if !clamped(3, s.knots_u())
            || s.control_points()[0].len() != 9
            || !end.is_forward()
            || down.is_forward()
            || start.is_forward()
            || !up.is_forward()
            || down.edge() != up.edge()
            || wire.edges().iter().any(|oe| {
                topo.pcurve_oriented(oe.edge(), id, oe.is_forward())
                    .is_some()
            })
        {
            return Ok(false);
        }
        let seam = topo.edge(up.edge())?;
        let EdgeCurve::NurbsCurve(rail) = seam.curve() else {
            return Ok(false);
        };
        let a = topo.edge(start.edge())?;
        let b = topo.edge(end.edge())?;
        let (EdgeCurve::Circle(first), EdgeCurve::Circle(last)) = (a.curve(), b.curve()) else {
            return Ok(false);
        };
        let net = s.control_points();
        if seam.start() != a.start()
            || seam.end() != b.start()
            || seam.is_closed()
            || seam.trim() != Some((0., 1.))
            || rail.validate().is_err()
            || rail.degree() != 3
            || rail.knots() != s.knots_u()
            || rail.weights() != [1.; 4]
            || first.normal() != last.normal()
            || first.u_axis() != last.u_axis()
            || first.v_axis() != last.v_axis()
            || s.weights().iter().any(|w| w != &s.weights()[0])
            || net.iter().enumerate().any(|(i, row)| {
                row[0] != rail.control_points()[i]
                    || norm1(difference(row[0], row[8])).hi > Tolerance::tight().linear
            })
        {
            return Ok(false);
        }
        for (r, edge, circle) in [(0, a, first), (3, b, last)] {
            if !edge.is_closed()
                || edge.trim() != Some((0., TAU))
                || circle.radius() <= Tolerance::new().linear
                || topo.vertex(edge.start())?.point() != net[r][0]
                || !row_matches(s, r, edge, true)
            {
                return Ok(false);
            }
            // Replaying the conversion checks every knot, pole and weight.
            // Also bound its discrepancy from the analytic trim over the
            // whole arc, for the ray clearance test used by complete charts.
            for i in 0..4 {
                let j = 2 * i;
                let origin = net[r][j];
                let t = i as f64 * FRAC_PI_2;
                let Some(edge) = arc(circle, t, t + FRAC_PI_2, origin) else {
                    return Ok(false);
                };
                let side = [j, j + 1, j + 2].map(|k| pole(net[r][k], s.weights()[r][k], origin));
                if deviation(&side, &edge, 1.) > Tolerance::tight().linear {
                    return Ok(false);
                }
            }
        }
        // loft_through moves each end row axially by a third of the
        // rise. The circle frame may have normalized the axis again.
        let axis = first.normal();
        let step = axis * ((net[3][0] - net[0][0]).dot(axis) / 3.);
        let length = step.length();
        let tol = Tolerance::new();
        let error = (tol.angular * length).min(tol.linear);
        Ok(length.is_finite()
            && length > tol.linear / 3.
            && (0..9).all(|j| {
                (net[1][j] - net[0][j] - step).length() <= error
                    && (net[3][j] - net[2][j] - step).length() <= error
                    && ((net[2][j] - net[1][j] - step).dot(axis)).abs() <= tol.linear
                    && (net[2][j] - net[1][j]).dot(step) > 0.
            }))
    }

    // Walk each isocurve once. A side may be represented by consecutive
    // trims of the same carrier, but they must tile its domain exactly.
    #[allow(clippy::float_cmp)] // Exact adjacency of stored trim parameters.
    fn complete_chart(topo: &Topology, id: FaceId, s: &NurbsSurface) -> Result<bool, CheckError> {
        let (u, v) = (s.degree_u(), s.degree_v());
        let wire = topo.wire(topo.face(id)?.outer_wire())?.edges();
        if !clamped(u, s.knots_u()) || !clamped(v, s.knots_v()) || wire.len() < 3 {
            return Ok(false);
        }
        let corners = [(0, 0), (u, 0), (u, v), (0, v)];
        let mut chain = Vec::new();
        for (i, oe) in wire.iter().enumerate() {
            let edge = topo.edge(oe.edge())?;
            let next = wire[(i + 1) % wire.len()];
            if oe.oriented_end(edge) != next.oriented_start(topo.edge(next.edge())?)
                || topo
                    .pcurve_oriented(oe.edge(), id, oe.is_forward())
                    .is_some()
            {
                return Ok(false);
            }
            if let EdgeCurve::NurbsCurve(c) = edge.curve()
                && (c.validate().is_err() || !clamped(c.degree(), c.knots()))
            {
                return Ok(false);
            }
            let Ok((a, b)) = edge.strict_domain() else {
                return Ok(false);
            };
            let (a, b) = if oe.is_forward() { (a, b) } else { (b, a) };
            let start = topo.vertex(oe.oriented_start(edge))?.point();
            let end = topo.vertex(oe.oriented_end(edge))?.point();
            chain.push((start, end, edge.curve(), a, b));
        }
        let net = s.control_points();
        let Some(first) = chain.iter().position(|x| junction(x.0, net[0][0])) else {
            return Ok(false);
        };
        chain.rotate_left(first);
        'winding: for step in [1, 3] {
            let mut cursor = 0;
            for i in 0..4 {
                let from = corners[i * step % 4];
                let to = corners[(i + 1) * step % 4];
                // No edge can traverse an entire side at one point.
                // Require every pole to coincide; the solver still
                // checks this side for ray clearance like the others.
                if wire.len() == 3
                    && from.1 == v
                    && to.1 == v
                    && net.iter().all(|row| row[v] == net[0][v])
                {
                    continue;
                }
                let Some(&(start, mut end, curve, a, mut b)) = chain.get(cursor) else {
                    continue 'winding;
                };
                cursor += 1;
                let mut split = false;
                while !junction(end, net[to.0][to.1]) {
                    let Some(&(_, q, next, lo, hi)) = chain.get(cursor) else {
                        continue 'winding;
                    };
                    let (EdgeCurve::NurbsCurve(c), EdgeCurve::NurbsCurve(d)) = (curve, next) else {
                        continue 'winding;
                    };
                    if c != d || lo != b || (a < b) != (lo < hi) {
                        continue 'winding;
                    }
                    // The joined carrier comparison below covers both
                    // arcs. Also enclose the weld to their shared vertex,
                    // which need not be a pole of either representation.
                    let weld: H = std::array::from_fn(|k| {
                        bezier(c.degree(), I::point(b), |j| {
                            pole(c.control_points()[j], c.weights()[j], end)[k]
                        })
                    });
                    if weld[3].lo <= 0. || norm1(position(weld)).hi > Tolerance::tight().linear {
                        continue 'winding;
                    }
                    split = true;
                    b = hi;
                    end = q;
                    cursor += 1;
                }
                let along_u = from.0 != to.0;
                let degree = if along_u { u } else { v };
                let side: Vec<_> = (0..=degree)
                    .map(|j| {
                        let k = if from < to { j } else { degree - j };
                        let (r, c) = if along_u { (k, from.1) } else { (from.0, k) };
                        pole(net[r][c], s.weights()[r][c], start)
                    })
                    .collect();
                let edge = match curve {
                    EdgeCurve::NurbsCurve(c) => {
                        if (split || c.degree() == degree) && (a.min(b), a.max(b)) != c.domain() {
                            continue 'winding;
                        }
                        trimmed(c, a, b, start)
                    }
                    // A triangular patch may elevate the line to the
                    // degree of its circular neighbour. The coefficient
                    // bound below compares different degrees directly.
                    EdgeCurve::Line if degree == 1 || (degree == 2 && wire.len() == 3) => {
                        vec![pole(start, 1., start), pole(end, 1., start)]
                    }
                    EdgeCurve::Circle(c) => {
                        let Some(p) = arc(c, a, b, start) else {
                            continue 'winding;
                        };
                        p
                    }
                    EdgeCurve::Line
                    | EdgeCurve::Ellipse(_)
                    | EdgeCurve::Parabola(_)
                    | EdgeCurve::Hyperbola(_) => continue 'winding,
                };
                if edge.iter().any(|h| h[3].lo <= 0.)
                    || norm1(position(edge[0])).hi > Tolerance::tight().linear
                    || norm1(sub(position(edge[edge.len() - 1]), difference(end, start))).hi
                        > Tolerance::tight().linear
                    || (deviation(&side, &edge, 1.) > Tolerance::tight().linear
                        && deviation(&side, &edge, speed(&side) / speed(&edge))
                            > Tolerance::tight().linear)
                {
                    continue 'winding;
                }
            }
            if cursor == chain.len() {
                return Ok(true);
            }
        }
        Ok(false)
    }

    #[allow(clippy::float_cmp)] // Knot multiplicities must be exact.
    pub(super) fn qualify(
        topo: &Topology,
        id: FaceId,
        s: &NurbsSurface,
    ) -> Result<Domain, CheckError> {
        let face = topo.face(id)?;
        let wire = topo.wire(face.outer_wire())?;
        let fail = || refused("unsupported ruled ray patch or trim");
        if !face.inner_wires().is_empty() || !wire.is_closed() || s.validate().is_err() {
            return Err(fail());
        }
        if (s.degree_u(), s.degree_v()) == (3, 2) && circular_loft(topo, id, s)? {
            return Ok(Domain::Complete);
        }
        // A single quadratic-by-cubic chart may also be a stripe.
        // The full 3D rim certificate requires absent pcurves, so it
        // cannot bypass the stripe's authored UV checks.
        if (tensor_chart(s) || (s.degree_u(), s.degree_v()) == (2, 3))
            && complete_chart(topo, id, s)?
        {
            return Ok(Domain::Complete);
        }
        if tensor_chart(s) {
            return Err(fail());
        }
        if wire.edges().len() != 4 {
            return Err(fail());
        }
        let last = s.control_points()[0].len() - 1;
        let knots = s.knots_v();
        let linear = s.degree_v() == 1;
        let stripe = s.degree_u() == 2;
        if stripe {
            if s.degree_v() != 3
                || s.knots_u() != [0., 0., 0., 1., 1., 1.]
                || !last.is_multiple_of(3)
                || knots[0] != 0.
                || knots[last + 4] != 1.
                || knots[1] != 0.
                || knots[last + 1] != 1.
                || (1..=last + 1).step_by(3).any(|i| {
                    knots[i] != knots[i + 1]
                        || knots[i] != knots[i + 2]
                        || (i > 1 && knots[i] <= knots[i - 3])
                })
            {
                return Err(fail());
            }
        } else if s.degree_u() != 1 || s.knots_u() != [0., 0., 1., 1.] {
            return Err(fail());
        } else if linear {
            if knots != [0., 0., 1., 1.] {
                return Err(fail());
            }
        } else if s.degree_v() != 2
            || !last.is_multiple_of(2)
            || knots[0] != knots[1]
            || knots[last + 2] != knots[last + 3]
            || (1..=last + 1)
                .step_by(2)
                .any(|i| knots[i] != knots[i + 1] || (i > 1 && knots[i] <= knots[i - 2]))
        {
            return Err(fail());
        }

        // Follow the wire around all four sides in either winding, starting
        // at any corner. Bilinear lofts author the unit-square pcurves.
        // Curved bands instead carry their exact 3D profile edges.
        let corners = [(0, 0), (s.degree_u(), 0), (s.degree_u(), last), (0, last)];
        let uv = |(u, v): (usize, usize)| Point2::new(u as f64, v as f64);
        for start in 0..4 {
            'winding: for step in [1, 3] {
                let mut cut = None;
                for (i, oe) in wire.edges().iter().enumerate() {
                    let edge = topo.edge(oe.edge())?;
                    let next = wire.edges()[(i + 1) % 4];
                    if oe.oriented_end(edge) != next.oriented_start(topo.edge(next.edge())?)
                        || edge.strict_domain().is_err()
                    {
                        return Err(fail());
                    }
                    let from = corners[(start + i * step) % 4];
                    let to = corners[(start + (i + 1) * step) % 4];
                    let vertex = topo.vertex(oe.oriented_start(edge))?.point();
                    let pole = s.control_points()[from.0][from.1];
                    if stripe {
                        if vertex != pole
                            || !topo
                                .pcurve_oriented(oe.edge(), id, oe.is_forward())
                                .is_some_and(|pc| {
                                    stripe_edge(s, edge, pc, oe.is_forward(), from, to)
                                })
                        {
                            continue 'winding;
                        }
                        continue;
                    }
                    if linear || from.0 != to.0 {
                        if !matches!(edge.curve(), EdgeCurve::Line)
                            || (linear && vertex != s.control_points()[from.0][from.1])
                        {
                            continue 'winding;
                        }
                    } else {
                        // Each quadratic rim checks both corners, including
                        // the one shared with the following straight ruling.
                        let end = topo.vertex(oe.oriented_end(edge))?.point();
                        let vertices = if from.1 < to.1 {
                            [vertex, end]
                        } else {
                            [end, vertex]
                        };
                        let forward = oe.is_forward() == (from.1 < to.1);
                        if row_matches(s, from.0, edge, forward) {
                            let poles = &s.control_points()[from.0];
                            let matches = |v, p| {
                                v == p
                                    || (matches!(edge.curve(), EdgeCurve::Circle(_))
                                        && junction(v, p))
                            };
                            if !matches(vertices[0], poles[0]) || !matches(vertices[1], poles[last])
                            {
                                continue 'winding;
                            }
                        } else {
                            if cut.is_some() || last != 2 {
                                continue 'winding;
                            }
                            let Some((u, end_error)) = section(s, edge, forward, vertices) else {
                                continue 'winding;
                            };
                            cut = Some(Section {
                                row: from.0,
                                u,
                                end_error,
                            });
                        }
                    }
                    if let Some(pc) = topo.pcurve_oriented(oe.edge(), id, oe.is_forward()) {
                        let Curve2D::Line(line) = pc.curve() else {
                            continue 'winding;
                        };
                        if !linear
                            || (pc.t_start(), pc.t_end()) != (0., 1.)
                            || line.origin() != uv(from)
                            || line.direction() != uv(to) - uv(from)
                        {
                            continue 'winding;
                        }
                    } else if linear {
                        continue 'winding;
                    }
                }
                return Ok(Domain::Band(cut));
            }
        }
        Err(fail())
    }

    // The first three coordinates are weighted. For intersection they
    // measure two planes through the ray and signed travel along it.
    type H = [I; 4];

    // Only the ruled solver uses rows at most quadratic in v.
    struct Row {
        constant: H,
        linear: H,
        quadratic: H,
    }
    impl Row {
        fn at(&self, v: I) -> H {
            std::array::from_fn(|i| {
                self.constant[i].add(v.mul(self.linear[i].add(v.mul(self.quadratic[i]))))
            })
        }
        fn derivative(&self, v: I) -> H {
            std::array::from_fn(|i| self.linear[i].add(v.mul(I::point(2.)).mul(self.quadratic[i])))
        }
    }

    fn away(x: I) -> bool {
        x.lo > 0. || x.hi < 0.
    }
    fn divide(x: I, y: I) -> I {
        debug_assert!(away(y));
        x.mul(I {
            lo: (1. / y.hi).next_down(),
            hi: (1. / y.lo).next_up(),
        })
    }
    fn det(a: H, b: H) -> I {
        a[0].mul(b[1]).sub(a[1].mul(b[0]))
    }

    // An endpoint root cannot satisfy strict interval Newton inclusion.
    // Test the triple product of the input ray and the two vectors to
    // the endpoint poles exactly. Positive weights do not affect its
    // sign. The interval test still has to prove transversality, actual
    // straddling on the ruling and a resolved forward distance.
    fn on_ruling(ray: &Ray, surface: &NurbsSurface, column: usize) -> Option<bool> {
        use super::Terms;
        let delta = |row: usize, i: usize| {
            let mut v = Terms::default();
            v.add(surface.control_points()[row][column].0[i])?;
            v.add(-ray.origin.0[i])?;
            Some(v)
        };
        let mut determinant = Terms::default();
        for k in 0..3 {
            let i = (k + 1) % 3;
            let j = (k + 2) % 3;
            let mut cross = Terms::default();
            cross.accumulate(&delta(0, i)?, &delta(1, j)?, 1.)?;
            cross.accumulate(&delta(0, j)?, &delta(1, i)?, -1.)?;
            for term in cross.0 {
                determinant.product(term, ray.scaled.0[k])?;
            }
        }
        Some(determinant.sign() == 0.)
    }

    // With positive weights a ruling meets the line precisely when its
    // projected endpoints are collinear with zero and straddle it. The
    // determinant is at most quartic. Interval Newton bounds *all* its
    // roots in each cell. Strict inclusion proves one simple root. A
    // split on an unresolved root can only cause refusal, never two hits.
    fn span(
        rows: &[Row; 2],
        travel: I,
        section: Option<Section>,
        endpoint: impl Fn(bool) -> bool,
        last_span: bool,
        accept: &mut impl FnMut(f64) -> Result<(), CheckError>,
    ) -> Result<(), CheckError> {
        let [a, b] = rows;
        let mut cells = vec![I { lo: 0., hi: 1. }];
        let fail = || refused("unresolved ruled ray contact");
        // Bound the work on singular and coincident configurations.
        let mut budget = 1024;
        'cell: while let Some(mut v) = cells.pop() {
            let mut unique = false;
            loop {
                if budget == 0 {
                    return Err(fail());
                }
                budget -= 1;
                let (p, q) = (a.at(v), b.at(v));
                if (0..2).any(|j| p[j].lo.min(q[j].lo) > 0. || p[j].hi.max(q[j].hi) < 0.)
                    || [p, q].iter().all(|h| h[2].add(travel.mul(h[3])).hi < 0.)
                    || away(det(p, q))
                {
                    continue 'cell;
                }
                let mut distance = None;
                if unique {
                    // At the root the coefficients q_j and -p_j cancel
                    // both transverse coordinates. Take their homogeneous
                    // combination for distance, without a UV tolerance.
                    for j in 0..2 {
                        if !(p[j].lo > 0. && q[j].hi < 0. || q[j].lo > 0. && p[j].hi < 0.) {
                            continue;
                        }
                        if let Some(cut) = section {
                            // At a crossing the projected ruling is zero.
                            // Both rows have exactly the same weight.
                            let span = p[j].sub(q[j]);
                            if !away(span) {
                                continue;
                            }
                            let u = divide(p[j], span);
                            let (hit, boundary) =
                                if cut.row == 0 { (u, cut.u) } else { (cut.u, u) };
                            if hit.hi < boundary.lo {
                                continue 'cell;
                            }
                            if hit.lo <= boundary.hi {
                                continue;
                            }
                        }
                        let combine = |i: usize| q[j].mul(p[i]).sub(p[j].mul(q[i]));
                        let w = combine(3);
                        if !away(w) {
                            continue;
                        }
                        let t = travel.add(divide(combine(2), w));
                        if t.hi < 0. {
                            continue 'cell;
                        }
                        if t.lo > 0. && t.hi - t.lo <= Tolerance::new().linear {
                            distance = Some(t.lo.midpoint(t.hi));
                            if t.hi - t.lo <= Tolerance::tight().linear {
                                accept(t.lo.midpoint(t.hi))?;
                                continue 'cell;
                            }
                        }
                    }
                }
                let mid = v.lo.midpoint(v.hi);
                let m = I::point(mid);
                let value = det(a.at(m), b.at(m));
                let slope = det(a.derivative(v), q).add(det(p, b.derivative(v)));
                if away(slope) {
                    // At most one root in this cell. Adjacent spans own
                    // their common ruling on the following span only.
                    if !unique
                        && v.lo == 0.
                        && !away(det(a.constant, b.constant))
                        && endpoint(false)
                    {
                        unique = true;
                        v = I::point(0.);
                        continue;
                    }
                    if !unique
                        && v.hi >= 1.
                        && !away(det(a.at(I::point(1.)), b.at(I::point(1.))))
                        && endpoint(true)
                    {
                        if !last_span {
                            continue 'cell;
                        }
                        unique = true;
                        v = I::point(1.);
                        continue;
                    }
                    let n = m.sub(divide(value, slope));
                    if n.hi < v.lo || n.lo > v.hi {
                        continue 'cell;
                    }
                    unique |= n.lo > v.lo && n.hi < v.hi;
                    let clipped = I {
                        lo: v.lo.max(n.lo),
                        hi: v.hi.min(n.hi),
                    };
                    if clipped.hi - clipped.lo < 0.9 * (v.hi - v.lo) {
                        v = clipped;
                        continue;
                    }
                }
                if unique {
                    // Contraction stalled. The root must be strictly
                    // forward, inside the patch and resolved at model
                    // precision even when tight precision is unreachable.
                    accept(distance.ok_or_else(fail)?)?;
                    continue 'cell;
                }
                // Never strand another simple root on the fallback
                // subdivision boundary. A quartic has at most four
                // distinct isolated roots. Refuse if no cut is certified.
                let cut = if away(value) {
                    mid
                } else {
                    [0.25, 0.75, 0.375, 0.625, 0.125, 0.875]
                        .into_iter()
                        .map(|f| (v.hi - v.lo).mul_add(f, v.lo))
                        .find(|&x| {
                            let at = I::point(x);
                            // A line parallel to every ruling has
                            // identically zero determinant. A strict
                            // separating coordinate also proves that
                            // no hit is lost at this subdivision.
                            let (p, q) = (a.at(at), b.at(at));
                            x > v.lo
                                && x < v.hi
                                && (away(det(p, q))
                                    || (0..2).any(|j| {
                                        p[j].lo.min(q[j].lo) > 0. || p[j].hi.max(q[j].hi) < 0.
                                    }))
                        })
                        .ok_or_else(fail)?
                };
                if cut <= v.lo || cut >= v.hi {
                    return Err(fail());
                }
                cells.push(I { lo: cut, hi: v.hi });
                v.hi = cut;
            }
        }
        Ok(())
    }

    type TensorSpan = Vec<Vec<H>>;

    // De Casteljau on an interval. The affine blend takes its extrema at
    // the interval ends, even when its arguments are themselves enclosures.
    fn bezier(n: usize, t: I, value: impl Fn(usize) -> I) -> I {
        if t.hi == 0. {
            return value(0);
        }
        if t.lo == 0. && t.hi.to_bits() == 1_f64.to_bits() {
            // On the entire span the positive Bernstein basis gives
            // the control hull immediately.
            return (1..=n).map(&value).fold(value(0), |x, y| I {
                lo: x.lo.min(y.lo),
                hi: x.hi.max(y.hi),
            });
        }
        if t.lo.to_bits() == 1_f64.to_bits() {
            return value(n);
        }
        let mut p = [I::point(0.); MAX_DEGREE + 1];
        for (i, item) in p[..=n].iter_mut().enumerate() {
            *item = value(i);
        }
        for n in (1..=n).rev() {
            for i in 0..n {
                let at = |x| {
                    let x = I::point(x);
                    p[i].mul(I::point(1.).sub(x)).add(p[i + 1].mul(x))
                };
                let a = at(t.lo);
                let b = at(t.hi);
                p[i] = I {
                    lo: a.lo.min(b.lo),
                    hi: a.hi.max(b.hi),
                };
            }
        }
        p[0]
    }

    fn component(p: &TensorSpan, k: usize, [u, v]: [I; 2]) -> I {
        bezier(p.len() - 1, u, |i| {
            bezier(p[0].len() - 1, v, |j| p[i][j][k])
        })
    }

    // Differentiate the homogeneous Bernstein polynomials, before division
    // by the positive weight. The first two components vanish on the ray.
    fn gradient(p: &TensorSpan, k: usize, [u, v]: [I; 2]) -> [I; 2] {
        let (m, n) = (p.len() - 1, p[0].len() - 1);
        let du = bezier(m - 1, u, |i| {
            bezier(n, v, |j| p[i + 1][j][k].sub(p[i][j][k]))
        });
        let dv = bezier(m, u, |i| {
            bezier(n - 1, v, |j| p[i][j + 1][k].sub(p[i][j][k]))
        });
        [du.mul(I::point(m as f64)), dv.mul(I::point(n as f64))]
    }

    // Give each span one unit of parameter. Adjacent spans share an
    // entire column, so the projected polynomials are continuous there.
    // Enclose values and one-sided derivatives over *all* pieces of a
    // cell: a crossing on a station can then be isolated in its interior.
    fn enclose<const N: usize>(
        spans: &[TensorSpan],
        [u, v]: [I; 2],
        evaluate: impl Fn(&TensorSpan, [I; 2]) -> [I; N],
    ) -> [I; N] {
        let first = (v.lo as usize).min(spans.len() - 1);
        let last = (v.hi as usize).min(spans.len() - 1);
        let local = |i: usize| {
            // Subtracting i on [i,i+1] is exact by Sterbenz (or i=0).
            let t = I {
                lo: (v.lo - i as f64).max(0.),
                hi: (v.hi - i as f64).min(1.),
            };
            evaluate(&spans[i], [u, t])
        };
        let mut hull = local(first);
        for i in first + 1..=last {
            let next = local(i);
            hull = std::array::from_fn(|k| I {
                lo: hull[k].lo.min(next[k].lo),
                hi: hull[k].hi.max(next[k].hi),
            });
        }
        hull
    }

    // A root on a subdivision line could never satisfy strict inclusion
    // in either child. Certify a separating cut by enclosing its image in
    // the two transverse coordinates, subdividing along the cut as needed.
    fn clear_cut(
        mut cell: [I; 2],
        along: usize,
        excludes: &impl Fn([I; 2]) -> bool,
        budget: &mut usize,
    ) -> bool {
        if *budget == 0 {
            return false;
        }
        *budget -= 1;
        if excludes(cell) {
            return true;
        }
        let x = cell[along];
        let mid = x.lo.midpoint(x.hi);
        if mid <= x.lo || mid >= x.hi {
            return false;
        }
        let mut other = cell;
        cell[along].hi = mid;
        other[along].lo = mid;
        clear_cut(cell, along, excludes, budget) && clear_cut(other, along, excludes, budget)
    }

    fn tensor_hits(
        spans: &[TensorSpan],
        corner_on_ray: impl Fn([I; 2]) -> bool,
        travel: I,
        accept: &mut impl FnMut(f64) -> Result<(), CheckError>,
    ) -> Result<(), CheckError> {
        let fail = || refused("unresolved fillet ray contact");
        let component = |k, cell| enclose(spans, cell, |p, uv| [component(p, k, uv)])[0];
        let gradient = |k, cell| enclose(spans, cell, |p, uv| gradient(p, k, uv));
        let mut cells = vec![[
            I { lo: 0., hi: 1. },
            I {
                lo: 0.,
                hi: spans.len() as f64,
            },
        ]];
        let mut budget = 1024 * spans.len();
        'cell: while let Some(mut cell) = cells.pop() {
            let mut unique = false;
            loop {
                if budget == 0 {
                    return Err(fail());
                }
                budget -= 1;
                if (0..2).any(|k| away(component(k, cell))) {
                    continue 'cell;
                }
                let weight = component(3, cell);
                let mut distance = None;
                if weight.lo > 0. {
                    let t = travel.add(divide(component(2, cell), weight));
                    if t.hi < 0. {
                        continue 'cell;
                    }
                    if unique && t.lo > 0. && t.hi - t.lo <= Tolerance::new().linear {
                        distance = Some(t.lo.midpoint(t.hi));
                        if t.hi - t.lo <= Tolerance::tight().linear {
                            accept(t.lo.midpoint(t.hi))?;
                            continue 'cell;
                        }
                    }
                }
                // Interval Newton in both parameters. A nonsingular interval
                // Jacobian also encloses every mean Jacobian from the centre.
                // Thus every root lies in N = m - J^-1 F(m), and strict
                // inclusion proves existence and uniqueness in this cell.
                let [a, b] = gradient(0, cell);
                let [c, d] = gradient(1, cell);
                let determinant = a.mul(d).sub(b.mul(c));
                let width = |x: I| x.hi - x.lo;
                if away(determinant) {
                    let mid = cell.map(|x| I::point(x.lo.midpoint(x.hi)));
                    let [f, g] = [0, 1].map(|k| component(k, mid));
                    let n = [
                        mid[0].sub(divide(d.mul(f).sub(b.mul(g)), determinant)),
                        mid[1].sub(divide(a.mul(g).sub(c.mul(f)), determinant)),
                    ];
                    if (0..2).any(|i| n[i].hi < cell[i].lo || n[i].lo > cell[i].hi) {
                        continue 'cell;
                    }
                    // A transverse root at a clamped corner cannot lie
                    // strictly inside any parameter box. Exact incidence
                    // of that control point supplies existence instead.
                    // The nonsingular interval Jacobian above proves at
                    // most one root, including on the closed boundary.
                    let was_unique = unique;
                    unique |= (0..2).all(|i| n[i].lo > cell[i].lo && n[i].hi < cell[i].hi)
                        || corner_on_ray(cell);
                    let clipped = [0, 1].map(|i| I {
                        lo: cell[i].lo.max(n[i].lo),
                        hi: cell[i].hi.min(n[i].hi),
                    });
                    if (!was_unique && unique)
                        || (0..2).any(|i| width(clipped[i]) < 0.9 * width(cell[i]))
                    {
                        cell = clipped;
                        continue;
                    }
                }
                if unique {
                    accept(distance.ok_or_else(fail)?)?;
                    continue 'cell;
                }
                let axis = usize::from(width(cell[1]) > width(cell[0]));
                let x = cell[axis];
                let cut = [0.4375, 0.625, 0.25, 0.75, 0.5]
                    .into_iter()
                    .map(|f| width(x).mul_add(f, x.lo))
                    .find(|&cut| {
                        let mut line = cell;
                        line[axis] = I::point(cut);
                        cut > x.lo
                            && cut < x.hi
                            && clear_cut(
                                line,
                                1 - axis,
                                &|cell| (0..2).any(|k| away(component(k, cell))),
                                &mut 64,
                            )
                    })
                    .ok_or_else(fail)?;
                let mut other = cell;
                other[axis].lo = cut;
                cells.push(other);
                cell[axis].hi = cut;
            }
        }
        Ok(())
    }

    fn unresolved() -> CheckError {
        refused("unresolved Bézier ray boundary")
    }

    // Only one side of a complete single-span patch could meet the ray.
    // Defer the whole patch so other roots on it are still counted once.
    pub(super) struct Rim {
        dominant: usize,
        axis: usize,
        high: bool,
        span: TensorSpan,
        travel: I,
    }

    pub(super) struct Seam {
        face: FaceId,
        edge: EdgeId,
        exact: bool,
        span: TensorSpan,
        travel: I,
    }

    impl Rim {
        pub(super) fn bind(
            self,
            topo: &Topology,
            face: FaceId,
            s: &NurbsSurface,
            ray: &Ray,
        ) -> Result<Seam, CheckError> {
            // Put the rim at v=0, running in increasing edge parameter.
            // A nearby interior root may be less than an ulp of 1
            // from the rim, so solve from zero on separate charts.
            let mut span = if self.axis == 0 {
                (0..self.span[0].len())
                    .map(|i| self.span.iter().map(|row| row[i]).collect())
                    .collect()
            } else {
                self.span
            };
            if self.high {
                for row in &mut span {
                    row.reverse();
                }
            }
            let last = span[0].len() - 1;
            let side = |i| {
                let j = if self.high { last } else { 0 };
                let (u, v) = if self.axis == 0 { (j, i) } else { (i, j) };
                (s.control_points()[u][v], s.weights()[u][v])
            };
            let mut found = None;
            for oe in topo.wire(topo.face(face)?.outer_wire())?.edges() {
                let edge = topo.edge(oe.edge())?;
                let EdgeCurve::NurbsCurve(c) = edge.curve() else {
                    continue;
                };
                if c.degree() + 1 != span.len()
                    || edge.strict_domain().ok() != Some((0., 1.))
                    || topo.vertex(edge.start())?.point() != side(0).0
                    || topo.vertex(edge.end())?.point() != side(span.len() - 1).0
                {
                    continue;
                }
                // Same basis and weights. Only adjacent rounding of a
                // coordinate is allowed, within the existing side proof.
                let mut exact = true;
                for (i, &q) in c.control_points().iter().enumerate() {
                    let (p, w) = side(i);
                    if c.weights()[i].to_bits() != w.to_bits()
                        || norm1(difference(p, q)).hi > Tolerance::tight().linear
                        || (0..3).any(|k| q.0[k] < p.0[k].next_down() || q.0[k] > p.0[k].next_up())
                    {
                        return Err(unresolved());
                    }
                    exact &= p == q;
                }
                if found.replace((oe.edge(), exact)).is_some() {
                    return Err(unresolved());
                }
            }
            let (edge, exact) = found.ok_or_else(unresolved)?;
            // A rim can miss a ray by less than the rounding error in
            // either projected product. Enclose their exact difference
            // before multiplying by the weight, on this column only.
            let k = self.dominant;
            let d = ray.scaled.0;
            let o = ray.origin.0;
            for (i, row) in span.iter_mut().enumerate() {
                let (p, w) = side(i);
                for (j, value) in row[0][..2].iter_mut().enumerate() {
                    if away(*value) {
                        continue;
                    }
                    let l = (k + j + 1) % 3;
                    let mut terms = super::Terms::default();
                    for (x, y) in [(p.0[l], d[k]), (-o[l], d[k]), (-p.0[k], d[l]), (o[k], d[l])] {
                        terms.product(x, y).ok_or_else(unresolved)?;
                    }
                    *value = terms
                        .0
                        .into_iter()
                        .fold(I::point(0.), |a, x| a.add(I::point(x)))
                        .mul(I::point(w));
                }
            }
            Ok(Seam {
                face,
                edge,
                exact,
                span,
                travel: self.travel,
            })
        }
    }

    pub(super) fn joined_hits(
        adjacency: &AdjacencyIndex,
        mut seams: Vec<Seam>,
        mut accept: impl FnMut(f64) -> Result<(), CheckError>,
    ) -> Result<(), CheckError> {
        while let Some(mut a) = seams.pop() {
            let at = seams
                .iter()
                .position(|b| b.edge == a.edge)
                .ok_or_else(unresolved)?;
            let mut b = seams.swap_remove(at);
            if adjacency.faces_for_edge(a.edge).len() != 2
                || a.face == b.face
                || !(a.exact || b.exact)
            {
                return Err(unresolved());
            }
            if !a.exact || !b.exact {
                // Different rims do not define a continuous map.
                // Require both rims, including the actual edge, to lie
                // strictly on the same side of a plane through the ray.
                // Positive Bernstein weights then separate the entire
                // intervening band. Solve each original span separately.
                let clear = (0..2).any(|k| {
                    let mut poles = a.span.iter().chain(&b.span).map(|row| row[0][k]);
                    poles.clone().all(|x| x.lo > 0.) || poles.all(|x| x.hi < 0.)
                });
                if !clear {
                    return Err(unresolved());
                }
                for seam in [a, b] {
                    tensor_hits(&[seam.span], |_| false, seam.travel, &mut accept)?;
                }
                continue;
            }
            // Both columns exactly equal the authored edge. Align only
            // the travel origins, preserving each span's own controls.
            for left in &mut a.span {
                left.reverse();
            }
            let shift = b.travel.sub(a.travel);
            for right in &mut b.span {
                for h in right {
                    h[2] = h[2].add(shift.mul(h[3]));
                }
            }
            tensor_hits(&[a.span, b.span], |_| false, a.travel, &mut accept)?;
        }
        Ok(())
    }

    fn hull(a: I, b: I) -> I {
        I {
            lo: a.lo.min(b.lo),
            hi: a.hi.max(b.hi),
        }
    }

    fn hull2(a: [I; 2], b: [I; 2]) -> [I; 2] {
        [hull(a[0], b[0]), hull(a[1], b[1])]
    }

    // Widen by a Euclidean distance seen through a unit functional. The
    // stored frame vectors are unit to rounding, so allow a little more.
    fn pad(x: I, r: f64) -> I {
        let r = (r * (1. + 1e-12)).next_up();
        I {
            lo: (x.lo - r).next_down(),
            hi: (x.hi + r).next_up(),
        }
    }

    /// The chart of a polynomial ruled patch `S(u, v) = C(v) + u D(v)`:
    /// degree one across with knots `[0, 0, 1, 1]`, equal weights, and
    /// Bézier-form spans along, one chart unit per span as for the
    /// tensor solver. Two linear functionals read it: `g = e·(P - A₀)`
    /// along the profile and `H = n·(P - A₀)` along the rulings, where
    /// `n` is the first ruling's direction and `e` the profile chord
    /// square to it. On the patch `g = G(v) + u e·D(v)` and `H = h(v) +
    /// u n·D(v)`. With a positive hodograph of `G` and positive `n·D`
    /// this is a perturbed triangular map. A Lipschitz bound proves it
    /// one to one for |u| ≤ 2, `G` continued linearly past both ends.
    struct Chart {
        anchor: Point3,
        // e, n and m = e × n.
        frame: [Vec3; 3],
        degree: usize,
        spans: usize,
        breaks: Vec<f64>,
        // The three functionals of the first row's poles and of the
        // sweeps D_i = B_i - A_i, by functional.
        position: [Vec<I>; 3],
        sweep: [Vec<I>; 3],
        // Least slopes of G at its two ends, in chart units.
        slopes: [f64; 2],
        // Hull of e·D, the profile drift along a ruling.
        drift: I,
        // A point P with e·(P - Q) = n·(P - Q) = 0 is |P - Q| at most
        // this many times |m·(P - Q)|.
        normal: f64,
        // Chart widths of the model tolerance, across and along.
        reach: [f64; 2],
    }

    impl Chart {
        #[allow(clippy::float_cmp)] // Knot multiplicities must be exact.
        fn read(s: &NurbsSurface) -> Option<Self> {
            // A deserialized net may be invalid: validate before reading it.
            if s.validate().is_err() {
                return None;
            }
            let p = s.degree_v();
            let rows = s.control_points();
            let weight = s.weights().first()?.first().copied()?;
            if s.degree_u() != 1
                || s.knots_u() != [0., 0., 1., 1.]
                || p == 0
                || p > MAX_DEGREE
                || rows.len() != 2
                || !weight.is_normal()
                || weight <= 0.
                || s.weights()
                    .iter()
                    .flatten()
                    .any(|w| w.to_bits() != weight.to_bits())
            {
                return None;
            }
            let last = rows[0].len() - 1;
            let knots = s.knots_v();
            if last == 0 || !last.is_multiple_of(p) || knots.len() != last + p + 2 {
                return None;
            }
            let spans = last / p;
            // Clamped with every interior knot of full multiplicity.
            let breaks: Vec<f64> = (0..=spans).map(|j| knots[p * j + p]).collect();
            let group = |i: usize| (i.max(p) - p).div_ceil(p).min(spans);
            if knots
                .iter()
                .enumerate()
                .any(|(i, &k)| k != breaks[group(i)])
                || breaks
                    .windows(2)
                    .any(|b| b[0] >= b[1] || !(b[1] - b[0]).is_finite())
            {
                return None;
            }
            let anchor = rows[0][0];
            let n = (rows[1][0] - anchor).normalize().ok()?;
            let chord = rows[0][last] - anchor;
            let e = (chord - n * chord.dot(n)).normalize().ok()?;
            let m = e.cross(n).normalize().ok()?;
            let frame = [e, n, m];
            let functional = |f: Vec3, x: V| dot(vector(f), x);
            let position = frame.map(|f| {
                rows[0]
                    .iter()
                    .map(|&a| functional(f, difference(a, anchor)))
                    .collect::<Vec<_>>()
            });
            let sweep = frame.map(|f| {
                rows[0]
                    .iter()
                    .zip(&rows[1])
                    .map(|(&a, &b)| functional(f, difference(b, a)))
                    .collect::<Vec<_>>()
            });
            let steps = |c: &[I]| c.windows(2).map(|w| w[1].sub(w[0])).collect::<Vec<_>>();
            let degree = I::point(p as f64);
            let lipschitz = |c: &[I]| {
                steps(c)
                    .into_iter()
                    .fold(I::point(0.), |a, d| hull(a, d.abs()))
                    .mul(degree)
                    .hi
            };
            let rise = steps(&position[0]);
            let least = rise.iter().map(|d| d.lo).fold(f64::INFINITY, f64::min);
            let across = sweep[1].iter().map(|d| d.lo).fold(f64::INFINITY, f64::min);
            if least <= 0. || across <= 0. || !least.is_finite() || !across.is_finite() {
                return None;
            }
            let slope = |d: I| d.mul(degree).lo;
            let slopes = [slope(rise[0]), slope(rise[last - 1])];
            let k = I::point(least).mul(degree).lo;
            let drift = sweep[0].iter().fold(sweep[0][0], |a, &d| hull(a, d));
            // |Δu| n·D ≤ (L_h + 2 L_nD)|Δv| and k|Δv| ≤ E|Δu| + 2 L_eD|Δv|.
            let lean = I::point(lipschitz(&position[1]))
                .add(I::point(2. * lipschitz(&sweep[1])))
                .mul(drift.abs())
                .div_positive(across)
                .add(I::point(2. * lipschitz(&sweep[0])));
            if !lean.finite() || slopes.iter().any(|&x| x <= 0.) || k <= 2. * lean.hi {
                return None;
            }
            let en = cross(vector(e), vector(n));
            let normal = (norm1(en).hi / dot(vector(m), en).lo).next_up();
            if !normal.is_finite() || normal <= 0. {
                return None;
            }
            let reach = [
                (Tolerance::new().linear / across).next_up(),
                (Tolerance::new().linear / k).next_up(),
            ];
            Some(Self {
                anchor,
                frame,
                degree: p,
                spans,
                breaks,
                position,
                sweep,
                slopes,
                drift,
                normal,
                reach,
            })
        }

        // Enclose one coefficient polynomial over chart values clamped to
        // the patch, span by span as the tensor solver does.
        fn poly(&self, c: &[I], v: I) -> I {
            let n = self.spans as f64;
            let v = I {
                lo: v.lo.clamp(0., n),
                hi: v.hi.clamp(0., n),
            };
            let first = (v.lo as usize).min(self.spans - 1);
            let last = (v.hi as usize).min(self.spans - 1);
            let local = |j: usize| {
                let t = I {
                    lo: (v.lo - j as f64).max(0.),
                    hi: (v.hi - j as f64).min(1.),
                };
                bezier(self.degree, t, |i| c[j * self.degree + i])
            };
            (first + 1..=last).fold(local(first), |a, j| hull(a, local(j)))
        }

        // G, continued linearly past both ends with its least end slopes.
        fn along(&self, v: I) -> I {
            let g = &self.position[0];
            let n = self.spans as f64;
            let line = |base: I, from: f64, at: f64, slope: f64| {
                base.add(I::point(at).sub(I::point(from)).mul(I::point(slope)))
            };
            let mut parts = Vec::with_capacity(3);
            if v.lo < 0. {
                let [a, b] = [v.lo, v.hi.min(0.)].map(|x| line(g[0], 0., x, self.slopes[0]));
                parts.push(hull(a, b));
            }
            if v.hi > n {
                let end = g[g.len() - 1];
                let [a, b] = [v.lo.max(n), v.hi].map(|x| line(end, n, x, self.slopes[1]));
                parts.push(hull(a, b));
            }
            if v.hi >= 0. && v.lo <= n {
                parts.push(self.poly(g, v));
            }
            parts.into_iter().reduce(hull).unwrap_or(I::point(f64::NAN))
        }

        // The functionals of the patch over a chart box. Away from the
        // patch the sweep terms hold their end values.
        fn image(&self, [u, v]: [I; 2]) -> [I; 3] {
            let [_, h, k] = &self.position;
            let [ge, he, ke] = &self.sweep;
            [
                self.along(v).add(u.mul(self.poly(ge, v))),
                self.poly(h, v).add(u.mul(self.poly(he, v))),
                self.poly(k, v).add(u.mul(self.poly(ke, v))),
            ]
        }

        fn coordinates(&self, p: Point3) -> [I; 3] {
            let d = difference(p, self.anchor);
            self.frame.map(|f| dot(vector(f), d))
        }

        // Every chart point with |u| ≤ 2 whose image lies in the box.
        fn invert(&self, [g, h]: [I; 2]) -> Option<[I; 2]> {
            let target = g.sub(I { lo: -2., hi: 2. }.mul(self.drift));
            if !target.finite() || !h.finite() {
                return None;
            }
            let below = |v: f64| self.along(I::point(v)).hi < target.lo;
            let above = |v: f64| self.along(I::point(v)).lo > target.hi;
            let (start, end) = (-1., self.spans as f64 + 1.);
            if !below(start) || !above(end) {
                return None;
            }
            // Monotone bisection keeps one certified end of each bracket.
            let bisect = |test: &dyn Fn(f64) -> bool| {
                let (mut a, mut b) = (start, end);
                for _ in 0..128 {
                    let mid = a.midpoint(b);
                    if mid <= a || mid >= b {
                        break;
                    }
                    if test(mid) {
                        a = mid;
                    } else {
                        b = mid;
                    }
                }
                (a, b)
            };
            let v = I {
                lo: bisect(&below).0,
                hi: bisect(&|v| !above(v)).1,
            };
            let across = self.poly(&self.sweep[1], v);
            if across.lo <= 0. {
                return None;
            }
            let u = divide(h.sub(self.poly(&self.position[1], v)), across);
            (u.finite() && u.lo >= -2. && u.hi <= 2.).then_some([u, v])
        }

        // Chart a point near the patch, with its certified distance.
        fn place(&self, [g, h, k]: [I; 3]) -> Option<([I; 2], f64)> {
            let chart = self.invert([g, h])?;
            let off = k.sub(self.image(chart)[2]).abs().hi * self.normal;
            off.is_finite().then(|| (chart, off.next_up()))
        }

        // The box of every projection of a set within `off` of its image.
        fn widen(&self, [g, h, _]: [I; 3], off: f64) -> Option<[I; 2]> {
            self.invert([pad(g, off), pad(h, off)])
        }

        // Chart coordinate of a parameter of a curve on the v basis.
        fn knot(&self, t: f64) -> Option<I> {
            let b = &self.breaks;
            if !(b[0] <= t && t <= b[self.spans]) {
                return None;
            }
            let j = (0..self.spans).rev().find(|&j| b[j] <= t)?;
            let width = I::point(b[j + 1]).sub(I::point(b[j]));
            if !away(width) {
                return None;
            }
            let x = divide(I::point(t).sub(I::point(b[j])), width).add(I::point(j as f64));
            let j = j as f64;
            Some(I {
                lo: x.lo.max(j),
                hi: x.hi.min(j + 1.),
            })
        }
    }

    struct Piece {
        bound: [I; 2],
        ends: [usize; 2],
    }

    /// A trim of a polynomial ruled patch read in its own chart. Every
    /// boundary point is charted by projecting along `e × n`, widened by
    /// its certified distance from the patch so that any nearby
    /// projection shares the box. Rows are read as iso-u curves on the
    /// patch's own basis; straight edges, and other equal-weight splines
    /// by the hulls of their span pieces, must lie on the patch within
    /// the model tolerance, and every spline must end within it of its
    /// vertices. A hit is decided by parity along one of the four chart
    /// axes, using only boxes that the cast clears or spans.
    pub(super) struct Prism {
        chart: Chart,
        vertices: Vec<(VertexId, [I; 2])>,
        pieces: Vec<Piece>,
    }

    impl Prism {
        pub(super) fn read(
            topo: &Topology,
            id: FaceId,
            s: &NurbsSurface,
        ) -> Result<Option<Self>, CheckError> {
            // Linear and quadratic walls keep the band solver's own
            // verdict, which demands exact junctions at its corners.
            if !tensor_chart(s) {
                return Ok(None);
            }
            let Some(chart) = Chart::read(s) else {
                return Ok(None);
            };
            let mut prism = Self {
                chart,
                vertices: Vec::new(),
                pieces: Vec::new(),
            };
            let face = topo.face(id)?;
            let mut ends = Vec::new();
            for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                let wire = topo.wire(wire)?;
                let Some(last) = wire.edges().last() else {
                    return Ok(None);
                };
                let mut previous = last.oriented_end(topo.edge(last.edge())?);
                for oe in wire.edges() {
                    let edge = topo.edge(oe.edge())?;
                    if !wire.is_closed() || oe.oriented_start(edge) != previous {
                        return Ok(None);
                    }
                    previous = oe.oriented_end(edge);
                    let Some(piece) = prism.piece(topo, s, oe.edge(), &mut ends)? else {
                        return Ok(None);
                    };
                    prism.pieces.push(piece);
                }
            }
            // A row's ends and its vertices join inside the vertex box.
            for (index, end) in ends {
                let vertex = &mut prism.vertices[index].1;
                *vertex = hull2(*vertex, end);
            }
            let chart = &prism.chart;
            let n = chart.spans as f64;
            let inside = |b: &[I; 2]| {
                b[0].lo >= -chart.reach[0]
                    && b[0].hi <= 1. + chart.reach[0]
                    && b[1].lo >= -chart.reach[1]
                    && b[1].hi <= n + chart.reach[1]
            };
            for piece in &mut prism.pieces {
                let [a, b] = piece.ends.map(|i| prism.vertices[i].1);
                piece.bound = hull2(piece.bound, hull2(a, b));
                // The face must not leave the patch the solver covers.
                if !inside(&piece.bound) {
                    return Ok(None);
                }
            }
            Ok((!prism.pieces.is_empty()).then_some(prism))
        }

        fn vertex(&mut self, topo: &Topology, id: VertexId) -> Result<Option<usize>, CheckError> {
            if let Some(i) = self.vertices.iter().position(|(v, _)| *v == id) {
                return Ok(Some(i));
            }
            let at = self.chart.coordinates(topo.vertex(id)?.point());
            let Some(chart) = self
                .chart
                .place(at)
                .filter(|&(_, off)| off <= Tolerance::new().linear)
                .and_then(|(_, off)| self.chart.widen(at, off))
            else {
                return Ok(None);
            };
            self.vertices.push((id, chart));
            Ok(Some(self.vertices.len() - 1))
        }

        fn piece(
            &mut self,
            topo: &Topology,
            s: &NurbsSurface,
            id: EdgeId,
            ends: &mut Vec<(usize, [I; 2])>,
        ) -> Result<Option<Piece>, CheckError> {
            let edge = topo.edge(id)?;
            let (Some(start), Some(end)) = (
                self.vertex(topo, edge.start())?,
                self.vertex(topo, edge.end())?,
            ) else {
                return Ok(None);
            };
            let chart = &self.chart;
            let tolerance = Tolerance::new().linear;
            let bound = match edge.curve() {
                EdgeCurve::Line => {
                    // The image of a segment is the segment of the images.
                    let [a, b] = [edge.start(), edge.end()]
                        .map(|v| topo.vertex(v).map(|v| chart.coordinates(v.point())));
                    let (a, b) = (a?, b?);
                    let span: [I; 3] = std::array::from_fn(|i| hull(a[i], b[i]));
                    let Some(bound) = chart
                        .place(span)
                        .filter(|&(_, off)| off <= tolerance)
                        .and_then(|(_, off)| chart.widen(span, off))
                    else {
                        return Ok(None);
                    };
                    bound
                }
                EdgeCurve::NurbsCurve(c) => {
                    let Ok((a, b)) = edge.strict_domain() else {
                        return Ok(None);
                    };
                    let Some((bound, [first, second])) =
                        chart.row(s, c, (a, b)).or_else(|| chart.spline(c, (a, b)))
                    else {
                        return Ok(None);
                    };
                    // The stored trim runs from the start vertex, and each
                    // end of the curve must meet its vertex.
                    for (t, v) in [(a, edge.start()), (b, edge.end())] {
                        let at = difference(topo.vertex(v)?.point(), chart.anchor);
                        if !curve_point(c, chart.anchor, t)
                            .is_some_and(|x| norm1(sub(x, at)).hi <= tolerance)
                        {
                            return Ok(None);
                        }
                    }
                    ends.push((start, first));
                    ends.push((end, second));
                    bound
                }
                EdgeCurve::Circle(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => return Ok(None),
            };
            Ok(Some(Piece {
                bound,
                ends: [start, end],
            }))
        }

        pub(super) fn contains(
            &self,
            point: Point3,
            distance: f64,
            ray: &Ray,
        ) -> Result<bool, CheckError> {
            let scale = point
                .0
                .into_iter()
                .chain(ray.origin.0)
                .map(f64::abs)
                .fold(distance.abs(), f64::max);
            // The ray solvers accept a travel enclosed within the model
            // tolerance; the hit point adds its own rounding.
            let reach = 0.5 * Tolerance::new().linear + 32. * f64::EPSILON * scale;
            let hit = self
                .chart
                .widen(self.chart.coordinates(point), reach)
                .ok_or_else(|| refused("unresolved extrusion ray trim"))?;
            for (axis, ahead) in [(0, true), (0, false), (1, true), (1, false)] {
                if let Some(inside) = self.cast(hit, axis, ahead) {
                    return Ok(inside);
                }
            }
            // No edge decides a hit its box reaches: the computed point
            // carries the travel's enclosure and its own rounding, and a
            // straight edge may stand off the patch by the tolerance, so
            // even an exact incidence on the edge proves no side.
            Err(refused("unresolved extrusion ray trim contact"))
        }

        // Parity along a chart axis from every point of the hit box. Each
        // piece is a connected curve inside its box, between its two
        // vertex boxes. A piece wholly beyond the hit with both ends off
        // the slab crosses the cast an odd number of times exactly when
        // its ends lie on opposite sides. Any other contact abstains.
        fn cast(&self, hit: [I; 2], axis: usize, ahead: bool) -> Option<bool> {
            let other = 1 - axis;
            let mut inside = false;
            for piece in &self.pieces {
                let b = piece.bound;
                if b[other].hi < hit[other].lo || b[other].lo > hit[other].hi {
                    continue;
                }
                let (behind, beyond) = if ahead {
                    (b[axis].hi < hit[axis].lo, b[axis].lo > hit[axis].hi)
                } else {
                    (b[axis].lo > hit[axis].hi, b[axis].hi < hit[axis].lo)
                };
                if behind {
                    continue;
                }
                if !beyond {
                    return None;
                }
                let side = |i: usize| {
                    let v = self.vertices[i].1[other];
                    if v.hi < hit[other].lo {
                        Some(false)
                    } else if v.lo > hit[other].hi {
                        Some(true)
                    } else {
                        None
                    }
                };
                inside ^= side(piece.ends[0])? != side(piece.ends[1])?;
            }
            Some(inside)
        }
    }

    impl Chart {
        // An iso-u row on the patch's own basis: the chart box of its
        // trimmed run and of its two ends, in stored trim order.
        #[allow(clippy::float_cmp)] // The basis must be the patch's own.
        fn row(
            &self,
            s: &NurbsSurface,
            c: &NurbsCurve,
            (a, b): (f64, f64),
        ) -> Option<([I; 2], [[I; 2]; 2])> {
            let rows = s.control_points();
            let weight = c.weights().first().copied()?;
            if c.validate().is_err()
                || c.degree() != self.degree
                || c.knots() != s.knots_v()
                || c.control_points().len() != rows[0].len()
                || !weight.is_normal()
                || weight <= 0.
                || c.weights().iter().any(|w| w.to_bits() != weight.to_bits())
            {
                return None;
            }
            let poles = c.control_points();
            let n = self.frame[1];
            let level = n.dot(poles[0] - rows[0][0]) / n.dot(rows[1][0] - rows[0][0]);
            if !level.is_finite() {
                return None;
            }
            let u = I::point(level);
            // Equal weights on both sides: the row is within the largest
            // pole residual of the patch's own iso-curve at this level.
            let residual = poles
                .iter()
                .zip(&rows[0])
                .zip(&rows[1])
                .map(|((&q, &a0), &b0)| {
                    let sweep = difference(b0, a0);
                    norm1(sub(difference(q, a0), scale(sweep, u))).hi
                })
                .fold(0., f64::max);
            if residual > Tolerance::new().linear {
                return None;
            }
            let [va, vb] = [self.knot(a)?, self.knot(b)?];
            // The closest patch point of a row point is within twice the
            // residual of the iso-curve point at its parameter.
            let off = 2. * residual;
            let run = self.widen(self.image([u, hull(va, vb)]), off)?;
            let first = self.widen(self.image([u, va]), off)?;
            let second = self.widen(self.image([u, vb]), off)?;
            Some((run, [first, second]))
        }
    }

    // De Boor's algorithm with one argument per level: the blossom of a
    // polynomial curve's span j at those arguments, relative to `origin`.
    fn blossom(c: &NurbsCurve, origin: Point3, j: usize, args: &[f64]) -> Option<V> {
        let (p, knots) = (c.degree(), c.knots());
        let mut d: Vec<V> = (0..=p)
            .map(|i| difference(c.control_points()[j - p + i], origin))
            .collect();
        for r in 1..=p {
            let x = I::point(args[r - 1]);
            for i in (r..=p).rev() {
                let k = j - p + i;
                let width = I::point(knots[k + p + 1 - r]).sub(I::point(knots[k]));
                if !away(width) {
                    return None;
                }
                let alpha = divide(x.sub(I::point(knots[k])), width);
                let keep = I::point(1.).sub(alpha);
                d[i] = std::array::from_fn(|q| d[i - 1][q].mul(keep).add(d[i][q].mul(alpha)));
            }
        }
        Some(d[p])
    }

    // The point of an equal-weight curve at a parameter of its domain.
    #[allow(clippy::float_cmp)] // Knot spans are read exactly.
    fn curve_point(c: &NurbsCurve, origin: Point3, t: f64) -> Option<V> {
        let (p, knots) = (c.degree(), c.knots());
        let last = c.control_points().len().checked_sub(1)?;
        let weight = c.weights().first().copied()?;
        if c.validate().is_err()
            || p == 0
            || knots.len() != last + p + 2
            || c.weights().iter().any(|w| w.to_bits() != weight.to_bits())
            || !(knots[p] <= t && t <= knots[last + 1])
        {
            return None;
        }
        let j = (p..=last)
            .rev()
            .find(|&j| knots[j] <= t && knots[j] < knots[j + 1])?;
        blossom(c, origin, j, &vec![t; p])
    }

    impl Chart {
        // Any other polynomial curve lying on the patch: each piece of a
        // knot span is inside the hull of its Bézier poles, taken as
        // blossoms of the span. A piece is charted once that hull lies
        // within the model tolerance of the patch, halving it until it
        // does. Returns the chart box of the trimmed run and of its two
        // ends, in stored trim order.
        #[allow(clippy::float_cmp)] // Knot spans are read exactly.
        fn spline(&self, c: &NurbsCurve, (a, b): (f64, f64)) -> Option<([I; 2], [[I; 2]; 2])> {
            const DEPTH: u32 = 10;
            const BUDGET: usize = 1 << 12;
            let p = c.degree();
            let poles = c.control_points();
            let knots = c.knots();
            let weight = c.weights().first().copied()?;
            let last = poles.len().checked_sub(1)?;
            if c.validate().is_err()
                || p == 0
                || p > MAX_DEGREE
                || knots.len() != poles.len() + p + 1
                || !weight.is_normal()
                || weight <= 0.
                || c.weights().iter().any(|w| w.to_bits() != weight.to_bits())
            {
                return None;
            }
            let (lo, hi) = (a.min(b), a.max(b));
            if !(knots[p] <= lo && lo < hi && hi <= knots[last + 1]) {
                return None;
            }
            let blossom = |j: usize, args: &[f64]| blossom(c, self.anchor, j, args);
            let functionals = |x: V| self.frame.map(|f| dot(vector(f), x));
            let tolerance = Tolerance::new().linear;
            let point = |t: f64| -> Option<[I; 2]> {
                let at = functionals(curve_point(c, self.anchor, t)?);
                let (_, off) = self.place(at).filter(|&(_, off)| off <= tolerance)?;
                self.widen(at, off)
            };
            let mut run: Option<[I; 2]> = None;
            let mut work = 0;
            let mut stack = Vec::new();
            for j in p..=last {
                let (s0, s1) = (knots[j].max(lo), knots[j + 1].min(hi));
                if knots[j] < knots[j + 1] && s0 < s1 {
                    stack.push((j, s0, s1, 0));
                }
            }
            stack.reverse();
            while let Some((j, s0, s1, depth)) = stack.pop() {
                work += 1;
                if work > BUDGET {
                    return None;
                }
                let mut boxed: Option<[I; 3]> = None;
                for i in 0..=p {
                    let args: Vec<f64> = (0..p).map(|r| if r < i { s1 } else { s0 }).collect();
                    let f = functionals(blossom(j, &args)?);
                    boxed = Some(match boxed {
                        None => f,
                        Some(old) => std::array::from_fn(|q| hull(old[q], f[q])),
                    });
                }
                let boxed = boxed?;
                match self.place(boxed) {
                    Some((_, off)) if off <= tolerance => {
                        let chart = self.widen(boxed, off)?;
                        run = Some(run.map_or(chart, |r| hull2(r, chart)));
                    }
                    _ => {
                        let mid = s0.midpoint(s1);
                        if depth >= DEPTH || mid <= s0 || mid >= s1 {
                            return None;
                        }
                        stack.push((j, mid, s1, depth + 1));
                        stack.push((j, s0, mid, depth + 1));
                    }
                }
            }
            let [first, second] = [a, b].map(point);
            Some((run?, [first?, second?]))
        }
    }

    pub(super) fn intersect(
        ray: &Ray,
        s: &NurbsSurface,
        domain: Domain,
        mut accept: impl FnMut(f64) -> Result<(), CheckError>,
    ) -> Result<Option<Rim>, CheckError> {
        let section = match domain {
            Domain::Band(cut) => cut,
            Domain::Complete => None,
        };
        let d = vector(ray.scaled);
        if ray.scaled.0.iter().any(|x| x.is_subnormal()) {
            return Err(refused("unresolved ruled ray direction"));
        }
        let norm2 = dot(d, d);
        let norm = I {
            lo: norm2.lo.sqrt().next_down(),
            hi: norm2.hi.sqrt().next_up(),
        };
        let mut k = 0;
        for i in 1..3 {
            if ray.scaled.0[i].abs() > ray.scaled.0[k].abs() {
                k = i;
            }
        }
        // Measure travel locally so the width of the ruling parameter
        // does not multiply the entire distance from a remote origin.
        let anchor = s.control_points()[0][0];
        let travel = divide(dot(difference(anchor, ray.origin), d), norm);
        let project = |r: usize, c: usize| {
            let q = difference(s.control_points()[r][c], ray.origin);
            let w = I::point(s.weights()[r][c]);
            let transverse = |i: usize| q[i].mul(d[k]).sub(q[k].mul(d[i])).mul(w);
            [
                transverse((k + 1) % 3),
                transverse((k + 2) % 3),
                divide(dot(difference(s.control_points()[r][c], anchor), d), norm).mul(w),
                w,
            ]
        };
        if let Some(cut) = section {
            for (i, err) in cut.end_error.into_iter().enumerate() {
                if err == 0. {
                    continue;
                }
                // The dominant ray coordinate is strictly monotone. If the
                // expanded endpoints both precede the origin, their entire
                // convex hull is behind the ray.
                if [0, 1].into_iter().all(|row| {
                    let along = difference(s.control_points()[row][2 * i], ray.origin)[k];
                    along.add(I { lo: -err, hi: err }).mul(d[k]).hi < 0.
                }) {
                    continue;
                }
                // Enclose the projected ruling and the displaced trim
                // together. If their hull might meet the ray, the u clip
                // alone cannot decide which side owns the crossing.
                let [a, b] = [0, 1].map(|row| {
                    let mut h = project(row, 2 * i);
                    let band = I { lo: -err, hi: err };
                    for (j, component) in h[..2].iter_mut().enumerate() {
                        let l = (j + 1 + k) % 3;
                        let slack = band.mul(d[k]).sub(band.mul(d[l]));
                        *component = component.add(slack.mul(I::point(s.weights()[row][2 * i])));
                    }
                    h
                });
                if !away(det(a, b))
                    && !(0..2).any(|j| a[j].lo.min(b[j].lo) > 0. || a[j].hi.max(b[j].hi) < 0.)
                {
                    return Err(refused("unresolved displaced ray ruling"));
                }
            }
        }
        let degree = s.degree_v();
        let starts = (0..s.control_points()[0].len() - 1).step_by(degree);
        if s.degree_u() != 1 || degree > 2 {
            let spans: Vec<TensorSpan> = starts
                .map(|j| {
                    (0..=s.degree_u())
                        .map(|r| (j..=j + degree).map(|i| project(r, i)).collect())
                        .collect()
                })
                .collect();
            if matches!(domain, Domain::Complete) {
                // The side certificate allows a small displacement between
                // the two representations. Prove that the line misses the
                // whole intervening band, including welded vertices.
                // One bound for the side to the stored curve, one
                // more for that curve to its sewn endpoints.
                let e = I::point(2. * Tolerance::tight().linear);
                // Check both whole rims and both seam uses. Interior
                // span joins are not trims and may contain crossings.
                let component = |k, cell| enclose(&spans, cell, |p, uv| [component(p, k, uv)])[0];
                let domain = [
                    I { lo: 0., hi: 1. },
                    I {
                        lo: 0.,
                        hi: spans.len() as f64,
                    },
                ];
                let mut rim = None;
                for axis in 0..2 {
                    for side in [0., domain[axis].hi] {
                        let mut line = domain;
                        line[axis] = I::point(side);
                        let padded = |j: usize, cell| {
                            let l = (j + 1 + k) % 3;
                            let error = e.mul(d[k].abs().add(d[l].abs())).mul(component(3, cell));
                            component(j, cell).add(I {
                                lo: -error.hi,
                                hi: error.hi,
                            })
                        };
                        let excludes = |cell| {
                            if (0..2).any(|j| away(padded(j, cell))) {
                                return true;
                            }
                            // A rim behind the origin cannot clip a forward
                            // root. Bound the signed travel of this subarc
                            // and allow √3 times its per-axis uncertainty.
                            let w = component(3, cell);
                            w.lo > 0. && travel.add(divide(component(2, cell), w)).hi < -2. * e.hi
                        };
                        if !clear_cut(line, 1 - axis, &excludes, &mut 128) {
                            if spans.len() != 1 || rim.is_some() {
                                return Err(unresolved());
                            }
                            rim = Some((axis, side > 0.));
                        }
                    }
                }
                if let Some((axis, high)) = rim {
                    return Ok(Some(Rim {
                        dominant: k,
                        axis,
                        high,
                        span: spans.into_iter().next().ok_or_else(unresolved)?,
                        travel,
                    }));
                }
            }
            let corner_on_ray = |[u, v]: [I; 2]| {
                let last = s.control_points()[0].len() - 1;
                [
                    (u.lo == 0., 0),
                    (u.hi.to_bits() == 1.0_f64.to_bits(), s.degree_u()),
                ]
                .into_iter()
                .any(|(at_u, r)| {
                    at_u && [
                        (v.lo == 0., 0),
                        (v.hi.to_bits() == (spans.len() as f64).to_bits(), last),
                    ]
                    .into_iter()
                    .any(|(at_v, c)| {
                        at_v && remus_math::analytic_intersection::certified_on_axis(
                            s.control_points()[r][c],
                            ray.origin,
                            ray.scaled,
                        )
                    })
                })
            };
            tensor_hits(&spans, corner_on_ray, travel, &mut accept)?;
            return Ok(None);
        }
        for j in starts {
            let rows = [0, 1].map(|r| {
                let p = project(r, j);
                let q = project(r, j + 1);
                let end = project(r, j + degree);
                let linear = std::array::from_fn(|i| q[i].sub(p[i]).mul(I::point(degree as f64)));
                let quadratic = if degree == 1 {
                    [I::point(0.); 4]
                } else {
                    std::array::from_fn(|i| end[i].sub(q[i]).sub(q[i].sub(p[i])))
                };
                Row {
                    constant: p,
                    linear,
                    quadratic,
                }
            });
            let endpoint =
                |end: bool| on_ruling(ray, s, if end { j + degree } else { j }) == Some(true);
            let last_span = j + degree + 1 == s.control_points()[0].len();
            span(&rows, travel, section, endpoint, last_span, &mut accept)?;
        }
        Ok(None)
    }
}

#[cfg(test)]
#[test]
fn ruled_internal_knot_is_one_crossing() -> Result<(), CheckError> {
    let rows = [0., 1.].map(|z| {
        vec![
            Point3::new(0., 0., z),
            Point3::new(0.25, 0., z),
            Point3::new(0.5, 0.25, z),
            Point3::new(0.75, 0.5, z),
            Point3::new(1., 1., z),
        ]
    });
    let s = remus_math::nurbs::NurbsSurface::new(
        1,
        2,
        vec![0., 0., 1., 1.],
        vec![0., 0., 0., 0.5, 0.5, 1., 1., 1.],
        rows.into(),
        vec![vec![1.; 5]; 2],
    )?;
    let ray = Ray::new(Point3::new(-1., 0.25, 0.5), Vec3::new(1., 0., 0.))?;
    let mut hits = Vec::new();
    patches::intersect(&ray, &s, patches::Domain::Band(None), |t| {
        hits.push(t);
        Ok(())
    })?;
    assert_eq!(hits.len(), 1);
    assert!((hits[0] - 1.5).abs() < 1e-10);
    Ok(())
}

#[cfg(test)]
#[test]
fn ruled_subdivision_preserves_both_interior_roots() -> Result<(), CheckError> {
    let rows = [0., 1.].map(|x| vec![Point3::new(x, 0., 0.), Point3::new(x, 1., x)]);
    let s = remus_math::nurbs::NurbsSurface::new(
        1,
        1,
        vec![0., 0., 1., 1.],
        vec![0., 0., 1., 1.],
        rows.into(),
        vec![vec![1.; 2]; 2],
    )?;
    let d = Vec3::new(1., 1., 0.75);
    let ray = Ray::new(Point3::new(0., 0., -0.125), d)?;
    let mut hits = Vec::new();
    patches::intersect(&ray, &s, patches::Domain::Band(None), |t| {
        hits.push(t);
        Ok(())
    })?;
    hits.compact_sort_unstable_by(f64::total_cmp);
    assert_eq!(hits.len(), 2);
    for (t, x) in hits.into_iter().zip([0.25, 0.5]) {
        assert!((t - d.length() * x).abs() < 1e-10);
    }
    Ok(())
}
