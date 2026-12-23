//! Exact cylinder-wall membership for two complete planar rims joined by
//! a doubled ruling seam. This includes oblique end cuts, whose rim
//! heights are sinusoidal in the cylinder chart.

use std::collections::{BTreeMap, BTreeSet};

use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::wire::OrientedEdge;

use crate::distance::plane_trim::{CompleteConic, PlanarTrim, complete_conic_cycle};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EllipticTrim {
    Independent,
    PairedCap,
    Sampled,
}

/// An exact wall paired with a sampled cap (or vice versa) can lose a
/// crossing where a ray slips between the rim and its chords. Select one
/// trim policy across shared elliptical rims.
pub fn elliptic_trim_modes(
    topo: &Topology,
    faces: &[FaceId],
) -> Result<Vec<(FaceId, EllipticTrim)>, crate::CheckError> {
    let mut faces_by_rim: BTreeMap<EdgeId, Vec<FaceId>> = BTreeMap::new();
    let mut rims_by_face = BTreeMap::new();
    let mut walls = Vec::new();
    let mut caps = BTreeSet::new();
    for &id in faces {
        let face = topo.face(id)?;
        let mut rims = Vec::new();
        let mut closed = true;
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wire)?;
            closed &= wire.is_closed();
            for use_ in wire.edges() {
                let edge = topo.edge(use_.edge())?;
                if matches!(edge.curve(), EdgeCurve::Ellipse(_)) {
                    rims.push(use_.edge());
                    faces_by_rim.entry(use_.edge()).or_default().push(id);
                }
            }
        }
        if rims.is_empty() {
            continue;
        }
        if let FaceSurface::Cylinder(cylinder) = face.surface() {
            walls.push((id, CylinderCapBand::read(topo, id, cylinder).is_some()));
        } else if let FaceSurface::Plane { normal, d } = face.surface()
            && closed
            && rims
                .iter()
                .all(|&edge| rim_on_plane(topo, edge, *normal, *d))
            && PlanarTrim::build(topo, id, *normal).is_ok_and(|trim| trim.supports_cylinder_cap())
        {
            caps.insert(id);
        }
        rims_by_face.insert(id, rims);
    }

    let mut modes = BTreeMap::new();
    let mut pending = Vec::new();
    for (wall, qualified) in walls {
        let rims = &rims_by_face[&wall];
        let paired = |edge: &EdgeId| match faces_by_rim[edge].as_slice() {
            [a, b] => caps.contains(a) || caps.contains(b),
            _ => false,
        };
        if !qualified || !rims.iter().all(paired) {
            modes.insert(wall, EllipticTrim::Sampled);
            pending.push(wall);
        } else {
            for cap in rims
                .iter()
                .flat_map(|edge| &faces_by_rim[edge])
                .filter(|id| caps.contains(id))
            {
                modes.insert(*cap, EllipticTrim::PairedCap);
            }
        }
    }
    // A face applies one policy to all its elliptical loops. Follow shared
    // rims so a cap with several holes carries a decline to the incident walls.
    while let Some(id) = pending.pop() {
        for edge in &rims_by_face[&id] {
            if let Some(neighbors) = faces_by_rim.remove(edge) {
                for neighbor in neighbors {
                    if modes.insert(neighbor, EllipticTrim::Sampled) != Some(EllipticTrim::Sampled)
                    {
                        pending.push(neighbor);
                    }
                }
            }
        }
    }
    Ok(modes.into_iter().collect())
}

fn rim_on_plane(topo: &Topology, edge: EdgeId, normal: Vec3, d: f64) -> bool {
    let Ok(edge) = topo.edge(edge) else {
        return false;
    };
    let EdgeCurve::Ellipse(ellipse) = edge.curve() else {
        return false;
    };
    let center = ellipse.center();
    let scale = ellipse.semi_major();
    let center_vec = Vec3::new(center.x(), center.y(), center.z());
    roundoff(scale, [center], ellipse.semi_minor(), || {
        // Only components multiplied by a plane normal can contribute to
        // this residual. Charge storage and the dot product, including d.
        let normal = abs(normal);
        let products = abs(center_vec).dot(normal) + d.abs();
        Some(coordinate_roundoff(center).dot(normal) + 8.0 * f64::EPSILON * products)
    })
    .is_some_and(|tol| {
        (center_vec.dot(normal) - d).abs() <= tol
            && ellipse.u_axis().dot(normal).abs() * scale <= tol
            && ellipse.v_axis().dot(normal).abs() * scale <= tol
    })
}

#[derive(Debug, Clone)]
pub(super) struct CylinderCapBand {
    lower: RimPlane,
    upper: RimPlane,
}

#[derive(Debug, Clone, Copy)]
struct RimPlane {
    center: Point3,
    /// Scaled normal, with axial component one.
    height_normal: Vec3,
}

impl CylinderCapBand {
    pub(super) fn read(
        topo: &Topology,
        face_id: FaceId,
        cylinder: &CylindricalSurface,
    ) -> Option<Self> {
        let face = topo.face(face_id).ok()?;
        if !face.inner_wires().is_empty() {
            return None;
        }
        let wire = topo.wire(face.outer_wire()).ok()?;
        if !wire.is_closed() {
            return None;
        }
        let edges = wire.edges();
        let mut seam_uses = edges.iter().enumerate().filter(|(_, oe)| {
            topo.edge(oe.edge())
                .is_ok_and(|edge| matches!(edge.curve(), EdgeCurve::Line))
        });
        let (a, first) = seam_uses.next()?;
        let (b, second) = seam_uses.next()?;
        if first.edge() != second.edge()
            || first.is_forward() == second.is_forward()
            || seam_uses.next().is_some()
        {
            return None;
        }
        let seam = topo.edge(first.edge()).ok()?;
        let axis = cylinder.axis();
        let origin = cylinder.origin();
        let radius = cylinder.radius();
        let seam_start = topo.vertex(seam.start()).ok()?.point();
        let seam_end = topo.vertex(seam.end()).ok()?.point();
        let seam_a = seam_start - origin;
        let seam_b = seam_end - origin;
        let radial = |offset: Vec3| offset - axis * offset.dot(axis);
        let local_scale = radius.max(seam_a.length()).max(seam_b.length());
        let seam_error = roundoff(local_scale, [origin, seam_start, seam_end], radius, || {
            cartesian_axis(axis).then(|| {
                let start = coordinate_roundoff(seam_start);
                radial(start + coordinate_roundoff(origin))
                    .length()
                    .max(radial(start + coordinate_roundoff(seam_end)).length())
            })
        })?;
        if !((radial(seam_a).length() - radius).abs() <= seam_error
            && radial(seam_start - seam_end).length() <= seam_error)
        {
            return None;
        }

        let a_ring = edges[a + 1..b].iter().copied();
        let b_ring = edges[b + 1..].iter().chain(&edges[..a]).copied();
        let (a_start, b_start) = (a_ring.clone().next()?, b_ring.clone().next()?);
        let a_rim = complete_conic_cycle(topo, a_ring, true).ok()??;
        let b_rim = complete_conic_cycle(topo, b_ring, true).ok()??;
        // Circle-only bands retain the existing chart path.
        if !matches!(a_rim, CompleteConic::Ellipse(_))
            && !matches!(b_rim, CompleteConic::Ellipse(_))
        {
            return None;
        }
        let read_rim = |conic, start: OrientedEdge, seam_use: &OrientedEdge| {
            let edge = topo.edge(start.edge()).ok()?;
            let seam_end = seam_use.oriented_end(seam);
            if start.oriented_start(edge) != seam_end {
                return None;
            }
            let (a, b) = edge.strict_domain().ok()?;
            let trim = if start.is_forward() { (a, b) } else { (b, a) };
            RimPlane::read(conic, cylinder, topo.vertex(seam_end).ok()?.point(), trim)
        };
        let (a, a_winding) = read_rim(a_rim, a_start, first)?;
        let (b, b_winding) = read_rim(b_rim, b_start, second)?;
        if a_winding == b_winding {
            return None;
        }
        let a_height = a.height_normal.dot(a.center - origin);
        let b_height = b.height_normal.dot(b.center - origin);
        let (lower, upper) = if a_height < b_height { (a, b) } else { (b, a) };

        // The separating gap varies as A cos(u) + B sin(u). Its minimum
        // over a full turn rules out intersecting or coincident cap planes.
        let slope = upper.height_normal - lower.height_normal;
        let variation = radius
            * slope
                .dot(cylinder.x_axis())
                .hypot(slope.dot(cylinder.y_axis()));
        let gap = (b_height - a_height).abs() - variation;
        let gap_scale = a_height
            .abs()
            .max(b_height.abs())
            .max(variation)
            .max(radius);
        // The height normals amplify coordinate errors for steep rims.
        let amplification = a.height_normal.length().max(b.height_normal.length());
        let gap_error = roundoff(gap_scale, [origin, a.center, b.center], radius, || {
            cartesian_axis(axis).then(|| {
                let origin = coordinate_roundoff(origin);
                ((coordinate_roundoff(a.center) + origin).dot(abs(a.height_normal))
                    + (coordinate_roundoff(b.center) + origin).dot(abs(b.height_normal)))
                    / amplification
            })
        })? * amplification;
        (within_limit(gap_error, radius) && gap > gap_error).then_some(Self { lower, upper })
    }

    pub(super) fn contains(&self, point: Point3) -> bool {
        self.lower.height_normal.dot(point - self.lower.center) >= 0.0
            && self.upper.height_normal.dot(point - self.upper.center) <= 0.0
    }
}

impl RimPlane {
    fn read(
        conic: CompleteConic<'_>,
        cylinder: &CylindricalSurface,
        seam_end: Point3,
        trim: (f64, f64),
    ) -> Option<(Self, bool)> {
        let (center, normal, u, v) = match conic {
            CompleteConic::Circle(c) => (
                c.center(),
                c.normal(),
                c.u_axis() * c.radius(),
                c.v_axis() * c.radius(),
            ),
            CompleteConic::Ellipse(e) => (
                e.center(),
                e.normal(),
                e.u_axis() * e.semi_major(),
                e.v_axis() * e.semi_minor(),
            ),
        };
        let axis = cylinder.axis();
        let radius = cylinder.radius();
        let offset = center - cylinder.origin();
        let scale = offset.length().max(u.length()).max(v.length()).max(radius);
        let radial = |offset: Vec3| offset - axis * offset.dot(axis);
        let tol = roundoff(scale, [cylinder.origin(), center, seam_end], radius, || {
            cartesian_axis(axis).then(|| {
                let center = coordinate_roundoff(center);
                radial(center + coordinate_roundoff(cylinder.origin()))
                    .length()
                    .max((center + coordinate_roundoff(seam_end)).length())
            })
        })?;
        let (u_radial, v_radial) = (radial(u), radial(v));
        let axial = normal.dot(axis);
        let (sin, cos) = trim.0.sin_cos();
        let at_seam = u * cos + v * sin;

        // A conic projects to this cylinder's radial circle for its full
        // turn exactly when the projected center lies on the axis and its
        // two projected semiaxes are orthogonal and of length R.
        if !(radial(offset).length() <= tol
            && (u_radial.length() - radius).abs() <= tol
            && (v_radial.length() - radius).abs() <= tol
            && u_radial.dot(v_radial).abs() <= tol * radius
            && normal.dot(u).abs() <= tol
            && normal.dot(v).abs() <= tol
            && ((seam_end - center) - at_seam).length() <= tol
            && axial.abs() > tol / radius)
        {
            return None;
        }
        let winding = (trim.1 > trim.0) == (u_radial.cross(v_radial).dot(axis) > 0.0);
        Some((
            Self {
                center,
                height_normal: normal * axial.recip(),
            },
            winding,
        ))
    }
}

/// Use the general world-space allowance, or a component bound for a
/// residual whose operands permit one. Both obey the same hard limits.
fn roundoff<const N: usize>(
    local_scale: f64,
    points: [Point3; N],
    radius: f64,
    component_bound: impl FnOnce() -> Option<f64>,
) -> Option<f64> {
    // The stored positions, and directions formed by subtracting such
    // positions during a rigid transform, already carry world-space rounding.
    let scale = points
        .iter()
        .flat_map(|point| [point.x(), point.y(), point.z()])
        .map(f64::abs)
        .fold(local_scale, f64::max);
    let world = 64.0 * f64::EPSILON * scale;
    if within_limit(world, radius) {
        return Some(world);
    }
    let local = 64.0 * f64::EPSILON * local_scale;
    let bound = local + component_bound()?;
    within_limit(bound, radius).then_some(bound)
}

/// For a stored coordinate axis the radial projection simply deletes one
/// component. It carries no uncertainty from a general axis rotation.
fn cartesian_axis(axis: Vec3) -> bool {
    matches!(
        axis.0,
        [1.0 | -1.0, 0.0, 0.0] | [0.0, 1.0 | -1.0, 0.0] | [0.0, 0.0, 1.0 | -1.0]
    )
}

/// One spacing per stored coordinate bounds the rounding incurred in
/// placing that coordinate, including at a power-of-two boundary.
fn coordinate_roundoff(point: Point3) -> Vec3 {
    Vec3::new(spacing(point.x()), spacing(point.y()), spacing(point.z()))
}

fn spacing(value: f64) -> f64 {
    let value = value.abs();
    value.next_up() - value
}

fn abs(vector: Vec3) -> Vec3 {
    Vec3::new(vector.x().abs(), vector.y().abs(), vector.z().abs())
}

fn within_limit(bound: f64, radius: f64) -> bool {
    bound.is_finite()
        && bound <= radius * 1e-8
        && bound <= remus_math::tolerance::Tolerance::new().linear
}
