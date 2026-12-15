//! Exact cylinder-wall membership for two complete planar rims joined by
//! a doubled ruling seam. This includes oblique end cuts, whose rim
//! heights are sinusoidal in the cylinder chart.

use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::FaceId;
use remus_topology::wire::OrientedEdge;

use crate::distance::plane_trim::{CompleteConic, complete_conic_cycle};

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
        let seam_a = topo.vertex(seam.start()).ok()?.point() - origin;
        let seam_b = topo.vertex(seam.end()).ok()?.point() - origin;
        let radial = |offset: Vec3| offset - axis * offset.dot(axis);
        let seam_error = roundoff(radius.max(seam_a.length()).max(seam_b.length()), radius)?;
        if !((radial(seam_a).length() - radius).abs() <= seam_error
            && (radial(seam_a) - radial(seam_b)).length() <= seam_error)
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
        let gap_error = roundoff(
            a_height
                .abs()
                .max(b_height.abs())
                .max(variation)
                .max(radius),
            radius,
        )?;
        (gap > gap_error).then_some(Self { lower, upper })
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
        let (center, normal, u, v, start) = match conic {
            CompleteConic::Circle(c) => (
                c.center(),
                c.normal(),
                c.u_axis() * c.radius(),
                c.v_axis() * c.radius(),
                c.evaluate(trim.0),
            ),
            CompleteConic::Ellipse(e) => (
                e.center(),
                e.normal(),
                e.u_axis() * e.semi_major(),
                e.v_axis() * e.semi_minor(),
                e.evaluate(trim.0),
            ),
        };
        let axis = cylinder.axis();
        let radius = cylinder.radius();
        let offset = center - cylinder.origin();
        let scale = offset.length().max(u.length()).max(v.length()).max(radius);
        let tol = roundoff(scale, radius)?;
        let radial = |offset: Vec3| offset - axis * offset.dot(axis);
        let (u_radial, v_radial) = (radial(u), radial(v));
        let axial = normal.dot(axis);

        // A conic projects to this cylinder's radial circle for its full
        // turn exactly when the projected center lies on the axis and its
        // two projected semiaxes are orthogonal and of length R.
        if !(radial(offset).length() <= tol
            && (u_radial.length() - radius).abs() <= tol
            && (v_radial.length() - radius).abs() <= tol
            && u_radial.dot(v_radial).abs() <= tol * radius
            && normal.dot(u).abs() <= tol
            && normal.dot(v).abs() <= tol
            && (start - seam_end).length() <= tol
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

/// Roundoff of subtracting origins and projecting three-dimensional values.
/// Refuse a band if the required allowance becomes appreciable against the
/// radius or exceeds the kernel's default linear tolerance.
fn roundoff(scale: f64, radius: f64) -> Option<f64> {
    let bound = 64.0 * f64::EPSILON * scale;
    (bound.is_finite()
        && bound <= radius * 1e-8
        && bound <= remus_math::tolerance::Tolerance::new().linear)
        .then_some(bound)
}
