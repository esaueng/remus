//! A spherical band between two nested circular sections. Each directed
//! section defines a cap in its own frame. Subtracting those caps keeps the
//! horizontal flux of a tilted rim, even when its latitude barely varies.

use std::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

use remus_math::quadrature::gauss_legendre_points;
use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::Face;
use remus_topology::wire::WireId;

use super::{Accumulator, FaceContribution, IntegrationRule, MomentRequest};
use crate::CheckError;

mod rational_rim;

/// Maximum radial projection in units of sphere radius, in addition to
/// the edge's own tolerance and the section pair's disk defect budget.
const MAX_RADIAL_PROJECTION: f64 = 1e-10;

/// Maximum normalized disk area defect relative to the normalized band
/// volume. In the divergence integral each disk defect is also weighted
/// by one third of its signed distance from the reference, in sphere radii.
const MAX_DISK_DEFECT_RATIO: f64 = 8e-6;

/// Candidate section in units of the sphere radius. Axis direction follows
/// the edge's authoritative parameter interval before wire orientation.
struct Rim {
    centre: Vec3,
    native_centre: Option<Point3>,
    axis: Vec3,
    u_axis: Vec3,
    radius: f64,
    departure: f64,
    angular_roundoff: f64,
}

impl Rim {
    fn analytic(
        geometry: (Point3, Vec3, Vec3, f64),
        trim: (f64, f64),
        sphere: &SphericalSurface,
    ) -> Option<Self> {
        let (centre, u, v, radius) = geometry;
        let (start, end) = trim;
        if ((end - start).abs() - TAU).abs() > 16.0 * f64::EPSILON * TAU {
            return None;
        }
        let normal = u.cross(v).normalize().ok()?;
        let scale = sphere.radius();
        let axis = if end > start { normal } else { -normal };
        let radial = radius / scale;
        let frame_error = (u.dot(u) - 1.0).abs() + (v.dot(v) - 1.0).abs() + 2.0 * u.dot(v).abs();
        Some(Self {
            centre: (centre - sphere.center()) * scale.recip(),
            native_centre: Some(centre),
            axis,
            u_axis: u.normalize().ok()?,
            radius: radial,
            departure: radial * frame_error,
            angular_roundoff: 0.0,
        })
    }
}

struct Cap {
    centre: Vec3,
    native_centre: Option<Point3>,
    axis: Vec3,
    u_axis: Vec3,
    /// Signed section height in units of the sphere radius.
    height: f64,
    /// Section radius in units of the sphere radius.
    radial: f64,
    departure: f64,
    angular_roundoff: f64,
    radial_area_error: f64,
}

impl Cap {
    fn read(
        topo: &Topology,
        wire: WireId,
        sphere: &SphericalSurface,
        inner: bool,
    ) -> Result<Option<Self>, CheckError> {
        let wire = topo.wire(wire)?;
        let [oriented] = wire.edges() else {
            return Ok(None);
        };
        let edge = topo.edge(oriented.edge())?;
        if !wire.is_closed() || !edge.is_closed() {
            return Ok(None);
        }
        let radius = sphere.radius();
        if !radius.is_finite() || radius <= 0.0 {
            return Ok(None);
        }
        let trim = edge
            .strict_domain()
            .map_err(crate::error::edge_domain_validation)?;
        let rim = match edge.curve() {
            EdgeCurve::Circle(c) => Rim::analytic(
                (c.center(), c.u_axis(), c.v_axis(), c.radius()),
                trim,
                sphere,
            ),
            EdgeCurve::Ellipse(e) if e.semi_major().to_bits() == e.semi_minor().to_bits() => {
                Rim::analytic(
                    (e.center(), e.u_axis(), e.v_axis(), e.semi_major()),
                    trim,
                    sphere,
                )
            }
            EdgeCurve::NurbsCurve(nc) => rational_rim::read(nc, trim, sphere.center(), radius),
            EdgeCurve::Ellipse(_)
            | EdgeCurve::Line
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::PerpendicularCylinderSection(_) => None,
        };
        let Some(rim) = rim else {
            return Ok(None);
        };
        let axis = if oriented.is_forward() == inner {
            -rim.axis
        } else {
            rim.axis
        };
        let height = rim.centre.dot(axis);
        if !height.is_finite()
            || height.abs() >= 1.0
            || !rim.radius.is_finite()
            || rim.radius <= 0.0
        {
            return Ok(None);
        }
        let radial_squared = (1.0 - height) * (1.0 + height);
        let radial = radial_squared.sqrt();
        let radius_error = (rim.radius - radial).abs();
        let centering_error = rim.centre.cross(axis).length();
        let coordinate_scale = sphere
            .center()
            .0
            .iter()
            .fold(radius, |scale, value| scale.max(value.abs()));
        let roundoff = (32.0 * f64::EPSILON * (coordinate_scale / radius)).min(1e-10);
        // The cut plane and the circle's axis agree to numerical precision.
        // For a tolerant edge, project only its radius onto the sphere in
        // that plane. Bound the radial correction by the edge's tolerance
        // and keep the associated disk area defect for the band-wide gate.
        if !centering_error.is_finite()
            || !rim.departure.is_finite()
            || centering_error > roundoff + rim.departure
            || (rim.angular_roundoff <= 0.0 && rim.departure > roundoff)
            || radius_error > MAX_RADIAL_PROJECTION
        {
            return Ok(None);
        }
        if radius_error > roundoff + rim.departure {
            let tolerance = edge
                .tolerance()
                .unwrap_or(topo.vertex(edge.start())?.tolerance());
            if !tolerance.is_finite() || radius_error * radius > tolerance {
                return Ok(None);
            }
        }
        let disk_defect = rim.radius.mul_add(rim.radius, -radial_squared).abs();
        // Roundoff from placing the centre matters only along this rim's
        // axis. Convert its uncertainty in height to squared radius using
        // |d(1 − h²)/dh| = 2|h| and allow for rounding the radius and products.
        // Charge the full defect once it is distinguishable from roundoff.
        let axial_placement = sphere
            .center()
            .0
            .iter()
            .zip(axis.0)
            .map(|(coordinate, direction)| (coordinate * direction).abs() / radius)
            .sum::<f64>();
        let height_roundoff = 4.0 * f64::EPSILON * (height.abs() + axial_placement);
        let disk_roundoff = 2.0 * height.abs() * height_roundoff
            + 4.0 * f64::EPSILON * (radial_squared + rim.radius.powi(2));
        if !disk_roundoff.is_finite() {
            return Ok(None);
        }
        let radial_area_error = if disk_defect > disk_roundoff {
            disk_defect
        } else {
            0.0
        };
        Ok(Some(Self {
            centre: rim.centre,
            native_centre: rim.native_centre,
            axis,
            u_axis: rim.u_axis,
            height,
            radial,
            departure: centering_error + rim.departure + radius_error,
            angular_roundoff: rim.angular_roundoff,
            radial_area_error,
        }))
    }

    /// Integrate on z = cos(colatitude) and longitude. The area element is
    /// R² du dz, and the moments contain at most four factors of the unit
    /// radial vector. Eight equally spaced longitudes annihilate all
    /// nonconstant Fourier modes. The surviving terms contain even radial
    /// powers and are polynomials of degree at most four in z, so a
    /// three-point Gauss rule integrates them exactly.
    fn accumulate<const AREA_ONLY: bool>(
        &self,
        acc: &mut Accumulator,
        radius: f64,
        centre: Point3,
        sign: f64,
    ) {
        let half_height = (1.0 - self.height) * 0.5;
        let u = self.u_axis;
        let v = self.axis.cross(u);
        let diagonal = (u + v) * FRAC_1_SQRT_2;
        let other_diagonal = (v - u) * FRAC_1_SQRT_2;
        let azimuths = [
            u,
            -u,
            v,
            -v,
            diagonal,
            -diagonal,
            other_diagonal,
            -other_diagonal,
        ];
        let weight = sign * (TAU / 8.0) * radius * radius * half_height;
        for gauss in gauss_legendre_points(3) {
            let z = half_height.mul_add(gauss.x - 1.0, 1.0);
            let radial = ((1.0 - z) * (1.0 + z)).sqrt();
            for azimuth in azimuths {
                let normal = self.axis * z + azimuth * radial;
                let point = centre + normal * radius;
                acc.add_normal_sample::<AREA_ONLY>(
                    point,
                    normal,
                    1.0,
                    weight * gauss.w,
                    Point3::new(0.0, 0.0, 0.0),
                );
            }
        }
    }
}

pub(super) struct Band {
    outer: Cap,
    inner: Cap,
    width: f64,
    axis_step: Vec3,
}

impl Band {
    pub(super) fn read(
        topo: &Topology,
        face: &Face,
        sphere: &SphericalSurface,
    ) -> Result<Option<Self>, CheckError> {
        let [hole] = face.inner_wires() else {
            return Ok(None);
        };
        let Some(mut outer) = Cap::read(topo, face.outer_wire(), sphere, false)? else {
            return Ok(None);
        };
        let Some(mut inner) = Cap::read(topo, *hole, sphere, true)? else {
            return Ok(None);
        };
        // The farthest inner rim point must be strictly inside the outer
        // cap, and the outer cap's antipode must be outside the inner cap.
        // Require clearance above the departures from the ideal sections.
        let alignment = outer.axis.dot(inner.axis);
        let tilt = outer.axis.cross(inner.axis).length();
        // Coaxial sections keep the existing latitude rectangle and its
        // quadrature arithmetic. The two-frame rule serves oblique cuts.
        if alignment > 0.0
            && tilt <= 64.0 * f64::EPSILON + outer.angular_roundoff + inner.angular_roundoff
        {
            return Ok(None);
        }
        let minimum = inner.height * alignment - inner.radial * tilt;
        let margin = 64.0 * (outer.departure + inner.departure + f64::EPSILON);
        if -alignment >= inner.height - margin || minimum <= outer.height + margin {
            return Ok(None);
        }
        // The difference of two nested caps also equals the difference
        // of their complements in reverse order. Use the smaller pair for
        // the higher moments, where subtracting near-whole spheres would
        // bury a thin band at the pole.
        if outer.height + inner.height < 0.0 {
            std::mem::swap(&mut outer, &mut inner);
            outer.height = -outer.height;
            outer.axis = -outer.axis;
            inner.height = -inner.height;
            inner.axis = -inner.axis;
        }

        // Compute the height difference before normalizing the centre
        // displacement. The original native centres can be much closer to
        // each other than to the sphere centre. For nearby unit axes the
        // axial component of their difference is quadratic in their angle.
        let delta = inner.axis - outer.axis;
        let axis_step =
            outer.axis.cross(delta.cross(outer.axis)) - outer.axis * (0.5 * delta.length_squared());
        let centre_step = match (outer.native_centre, inner.native_centre) {
            (Some(a), Some(b)) => (b - a) * sphere.radius().recip(),
            _ => inner.centre - outer.centre,
        };
        let width = centre_step.dot(outer.axis) + inner.centre.dot(axis_step);

        // Compare the disk area defect, in units of πR², to the material
        // volume in units of πR³. A tolerated radius discrepancy on a rim
        // can be material to a very thin band.
        let area_error = outer.radial_area_error + inner.radial_area_error;
        let volume = width
            * (outer.radial * outer.radial
                + inner.radial * inner.radial
                + (1.0 - outer.height * inner.height))
            / 3.0;
        if !volume.is_finite() || volume <= 0.0 || area_error > volume * MAX_DISK_DEFECT_RATIO {
            return Ok(None);
        }
        Ok(Some(Self {
            outer,
            inner,
            width,
            axis_step,
        }))
    }

    pub(super) fn integrate<const AREA_ONLY: bool>(
        &self,
        sphere: &SphericalSurface,
        rule: IntegrationRule<'_>,
        sign: f64,
    ) -> FaceContribution {
        let radius = sphere.radius();
        let offset = sphere.center() - rule.reference;
        let mut acc = Accumulator {
            moments: rule.moments,
            ..Accumulator::default()
        };
        if !AREA_ONLY && rule.moments == MomentRequest::Full {
            let centre = Point3::new(0.0, 0.0, 0.0) + offset;
            self.outer
                .accumulate::<false>(&mut acc, radius, centre, 1.0);
            self.inner
                .accumulate::<false>(&mut acc, radius, centre, -1.0);
        }

        // A cap has area 2πR²(1 − h) and vector area πR²(1 − h²)a.
        // Factor their differences before multiplying by the area scale.
        // Since (p − centre)·n = R, the volume term follows from those
        // same quantities and stays affine in the caller's reference.
        let scale = PI * radius * radius;
        acc.area = scale * (2.0 * self.width);
        if !AREA_ONLY {
            let axial_flux = self.width * (self.outer.height + self.inner.height);
            let vector_area =
                (self.outer.axis * axial_flux - self.axis_step * self.inner.radial.powi(2)) * scale;
            acc.vol = radius.mul_add(acc.area, offset.dot(vector_area)) / 3.0;
            rule.record_flux(vector_area * sign);
        }
        acc.finish(sign)
    }
}
