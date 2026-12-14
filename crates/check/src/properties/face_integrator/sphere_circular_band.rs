//! A spherical band between two nested circular sections. Each directed
//! section defines a cap in its own frame. Subtracting those caps keeps the
//! horizontal flux of a tilted rim, even when its latitude barely varies.

use std::f64::consts::{FRAC_1_SQRT_2, TAU};

use remus_math::quadrature::gauss_legendre_points;
use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::Face;
use remus_topology::wire::WireId;

use super::{Accumulator, FaceContribution, IntegrationRule};
use crate::CheckError;

struct Cap {
    axis: Vec3,
    u_axis: Vec3,
    /// Signed section height in units of the sphere radius.
    height: f64,
    /// Section radius in units of the sphere radius.
    radial: f64,
    departure: f64,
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
        let EdgeCurve::Circle(circle) = edge.curve() else {
            return Ok(None);
        };
        if !wire.is_closed() || !edge.is_closed() {
            return Ok(None);
        }
        let (start, end) = edge
            .strict_domain()
            .map_err(crate::error::edge_domain_validation)?;
        if ((end - start).abs() - TAU).abs() > 16.0 * f64::EPSILON * TAU {
            return Ok(None);
        }

        let radius = sphere.radius();
        if !radius.is_finite() || radius <= 0.0 || circle.radius() <= 0.0 {
            return Ok(None);
        }
        let offset = (circle.center() - sphere.center()) * radius.recip();
        let u = circle.u_axis();
        let v = circle.v_axis();
        let Ok(normal) = u.cross(v).normalize() else {
            return Ok(None);
        };
        let forward = (end > start) == oriented.is_forward();
        let axis = if forward == inner { -normal } else { normal };
        let height = offset.dot(axis);
        let radial = circle.radius() / radius;
        let frame_error = (u.dot(u) - 1.0).abs() + (v.dot(v) - 1.0).abs() + 2.0 * u.dot(v).abs();
        let departure =
            offset.cross(axis).length() + (height.hypot(radial) - 1.0).abs() + radial * frame_error;
        let coordinate_scale = circle
            .center()
            .0
            .iter()
            .chain(&sphere.center().0)
            .fold(radius, |scale, value| scale.max(value.abs()));
        // The circle centre can lose low bits when translated. Allow only
        // roundoff-level departures, with a cap on the relative allowance.
        let roundoff = (16.0 * f64::EPSILON * (coordinate_scale / radius)).min(1e-10);
        if !departure.is_finite() || departure > roundoff || height.abs() >= 1.0 {
            return Ok(None);
        }
        Ok(Some(Self {
            axis,
            u_axis: u,
            height,
            radial,
            departure,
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
        let Some(outer) = Cap::read(topo, face.outer_wire(), sphere, false)? else {
            return Ok(None);
        };
        let Some(inner) = Cap::read(topo, *hole, sphere, true)? else {
            return Ok(None);
        };
        // The farthest inner rim point must be strictly inside the outer
        // cap, and the outer cap's antipode must be outside the inner cap.
        // Require clearance above the departures from the ideal sections.
        let alignment = outer.axis.dot(inner.axis);
        let tilt = outer.axis.cross(inner.axis).length();
        // Coaxial sections keep the existing latitude rectangle and its
        // quadrature arithmetic. The two-frame rule serves oblique cuts.
        if alignment > 0.0 && tilt <= 64.0 * f64::EPSILON {
            return Ok(None);
        }
        let minimum = inner.height * alignment - inner.radial * tilt;
        let margin = 64.0 * (outer.departure + inner.departure + f64::EPSILON);
        if -alignment >= inner.height - margin || minimum <= outer.height + margin {
            return Ok(None);
        }
        Ok(Some(Self { outer, inner }))
    }

    pub(super) fn integrate<const AREA_ONLY: bool>(
        &self,
        sphere: &SphericalSurface,
        rule: IntegrationRule<'_>,
        sign: f64,
    ) -> FaceContribution {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let centre = origin + (sphere.center() - rule.reference);
        let mut acc = Accumulator {
            moments: rule.moments,
            ..Accumulator::default()
        };
        self.outer
            .accumulate::<AREA_ONLY>(&mut acc, sphere.radius(), centre, 1.0);
        self.inner
            .accumulate::<AREA_ONLY>(&mut acc, sphere.radius(), centre, -1.0);
        if !AREA_ONLY {
            rule.record_flux(acc.flux(sign));
        }
        acc.finish(sign)
    }
}
