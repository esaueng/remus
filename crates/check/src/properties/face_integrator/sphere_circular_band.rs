//! Spherical patches bounded by circular sections. Each directed
//! section defines a cap in its own frame. Subtracting those caps keeps the
//! horizontal flux of a tilted rim, even when its latitude barely varies.
//! For arcs meeting at corners and rims split across edges, `circular_patch`
//! instead integrates polynomial moments on the oriented boundary.

use std::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

use remus_math::curves::Circle3D;
use remus_math::quadrature::gauss_legendre_points;
use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::Face;
use remus_topology::wire::WireId;

use super::cylinder_green::pieces;
use super::{Accumulator, FaceContribution, IntegrationRule, MomentRequest};
use crate::CheckError;

mod rational_rim;
#[cfg(test)]
mod tests;

/// Maximum radial projection in units of sphere radius, in addition to
/// the edge's own tolerance and the section pair's disk defect budget.
const MAX_RADIAL_PROJECTION: f64 = 1e-10;

/// Largest distance, in units of the sphere radius, by which the arcs of a
/// corner may miss the sphere, their vertices or each other. The closed form
/// is off by about that much. The sampled outline read otherwise is off by
/// its chords, some 1e-5 of the patch.
const MAX_CORNER_MISFIT: f64 = 1e-10;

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
            | EdgeCurve::Parabola(_) => None,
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

/// A directed circle arc on the unit sphere. Increasing angle about `axis`
/// keeps the face to the left. Splits of one arc may change the seam.
pub(super) struct Arc {
    pub(super) axis: Vec3,
    pub(super) height: f64,
    pub(super) radial: f64,
    pub(super) start: Vec3,
    pub(super) sweep: f64,
}

impl Arc {
    /// The circle run from parameter `a` to `b`, `None` where any part of
    /// it departs from the sphere by more than `roundoff` radii.
    pub(super) fn read(
        c: &Circle3D,
        (a, b): (f64, f64),
        sphere: &SphericalSurface,
        roundoff: f64,
    ) -> Option<Self> {
        let scale = sphere.radius().recip();
        let (u, v) = (c.u_axis(), c.v_axis());
        let axis = u.cross(v).normalize().ok()? * (b - a).signum();
        let centre = (c.center() - sphere.center()) * scale;
        // Recover the larger coordinate from the smaller one. Close to a
        // pole one ulp in the axial offset can exceed the entire join
        // budget after conversion to a small radius. Check the adjustment
        // against the stored circle in the original length scale below.
        let axial = centre.dot(axis);
        let rho = c.radius() * scale;
        let (height, radial) = if axial.abs() > FRAC_1_SQRT_2 {
            (((1.0 - rho) * (1.0 + rho)).sqrt().copysign(axial), rho)
        } else {
            (axial, ((1.0 - axial) * (1.0 + axial)).sqrt())
        };
        let frame_error = (u.dot(u) - 1.0).abs() + (v.dot(v) - 1.0).abs() + 2.0 * u.dot(v).abs();
        let departure = centre.cross(axis).length() + (radial - rho).abs() + (height - axial).abs();
        if !(radial > 0.0 && frame_error <= 64.0 * f64::EPSILON && departure <= roundoff) {
            return None;
        }
        let (s, c) = a.sin_cos();
        let arc = Self {
            axis,
            height,
            radial,
            start: (u * c + v * s).normalize().ok()?,
            sweep: (b - a).abs(),
        };
        (arc.sweep.is_finite() && arc.sweep > 0.0).then_some(arc)
    }

    pub(super) fn point(&self, angle: f64) -> Vec3 {
        let (s, c) = angle.sin_cos();
        self.axis * self.height + (self.start * c + self.axis.cross(self.start) * s) * self.radial
    }

    fn same_circle(&self, other: &Self) -> bool {
        (self.axis - other.axis).length() <= 64.0 * f64::EPSILON
            && (self.height - other.height).abs() <= 64.0 * f64::EPSILON
    }

    // Unit-sphere height on the left of this complete rim. The
    // radius retains the small difference from the pole.
    fn cap_height(&self) -> f64 {
        if self.height > 0.0 {
            self.radial * self.radial / (1.0 + self.height)
        } else {
            1.0 - self.height
        }
    }

    fn full(&self) -> bool {
        (self.sweep - TAU).abs() <= 128.0 * f64::EPSILON * TAU
    }

    /// Quadrature points along the arc, each with its conormal toward the
    /// face times the arc length it stands for. The moments' integrands are
    /// trigonometric polynomials through harmonic four. On at most
    /// π/2 the order-12 Gauss remainder for each mode is below 1e-18.
    fn samples(&self) -> impl Iterator<Item = (Vec3, Vec3)> + '_ {
        let pieces = (self.sweep / (PI * 0.5)).ceil() as usize;
        let half = 0.5 * self.sweep / pieces as f64;
        (0..pieces).flat_map(move |piece| {
            gauss_legendre_points(12).iter().map(move |g| {
                let n = self.point((2.0 * piece as f64 + 1.0 + g.x) * half);
                (n, (self.axis - n * self.height) * (g.w * half))
            })
        })
    }
}

impl Arc {
    /// [`Self::samples`] with each conormal exact relative to the circle's
    /// radius, however small the circle.
    pub(super) fn fine_samples(&self) -> impl Iterator<Item = (Vec3, Vec3)> + '_ {
        let count = (self.sweep / (0.5 * PI)).ceil() as usize;
        pieces(0.0, self.sweep, count).flat_map(move |(from, to)| {
            let half = 0.5 * (to - from);
            let across = self.axis.cross(self.start);
            gauss_legendre_points(12).iter().map(move |g| {
                let (s, c) = half.mul_add(g.x, from + half).sin_cos();
                let out = self.start * c + across * s;
                let n = self.axis * self.height + out * self.radial;
                let inward = self.axis * self.radial - out * self.height;
                (n, inward * (self.radial * g.w * half))
            })
        })
    }
}

/// The rounding of a sphere's stored placement, in units of its radius: at
/// least 32 roundings, also where `f64::EPSILON * radius` underflows.
pub(super) fn placement_roundoff(sphere: &SphericalSurface) -> f64 {
    let radius = sphere.radius();
    let placement = sphere.center().0.iter().fold(radius, |m, x| m.max(x.abs()));
    (32.0 * f64::EPSILON * (placement / radius)).min(1e-10)
}

/// Read at most four contiguous circle runs. Check the actual evaluation
/// axes, the entire carrier and both ends of each directed native domain in
/// sphere-local coordinates. A vertex tolerance alone cannot certify a join.
fn arcs(
    topo: &Topology,
    wire: WireId,
    sphere: &SphericalSurface,
    roundoff: f64,
) -> Option<Vec<Arc>> {
    let wire = topo.wire(wire).ok()?;
    let edges = wire.edges();
    if !wire.is_closed() || edges.is_empty() {
        return None;
    }
    let scale = sphere.radius().recip();
    let mut runs: Vec<Arc> = Vec::new();
    for (i, oe) in edges.iter().enumerate() {
        let edge = topo.edge(oe.edge()).ok()?;
        let next = &edges[(i + 1) % edges.len()];
        if oe.oriented_end(edge) != next.oriented_start(topo.edge(next.edge()).ok()?) {
            return None;
        }
        let EdgeCurve::Circle(c) = edge.curve() else {
            return None;
        };
        let (a, b) = edge.strict_domain().ok()?;
        let (a, b) = if oe.is_forward() { (a, b) } else { (b, a) };
        let arc = Arc::read(c, (a, b), sphere, roundoff)?;
        for (t, id) in [
            (0.0, oe.oriented_start(edge)),
            (arc.sweep, oe.oriented_end(edge)),
        ] {
            let vertex = (topo.vertex(id).ok()?.point() - sphere.center()) * scale;
            let gap = (vertex - arc.point(t)).length();
            if !gap.is_finite() || gap > roundoff {
                return None;
            }
        }
        if let Some(last) = runs.last_mut().filter(|r| r.same_circle(&arc)) {
            last.sweep += arc.sweep;
        } else {
            if runs.len() == 5 {
                return None;
            }
            runs.push(arc);
        }
    }
    // The wire's first vertex can be in the middle of any arc.
    if runs.len() >= 3 && runs[0].same_circle(runs.last()?) {
        let last = runs.pop()?;
        runs[0].start = last.start;
        runs[0].sweep += last.sweep;
    }
    for (i, arc) in runs.iter().enumerate() {
        let next = &runs[(i + 1) % runs.len()];
        if (arc.point(arc.sweep) - next.point(0.0)).length() > 2.0 * roundoff {
            return None;
        }
    }
    Some(runs)
}

/// A three- or four-sided patch cut out by supporting caps. Check the
/// complete boundary, including the part of an arc between its vertices.
/// Two circles have at most two intersections. A left turn at the
/// shared vertex sends both arcs into each other's cap. If the two far
/// endpoints are strictly inside, neither arc can leave and enter again.
/// Opposite sides have no shared vertex, so also check the sole possible
/// interior minimum of each arc's height in the other cap.
///
/// Gauss–Bonnet needs a closed loop, and an arc's own trim may end a gap `d`
/// short of the vertex its turn is read at: an angle `d / radial`, without
/// limit as the arc's circle shrinks. The direction a turn leaves a vertex in
/// is off by such an angle too, `d` being the rounding of that vertex. So each
/// sweep runs between the two directions its turns were read with. A gap at
/// either end then enters only through the arc's height, and costs the area
/// no more than about `d` times the sweep. The other integrals run over the
/// same gaps, closed (see [`closed`]).
fn corner_area(sides: &[Arc], roundoff: f64) -> Option<f64> {
    let margin = 64.0 * roundoff;
    let mut area = TAU;
    for (i, a) in sides.iter().enumerate() {
        let b = &sides[(i + 1) % sides.len()];
        let p = b.point(0.0);
        let u = a.axis.cross(p);
        let v = b.axis.cross(p);
        let sin = u.cross(v).dot(p);
        if !(a.sweep < TAU && sin > margin.max(1e-6 * a.radial * b.radial)) {
            return None;
        }
        for j in 2..sides.len() {
            let cap = &sides[(i + j) % sides.len()];
            if cap.axis.dot(p) <= cap.height + margin {
                return None;
            }
        }
        if sides.len() == 4 {
            let opposite = &sides[(i + 2) % 4];
            let x = opposite.axis.dot(a.start);
            let y = opposite.axis.dot(a.axis.cross(a.start));
            let at = (-y).atan2(-x).rem_euclid(TAU);
            let minimum = a.height * a.axis.dot(opposite.axis) - a.radial * x.hypot(y);
            if at <= a.sweep && minimum <= opposite.height + margin {
                return None;
            }
        }
        let (s, c) = a.sweep.sin_cos();
        let from = a.axis.cross(a.point(0.0));
        let end = from * c + a.axis.cross(from) * s;
        let gap = end.cross(u).dot(a.axis).atan2(end.dot(u));
        area -= sin.atan2(u.dot(v)) + a.height * (a.sweep + gap);
    }
    Some(area)
}

/// The hole is the cap on the right of its oriented circle. To keep
/// its whole disk strictly inside each supporting cap, exclude the
/// antipode of that support axis first. The minimum height then occurs
/// on the rim, at the projection opposite the support axis.
fn interior_cap(a: &Arc, b: &Arc, rim: &Arc, roundoff: f64) -> Option<f64> {
    if !rim.full() || rim.height >= 0.0 {
        return None;
    }
    let margin = 64.0 * roundoff;
    for side in [a, b] {
        let alignment = -side.axis.dot(rim.axis);
        let separation = side.axis.cross(rim.axis).length();
        let minimum = -rim.height * alignment - rim.radial * separation;
        if alignment <= rim.height + margin || minimum <= side.height + margin {
            return None;
        }
    }
    Some(TAU * rim.radial.powi(2) / (1.0 - rim.height))
}

/// Use the same domain and cancellation checks for the solid volume
/// dispatch as for integration. Other collars keep the closed-mesh gate.
pub(super) fn has_holed_lens(topo: &Topology, face: &Face, sphere: &SphericalSurface) -> bool {
    face.inner_wires().len() == 1
        && topo
            .wire(face.outer_wire())
            .is_ok_and(|wire| wire.edges().len() >= 2)
        && circular_domain(topo, face, sphere).is_some_and(|(arcs, _)| arcs.len() == 3)
}

/// A complete circle, two transverse circular arcs enclosing a disk
/// (possibly with a circular hole), a corner with three or four arcs,
/// or two nested rings.
/// Gauss–Bonnet gives the area of the disk as
/// 2π less the exterior turns and the integrated geodesic curvature
/// (height times sweep on each oriented circle). A band has Euler
/// characteristic zero. No longitude chart or pole choice is involved.
fn circular_domain(
    topo: &Topology,
    face: &Face,
    sphere: &SphericalSurface,
) -> Option<(Vec<Arc>, f64)> {
    let roundoff = placement_roundoff(sphere);
    rounded_domain(topo, face, sphere, roundoff)
        .or_else(|| misfit_corner(topo, face, sphere, roundoff))
}

fn rounded_domain(
    topo: &Topology,
    face: &Face,
    sphere: &SphericalSurface,
    roundoff: f64,
) -> Option<(Vec<Arc>, f64)> {
    let mut boundary = arcs(topo, face.outer_wire(), sphere, roundoff)?;
    let area = match (boundary.as_slice(), face.inner_wires()) {
        ([rim], []) if rim.full() => {
            // Preserve the existing latitude rule for aligned rings.
            if rim.axis.cross(sphere.z_axis()).length() <= 64.0 * f64::EPSILON {
                return None;
            }
            TAU * rim.cap_height()
        }
        ([a, b], []) if a.full() && b.full() => {
            // One wire runs round both complete rims through the vertex
            // they share: a hole whose circle touches the outer rim from
            // inside at one of its vertices, spliced into the outer wire.
            // It bounds the same difference of caps as the hole would.
            cap_difference(a, b, roundoff)
                .or_else(|| cap_difference(b, a, roundoff))?
                .0
        }
        ([_, _, _] | [_, _, _, _], []) => corner_area(&boundary, roundoff)?,
        ([a, b], holes) if holes.len() <= 1 => {
            // Two distinct transverse intersections and less than one turn
            // per arc imply a simple loop. Exclude nearly tangent corners.
            if a.sweep >= TAU || b.sweep >= TAU || (a.point(0.0) - b.point(0.0)).length() < 1e-6 {
                return None;
            }
            let turn = |from: &Arc, to: &Arc| {
                let p = to.point(0.0);
                let u = from.axis.cross(p);
                let v = to.axis.cross(p);
                let sin = u.cross(v).dot(p);
                (sin.abs() > 1e-6 * from.radial * to.radial).then(|| sin.atan2(u.dot(v)))
            };
            // The two intersections lie on opposite sides of the plane
            // of the axes. Exchanging the roles of the axes at the other
            // vertex therefore gives turns of the same sign.
            let (ab, ba) = (turn(a, b)?, turn(b, a)?);
            if ab * ba <= 0.0 {
                return None;
            }
            let disk = TAU - ab - ba - a.height * a.sweep - b.height * b.sweep;
            if let [hole] = holes {
                // Two left turns select the intersection of the left
                // caps. Right turns would include the opposite crescent.
                if ab <= 0.0 {
                    return None;
                }
                let mut inner = arcs(topo, *hole, sphere, roundoff)?;
                let [rim] = inner.as_slice() else { return None };
                let removed = interior_cap(a, b, rim, roundoff)?;
                boundary.append(&mut inner);
                disk - removed
            } else {
                disk
            }
        }
        ([outer], [hole]) if outer.full() => {
            let mut inner = arcs(topo, *hole, sphere, roundoff)?;
            let [rim] = inner.as_slice() else { return None };
            let (area, clearance) = cap_difference(outer, rim, roundoff)?;
            // The dedicated band rule owns single-edge pairs clear of each
            // other, including its disk-defect and thin-band decisions. It
            // declines a hole touching the rim from inside, read here.
            if clearance > 64.0 * roundoff
                && topo.wire(face.outer_wire()).ok()?.edges().len() == 1
                && topo.wire(*hole).ok()?.edges().len() == 1
            {
                return None;
            }
            boundary.append(&mut inner);
            area
        }
        _ => return None,
    };
    well_conditioned(&boundary, area, roundoff).then_some((boundary, area))
}

/// A corner whose arcs miss the sphere or each other by more than one
/// placement's rounding, as where a blend rolls between faces cut from much
/// larger bodies. The budget grows only as far as the misfit needs, since
/// every margin of the closed form grows with it.
fn misfit_corner(
    topo: &Topology,
    face: &Face,
    sphere: &SphericalSurface,
    roundoff: f64,
) -> Option<(Vec<Arc>, f64)> {
    if !face.inner_wires().is_empty() {
        return None;
    }
    let wider = |budget: &f64| {
        (*budget < MAX_CORNER_MISFIT).then(|| (32.0 * budget).min(MAX_CORNER_MISFIT))
    };
    for budget in std::iter::successors(wider(&roundoff), wider) {
        let Some(boundary) = arcs(topo, face.outer_wire(), sphere, budget) else {
            continue;
        };
        if !matches!(boundary.len(), 3 | 4) {
            return None;
        }
        let area = corner_area(&boundary, budget)?;
        return well_conditioned(&boundary, area, budget).then_some((boundary, area));
    }
    None
}

/// A small lens loses accuracy twice: the turn and curvature sums almost
/// cancel, then the area and flux terms cancel in the volume. On the unit
/// sphere a cap of height h has solid angle TAU*h and volume PI*h²*(1-h/3).
/// The direction of a short rim is sensitive to position errors divided by
/// its radius. Keep that noise three orders below h², or defer to the
/// existing local integration frame. Use the same screen for area queries and,
/// but for a single rim, the complementary patch.
fn well_conditioned(boundary: &[Arc], area: f64, roundoff: f64) -> bool {
    let mut margin = (1e5 * roundoff).max(1e-6);
    if let [rim] = boundary
        && rim.full()
        && area > TAU
    {
        // All but a small cap: one height, with nothing to cancel. Read any
        // other way, the rim's direction would be lost and the cap returned.
        return area < 2.0 * TAU;
    }
    if let [a, b, sides @ ..] = boundary
        && !a.full()
    {
        // A hole follows the two sides of its lens and has its own checks.
        let radial = sides
            .iter()
            .filter(|side| !side.full())
            .fold(a.radial.min(b.radial), |least, side| least.min(side.radial));
        margin = margin.max(TAU * (1e3 * roundoff / radial).sqrt());
    }
    (margin..2.0 * TAU - margin).contains(&area)
}

pub(super) fn circular_patch(
    topo: &Topology,
    face: &Face,
    sphere: &SphericalSurface,
    rule: IntegrationRule<'_>,
    sign: f64,
    area_only: bool,
) -> Option<FaceContribution> {
    let (boundary, angle) = circular_domain(topo, face, sphere)?;
    let contribution = |area: f64| {
        let acc = Accumulator {
            area: area * sphere.radius() * sphere.radius(),
            ..Accumulator::default()
        };
        acc.finish(sign)
    };
    // Only a small face is read about its own middle. Complete rims give even
    // that one its angle exactly: the closed form loses it to the whole turns
    // of its corners alone. An area that needs no samples builds none.
    let rims = boundary.iter().all(Arc::full);
    let small = !(area_only && rims) && may_be_near(&boundary, angle);
    if area_only && !small {
        return Some(contribution(angle));
    }
    let boundary = if rims { boundary } else { closed(boundary) };
    let samples: Vec<_> = if small {
        #[cfg(test)]
        tests::count_sampled_patch();
        boundary.iter().flat_map(Arc::fine_samples).collect()
    } else {
        Vec::new()
    };
    let middle = near_middle(&samples);
    let area = match middle {
        Some(middle) if !rims => fan_angle(middle, &samples),
        _ => angle,
    };
    if area_only {
        return Some(contribution(area));
    }
    let moments = boundary_moments(boundary.iter().flat_map(Arc::samples), area);
    let flux = if rims {
        // Each complete rim contributes its signed projected disk.
        boundary.iter().fold(Vec3::new(0.0, 0.0, 0.0), |sum, rim| {
            sum + rim.axis * (PI * (rim.radial * sphere.radius()).powi(2))
        })
    } else {
        moments[0][0] * (sphere.radius() * sphere.radius())
    };
    rule.record_flux(flux * sign);
    let mut acc = middle.map_or_else(
        || patch_terms(sphere, rule, area, flux, &moments),
        |middle| near_terms(sphere, rule, middle, &samples),
    );
    acc.area = area * sphere.radius() * sphere.radius();
    Some(acc.finish(sign))
}

/// The great-circle arc between two nearby points, `None` where they
/// coincide to rounding.
pub(super) fn bridge(from: Vec3, to: Vec3) -> Option<Arc> {
    let step = to - from;
    if step.length() <= 4.0 * f64::EPSILON {
        return None;
    }
    let across = from.cross(step);
    Some(Arc {
        axis: across.normalize().ok()?,
        height: 0.0,
        radial: 1.0,
        start: from,
        sweep: across.length().atan2(from.dot(to)),
    })
}

/// `boundary` with the gaps between its sides bridged, so that every integral
/// over it reads one closed curve. Its complete rims close themselves; the
/// other arcs are the sides of one loop.
fn closed(boundary: Vec<Arc>) -> Vec<Arc> {
    let (rims, sides): (Vec<_>, Vec<_>) = boundary.into_iter().partition(Arc::full);
    let gaps: Vec<_> = (0..sides.len())
        .map(|i| {
            let next = &sides[(i + 1) % sides.len()];
            bridge(sides[i].point(sides[i].sweep), next.point(0.0))
        })
        .collect();
    let sides = sides.into_iter().zip(gaps);
    let mut out: Vec<Arc> = sides
        .flat_map(|(side, gap)| [Some(side), gap])
        .flatten()
        .collect();
    out.extend(rims);
    out
}

/// The solid angle of a face a small part of the sphere about its `middle`,
/// from the `samples` along its boundary: every term is as small as the face.
pub(super) fn fan_angle(middle: Vec3, samples: &[(Vec3, Vec3)]) -> f64 {
    samples.iter().fold(0.0, |sum, (n, w)| {
        sum + middle.dot(*w) / (1.0 + middle.dot(*n))
    })
}

/// The least cosine between a face's points and its middle at which
/// [`near_terms`] reads it.
const NEAR: f64 = 0.98;

/// The least such cosine anywhere on a boundary whose samples are all
/// [`NEAR`] the middle: that far, with something to spare, can its arcs run on
/// past them. No sample stands on an arc's ends: the outermost lies a hundredth
/// of a quarter turn before them, and between two the arc bulges by less.
const REACH: f64 = 0.978;

/// Whether the samples of the face of solid angle `angle` left of `boundary`
/// can all lie [`NEAR`] its middle, decided without taking them: such a face
/// is no larger than the cap that [`REACH`]es about that middle, and no two of
/// its points lie farther apart than the cap's rim is wide.
fn may_be_near(boundary: &[Arc], angle: f64) -> bool {
    if angle > TAU * (1.0 - REACH) {
        return false;
    }
    let mut points = boundary
        .iter()
        .flat_map(|side| [side.point(0.0), side.point(0.5 * side.sweep)]);
    let Some(first) = points.next() else {
        return false;
    };
    points.all(|p| {
        let chord = p - first;
        chord.dot(chord) <= 4.0 * (1.0 - REACH * REACH)
    })
}

/// The middle of the boundary `samples` run along, where all of them lie
/// [`NEAR`] it and it is a small part of the sphere they bound.
///
/// The direction of their vector area would do too, but for a gap between two
/// edges, which turns it by the gap over the size of the part: as a mean, the
/// middle only moves by the gap, and that area still says which side is meant.
pub(super) fn near_middle(samples: &[(Vec3, Vec3)]) -> Option<Vec3> {
    let zero = Vec3::new(0.0, 0.0, 0.0);
    let (mean, area) = samples.iter().fold((zero, zero), |(mean, area), (n, w)| {
        (mean + *n * w.length(), area + *w)
    });
    let middle = mean.normalize().ok()?;
    (area.dot(middle) > 0.0 && samples.iter().all(|(n, _)| middle.dot(*n) > NEAR)).then_some(middle)
}

/// The terms of a face a small part of the sphere, read about its own middle.
///
/// [`patch_terms`] expands them about the sphere's centre, where a face of
/// size `δ` radii leaves differences of terms of order one: near the face its
/// second moments are of order `δ⁶` and less, and rounding buries them. Here
/// the face is a fan from its middle `m` to the boundary. In the azimuth `φ`
/// about `m` and the depth `ζ = 1 − m·n` below it the area element is
/// `dφ dζ`, with `dφ = m·(n × dn) / (ζ(2 − ζ))` on the boundary, so
///
/// `∫ f dS = ∮ m·(n × dn) / (2 − ζ) ∫₀¹ f(φ, ζt) dt`,
///
/// smooth in `√t`. Every sampled point is `m` plus a displacement exact
/// relative to `δ`, and `f` is the integrand the sampled rules take, about
/// the caller's reference. `middle` is the face's [`near_middle`].
pub(super) fn near_terms(
    sphere: &SphericalSurface,
    rule: IntegrationRule<'_>,
    middle: Vec3,
    samples: &[(Vec3, Vec3)],
) -> Accumulator {
    let radius = sphere.radius();
    let origin = Point3::new(0.0, 0.0, 0.0);
    let base = origin + ((sphere.center() - rule.reference) + middle * radius);
    let mut acc = Accumulator {
        moments: rule.moments,
        ..Accumulator::default()
    };
    for &(n, w) in samples {
        let off = n - middle;
        let depth = 0.5 * off.dot(off);
        let across = off + middle * depth;
        let weight = middle.dot(w) / (2.0 - depth) * radius * radius;
        for g in gauss_legendre_points(8) {
            // `t = s²` along the fan.
            let s = 0.5 * (g.x + 1.0);
            let below = depth * s * s;
            let d = across * (s * ((2.0 - below) / (2.0 - depth)).sqrt()) - middle * below;
            acc.add_normal_sample::<false>(
                base + d * radius,
                middle + d,
                1.0,
                weight * g.w * s,
                origin,
            );
        }
    }
    acc
}

/// A patch's terms about the caller's reference, from its solid angle, its
/// vector area and the unit-sphere integrals of [`boundary_moments`].
pub(super) fn patch_terms(
    sphere: &SphericalSurface,
    rule: IntegrationRule<'_>,
    area: f64,
    flux: Vec3,
    moments: &[[Vec3; 4]; 3],
) -> Accumulator {
    let radius = sphere.radius();
    let mut acc = Accumulator {
        area: area * radius * radius,
        ..Accumulator::default()
    };
    let offset = sphere.center() - rule.reference;
    acc.vol = radius.mul_add(acc.area, offset.dot(flux)) / 3.0;
    if rule.moments == MomentRequest::Full {
        let centroid = offset * acc.area + flux * radius;
        [acc.cx, acc.cy, acc.cz] = centroid.0;
        // Same divergence primitives as accumulate_normal, expanded
        // about the sphere centre: p_i = offset_i + R n_i.
        let first = |i: usize| {
            let [m1, m2, m3, _] = moments[i].map(|m| m.0[i]);
            let x = offset.0[i];
            (x * x * m1 + 2.0 * x * radius * m2 + radius * radius * m3) * radius * radius * 0.5
        };
        let second = |i: usize, j: usize| {
            let [_, m2, m3, m4] = moments[i].map(|m| m.0[j]);
            let x = offset.0[i];
            offset.0[j] * first(i)
                + (x * x * m2 + 2.0 * x * radius * m3 + radius * radius * m4) * radius.powi(3) * 0.5
        };
        [acc.mx, acc.my, acc.mz] = [0, 1, 2].map(first);
        [acc.qxx, acc.qyy, acc.qzz] = [0, 1, 2].map(|i| second(i, i) * (2.0 / 3.0));
        acc.qxy = second(0, 1);
        acc.qxz = second(0, 2);
        acc.qyz = second(1, 2);
    }
    acc
}

/// Solid angle on the unit sphere of the outer rim's cap less the cap
/// beyond `rim`, a complete circle whose cap lies in the outer cap, and the
/// height of `rim`'s lowest point along the outer axis above the outer rim.
/// That height must be no lower than the outer rim: a rim touching the outer
/// rim from inside (a cut whose circle passes through the pole and grazes
/// the equator) still bounds the difference of the two caps, so only a rim
/// certainly crossing out past the rims' rounding is declined.
fn cap_difference(outer: &Arc, rim: &Arc, roundoff: f64) -> Option<(f64, f64)> {
    let separation = outer.axis.cross(rim.axis).length();
    let alignment = -outer.axis.dot(rim.axis);
    if !outer.full()
        || !rim.full()
        || separation <= 64.0 * f64::EPSILON
        || -alignment >= -rim.height - 64.0 * roundoff
    {
        return None;
    }
    let clearance = -rim.height * alignment - rim.radial * separation - outer.height;
    if clearance < -64.0 * roundoff {
        return None;
    }
    // The two oriented caps overlap in the band. Subtract
    // the complementary cap from the smaller cap to avoid
    // subtracting nearly complete turns near either pole.
    let (small, large) = if outer.height >= rim.height {
        (outer, rim)
    } else {
        (rim, outer)
    };
    let width = if small.height > 0.0 {
        small.cap_height() - large.radial * large.radial / (1.0 - large.height)
    } else {
        -outer.height - rim.height
    };
    Some((TAU * width, clearance))
}

/// Unit-sphere integrals of n_i^k n for k = 0..3. For homogeneous f of
/// degree d, Δ_S f = Δ f − d(d+1) f. Integrate on the sphere patch and
/// replace Δ_S f by its boundary derivative in the outward conormal
/// dn × n. The remaining Euclidean Laplacian lowers the degree by two.
///
/// `samples` are points of the boundary with their negative outward
/// conormals, arc length included (see [`Arc::samples`]).
pub(super) fn boundary_moments(
    samples: impl Iterator<Item = (Vec3, Vec3)>,
    area: f64,
) -> [[Vec3; 4]; 3] {
    let mut m = conormal_sums(samples);
    // Δ(n_i^k n_j) = k(k−1) n_i^(k−2) n_j + 2k δ_ij n_i^(k−1).
    for (i, row) in m.iter_mut().enumerate() {
        row[0] = row[0] * 0.5;
        row[1].0[i] += 2.0 * area;
        row[1] = row[1] * (1.0 / 6.0);
        row[2].0[i] += 4.0 * row[0].0[i];
        row[2] = (row[2] + row[0] * 2.0) * (1.0 / 12.0);
        row[3].0[i] += 6.0 * row[1].0[i];
        row[3] = (row[3] + row[1] * 6.0) * (1.0 / 20.0);
    }
    m
}

/// The boundary integrals of [`boundary_moments`], before the Laplacians.
pub(super) fn conormal_sums(samples: impl Iterator<Item = (Vec3, Vec3)>) -> [[Vec3; 4]; 3] {
    let mut m = [[Vec3::new(0.0, 0.0, 0.0); 4]; 3];
    for (n, w) in samples {
        for (i, row) in m.iter_mut().enumerate() {
            let x = n.0[i];
            let d = n * w.0[i];
            row[0] += w;
            row[1] += w * x + d;
            row[2] += (w * x + d * 2.0) * x;
            row[3] += (w * x + d * 3.0) * (x * x);
        }
    }
    m
}
