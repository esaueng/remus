//! Intersections of complete analytic carriers and two-rim bands.

use remus_geometry::convert::circle_to_nurbs;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::surfaces::{ConicalSurface, CylindricalSurface, SphericalSurface, ToroidalSurface};
use remus_topology::edge::EdgeId;
use remus_topology::sphere_trim::circular_sphere_equator_partition;
use remus_topology::wire::OrientedEdge;

use super::{
    BOTH, Circle3D, Conic, Cut, EdgeCurve, Ellipse3D, Face, FaceId, FaceSurface, HashMap, Limits,
    OutlineArc, Point3, Result, Span, TAU, Tolerance, Topology, Vec3, curved, cylinder,
    dot_normal_point, side, torus_circles, unsupported,
};

impl Span {
    // The conics built below all turn about the cut normal.
    fn conic(curve: &Conic, from: f64, to: f64) -> Self {
        let (center, u, v, a, b) = match curve {
            Conic::Circle(c) => (c.center(), c.u_axis(), c.v_axis(), c.radius(), c.radius()),
            Conic::Ellipse(e) => (
                e.center(),
                e.u_axis(),
                e.v_axis(),
                e.semi_major(),
                e.semi_minor(),
            ),
        };
        let arc = OutlineArc {
            center,
            major: u * a,
            minor: v * b,
            u: u * (1.0 / a),
            v: v * (1.0 / b),
            from,
            to,
            turn: 1.0,
        };
        let start = arc.at(from);
        let end = if to - from >= TAU { start } else { arc.at(to) };
        Self {
            a: start,
            b: end,
            arc: Some(arc),
        }
    }
}

impl Cut {
    pub(super) fn sphere(
        &self,
        topo: &Topology,
        faces: &[FaceId],
        sphere: &SphericalSurface,
        limits: &mut Limits,
    ) -> Result<()> {
        let refuse = || unsupported("expected complementary spherical hemispheres");
        if faces.len() != 2 {
            return Err(refuse());
        }
        let mut shared = HashMap::new();
        for (i, &id) in faces.iter().enumerate() {
            let face = topo.face(id)?;
            let FaceSurface::Sphere(s) = face.surface() else {
                return Err(refuse());
            };
            let wire = topo.wire(face.outer_wire())?;
            if !face.inner_wires().is_empty()
                || !wire.is_closed()
                || s.center() != sphere.center()
                || s.radius().to_bits() != sphere.radius().to_bits()
                || !circular_sphere_equator_partition(
                    topo,
                    s,
                    wire.edges(),
                    Tolerance::new().linear,
                )
            {
                return Err(refuse());
            }
            for oe in wire.edges() {
                if i == 0 {
                    shared.insert(oe.edge(), oe.is_forward());
                } else if shared.remove(&oe.edge()) != Some(!oe.is_forward()) {
                    return Err(refuse());
                }
            }
        }
        if !shared.is_empty() {
            return Err(refuse());
        }
        let h = self.height(sphere.center());
        let r = sphere.radius();
        if h.abs() < r {
            let circle = Circle3D::new(
                sphere.center() - self.normal * h,
                self.normal,
                ((r - h.abs()) * (r + h.abs())).sqrt(),
            )?;
            limits.push(Span::conic(&Conic::Circle(circle), 0.0, TAU), BOTH);
        }
        Ok(())
    }

    pub(super) fn torus(
        &self,
        topo: &Topology,
        face: &Face,
        torus: &ToroidalSurface,
        limits: &mut Limits,
    ) -> Result<()> {
        let wire = topo.wire(face.outer_wire())?;
        let refuse = || unsupported("expected a complete ring torus on a symmetry plane");
        let [a, b, c, d] = wire.edges() else {
            return Err(refuse());
        };
        if !face.inner_wires().is_empty()
            || !wire.is_closed()
            || a.edge() == b.edge()
            || a.edge() != c.edge()
            || b.edge() != d.edge()
            || a.is_forward() == c.is_forward()
            || b.is_forward() == d.is_forward()
            || torus.major_radius() <= torus.minor_radius()
        {
            return Err(refuse());
        }
        let h = self.height(torus.center());
        let axis = torus.z_axis();
        let round = 32.0 * f64::EPSILON;
        if self.normal.cross(axis).length() <= round {
            if h.abs() >= torus.minor_radius() {
                return Ok(());
            }
        } else if self.normal.dot(axis).abs() > round || h.abs() > round * torus.major_radius() {
            return Err(refuse());
        }
        let circles = torus_circles(
            torus,
            self.normal,
            dot_normal_point(self.normal, self.origin),
        );
        if circles.len() != 2 {
            return Err(refuse());
        }
        for circle in &circles {
            limits.push(Span::conic(circle, 0.0, TAU), BOTH);
        }
        Ok(())
    }

    pub(super) fn cylinder(
        &self,
        topo: &Topology,
        face: &Face,
        cylinder: &CylindricalSurface,
        limits: &mut Limits,
    ) -> Result<()> {
        let tol = Tolerance::new();
        let band = cylinder::axial_band(topo, face, cylinder, tol)?;
        let (low, high) = (band.low, band.high);
        let axis = cylinder.axis();
        let base = cylinder.origin();
        let radius = cylinder.radius();
        let axial = self.normal.dot(axis);
        let offset = -self.height(base);
        if axial.abs() <= 32.0 * f64::EPSILON {
            // Resolve the two parallel rulings on the finite band only.
            if axial.abs() * low.abs().max(high.abs()) > tol.linear {
                return Err(unsupported("ill-conditioned near-axial cut"));
            }
            if offset.abs() < radius {
                let half = ((radius - offset.abs()) * (radius + offset.abs())).sqrt();
                let chord = axis.cross(self.normal).normalize()? * half;
                let center = base + self.normal * offset;
                for point in [center - chord, center + chord] {
                    limits.push(Span::line(point + axis * low, point + axis * high), BOTH);
                }
            }
            return Ok(());
        }
        let center = base + axis * (offset / axial);
        let major = axis - self.normal * axial;
        let curve = if major.length() <= 32.0 * f64::EPSILON {
            Conic::Circle(Circle3D::new(center, self.normal, radius)?)
        } else {
            Conic::Ellipse(Ellipse3D::new_with_ref(
                center,
                self.normal,
                radius / axial.abs(),
                radius,
                major,
            )?)
        };
        self.clip_band(&curve, base, axis, (low, high), (topo, face), limits)
    }

    pub(super) fn cone(
        &self,
        topo: &Topology,
        face: &Face,
        cone: &ConicalSurface,
        limits: &mut Limits,
    ) -> Result<()> {
        let (low, high) = cone_band(topo, face, cone)?;
        let apex = cone.apex();
        let axis = cone.axis();
        let h = self.height(apex);
        let axial = self.normal.dot(axis);
        if h.abs() <= 32.0 * f64::EPSILON * high {
            // Each generator is axis + radial / tan(angle) per axial unit.
            let x = self.normal.dot(cone.x_axis());
            let y = self.normal.dot(cone.y_axis());
            let c = -axial * cone.half_angle().tan();
            if c.abs() < x.hypot(y) {
                let half = (c / x.hypot(y)).acos();
                let phase = y.atan2(x);
                for t in [phase - half, phase + half] {
                    let (s, c) = t.sin_cos();
                    let generator = axis
                        + (cone.x_axis() * c + cone.y_axis() * s) * (1.0 / cone.half_angle().tan());
                    limits.push(
                        Span::line(apex + generator * low, apex + generator * high),
                        BOTH,
                    );
                }
            }
            return Ok(());
        }
        let curve = curved::cone_conic(
            cone,
            self.normal,
            dot_normal_point(self.normal, self.origin),
        )
        .ok_or_else(|| unsupported("unresolved or open conic section"))?;
        self.clip_band(&curve, apex, axis, (low, high), (topo, face), limits)
    }

    // A parallel cut sees two circular rims, or one rim and the apex.
    // Opposite signs cut the interior. A zero leaves the side of the
    // other rim, and equal strict signs miss the band altogether.
    fn rim_sides(&self, topo: &Topology, face: &Face, base: Point3, axis: Vec3) -> Result<u8> {
        // The difference of aligned unit normals bounds the sine of
        // their angle. A tiny tilt can still split a rim near a cap.
        let tilt = |n: Vec3| (self.normal - n).length().min((self.normal + n).length());
        let mut ends = [(base, 0.0); 2];
        let mut rims = ends.iter_mut();
        for oe in topo.wire(face.outer_wire())?.edges() {
            if let EdgeCurve::Circle(circle) = topo.edge(oe.edge())?.curve() {
                let reach = circle.radius() * tilt(axis).max(tilt(circle.normal()));
                *rims
                    .next()
                    .ok_or_else(|| unsupported("unexpected third rim"))? = (circle.center(), reach);
            }
        }
        let classify = |(center, reach): (Point3, f64)| {
            let h = self.height(center);
            if h.is_finite() && h.abs() > self.height_roundoff(center) + reach {
                return Ok(side(h));
            }
            // Cancellation in the dot product cannot certify coincidence.
            let delta = center - self.origin;
            if reach == 0.0
                && delta
                    .0
                    .into_iter()
                    .zip(self.normal.0)
                    .all(|(d, n)| d == 0.0 || n == 0.0)
            {
                Ok(0)
            } else {
                Err(unsupported("unresolved rim side"))
            }
        };
        match (classify(ends[0])?, classify(ends[1])?) {
            (0, 0) => Err(unsupported("unresolved band height")),
            (0, s) | (s, 0) => Ok(s),
            (a, b) if a == b => Ok(0),
            _ => Ok(BOTH),
        }
    }

    // Axial height on a conic is z + r cos(t-phase). Invert the two
    // rim inequalities on each monotone half-turn.
    fn clip_band(
        &self,
        curve: &Conic,
        base: Point3,
        axis: Vec3,
        (low, high): (f64, f64),
        (topo, face): (&Topology, &Face),
        limits: &mut Limits,
    ) -> Result<()> {
        let full = Span::conic(curve, 0.0, TAU);
        let arc = full
            .arc
            .as_ref()
            .ok_or_else(|| unsupported("missing conic"))?;
        let z = (arc.center - base).dot(axis);
        let (x, y) = (arc.major.dot(axis), arc.minor.dot(axis));
        let r = x.hypot(y);
        if !z.is_finite() || !r.is_finite() {
            return Err(unsupported("nonfinite band section"));
        }
        if r <= 32.0 * f64::EPSILON * arc.major.length() {
            // Projecting a fitted centre back onto the axis can erase
            // the last bit separating a section from a cap. Classify the
            // actual rim centres against the original cutting plane.
            let sides = self.rim_sides(topo, face, base, axis)?;
            limits.push(full, sides);
            return Ok(());
        }
        if z + r <= low || z - r >= high {
            return Ok(());
        }
        if z - r >= low && z + r <= high {
            limits.push(full, BOTH);
            return Ok(());
        }
        let phase = y.atan2(x);
        let a = ((high - z) / r).clamp(-1.0, 1.0).acos();
        let b = ((low - z) / r).clamp(-1.0, 1.0).acos();
        if a >= b {
            return Err(unsupported("unresolved band interval"));
        }
        // Merge adjacent intervals across an extremum, so the seam
        // cannot create a spurious short piece.
        if a == 0.0 {
            limits.push(Span::conic(curve, phase - b, phase + b), BOTH);
        } else if z - r >= low {
            limits.push(Span::conic(curve, phase + a, phase + TAU - a), BOTH);
        } else {
            limits.push(Span::conic(curve, phase + a, phase + b), BOTH);
            limits.push(Span::conic(curve, phase - b, phase - a), BOTH);
        }
        Ok(())
    }
}

// A pointed cone has one full circular rim and a doubled seam ending
// at the apex. A frustum has a second full rim at that seam's other end.
fn cone_band(topo: &Topology, face: &Face, cone: &ConicalSurface) -> Result<(f64, f64)> {
    let refuse = || unsupported("expected a complete conical band");
    let tol = Tolerance::new();
    let wire = topo.wire(face.outer_wire())?;
    if !face.inner_wires().is_empty() || !wire.is_closed() || !(3..=4).contains(&wire.edges().len())
    {
        return Err(refuse());
    }
    let mut rims = HashMap::new();
    let mut seams = Vec::new();
    for (i, oe) in wire.edges().iter().enumerate() {
        let edge = topo.edge(oe.edge())?;
        let next = wire.edges()[(i + 1) % wire.edges().len()];
        if oe.oriented_end(edge) != next.oriented_start(topo.edge(next.edge())?) {
            return Err(refuse());
        }
        let (a, b) = crate::authoritative_edge_domain(edge, "conical section trim")?;
        match edge.curve() {
            EdgeCurve::Circle(circle) => {
                let p = topo.vertex(edge.start())?.point();
                let z = (circle.center() - cone.apex()).dot(cone.axis());
                if edge.start() != edge.end()
                    || ((b - a).abs() - TAU).abs() > tol.angular
                    || (circle.evaluate(a) - p).length() > tol.linear
                    || (circle.evaluate(b) - p).length() > tol.linear
                    || circle.normal().cross(cone.axis()).length() > tol.angular
                    || (circle.center() - (cone.apex() + cone.axis() * z)).length() > tol.linear
                    || (circle.radius() * cone.half_angle().tan() - z).abs() > tol.linear
                    || !z.is_finite()
                    || z <= 0.0
                    || rims.insert(edge.start(), z).is_some()
                {
                    return Err(refuse());
                }
            }
            EdgeCurve::Line => seams.push(oe),
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return Err(refuse()),
        }
    }
    let [first, second] = seams.as_slice() else {
        return Err(refuse());
    };
    if first.edge() != second.edge() || first.is_forward() == second.is_forward() {
        return Err(refuse());
    }
    let seam = topo.edge(first.edge())?;
    let level = |v| -> Result<f64> {
        if let Some(&z) = rims.get(&v) {
            Ok(z)
        } else if rims.len() == 1 && (topo.vertex(v)?.point() - cone.apex()).length() <= tol.linear
        {
            Ok(0.0)
        } else {
            Err(refuse())
        }
    };
    let (a, b) = (level(seam.start())?, level(seam.end())?);
    if (a - b).abs() <= tol.linear {
        return Err(refuse());
    }
    Ok((a.min(b), a.max(b)))
}

// A complete loft shell owns the plane caps and every wall incident on a
// station. Handle them together: a shared rim belongs to both one-sided
// limits, but must occur just once in the section.
impl Cut {
    pub(super) fn loft_sections(&self, topo: &Topology, faces: &[FaceId]) -> Result<Limits> {
        let refuse = || unsupported("expected a complete circular loft");
        let mut caps = Vec::new();
        let mut walls = Vec::new();
        for &id in faces {
            remus_topology::validation::validate_face_loops(topo, id)?;
            let face = topo.face(id)?;
            match face.surface() {
                FaceSurface::Plane { normal, d } => caps.push((face, *normal, *d)),
                FaceSurface::Nurbs(surface) => walls.push((face, surface)),
                FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_) => return Err(refuse()),
            }
        }
        let [(_, axis, _), (_, opposite, _)] = caps.as_slice() else {
            return Err(refuse());
        };
        // The stored cap normal is the axis used for the control net.
        // Its sign cancels in the projection onto that axis.
        let axis = *axis;
        if axis != -*opposite
            || !axis.0.into_iter().all(f64::is_finite)
            || !self.loft_direction(axis)
        {
            return Err(unsupported("expected a cut parallel to both loft caps"));
        }

        // Record each use by edge identity. A cap contributes no transverse
        // trace; adjacent walls must leave the rim on opposite sides.
        let mut uses = std::collections::BTreeMap::<_, Vec<_>>::new();
        let mut cap_stations = HashMap::new();
        for (face, normal, d) in caps {
            // loft_through defines the cap by its outer circle. The projected
            // hole centres round independently but share that same station.
            let mut station = None;
            for id in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
                let wire = topo.wire(id)?;
                let [rim] = wire.edges() else {
                    return Err(refuse());
                };
                let c = loft_circle(topo, rim.edge())?;
                let center = c.center();
                let gap = dot_normal_point(normal, center) - d;
                if !wire.is_closed() || !gap.is_finite() || gap.abs() > Tolerance::new().linear {
                    return Err(refuse());
                }
                cap_stations.insert(rim.edge(), *station.get_or_insert(center));
                uses.entry(rim.edge())
                    .or_default()
                    .push((rim.is_forward(), 0));
            }
        }
        let height = |id, c: &Circle3D| {
            self.loft_height(cap_stations.get(&id).copied().unwrap_or_else(|| c.center()))
        };
        let mut limits = Limits::default();
        for (face, surface) in walls {
            let [start, end] = loft_band(topo, face, surface, axis)?;
            let a = loft_circle(topo, start.edge())?;
            let b = loft_circle(topo, end.edge())?;
            let delta = b.center() - a.center();
            let rise = delta.dot(self.normal);
            if !rise.is_finite() || rise.abs() <= Tolerance::new().linear {
                return Err(refuse());
            }
            for (rim, h) in [(start, rise), (end, -rise)] {
                uses.entry(rim.edge())
                    .or_default()
                    .push((rim.is_forward(), side(h)));
            }
            let ha = height(start.edge(), a)?;
            let hb = height(end.edge(), b)?;
            if ha == 0.0 || hb == 0.0 || side(ha) == side(hb) {
                continue;
            }
            // The common angular weights cancel from the axial coordinate.
            // The other coordinates and radius have Bernstein coefficients
            // (a,a,b,b), hence interpolate with the same cubic smoothstep.
            // Measure from the nearer end so a short remaining distance
            // cannot vanish in the subtraction from one.
            let (a, b, t) = if ha.abs() <= hb.abs() {
                (a, b, ha / (ha - hb))
            } else {
                (b, a, hb / (hb - ha))
            };
            let s = t * t * (3.0 - 2.0 * t);
            let blended = a.center() + (b.center() - a.center()) * s;
            let center = blended - self.normal * self.height(blended);
            let radius = a.radius() * (1.0 - s) + b.radius() * s;
            let circle = Circle3D::new(center, self.normal, radius)?;
            limits.push(Span::conic(&Conic::Circle(circle), 0.0, TAU), BOTH);
        }
        for (id, incident) in uses {
            let [(forward, first), (other, second)] = incident.as_slice() else {
                return Err(refuse());
            };
            if forward == other || first == second {
                return Err(refuse());
            }
            let c = loft_circle(topo, id)?;
            if height(id, c)? == 0.0 {
                let circle = Circle3D::new(c.center(), self.normal, c.radius())?;
                limits.push(
                    Span::conic(&Conic::Circle(circle), 0.0, TAU),
                    first | second,
                );
            }
        }
        Ok(limits)
    }

    // Even reversible floating-point scaling can hide a tilt through
    // a cap. Test collinearity before normalizing the supplied direction.
    fn loft_direction(&self, axis: Vec3) -> bool {
        let n = self.supplied_normal;
        remus_math::analytic_intersection::certified_on_axis(
            Point3::new(n.x(), n.y(), n.z()),
            Point3::new(0., 0., 0.),
            axis,
        )
    }

    // Only height ratios and signs are used. Keep the supplied normal's
    // scale throughout, including at the two ends of each band.
    fn loft_height(&self, center: Point3) -> Result<f64> {
        let round = center
            .0
            .into_iter()
            .zip(self.origin.0)
            .zip(self.normal.0)
            .map(|((c, o), n)| (c.abs() + o.abs()) * n.abs())
            .sum::<f64>()
            * (4.0 * f64::EPSILON);
        let refuse = || unsupported("unresolved loft station");
        if !round.is_finite() || round > Tolerance::new().linear {
            return Err(refuse());
        }

        self.plane_residual(center)
    }
}

fn loft_circle(topo: &Topology, rim: EdgeId) -> Result<&Circle3D> {
    let edge = topo.edge(rim)?;
    let refuse = || unsupported("expected a complete circular loft rim");
    let EdgeCurve::Circle(c) = edge.curve() else {
        return Err(refuse());
    };
    if !edge.is_closed()
        || edge.trim() != Some((0.0, TAU))
        || !c.radius().is_finite()
        || c.radius() <= Tolerance::new().linear
        || topo.vertex(edge.start())?.point() != c.evaluate(0.0)
    {
        return Err(refuse());
    }
    Ok(c)
}

// Reconstruct the entire tensor product from its boundary authority.
// Matching just the two rim rows would also accept a bulge or twist.
fn loft_band(
    topo: &Topology,
    face: &Face,
    surface: &NurbsSurface,
    axis: Vec3,
) -> Result<[OrientedEdge; 2]> {
    let refuse = || unsupported("unqualified cubic loft band");
    let wire = topo.wire(face.outer_wire())?;
    let [end, down, start, up] = wire.edges() else {
        return Err(refuse());
    };
    if !face.inner_wires().is_empty()
        || !wire.is_closed()
        || down.edge() != up.edge()
        || !up.is_forward()
        || down.is_forward()
        || !end.is_forward()
        || start.is_forward()
    {
        return Err(refuse());
    }
    let seam = topo.edge(up.edge())?;
    let EdgeCurve::NurbsCurve(rail) = seam.curve() else {
        return Err(refuse());
    };
    let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    if seam.start() != topo.edge(start.edge())?.start()
        || seam.end() != topo.edge(end.edge())?.start()
        || seam.is_closed()
        || seam.trim() != Some((0.0, 1.0))
        || rail.degree() != 3
        || rail.knots() != knots
        || rail.weights() != [1.0; 4]
        || surface.degree_u() != 3
        || surface.knots_u() != knots
        || surface.degree_v() != 2
        || surface.weights().len() != 4
    {
        return Err(refuse());
    }
    let a = loft_circle(topo, start.edge())?;
    let b = loft_circle(topo, end.edge())?;
    let normal = if a.normal().dot(axis) < 0.0 {
        -axis
    } else {
        axis
    };
    let frame = Circle3D::new(a.center(), normal, a.radius())?;
    for c in [a, b] {
        if c.normal() != frame.normal()
            || c.u_axis() != frame.u_axis()
            || c.v_axis() != frame.v_axis()
        {
            return Err(refuse());
        }
    }
    let first = circle_to_nurbs(a, 0.0, TAU)?;
    let last = circle_to_nurbs(b, 0.0, TAU)?;
    let [p, q, r, s] = surface.control_points() else {
        return Err(refuse());
    };
    if surface.knots_v() != first.knots()
        || surface.weights().iter().any(|row| row != first.weights())
        || p != first.control_points()
        || s != last.control_points()
        || q.len() != p.len()
        || r.len() != p.len()
    {
        return Err(refuse());
    }
    let step = axis * ((s[0] - p[0]).dot(axis) / 3.0);
    if !step.length().is_finite()
        || step.length() <= Tolerance::new().linear / 3.0
        || rail.control_points() != [p[0], q[0], r[0], s[0]]
        || (0..p.len()).any(|j| q[j] != p[j] + step || r[j] != s[j] - step)
    {
        return Err(refuse());
    }
    Ok([*start, *end])
}
