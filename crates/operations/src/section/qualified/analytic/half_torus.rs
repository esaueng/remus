//! A ring cut in half by a plane through its axis or equator. Qualify the
//! whole shell: the two circular rims alone do not say which half remains.

use std::f64::consts::{FRAC_PI_2, PI};

use remus_math::surfaces::ToroidalSurface;
use remus_topology::wire::OrientedEdge;

use super::super::{
    BodyClass, Boundary, Circle3D, CompactSort, Conic, Cut, EdgeCurve, Face, FaceSurface,
    MAX_CHORD_SEGMENTS, Point3, Result, SolidId, Span, TAU, Tolerance, Topology, Vec3,
    dot_normal_point, unsupported,
};

fn refuse() -> crate::OperationsError {
    unsupported("unresolved capped torus section")
}

struct Half<'a> {
    torus: &'a ToroidalSurface,
    inward: Vec3,
    equatorial: bool,
    exact_cap: bool,
    error: f64,
}

impl Cut {
    pub(in super::super) fn half_torus(
        &self,
        topo: &Topology,
        solid: SolidId,
    ) -> Result<Option<Section>> {
        let body = topo.solid(solid)?;
        let shell = topo.shell(body.outer_shell())?;
        let faces = shell.faces();
        if !body.inner_shells().is_empty()
            || shell.body_class() != BodyClass::Solid
            || !(2..=3).contains(&faces.len())
        {
            return Ok(None);
        }
        let mut wall = None;
        let mut caps = Vec::new();
        for &id in faces {
            let face = topo.face(id)?;
            match face.surface() {
                FaceSurface::Torus(t) if wall.is_none() => wall = Some((face, t)),
                FaceSurface::Plane { normal, d } => caps.push((face, *normal, *d)),
                FaceSurface::Torus(_)
                | FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Nurbs(_) => return Ok(None),
            }
        }
        let Some((face, torus)) = wall else {
            return Ok(None);
        };
        // Preserve the ordinary shell's certified miss, even for
        // trimmed tori outside the two cap layouts we can read.
        let d = dot_normal_point(self.normal, self.origin);
        let (low, high) =
            crate::measure::cavity_plane_range(topo, body.outer_shell(), self.normal, d)?;
        if low > 0. || high < 0. {
            return Ok(None);
        }
        crate::preflight_face_edge_domains(topo, faces, "solid section")?;
        for &id in faces {
            remus_topology::validation::validate_face_loops(topo, id)?;
        }
        Half::read(topo, face, torus, &caps)?
            .section(self)
            .map(Some)
    }
}

impl<'a> Half<'a> {
    fn read(
        topo: &Topology,
        wall: &Face,
        torus: &'a ToroidalSurface,
        caps: &[(&Face, Vec3, f64)],
    ) -> Result<Self> {
        let (big, r, z, o) = (
            torus.major_radius(),
            torus.minor_radius(),
            torus.z_axis(),
            torus.center(),
        );
        let error = 128. * f64::EPSILON * (big + o.0.into_iter().map(f64::abs).fold(0., f64::max));
        let tol = Tolerance::new().linear;
        if !o.0.into_iter().chain(z.0).all(f64::is_finite)
            || (z.length() - 1.).abs() > 32. * f64::EPSILON
            || wall.is_reversed()
            || !(r > tol && big - r > tol && error <= tol && error < r * 1e-9)
        {
            return Err(refuse());
        }
        let equatorial = caps.len() == 1;
        let mut exact_cap = true;
        let mut rims = Vec::new();
        let mut inward = None;
        for &(cap, normal, d) in caps {
            let keep = if cap.is_reversed() { normal } else { -normal };
            if !d.is_finite()
                || (dot_normal_point(normal, o) - d).abs() > error
                || !keep.0.into_iter().all(f64::is_finite)
                || (keep.length() - 1.).abs() > 32. * f64::EPSILON
                || inward.is_some_and(|n: Vec3| (n - keep).length() * big > error)
                || cap.inner_wires().len() != usize::from(equatorial)
            {
                return Err(refuse());
            }
            exact_cap &= through_center(normal, o, d) && inward.is_none_or(|n| n == keep);
            inward = Some(keep);
            for (i, w) in std::iter::once(cap.outer_wire())
                .chain(cap.inner_wires().iter().copied())
                .enumerate()
            {
                let wire = topo.wire(w)?;
                let [oe] = wire.edges() else {
                    return Err(refuse());
                };
                let (c, turn) = circle(topo, *oe, error)?;
                let edge = topo.edge(oe.edge())?;
                let sense = if i == 0 { 1. } else { -1. };
                if !wire.is_closed()
                    || !edge.is_closed()
                    || (turn.abs() - TAU).abs() > 32. * f64::EPSILON
                    || (c.normal() * turn.signum() - normal * sense).length() * big > error
                {
                    return Err(refuse());
                }
                let delta = c.center() - o;
                if equatorial {
                    exact_cap &= (keep == z || keep == -z)
                        && c.center() == o
                        && (c.normal() == z || c.normal() == -z);
                    if keep.cross(z).length() * big > error
                        || delta.length() > error
                        || (c.radius() - big - sense * r).abs() > error
                    {
                        return Err(refuse());
                    }
                } else if keep.dot(z).abs() * big > error
                    || delta.dot(z).abs() > error
                    || delta.dot(keep).abs() > error
                    || (delta.length() - big).abs() > error
                    || (c.radius() - r).abs() > error
                {
                    return Err(refuse());
                }
                rims.push((oe.edge(), oe.is_forward() == cap.is_reversed(), delta));
            }
        }
        let [a, b] = rims.as_slice() else {
            return Err(refuse());
        };
        if a.0 == b.0 || (a.2 + b.2).length() > error {
            return Err(refuse());
        }
        let half = Self {
            torus,
            inward: inward.ok_or_else(refuse)?,
            equatorial,
            exact_cap,
            error,
        };
        let usage = |oe: OrientedEdge| (oe.edge(), oe.is_forward());
        let (first, second) = ((a.0, a.1), (b.0, b.1));
        let outer = topo.wire(wall.outer_wire())?;
        if !outer.is_closed() {
            return Err(refuse());
        }
        if equatorial {
            if !wall.inner_wires().is_empty() {
                return Err(refuse());
            }
            let edges = outer.edges();
            let n = edges.len();
            let start = edges
                .iter()
                .position(|&oe| usage(oe) == first)
                .ok_or_else(refuse)?;
            let at = |i| edges[(start + i) % n];
            if n < 4 || n % 2 != 0 || usage(at(n / 2)) != second {
                return Err(refuse());
            }
            // The doubled seam must traverse one half of a single tube
            // meridian, with no reversals or visits to the discarded side.
            let mut turn = 0.;
            let mut vertex = topo.edge(first.0)?.start();
            let radial = (topo.vertex(vertex)?.point() - o).normalize()?;
            for i in 1..n / 2 {
                let oe = at(i);
                let edge = topo.edge(oe.edge())?;
                let (c, span) = circle(topo, oe, error)?;
                if oe.edge() != at(n - i).edge()
                    || oe.is_forward() == at(n - i).is_forward()
                    || oe.oriented_start(edge) != vertex
                    || edge.is_closed()
                    || (c.center() - (o + radial * big)).length() > error
                    || (c.radius() - r).abs() > error
                    || (c.normal() * span.signum() - radial.cross(half.inward)).length() * r > error
                {
                    return Err(refuse());
                }
                turn += span.abs();
                vertex = oe.oriented_end(edge);
            }
            if vertex != topo.edge(second.0)?.start() || (turn - PI).abs() * r > error {
                return Err(refuse());
            }
        } else {
            let [inner] = wall.inner_wires() else {
                return Err(refuse());
            };
            let inner = topo.wire(*inner)?;
            let ([p], [q]) = (outer.edges(), inner.edges()) else {
                return Err(refuse());
            };
            if !inner.is_closed()
                || !(usage(*p) == first && usage(*q) == second
                    || usage(*p) == second && usage(*q) == first)
            {
                return Err(refuse());
            }
        }
        Ok(half)
    }
}

// A near-parallel cut within the cap's roundoff band can gain or lose
// an entire face. Only certify n·o = d when every product and addition
// is exact. The exponent floor keeps the FMA remainder representable.
fn through_center(normal: Vec3, center: Point3, d: f64) -> bool {
    let mut sum = 0.;
    for (n, x) in normal.0.into_iter().zip(center.0) {
        if n == 0. || x == 0. {
            continue;
        }
        let term = n * x;
        if term.abs() < 2_f64.powi(-960) || n.mul_add(x, -term) != 0. {
            return false;
        }
        let next = sum + term;
        let b = next - sum;
        if (sum - (next - b)) + (term - b) != 0. {
            return false;
        }
        sum = next;
    }
    sum - d == 0.
}

fn circle(topo: &Topology, oe: OrientedEdge, error: f64) -> Result<(&Circle3D, f64)> {
    let edge = topo.edge(oe.edge())?;
    let EdgeCurve::Circle(c) = edge.curve() else {
        return Err(refuse());
    };
    let (a, b) = crate::authoritative_edge_domain(edge, "torus section trim")?;
    if !((c.evaluate(a) - topo.vertex(edge.start())?.point()).length() <= error
        && (c.evaluate(b) - topo.vertex(edge.end())?.point()).length() <= error)
    {
        return Err(refuse());
    }
    Ok((c, if oe.is_forward() { b - a } else { a - b }))
}

pub(in super::super) struct Section {
    boundary: Boundary,
    value: f64,
    quartic: Option<(Chart, Vec<Arc>)>,
}

impl Section {
    pub(in super::super) fn area(&self) -> Result<f64> {
        if self.value.is_finite() && (self.value > 0. || self.boundary.spans.is_empty()) {
            Ok(self.value)
        } else {
            Err(refuse())
        }
    }

    pub(in super::super) fn sample(&self, tolerance: f64) -> Result<Vec<Vec<Point3>>> {
        let mut pieces = self.boundary.sample(tolerance)?;
        if let Some((chart, arcs)) = &self.quartic {
            for (piece, arc) in pieces.iter_mut().zip(arcs) {
                let end = piece.pop().ok_or_else(refuse)?;
                chart.subdivide(arc, piece, end, tolerance, 0)?;
            }
        }
        Ok(pieces)
    }
}

impl Half<'_> {
    fn section(&self, cut: &Cut) -> Result<Section> {
        let t = self.torus;
        let (big, r, z, o) = (t.major_radius(), t.minor_radius(), t.z_axis(), t.center());
        let n = cut.normal;
        let h = -cut.planar_height(o)?;
        let s = z.cross(n).length();
        let c = z.dot(n);
        let round = 32. * f64::EPSILON;
        let mut spans = Vec::new();
        let mut value = 0.;
        let mut circle = |center, radius, half: bool| -> Result<Span> {
            let (curve, a, b) = if half {
                (
                    Circle3D::new_with_ref(center, n, radius, self.inward)?,
                    -FRAC_PI_2,
                    FRAC_PI_2,
                )
            } else {
                (Circle3D::new(center, n, radius)?, 0., TAU)
            };
            let span = Span::conic(&Conic::Circle(curve), a, b);
            spans.push(span.clone());
            Ok(span)
        };
        if !h.is_finite() || cut.height_roundoff(o) > Tolerance::new().linear {
            return Err(refuse());
        }
        if s <= round {
            // The cap fit allows one error of offset and error/R of
            // tilt over a radius below 2R. Reserve one more error for
            // the cut's tilt and rounding before deciding its side.
            let near_cap = self.equatorial && h.abs() <= 4. * self.error;
            if (near_cap && !self.exact_cap)
                || ((near_cap || (r - h.abs()).abs() <= self.error) && !cut.exactly_parallel(z))
            {
                return Err(refuse());
            }
            if h.abs() < r && (!self.equatorial || h * n.dot(self.inward) >= 0.) {
                let width = ((r - h.abs()) * (r + h.abs())).sqrt();
                if width <= Tolerance::new().linear {
                    return Err(refuse());
                }
                let center = o + n * h;
                let outer = circle(center, big + width, !self.equatorial)?;
                let inner = circle(center, big - width, !self.equatorial)?;
                value = 4. * PI * big * width;
                if !self.equatorial {
                    spans.extend([Span::line(outer.a, inner.a), Span::line(outer.b, inner.b)]);
                    value *= 0.5;
                }
            }
        } else if c.abs() <= round && h == 0. {
            let radial = z.cross(n).normalize()?;
            let side = radial.dot(self.inward);
            if self.equatorial {
                let a = circle(o + radial * big, r, true)?;
                let b = circle(o - radial * big, r, true)?;
                spans.extend([Span::line(a.a, a.b), Span::line(b.a, b.b)]);
            } else if side.abs() <= round {
                if !self.exact_cap || !cut.exactly_parallel(self.inward) {
                    return Err(refuse());
                }
                circle(o + radial * big, r, false)?;
                circle(o - radial * big, r, false)?;
                value = PI * r * r;
            } else {
                // The apparent meridian must clear both disc rims.
                // Near a cap even rounding-level tilt can split a disc.
                if big * side.abs() <= r * self.inward.cross(n).length() + self.error {
                    return Err(refuse());
                }
                circle(o + radial * (side.signum() * big), r, false)?;
            }
            value += PI * r * r;
        } else {
            return self.oblique(cut, s, c, h);
        }
        Ok(Section {
            boundary: Boundary::new(spans)?,
            value,
            quartic: None,
        })
    }
}

// x along the cut normal's equatorial projection, y perpendicular.
// At tube angle v, z=r sin(v), x=(h-c z)/s and
// y²=(R+r cos(v))²-x². Each sign of y gives one branch.
struct Chart {
    origin: Point3,
    x: Vec3,
    y: Vec3,
    z: Vec3,
    big: f64,
    r: f64,
    s: f64,
    c: f64,
    h: f64,
    error: f64,
}

#[derive(Clone, Copy)]
struct Event {
    fold: bool,
    v: f64,
    point: Point3,
}

struct Arc {
    a: Event,
    b: Event,
    sign: f64,
}

impl Chart {
    fn coordinates(&self, v: f64) -> (f64, f64, f64) {
        let (sin, cos) = v.sin_cos();
        let z = self.r * sin;
        let x = (self.h - self.c * z) / self.s;
        let rho = self.big + self.r * cos;
        (x, z, (rho - x) * (rho + x))
    }
    fn at(&self, v: f64, sign: f64) -> Point3 {
        let (x, z, q) = self.coordinates(v);
        self.origin + self.x * x + self.z * z + self.y * (sign * q.sqrt())
    }
}

impl Half<'_> {
    fn oblique(&self, cut: &Cut, s: f64, c: f64, h: f64) -> Result<Section> {
        let t = self.torus;
        let (big, r, z, origin) = (t.major_radius(), t.minor_radius(), t.z_axis(), t.center());
        let n = cut.normal;
        let y = z.cross(n).normalize()?;
        let x = y.cross(z);
        let error = (self.error + cut.height_roundoff(origin)) / s;
        if !error.is_finite() || error > Tolerance::new().linear || error > 1e-9 * r {
            return Err(refuse());
        }
        let chart = Chart {
            origin,
            x,
            y,
            z,
            big,
            r,
            s,
            c,
            h,
            error,
        };
        let mut events = [Vec::new(), Vec::new()];
        // The two factors of y² vanish on the two meridians ±x.
        // Solve each sinusoid exactly; a double root could be a node.
        for side in [-1., 1.] {
            let offset = h - side * big * s;
            if (offset.abs() - r).abs() <= error {
                return Err(refuse());
            }
            if offset.abs() > r {
                continue;
            }
            let phase = c.atan2(side * s);
            let angle = (offset / r).acos();
            for v in [phase - angle, phase + angle] {
                let (u, w, _) = chart.coordinates(v);
                let event = Event {
                    fold: true,
                    v: v.rem_euclid(TAU),
                    point: origin + x * u + z * w,
                };
                for list in &mut events {
                    list.push(event);
                }
            }
        }

        // Intersect the cutting plane with each complete cap rim.
        // Ordered along n × outward, successive pairs bound material.
        let mut hits = Vec::new();
        let along = self.inward.cross(n);
        let reach = along.length();
        let direction = if reach * big <= error {
            // Parallel and separated from the cap: both rims miss.
            if h.abs() <= (big + r) * reach + error {
                return Err(refuse());
            }
            y
        } else {
            along.normalize()?
        };
        let toward = direction.cross(self.inward);
        // When the cap itself is y=0 each fold is precisely one
        // cap crossing. Use that event once on the retained branch.
        if !self.equatorial && (self.inward == y || self.inward == -y) {
            hits.extend(events[0].iter().map(|event| event.point));
        } else {
            let radial = z.cross(self.inward);
            for side in [-1., 1.] {
                let (center, radius) = if self.equatorial {
                    (origin, big + side * r)
                } else {
                    (origin + radial * (side * big), r)
                };
                let gap = h - (center - origin).dot(n);
                if (gap.abs() - reach * radius).abs() <= error {
                    return Err(refuse());
                }
                if gap.abs() > reach * radius {
                    continue;
                }
                let offset = gap / reach;
                let half = ((radius - offset.abs()) * (radius + offset.abs())).sqrt();
                for end in [-half, half] {
                    let point = center + toward * offset + direction * end;
                    let delta = point - origin;
                    let ordinate = delta.dot(y);
                    if ordinate.abs() <= error {
                        return Err(refuse());
                    }
                    let v = delta
                        .dot(z)
                        .atan2(delta.dot(x).hypot(ordinate) - big)
                        .rem_euclid(TAU);
                    events[usize::from(ordinate > 0.)].push(Event {
                        fold: false,
                        v,
                        point,
                    });
                    hits.push(point);
                }
            }
        }
        hits.compact_sort_by(|a, b| {
            ((*a - origin).dot(direction)).total_cmp(&(*b - origin).dot(direction))
        });
        let mut arcs = Vec::new();
        let mut spans = Vec::new();
        let mut value = 0.;
        for (mut list, sign) in events.into_iter().zip([-1., 1.]) {
            // A whole branch with no events still needs two distinct
            // endpoints for the ordinary section join checks.
            if list.is_empty() {
                for v in [0., PI] {
                    list.push(Event {
                        fold: false,
                        v,
                        point: chart.at(v, sign),
                    });
                }
            }
            list.compact_sort_by(|a, b| a.v.total_cmp(&b.v));
            list.push(Event {
                v: list[0].v + TAU,
                ..list[0]
            });
            for pair in list.windows(2) {
                let (a, b) = (pair[0], pair[1]);
                let mid = a.v.midpoint(b.v);
                let (_, _, q) = chart.coordinates(mid);
                if (b.v - a.v) * r <= error || !q.is_finite() || q.abs() <= error * big {
                    return Err(refuse());
                }
                if q < 0. {
                    continue;
                }
                let depth = (chart.at(mid, sign) - origin).dot(self.inward);
                if !depth.is_finite() || depth.abs() <= error {
                    return Err(refuse());
                }
                if depth < 0. {
                    continue;
                }
                // Green's integral of y dz/s: increasing v on the
                // positive branch, decreasing on the negative branch.
                value += chart.integrate(a.v, b.v, 0., PI, 0)?;
                spans.push(Span::line(a.point, b.point));
                arcs.push(Arc { a, b, sign });
            }
        }
        for pair in hits.chunks_exact(2) {
            let (a, b) = (pair[0], pair[1]);
            value += ((a - origin).dot(y) + (b - origin).dot(y)) * 0.5 * (b - a).dot(z) / s;
            spans.push(Span::line(a, b));
        }
        let boundary = Boundary::new(spans)?;
        if !value.is_finite() || (!boundary.spans.is_empty() && value <= error * big) {
            return Err(refuse());
        }
        Ok(Section {
            boundary,
            value,
            quartic: Some((chart, arcs)),
        })
    }
}

impl Chart {
    // v = a + (b-a) sin²(u/2) removes the square-root endpoint
    // singularities. Require agreement of the embedded Gauss rule.
    fn integrate(&self, a: f64, b: f64, lo: f64, hi: f64, depth: u8) -> Result<f64> {
        let rule = remus_math::quadrature::gauss_kronrod_points(12);
        let mid = lo.midpoint(hi);
        let width = (hi - lo) * 0.5;
        let mut fine = 0.;
        let mut coarse = 0.;
        for (i, node) in rule.kronrod.iter().enumerate() {
            let u = mid + width * node.x;
            let v = a + (b - a) * (u * 0.5).sin().powi(2);
            let (_, _, q) = self.coordinates(v);
            if q < 0. || !q.is_finite() {
                return Err(refuse());
            }
            let f = q.sqrt() * self.r * v.cos() / self.s * (b - a) * 0.5 * u.sin() * width;
            fine += node.w * f;
            if i % 2 == 1 {
                coarse += rule.gauss[i / 2].w * f;
            }
        }
        if (fine - coarse).abs() <= 1e-13 * self.r * self.big * width {
            return Ok(fine);
        }
        if depth >= 12 {
            return Err(refuse());
        }
        Ok(self.integrate(a, b, lo, mid, depth + 1)? + self.integrate(a, b, mid, hi, depth + 1)?)
    }

    fn subdivide(
        &self,
        arc: &Arc,
        points: &mut Vec<Point3>,
        end: Point3,
        tolerance: f64,
        depth: u8,
    ) -> Result<()> {
        if points.len() > MAX_CHORD_SEGMENTS || depth > 56 || tolerance <= self.error {
            return Err(unsupported(
                "torus section exceeds chord or precision budget",
            ));
        }
        let Arc { a, b, sign } = *arc;
        let step = b.v - a.v;
        let linear = self.r * step * step / (8. * self.s);
        // Linear interpolation of q=y² differs from the squared
        // interpolated y by at most (y1-y0)²/4. Add the interpolation
        // remainder from |q''| ≤ 2(r²+(R+r)r)(1+1/s²), then take the
        // smaller of the square-root and difference-of-squares bounds.
        let curvature = 2. * self.r * (self.big + 2. * self.r) * (1. + 1. / self.s.powi(2));
        let ya = (a.point - self.origin).dot(self.y).abs();
        let yb = (b.point - self.origin).dot(self.y).abs();
        // Include the endpoint residuals (the cap and the fold use
        // independent constructions), and rounding before taking sqrt.
        let residual = |event: Event, y: f64| (self.coordinates(event.v).2 - y * y).abs();
        let uncertainty = residual(a, ya).max(residual(b, yb)) + self.error * self.big;
        let delta = curvature * step * step / 8. + (ya - yb).powi(2) * 0.25 + uncertainty;
        let lateral = delta.sqrt().min(delta / ya.min(yb));
        if linear.hypot(lateral) + self.error <= tolerance {
            points.push(end);
            return Ok(());
        }

        // Near a regular fold, interpolate in |y| instead. On the
        // interval extended by one step at each end, |x| <= (|h|+r)/s.
        // Thus |q''| <= bound everywhere there. Its secant slope on
        // [a,b] differs from q' by at most 1.5 steps times that bound
        // (the average distance to [a,b] from either far end).
        let bound =
            2. * self.r * (self.big + 2. * self.r + (self.h.abs() + 2. * self.r) / self.s.powi(2));
        let slope = ((ya * ya - yb * yb).abs() - 2. * uncertainty) / step - 1.5 * bound * step;
        if slope > 0. && uncertainty < slope * step {
            // q is monotone and a fold's true zero lies in the extension.
            // Its ordinate is exactly zero. Elsewhere charge the endpoint
            // uncertainty by difference of squares as before.
            let ordinate_error = |event: Event, y: f64| {
                if event.fold {
                    y
                } else if y * y > uncertainty {
                    uncertainty / y
                } else {
                    f64::INFINITY
                }
            };
            let dy = ordinate_error(a, ya).max(ordinate_error(b, yb));
            // For the linear interpolation of the true ordinates, bound
            // its square minus q at the linearly interpolated angle. The
            // inverse slope turns this into angular error, and (x,z) has
            // speed at most r/s. No square root of a fixed roundoff term.
            let dq =
                bound * step * step / 8. + ((ya - yb).abs() + 2. * dy).powi(2) * 0.25 + uncertainty;
            let along = linear + self.r / self.s * (dq / slope);
            // A cap endpoint may have been constructed independently
            // of the chart. Charge the actual endpoint displacement.
            let displacement = |event: Event, y: f64| {
                let (x, z, _) = self.coordinates(event.v);
                let fitted = self.origin + self.x * x + self.z * z + self.y * (sign * y);
                (event.point - fitted).length()
            };
            let shift = displacement(a, ya).max(displacement(b, yb));
            if along.hypot(dy) + shift + self.error <= tolerance {
                points.push(end);
                return Ok(());
            }
        }
        let v = a.v.midpoint(b.v);
        let point = self.at(v, sign);
        if !point.0.into_iter().all(f64::is_finite) {
            return Err(refuse());
        }
        let m = Event {
            fold: false,
            v,
            point,
        };
        self.subdivide(&Arc { a, b: m, sign }, points, point, tolerance, depth + 1)?;
        self.subdivide(&Arc { a: m, b, sign }, points, end, tolerance, depth + 1)
    }
}
