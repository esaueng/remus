//! A ring cut in half by a plane through its axis or equator, or a horn
//! torus swept part of a turn between two disc caps. Qualify the whole
//! shell: the two circular rims alone do not say which part remains.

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
        if let Some(wedge) = Wedge::read(topo, face, torus, &caps)? {
            return wedge.section(self).map(Some);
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
    // The first boundary span, when it is a horn's polar arc.
    pole: Option<Pole>,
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
        if let Some(pole) = &self.pole {
            let piece = pieces.first_mut().ok_or_else(refuse)?;
            let end = piece.pop().ok_or_else(refuse)?;
            pole.subdivide(0., pole.span, piece, end, tolerance, 0)?;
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
            pole: None,
        })
    }
}

// x along the cut normal's equatorial projection, y perpendicular.
// At tube angle v, z=r sin(v), x=(h-c z)/s and
// y²=(R+r cos(v))²-x². Each sign of y gives one branch.
pub(in super::super) struct Chart {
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
pub(in super::super) struct Event {
    pub fold: bool,
    pub v: f64,
    pub point: Point3,
}

#[derive(Clone, Copy)]
pub(in super::super) struct Arc {
    pub a: Event,
    pub b: Event,
    pub sign: f64,
}

impl Chart {
    pub(in super::super) fn coordinates(&self, v: f64) -> (f64, f64, f64) {
        let (sin, cos) = v.sin_cos();
        let z = self.r * sin;
        let x = (self.h - self.c * z) / self.s;
        let rho = self.big + self.r * cos;
        (x, z, (rho - x) * (rho + x))
    }
    pub(in super::super) fn at(&self, v: f64, sign: f64) -> Point3 {
        let (x, z, q) = self.coordinates(v);
        self.origin + self.x * x + self.z * z + self.y * (sign * q.sqrt())
    }
}

impl Chart {
    // `budget` is the error in the cut's height at the torus centre, and
    // `limit` the largest error along the cut's trace, over the tube radius.
    #[allow(clippy::too_many_arguments)]
    pub(in super::super) fn new(
        origin: Point3,
        z: Vec3,
        n: Vec3,
        big: f64,
        r: f64,
        s: f64,
        c: f64,
        h: f64,
        budget: f64,
        limit: f64,
    ) -> Result<Self> {
        let y = z.cross(n).normalize()?;
        let x = y.cross(z);
        let error = budget / s;
        if !error.is_finite() || error > Tolerance::new().linear || error > limit * r {
            return Err(refuse());
        }
        Ok(Self {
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
        })
    }

    // The two factors of y² vanish on the two meridians ±x.
    // Solve each sinusoid exactly; a double root could be a node.
    pub(in super::super) fn folds(&self) -> Result<[Vec<Event>; 2]> {
        let mut events = [Vec::new(), Vec::new()];
        for side in [-1., 1.] {
            let offset = self.h - side * self.big * self.s;
            if (offset.abs() - self.r).abs() <= self.error {
                return Err(refuse());
            }
            if offset.abs() > self.r {
                continue;
            }
            let phase = self.c.atan2(side * self.s);
            let angle = (offset / self.r).acos();
            for v in [phase - angle, phase + angle] {
                let (u, w, _) = self.coordinates(v);
                let event = Event {
                    fold: true,
                    v: v.rem_euclid(TAU),
                    point: self.origin + self.x * u + self.z * w,
                };
                for list in &mut events {
                    list.push(event);
                }
            }
        }
        Ok(events)
    }

    // The tube angle of a point on the section and its ordinate `y`.
    pub(in super::super) fn locate(&self, p: Point3) -> (f64, f64) {
        let d = p - self.origin;
        let y = d.dot(self.y);
        let v = d.dot(self.z).atan2(d.dot(self.x).hypot(y) - self.big);
        (v.rem_euclid(TAU), y)
    }

    // The section's direction at tube angle `v`, as `v` increases.
    pub(in super::super) fn direction(&self, v: f64, sign: f64) -> Vec3 {
        let (sin, cos) = v.sin_cos();
        let (x, _, q) = self.coordinates(v);
        let dz = self.r * cos;
        let dx = -self.c * dz / self.s;
        let dq = -2. * ((self.big + self.r * cos) * self.r * sin + x * dx);
        self.x * dx + self.z * dz + self.y * (sign * dq / (2. * q.sqrt()))
    }

    // The area between an arc run with `v` increasing and its chord,
    // counter-clockwise about the cut normal positive: Green's y dw with
    // w the in-plane coordinate across y, whose rate is dz/s. With it, how far
    // the embedded rules of the quadrature part.
    pub(in super::super) fn chord_area(&self, arc: &Arc) -> Result<(f64, f64)> {
        let across = self.z * self.s - self.x * self.c;
        let [(ya, wa), (yb, wb)] = [arc.a.point, arc.b.point].map(|p| {
            let d = p - self.origin;
            (d.dot(self.y), d.dot(across))
        });
        let (run, spread) = self.integrate_spread(arc.a.v, arc.b.v, 0., PI, 0)?;
        Ok((arc.sign * run + 0.5 * (ya + yb) * (wa - wb), spread))
    }

    // The tube angles where the cut's distance from the torus, along the
    // meridians it is symmetric about, is stationary. It can only touch the
    // torus there, and runs flattest to it there or at a fold.
    pub(in super::super) fn flats(&self) -> [f64; 4] {
        let (out, back) = (self.c.atan2(self.s), self.c.atan2(-self.s));
        [out, out + PI, back, back + PI].map(|v| v.rem_euclid(TAU))
    }

    pub(in super::super) fn tube(&self) -> f64 {
        self.r
    }

    // More than the length of any one arc of the section.
    pub(in super::super) fn extent(&self) -> f64 {
        TAU * (self.big + self.r)
    }

    // Where the cut crosses a circle of the torus lying in a plane
    // through the axis: `direction` runs along the cut's trace in that
    // plane, `toward` across it, and `reach` is the sine between them.
    // Each crossing is an event on the branch its ordinate selects.
    #[allow(clippy::too_many_arguments)]
    fn crossings(
        &self,
        n: Vec3,
        center: Point3,
        radius: f64,
        reach: f64,
        direction: Vec3,
        toward: Vec3,
        events: &mut [Vec<Event>; 2],
    ) -> Result<Option<[Point3; 2]>> {
        let gap = self.h - (center - self.origin).dot(n);
        if (gap.abs() - reach * radius).abs() <= self.error {
            return Err(refuse());
        }
        if gap.abs() > reach * radius {
            return Ok(None);
        }
        let offset = gap / reach;
        let half = ((radius - offset.abs()) * (radius + offset.abs())).sqrt();
        let mut points = [center; 2];
        for (slot, end) in points.iter_mut().zip([-half, half]) {
            let point = center + toward * offset + direction * end;
            let delta = point - self.origin;
            let ordinate = delta.dot(self.y);
            if ordinate.abs() <= self.error {
                return Err(refuse());
            }
            let v = delta
                .dot(self.z)
                .atan2(delta.dot(self.x).hypot(ordinate) - self.big)
                .rem_euclid(TAU);
            events[usize::from(ordinate > 0.)].push(Event {
                fold: false,
                v,
                point,
            });
            *slot = point;
        }
        Ok(Some(points))
    }

    // Keep each branch arc between successive events whose middle lies on
    // the section and inside the material, then close with the cap chords,
    // each directed with the material on its left.
    fn assemble(
        self,
        events: [Vec<Event>; 2],
        chords: &[(Point3, Point3)],
        inside: impl Fn(Point3) -> Result<bool>,
    ) -> Result<Section> {
        let (r, error) = (self.r, self.error);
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
                        point: self.at(v, sign),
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
                let (_, _, q) = self.coordinates(mid);
                if (b.v - a.v) * r <= error || !q.is_finite() || q.abs() <= error * self.big {
                    return Err(refuse());
                }
                if q < 0. {
                    continue;
                }
                if !inside(self.at(mid, sign))? {
                    continue;
                }
                // Green's integral of y dz/s: increasing v on the
                // positive branch, decreasing on the negative branch.
                value += self.integrate(a.v, b.v, 0., PI, 0)?;
                spans.push(Span::line(a.point, b.point));
                arcs.push(Arc { a, b, sign });
            }
        }
        for &(a, b) in chords {
            value += ((a - self.origin).dot(self.y) + (b - self.origin).dot(self.y))
                * 0.5
                * (b - a).dot(self.z)
                / self.s;
            spans.push(Span::line(a, b));
        }
        let boundary = Boundary::new(spans)?;
        if !value.is_finite() || (!boundary.spans.is_empty() && value <= error * self.big) {
            return Err(refuse());
        }
        Ok(Section {
            boundary,
            value,
            quartic: Some((self, arcs)),
            pole: None,
        })
    }
}

impl Half<'_> {
    fn oblique(&self, cut: &Cut, s: f64, c: f64, h: f64) -> Result<Section> {
        let t = self.torus;
        let (big, r, z, origin) = (t.major_radius(), t.minor_radius(), t.z_axis(), t.center());
        let n = cut.normal;
        let budget = self.error + cut.height_roundoff(origin);
        let chart = Chart::new(origin, z, n, big, r, s, c, h, budget, 1e-9)?;
        let (y, error) = (chart.y, chart.error);
        let mut events = chart.folds()?;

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
                if let Some(points) =
                    chart.crossings(n, center, radius, reach, direction, toward, &mut events)?
                {
                    hits.extend(points);
                }
            }
        }
        hits.compact_sort_by(|a, b| {
            ((*a - origin).dot(direction)).total_cmp(&(*b - origin).dot(direction))
        });
        let chords: Vec<_> = hits
            .chunks_exact(2)
            .map(|pair| (pair[0], pair[1]))
            .collect();
        let inward = self.inward;
        chart.assemble(events, &chords, |p| {
            let depth = (p - origin).dot(inward);
            if !depth.is_finite() || depth.abs() <= error {
                return Err(refuse());
            }
            Ok(depth >= 0.)
        })
    }
}

impl Chart {
    // v = a + (b-a) sin²(u/2) removes the square-root endpoint
    // singularities. Require agreement of the embedded Gauss rule.
    fn integrate(&self, a: f64, b: f64, lo: f64, hi: f64, depth: u8) -> Result<f64> {
        Ok(self.integrate_spread(a, b, lo, hi, depth)?.0)
    }

    // The same, with the sum of the rules' disagreements.
    fn integrate_spread(&self, a: f64, b: f64, lo: f64, hi: f64, depth: u8) -> Result<(f64, f64)> {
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
            return Ok((fine, (fine - coarse).abs()));
        }
        if depth >= 12 {
            return Err(refuse());
        }
        let (left, near) = self.integrate_spread(a, b, lo, mid, depth + 1)?;
        let (right, far) = self.integrate_spread(a, b, mid, hi, depth + 1)?;
        Ok((left + right, near + far))
    }

    pub(in super::super) fn subdivide(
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

// A horn torus (major radius equal to the minor) swept part of a turn:
// one wall bounded by two meridian rims and the doubled parallel seam
// between them, and the two disc caps those rims bound. The discs touch
// at the pole. The material is the tube inside the sector the seam
// sweeps, read from the stored seam, rims and caps, which must agree.
struct Wedge<'a> {
    torus: &'a ToroidalSurface,
    // The material turns from the first cap about `sweep` to the second.
    sweep: Vec3,
    angle: f64,
    caps: [WedgeCap; 2],
    error: f64,
}

struct WedgeCap {
    center: Point3,
    radial: Vec3,
    keep: Vec3,
}

impl<'a> Wedge<'a> {
    // `None` leaves every torus that is not a horn to the half-ring
    // reader, which never accepted one. Any horn shell is read here.
    fn read(
        topo: &Topology,
        wall: &Face,
        torus: &'a ToroidalSurface,
        caps: &[(&Face, Vec3, f64)],
    ) -> Result<Option<Self>> {
        let (big, r, z, o) = (
            torus.major_radius(),
            torus.minor_radius(),
            torus.z_axis(),
            torus.center(),
        );
        if big - r != 0. {
            return Ok(None);
        }
        let error = 128. * f64::EPSILON * (big + o.0.into_iter().map(f64::abs).fold(0., f64::max));
        let tol = Tolerance::new().linear;
        let outer = topo.wire(wall.outer_wire())?;
        let edges = outer.edges();
        if !o.0.into_iter().chain(z.0).all(f64::is_finite)
            || (z.length() - 1.).abs() > 32. * f64::EPSILON
            || wall.is_reversed()
            || !(r > tol && error <= tol && error < r * 1e-9)
            || caps.len() != 2
            || !wall.inner_wires().is_empty()
            || !outer.is_closed()
            || edges.len() != 4
        {
            return Err(refuse());
        }
        // The wall's wire is rim, seam, rim, seam reversed in some rotation.
        let at = usize::from(edges[0].edge() == edges[2].edge());
        let (seam, back) = (edges[at + 1], edges[(at + 3) % 4]);
        let rims = [edges[at], edges[at + 2]];
        if seam.edge() != back.edge()
            || seam.is_forward() == back.is_forward()
            || rims[0].edge() == rims[1].edge()
            || rims.iter().any(|oe| oe.edge() == seam.edge())
        {
            return Err(refuse());
        }

        // The seam is a parallel: an arc about the axis, off the pole.
        // Its stored span is the sweep, its sense the sweep's axis.
        let seam_edge = topo.edge(seam.edge())?;
        let (arc, span) = circle(topo, OrientedEdge::new(seam.edge(), true), error)?;
        let angle = span.abs();
        let sweep = arc.normal() * span.signum();
        if seam_edge.is_closed()
            || (arc.center() - o).cross(z).length() > error
            || arc.normal().cross(z).length() * big > error
            || arc.radius() <= tol
            || angle * big <= 4. * error
            || (TAU - angle) * big <= 4. * error
        {
            return Err(refuse());
        }

        // Each rim is a whole meridian circle: radius r, centred R from
        // the axis on its equator. Its vertex is one end of the seam.
        let ends = [seam_edge.start(), seam_edge.end()];
        let mut read = [None, None];
        for &rim in &rims {
            let edge = topo.edge(rim.edge())?;
            let (c, turn) = circle(topo, rim, error)?;
            let delta = c.center() - o;
            let slot = ends
                .iter()
                .position(|&v| v == edge.start())
                .ok_or_else(refuse)?;
            if !edge.is_closed()
                || read[slot].is_some()
                || (turn.abs() - TAU).abs() > 32. * f64::EPSILON
                || delta.dot(z).abs() > error
                || (delta.length() - big).abs() > error
                || (c.radius() - r).abs() > error
            {
                return Err(refuse());
            }
            read[slot] = Some((rim, c));
        }
        let [Some(first), Some(second)] = read else {
            return Err(refuse());
        };

        // Each cap is the disc of one rim, used opposite to the wall,
        // in the plane through the axis that holds that rim.
        let mut found = [None, None];
        for &(cap, normal, d) in caps {
            let keep = if cap.is_reversed() { normal } else { -normal };
            let wire = topo.wire(cap.outer_wire())?;
            let [oe] = wire.edges() else {
                return Err(refuse());
            };
            let slot = [first.0, second.0]
                .iter()
                .position(|rim| rim.edge() == oe.edge())
                .ok_or_else(refuse)?;
            let (rim, c) = [first, second][slot];
            let (_, turn) = circle(topo, *oe, error)?;
            let delta = c.center() - o;
            if !d.is_finite()
                || !cap.inner_wires().is_empty()
                || !wire.is_closed()
                || found[slot].is_some()
                || rim.is_forward() != (oe.is_forward() == cap.is_reversed())
                || (dot_normal_point(normal, o) - d).abs() > error
                || !keep.0.into_iter().all(f64::is_finite)
                || (keep.length() - 1.).abs() > 32. * f64::EPSILON
                || keep.dot(z).abs() * big > error
                || delta.dot(keep).abs() > error
                || (c.normal() * turn.signum() - normal).length() * big > error
            {
                return Err(refuse());
            }
            found[slot] = Some(WedgeCap {
                center: c.center(),
                radial: delta.normalize()?,
                keep,
            });
        }
        let [Some(start), Some(end)] = found else {
            return Err(refuse());
        };
        // The first cap keeps the side the seam leaves toward, the last
        // the side it arrives from, and the seam's span turns one rim
        // into the other. Together these fix the retained sector.
        let (sin, cos) = angle.sin_cos();
        let turned = start.radial * cos + sweep.cross(start.radial) * sin;
        if (start.keep - sweep.cross(start.radial)).length() * big > 4. * error
            || (end.keep + sweep.cross(end.radial)).length() * big > 4. * error
            || (end.radial - turned).length() * big > 4. * error
        {
            return Err(refuse());
        }
        Ok(Some(Self {
            torus,
            sweep,
            angle,
            caps: [start, end],
            error,
        }))
    }

    // Inside the sector: both caps' sides for a sector under a half
    // turn, either side over it. Near a half turn only agreement decides.
    fn contains(&self, p: Point3, error: f64) -> Result<bool> {
        let o = self.torus.center();
        let [a, b] = [0, 1].map(|i| (p - o).dot(self.caps[i].keep));
        if !(a.is_finite() && b.is_finite()) {
            return Err(refuse());
        }
        let (low, high) = (a.min(b), a.max(b));
        let straight = (self.angle - PI).abs() * self.torus.major_radius() <= 8. * self.error;
        if low > error {
            Ok(true)
        } else if high < -error {
            Ok(false)
        } else if !straight && self.angle < PI && low < -error {
            Ok(false)
        } else if !straight && self.angle > PI && high > error {
            Ok(true)
        } else {
            Err(refuse())
        }
    }

    fn section(&self, cut: &Cut) -> Result<Section> {
        let t = self.torus;
        let (big, r, z, o) = (t.major_radius(), t.minor_radius(), t.z_axis(), t.center());
        let n = cut.normal;
        let h = -cut.planar_height(o)?;
        if !h.is_finite() || cut.height_roundoff(o) > Tolerance::new().linear {
            return Err(refuse());
        }
        // The pole formula covers storage spacing and the roundoff in
        // evaluating the plane height. Charge the resulting displacement
        // against both error budgets. Other nearby cuts remain unresolved.
        if h.abs() <= pole_band(cut, o) {
            return self.through_pole(cut, h);
        }
        if h.abs() <= 4. * self.error + cut.height_roundoff(o) {
            return Err(refuse());
        }
        let s = z.cross(n).length();
        let c = z.dot(n);
        if s > 32. * f64::EPSILON {
            return self.oblique(cut, s, c, h);
        }
        // Square to the axis: an annular sector between R ± w at height h.
        if !cut.exactly_parallel(z) || (r - h.abs()).abs() <= self.error {
            return Err(refuse());
        }
        let mut spans = Vec::new();
        let value = if h.abs() < r {
            let width = ((r - h.abs()) * (r + h.abs())).sqrt();
            if big - width <= Tolerance::new().linear {
                return Err(refuse());
            }
            let center = o + n * h;
            let (a, b) = if n.dot(self.sweep) > 0. {
                (0., self.angle)
            } else {
                (-self.angle, 0.)
            };
            let mut arc = |radius| -> Result<Span> {
                let curve = Circle3D::new_with_ref(center, n, radius, self.caps[0].radial)?;
                let span = Span::conic(&Conic::Circle(curve), a, b);
                spans.push(span.clone());
                Ok(span)
            };
            let outer = arc(big + width)?;
            let inner = arc(big - width)?;
            spans.extend([Span::line(outer.a, inner.a), Span::line(outer.b, inner.b)]);
            2. * self.angle * big * width
        } else {
            0.
        };
        Ok(Section {
            boundary: Boundary::new(spans)?,
            value,
            quartic: None,
            pole: None,
        })
    }

    fn oblique(&self, cut: &Cut, s: f64, c: f64, h: f64) -> Result<Section> {
        let t = self.torus;
        let (big, r, z, origin) = (t.major_radius(), t.minor_radius(), t.z_axis(), t.center());
        let n = cut.normal;
        let budget = self.error + cut.height_roundoff(origin);
        let chart = Chart::new(origin, z, n, big, r, s, c, h, budget, 1e-9)?;
        let error = chart.error;
        if h.abs() <= 4. * error {
            return Err(refuse());
        }
        let mut events = chart.folds()?;
        // Each cap meets the cut in at most one chord of its own disc.
        // Its plane also holds the opposite meridian, but no crossing
        // there changes sides of the sector: it lies inside the other
        // cap's side over a half turn and outside it under one.
        let mut chords = Vec::new();
        for cap in &self.caps {
            let along = cap.keep.cross(n);
            let reach = along.length();
            if reach * big <= error {
                // The cap plane holds the axis, so it lies |h| from a
                // parallel cut, which then misses the disc.
                if h.abs() <= (big + r) * reach + error {
                    return Err(refuse());
                }
                continue;
            }
            let direction = along.normalize()?;
            let toward = direction.cross(cap.keep);
            // A cap in the chart's own meridian plane (every point of its
            // disc, within 2R of the centre, within the error of y = 0):
            // its rim crossings are exactly the folds on its half of that
            // plane, already events on both branches.
            let crossings = if cap.keep.cross(chart.y).length() * 2. * big <= error {
                let mut folds = Vec::new();
                for event in events[0].iter().filter(|event| event.fold) {
                    let radial = (event.point - origin).dot(cap.radial);
                    if radial.abs() <= error {
                        return Err(refuse());
                    }
                    if radial > 0. {
                        folds.push(event.point);
                    }
                }
                match folds[..] {
                    [] => None,
                    [a, b] => Some([a, b]),
                    _ => return Err(refuse()),
                }
            } else {
                chart.crossings(n, cap.center, r, reach, direction, toward, &mut events)?
            };
            if let Some([a, b]) = crossings {
                chords.push(if (b - a).dot(direction) >= 0. {
                    (a, b)
                } else {
                    (b, a)
                });
            }
        }
        chart.assemble(events, &chords, |p| self.contains(p, error))
    }
}

// The plane passes through the stored pole when its height there is within
// the rounding of evaluating it and one storage spacing of each coordinate
// of the pole and of the plane's origin: the most two separately placed
// copies of one point differ by. A cut set off by more is a different cut.
fn pole_band(cut: &Cut, o: Point3) -> f64 {
    let spacing = |v: f64| {
        let a = v.abs();
        a.next_up() - a
    };
    let storage: f64 =
        o.0.into_iter()
            .zip(cut.origin.0)
            .zip(cut.normal.0)
            .map(|((a, b), n)| n.abs() * (spacing(a) + spacing(b)))
            .sum();
    cut.height_roundoff(o) + storage
}

impl Wedge<'_> {
    // A cut through the pole. Along a unit e of the plane the horn's
    // |p|² ≤ 2Rρ reads t² ≤ 2Rt|z × e|, so the section is star-shaped
    // about the pole with radius 2R|z × e| over the in-plane directions
    // whose azimuth lies in the sector: two cap chords along the caps'
    // traces and one polar arc between them, of area 2R² ∫ |z × e|² dθ.
    //
    // A plane at height h off the pole crosses the axis zc = h/c from it.
    // Both cap traces pass there, and from there a ray holds the material
    // between the roots of t² - 2Bt + zc², B = R|z × e| - zc z·e, so the
    // area integrand 2B√(B² - zc²) is within 4zc(R + zc) of 2R²|z × e|²
    // and every boundary point within 6zc of the pole's. Charge that, the
    // fit of the caps and the rounding, under the charts' length budget.
    fn through_pole(&self, cut: &Cut, h: f64) -> Result<Section> {
        let t = self.torus;
        let (big, z, o) = (t.major_radius(), t.z_axis(), t.center());
        let n = cut.normal;
        let c = z.dot(n);
        // A plane holding the axis meets both discs along it.
        if c.abs() <= 32. * f64::EPSILON {
            return Err(refuse());
        }
        // Each trace runs from the pole into its own disc.
        let trace = |cap: &WedgeCap| -> Result<(Vec3, f64)> {
            let d = n.cross(cap.keep);
            let reach = d.length();
            let side = d.dot(cap.radial);
            if !(reach.is_finite() && side.abs() > 64. * f64::EPSILON * reach) {
                return Err(refuse());
            }
            Ok((d.normalize()? * side.signum(), reach))
        };
        let (first, a) = trace(&self.caps[0])?;
        let (last, b) = trace(&self.caps[1])?;
        let slope = c.abs().min(a).min(b);
        let zc = (h.abs() * (1. + 8. * f64::EPSILON) + cut.height_roundoff(o)) / c.abs();
        let mut shift = 6. * zc + 4. * self.error / slope + self.error;
        if !shift.is_finite() || shift > Tolerance::new().linear || shift > 1e-9 * big {
            return Err(refuse());
        }
        // In-plane directions turn about m as their azimuths turn about the
        // sweep. The sector then says which angle between the traces it is.
        let m = if n.dot(self.sweep) > 0. { n } else { -n };
        let turn = m.cross(first);
        let span = turn.dot(last).atan2(first.dot(last)).rem_euclid(TAU);
        let (alpha, beta) = (z.dot(first), z.dot(turn));
        let mut pole = Pole {
            apex: o + n * h,
            first,
            turn,
            axis: z,
            big,
            span,
            alpha,
            beta,
            shift,
        };
        if span * big <= 4. * shift || (TAU - span) * big <= 4. * shift {
            return Err(refuse());
        }
        for (angle, inside) in [(0.5 * span, true), (0.5 * span + PI, false)] {
            if self.contains(pole.at(angle), self.error)? != inside {
                return Err(refuse());
            }
        }
        let start = pole.at(0.);
        let end = pole.apex + last * (2. * big * z.cross(last).length());
        shift += (pole.at(span) - end).length();
        pole.shift = shift;

        // ∫ (1 - (z·e)²) over e = first cos θ + turn sin θ, θ in [0, span].
        let (sin, cos) = span.sin_cos();
        let double = 2. * sin * cos;
        let value = 2.
            * big
            * big
            * (z.cross(first).dot(z.cross(first)) * (0.5 * span + 0.25 * double)
                + z.cross(turn).dot(z.cross(turn)) * (0.5 * span - 0.25 * double)
                - alpha * beta * sin * sin);
        let spread = span * 4. * zc * (big + zc)
            + 16. * big * self.error / slope
            + 64. * f64::EPSILON * big * big * TAU;
        if !value.is_finite() || spread > 1e-9 * value {
            return Err(refuse());
        }
        let spans = vec![
            Span::line(start, end),
            Span::line(pole.apex, start),
            Span::line(end, pole.apex),
        ];
        Ok(Section {
            boundary: Boundary::new(spans)?,
            value,
            quartic: None,
            pole: Some(pole),
        })
    }
}

// The polar arc of a cut through a horn's pole: at angle θ from `first`
// toward `turn`, apex + e 2R|z × e| with e = first cos θ + turn sin θ.
struct Pole {
    apex: Point3,
    first: Vec3,
    turn: Vec3,
    axis: Vec3,
    big: f64,
    span: f64,
    // z·first and z·turn: z·e = alpha cos θ + beta sin θ.
    alpha: f64,
    beta: f64,
    // Every exported point's distance bound from the true section.
    shift: f64,
}

impl Pole {
    fn at(&self, angle: f64) -> Point3 {
        let (sin, cos) = angle.sin_cos();
        let e = self.first * cos + self.turn * sin;
        self.apex + e * (2. * self.big * self.axis.cross(e).length())
    }

    // A bound on |p''| over [a, b]. For p = ρe, |p''| ≤ |ρ''| + ρ + 2|ρ'|.
    // Here ρ = 2Rg with g² = 1 - A² cos²(θ - w), A² = alpha² + beta², and
    // g ≥ g₀ from the largest |cos| on the interval. Then |g'| ≤ A²/(2g₀)
    // and |g''| ≤ A²/g₀ + A⁴/(4g₀³), with g ≤ 1.
    fn curvature(&self, a: f64, b: f64) -> Result<f64> {
        let amplitude = self.alpha * self.alpha + self.beta * self.beta;
        let w = self.beta.atan2(self.alpha);
        let (lo, hi) = ((a - w) / PI, (b - w) / PI);
        let peak = if (lo - 1e-9).ceil() <= (hi + 1e-9).floor() {
            1.
        } else {
            ((a - w).cos().abs().max((b - w).cos().abs()) + 1e-9).min(1.)
        };
        let g = (1. - amplitude * peak * peak - 16. * f64::EPSILON).sqrt();
        if g.is_nan() || g <= 0. {
            return Err(refuse());
        }
        Ok(2. * self.big * (1. + 2. * amplitude / g + amplitude * amplitude / (4. * g.powi(3))))
    }

    // Chord the arc on [a, b] ending at `end`: each chord is within
    // (b - a)²/8 max |p''| of its arc, and every point within `shift`
    // of the true section.
    fn subdivide(
        &self,
        a: f64,
        b: f64,
        points: &mut Vec<Point3>,
        end: Point3,
        tolerance: f64,
        depth: u8,
    ) -> Result<()> {
        if points.len() > MAX_CHORD_SEGMENTS || depth > 56 || tolerance <= self.shift {
            return Err(unsupported(
                "torus section exceeds chord or precision budget",
            ));
        }
        let step = b - a;
        if step * step / 8. * self.curvature(a, b)? + self.shift <= tolerance {
            points.push(end);
            return Ok(());
        }
        let mid = a.midpoint(b);
        let point = self.at(mid);
        if !point.0.into_iter().all(f64::is_finite) {
            return Err(refuse());
        }
        self.subdivide(a, mid, points, point, tolerance, depth + 1)?;
        self.subdivide(mid, b, points, end, tolerance, depth + 1)
    }
}
