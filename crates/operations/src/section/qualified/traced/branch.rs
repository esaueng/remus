//! The curves a plane cuts from the carriers, each ordered by a
//! key along it, so that a trim's crossings divide it into stretches.

use std::f64::consts::{FRAC_PI_2, PI};
use std::rc::Rc;

use remus_math::surfaces::{ConicalSurface, CylindricalSurface, SphericalSurface, ToroidalSurface};

use super::super::analytic::half_torus::{Arc, Chart, Event};
use super::super::{Point3, Result, TAU, Vec3, unsupported};
use super::Plane;
use super::piece::{Conic, Seg};
use super::sweep::{Rail, Sweep};

fn tangent_cut() -> crate::OperationsError {
    unsupported("cutting plane touches a section carrier")
}

/// A conic section of a quadric, by the angle `u` about the quadric's axis:
/// `p(u) = c + (fixed + e1 cos u + e2 sin u) / (w0 + w1 cos u + w2 sin u)`.
/// The homogeneous form stays exact through ellipse, parabola and hyperbola.
pub(super) struct Frame {
    c: Point3,
    x: Vec3,
    y: Vec3,
    fixed: Vec3,
    e: [Vec3; 2],
    w: [f64; 3],
    /// On a cone: the axis, the nappe's sign, the generator's cosine and
    /// sine, and the apex height the weight is read from.
    cone: Option<(Vec3, f64, f64, f64, f64)>,
}

impl Frame {
    fn weight(&self, u: f64) -> f64 {
        let (s, c) = u.sin_cos();
        self.w[0] + self.w[1] * c + self.w[2] * s
    }

    fn at(&self, u: f64) -> Point3 {
        let (s, c) = u.sin_cos();
        self.c + (self.fixed + self.e[0] * c + self.e[1] * s) * (1. / self.weight(u))
    }

    fn angle(&self, p: Point3) -> f64 {
        let side = self.cone.map_or(1., |cone| cone.1);
        let d = (p - self.c) * side;
        d.dot(self.y).atan2(d.dot(self.x))
    }

    /// The weight at a point on the curve. On a cone it is the apex height
    /// over the distance along the generator, exact near the asymptotes.
    fn weight_of(&self, p: Point3, u: f64) -> f64 {
        self.cone.map_or(1., |(axis, _, cos, sin, height)| {
            let (s, c) = u.sin_cos();
            let generator = (self.x * c + self.y * s) * cos + axis * sin;
            -height / (p - self.c).dot(generator)
        })
    }

    fn direction(&self, u: f64) -> Vec3 {
        let (s, c) = u.sin_cos();
        let w = self.weight(u);
        let dw = self.w[2] * c - self.w[1] * s;
        let p = self.at(u) - self.c;
        (self.e[1] * c - self.e[0] * s - p * dw) * (1. / w)
    }

    /// The arcs from `a` to `b` over the angle `turn` increasing, each at
    /// most a quarter turn. The control points come from the end points, so
    /// a short arc of a nearly degenerate conic loses nothing to its angles.
    fn arcs(&self, a: Point3, b: Point3, turn: f64) -> Result<Vec<Seg<'static>>> {
        let start = self.angle(a);
        let count = (turn / FRAC_PI_2).ceil().max(1.);
        let step = turn / count;
        let (sin, cos) = (0.5 * step).sin_cos();
        let k = sin * sin / cos;
        let mut arcs = Vec::with_capacity(count as usize);
        let (mut p, mut wp) = (a, self.weight_of(a, start));
        for i in 1..=count as usize {
            let u = start + step * i as f64;
            let (q, wq) = if i == count as usize {
                (b, self.weight_of(b, self.angle(b)))
            } else {
                (self.at(u), self.weight(u))
            };
            let (s, c) = (u - 0.5 * step).sin_cos();
            let ew = self.w[1] * c + self.w[2] * s;
            let e = self.e[0] * c + self.e[1] * s;
            let middle = 0.5 * (wp + wq) + ew * k;
            let mid = p + ((q - p) * (0.5 * wq) + (e - (p - self.c) * ew) * k) * (1. / middle);
            let w = cos * middle * wp.signum() / (wp * wq).sqrt();
            if !(w.is_finite() && w > 0. && mid.0.into_iter().all(f64::is_finite)) {
                return Err(unsupported("unresolved conic section"));
            }
            arcs.push(Seg::Conic(Conic { a: p, mid, b: q, w }));
            (p, wp) = (q, wq);
        }
        Ok(arcs)
    }
}

pub(super) enum Kind {
    /// A straight line along the key direction.
    Line,
    /// The two rulings of one nappe through its apex, joined there.
    Apex(Point3),
    /// One branch of a hyperbola, or a parabola. `true` where the angle
    /// increases with the key.
    Open(Frame, bool),
    Closed(Frame),
    /// A closed loop of a torus section between two folds, out on the
    /// positive side and back on the negative.
    Loop(Chart, [Event; 2]),
    /// One of two torus loops winding the tube, by the sign of its ordinate.
    Winding(Chart, f64),
    /// A spline wall's profile, moved along the wall onto the plane.
    Sweep(Rail),
}

pub(super) struct Branch {
    origin: Point3,
    along: Vec3,
    pub kind: Kind,
    /// How far rounding, and what the closed form leaves out, move the
    /// carrier against the plane, along the plane's normal.
    pub blur: f64,
}

impl Branch {
    /// Where the carrier runs flattest to the plane `n` along the branch, so
    /// that the least error in height moves the section farthest.
    pub fn flats(&self, n: Vec3) -> Vec<Point3> {
        let points = match &self.kind {
            Kind::Line | Kind::Apex(_) => Vec::new(),
            Kind::Open(frame, _) | Kind::Closed(frame) => {
                let u = n.dot(frame.y).atan2(n.dot(frame.x));
                [u, u + PI]
                    .into_iter()
                    .filter(|&u| {
                        frame.cone.is_none_or(|(_, side, _, _, height)| {
                            -height * side * frame.weight(u) > 0.
                        })
                    })
                    .map(|u| frame.at(u))
                    .collect()
            }
            Kind::Winding(chart, sign) => chart.flats().map(|v| chart.at(v, *sign)).to_vec(),
            Kind::Loop(chart, folds) => folds
                .iter()
                .map(|fold| fold.point)
                .chain(
                    chart
                        .flats()
                        .into_iter()
                        .flat_map(|v| [-1., 1.].map(|sign| chart.at(v, sign))),
                )
                .collect(),
            Kind::Sweep(rail) => rail.flats(n),
        };
        // A torus section has no point at some tube angles.
        let found = |p: &Point3| p.0.into_iter().all(f64::is_finite);
        points.into_iter().filter(found).collect()
    }

    /// Whether the key of `p` lies between those of `a` and `b`.
    pub fn passes(&self, a: Point3, b: Point3, p: Point3) -> bool {
        let [a, b, p] = [a, b, p].map(|p| self.key(p));
        match self.period() {
            None => a <= p && p <= b,
            Some(period) => (p - a).rem_euclid(period) <= (b - a).rem_euclid(period),
        }
    }

    /// The key's period, on a closed branch.
    pub fn period(&self) -> Option<f64> {
        match &self.kind {
            Kind::Line | Kind::Apex(_) | Kind::Open(..) => None,
            Kind::Closed(_) | Kind::Winding(..) => Some(TAU),
            Kind::Loop(_, [a, b]) => Some(2. * (b.v - a.v)),
            Kind::Sweep(rail) => rail.period(),
        }
    }

    /// Whether `p`, on the carrier's section, is on this branch rather than
    /// on a sibling.
    pub fn holds(&self, p: Point3) -> bool {
        match &self.kind {
            Kind::Line | Kind::Apex(_) | Kind::Open(..) | Kind::Closed(_) | Kind::Sweep(_) => true,
            Kind::Loop(chart, [a, b]) => {
                let (v, _) = chart.locate(p);
                (v - a.v).rem_euclid(TAU) <= b.v - a.v
            }
            Kind::Winding(chart, sign) => chart.locate(p).1 * sign > 0.,
        }
    }

    /// The order of `p` along the branch.
    pub fn key(&self, p: Point3) -> f64 {
        match &self.kind {
            Kind::Line | Kind::Apex(_) | Kind::Open(..) => (p - self.origin).dot(self.along),
            Kind::Closed(frame) => frame.angle(p).rem_euclid(TAU),
            Kind::Winding(chart, _) => chart.locate(p).0,
            Kind::Loop(chart, [a, b]) => {
                let (v, y) = chart.locate(p);
                let step = (v - a.v).rem_euclid(TAU);
                if y >= 0. {
                    step
                } else {
                    2. * (b.v - a.v) - step
                }
            }
            Kind::Sweep(rail) => rail.key(p),
        }
    }

    /// The least distance a unit of the key stands for near `p`.
    pub fn scale(&self, p: Point3) -> f64 {
        match &self.kind {
            Kind::Line | Kind::Apex(_) | Kind::Open(..) => 1.,
            Kind::Closed(frame) => {
                let d = p - frame.c;
                d.dot(frame.x).hypot(d.dot(frame.y))
            }
            Kind::Loop(chart, _) | Kind::Winding(chart, _) => chart.tube(),
            Kind::Sweep(rail) => 0.5 * rail.direction(p).length(),
        }
    }

    /// Whether the key can be read at `p`: beside a fold of a torus section
    /// two points can share it, and a profile can meet itself.
    pub fn resolves(&self, p: Point3) -> bool {
        match &self.kind {
            Kind::Line | Kind::Apex(_) | Kind::Open(..) | Kind::Closed(_) => true,
            Kind::Loop(chart, _) | Kind::Winding(chart, _) => {
                chart.locate(p).1.abs() > 1e-6 * chart.tube()
            }
            Kind::Sweep(rail) => rail.resolves(p),
        }
    }

    /// A direction the branch leaves `p` in as the key increases.
    pub fn direction(&self, p: Point3) -> Vec3 {
        match &self.kind {
            Kind::Line | Kind::Apex(_) | Kind::Open(..) => self.along,
            Kind::Closed(frame) => frame.direction(frame.angle(p)),
            Kind::Winding(chart, sign) => chart.direction(chart.locate(p).0, *sign),
            Kind::Loop(chart, _) => {
                let (v, y) = chart.locate(p);
                chart.direction(v, y.signum()) * y.signum()
            }
            Kind::Sweep(rail) => rail.direction(p),
        }
    }

    /// Points spread over a closed branch.
    pub fn spread(&self, count: u32) -> Vec<Point3> {
        (0..count)
            .filter_map(|i| {
                let t = (f64::from(i) + 0.37) / f64::from(count);
                match &self.kind {
                    Kind::Line | Kind::Apex(_) | Kind::Open(..) => None,
                    Kind::Closed(frame) => Some(frame.at(t * TAU)),
                    Kind::Winding(chart, sign) => Some(chart.at(t * TAU, *sign)),
                    Kind::Loop(chart, [a, b]) => {
                        let angle = t * TAU;
                        let v = a.v + (b.v - a.v) * 0.5 * (1. - angle.cos());
                        Some(chart.at(v, angle.sin().signum()))
                    }
                    Kind::Sweep(rail) => rail.period().map(|_| rail.along(t)),
                }
            })
            .collect()
    }

    /// The whole of a closed branch, with the key increasing.
    pub fn whole(&self) -> Result<Vec<Seg<'_>>> {
        match &self.kind {
            Kind::Line | Kind::Apex(_) | Kind::Open(..) => {
                Err(unsupported("unbounded section curve"))
            }
            Kind::Closed(frame) => {
                let p = frame.at(0.);
                frame.arcs(p, p, TAU)
            }
            Kind::Winding(chart, sign) => {
                let event = |v: f64| Event {
                    fold: false,
                    v,
                    point: chart.at(v, *sign),
                };
                let (a, b) = (event(0.), event(PI));
                Ok(vec![
                    torus(chart, a, b, *sign, false),
                    torus(chart, b, Event { v: TAU, ..a }, *sign, false),
                ])
            }
            Kind::Loop(chart, [a, b]) => Ok(vec![
                torus(chart, *a, *b, 1., false),
                torus(chart, *a, *b, -1., true),
            ]),
            Kind::Sweep(rail) => rail.whole(),
        }
    }

    /// The stretch from `a` to `b` with the key increasing.
    pub fn between(&self, a: Point3, b: Point3, reach: f64) -> Result<Vec<Seg<'_>>> {
        match &self.kind {
            Kind::Line => Ok(vec![Seg::Line(a, b)]),
            Kind::Apex(apex) => {
                if self.key(a) < 0.
                    && self.key(b) > 0.
                    && (a - *apex).length() > reach
                    && (b - *apex).length() > reach
                {
                    Ok(vec![Seg::Line(a, *apex), Seg::Line(*apex, b)])
                } else {
                    Ok(vec![Seg::Line(a, b)])
                }
            }
            Kind::Open(frame, true) => {
                frame.arcs(a, b, (frame.angle(b) - frame.angle(a)).rem_euclid(TAU))
            }
            Kind::Open(frame, false) => {
                let turn = (frame.angle(a) - frame.angle(b)).rem_euclid(TAU);
                Ok(frame
                    .arcs(b, a, turn)?
                    .into_iter()
                    .rev()
                    .map(Seg::reversed)
                    .collect())
            }
            Kind::Closed(frame) => {
                frame.arcs(a, b, (frame.angle(b) - frame.angle(a)).rem_euclid(TAU))
            }
            Kind::Winding(chart, sign) => {
                let from = chart.locate(a).0;
                let to = from + (chart.locate(b).0 - from).rem_euclid(TAU);
                let event = |v, point| Event {
                    fold: false,
                    v,
                    point,
                };
                Ok(vec![torus(
                    chart,
                    event(from, a),
                    event(to, b),
                    *sign,
                    false,
                )])
            }
            Kind::Loop(chart, [low, high]) => {
                // Out on the positive side to the far fold, back on the
                // negative side to the near one.
                let event = |p| {
                    let (v, y) = chart.locate(p);
                    let v = low.v + (v - low.v).rem_euclid(TAU);
                    let e = Event {
                        fold: false,
                        v,
                        point: p,
                    };
                    (e, y > 0.)
                };
                let ((a, out), (b, out_b)) = (event(a), event(b));
                let wraps = out == out_b && (b.v > a.v) != out;
                let (up, down) = (
                    |a, b| torus(chart, a, b, 1., false),
                    |a, b| torus(chart, b, a, -1., true),
                );
                Ok(match (out, out_b, wraps) {
                    (true, true, false) => vec![up(a, b)],
                    (false, false, false) => vec![down(a, b)],
                    (true, false, _) => vec![up(a, *high), down(*high, b)],
                    (false, true, _) => vec![down(a, *low), up(*low, b)],
                    (true, true, true) => {
                        vec![up(a, *high), down(*high, *low), up(*low, b)]
                    }
                    (false, false, true) => {
                        vec![down(a, *low), up(*low, *high), down(*high, b)]
                    }
                })
            }
            Kind::Sweep(rail) => rail.between(a, b),
        }
    }
}

fn torus(chart: &Chart, a: Event, b: Event, sign: f64, turned: bool) -> Seg<'_> {
    Seg::Torus {
        chart,
        arc: Arc { a, b, sign },
        turned,
    }
}

fn line(origin: Point3, along: Vec3, blur: f64) -> Branch {
    Branch {
        origin,
        along,
        blur,
        kind: Kind::Line,
    }
}

fn closed(frame: Frame, blur: f64) -> Branch {
    Branch {
        blur,
        origin: frame.c,
        along: frame.x,
        kind: Kind::Closed(frame),
    }
}

/// The curve a plane cuts from a spline wall, `None` for a plane along it.
pub(super) fn sweep(cut: &Plane, wall: &Rc<Sweep>) -> Option<Branch> {
    let rail = Rail::new(cut, wall)?;
    Some(Branch {
        origin: cut.base,
        along: cut.normal,
        blur: rail.blur(cut),
        kind: Kind::Sweep(rail),
    })
}

/// The line a plane cuts from a planar face, running along `n × m`.
pub(super) fn plane(cut: &Plane, m: Vec3) -> Result<Branch> {
    let along = cut.normal.cross(m);
    if along.length() < 1e-9 {
        return Err(unsupported("unresolved near-parallel section face"));
    }
    Ok(line(cut.base, along.normalize()?, cut.blur_at(cut.base)))
}

/// The circle of radius `radius` about `center` in the cutting plane.
fn circle(cut: &Plane, center: Point3, radius: f64, blur: f64) -> Result<Branch> {
    let frame = remus_math::frame::Frame3::from_normal(center, cut.normal)?;
    let frame = Frame {
        c: center,
        x: frame.x,
        y: frame.y,
        fixed: Vec3::new(0., 0., 0.),
        e: [frame.x * radius, frame.y * radius],
        w: [1., 0., 0.],
        cone: None,
    };
    Ok(closed(frame, blur))
}

/// Half the chord a line `offset` from the centre cuts from a circle, or
/// `None` clear of it. Within `band` of touching, neither is certain.
fn half_chord(radius: f64, offset: f64, band: f64) -> Result<Option<f64>> {
    let gap = radius - offset.abs();
    if gap.is_nan() || gap.abs() <= band {
        return Err(tangent_cut());
    }
    Ok((gap > 0.).then(|| (gap * (radius + offset.abs())).sqrt()))
}

pub(super) fn sphere(cut: &Plane, s: &SphericalSurface) -> Result<Vec<Branch>> {
    let h = cut.height(s.center());
    let band = cut.band_at(s.center());
    Ok(match half_chord(s.radius(), h, band)? {
        Some(radius) => vec![circle(
            cut,
            s.center() - cut.normal * h,
            radius,
            cut.blur_at(s.center()),
        )?],
        None => Vec::new(),
    })
}

/// The point of a cylinder's axis beside `p`, however far away along it the
/// origin is stored. Each coordinate is rounded once, near its own size: a
/// rounded step along the axis only slides the point along the axis.
pub(super) fn axis_point(s: &CylindricalSurface, p: Point3) -> Point3 {
    let (o, a) = (s.origin(), s.axis());
    let run = (p - o).dot(a);
    Point3::new(
        a.x().mul_add(run, o.x()),
        a.y().mul_add(run, o.y()),
        a.z().mul_add(run, o.z()),
    )
}

pub(super) fn cylinder(cut: &Plane, s: &CylindricalSurface) -> Result<Vec<Branch>> {
    let (n, a, r) = (cut.normal, s.axis(), s.radius());
    let o = axis_point(s, cut.base);
    let (band, blur) = (cut.band_at(o), cut.blur_at(o));
    let (h, rise) = (cut.height(o), n.dot(a));
    // Straight rulings leave out how far the axis leans over the body. A lean
    // of a few roundings cannot order the ends of the ellipse it makes.
    let lean = rise.abs() * cut.size;
    if lean <= 16. * band {
        let across = n - a * rise;
        let m = across.normalize()?;
        let foot = -h / across.length();
        let Some(half) = half_chord(r, foot, band)? else {
            return Ok(Vec::new());
        };
        let side = a.cross(m);
        return Ok([-1., 1.]
            .into_iter()
            .map(|sign| line(o + m * foot + side * (sign * half), a, blur + lean))
            .collect());
    }
    let (x, y) = (s.x_axis(), s.y_axis());
    let frame = Frame {
        c: o,
        x,
        y,
        fixed: a * (-h / rise),
        e: [x, y].map(|d| (d - a * (n.dot(d) / rise)) * r),
        w: [1., 0., 0.],
        cone: None,
    };
    Ok(vec![closed(frame, blur)])
}

/// The section of the nappe on the `side` of the apex along the axis.
pub(super) fn cone(cut: &Plane, s: &ConicalSurface, side: f64) -> Result<Option<Branch>> {
    let (n, a, apex) = (cut.normal, s.axis(), s.apex());
    let (sin, cos) = s.half_angle().sin_cos();
    let (x, y) = (s.x_axis(), s.y_axis());
    let h = cut.height(apex);
    let w = [sin * n.dot(a), cos * n.dot(x), cos * n.dot(y)];
    let swing = w[1].hypot(w[2]);
    // Across the plane of symmetry every open branch runs one way.
    let across = n.cross(a);
    let blur = cut.blur_at(apex);
    let through = h.abs() <= cut.band_at(apex);
    if through {
        if (w[0].abs() - swing).abs() <= 1e-9 {
            return Err(tangent_cut());
        }
        if w[0].abs() > swing {
            return Err(unsupported("cutting plane meets a cone at its apex only"));
        }
        return Ok(Some(Branch {
            origin: apex,
            along: across.normalize()?,
            blur: blur + h.abs(),
            kind: Kind::Apex(apex),
        }));
    }
    let frame = Frame {
        c: apex,
        x,
        y,
        fixed: a * (-h * sin),
        e: [x * (-h * cos), y * (-h * cos)],
        w,
        cone: Some((a, side, cos, sin, h)),
    };
    if w[0].abs() > swing * (1. + 1e-12) {
        // One closed ellipse, on the nappe where v = -h / w.
        return Ok((-h * w[0] * side > 0.).then(|| closed(frame, blur)));
    }
    let along = across.normalize()?;
    // The nappe holds the angles where the weight has the sign of -h·side.
    // Its vertex is where that weight is largest.
    let sign = -h.signum() * side;
    if w[0] * sign + swing <= 1e-12 {
        return Ok(None);
    }
    let vertex = (x * w[1] + y * w[2]) * (sign / swing);
    let turns = a.cross(vertex).dot(along) * side > 0.;
    Ok(Some(Branch {
        origin: apex,
        along,
        blur,
        kind: Kind::Open(frame, turns),
    }))
}

pub(super) fn torus_sections(cut: &Plane, t: &ToroidalSurface) -> Result<Vec<Branch>> {
    let (n, z, o) = (cut.normal, t.z_axis(), t.center());
    let (big, r) = (t.major_radius(), t.minor_radius());
    let h = -cut.height(o);
    let (band, blur) = (cut.band_at(o), cut.blur_at(o));
    let (s, c) = (z.cross(n).length(), z.dot(n));
    if h.abs() > big * s + r + band {
        return Ok(Vec::new());
    }
    if big - r <= 1e-6 * r {
        return Err(unsupported("section of a torus without a hole"));
    }
    // Level circles leave out how far the ring leans.
    let lean = s * (big + r);
    if lean <= band {
        let Some(width) = half_chord(r, h, band)? else {
            return Ok(Vec::new());
        };
        return [big - width, big + width]
            .into_iter()
            .map(|radius| circle(cut, o + n * h, radius, blur + lean))
            .collect();
    }
    let chart = || Chart::new(o, z, n, big, r, s, c, h, band, 1e-6);
    let [mut folds, _] = chart()?.folds()?;
    if folds.is_empty() {
        let (_, _, q) = chart()?.coordinates(0.);
        return if q > 0. {
            [-1., 1.]
                .into_iter()
                .map(|sign| {
                    Ok(Branch {
                        origin: o,
                        along: n,
                        blur,
                        kind: Kind::Winding(chart()?, sign),
                    })
                })
                .collect()
        } else {
            Ok(Vec::new())
        };
    }
    super::super::CompactSort::compact_sort_by(&mut folds[..], |a, b| a.v.total_cmp(&b.v));
    folds.push(Event {
        v: folds[0].v + TAU,
        ..folds[0]
    });
    let mut loops = Vec::new();
    for pair in folds.windows(2) {
        let [a, b] = [pair[0], pair[1]];
        let (_, _, q) = chart()?.coordinates(a.v.midpoint(b.v));
        if (b.v - a.v) * r <= 1e3 * band || q.is_nan() || q.abs() <= band * big {
            return Err(tangent_cut());
        }
        if q > 0. {
            loops.push(Branch {
                origin: o,
                along: n,
                blur,
                kind: Kind::Loop(chart()?, [a, b]),
            });
        }
    }
    Ok(loops)
}

/// The branch a node stands on. Sibling rulings and circles share a key, so
/// the distance tells them apart; torus loops part by the chart.
pub(super) fn nearest(branches: &[Branch], p: Point3) -> Option<usize> {
    let mut best = None;
    for (i, branch) in branches.iter().enumerate() {
        if !branch.holds(p) {
            continue;
        }
        let d = match &branch.kind {
            Kind::Line => (p - branch.origin).cross(branch.along).length(),
            Kind::Closed(frame) => (p - frame.at(frame.angle(p))).length(),
            Kind::Apex(_)
            | Kind::Open(..)
            | Kind::Loop(..)
            | Kind::Winding(..)
            | Kind::Sweep(_) => 0.,
        };
        if best.is_none_or(|(_, e)| d < e) {
            best = Some((i, d));
        }
    }
    best.map(|(i, _)| i)
}
