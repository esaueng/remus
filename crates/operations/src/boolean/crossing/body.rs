//! One operand, read into arrays: its edges in pieces, its faces in patches,
//! and which boundary uses which edge.

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use remus_check::classify::PreparedFaceTrim;
use remus_math::det_hash::DetHashMap;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::decompose::{curve_to_bezier_segments, surface_to_bezier_patches};
use remus_math::nurbs::knot_ops::curve_split;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use super::bounds::{
    ANY, Box3, Cone, Patch, PatchShape, Piece, PieceShape, Pole, angle, normal_cone,
};
use super::{Stop, stop};

/// One use of an edge by a face's boundary, in the wire's own sense.
#[derive(Clone, Copy, Debug)]
pub(super) struct Use {
    pub face: usize,
    pub forward: bool,
}

pub(super) struct EdgeG {
    pub curve: EdgeCurve,
    pub points: [Point3; 2],
    /// Parameters of the curve at the start and the end.
    pub trim: (f64, f64),
    pub pieces: Vec<Piece>,
    pub uses: Vec<Use>,
}

impl EdgeG {
    /// Whether one face lies on both sides, so that the edge bounds nothing.
    pub fn is_seam(&self) -> bool {
        self.uses.iter().all(|u| u.face == self.uses[0].face)
    }

    /// A box round the edge.
    pub fn round(&self) -> Box3 {
        Box3::round(self.pieces.iter().map(|p| (&p.ends[..], p.fat)))
    }

    /// Whether two edges share an end.
    pub fn joins(&self, other: &Self) -> bool {
        let near = |a: &Point3| {
            let ends = other.points.iter();
            ends.clone()
                .any(|b| (*b - *a).length() <= 10.0 * super::NEAR)
        };
        self.points.iter().any(near)
    }

    pub fn parameter(&self, s: f64) -> f64 {
        self.trim.0 + (self.trim.1 - self.trim.0) * s
    }

    pub fn point(&self, s: f64) -> Point3 {
        self.curve
            .evaluate_with_endpoints(self.parameter(s), self.points[0], self.points[1])
    }

    /// The derivative along `s`.
    pub fn tangent(&self, s: f64) -> Vec3 {
        let t = self.parameter(s);
        let raw = match &self.curve {
            EdgeCurve::Line => return self.points[1] - self.points[0],
            EdgeCurve::NurbsCurve(c) => c.derivatives2(t)[1],
            // A circle answers its unit tangent, the others their derivative.
            EdgeCurve::Circle(c) => c.tangent(t) * c.radius(),
            other => other.tangent_with_endpoints(t, self.points[0], self.points[1]),
        };
        raw * (self.trim.1 - self.trim.0)
    }

    pub fn halves(&self, piece: &Piece) -> [Piece; 2] {
        piece.halves().unwrap_or_else(|| {
            let mid = 0.5 * (piece.s0 + piece.s1);
            [self.arc(piece.s0, mid), self.arc(mid, piece.s1)]
        })
    }

    /// Whether a point lies within `near` of the edge.
    pub fn is_beside(&self, x: Point3, near: f64) -> bool {
        self.pieces.iter().any(|piece| self.runs_by(piece, x, near))
    }

    fn runs_by(&self, piece: &Piece, x: Point3, near: f64) -> bool {
        let run = piece.ends[1] - piece.ends[0];
        let along = (x - piece.ends[0]).dot(run) / run.length_squared();
        let along = if along.is_finite() { along } else { 0.0 };
        let foot = piece.ends[0] + run * along.clamp(0.0, 1.0);
        if (x - foot).length() > piece.fat + near {
            return false;
        }
        piece.fat < 0.1 * near
            || self
                .halves(piece)
                .iter()
                .any(|half| self.runs_by(half, x, near))
    }

    fn conic_pieces(&self) -> Vec<Piece> {
        let turn = match &self.curve {
            EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_) => {
                (self.trim.1 - self.trim.0).abs() / FRAC_PI_4
            }
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => 8.0,
        };
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let n = turn.ceil().max(1.0) as u32;
        (0..n)
            .map(|i| self.arc(f64::from(i) / f64::from(n), f64::from(i + 1) / f64::from(n)))
            .collect()
    }

    /// A stretch of a line or a conic. A conic turns one way in its plane,
    /// so its tangents over less than half a turn lie between those at the
    /// stretch's ends.
    fn arc(&self, s0: f64, s1: f64) -> Piece {
        let ends = [self.point(s0), self.point(s1)];
        let dt = (self.trim.1 - self.trim.0) * (s1 - s0);
        let away = |center: Point3| (ends[0] - center).length().max((ends[1] - center).length());
        let bend = match &self.curve {
            EdgeCurve::Line | EdgeCurve::NurbsCurve(_) => 0.0,
            EdgeCurve::Circle(c) => c.radius(),
            EdgeCurve::Ellipse(e) => e.semi_major().max(e.semi_minor()),
            EdgeCurve::Hyperbola(h) => away(h.center()),
            EdgeCurve::Parabola(p) => {
                let far = p.evaluate(1.0) - p.evaluate(0.0);
                let near = p.evaluate(-1.0) - p.evaluate(0.0);
                (far + near).length()
            }
        };
        let tangents = [self.tangent(s0), self.tangent(s1)].map(Vec3::normalize);
        let tangent = if matches!(self.curve, EdgeCurve::Line) {
            tangents[0].as_ref().map_or(ANY, |&t| Cone::exact(t))
        } else if let [Ok(from), Ok(to)] = tangents {
            (from + to).normalize().map_or(ANY, |axis| Cone {
                axis,
                half: 0.5 * angle(from, to) + 1e-12,
            })
        } else {
            ANY
        };
        Piece {
            s0,
            s1,
            ends,
            fat: bend * dt * dt / 8.0,
            tangent,
            shape: PieceShape::Curve,
        }
    }
}

pub(super) struct FaceG {
    pub id: FaceId,
    pub surface: FaceSurface,
    /// Origin and axes of a plane's own chart.
    frame: Option<(Point3, Vec3, Vec3)>,
    pub reversed: bool,
    /// `-1` where the surface's own normal runs against `du x dv`.
    sense: f64,
    pub wires: Vec<Vec<(usize, bool)>>,
    pub patches: Vec<Patch>,
    /// The inner knots of a spline surface in each parameter.
    knots: [Vec<f64>; 2],
}

impl FaceG {
    /// A box round the face's patches.
    pub fn round(&self) -> Box3 {
        Box3::round(self.patches.iter().map(|p| (&p.corners[..], p.fat)))
    }

    pub const fn is_plane(&self) -> bool {
        self.frame.is_some()
    }

    /// Position and both partials. A spline surface runs on past its borders
    /// along its tangents there, so a step over one still settles.
    pub fn first_order(&self, u: f64, v: f64) -> (Point3, Vec3, Vec3) {
        match (&self.surface, &self.frame) {
            (_, Some((origin, x, y))) => (*origin + *x * u + *y * v, *x, *y),
            (FaceSurface::Nurbs(n), _) => {
                let inside = |x: f64, (a, b): (f64, f64)| x.clamp(a, b);
                let (at, on) = (inside(u, n.domain_u()), inside(v, n.domain_v()));
                let d = n.derivatives(at, on, 1);
                let (du, dv) = (d[1][0], d[0][1]);
                (n.evaluate(at, on) + du * (u - at) + dv * (v - on), du, dv)
            }
            (surface, _) => {
                let zero = Vec3::new(0.0, 0.0, 0.0);
                (
                    surface
                        .evaluate(u, v)
                        .unwrap_or(Point3::new(f64::NAN, f64::NAN, f64::NAN)),
                    surface.partial_u(u, v).unwrap_or(zero),
                    surface.partial_v(u, v).unwrap_or(zero),
                )
            }
        }
    }

    /// The surface's own unit normal: the side its stored wires run round
    /// counter-clockwise.
    pub fn normal(&self, u: f64, v: f64) -> Option<Vec3> {
        let (_, du, dv) = self.first_order(u, v);
        du.cross(dv).normalize().ok().map(|n| n * self.sense)
    }

    /// The point of an elementary surface nearest to `x`, with the surface's
    /// own unit normal there. A sphere's poles have one like any other point.
    pub fn foot(&self, x: Point3) -> Option<(Point3, Vec3)> {
        let ray = |center: Point3, axis: Vec3| {
            let to = x - center;
            let height = to.dot(axis);
            (to - axis * height).normalize().ok().map(|r| (r, height))
        };
        match &self.surface {
            FaceSurface::Plane { .. } => {
                let (origin, a, b) = self.frame?;
                let n = a.cross(b) * self.sense;
                Some((x - n * (x - origin).dot(n), n))
            }
            FaceSurface::Cylinder(c) => {
                let (r, height) = ray(c.origin(), c.axis())?;
                Some((c.origin() + c.axis() * height + r * c.radius(), r))
            }
            FaceSurface::Cone(c) => {
                let (r, _) = ray(c.apex(), c.axis())?;
                let (sin, cos) = c.half_angle().sin_cos();
                let along = r * cos + c.axis() * sin;
                let v = (x - c.apex()).dot(along);
                (v > 0.0).then(|| (c.apex() + along * v, r * sin - c.axis() * cos))
            }
            FaceSurface::Sphere(s) => {
                let r = (x - s.center()).normalize().ok()?;
                Some((s.center() + r * s.radius(), r))
            }
            FaceSurface::Torus(t) => {
                let (r, _) = ray(t.center(), t.z_axis())?;
                let ring = t.center() + r * t.major_radius();
                let d = (x - ring).normalize().ok()?;
                Some((ring + d * t.minor_radius(), d))
            }
            FaceSurface::Nurbs(_) => None,
        }
    }

    /// The surface's point nearest to `x`, which lies near the point at `uv`,
    /// and its own unit normal there.
    pub fn foot_by(&self, x: Point3, uv: (f64, f64)) -> Option<(Point3, Vec3)> {
        if !self.is_spline() {
            return self.foot(x);
        }
        let mut at = uv;
        for _ in 0..4 {
            let (p, du, dv) = self.first_order(at.0, at.1);
            let n = du.cross(dv);
            let (to, square) = (x - p, n.length_squared());
            at.0 += to.cross(dv).dot(n) / square;
            at.1 += du.cross(to).dot(n) / square;
        }
        let (p, ..) = self.first_order(at.0, at.1);
        self.normal(at.0, at.1).map(|n| (p, n))
    }

    /// Whether two points near the one at `uv` lie on different sides of the
    /// surface, each farther than `near` from it.
    pub fn parts(&self, points: [Point3; 2], uv: (f64, f64), near: f64) -> bool {
        let height = |x: Point3| self.foot_by(x, uv).map(|(p, n)| (x - p).dot(n));
        matches!(
            points.map(height),
            [Some(a), Some(b)] if a.abs().min(b.abs()) > near && (a > 0.0) != (b > 0.0)
        )
    }

    /// The surface's own unit normal at a point on it with chart parameters
    /// `uv`.
    pub fn normal_at(&self, x: Point3, uv: (f64, f64)) -> Option<Vec3> {
        if self.is_spline() {
            return self.normal(uv.0, uv.1);
        }
        self.foot(x).map(|(_, n)| n)
    }

    /// The unit normal out of the solid.
    pub fn outward_at(&self, x: Point3, uv: (f64, f64)) -> Option<Vec3> {
        self.normal_at(x, uv)
            .map(|n| if self.reversed { -n } else { n })
    }

    /// How near a knot a parameter counts as on it.
    fn on_knot(&self, axis: usize) -> f64 {
        let knots = &self.knots[axis];
        1e-9 * (knots.last().unwrap_or(&0.0) - knots.first().unwrap_or(&0.0)).abs()
            + 1e-12 * knots.last().map_or(0.0, |x| x.abs())
    }

    pub const fn is_spline(&self) -> bool {
        matches!(self.surface, FaceSurface::Nurbs(_))
    }

    /// Whether a point on the surface, at `uv` of its chart, lies on a patch
    /// widened by `slack` of its size.
    pub fn holds(&self, patch: &Patch, uv: (f64, f64), slack: f64) -> bool {
        let (period_u, period_v) = self.periods();
        let within = |x: f64, (a, b): (f64, f64), period: Option<f64>| {
            let slack = slack * (b - a);
            let x = period.map_or(x, |p| x - ((x - 0.5 * (a + b)) / p).round() * p);
            (a - slack..=b + slack).contains(&x)
        };
        // Every meridian of a ball runs through its poles.
        let pole = matches!(self.surface, FaceSurface::Sphere(_))
            && FRAC_PI_2 - uv.1.abs() <= 1e-9 * (patch.v.1 - patch.v.0);
        (pole || within(uv.0, patch.u, period_u)) && within(uv.1, patch.v, period_v)
    }

    /// Chart parameters of a point on the surface.
    pub fn chart(&self, p: Point3) -> Option<(f64, f64)> {
        if let Some((origin, x, y)) = &self.frame {
            return Some(((p - *origin).dot(*x), (p - *origin).dot(*y)));
        }
        if self.is_spline()
            && let Some(at) = self
                .patches
                .iter()
                .find_map(|patch| self.settle_on(patch, p, 40))
        {
            return Some(at);
        }
        self.surface.project_point(p)
    }

    /// Where in `patch` a point of the surface lies. A solver started from
    /// afar may end on another turn of a coil: this one starts in a part so
    /// small that its tangent planes hardly turn, among those whose hulls
    /// hold the point.
    fn settle_on(&self, patch: &Patch, p: Point3, depth: u32) -> Option<(f64, f64)> {
        let hull = Box3::round(std::iter::once((&patch.corners[..], patch.fat)));
        if hull.apart(&Box3::round(std::iter::once((&[p][..], 0.0))), super::NEAR) {
            return None;
        }
        if patch.normal.is_bounded() && patch.normal.half < 0.3 {
            let (mut u, mut v) = (
                f64::midpoint(patch.u.0, patch.u.1),
                f64::midpoint(patch.v.0, patch.v.1),
            );
            for _ in 0..12 {
                let (at, du, dv) = self.first_order(u, v);
                let normal = du.cross(dv);
                let (gap, square) = (p - at, normal.length_squared());
                let step = (
                    gap.cross(dv).dot(normal) / square,
                    du.cross(gap).dot(normal) / square,
                );
                (u, v) = (u + step.0, v + step.1);
                let moved = (du * step.0).length() + (dv * step.1).length();
                if !moved.is_finite() {
                    break;
                }
                if moved <= 1e-12 * (1.0 + (p - Point3::new(0.0, 0.0, 0.0)).length()) {
                    let held = self.holds(patch, (u, v), 1e-3)
                        && (self.first_order(u, v).0 - p).length() <= super::NEAR;
                    if held && let Some(at) = self.within((u, v)) {
                        return Some(at);
                    }
                    break;
                }
            }
        }
        if depth == 0 || patch.size() < super::NEAR {
            return None;
        }
        self.halves(patch)
            .iter()
            .find_map(|half| self.settle_on(half, p, depth - 1))
    }

    /// The chart point inside the borders of a spline face, a whole period
    /// away on a closed one; `None` past a border.
    pub fn within(&self, at: (f64, f64)) -> Option<(f64, f64)> {
        let FaceSurface::Nurbs(n) = &self.surface else {
            return Some(at);
        };
        let one = |axis: usize, x: f64, (a, b): (f64, f64), closed: bool| {
            let near = self.on_knot(axis);
            if x >= a - near && x <= b + near {
                Some(x)
            } else {
                closed.then(|| a + (x - a).rem_euclid(b - a))
            }
        };
        Some((
            one(0, at.0, n.domain_u(), n.is_periodic_u())?,
            one(1, at.1, n.domain_v(), n.is_periodic_v())?,
        ))
    }

    /// Periods of the chart.
    pub fn periods(&self) -> (Option<f64>, Option<f64>) {
        let tau = std::f64::consts::TAU;
        match &self.surface {
            FaceSurface::Plane { .. } => (None, None),
            FaceSurface::Cylinder(_) | FaceSurface::Cone(_) | FaceSurface::Sphere(_) => {
                (Some(tau), None)
            }
            FaceSurface::Torus(_) => (Some(tau), Some(tau)),
            FaceSurface::Nurbs(n) => {
                let span = |(a, b): (f64, f64)| b - a;
                (
                    n.is_periodic_u().then(|| span(n.domain_u())),
                    n.is_periodic_v().then(|| span(n.domain_v())),
                )
            }
        }
    }

    pub fn halves(&self, patch: &Patch) -> [Patch; 2] {
        patch.halves().unwrap_or_else(|| {
            if patch.splits_u() {
                let mid = 0.5 * (patch.u.0 + patch.u.1);
                [
                    self.patch((patch.u.0, mid), patch.v),
                    self.patch((mid, patch.u.1), patch.v),
                ]
            } else {
                let mid = 0.5 * (patch.v.0 + patch.v.1);
                [
                    self.patch(patch.u, (patch.v.0, mid)),
                    self.patch(patch.u, (mid, patch.v.1)),
                ]
            }
        })
    }

    /// A rectangle of an analytic surface. The bilinear patch on its corners
    /// strays from it by at most `(du^2 |S_uu| + dv^2 |S_vv|) / 8`; `S_u`
    /// turns with `u` alone, and `S_v` by no more than `u` and `v` do.
    fn patch(&self, u: (f64, f64), v: (f64, f64)) -> Patch {
        let at = |u: f64, v: f64| self.first_order(u, v).0;
        let corners = [at(u.0, v.0), at(u.1, v.0), at(u.0, v.1), at(u.1, v.1)];
        let mid = (0.5 * (u.0 + u.1), 0.5 * (v.0 + v.1));
        let (_, along_u, along_v) = self.first_order(mid.0, mid.1);
        let (du, dv) = (u.1 - u.0, v.1 - v.0);
        let (bend_u, bend_v) = match &self.surface {
            FaceSurface::Plane { .. } | FaceSurface::Nurbs(_) => (0.0, 0.0),
            FaceSurface::Cylinder(c) => (c.radius(), 0.0),
            FaceSurface::Cone(c) => (c.radius_at(v.0).abs().max(c.radius_at(v.1).abs()), 0.0),
            FaceSurface::Sphere(s) => (s.radius() * lowest(v).cos(), s.radius()),
            FaceSurface::Torus(t) => (t.major_radius() + t.minor_radius(), t.minor_radius()),
        };
        let cone = |direction: Vec3, half: f64| {
            direction
                .normalize()
                .map_or(ANY, |axis| Cone { axis, half })
        };
        let flat = matches!(self.surface, FaceSurface::Plane { .. });
        let turn_u = if flat { 0.0 } else { 0.5 * du };
        let turn_v = match &self.surface {
            FaceSurface::Cone(_) => 0.5 * du,
            FaceSurface::Sphere(_) | FaceSurface::Torus(_) => 0.5 * (du + dv),
            FaceSurface::Plane { .. } | FaceSurface::Nurbs(_) | FaceSurface::Cylinder(_) => 0.0,
        };
        let (du_cone, dv_cone) = (cone(along_u, turn_u), cone(along_v, turn_v));
        Patch {
            u,
            v,
            corners,
            fat: (du * du * bend_u + dv * dv * bend_v) / 8.0,
            // Two points of a patch are square to a normal within this cone:
            // on a ball the one half way between them, on a ring by the cones
            // of both partials.
            normal: if flat || matches!(self.surface, FaceSurface::Torus(_)) {
                normal_cone(&du_cone, &dv_cone)
            } else {
                // Round the axis a normal turns with `u`, along a meridian
                // with `v`.
                let round = match &self.surface {
                    FaceSurface::Cone(c) => 0.5 * du * c.half_angle().sin().abs(),
                    FaceSurface::Sphere(_) => 0.5 * du * lowest(v).cos(),
                    FaceSurface::Plane { .. }
                    | FaceSurface::Nurbs(_)
                    | FaceSurface::Cylinder(_)
                    | FaceSurface::Torus(_) => 0.5 * du,
                };
                let rise = match &self.surface {
                    FaceSurface::Sphere(_) => 0.5 * dv,
                    FaceSurface::Plane { .. }
                    | FaceSurface::Nurbs(_)
                    | FaceSurface::Cylinder(_)
                    | FaceSurface::Cone(_)
                    | FaceSurface::Torus(_) => 0.0,
                };
                cone(self.surface.normal(mid.0, mid.1), round + rise + 1e-12)
            },
            du: du_cone,
            dv: dv_cone,
            shape: PatchShape::Analytic,
        }
    }
}

/// A face's trim, read once it is asked for.
pub(super) struct Trim<'a> {
    topo: &'a Topology,
    face: FaceId,
    read: std::cell::OnceCell<Option<PreparedFaceTrim<'a>>>,
    outline: std::cell::OnceCell<Option<Outline>>,
}

/// The boundary of a curved face in its chart, each wire run on over the
/// seams it crosses. The mark tells whether the stretch after a point is a
/// seam: with the face on both sides, it bounds nothing.
struct Outline {
    loops: Vec<Vec<((f64, f64), bool)>>,
    periods: (Option<f64>, Option<f64>),
}

impl Outline {
    /// Whether a chart point lies on the face. The face is on the left of its
    /// boundary, so the first boundary met on the way along an axis tells the
    /// side; `None` where that disagrees with how often one is met.
    fn holds(&self, at: (f64, f64)) -> Option<bool> {
        self.along(at, false)
            .or_else(|| self.along(at, true))
            .or_else(|| {
                // On a ring neither way may meet one. The way round the tube is
                // then all on one side: read it at a height a boundary passes.
                let mut bounded = false;
                for points in &self.loops {
                    for (i, &(a, seam)) in points.iter().enumerate() {
                        if seam {
                            continue;
                        }
                        bounded = true;
                        let b = points[(i + 1) % points.len()].0;
                        if i + 1 < points.len() && (b.1 - a.1).abs() > 0.0 {
                            return self.along((at.0, a.1.midpoint(b.1)), true);
                        }
                    }
                }
                (!bounded).then_some(true)
            })
    }

    /// Reads along `v`, or along `u`.
    fn along(&self, at: (f64, f64), by_u: bool) -> Option<bool> {
        let turn = |(u, v): (f64, f64)| if by_u { (v, u) } else { (u, v) };
        let ((x, y), (period_x, period_y)) = (
            turn(at),
            if by_u {
                (self.periods.1, self.periods.0)
            } else {
                self.periods
            },
        );
        // Through a corner of the boundary, which of its two stretches is met
        // hangs on the rounding of a period: pass beside it.
        let scale = 1e-10 * period_x.unwrap_or_else(|| 1.0 + x.abs());
        let clear = |x: f64| {
            self.loops.iter().flatten().all(|&(a, _)| {
                let off = turn(a).0 - x;
                let off = period_x.map_or(off, |p| off - (off / p).round() * p);
                off.abs() > 0.1 * scale
            })
        };
        let x = (0..8_i32)
            .map(|k| f64::from(k).mul_add(scale, x))
            .find(|&x| clear(x))
            .unwrap_or(x);
        let mut first: Option<(f64, bool)> = None;
        let mut met = 0_usize;
        for points in &self.loops {
            for (i, &(a, seam)) in points.iter().enumerate() {
                if seam {
                    continue;
                }
                let (a, b) = (turn(a), turn(points[(i + 1) % points.len()].0));
                // The last point runs on to the first a whole period away.
                let round = |a: f64, b: f64, period: Option<f64>| {
                    period.map_or(b, |p| b - ((b - a) / p).round() * p)
                };
                let b = if i + 1 == points.len() {
                    (round(a.0, b.0, period_x), round(a.1, b.1, period_y))
                } else {
                    b
                };
                let (low, high) = (a.0.min(b.0), a.0.max(b.0));
                let mut here = period_x.map_or(x, |p| x + ((low - x) / p).ceil() * p);
                while here < high || (here <= high && period_x.is_none()) {
                    if (a.0 <= here) != (b.0 <= here) {
                        let height = (b.1 - a.1).mul_add((here - a.0) / (b.0 - a.0), a.1) - y;
                        let height = period_y.map_or(height, |p| height.rem_euclid(p));
                        if height >= 0.0 {
                            met += 1;
                            if first.is_none_or(|(nearest, _)| height < nearest) {
                                first = Some((height, (b.0 < a.0) != by_u));
                            }
                        }
                    }
                    let Some(period) = period_x else { break };
                    here += period;
                }
            }
        }
        match (first, period_y) {
            (Some((_, inside)), Some(_)) => Some(inside),
            (Some((_, inside)), None) => (inside == (met % 2 == 1)).then_some(inside),
            (None, None) => Some(false),
            (None, Some(_)) => None,
        }
    }
}

impl<'a> Trim<'a> {
    pub const fn new(topo: &'a Topology, face: FaceId) -> Self {
        Self {
            topo,
            face,
            read: std::cell::OnceCell::new(),
            outline: std::cell::OnceCell::new(),
        }
    }

    /// `None` where the trim cannot be read.
    fn get(&self) -> Option<&PreparedFaceTrim<'a>> {
        self.read
            .get_or_init(|| PreparedFaceTrim::new(self.topo, self.face).ok())
            .as_ref()
    }
}

pub(super) struct Body {
    pub edges: Vec<EdgeG>,
    pub faces: Vec<FaceG>,
    /// Whether the faces' flags are to be applied for the wires, as they are
    /// stored, to run every edge both ways.
    pub flagged: bool,
    /// Whether some wires are stored clockwise, and turned here.
    pub turned: bool,
}

impl Body {
    /// The largest coordinate of any patch's corner.
    pub fn farthest(&self) -> f64 {
        self.faces
            .iter()
            .flat_map(|f| &f.patches)
            .flat_map(|p| p.corners)
            .flat_map(|c| c.0)
            .fold(0.0, |most, x| most.max(x.abs()))
    }

    /// Whether a point of a face's surface lies within its boundary.
    ///
    /// Near the boundary, and everywhere on a plane or a ball, the side of the
    /// nearest boundary point decides: the way there meets no other, and the
    /// trim's own test reads the boundary as chords.
    pub fn on_face(
        &self,
        face: usize,
        trim: &Trim<'_>,
        x: Point3,
        uv: (f64, f64),
        near: f64,
    ) -> Result<bool, Stop> {
        let data = &self.faces[face];
        let small = |radius: f64| 0.05 * radius;
        let room = match &data.surface {
            FaceSurface::Plane { .. } | FaceSurface::Sphere(_) => f64::INFINITY,
            FaceSurface::Cylinder(c) => small(c.radius()),
            FaceSurface::Cone(c) => {
                let to = x - c.apex();
                small((to - c.axis() * to.dot(c.axis())).length())
            }
            FaceSurface::Torus(t) => small(t.minor_radius()),
            FaceSurface::Nurbs(_) => {
                0.02 * data
                    .patches
                    .iter()
                    .map(Patch::size)
                    .fold(f64::INFINITY, f64::min)
            }
        };
        if let Some((away, side)) = self.nearest_boundary(face, x, room) {
            if away <= near {
                return stop("a crossing lies on a face's boundary");
            }
            match side {
                Some(side) => return Ok(side),
                None if room.is_infinite() => return stop("a boundary turns back on itself"),
                None => {}
            }
        }
        // The face as it is stored has its seam where this body's was turned
        // away from, and cannot tell a point on it.
        if let Some(outline) = trim.outline.get_or_init(|| self.outline(face)) {
            return outline
                .holds(uv)
                .ok_or_else(|| Stop::new("a point of a face that cannot be placed"));
        }
        let Some(trim) = trim.get() else {
            return stop("a face whose trim cannot be read");
        };
        Ok(trim.contains(x)?)
    }

    /// The boundary of a curved face in its chart; `None` where a point of it
    /// has no place there, as at a pole or a cone's tip.
    ///
    /// A solver started from afar may put a boundary point on another turn of
    /// a coil, so every point is held to its place, and stretches are halved
    /// until the chart's straight line runs beside the edge.
    fn outline(&self, face: usize) -> Option<Outline> {
        let data = &self.faces[face];
        let periods = data.periods();
        let least = data
            .patches
            .iter()
            .map(Patch::size)
            .fold(f64::INFINITY, f64::min);
        let fine = 0.004 * least;
        let place = |x: Point3| {
            let at = data.chart(x)?;
            ((data.first_order(at.0, at.1).0 - x).length() <= 10.0 * super::NEAR).then_some(at)
        };
        // The image of `at` nearest to `from`; `None` where that is in doubt.
        let beside = |at: (f64, f64), from: (f64, f64)| {
            let one = |x: f64, from: f64, period: Option<f64>| {
                let Some(p) = period else { return Some(x) };
                let x = x - ((x - from) / p).round() * p;
                ((x - from).abs() < 0.3 * p).then_some(x)
            };
            Some((one(at.0, from.0, periods.0)?, one(at.1, from.1, periods.1)?))
        };
        let mut loops = Vec::with_capacity(data.wires.len());
        for wire in &data.wires {
            let mut points: Vec<((f64, f64), bool)> = Vec::new();
            for &(edge, forward) in wire {
                let edge = &self.edges[edge];
                let seam = edge.uses.len() > 1 && edge.uses.iter().all(|u| u.face == face);
                let mut left: Vec<(Piece, u32)> =
                    edge.pieces.iter().map(|piece| (piece.clone(), 0)).collect();
                if forward {
                    left.reverse();
                }
                while let Some((piece, depth)) = left.pop() {
                    let ends = if forward {
                        piece.ends
                    } else {
                        [piece.ends[1], piece.ends[0]]
                    };
                    let halves = |left: &mut Vec<(Piece, u32)>| {
                        let [a, b] = edge.halves(&piece);
                        let (next, after) = if forward { (a, b) } else { (b, a) };
                        left.push((after, depth + 1));
                        left.push((next, depth + 1));
                    };
                    if points.len() + left.len() > 20_000 || depth > 40 {
                        return None;
                    }
                    if piece.size() > least || piece.fat > fine {
                        halves(&mut left);
                        continue;
                    }
                    let from = if let Some(&(last, _)) = points.last() {
                        beside(place(ends[0])?, last)?
                    } else {
                        place(ends[0])?
                    };
                    let straight =
                        place(ends[1])
                            .and_then(|to| beside(to, from))
                            .is_some_and(|to| {
                                let run = ends[1] - ends[0];
                                let length = run.length();
                                [0.25, 0.5, 0.75].iter().all(|share| {
                                    let at = (
                                        (to.0 - from.0).mul_add(*share, from.0),
                                        (to.1 - from.1).mul_add(*share, from.1),
                                    );
                                    let Some(at) = data.within(at) else {
                                        return false;
                                    };
                                    let off = data.first_order(at.0, at.1).0 - ends[0];
                                    off.cross(run).length() <= 2.0 * fine * length
                                })
                            });
                    if straight || piece.size() < 10.0 * super::NEAR {
                        points.push((from, seam));
                    } else {
                        halves(&mut left);
                    }
                }
            }
            loops.push(points);
        }
        Some(Outline { loops, periods })
    }

    /// How far the nearest boundary point of a face is from `x`, if nearer
    /// than `room`, and whether `x` lies on the face's side of it.
    fn nearest_boundary(&self, face: usize, x: Point3, room: f64) -> Option<(f64, Option<bool>)> {
        struct Chord {
            edge: usize,
            forward: bool,
            piece: Piece,
            foot: Point3,
            away: f64,
        }
        let read = |edge: usize, forward: bool, piece: Piece| {
            let run = piece.ends[1] - piece.ends[0];
            let along = (x - piece.ends[0]).dot(run) / run.length_squared();
            let foot = if along >= 1.0 {
                piece.ends[1]
            } else if along > 0.0 {
                piece.ends[0] + run * along
            } else {
                piece.ends[0]
            };
            Chord {
                edge,
                forward,
                away: (x - foot).length(),
                piece,
                foot,
            }
        };
        let mut live: Vec<Chord> = Vec::new();
        for &(edge, forward) in self.faces[face].wires.iter().flatten() {
            // A seam has the face on both sides.
            if self.edges[edge].uses.iter().all(|u| u.face == face) {
                continue;
            }
            for piece in &self.edges[edge].pieces {
                live.push(read(edge, forward, piece.clone()));
            }
        }
        let mut best = room;
        for _ in 0..100 {
            best = live
                .iter()
                .map(|c| c.away + c.piece.fat)
                .fold(best, f64::min);
            live.retain(|c| c.away - c.piece.fat <= best);
            let fine = 1e-4 * best;
            if live.iter().all(|c| c.piece.fat <= fine) {
                break;
            }
            let mut next = Vec::with_capacity(2 * live.len());
            for chord in live {
                if chord.piece.fat <= fine {
                    next.push(chord);
                } else {
                    for half in self.edges[chord.edge].halves(&chord.piece) {
                        next.push(read(chord.edge, chord.forward, half));
                    }
                }
            }
            live = next;
        }
        let nearest = live.iter().min_by(|a, b| a.away.total_cmp(&b.away))?;
        let data = &self.faces[face];
        let normal = data
            .chart(nearest.foot)
            .and_then(|uv| data.normal_at(nearest.foot, uv));
        let Some(normal) = normal else {
            return Some((nearest.away, None));
        };
        // At a corner, both its edges have a say.
        let mut inward = Vec3::new(0.0, 0.0, 0.0);
        for chord in &live {
            if (chord.foot - nearest.foot).length() <= 1e-3 * nearest.away {
                let run = (chord.piece.ends[1] - chord.piece.ends[0])
                    * if chord.forward { 1.0 } else { -1.0 };
                if let Ok(into) = normal.cross(run).normalize() {
                    inward += into;
                }
            }
        }
        let side = (x - nearest.foot).dot(inward) / (nearest.away * inward.length());
        Some((nearest.away, (side.abs() > 0.05).then_some(side > 0.0)))
    }

    /// Whether a patch of a face's surface lies wholly off the face: no edge
    /// of its boundary comes near the patch, and the middle is off the face.
    pub fn is_off(&self, face: usize, patch: &Patch, trim: &Trim<'_>) -> bool {
        let data = &self.faces[face];
        let at = (
            f64::midpoint(patch.u.0, patch.u.1),
            f64::midpoint(patch.v.0, patch.v.1),
        );
        let middle = data.first_order(at.0, at.1).0;
        let reach = patch
            .corners
            .iter()
            .map(|&corner| (corner - middle).length())
            .fold(patch.fat, |most, x| most.max(x + patch.fat));
        if self.beside_boundary(face, middle, reach + 2.0 * super::NEAR) {
            return false;
        }
        matches!(self.on_face(face, trim, middle, at, super::NEAR), Ok(false))
    }

    /// Whether a point lies within `near` of an edge that bounds the face.
    pub fn beside_boundary(&self, face: usize, x: Point3, near: f64) -> bool {
        let mut uses = self.faces[face].wires.iter().flatten();
        uses.any(|&(edge, _)| self.edges[edge].is_beside(x, near))
    }

    /// Whether the two faces of an edge meet there at an angle whose sine is
    /// past `least`, rather than run on as one.
    pub fn creases(&self, edge: &EdgeG, at: Point3, least: f64) -> bool {
        let [a, b] = edge.uses[..] else { return false };
        let normal = |u: Use| {
            let face = &self.faces[u.face];
            let normal = if face.is_spline() {
                face.normal_at(at, face.chart(at)?)
            } else {
                face.foot(at).map(|(_, n)| n)
            };
            normal?.normalize().ok()
        };
        matches!((normal(a), normal(b)), (Some(a), Some(b)) if a.cross(b).length() > least)
    }

    /// The diagonal of the box round the corners of every patch.
    pub fn extent(&self) -> f64 {
        let mut span = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for patch in self.faces.iter().flat_map(|f| &f.patches) {
            for corner in patch.corners {
                for k in 0..3 {
                    span.0[k] = span.0[k].min(corner.0[k]);
                    span.1[k] = span.1[k].max(corner.0[k]);
                }
            }
        }
        (0..3)
            .map(|k| (span.1[k] - span.0[k]).powi(2))
            .sum::<f64>()
            .sqrt()
    }

    /// The faces and edges of a solid's boundary, without the faces' patches.
    pub fn unpatched(topo: &Topology, solid: SolidId) -> Result<Self, Stop> {
        let mut body = Self {
            edges: Vec::new(),
            faces: Vec::new(),
            flagged: true,
            turned: false,
        };
        let mut edge_of: DetHashMap<EdgeId, usize> = DetHashMap::default();
        let data = topo.solid(solid)?;
        for shell in std::iter::once(data.outer_shell()).chain(data.inner_shells().iter().copied())
        {
            for &face in topo.shell(shell)?.faces() {
                body.read_face(topo, face, &mut edge_of)?;
            }
        }
        Ok(body)
    }

    /// Whether every edge is run once each way by its faces' wires, as they are
    /// stored or, where `flagged`, once each face's flag is applied.
    pub fn is_run_both_ways(&self, flagged: bool) -> bool {
        self.edges
            .iter()
            .all(|edge| matches!(edge.uses[..], [a, b] if self.sense(a, flagged) != self.sense(b, flagged)))
    }

    fn sense(&self, run: Use, flagged: bool) -> bool {
        run.forward != (flagged && self.faces[run.face].reversed)
    }

    /// Whether the two faces of every edge run it opposite ways, or would
    /// with some whole wires turned round. A boolean may store one wire of a
    /// face the other way than the rest: it turns the holes of flat faces
    /// last, and leaves those of a ball and the outline of a wall with a ring
    /// that touches it. A face with every wire turned faces the wrong way.
    pub fn faces_agree(&self, flagged: bool) -> bool {
        let clash = |edge: usize| {
            let uses = &self.edges[edge].uses;
            matches!(uses[..], [a, b] if self.sense(a, flagged) == self.sense(b, flagged))
        };
        let slit = |edge: usize| {
            let uses = &self.edges[edge].uses;
            uses.iter().all(|u| u.face == uses[0].face)
        };
        let mut turned = vec![false; self.edges.len()];
        for face in &self.faces {
            let whole =
                |wire: &Vec<(usize, bool)>| wire.iter().all(|&(edge, _)| clash(edge) || slit(edge));
            let outline = !face.wires.iter().skip(1).all(whole);
            let from = usize::from(!outline);
            for wire in face.wires.iter().skip(from).filter(|wire| whole(wire)) {
                for &(edge, _) in wire {
                    turned[edge] |= clash(edge);
                }
            }
        }
        (0..self.edges.len()).all(|edge| turned[edge] || !clash(edge))
    }

    /// The faces and edges of a solid's boundary, every edge of it run both
    /// ways, and every wire turned to run counter-clockwise about its
    /// surface's own normal.
    pub fn read(topo: &Topology, solid: SolidId) -> Result<Self, Stop> {
        let mut body = Self::unpatched(topo, solid)?;
        body.flagged = body.is_run_both_ways(true);
        if !body.flagged && !body.is_run_both_ways(false) {
            return stop("an edge is not run both ways by two boundaries");
        }
        for face in 0..body.faces.len() {
            let patches = body.patches(topo, face)?;
            body.faces[face].patches = patches;
        }
        body.turn_wires()?;
        Ok(body)
    }

    /// Turns the wires of the faces that are stored the other way round, as a
    /// clockwise profile leaves them.
    ///
    /// The faces of a shell agree on every edge, so one flat face tells for
    /// all: its outer wire has an area about its normal. A shell without one
    /// is taken as it is stored.
    fn turn_wires(&mut self) -> Result<(), Stop> {
        let mut beside: Vec<Vec<usize>> = vec![Vec::new(); self.faces.len()];
        for edge in &self.edges {
            if let [a, b] = edge.uses[..] {
                beside[a.face].push(b.face);
                beside[b.face].push(a.face);
            }
        }
        let mut seen = vec![false; self.faces.len()];
        let mut turned = seen.clone();
        for first in 0..self.faces.len() {
            if std::mem::replace(&mut seen[first], true) {
                continue;
            }
            let mut shell = vec![first];
            let mut next = 0;
            while let Some(&face) = shell.get(next) {
                next += 1;
                for &other in &beside[face] {
                    if !std::mem::replace(&mut seen[other], true) {
                        shell.push(other);
                    }
                }
            }
            let flag = |face: usize| !self.flagged && self.faces[face].reversed;
            let mut told = shell
                .iter()
                .filter_map(|&face| self.is_run_backwards(face).map(|back| back != flag(face)));
            let back = told.next().unwrap_or(false);
            if told.any(|other| other != back) {
                return stop("a flat face stored the other way round than its neighbours");
            }
            for &face in shell.iter().filter(|&&face| back != flag(face)) {
                turned[face] = true;
            }
        }
        for face in (0..turned.len()).filter(|&face| turned[face]) {
            for wire in &mut self.faces[face].wires {
                wire.reverse();
                for (_, forward) in wire {
                    *forward = !*forward;
                }
            }
        }
        for side in self.edges.iter_mut().flat_map(|edge| &mut edge.uses) {
            side.forward ^= turned[side.face];
        }
        self.turned = turned.contains(&true);
        Ok(())
    }

    /// Whether the outer wire of a flat face runs clockwise about the plane's
    /// own normal; `None` for other faces.
    fn is_run_backwards(&self, face: usize) -> Option<bool> {
        let (_, x, y) = self.faces[face].frame?;
        let normal = x.cross(y) * self.faces[face].sense;
        let outer = self.faces[face].wires.first()?;
        let from = self.edges[outer.first()?.0].points[0];
        let mut area = 0.0;
        for &(edge, forward) in outer {
            let edge = &self.edges[edge];
            for piece in &edge.pieces {
                let stops = [0.0, 0.25, 0.5, 0.75, 1.0]
                    .map(|share| edge.point((piece.s1 - piece.s0).mul_add(share, piece.s0)) - from);
                for run in stops.windows(2) {
                    let part = run[0].cross(run[1]).dot(normal);
                    area += if forward { part } else { -part };
                }
            }
        }
        Some(area < 0.0)
    }

    fn read_face(
        &mut self,
        topo: &Topology,
        id: FaceId,
        edge_of: &mut DetHashMap<EdgeId, usize>,
    ) -> Result<(), Stop> {
        let face = topo.face(id)?;
        let index = self.faces.len();
        let mut wires = Vec::new();
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            if matches!(face.surface(), FaceSurface::Torus(_))
                && wire == face.outer_wire()
                && drawn_to_a_point(topo, wire)?
            {
                // A whole ring, less the inside of its other wires.
                continue;
            }
            let mut uses = Vec::new();
            for oriented in topo.wire(wire)?.edges() {
                let edge = if let Some(&edge) = edge_of.get(&oriented.edge()) {
                    edge
                } else {
                    let edge = self.read_edge(topo, oriented.edge())?;
                    edge_of.insert(oriented.edge(), edge);
                    edge
                };
                self.edges[edge].uses.push(Use {
                    face: index,
                    forward: oriented.is_forward(),
                });
                uses.push((edge, oriented.is_forward()));
            }
            wires.push(uses);
        }
        let surface = face.surface().clone();
        let frame = if let FaceSurface::Plane { normal, d } = &surface {
            let normal = normal
                .normalize()
                .map_err(|_| Stop::new("a plane without a normal"))?;
            // Near the face, so a far placement does not round its chart.
            let near = self.edges[wires[0][0].0].points[0];
            let origin = near - normal * ((near - Point3::new(0.0, 0.0, 0.0)).dot(normal) - d);
            let frame = remus_math::frame::Frame3::from_normal(origin, normal)
                .map_err(|_| Stop::new("a plane without a frame"))?;
            Some((origin, frame.x, frame.y))
        } else {
            None
        };
        let knots = if let FaceSurface::Nurbs(n) = &surface {
            let distinct = |knots: &[f64], (a, b): (f64, f64)| {
                let mut kept: Vec<f64> = knots
                    .iter()
                    .copied()
                    .filter(|x| (a..=b).contains(x))
                    .collect();
                kept.dedup();
                kept
            };
            [
                distinct(n.knots_u(), n.domain_u()),
                distinct(n.knots_v(), n.domain_v()),
            ]
        } else {
            [Vec::new(), Vec::new()]
        };
        self.faces.push(FaceG {
            id,
            knots,
            surface,
            frame,
            reversed: face.is_reversed(),
            sense: 1.0,
            wires,
            patches: Vec::new(),
        });
        Ok(())
    }

    fn read_edge(&mut self, topo: &Topology, id: EdgeId) -> Result<usize, Stop> {
        let edge = topo.edge(id)?;
        let points = [
            topo.vertex(edge.start())?.point(),
            topo.vertex(edge.end())?.point(),
        ];
        let trim = edge
            .strict_domain()
            .map_err(|e| Stop::new(&format!("an edge without a domain: {e}")))?;
        let mut read = EdgeG {
            curve: edge.curve().clone(),
            points,
            trim,
            pieces: Vec::new(),
            uses: Vec::new(),
        };
        read.pieces = match &read.curve {
            EdgeCurve::Line => vec![read.arc(0.0, 1.0)],
            EdgeCurve::NurbsCurve(curve) => bezier_pieces(curve, trim)?,
            EdgeCurve::Circle(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => read.conic_pieces(),
        };
        self.edges.push(read);
        Ok(self.edges.len() - 1)
    }

    /// The patches that cover a face, its trims included.
    fn patches(&mut self, topo: &Topology, index: usize) -> Result<Vec<Patch>, Stop> {
        let face = &self.faces[index];
        let boundary = |read: &dyn Fn(Point3) -> f64| {
            let mut span = (f64::INFINITY, f64::NEG_INFINITY);
            for &(edge, _) in face.wires.iter().flatten() {
                for piece in &self.edges[edge].pieces {
                    for end in piece.ends {
                        let at = read(end);
                        span.0 = span.0.min(at - piece.fat);
                        span.1 = span.1.max(at + piece.fat);
                    }
                }
            }
            let pad = 1e-6 * (span.1 - span.0) + 1e-9;
            (span.0 - pad, span.1 + pad)
        };
        let grid = |u: (f64, f64), nu: u32, v: (f64, f64), nv: u32| {
            let cut = |(a, b): (f64, f64), n: u32, i: u32| {
                (b - a).mul_add(f64::from(i) / f64::from(n), a)
            };
            let mut patches = Vec::new();
            for i in 0..nu {
                for j in 0..nv {
                    patches.push(face.patch(
                        (cut(u, nu, i), cut(u, nu, i + 1)),
                        (cut(v, nv, j), cut(v, nv, j + 1)),
                    ));
                }
            }
            patches
        };
        let round = (0.0, std::f64::consts::TAU);
        let patches = match &face.surface {
            FaceSurface::Plane { .. } => {
                let Some((origin, x, y)) = face.frame else {
                    return stop("a plane without a frame");
                };
                let u = boundary(&|p| (p - origin).dot(x));
                let v = boundary(&|p| (p - origin).dot(y));
                grid(u, 1, v, 1)
            }
            FaceSurface::Cylinder(c) => {
                let v = boundary(&|p| (p - c.origin()).dot(c.axis()));
                grid(round, 8, v, 1)
            }
            FaceSurface::Cone(c) => {
                let rise = (c.evaluate(0.0, 1.0) - c.apex()).dot(c.axis());
                let mut v = boundary(&|p| (p - c.apex()).dot(c.axis()) / rise);
                if v.0 * rise < 0.0 || rise <= 0.0 {
                    v.0 = if v.0 > -1e-5 * v.1 { 0.0 } else { v.0 };
                }
                if remus_check::util::cone_face_may_hold_apex(topo, face.id)? {
                    v = (v.0.min(0.0), v.1.max(0.0));
                }
                if v.0 < 0.0 {
                    return stop("a cone face past its apex");
                }
                grid(round, 8, v, 1)
            }
            FaceSurface::Sphere(_) => grid(round, 8, (-FRAC_PI_2, FRAC_PI_2), 4),
            FaceSurface::Torus(_) => grid(round, 8, (-PI, PI), 8),
            FaceSurface::Nurbs(n) => surface_to_bezier_patches(n)?
                .iter()
                .map(|patch| {
                    let (points, weights) =
                        (patch.surface.control_points(), patch.surface.weights());
                    let poles = points
                        .iter()
                        .zip(weights)
                        .map(|(row, w)| row.iter().zip(w).map(|(&p, &w)| pole(p, w)).collect())
                        .collect();
                    Patch::bezier(patch.u_range, patch.v_range, poles)
                })
                .collect(),
        };
        let probe = &patches[patches.len() / 2];
        let (u, v) = (0.5 * (probe.u.0 + probe.u.1), 0.5 * (probe.v.0 + probe.v.1));
        let against = face
            .normal(u, v)
            .ok_or_else(|| Stop::new("a surface without a normal"))?
            .dot(face.surface.normal(u, v));
        self.faces[index].sense = against.signum();
        Ok(patches)
    }
}

/// Whether a wire is a ring's two seams, each run both ways, with no geometry
/// of their own.
fn drawn_to_a_point(topo: &Topology, wire: remus_topology::wire::WireId) -> Result<bool, Stop> {
    for used in topo.wire(wire)?.edges() {
        let edge = topo.edge(used.edge())?;
        if edge.start() != edge.end() || !matches!(edge.curve(), EdgeCurve::Line) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The latitude of a stretch nearest the equator.
fn lowest((from, to): (f64, f64)) -> f64 {
    if from * to <= 0.0 {
        0.0
    } else {
        from.abs().min(to.abs())
    }
}

fn pole(p: Point3, w: f64) -> Pole {
    [p.x() * w, p.y() * w, p.z() * w, w]
}

/// The Bezier pieces of a spline between the ends of its trim.
fn bezier_pieces(curve: &NurbsCurve, trim: (f64, f64)) -> Result<Vec<Piece>, Stop> {
    let (low, high) = (trim.0.min(trim.1), trim.0.max(trim.1));
    let domain = curve.domain();
    let near = 1e-12 * (domain.1 - domain.0);
    let mut part = curve.clone();
    if high < domain.1 - near {
        part = curve_split(&part, high)?.0;
    }
    if low > domain.0 + near {
        part = curve_split(&part, low)?.1;
    }
    let mut pieces: Vec<Piece> = curve_to_bezier_segments(&part)?
        .iter()
        .map(|segment| {
            let (a, b) = segment.domain();
            let at = |t: f64| ((t - trim.0) / (trim.1 - trim.0)).clamp(0.0, 1.0);
            let mut poles: Vec<Pole> = segment
                .control_points()
                .iter()
                .zip(segment.weights())
                .map(|(&p, &w)| pole(p, w))
                .collect();
            let (mut s0, mut s1) = (at(a), at(b));
            if s1 < s0 {
                poles.reverse();
                std::mem::swap(&mut s0, &mut s1);
            }
            Piece::bezier(s0, s1, poles)
        })
        .collect();
    if trim.1 < trim.0 {
        pieces.reverse();
    }
    Ok(pieces)
}

#[cfg(test)]
mod tests {
    use super::Outline;
    use std::f64::consts::TAU;

    fn ring(loops: Vec<Vec<((f64, f64), bool)>>) -> Outline {
        Outline {
            loops,
            periods: (Some(TAU), Some(TAU)),
        }
    }

    /// The boundary of a patch of a ring, run round it on its left, or round
    /// the hole it leaves.
    fn patch(hole: bool) -> Vec<((f64, f64), bool)> {
        let mut corners = [(1.0, 2.0), (1.5, 2.0), (1.5, 2.6), (1.0, 2.6)];
        if hole {
            corners.reverse();
        }
        corners.into_iter().map(|at| (at, false)).collect()
    }

    /// Beside a patch of a ring both the way round the tube and the way round
    /// the ring pass it by.
    #[test]
    fn a_point_of_a_ring_is_placed_wherever_its_boundary_lies() {
        // Beside it, in line with it along the ring, round the tube, and in it.
        let at = [
            ((4.0, 5.0), false),
            ((4.0, 2.3), false),
            ((1.2, 5.0), false),
            ((1.2, 2.3), true),
        ];
        for (at, inside) in at {
            assert_eq!(ring(vec![patch(false)]).holds(at), Some(inside), "{at:?}");
            assert_eq!(ring(vec![patch(true)]).holds(at), Some(!inside), "{at:?}");
        }
        // A whole ring is bounded by nothing but its seams.
        let seams = [(0.0, 0.0), (TAU, 0.0), (TAU, TAU), (0.0, TAU)];
        let seams = seams.into_iter().map(|at| (at, true)).collect();
        assert_eq!(ring(vec![seams]).holds((4.0, 5.0)), Some(true));
    }
}
