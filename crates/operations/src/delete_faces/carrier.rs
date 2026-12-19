//! Kept faces' carriers and the exact curves where two of them meet.
//!
//! A kept face is grown over its own carrier, a whole analytic surface
//! (plane, cylinder, cone, sphere or torus). Two carriers that become
//! neighbours meet along the exact curves listed by [`branches`]; a pair
//! with no closed form here is refused by the caller, never sampled. A wound
//! vertex that slides into the gap does so along a kept edge's own curve
//! (a line, circle or ellipse), stopping where [`first_hit`] says it meets
//! another kept carrier.

use std::f64::consts::{PI, TAU};

use remus_math::analytic_intersection::{
    AnalyticSurface, ExactIntersectionCurve, exact_cone_cone, exact_cone_cylinder,
    exact_cone_sphere, exact_cylinder_cylinder, exact_plane_analytic, exact_sphere_cylinder,
    exact_sphere_sphere, exact_torus_cone, exact_torus_cylinder, exact_torus_sphere,
    exact_torus_torus, intersect_line_torus,
};
use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::surfaces::{ConicalSurface, CylindricalSurface, SphericalSurface, ToroidalSurface};
use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{Face, FaceSurface};

/// Smallest sine between two directions read as distinct.
const MIN_SINE: f64 = 1e-6;

/// Largest `1 - n₁ · n₂` of unit vectors read as one direction.
const SAME_DIRECTION: f64 = 1e-9;

/// A plane: its outward unit normal and a point of the face.
#[derive(Debug, Clone, Copy)]
pub(super) struct Plane {
    pub(super) normal: Vec3,
    pub(super) anchor: Point3,
}

impl Plane {
    pub(super) fn offset(&self, point: Point3) -> f64 {
        self.normal.dot(point - self.anchor)
    }

    pub(super) fn holds(&self, point: Point3, eps: f64) -> bool {
        self.offset(point).abs() <= eps
    }

    /// The same plane, either side.
    pub(super) fn coplanar(&self, other: &Self, eps: f64) -> bool {
        1.0 - self.normal.dot(other.normal).abs() <= SAME_DIRECTION && self.holds(other.anchor, eps)
    }

    /// The same plane and the same outward side.
    pub(super) fn same_class(&self, other: &Self, eps: f64) -> bool {
        1.0 - self.normal.dot(other.normal) <= SAME_DIRECTION && self.holds(other.anchor, eps)
    }
}

/// A kept face's carrier and the side of it the face's material lies on.
#[derive(Debug, Clone)]
pub(super) enum Carrier {
    /// A plane, its normal pointing out of the material.
    Plane(Plane),
    /// A curved analytic carrier; `reversed` when the face's material lies
    /// on the side the surface's own normal points to.
    Curved { surface: Curved, reversed: bool },
}

/// A curved analytic carrier.
#[derive(Debug, Clone)]
pub(super) enum Curved {
    Cylinder(CylindricalSurface),
    Cone(ConicalSurface),
    Sphere(SphericalSurface),
    Torus(ToroidalSurface),
}

fn same_direction(a: Vec3, b: Vec3) -> bool {
    1.0 - a.dot(b) <= SAME_DIRECTION
}

fn parallel(a: Vec3, b: Vec3) -> bool {
    a.cross(b).length() <= MIN_SINE
}

/// Distance from `point` to the line through `origin` along unit `axis`.
fn from_axis(point: Point3, origin: Point3, axis: Vec3) -> f64 {
    (point - origin).cross(axis).length()
}

impl Curved {
    pub(super) const fn kind(&self) -> &'static str {
        match self {
            Self::Cylinder(_) => "cylinder",
            Self::Cone(_) => "cone",
            Self::Sphere(_) => "sphere",
            Self::Torus(_) => "torus",
        }
    }

    fn analytic(&self) -> AnalyticSurface<'_> {
        match self {
            Self::Cylinder(s) => AnalyticSurface::Cylinder(s),
            Self::Cone(s) => AnalyticSurface::Cone(s),
            Self::Sphere(s) => AnalyticSurface::Sphere(s),
            Self::Torus(s) => AnalyticSurface::Torus(s),
        }
    }

    /// The level set `implicit = level` as a surface of the same kind, or
    /// `None` when that set is empty (a level below minus the radius of a
    /// cylinder, sphere or tube). Each implicit is a signed distance
    /// (exactly, on a cone, off its lower nappe), so the level set is the
    /// offset surface: radius (or tube) grown by `level`, or a cone's apex
    /// moved `level / cos a` back along its axis.
    pub(super) fn level_set(&self, level: f64) -> Option<Carrier> {
        let surface = match self {
            Self::Cylinder(c) => Self::Cylinder(
                CylindricalSurface::new(c.origin(), c.axis(), c.radius() + level).ok()?,
            ),
            Self::Sphere(s) => {
                Self::Sphere(SphericalSurface::new(s.center(), s.radius() + level).ok()?)
            }
            Self::Torus(t) => Self::Torus(
                ToroidalSurface::with_axis(
                    t.center(),
                    t.major_radius(),
                    t.minor_radius() + level,
                    t.z_axis(),
                )
                .ok()?,
            ),
            Self::Cone(c) => {
                let cos_a = c.half_angle().cos();
                if cos_a <= 0.0 {
                    return None;
                }
                Self::Cone(
                    ConicalSurface::new(
                        c.apex() - c.axis() * (level / cos_a),
                        c.axis(),
                        c.half_angle(),
                    )
                    .ok()?,
                )
            }
        };
        Some(Carrier::Curved {
            surface,
            reversed: false,
        })
    }

    /// Signed implicit value: zero on the surface, a length near it.
    pub(super) fn implicit(&self, point: Point3) -> f64 {
        match self {
            Self::Cylinder(c) => from_axis(point, c.origin(), c.axis()) - c.radius(),
            Self::Sphere(s) => (point - s.center()).length() - s.radius(),
            Self::Cone(c) => {
                let q = point - c.apex();
                let h = q.dot(c.axis());
                let rho = (q - c.axis() * h).length();
                let (sin_a, cos_a) = c.half_angle().sin_cos();
                rho * sin_a - h * cos_a
            }
            Self::Torus(t) => {
                let q = point - t.center();
                let z = q.dot(t.z_axis());
                let rho = (q - t.z_axis() * z).length();
                (rho - t.major_radius()).hypot(z) - t.minor_radius()
            }
        }
    }

    /// Distance from `point` to the surface.
    pub(super) fn distance(&self, point: Point3) -> f64 {
        match self {
            Self::Cone(c) => {
                let q = point - c.apex();
                let h = q.dot(c.axis());
                let rho = (q - c.axis() * h).length();
                let (sin_a, cos_a) = c.half_angle().sin_cos();
                if rho * cos_a + h * sin_a >= 0.0 {
                    (rho * sin_a - h * cos_a).abs()
                } else {
                    rho.hypot(h)
                }
            }
            other => other.implicit(point).abs(),
        }
    }

    /// The same surface.
    fn same_surface(&self, other: &Self, eps: f64) -> bool {
        match (self, other) {
            (Self::Cylinder(a), Self::Cylinder(b)) => {
                parallel(a.axis(), b.axis())
                    && from_axis(b.origin(), a.origin(), a.axis()) <= eps
                    && (a.radius() - b.radius()).abs() <= eps
            }
            (Self::Cone(a), Self::Cone(b)) => {
                same_direction(a.axis(), b.axis())
                    && (a.apex() - b.apex()).length() <= eps
                    && (a.half_angle() - b.half_angle()).abs() <= MIN_SINE
            }
            (Self::Sphere(a), Self::Sphere(b)) => {
                (a.center() - b.center()).length() <= eps && (a.radius() - b.radius()).abs() <= eps
            }
            (Self::Torus(a), Self::Torus(b)) => {
                parallel(a.z_axis(), b.z_axis())
                    && (a.center() - b.center()).length() <= eps
                    && (a.major_radius() - b.major_radius()).abs() <= eps
                    && (a.minor_radius() - b.minor_radius()).abs() <= eps
            }
            _ => false,
        }
    }

    /// The axis a closed curve on the surface can wind about, and for a
    /// torus its core circle (centre, axis, major radius) for the tube's
    /// winding.
    pub(super) fn axis(&self) -> Option<(Point3, Vec3)> {
        match self {
            Self::Cylinder(c) => Some((c.origin(), c.axis())),
            Self::Cone(c) => Some((c.apex(), c.axis())),
            Self::Torus(t) => Some((t.center(), t.z_axis())),
            Self::Sphere(_) => None,
        }
    }
}

impl Carrier {
    /// The carrier of `face`, its first vertex `anchor` a point of it; `None`
    /// for a NURBS face.
    pub(super) fn of_face(face: &Face, anchor: Point3) -> Option<Self> {
        let surface = match face.surface() {
            FaceSurface::Plane { normal, .. } => {
                let normal = normal.normalize().ok()?;
                let normal = if face.is_reversed() { -normal } else { normal };
                return Some(Self::Plane(Plane { normal, anchor }));
            }
            FaceSurface::Cylinder(s) => Curved::Cylinder(s.clone()),
            FaceSurface::Cone(s) => Curved::Cone(s.clone()),
            FaceSurface::Sphere(s) => Curved::Sphere(s.clone()),
            FaceSurface::Torus(s) => Curved::Torus(s.clone()),
            FaceSurface::Nurbs(_) => return None,
        };
        Some(Self::Curved {
            surface,
            reversed: face.is_reversed(),
        })
    }

    pub(super) const fn plane(&self) -> Option<&Plane> {
        match self {
            Self::Plane(plane) => Some(plane),
            Self::Curved { .. } => None,
        }
    }

    pub(super) const fn curved(&self) -> Option<&Curved> {
        match self {
            Self::Plane(_) => None,
            Self::Curved { surface, .. } => Some(surface),
        }
    }

    pub(super) const fn kind(&self) -> &'static str {
        match self {
            Self::Plane(_) => "plane",
            Self::Curved { surface, .. } => surface.kind(),
        }
    }

    pub(super) fn distance(&self, point: Point3) -> f64 {
        match self {
            Self::Plane(plane) => plane.offset(point).abs(),
            Self::Curved { surface, .. } => surface.distance(point),
        }
    }

    pub(super) fn holds(&self, point: Point3, eps: f64) -> bool {
        self.distance(point) <= eps
    }

    /// The same surface, either side.
    pub(super) fn same_surface(&self, other: &Self, eps: f64) -> bool {
        match (self, other) {
            (Self::Plane(a), Self::Plane(b)) => a.coplanar(b, eps),
            (Self::Curved { surface: a, .. }, Self::Curved { surface: b, .. }) => {
                a.same_surface(b, eps)
            }
            _ => false,
        }
    }

    /// The same surface and the same material side.
    pub(super) fn same_class(&self, other: &Self, eps: f64) -> bool {
        match (self, other) {
            (Self::Plane(a), Self::Plane(b)) => a.same_class(b, eps),
            (
                Self::Curved {
                    surface: a,
                    reversed: ra,
                },
                Self::Curved {
                    surface: b,
                    reversed: rb,
                },
            ) => ra == rb && a.same_surface(b, eps),
            _ => false,
        }
    }
}

/// One exact branch of two carriers' intersection.
#[derive(Debug, Clone)]
pub(super) enum Branch {
    /// A whole line; parameter is the signed distance from `point` along
    /// the unit `direction`.
    Line {
        point: Point3,
        direction: Vec3,
    },
    Circle(Circle3D),
    Ellipse(Ellipse3D),
}

impl Branch {
    pub(super) fn eval(&self, t: f64) -> Point3 {
        match self {
            Self::Line { point, direction } => *point + *direction * t,
            Self::Circle(c) => c.evaluate(t),
            Self::Ellipse(e) => e.evaluate(t),
        }
    }

    pub(super) fn param(&self, p: Point3) -> f64 {
        match self {
            Self::Line { point, direction } => (p - *point).dot(*direction),
            Self::Circle(c) => c.project(p),
            Self::Ellipse(e) => e.project(p),
        }
    }

    /// Distance from `p` to the curve (for a conic, to its point at `p`'s
    /// angle, which bounds the distance from above).
    pub(super) fn distance(&self, p: Point3) -> f64 {
        (self.eval(self.param(p)) - p).length()
    }

    pub(super) const fn closed(&self) -> bool {
        !matches!(self, Self::Line { .. })
    }

    pub(super) fn edge_curve(&self) -> EdgeCurve {
        match self {
            Self::Line { .. } => EdgeCurve::Line,
            Self::Circle(c) => EdgeCurve::Circle(c.clone()),
            Self::Ellipse(e) => EdgeCurve::Ellipse(e.clone()),
        }
    }

    /// The branch an edge's curve lies on, for a line, circle or ellipse.
    pub(super) fn of_edge(curve: &EdgeCurve, start: Point3, end: Point3) -> Option<Self> {
        match curve {
            EdgeCurve::Line => {
                let direction = (end - start).normalize().ok()?;
                Some(Self::Line {
                    point: start,
                    direction,
                })
            }
            EdgeCurve::Circle(c) => Some(Self::Circle(c.clone())),
            EdgeCurve::Ellipse(e) => Some(Self::Ellipse(e.clone())),
            EdgeCurve::NurbsCurve(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => None,
        }
    }
}

/// A piece of a branch: from parameter `start`, `sweep` along it (negative
/// against the branch's own direction).
#[derive(Debug, Clone)]
pub(super) struct Arc {
    pub(super) branch: Branch,
    pub(super) start: f64,
    pub(super) sweep: f64,
}

impl Arc {
    /// The point at fraction `s` of the way along.
    pub(super) fn at(&self, s: f64) -> Point3 {
        self.branch.eval(self.start + self.sweep * s)
    }

    /// `count + 1` points from the start to the end.
    pub(super) fn samples(&self, count: usize) -> Vec<Point3> {
        (0..=count)
            .map(|i| self.at(i as f64 / count as f64))
            .collect()
    }

    /// The fraction of the way along at which `p` lies, if it lies on the
    /// arc strictly between its ends (within `eps`).
    pub(super) fn fraction_of(&self, p: Point3, eps: f64) -> Option<f64> {
        if self.branch.distance(p) > eps {
            return None;
        }
        let t = self.branch.param(p);
        let along = if self.branch.closed() {
            let delta = if self.sweep >= 0.0 {
                (t - self.start).rem_euclid(TAU)
            } else {
                -(self.start - t).rem_euclid(TAU)
            };
            delta / self.sweep
        } else {
            (t - self.start) / self.sweep
        };
        let end_gap = |q: Point3| (q - p).length() > eps;
        (along > 0.0 && along < 1.0 && end_gap(self.at(0.0)) && end_gap(self.at(1.0)))
            .then_some(along)
    }

    /// The sub-arc between fractions `a` and `b`.
    pub(super) fn between(&self, a: f64, b: f64) -> Self {
        Self {
            branch: self.branch.clone(),
            start: self.start + self.sweep * a,
            sweep: self.sweep * (b - a),
        }
    }
}

/// Every arc of `branch` from `from` to `to` (a whole turn each way when
/// they are one point and the branch is closed).
pub(super) fn arcs_between(branch: &Branch, from: Point3, to: Point3, eps: f64) -> Vec<Arc> {
    if branch.distance(from) > eps || branch.distance(to) > eps {
        return Vec::new();
    }
    let (t0, t1) = (branch.param(from), branch.param(to));
    let same = (to - from).length() <= eps;
    match branch {
        Branch::Line { .. } => {
            if same {
                Vec::new()
            } else {
                vec![Arc {
                    branch: branch.clone(),
                    start: t0,
                    sweep: t1 - t0,
                }]
            }
        }
        _ if same => [TAU, -TAU]
            .into_iter()
            .map(|sweep| Arc {
                branch: branch.clone(),
                start: t0,
                sweep,
            })
            .collect(),
        _ => {
            let forward = (t1 - t0).rem_euclid(TAU);
            if forward <= 0.0 || forward >= TAU {
                return Vec::new();
            }
            [forward, forward - TAU]
                .into_iter()
                .map(|sweep| Arc {
                    branch: branch.clone(),
                    start: t0,
                    sweep,
                })
                .collect()
        }
    }
}

fn exact_curves(curves: Vec<ExactIntersectionCurve>) -> Result<Vec<Branch>, String> {
    let mut out = Vec::with_capacity(curves.len());
    for curve in curves {
        out.push(match curve {
            ExactIntersectionCurve::Circle(c) => Branch::Circle(c),
            ExactIntersectionCurve::Ellipse(e) => Branch::Ellipse(e),
            ExactIntersectionCurve::Line { point, direction } => Branch::Line { point, direction },
            ExactIntersectionCurve::Points(_) => {
                return Err("their intersection has no closed form".into());
            }
        });
    }
    Ok(out)
}

/// A plane parallel to a cylinder's axis: zero, one or two lines.
fn plane_parallel_cylinder(plane: &Plane, cylinder: &CylindricalSurface, eps: f64) -> Vec<Branch> {
    let axis = cylinder.axis();
    // The axis point nearest the plane's anchor, and its offset from the plane.
    let base = cylinder.origin() + axis * (plane.anchor - cylinder.origin()).dot(axis);
    let offset = plane.offset(base);
    let foot = base - plane.normal * offset;
    let radius = cylinder.radius();
    let across = plane.normal.cross(axis);
    if offset.abs() > radius + eps {
        return Vec::new();
    }
    // Half the gap between the two rulings. It is read from the gap itself,
    // never from how far the plane is from tangency: a plane `δ` inside the
    // tangent one cuts rulings `√(2 r δ)` apart, far more than `δ`. Only
    // rulings within `eps` of each other are one tangent line.
    let gap = (radius - offset.abs()) * (radius + offset.abs());
    if gap <= eps * eps {
        return vec![Branch::Line {
            point: foot,
            direction: axis,
        }];
    }
    let half = gap.sqrt();
    [1.0, -1.0]
        .into_iter()
        .map(|sign| Branch::Line {
            point: foot + across * (sign * half),
            direction: axis,
        })
        .collect()
}

/// A plane square to a torus's axis: the circles of its section.
fn plane_square_torus(plane: &Plane, torus: &ToroidalSurface) -> Result<Vec<Branch>, String> {
    let axis = torus.z_axis();
    let height = -plane.offset(torus.center()) / plane.normal.dot(axis);
    let (major, minor) = (torus.major_radius(), torus.minor_radius());
    if !height.is_finite() || height.abs() >= minor || major <= minor {
        return Err("the plane misses or touches the torus".into());
    }
    let centre = torus.center() + axis * height;
    let reach = (minor * minor - height * height).sqrt();
    let mut out = Vec::new();
    for radius in [major - reach, major + reach] {
        out.push(Branch::Circle(
            Circle3D::new_with_ref(centre, axis, radius, torus.x_axis())
                .map_err(|e| e.to_string())?,
        ));
    }
    Ok(out)
}

/// The exact branches of the intersection of two distinct carriers, or why
/// they have none here.
pub(super) fn branches(a: &Carrier, b: &Carrier, eps: f64) -> Result<Vec<Branch>, String> {
    let math = |error: remus_math::MathError| error.to_string();
    match (a, b) {
        (Carrier::Plane(p), Carrier::Plane(q)) => {
            let direction = p.normal.cross(q.normal);
            let sine = direction.length();
            if sine < MIN_SINE {
                return Ok(Vec::new());
            }
            let direction = direction * (1.0 / sine);
            // The point of the line nearest p's anchor.
            let third = Plane {
                normal: direction,
                anchor: p.anchor,
            };
            let point = corner3([p, q, &third], p.anchor).ok_or("the planes do not cross")?;
            Ok(vec![Branch::Line { point, direction }])
        }
        (Carrier::Plane(p), Carrier::Curved { surface, .. })
        | (Carrier::Curved { surface, .. }, Carrier::Plane(p)) => match surface {
            Curved::Cylinder(c) if p.normal.dot(c.axis()).abs() < 1e-10 => {
                Ok(plane_parallel_cylinder(p, c, eps))
            }
            Curved::Torus(t) => {
                if parallel(p.normal, t.z_axis()) {
                    plane_square_torus(p, t)
                } else {
                    Err("a torus cut by a plane not square to its axis".into())
                }
            }
            Curved::Cone(c) if !parallel(p.normal, c.axis()) => {
                Err("a cone cut by a plane not square to its axis".into())
            }
            _ => {
                let d = p.normal.dot(p.anchor - Point3::new(0.0, 0.0, 0.0));
                exact_curves(exact_plane_analytic(surface.analytic(), p.normal, d).map_err(math)?)
            }
        },
        (Carrier::Curved { surface: s, .. }, Carrier::Curved { surface: t, .. }) => {
            let found = match (s, t) {
                (Curved::Cylinder(x), Curved::Cylinder(y)) => {
                    exact_cylinder_cylinder(x, y).map_err(math)?
                }
                (Curved::Cone(x), Curved::Cylinder(y)) | (Curved::Cylinder(y), Curved::Cone(x)) => {
                    exact_cone_cylinder(x, y).map_err(math)?
                }
                (Curved::Sphere(x), Curved::Cylinder(y))
                | (Curved::Cylinder(y), Curved::Sphere(x)) => {
                    exact_sphere_cylinder(x, y).map_err(math)?
                }
                (Curved::Torus(x), Curved::Cylinder(y))
                | (Curved::Cylinder(y), Curved::Torus(x)) => {
                    exact_torus_cylinder(x, y).map_err(math)?
                }
                (Curved::Cone(x), Curved::Cone(y)) => exact_cone_cone(x, y).map_err(math)?,
                (Curved::Sphere(x), Curved::Sphere(y)) => {
                    exact_sphere_sphere(x, y).map_err(math)?
                }
                (Curved::Torus(x), Curved::Sphere(y)) | (Curved::Sphere(y), Curved::Torus(x)) => {
                    exact_torus_sphere(x, y).map_err(math)?
                }
                (Curved::Torus(x), Curved::Cone(y)) | (Curved::Cone(y), Curved::Torus(x)) => {
                    exact_torus_cone(x, y).map_err(math)?
                }
                (Curved::Cone(x), Curved::Sphere(y)) | (Curved::Sphere(y), Curved::Cone(x)) => {
                    exact_cone_sphere(x, y).map_err(math)?
                }
                (Curved::Torus(x), Curved::Torus(y)) => exact_torus_torus(x, y).map_err(math)?,
            };
            let Some(found) = found else {
                return Err(format!(
                    "the {} and {} meet along a curve with no closed form here",
                    s.kind(),
                    t.kind()
                ));
            };
            exact_curves(found)
        }
    }
}

/// The corner of three planes, solved relative to `origin`.
pub(super) fn corner3(planes: [&Plane; 3], origin: Point3) -> Option<Point3> {
    let [a, b, c] = planes;
    let bc = b.normal.cross(c.normal);
    let det = a.normal.dot(bc);
    if det.abs() < crate::defeature::MIN_PLANE_TRIPLE_DET {
        return None;
    }
    let (da, db, dc) = (
        a.normal.dot(a.anchor - origin),
        b.normal.dot(b.anchor - origin),
        c.normal.dot(c.anchor - origin),
    );
    let ca = c.normal.cross(a.normal);
    let ab = a.normal.cross(b.normal);
    let v = (bc * da + ca * db + ab * dc) * (1.0 / det);
    Some(origin + v)
}

/// Real roots of `a t² + b t + c = 0`.
fn quadratic(a: f64, b: f64, c: f64) -> Vec<f64> {
    if a.abs() <= f64::EPSILON * (b.abs() + c.abs()) {
        return if b == 0.0 { Vec::new() } else { vec![-c / b] };
    }
    let disc = b.mul_add(b, -4.0 * a * c);
    if disc < 0.0 {
        return Vec::new();
    }
    let root = disc.sqrt();
    let q = -0.5 * (b + root.copysign(b));
    let mut out = vec![q / a];
    if q != 0.0 {
        out.push(c / q);
    }
    out
}

/// Every real root of the line `origin + t·direction` (unit direction) and
/// `carrier`, unfiltered: a cone's roots on its lower nappe (more than
/// `eps` below the apex) are left out, and nothing else.
pub(super) fn line_roots(carrier: &Carrier, origin: Point3, direction: Vec3, eps: f64) -> Vec<f64> {
    match carrier {
        Carrier::Plane(plane) => {
            let along = plane.normal.dot(direction);
            if along.abs() < MIN_SINE {
                Vec::new()
            } else {
                vec![-plane.offset(origin) / along]
            }
        }
        Carrier::Curved { surface, .. } => match surface {
            Curved::Cylinder(c) => {
                let axis = c.axis();
                let q = origin - c.origin();
                let qp = q - axis * q.dot(axis);
                let dp = direction - axis * direction.dot(axis);
                quadratic(
                    dp.dot(dp),
                    2.0 * qp.dot(dp),
                    qp.dot(qp) - c.radius() * c.radius(),
                )
            }
            Curved::Sphere(s) => {
                let q = origin - s.center();
                quadratic(
                    1.0,
                    2.0 * q.dot(direction),
                    q.dot(q) - s.radius() * s.radius(),
                )
            }
            Curved::Cone(c) => {
                let axis = c.axis();
                let q = origin - c.apex();
                let (sin_a, cos_a) = c.half_angle().sin_cos();
                let (hq, hd) = (q.dot(axis), direction.dot(axis));
                let (s2, c2) = (sin_a * sin_a, cos_a * cos_a);
                // ρ² sin² a = h² cos² a with ρ² = |q|² − h².
                let roots = quadratic(
                    s2 * (1.0 - hd * hd) - c2 * hd * hd,
                    2.0 * (s2 * (q.dot(direction) - hq * hd) - c2 * hq * hd),
                    s2 * (q.dot(q) - hq * hq) - c2 * hq * hq,
                );
                roots
                    .into_iter()
                    .filter(|&t| (q + direction * t).dot(axis) >= -eps)
                    .collect()
            }
            Curved::Torus(t) => intersect_line_torus(t, origin, direction),
        },
    }
}

/// Parameters along the line `origin + t·direction` (unit direction) where
/// it meets `carrier`; `None` when the line lies on the carrier.
pub(super) fn line_hits(
    carrier: &Carrier,
    origin: Point3,
    direction: Vec3,
    eps: f64,
) -> Option<Vec<f64>> {
    if carrier.holds(origin, eps) && carrier.holds(origin + direction, eps) {
        return None;
    }
    let roots = line_roots(carrier, origin, direction, eps);
    Some(
        roots
            .into_iter()
            .filter(|&t| t.is_finite() && carrier.holds(origin + direction * t, eps.max(1e-9)))
            .collect(),
    )
}

/// Angles at which the conic `centre + a cos t·u + b sin t·v` meets the
/// plane; `None` when it lies in the plane.
fn conic_plane_hits(plane: &Plane, centre: Point3, u: Vec3, v: Vec3, eps: f64) -> Option<Vec<f64>> {
    let (ca, cb, cc) = (
        plane.normal.dot(u),
        plane.normal.dot(v),
        -plane.offset(centre),
    );
    let amplitude = ca.hypot(cb);
    if amplitude <= eps {
        return if cc.abs() <= eps {
            None
        } else {
            Some(Vec::new())
        };
    }
    let ratio = cc / amplitude;
    if ratio.abs() > 1.0 {
        return Some(Vec::new());
    }
    let phase = cb.atan2(ca);
    let spread = ratio.clamp(-1.0, 1.0).acos();
    Some(vec![phase + spread, phase - spread])
}

/// Where a kept edge's curve, run on past one of its ends into the gap,
/// first meets `carrier`.
///
/// `branch` is the edge's curve, `at` its parameter at the end the vertex
/// leaves from, and `sign` the direction of travel (`1` along the branch's
/// parameter, `-1` against it). Returns `Ok(None)` when the curve lies on
/// the carrier or never meets it within `reach` (a distance for lines, a
/// parameter span for conics), and `Err` when the pair has no closed form.
pub(super) fn first_hit(
    branch: &Branch,
    at: f64,
    sign: f64,
    reach: f64,
    carrier: &Carrier,
    eps: f64,
) -> Result<Option<(f64, Point3)>, String> {
    match branch {
        Branch::Line { point, direction } => {
            let origin = *point + *direction * at;
            let travel = *direction * sign;
            let Some(roots) = line_hits(carrier, origin, travel, eps) else {
                return Ok(None);
            };
            let best = roots
                .into_iter()
                .filter(|&t| t > eps && t <= reach)
                .fold(None, |best: Option<f64>, t| {
                    Some(best.map_or(t, |b| b.min(t)))
                });
            Ok(best.map(|t| (at + sign * t, origin + travel * t)))
        }
        Branch::Circle(_) | Branch::Ellipse(_) => {
            let Carrier::Plane(plane) = carrier else {
                // A conic on a curved carrier: only one that lies on it. A
                // conic not on a quadric meets it at most four times, and not
                // on a torus at most eight, so nine distinct points of it on
                // the carrier mean it lies there.
                if (0..9).all(|k| carrier.holds(branch.eval(f64::from(k) * TAU / 9.0), eps)) {
                    return Ok(None);
                }
                return Err(format!(
                    "a conic edge run on into the gap meets a {} with no closed form here",
                    carrier.kind()
                ));
            };
            let (centre, u, v) = match branch {
                Branch::Circle(c) => (c.center(), c.u_axis() * c.radius(), c.v_axis() * c.radius()),
                Branch::Ellipse(e) => (
                    e.center(),
                    e.u_axis() * e.semi_major(),
                    e.v_axis() * e.semi_minor(),
                ),
                Branch::Line { .. } => return Ok(None),
            };
            let Some(roots) = conic_plane_hits(plane, centre, u, v, eps) else {
                return Ok(None);
            };
            let angular = eps / u.length().max(v.length()).max(eps);
            let best = roots
                .into_iter()
                .map(|t| (sign * (t - at)).rem_euclid(TAU))
                .filter(|&delta| delta > angular && delta <= reach)
                .fold(None, |best: Option<f64>, d| {
                    Some(best.map_or(d, |b| b.min(d)))
                });
            Ok(best.map(|delta| {
                let t = at + sign * delta;
                (t, branch.eval(t))
            }))
        }
    }
}

/// Turns a closed polygon makes about the line through `origin` along unit
/// `axis`; `None` when a point lies on the line.
pub(super) fn turns_about(points: &[Point3], origin: Point3, axis: Vec3, eps: f64) -> Option<f64> {
    let flat = |p: Point3| {
        let q = p - origin;
        q - axis * q.dot(axis)
    };
    let mut total = 0.0;
    for i in 0..points.len() {
        let (a, b) = (flat(points[i]), flat(points[(i + 1) % points.len()]));
        if a.length() <= eps || b.length() <= eps {
            return None;
        }
        total += a.cross(b).dot(axis).atan2(a.dot(b));
    }
    Some(total / TAU)
}

/// Turns a closed polygon makes about a torus's tube (round its core
/// circle); `None` when a point lies on the core circle or the axis.
pub(super) fn turns_about_tube(
    points: &[Point3],
    torus: &ToroidalSurface,
    eps: f64,
) -> Option<f64> {
    let axis = torus.z_axis();
    let angle = |p: Point3| {
        let q = p - torus.center();
        let z = q.dot(axis);
        let rho = (q - axis * z).length();
        let r = rho - torus.major_radius();
        (rho > eps && r.hypot(z) > eps).then(|| z.atan2(r))
    };
    let mut total = 0.0;
    let mut previous = angle(*points.last()?)?;
    for &p in points {
        let current = angle(p)?;
        total += (current - previous + PI).rem_euclid(TAU) - PI;
        previous = current;
    }
    Some(total / TAU)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use super::*;
    use remus_math::compact_sort::CompactSort;

    const EPS: f64 = 1e-9;

    fn plane(normal: [f64; 3], anchor: [f64; 3]) -> Carrier {
        Carrier::Plane(Plane {
            normal: Vec3::new(normal[0], normal[1], normal[2])
                .normalize()
                .unwrap(),
            anchor: Point3::new(anchor[0], anchor[1], anchor[2]),
        })
    }

    fn curved(surface: Curved) -> Carrier {
        Carrier::Curved {
            surface,
            reversed: false,
        }
    }

    fn cylinder(radius: f64) -> Carrier {
        curved(Curved::Cylinder(
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), radius)
                .unwrap(),
        ))
    }

    /// Every branch lies on both carriers, read at many points of it.
    fn on_both(found: &[Branch], a: &Carrier, b: &Carrier) {
        for branch in found {
            for k in 0..64 {
                let t = f64::from(k) * TAU / 64.0 - PI;
                let p = branch.eval(t);
                assert!(
                    a.distance(p) < 1e-9 && b.distance(p) < 1e-9,
                    "{p:?} off a carrier"
                );
            }
        }
    }

    #[test]
    fn an_oblique_plane_cuts_a_cylinder_in_one_ellipse() {
        let theta: f64 = 0.4;
        let (a, b) = (
            cylinder(5.0),
            plane([theta.sin(), 0.0, theta.cos()], [0.0, 0.0, 3.0]),
        );
        let found = branches(&b, &a, EPS).unwrap();
        let [Branch::Ellipse(ellipse)] = found.as_slice() else {
            panic!("expected one ellipse, got {found:?}");
        };
        assert!((ellipse.semi_minor() - 5.0).abs() < 1e-12);
        assert!((ellipse.semi_major() - 5.0 / theta.cos()).abs() < 1e-12);
        on_both(&found, &a, &b);
    }

    #[test]
    fn a_plane_along_a_cylinder_cuts_it_in_two_lines_or_none() {
        let a = cylinder(5.0);
        let b = plane([1.0, 0.0, 0.0], [3.0, 7.0, 2.0]);
        let found = branches(&a, &b, EPS).unwrap();
        assert_eq!(found.len(), 2);
        for branch in &found {
            let p = branch.eval(0.0);
            assert!((p.x() - 3.0).abs() < 1e-12 && (p.y().abs() - 4.0).abs() < 1e-12);
        }
        on_both(&found, &a, &b);
        let tangent = branches(&a, &plane([1.0, 0.0, 0.0], [5.0, 0.0, 0.0]), EPS).unwrap();
        assert_eq!(tangent.len(), 1);
        assert!(
            branches(&a, &plane([1.0, 0.0, 0.0], [6.0, 0.0, 0.0]), EPS)
                .unwrap()
                .is_empty()
        );
    }

    /// A plane `5e-8` inside the tangent one cuts the unit cylinder in two
    /// rulings `±3.16e-4` apart, which are not one tangent line; a plane
    /// within `eps` of tangency, either side, is.
    #[test]
    fn a_near_tangent_plane_cuts_a_cylinder_in_two_rulings() {
        let tol = 1e-7;
        let cyl = cylinder(1.0);
        let near = plane([1.0, 0.0, 0.0], [1.0 - 5e-8, 0.0, 0.0]);
        let found = branches(&near, &cyl, tol).unwrap();
        let [Branch::Line { point: a, .. }, Branch::Line { point: b, .. }] = found.as_slice()
        else {
            panic!("expected two rulings, got {found:?}");
        };
        let half = (1.0_f64 - (1.0 - 5e-8) * (1.0 - 5e-8)).sqrt();
        let mut ys = [a.y(), b.y()];
        ys.compact_sort_by(f64::total_cmp);
        assert!(
            (ys[0] + half).abs() < 1e-12 && (ys[1] - half).abs() < 1e-12,
            "{ys:?}"
        );
        on_both(&found, &near, &cyl);
        for x in [1.0 - 1e-15, 1.0, 1.0 + 5e-8] {
            let touch = plane([1.0, 0.0, 0.0], [x, 0.0, 0.0]);
            let found = branches(&touch, &cyl, tol).unwrap();
            assert!(
                matches!(found.as_slice(), [Branch::Line { .. }]),
                "x = {x}: {found:?}"
            );
        }
        let miss = plane([1.0, 0.0, 0.0], [1.0 + 2e-7, 0.0, 0.0]);
        assert!(branches(&miss, &cyl, tol).unwrap().is_empty());
    }

    #[test]
    fn a_square_plane_cuts_a_torus_in_two_circles() {
        let torus = ToroidalSurface::new(Point3::new(1.0, 2.0, 3.0), 10.0, 2.0).unwrap();
        let a = curved(Curved::Torus(torus));
        let b = plane([0.0, 0.0, -1.0], [0.0, 0.0, 4.0]);
        let found = branches(&b, &a, EPS).unwrap();
        let mut radii: Vec<f64> = found
            .iter()
            .map(|branch| match branch {
                Branch::Circle(c) => c.radius(),
                other => panic!("expected circles, got {other:?}"),
            })
            .collect();
        radii.compact_sort_unstable_by(f64::total_cmp);
        let reach = 3.0_f64.sqrt();
        assert!((radii[0] - (10.0 - reach)).abs() < 1e-12);
        assert!((radii[1] - (10.0 + reach)).abs() < 1e-12);
        on_both(&found, &a, &b);
    }

    #[test]
    fn a_plane_cuts_a_sphere_in_one_circle() {
        let sphere = SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), 10.0).unwrap();
        let a = curved(Curved::Sphere(sphere));
        let b = plane([0.0, 0.6, 0.8], [0.0, 0.0, 7.5]);
        let found = branches(&a, &b, EPS).unwrap();
        let [Branch::Circle(circle)] = found.as_slice() else {
            panic!("expected one circle, got {found:?}");
        };
        // The plane lies 6 from the centre.
        assert!((circle.radius() - 8.0).abs() < 1e-12);
        on_both(&found, &a, &b);
    }

    #[test]
    fn a_plane_square_to_a_cone_cuts_it_in_one_circle() {
        // The half-angle is measured from the radial plane: radius h / tan a.
        let angle: f64 = 1.0;
        let cone = ConicalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), angle)
            .unwrap();
        let a = curved(Curved::Cone(cone));
        let b = plane([0.0, 0.0, 1.0], [0.0, 0.0, 6.0]);
        let found = branches(&a, &b, EPS).unwrap();
        let [Branch::Circle(circle)] = found.as_slice() else {
            panic!("expected one circle, got {found:?}");
        };
        assert!((circle.radius() - 6.0 / angle.tan()).abs() < 1e-12);
        on_both(&found, &a, &b);
        // A line across the axis at that height meets the cone there first.
        let line = Branch::Line {
            point: Point3::new(20.0, 0.0, 6.0),
            direction: Vec3::new(-1.0, 0.0, 0.0),
        };
        let (_, hit) = first_hit(&line, 0.0, 1.0, 100.0, &a, EPS).unwrap().unwrap();
        assert!((hit.x() - 6.0 / angle.tan()).abs() < 1e-12, "{hit:?}");
    }

    #[test]
    fn two_points_of_a_circle_bound_two_arcs_and_one_point_two_turns() {
        let circle = Branch::Circle(
            Circle3D::new_with_ref(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                2.0,
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        );
        let (from, to) = (Point3::new(2.0, 0.0, 0.0), Point3::new(0.0, 2.0, 0.0));
        let arcs = arcs_between(&circle, from, to, EPS);
        assert_eq!(arcs.len(), 2);
        assert!((arcs[0].sweep - PI / 2.0).abs() < 1e-12);
        assert!((arcs[1].sweep + 3.0 * PI / 2.0).abs() < 1e-12);
        for arc in &arcs {
            assert!((arc.at(0.0) - from).length() < 1e-12);
            assert!((arc.at(1.0) - to).length() < 1e-12);
        }
        let mid = arcs[0].fraction_of(Point3::new(2.0_f64.sqrt(), 2.0_f64.sqrt(), 0.0), EPS);
        assert!((mid.unwrap() - 0.5).abs() < 1e-12);
        let turns: Vec<f64> = arcs_between(&circle, from, from, EPS)
            .iter()
            .map(|arc| arc.sweep)
            .collect();
        assert_eq!(turns, vec![TAU, -TAU]);
        assert!(arcs_between(&circle, from, Point3::new(3.0, 0.0, 0.0), EPS).is_empty());
    }

    #[test]
    fn a_polygon_turns_about_an_axis_it_rings() {
        let ring: Vec<Point3> = (0..16)
            .map(|k| {
                let t = f64::from(k) * TAU / 16.0;
                Point3::new(3.0 * t.cos(), 3.0 * t.sin(), 1.0)
            })
            .collect();
        let (origin, axis) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        assert!((turns_about(&ring, origin, axis, EPS).unwrap() - 1.0).abs() < 1e-12);
        let mut back = ring.clone();
        back.reverse();
        let mut both = ring;
        both.extend(back);
        assert!(turns_about(&both, origin, axis, EPS).unwrap().abs() < 1e-12);
        let away = [
            Point3::new(5.0, 0.0, 0.0),
            Point3::new(6.0, 0.0, 0.0),
            Point3::new(6.0, 1.0, 0.0),
        ];
        assert!(turns_about(&away, origin, axis, EPS).unwrap().abs() < 1e-12);
    }

    #[test]
    fn a_conic_off_a_curved_carrier_has_no_closed_form_hit() {
        let a = cylinder(5.0);
        let on = Branch::Circle(
            Circle3D::new_with_ref(
                Point3::new(0.0, 0.0, 4.0),
                Vec3::new(0.0, 0.0, 1.0),
                5.0,
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        );
        assert!(first_hit(&on, 0.0, 1.0, PI, &a, EPS).unwrap().is_none());
        let off = Branch::Circle(
            Circle3D::new_with_ref(
                Point3::new(3.0, 0.0, 4.0),
                Vec3::new(0.0, 0.0, 1.0),
                5.0,
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        );
        assert!(first_hit(&off, 0.0, 1.0, PI, &a, EPS).is_err());
    }
}
