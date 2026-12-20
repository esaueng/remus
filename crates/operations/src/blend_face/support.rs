//! The supports a rolling ball touches, as signed distance functions with
//! bounds on their derivatives.
//!
//! For each analytic carrier `raw(x)` is the signed distance from the
//! carrier along its outward normal, where that distance has the closed
//! form below (the foot of `x` on the carrier is unique): a plane
//! everywhere, a cylinder or sphere off its axis or centre, a cone where the
//! foot lies on the nappe, a torus off its axis and core circle. The blend
//! reads `s(x) = sign · raw(x)`, oriented positive on the ball's side.
//!
//! The derivative bounds hold on any region where [`Support::reach`] stays
//! positive: `reach` is a 1-Lipschitz lower bound on the distance to the
//! carrier's singular set (axis, centre, core circle), so the bounds of a
//! region follow from its reach at one point less its radius.

use remus_math::vec::{Point3, Vec3};
use remus_topology::face::FaceSurface;

/// One support, positioned and oriented.
#[derive(Debug, Clone, Copy)]
pub(super) enum Carrier {
    /// Unit normal `n` and offset `d`: `raw = n · x − d`.
    Plane { normal: Vec3, d: f64 },
    /// Axis through `origin` along unit `axis`, radius `radius`.
    Cylinder {
        origin: Point3,
        axis: Vec3,
        radius: f64,
    },
    /// Centre and radius.
    Sphere { centre: Point3, radius: f64 },
    /// Apex, unit axis and half angle `a` measured from the plane square
    /// to the axis (the generator runs along `cos a · radial + sin a · axis`).
    Cone {
        apex: Point3,
        axis: Vec3,
        sin_a: f64,
        cos_a: f64,
    },
    /// Centre, unit axis, major and minor radius.
    Torus {
        centre: Point3,
        axis: Vec3,
        major: f64,
        minor: f64,
    },
}

/// Derivative bounds of the unit gradient field on a region.
#[derive(Debug, Clone, Copy)]
pub(super) struct Derivatives {
    /// Bound on the norm of the gradient's derivative (the Hessian of `s`).
    pub(super) first: f64,
    /// Bound on the norm of the gradient's second derivative.
    pub(super) second: f64,
}

/// A support: a carrier read with an orientation.
#[derive(Debug, Clone, Copy)]
pub(super) struct Support {
    pub(super) carrier: Carrier,
    /// `+1` or `−1`: the ball's side of the carrier.
    pub(super) sign: f64,
}

impl Carrier {
    /// The carrier of an analytic face, or `None` for NURBS.
    pub(super) fn of(surface: &FaceSurface) -> Option<Self> {
        Some(match surface {
            FaceSurface::Plane { normal, d } => {
                let length = normal.length();
                if !(length.is_finite() && length > 0.0) {
                    return None;
                }
                Self::Plane {
                    normal: *normal * (1.0 / length),
                    d: d / length,
                }
            }
            FaceSurface::Cylinder(c) => Self::Cylinder {
                origin: c.origin(),
                axis: c.axis().normalize().ok()?,
                radius: c.radius(),
            },
            FaceSurface::Sphere(s) => Self::Sphere {
                centre: s.center(),
                radius: s.radius(),
            },
            FaceSurface::Cone(c) => {
                let (sin_a, cos_a) = c.half_angle().sin_cos();
                Self::Cone {
                    apex: c.apex(),
                    axis: c.axis().normalize().ok()?,
                    sin_a,
                    cos_a,
                }
            }
            FaceSurface::Torus(t) => Self::Torus {
                centre: t.center(),
                axis: t.z_axis().normalize().ok()?,
                major: t.major_radius(),
                minor: t.minor_radius(),
            },
            FaceSurface::Nurbs(_) => return None,
        })
    }

    /// Whether two carriers are the same surface (the faces of one carrier
    /// split along a seam or a crossing), to a relative `1e-9`.
    pub(super) fn same(&self, other: &Self) -> bool {
        let tol = 1e-9 * (1.0 + self.magnitude().max(other.magnitude()));
        let near = |a: Point3, b: Point3| (a - b).length() <= tol;
        let parallel = |a: Vec3, b: Vec3| a.cross(b).length() <= 1e-9;
        let on_line =
            |p: Point3, origin: Point3, axis: Vec3| radial(p, origin, axis).0.length() <= tol;
        match (*self, *other) {
            (Self::Plane { normal: n1, d: d1 }, Self::Plane { normal: n2, d: d2 }) => {
                (n1 - n2).length() <= 1e-9 && (d1 - d2).abs() <= tol
            }
            (
                Self::Cylinder {
                    origin: o1,
                    axis: a1,
                    radius: r1,
                },
                Self::Cylinder {
                    origin: o2,
                    axis: a2,
                    radius: r2,
                },
            ) => parallel(a1, a2) && on_line(o2, o1, a1) && (r1 - r2).abs() <= tol,
            (
                Self::Sphere {
                    centre: c1,
                    radius: r1,
                },
                Self::Sphere {
                    centre: c2,
                    radius: r2,
                },
            ) => near(c1, c2) && (r1 - r2).abs() <= tol,
            (
                Self::Cone {
                    apex: p1,
                    axis: a1,
                    sin_a: s1,
                    ..
                },
                Self::Cone {
                    apex: p2,
                    axis: a2,
                    sin_a: s2,
                    ..
                },
            ) => near(p1, p2) && (a1 - a2).length() <= 1e-9 && (s1 - s2).abs() <= 1e-9,
            (
                Self::Torus {
                    centre: c1,
                    axis: a1,
                    major: m1,
                    minor: n1,
                },
                Self::Torus {
                    centre: c2,
                    axis: a2,
                    major: m2,
                    minor: n2,
                },
            ) => {
                near(c1, c2) && parallel(a1, a2) && (m1 - m2).abs() <= tol && (n1 - n2).abs() <= tol
            }
            _ => false,
        }
    }

    /// A length for the carrier's coordinates, for rounding charges.
    pub(super) fn magnitude(&self) -> f64 {
        let at = |p: Point3| p.x().abs().max(p.y().abs()).max(p.z().abs());
        match *self {
            Self::Plane { d, .. } => d.abs(),
            Self::Cylinder { origin, radius, .. } => at(origin) + radius,
            Self::Sphere { centre, radius } => at(centre) + radius,
            Self::Cone { apex, .. } => at(apex),
            Self::Torus {
                centre,
                major,
                minor,
                ..
            } => at(centre) + major + minor,
        }
    }
}

/// `x` less its component along unit `axis`, measured from `origin`.
fn radial(x: Point3, origin: Point3, axis: Vec3) -> (Vec3, f64) {
    let w = x - origin;
    let along = w.dot(axis);
    (w - axis * along, along)
}

impl Support {
    /// `s(x)` and its unit gradient, or `None` where the closed form does
    /// not hold (on an axis, a centre or a core circle; a cone's foot off
    /// its nappe).
    pub(super) fn eval(&self, x: Point3) -> Option<(f64, Vec3)> {
        let (raw, gradient) = match self.carrier {
            Carrier::Plane { normal, d } => {
                (normal.dot(Vec3::new(x.x(), x.y(), x.z())) - d, normal)
            }
            Carrier::Cylinder {
                origin,
                axis,
                radius,
            } => {
                let (r, _) = radial(x, origin, axis);
                let rho = r.length();
                if rho <= 0.0 {
                    return None;
                }
                (rho - radius, r * (1.0 / rho))
            }
            Carrier::Sphere { centre, radius } => {
                let w = x - centre;
                let rho = w.length();
                if rho <= 0.0 {
                    return None;
                }
                (rho - radius, w * (1.0 / rho))
            }
            Carrier::Cone {
                apex,
                axis,
                sin_a,
                cos_a,
            } => {
                let (r, z) = radial(x, apex, axis);
                let rho = r.length();
                if rho <= 0.0 || rho.mul_add(cos_a, z * sin_a) <= 0.0 {
                    return None;
                }
                let unit = r * (1.0 / rho);
                (rho.mul_add(sin_a, -z * cos_a), unit * sin_a - axis * cos_a)
            }
            Carrier::Torus {
                centre,
                axis,
                major,
                minor,
            } => {
                let (r, z) = radial(x, centre, axis);
                let rho = r.length();
                if rho <= 0.0 {
                    return None;
                }
                let w = r * ((rho - major) / rho) + axis * z;
                let d = w.length();
                if d <= 0.0 {
                    return None;
                }
                (d - minor, w * (1.0 / d))
            }
        };
        Some((self.sign * raw, gradient * self.sign))
    }

    /// A 1-Lipschitz lower bound at `x` on the distance to where the
    /// closed form fails, or `None` where it fails at `x`. A plane never
    /// fails.
    pub(super) fn reach(&self, x: Point3) -> Option<f64> {
        let value = match self.carrier {
            Carrier::Plane { .. } => f64::INFINITY,
            Carrier::Cylinder { origin, axis, .. } => radial(x, origin, axis).0.length(),
            Carrier::Sphere { centre, .. } => (x - centre).length(),
            Carrier::Cone {
                apex,
                axis,
                sin_a,
                cos_a,
            } => {
                // Both the axis distance and the distance past the plane
                // through the apex square to the generator's normal plane
                // (where the foot leaves the nappe) are 1-Lipschitz.
                let (r, z) = radial(x, apex, axis);
                let rho = r.length();
                rho.min(rho.mul_add(cos_a, z * sin_a))
            }
            Carrier::Torus {
                centre,
                axis,
                major,
                ..
            } => {
                let (r, z) = radial(x, centre, axis);
                let rho = r.length();
                let d = (rho - major).hypot(z);
                rho.min(d)
            }
        };
        (value > 0.0).then_some(value)
    }

    /// Derivative bounds of the unit gradient on any region whose points
    /// all have reach at least `reach > 0`.
    pub(super) fn derivatives(&self, reach: f64) -> Derivatives {
        match self.carrier {
            Carrier::Plane { .. } => Derivatives {
                first: 0.0,
                second: 0.0,
            },
            Carrier::Cylinder { .. } | Carrier::Sphere { .. } => Derivatives {
                first: 1.0 / reach,
                second: 3.0 / (reach * reach),
            },
            Carrier::Cone { sin_a, .. } => Derivatives {
                first: sin_a.abs() / reach,
                second: 3.0 * sin_a.abs() / (reach * reach),
            },
            Carrier::Torus { major, .. } => {
                // The gradient is `w / |w|` with `w = x − k(x)`, `k` the
                // nearest core point: `|Dk| ≤ R / ρ`, `|D²k| ≤ 3R / ρ²`.
                let spread = 1.0 + major / reach;
                Derivatives {
                    first: spread / reach,
                    second: 3.0 * spread * spread / (reach * reach)
                        + 3.0 * major / (reach * reach * reach),
                }
            }
        }
    }

    /// A length for the carrier's coordinates, for rounding charges.
    pub(super) fn magnitude(&self) -> f64 {
        self.carrier.magnitude()
    }
}
