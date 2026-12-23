//! Pieces of a trimmed boundary and conservative enclosures of their cells.
//!
//! Every cell of a surface or curve chart is enclosed by an affine patch and
//! a remainder: `c + s·a + t·b + e` with `|s|, |t| <= 1`. The remainder is
//! the second-order Taylor bound of an analytic carrier, or for a NURBS
//! carrier the largest distance of its Bézier control points from the affine
//! patch (a rational Bézier with positive weights is a convex combination of
//! its control points, and the same weights combine the affine patch's own
//! grid). It is kept separately along a stored direction `z` and across it,
//! so a cap's rim stays exactly in its plane.
//!
//! All coordinates are relative to one stored vertex of the pair, so a far
//! placement costs the rounding of a subtraction and nothing more.

use remus_math::nurbs::decompose::{curve_to_bezier_segments, surface_to_bezier_patches};
use remus_math::nurbs::{NurbsCurve, NurbsSurface};
use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::EdgeCurve;
use remus_topology::face::FaceSurface;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// Sine or tilt below which two directions count as parallel. The error it
/// allows over the length of a piece is charged to the lower bound.
pub const PARALLEL: f64 = 1e-11;

pub type Vec2 = [f64; 2];

pub const ZERO: Vec3 = Vec3::new(0.0, 0.0, 0.0);

/// `c + s·a + t·b + e`, `|s|, |t| <= 1`, the remainder `e` within `ez` along
/// the unit direction `z` and within `er` across it.
#[derive(Clone, Copy, Debug)]
pub struct Span {
    pub c: Vec3,
    pub a: Vec3,
    pub b: Vec3,
    pub z: Vec3,
    pub er: f64,
    pub ez: f64,
}

impl Span {
    /// The most the remainder contributes along `n` (any length).
    #[must_use]
    pub fn err(&self, n: Vec3) -> f64 {
        if self.er == 0.0 && self.ez == 0.0 {
            return 0.0;
        }
        let along = n.dot(self.z);
        self.er * (n - self.z * along).length() + self.ez * along.abs()
    }

    /// Radius of a ball about `c` that holds the cell.
    #[must_use]
    pub fn reach(&self) -> f64 {
        self.a.length() + self.b.length() + self.er + self.ez
    }
}

/// Every tangent of a cell along one chart direction, up to a factor, lies
/// within `slack` of `dir`.
#[derive(Clone, Copy, Debug)]
pub struct Tangent {
    pub dir: Vec3,
    pub slack: f64,
}

/// A point with its first and second derivatives. A curve uses the first of
/// each.
#[derive(Clone, Copy)]
pub struct Jet {
    pub p: Vec3,
    pub d: [Vec3; 2],
    pub dd: [Vec3; 3],
}

/// Homogeneous Bézier control net of one cell, rows along `u`.
#[derive(Clone, Debug)]
pub struct Net {
    rows: usize,
    cols: usize,
    /// Weighted points and weights.
    points: Vec<(Vec3, f64)>,
}

impl Net {
    pub(super) fn new(points: &[Vec<Point3>], weights: &[Vec<f64>]) -> Option<Self> {
        let (rows, cols) = (points.len(), points.first()?.len());
        let mut out = Vec::with_capacity(rows * cols);
        for (row, ws) in points.iter().zip(weights) {
            for (p, &w) in row.iter().zip(ws) {
                let v = vector(*p) * w;
                if !(w > 0.0 && w.is_normal() && v.0.iter().all(|x| x.is_finite())) {
                    return None;
                }
                out.push((v, w));
            }
        }
        (out.len() == rows * cols && rows > 0 && cols > 0).then_some(Self {
            rows,
            cols,
            points: out,
        })
    }

    /// Counts of control points along `u` and `v`.
    #[must_use]
    pub fn shape(&self) -> (usize, usize) {
        (self.rows, self.cols)
    }

    /// The weighted control points and their weights, rows along `u`.
    #[must_use]
    pub fn weighted(&self) -> &[(Vec3, f64)] {
        &self.points
    }

    fn at(&self, i: usize, j: usize) -> (Vec3, f64) {
        self.points[i * self.cols + j]
    }

    fn point(&self, i: usize, j: usize) -> Vec3 {
        let (v, w) = self.at(i, j);
        v * (1.0 / w)
    }

    /// Both halves in one direction, by de Casteljau at the midpoint.
    #[must_use]
    pub fn halve(&self, along_u: bool) -> [Self; 2] {
        let mut low = self.clone();
        let mut high = self.clone();
        let (lines, count) = if along_u {
            (self.cols, self.rows)
        } else {
            (self.rows, self.cols)
        };
        let mut line = vec![(ZERO, 0.0); count];
        for l in 0..lines {
            let index = |k: usize| {
                if along_u {
                    k * self.cols + l
                } else {
                    l * self.cols + k
                }
            };
            for (k, slot) in line.iter_mut().enumerate() {
                *slot = self.points[index(k)];
            }
            for k in 0..count {
                low.points[index(k)] = line[0];
                high.points[index(count - 1 - k)] = line[count - 1 - k];
                for m in 0..count - 1 - k {
                    let ((p, v), (q, w)) = (line[m], line[m + 1]);
                    line[m] = ((p + q) * 0.5, 0.5 * (v + w));
                }
            }
        }
        [low, high]
    }

    /// Least and greatest weight.
    #[must_use]
    pub fn weights(&self) -> (f64, f64) {
        self.points
            .iter()
            .fold((f64::INFINITY, 0.0), |(lo, hi), &(_, w)| {
                (lo.min(w), hi.max(w))
            })
    }

    /// Polynomial degrees along `u` and `v`.
    #[allow(clippy::cast_precision_loss)]
    #[must_use]
    pub fn degrees(&self) -> [f64; 2] {
        [(self.rows - 1) as f64, (self.cols - 1) as f64]
    }

    #[allow(clippy::cast_precision_loss)]
    fn enclose(&self, ruling: Option<Vec3>) -> (Span, [Tangent; 2]) {
        let (n, m) = (self.rows - 1, self.cols - 1);
        let corners = [
            self.point(0, 0),
            self.point(n, 0),
            self.point(0, m),
            self.point(n, m),
        ];
        let c = (corners[0] + corners[1] + corners[2] + corners[3]) * 0.25;
        let a = if n == 0 {
            ZERO
        } else {
            (corners[1] + corners[3] - corners[0] - corners[2]) * 0.25
        };
        let b = if m == 0 {
            ZERO
        } else {
            (corners[2] + corners[3] - corners[0] - corners[1]) * 0.25
        };
        let z = ruling
            .or_else(|| unit(a.cross(b)))
            .unwrap_or(Vec3::new(0.0, 0.0, 1.0));
        let fraction = |k: usize, n: usize| {
            if n == 0 {
                0.0
            } else {
                2.0 * k as f64 / n as f64 - 1.0
            }
        };
        let (mut er, mut ez) = (0.0_f64, 0.0_f64);
        for i in 0..=n {
            for j in 0..=m {
                let off = self.point(i, j) - (c + a * fraction(i, n) + b * fraction(j, m));
                let along = off.dot(z);
                ez = ez.max(along.abs());
                er = er.max((off - z * along).length());
            }
        }
        let span = Span { c, a, b, z, er, ez };
        let reach = span.reach();
        // The net's own rounding, over all the halvings behind it: in a small
        // cell the differences below are no better than that.
        let grain = self.points.iter().fold(0.0_f64, |most, &(p, w)| {
            most.max(p.length() + c.length() * w)
        }) * 1024.0
            * f64::EPSILON;
        let tangent = |along_u: bool| {
            let (di, dj) = if along_u { (1, 0) } else { (0, 1) };
            if (along_u && n == 0) || (!along_u && m == 0) {
                return Tangent {
                    dir: ZERO,
                    slack: f64::INFINITY,
                };
            }
            // `X_u w = A_u − w_u X`: a combination of the differences of the
            // weighted net about any point of the cell.
            let mut differences = Vec::with_capacity(self.points.len());
            let mut sum = ZERO;
            for i in 0..=n - di {
                for j in 0..=m - dj {
                    let ((p, v), (q, w)) = (self.at(i, j), self.at(i + di, j + dj));
                    let d = (q - c * w) - (p - c * v);
                    sum += d;
                    differences.push((d, (w - v).abs() * reach));
                }
            }
            let dir = sum * (1.0 / differences.len() as f64);
            let slack = most(
                differences
                    .iter()
                    .map(|&(d, turn)| (d - dir).length() + turn),
            );
            Tangent {
                dir,
                slack: slack + grain,
            }
        };
        (span, [tangent(true), tangent(false)])
    }
}

/// A surface carrier in local coordinates.
#[derive(Clone, Debug)]
pub enum Surface {
    Plane {
        o: Vec3,
        x: Vec3,
        y: Vec3,
        n: Vec3,
    },
    Cylinder {
        frame: Frame,
        r: f64,
    },
    /// `o + v (cos·radial(u) + sin·z)`.
    Cone {
        frame: Frame,
        sin: f64,
        cos: f64,
    },
    Sphere {
        frame: Frame,
        r: f64,
    },
    Torus {
        frame: Frame,
        big: f64,
        small: f64,
    },
    Nurbs(Box<NurbsSurface>),
}

#[derive(Clone, Copy, Debug)]
pub struct Frame {
    pub o: Vec3,
    pub x: Vec3,
    pub y: Vec3,
    pub z: Vec3,
}

impl Frame {
    fn new(o: Vec3, x: Vec3, y: Vec3, z: Vec3) -> Self {
        Self { o, x, y, z }
    }

    fn radial(&self, u: f64) -> (Vec3, Vec3) {
        let (sin, cos) = u.sin_cos();
        (self.x * cos + self.y * sin, self.y * cos - self.x * sin)
    }
}

/// A curve carrier in local coordinates.
#[derive(Clone, Debug)]
pub enum Curve {
    Point(Vec3),
    Line(Vec3, Vec3),
    /// `o + x·a·cos t + y·b·sin t`.
    Ellipse {
        frame: Frame,
        a: f64,
        b: f64,
    },
    /// `o + y·t + x·t²·k`.
    Parabola {
        frame: Frame,
        k: f64,
    },
    /// `o + x·a·cosh t + y·b·sinh t`.
    Hyperbola {
        frame: Frame,
        a: f64,
        b: f64,
    },
    Nurbs(Box<NurbsCurve>),
}

/// The largest of some bounds, none below zero. A bound that is no number
/// proves nothing, so it counts as infinite: `f64::max` would drop it.
pub fn most(bounds: impl IntoIterator<Item = f64>) -> f64 {
    bounds.into_iter().fold(0.0, |most, x| {
        if x.is_nan() {
            f64::INFINITY
        } else {
            most.max(x)
        }
    })
}

/// The least of some values, and minus infinity where one is no number.
pub fn least(values: impl IntoIterator<Item = f64>) -> f64 {
    values.into_iter().fold(f64::INFINITY, |least, x| {
        if x.is_nan() {
            f64::NEG_INFINITY
        } else {
            least.min(x)
        }
    })
}

/// The power of two that brings the largest weight into `[1, 2)`.
///
/// A factor common to all weights leaves the points as they are, but products of
/// weights run out of the range of numbers with it; a power of two costs no
/// rounding. `None` unless every weight is a positive number that keeps its
/// digits.
pub fn level(weights: impl IntoIterator<Item = f64> + Clone) -> Option<f64> {
    let largest = weights.clone().into_iter().fold(0.0, f64::max);
    if !largest.is_normal() {
        return None;
    }
    // The exponent bits alone; two steps reach where one power would not.
    let power = f64::from_bits(largest.to_bits() & 0x7FF0_0000_0000_0000);
    let scale = 1.0 / power;
    weights
        .into_iter()
        .all(|w| w.is_normal() && w > 0.0 && (w * scale).is_normal())
        .then_some(scale)
}

#[must_use]
pub fn vector(p: Point3) -> Vec3 {
    p - Point3::new(0.0, 0.0, 0.0)
}

#[must_use]
pub fn unit(v: Vec3) -> Option<Vec3> {
    let length = v.length();
    (length.is_finite() && length > 0.0).then(|| v * (1.0 / length))
}

/// Largest cosine and largest absolute sine over `[lo, hi]`.
fn trig_peaks(lo: f64, hi: f64) -> (f64, f64) {
    let holds = |angle: f64| ((lo - angle) / TAU).ceil().mul_add(TAU, angle) <= hi;
    let cos = if holds(0.0) {
        1.0
    } else {
        lo.cos().max(hi.cos())
    };
    let sin = if holds(FRAC_PI_2) || holds(-FRAC_PI_2) {
        1.0
    } else {
        lo.sin().abs().max(hi.sin().abs())
    };
    (cos, sin)
}

impl Surface {
    /// The carrier relative to `origin`; `on` is a point of its boundary.
    pub fn read(surface: &FaceSurface, origin: Point3, on: Point3) -> Option<Self> {
        Some(match surface {
            FaceSurface::Plane { normal, d } => {
                let length = normal.length();
                let n = unit(*normal)?;
                // Level the plane at a stored corner: `d` alone carries the
                // rounding of the world coordinates.
                let off = plane_offset(*normal, *d, on) / length;
                if !off.is_finite() {
                    return None;
                }
                let o = (on - origin) - n * off;
                let helper = if n.x().abs() <= n.y().abs() && n.x().abs() <= n.z().abs() {
                    Vec3::new(1.0, 0.0, 0.0)
                } else if n.y().abs() <= n.z().abs() {
                    Vec3::new(0.0, 1.0, 0.0)
                } else {
                    Vec3::new(0.0, 0.0, 1.0)
                };
                let x = unit(helper.cross(n))?;
                Self::Plane {
                    o,
                    x,
                    y: n.cross(x),
                    n,
                }
            }
            FaceSurface::Cylinder(c) => Self::Cylinder {
                frame: Frame::new(c.origin() - origin, c.x_axis(), c.y_axis(), c.axis()),
                r: c.radius(),
            },
            FaceSurface::Cone(c) => {
                let (sin, cos) = c.half_angle().sin_cos();
                Self::Cone {
                    frame: Frame::new(c.apex() - origin, c.x_axis(), c.y_axis(), c.axis()),
                    sin,
                    cos,
                }
            }
            FaceSurface::Sphere(s) => Self::Sphere {
                frame: Frame::new(s.center() - origin, s.x_axis(), s.y_axis(), s.z_axis()),
                r: s.radius(),
            },
            FaceSurface::Torus(t) => Self::Torus {
                frame: Frame::new(t.center() - origin, t.x_axis(), t.y_axis(), t.z_axis()),
                big: t.major_radius(),
                small: t.minor_radius(),
            },
            FaceSurface::Nurbs(s) => {
                let points = s
                    .control_points()
                    .iter()
                    .map(|row| row.iter().map(|&p| point(p - origin)).collect())
                    .collect();
                let scale = level(s.weights().iter().flatten().copied())?;
                let weights = s.weights().iter();
                let weights = weights.map(|row| row.iter().map(|w| w * scale).collect());
                Self::Nurbs(Box::new(
                    NurbsSurface::new(
                        s.degree_u(),
                        s.degree_v(),
                        s.knots_u().to_vec(),
                        s.knots_v().to_vec(),
                        points,
                        weights.collect(),
                    )
                    .ok()?,
                ))
            }
        })
    }

    #[must_use]
    pub fn jet(&self, u: f64, v: f64) -> Jet {
        match self {
            Self::Plane { o, x, y, .. } => Jet {
                p: *o + *x * u + *y * v,
                d: [*x, *y],
                dd: [ZERO; 3],
            },
            Self::Cylinder { frame, r } => {
                let (e, t) = frame.radial(u);
                Jet {
                    p: frame.o + e * *r + frame.z * v,
                    d: [t * *r, frame.z],
                    dd: [e * -*r, ZERO, ZERO],
                }
            }
            Self::Cone { frame, sin, cos } => {
                let (e, t) = frame.radial(u);
                let along = e * *cos + frame.z * *sin;
                Jet {
                    p: frame.o + along * v,
                    d: [t * (v * cos), along],
                    dd: [e * (-v * cos), t * *cos, ZERO],
                }
            }
            Self::Sphere { frame, r } => tube(frame, 0.0, *r, u, v),
            Self::Torus { frame, big, small } => tube(frame, *big, *small, u, v),
            Self::Nurbs(s) => {
                let d = s.derivatives(u, v, 2);
                let at = |i: usize, j: usize| {
                    d.get(i).and_then(|row| row.get(j)).copied().unwrap_or(ZERO)
                };
                Jet {
                    p: at(0, 0),
                    d: [at(1, 0), at(0, 1)],
                    dd: [at(2, 0), at(1, 1), at(0, 2)],
                }
            }
        }
    }

    /// Enclosure and tangents of an analytic cell.
    fn enclose(&self, lo: [f64; 2], hi: [f64; 2]) -> (Span, [Tangent; 2]) {
        let [u, v] = [0, 1].map(|i| lo[i].midpoint(hi[i]));
        let [hu, hv] = [0, 1].map(|i| 0.5 * (hi[i] - lo[i]));
        let jet = self.jet(u, v);
        let (z, er, ez, tangents) = match self {
            Self::Plane { x, y, n, .. } => (*n, 0.0, 0.0, [(*x, 0.0), (*y, 0.0)]),
            Self::Cylinder { frame, r } => (
                frame.z,
                0.5 * r * hu * hu,
                0.0,
                [(jet.d[0] * (1.0 / r), hu), (frame.z, 0.0)],
            ),
            Self::Cone { frame, cos, .. } => {
                let far = lo[1].abs().max(hi[1].abs());
                (
                    frame.z,
                    cos * hu * (0.5 * far * hu + hv),
                    0.0,
                    [(frame.radial(u).1, hu), (jet.d[1], cos * hu)],
                )
            }
            Self::Sphere { frame, r } => tube_bounds(frame, 0.0, *r, (lo, hi), u, v),
            Self::Torus { frame, big, small } => tube_bounds(frame, *big, *small, (lo, hi), u, v),
            Self::Nurbs(_) => (
                Vec3::new(0.0, 0.0, 1.0),
                f64::INFINITY,
                0.0,
                [(ZERO, 0.0); 2],
            ),
        };
        (
            Span {
                c: jet.p,
                a: jet.d[0] * hu,
                b: jet.d[1] * hv,
                z,
                er,
                ez,
            },
            tangents.map(|(dir, slack)| Tangent { dir, slack }),
        )
    }

    /// Bounds of the true partials over an analytic cell: a centre and a
    /// radius for each.
    #[must_use]
    pub fn partials(&self, lo: [f64; 2], hi: [f64; 2]) -> [(Vec3, f64); 2] {
        let [u, v] = [0, 1].map(|i| lo[i].midpoint(hi[i]));
        let [hu, hv] = [0, 1].map(|i| 0.5 * (hi[i] - lo[i]));
        let jet = self.jet(u, v);
        let slack = match self {
            Self::Plane { .. } => [0.0, 0.0],
            Self::Cylinder { r, .. } => [r * hu, 0.0],
            Self::Cone { cos, .. } => {
                let far = lo[1].abs().max(hi[1].abs());
                [cos * (far * hu + hv), cos * hu]
            }
            Self::Sphere { r, .. } => [r * (hu + hv), r * (hu + hv)],
            Self::Torus { big, small, .. } => [(big + small) * hu + small * hv, small * (hu + hv)],
            Self::Nurbs(_) => [f64::INFINITY; 2],
        };
        [(jet.d[0], slack[0]), (jet.d[1], slack[1])]
    }

    /// A length that bounds the numbers behind every point of the carrier
    /// near the origin.
    #[must_use]
    pub fn size(&self) -> f64 {
        match self {
            Self::Plane { o, .. } => o.length(),
            Self::Cylinder { frame, r } | Self::Sphere { frame, r } => frame.o.length() + r,
            Self::Cone { frame, .. } => frame.o.length(),
            Self::Torus { frame, big, small } => frame.o.length() + big + small,
            Self::Nurbs(s) => {
                let points = s.control_points().iter().flatten();
                most(points.map(|&p| vector(p).length()))
            }
        }
    }

    /// A direction every ruling of the surface follows.
    fn ruling(&self) -> Option<(Vec3, f64)> {
        match self {
            Self::Cylinder { frame, .. } => Some((frame.z, 0.0)),
            Self::Nurbs(s) => extrusion(s),
            Self::Plane { .. } | Self::Cone { .. } | Self::Sphere { .. } | Self::Torus { .. } => {
                None
            }
        }
    }

    /// Whether a straight segment of the surface runs through every one of
    /// its points, ending only on a boundary, a crease or an apex.
    #[must_use]
    pub fn ruled(&self) -> bool {
        match self {
            Self::Plane { .. } | Self::Cylinder { .. } | Self::Cone { .. } => true,
            Self::Nurbs(s) => s.degree_u() == 1 || s.degree_v() == 1,
            Self::Sphere { .. } | Self::Torus { .. } => false,
        }
    }

    /// An axis of revolution. A plane has every normal line and a sphere
    /// every line through its centre.
    #[must_use]
    pub fn axis(&self) -> Axis {
        match self {
            Self::Plane { n, .. } => Axis::Normal(*n),
            Self::Cylinder { frame, .. } | Self::Cone { frame, .. } | Self::Torus { frame, .. } => {
                Axis::Line(frame.o, frame.z)
            }
            Self::Sphere { frame, .. } => Axis::Centre(frame.o),
            Self::Nurbs(_) => Axis::None,
        }
    }
}

/// The axes a carrier is a surface (or curve) of revolution about.
#[derive(Clone, Copy, Debug)]
pub enum Axis {
    None,
    Line(Vec3, Vec3),
    Normal(Vec3),
    Centre(Vec3),
}

/// `n·p − d` for a stored plane, with the products carried exactly so a far
/// placement keeps the offset of its own corner.
fn plane_offset(n: Vec3, d: f64, p: Point3) -> f64 {
    let mut sum = -d;
    let mut tail = 0.0;
    for (a, b) in n.0.into_iter().zip(p.0) {
        let product = a * b;
        let low = a.mul_add(b, -product);
        let next = sum + product;
        let back = next - sum;
        tail += (sum - (next - back)) + (product - back) + low;
        sum = next;
    }
    sum + tail
}

#[must_use]
pub fn point(v: Vec3) -> Point3 {
    Point3::new(v.x(), v.y(), v.z())
}

fn tube(frame: &Frame, big: f64, small: f64, u: f64, v: f64) -> Jet {
    let (e, t) = frame.radial(u);
    let (sin, cos) = v.sin_cos();
    let rho = small.mul_add(cos, big);
    Jet {
        p: frame.o + e * rho + frame.z * (small * sin),
        d: [t * rho, (frame.z * cos - e * sin) * small],
        dd: [
            e * -rho,
            t * (-small * sin),
            (e * cos + frame.z * sin) * -small,
        ],
    }
}

type Bounds = (Vec3, f64, f64, [(Vec3, f64); 2]);

fn tube_bounds(
    frame: &Frame,
    big: f64,
    small: f64,
    (lo, hi): ([f64; 2], [f64; 2]),
    u: f64,
    v: f64,
) -> Bounds {
    let [hu, hv] = [0, 1].map(|i| 0.5 * (hi[i] - lo[i]));
    let (cos, sin) = trig_peaks(lo[1], hi[1]);
    let low = lo[1].cos().min(hi[1].cos());
    // The least cosine is at the ends or, across π, minus one.
    let low = if trig_peaks(lo[1] - PI, hi[1] - PI).0 >= 1.0 {
        -1.0
    } else {
        low
    };
    let bend = cos.abs().max(low.abs());
    let rho = small
        .mul_add(cos, big)
        .abs()
        .max(small.mul_add(low, big).abs());
    let er = 0.5 * (rho * hu * hu + 2.0 * small * sin * hu * hv + small * bend * hv * hv);
    let ez = 0.5 * small * sin * hv * hv;
    let (e, t) = frame.radial(u);
    let (sv, cv) = v.sin_cos();
    (
        frame.z,
        er,
        ez,
        [(t, hu), (frame.z * cv - e * sv, hv + sin * hu)],
    )
}

/// How far a net may be off flat or off a translation and still be read as
/// one: the rounding of a far placement. It is charged to the bound.
const LOOSE: f64 = 1e-10;

/// The one vector that carries one edge of the net to the other, when the
/// surface is a translation of a curve along it, and how far off that the net
/// is.
fn extrusion(s: &NurbsSurface) -> Option<(Vec3, f64)> {
    let points = s.control_points();
    let weights = s.weights();
    let translate = |pairs: &mut dyn Iterator<Item = ((Point3, f64), (Point3, f64))>| {
        let (mut step, mut off): (Option<Vec3>, f64) = (None, 0.0);
        for ((p, v), (q, w)) in pairs {
            let d = q - p;
            let first = *step.get_or_insert(d);
            off = off.max((d - first).length());
            if (v - w).abs() > 4.0 * f64::EPSILON * v.abs() || off > LOOSE {
                return None;
            }
        }
        Some((unit(step?)?, off))
    };
    if s.degree_v() == 1 && points.iter().all(|row| row.len() == 2) {
        return translate(
            &mut points
                .iter()
                .zip(weights)
                .map(|(p, w)| ((p[0], w[0]), (p[1], w[1]))),
        );
    }
    if s.degree_u() == 1 && points.len() == 2 {
        return translate(
            &mut (0..points[0].len())
                .map(|j| ((points[0][j], weights[0][j]), (points[1][j], weights[1][j]))),
        );
    }
    None
}

impl Curve {
    pub fn read(curve: &EdgeCurve, origin: Point3, start: Point3, end: Point3) -> Option<Self> {
        Some(match curve {
            EdgeCurve::Line => {
                let (p, q) = (start - origin, end - origin);
                if p == q {
                    Self::Point(p)
                } else {
                    Self::Line(p, q)
                }
            }
            EdgeCurve::Circle(c) => Self::Ellipse {
                frame: Frame::new(c.center() - origin, c.u_axis(), c.v_axis(), c.normal()),
                a: c.radius(),
                b: c.radius(),
            },
            EdgeCurve::Ellipse(c) => Self::Ellipse {
                frame: Frame::new(c.center() - origin, c.u_axis(), c.v_axis(), c.normal()),
                a: c.semi_major(),
                b: c.semi_minor(),
            },
            EdgeCurve::Parabola(c) => Self::Parabola {
                frame: Frame::new(
                    c.vertex() - origin,
                    c.axis_dir(),
                    c.u_axis(),
                    unit(c.axis_dir().cross(c.u_axis()))?,
                ),
                k: 0.25 / c.focal_length(),
            },
            EdgeCurve::Hyperbola(c) => Self::Hyperbola {
                frame: Frame::new(c.center() - origin, c.u_axis(), c.v_axis(), c.normal()),
                a: c.semi_major(),
                b: c.semi_minor(),
            },
            EdgeCurve::NurbsCurve(c) => {
                let points = c
                    .control_points()
                    .iter()
                    .map(|&p| point(p - origin))
                    .collect();
                let scale = level(c.weights().iter().copied())?;
                let weights = c.weights().iter().map(|w| w * scale).collect();
                Self::Nurbs(Box::new(
                    NurbsCurve::new(c.degree(), c.knots().to_vec(), points, weights).ok()?,
                ))
            }
        })
    }

    #[must_use]
    pub fn jet(&self, t: f64) -> Jet {
        let flat = |p, d, dd| Jet {
            p,
            d: [d, ZERO],
            dd: [dd, ZERO, ZERO],
        };
        match self {
            Self::Point(p) => flat(*p, ZERO, ZERO),
            Self::Line(p, q) => {
                // Both ends are met exactly.
                let at = if t <= 0.5 {
                    *p + (*q - *p) * t
                } else {
                    *q - (*q - *p) * (1.0 - t)
                };
                flat(at, *q - *p, ZERO)
            }
            Self::Ellipse { frame, a, b } => {
                let (sin, cos) = t.sin_cos();
                let off = frame.x * (a * cos) + frame.y * (b * sin);
                flat(
                    frame.o + off,
                    frame.y * (b * cos) - frame.x * (a * sin),
                    off * -1.0,
                )
            }
            Self::Parabola { frame, k } => flat(
                frame.o + frame.y * t + frame.x * (t * t * k),
                frame.y + frame.x * (2.0 * t * k),
                frame.x * (2.0 * k),
            ),
            Self::Hyperbola { frame, a, b } => {
                let off = frame.x * (a * t.cosh()) + frame.y * (b * t.sinh());
                flat(
                    frame.o + off,
                    frame.x * (a * t.sinh()) + frame.y * (b * t.cosh()),
                    off,
                )
            }
            Self::Nurbs(c) => {
                let d = c.derivatives2(t);
                flat(d[0], d[1], d[2])
            }
        }
    }

    fn enclose(&self, lo: f64, hi: f64) -> (Span, [Tangent; 2]) {
        let (t, h) = (lo.midpoint(hi), 0.5 * (hi - lo));
        let jet = self.jet(t);
        let (z, bend) = match self {
            Self::Point(_) | Self::Line(..) => (Vec3::new(0.0, 0.0, 1.0), 0.0),
            Self::Ellipse { frame, a, b } => (frame.z, a.abs().max(b.abs())),
            Self::Parabola { frame, k } => (frame.z, 2.0 * k.abs()),
            Self::Hyperbola { frame, a, b } => {
                let far = lo.abs().max(hi.abs());
                (frame.z, a.abs() * far.cosh() + b.abs() * far.sinh())
            }
            Self::Nurbs(_) => (Vec3::new(0.0, 0.0, 1.0), f64::INFINITY),
        };
        (
            Span {
                c: jet.p,
                a: jet.d[0] * h,
                b: ZERO,
                z,
                er: 0.5 * bend * h * h,
                ez: 0.0,
            },
            [
                Tangent {
                    dir: jet.d[0],
                    slack: bend * h,
                },
                Tangent {
                    dir: ZERO,
                    slack: f64::INFINITY,
                },
            ],
        )
    }

    #[must_use]
    pub fn size(&self) -> f64 {
        match self {
            Self::Point(p) => p.length(),
            Self::Line(p, q) => p.length().max(q.length()),
            Self::Ellipse { frame, a, b } => frame.o.length() + a.abs() + b.abs(),
            Self::Parabola { frame, .. } => frame.o.length(),
            Self::Hyperbola { frame, a, b } => frame.o.length() + a.abs() + b.abs(),
            Self::Nurbs(c) => most(c.control_points().iter().map(|&p| vector(p).length())),
        }
    }

    /// The normal of a plane holding the whole curve, and how far off it the
    /// curve may be; a line has none of its own.
    fn plane(&self) -> Option<(Vec3, f64)> {
        let normal = match self {
            Self::Ellipse { frame, .. }
            | Self::Parabola { frame, .. }
            | Self::Hyperbola { frame, .. } => Some(frame.z),
            Self::Nurbs(c) => return flat_net(c),
            Self::Point(_) | Self::Line(..) => None,
        };
        normal.map(|n| (n, 0.0))
    }
}

/// The normal of the plane of a control polygon, if one holds every point,
/// and how far off it the points are.
fn flat_net(c: &NurbsCurve) -> Option<(Vec3, f64)> {
    let points = c.control_points();
    let first = *points.first()?;
    let far = points
        .iter()
        .map(|&p| p - first)
        .max_by(|a, b| a.length().total_cmp(&b.length()))?;
    let normal = points
        .iter()
        .map(|&p| far.cross(p - first))
        .max_by(|a, b| a.length().total_cmp(&b.length()))?;
    let n = unit(normal)?;
    let off = most(points.iter().map(|&p| (p - first).dot(n).abs()));
    (off <= LOOSE).then_some((n, off))
}

/// What a trim says of a cell.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum State {
    /// Every point of the cell is on the piece.
    Inside,
    /// Undecided: the cell stays a superset.
    Maybe,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Kids {
    Unsplit,
    /// Children, `NONE` for one proven outside the trim.
    Split([u32; 2]),
}

pub const NONE: u32 = u32::MAX;

#[derive(Debug)]
pub struct Node {
    pub lo: [f64; 2],
    pub hi: [f64; 2],
    pub span: Span,
    pub tangents: [Tangent; 2],
    pub state: State,
    pub kids: Kids,
    pub net: Option<Box<Net>>,
}

impl Node {
    #[must_use]
    pub fn centre(&self) -> [f64; 2] {
        [0, 1].map(|i| self.lo[i].midpoint(self.hi[i]))
    }
}

#[derive(Debug)]
pub enum Carrier {
    Surface(Surface),
    Curve(Curve),
}

/// A face, an edge or a vertex with its tree of cells.
#[derive(Debug)]
pub struct Piece {
    pub carrier: Carrier,
    pub dims: usize,
    pub nodes: Vec<Node>,
    pub roots: Vec<u32>,
    pub lo: [f64; 2],
    pub hi: [f64; 2],
    pub ruling: Option<Vec3>,
    pub flat: Option<Vec3>,
    /// How far the piece may be off a carrier that has its ruling or its
    /// plane exactly.
    pub loose: f64,
    /// Whether points of the piece may serve as witnesses.
    pub proven: bool,
}

impl Piece {
    #[must_use]
    pub fn vertex(p: Vec3, proven: bool) -> Self {
        let mut piece = Self::bare(Carrier::Curve(Curve::Point(p)), 0, [0.0; 2], [0.0; 2]);
        piece.proven = proven;
        piece.root(None);
        piece
    }

    fn bare(carrier: Carrier, dims: usize, lo: [f64; 2], hi: [f64; 2]) -> Self {
        let (ruling, flat) = match &carrier {
            Carrier::Surface(s) => (s.ruling(), None),
            Carrier::Curve(c) => (None, c.plane()),
        };
        let loose = ruling.or(flat).map_or(0.0, |(_, off)| off);
        Self {
            carrier,
            dims,
            nodes: Vec::new(),
            roots: Vec::new(),
            lo,
            hi,
            ruling: ruling.map(|r| r.0),
            flat: flat.map(|f| f.0),
            loose,
            proven: true,
        }
    }

    fn root(&mut self, net: Option<Box<Net>>) {
        let id = self.push(self.lo, self.hi, State::Inside, net);
        self.roots.push(id);
    }

    #[must_use]
    pub fn curve(curve: Curve, lo: f64, hi: f64) -> Option<Self> {
        if let Curve::Point(p) = curve {
            return Some(Self::vertex(p, true));
        }
        let mut piece = Self::bare(Carrier::Curve(curve.clone()), 1, [lo, 0.0], [hi, 0.0]);
        let Curve::Nurbs(c) = &curve else {
            piece.root(None);
            return Some(piece);
        };
        for segment in curve_to_bezier_segments(c).ok()? {
            let (a, b) = segment.domain();
            if b <= lo || a >= hi {
                continue;
            }
            // Only the part of the span the trim uses matters: halve towards
            // it while a half is unused, so a long carrier stays cheap.
            let net = Net::new(
                &segment
                    .control_points()
                    .iter()
                    .map(|&p| vec![p])
                    .collect::<Vec<_>>(),
                &segment
                    .weights()
                    .iter()
                    .map(|&w| vec![w])
                    .collect::<Vec<_>>(),
            )?;
            let id = piece.push([a, 0.0], [b, 0.0], State::Inside, Some(Box::new(net)));
            if a < lo || b > hi {
                piece.nodes[id as usize].state = State::Maybe;
            }
            piece.roots.push(id);
        }
        (!piece.roots.is_empty()).then_some(piece)
    }

    #[must_use]
    pub fn surface(surface: Surface, lo: [f64; 2], hi: [f64; 2]) -> Option<Self> {
        let mut piece = Self::bare(Carrier::Surface(surface.clone()), 2, lo, hi);
        let Surface::Nurbs(s) = &surface else {
            piece.root(None);
            return Some(piece);
        };
        for patch in surface_to_bezier_patches(s).ok()? {
            let net = Net::new(patch.surface.control_points(), patch.surface.weights())?;
            let id = piece.push(
                [patch.u_range.0, patch.v_range.0],
                [patch.u_range.1, patch.v_range.1],
                State::Inside,
                Some(Box::new(net)),
            );
            piece.roots.push(id);
        }
        (!piece.roots.is_empty()).then_some(piece)
    }

    #[allow(clippy::cast_possible_truncation)]
    pub fn push(&mut self, lo: [f64; 2], hi: [f64; 2], state: State, net: Option<Box<Net>>) -> u32 {
        let (span, tangents) = match (&net, &self.carrier) {
            (Some(net), Carrier::Surface(_)) => net.enclose(self.ruling),
            (Some(net), Carrier::Curve(_)) => net.enclose(self.flat),
            (None, Carrier::Surface(s)) => s.enclose(lo, hi),
            (None, Carrier::Curve(c)) => c.enclose(lo[0], hi[0]),
        };
        self.nodes.push(Node {
            lo,
            hi,
            span,
            tangents,
            state,
            kids: Kids::Unsplit,
            net,
        });
        (self.nodes.len() - 1) as u32
    }

    #[must_use]
    pub fn jet(&self, at: [f64; 2]) -> Jet {
        match &self.carrier {
            Carrier::Surface(s) => s.jet(at[0], at[1]),
            Carrier::Curve(c) => c.jet(at[0]),
        }
    }

    /// Which chart direction to halve, and the chart boxes of both halves.
    #[must_use]
    pub fn halves(&self, node: u32) -> (usize, [(Vec2, Vec2); 2]) {
        let n = &self.nodes[node as usize];
        let axis = usize::from(self.dims == 2 && n.span.b.length() > n.span.a.length());
        let mid = n.lo[axis].midpoint(n.hi[axis]);
        let (mut low, mut high) = ((n.lo, n.hi), (n.lo, n.hi));
        low.1[axis] = mid;
        high.0[axis] = mid;
        (axis, [low, high])
    }

    /// Halve a curve cell, dropping a half outside the trim.
    pub fn split_curve(&mut self, node: u32) -> [u32; 2] {
        if let Kids::Split(kids) = self.nodes[node as usize].kids {
            return kids;
        }
        let (_, boxes) = self.halves(node);
        let nets = self.nodes[node as usize]
            .net
            .as_ref()
            .map(|net| net.halve(true).map(|n| Some(Box::new(n))));
        let [first, second] = nets.unwrap_or([None, None]);
        let (from, to) = (self.lo[0], self.hi[0]);
        let mut make = |(lo, hi): ([f64; 2], [f64; 2]), net| {
            if hi[0] <= from || lo[0] >= to {
                return NONE;
            }
            let state = if lo[0] < from || hi[0] > to {
                State::Maybe
            } else {
                State::Inside
            };
            self.push(lo, hi, state, net)
        };
        let kids = [make(boxes[0], first), make(boxes[1], second)];
        self.nodes[node as usize].kids = Kids::Split(kids);
        kids
    }
}
