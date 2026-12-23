//! Pieces of edges and patches of surfaces with bounds that hold over their
//! whole extent: a hull of corners widened by how far the shape strays from
//! it, and a cone holding every tangent.

use remus_math::aabb::Aabb3;
use remus_math::vec::{Point3, Vec3};

/// Directions within `half` radians of `axis`. A half angle of `PI` holds
/// every direction.
#[derive(Clone, Copy, Debug)]
pub(super) struct Cone {
    pub axis: Vec3,
    pub half: f64,
}

pub(super) const ANY: Cone = Cone {
    axis: Vec3::new(0.0, 0.0, 1.0),
    half: std::f64::consts::PI,
};

/// The angle between two unit vectors, exact near 0 and PI.
pub(super) fn angle(a: Vec3, b: Vec3) -> f64 {
    a.cross(b).length().atan2(a.dot(b))
}

impl Cone {
    pub const fn exact(axis: Vec3) -> Self {
        Self { axis, half: 0.0 }
    }

    /// A cone holding every convex combination of `vectors`, each moved by
    /// at most `error`.
    pub fn around(vectors: impl Iterator<Item = Vec3> + Clone, error: f64) -> Self {
        let sum = vectors
            .clone()
            .filter_map(|v| v.normalize().ok())
            .fold(Vec3::new(0.0, 0.0, 0.0), |s, v| s + v);
        let Ok(axis) = sum.normalize() else {
            return ANY;
        };
        let mut half = 0.0_f64;
        let mut least = f64::INFINITY;
        for v in vectors {
            let length = v.length();
            if length <= 0.0 && error <= 0.0 {
                continue;
            }
            least = least.min(v.dot(axis));
            if length > 0.0 {
                half = half.max(angle(v * (1.0 / length), axis));
            }
        }
        if least <= error || half >= std::f64::consts::FRAC_PI_2 {
            return ANY;
        }
        Self {
            axis,
            half: half + (error / least).asin() + 1e-12,
        }
    }

    pub fn is_bounded(&self) -> bool {
        self.half < std::f64::consts::FRAC_PI_2
    }
}

/// The cone of `u x v` over every `u` and `v` of two tangent cones.
pub(super) fn normal_cone(u: &Cone, v: &Cone) -> Cone {
    let between = angle(u.axis, v.axis);
    let (sin, cos) = between.sin_cos();
    let spread = u.half + v.half;
    if spread >= between || spread >= std::f64::consts::PI - between {
        return ANY;
    }
    let (su, sv) = (u.half.sin(), v.half.sin());
    let tilt = (su * su + 2.0 * su * sv * cos.abs() + sv * sv).sqrt() / sin;
    let Ok(axis) = u.axis.cross(v.axis).normalize() else {
        return ANY;
    };
    if tilt >= 1.0 {
        return ANY;
    }
    Cone {
        axis,
        half: tilt.asin() + 1e-12,
    }
}

/// A homogeneous Bezier pole: the weighted position and the weight.
pub(super) type Pole = [f64; 4];

fn point(p: Pole) -> Point3 {
    Point3::new(p[0] / p[3], p[1] / p[3], p[2] / p[3])
}

fn mix(a: Pole, b: Pole) -> Pole {
    [0, 1, 2, 3].map(|k| 0.5 * (a[k] + b[k]))
}

/// `(b - a)` as a tangent about `center`: the derivative of the weighted
/// position less `center` times the weight's.
fn step(a: Pole, b: Pole, center: Point3) -> (Vec3, f64) {
    let w = b[3] - a[3];
    (
        Vec3::new(
            b[0] - a[0] - center.x() * w,
            b[1] - a[1] - center.y() * w,
            b[2] - a[2] - center.z() * w,
        ),
        w.abs(),
    )
}

/// How a piece of an edge is halved.
#[derive(Clone, Debug)]
pub(super) enum PieceShape {
    /// A straight or planar convex arc read from its edge's own curve.
    Curve,
    Bezier(Vec<Pole>),
}

/// A stretch `s0..s1` of an edge, `s` running from 0 to 1 along it.
#[derive(Clone, Debug)]
pub(super) struct Piece {
    pub s0: f64,
    pub s1: f64,
    pub ends: [Point3; 2],
    /// How far the piece strays from the segment between its ends.
    pub fat: f64,
    pub tangent: Cone,
    pub shape: PieceShape,
}

impl Piece {
    pub fn bezier(s0: f64, s1: f64, poles: Vec<Pole>) -> Self {
        let last = poles.len() - 1;
        let ends = [point(poles[0]), point(poles[last])];
        #[allow(clippy::cast_precision_loss)]
        let fat = poles
            .iter()
            .enumerate()
            .map(|(i, &p)| {
                let t = i as f64 / last as f64;
                (point(p) - (ends[0] + (ends[1] - ends[0]) * t)).length()
            })
            .fold(0.0, f64::max);
        let center = ends[0] + (ends[1] - ends[0]) * 0.5;
        let radius = (ends[1] - ends[0]).length() * 0.5 + fat;
        let steps = poles.windows(2).map(|w| step(w[0], w[1], center));
        let error = radius * steps.clone().map(|(_, w)| w).fold(0.0, f64::max);
        let tangent = Cone::around(steps.map(|(d, _)| d), error);
        Self {
            s0,
            s1,
            ends,
            fat,
            tangent,
            shape: PieceShape::Bezier(poles),
        }
    }

    pub fn size(&self) -> f64 {
        (self.ends[1] - self.ends[0]).length() + 2.0 * self.fat
    }

    pub fn halves(&self) -> Option<[Self; 2]> {
        let PieceShape::Bezier(poles) = &self.shape else {
            return None;
        };
        let (left, right) = split(poles);
        let mid = 0.5 * (self.s0 + self.s1);
        Some([
            Self::bezier(self.s0, mid, left),
            Self::bezier(mid, self.s1, right),
        ])
    }
}

fn split(poles: &[Pole]) -> (Vec<Pole>, Vec<Pole>) {
    let n = poles.len();
    let mut work = poles.to_vec();
    let (mut left, mut right) = (Vec::with_capacity(n), Vec::with_capacity(n));
    for level in (0..n).rev() {
        left.push(work[0]);
        right.push(work[level]);
        for i in 0..level {
            work[i] = mix(work[i], work[i + 1]);
        }
    }
    right.reverse();
    (left, right)
}

/// How a patch of a surface is halved.
#[derive(Clone, Debug)]
pub(super) enum PatchShape {
    /// Read from its face's own analytic surface.
    Analytic,
    /// Rows along `u`, each a row of poles along `v`.
    Bezier(Vec<Vec<Pole>>),
}

/// The part of a face's surface over `u.0..u.1` by `v.0..v.1`.
#[derive(Clone, Debug)]
pub(super) struct Patch {
    pub u: (f64, f64),
    pub v: (f64, f64),
    /// At `(u0, v0)`, `(u1, v0)`, `(u0, v1)`, `(u1, v1)`.
    pub corners: [Point3; 4],
    /// How far the patch strays from the hull of its corners.
    pub fat: f64,
    pub du: Cone,
    pub dv: Cone,
    pub normal: Cone,
    pub shape: PatchShape,
}

impl Patch {
    #[allow(clippy::cast_precision_loss)]
    pub fn bezier(u: (f64, f64), v: (f64, f64), poles: Vec<Vec<Pole>>) -> Self {
        let (p, q) = (poles.len() - 1, poles[0].len() - 1);
        let corners = [poles[0][0], poles[p][0], poles[0][q], poles[p][q]].map(point);
        let flat = |s: f64, t: f64| {
            let low = corners[0] + (corners[1] - corners[0]) * s;
            let high = corners[2] + (corners[3] - corners[2]) * s;
            low + (high - low) * t
        };
        let mut fat = 0.0_f64;
        for (i, row) in poles.iter().enumerate() {
            for (j, &pole) in row.iter().enumerate() {
                let on = flat(i as f64 / p as f64, j as f64 / q as f64);
                fat = fat.max((point(pole) - on).length());
            }
        }
        let center = flat(0.5, 0.5);
        let radius = corners
            .iter()
            .map(|&c| (c - center).length())
            .fold(0.0, f64::max)
            + fat;
        let along_u: Vec<(Vec3, f64)> = (0..p)
            .flat_map(|i| (0..=q).map(move |j| (i, j)))
            .map(|(i, j)| step(poles[i][j], poles[i + 1][j], center))
            .collect();
        let along_v: Vec<(Vec3, f64)> = (0..=p)
            .flat_map(|i| (0..q).map(move |j| (i, j)))
            .map(|(i, j)| step(poles[i][j], poles[i][j + 1], center))
            .collect();
        let cone = |steps: &[(Vec3, f64)]| {
            let error = radius * steps.iter().map(|s| s.1).fold(0.0, f64::max);
            Cone::around(steps.iter().map(|s| s.0), error)
        };
        let (du, dv) = (cone(&along_u), cone(&along_v));
        Self {
            u,
            v,
            corners,
            fat,
            du,
            dv,
            normal: normal_cone(&du, &dv),
            shape: PatchShape::Bezier(poles),
        }
    }

    pub fn size(&self) -> f64 {
        let [a, b, c, d] = self.corners;
        (d - a).length().max((c - b).length()) + 2.0 * self.fat
    }

    /// Whether `u` is the direction to halve next: the longer one, weighed
    /// by how far its tangents turn.
    pub fn splits_u(&self) -> bool {
        let [a, b, c, d] = self.corners;
        let long_u = (b - a).length().max((d - c).length());
        let long_v = (c - a).length().max((d - b).length());
        let weigh = |length: f64, cone: &Cone| length * (0.2 + cone.half.min(2.0));
        weigh(long_u, &self.du) >= weigh(long_v, &self.dv)
    }

    pub fn halves(&self) -> Option<[Self; 2]> {
        let PatchShape::Bezier(poles) = &self.shape else {
            return None;
        };
        Some(if self.splits_u() {
            let mid = 0.5 * (self.u.0 + self.u.1);
            let q = poles[0].len();
            let mut low = vec![Vec::with_capacity(q); poles.len()];
            let mut high = low.clone();
            for j in 0..q {
                let column: Vec<Pole> = poles.iter().map(|row| row[j]).collect();
                let (left, right) = split(&column);
                for (i, (l, r)) in left.into_iter().zip(right).enumerate() {
                    low[i].push(l);
                    high[i].push(r);
                }
            }
            [
                Self::bezier((self.u.0, mid), self.v, low),
                Self::bezier((mid, self.u.1), self.v, high),
            ]
        } else {
            let mid = 0.5 * (self.v.0 + self.v.1);
            let (low, high) = poles.iter().map(|row| split(row)).unzip();
            [
                Self::bezier(self.u, (self.v.0, mid), low),
                Self::bezier(self.u, (mid, self.v.1), high),
            ]
        })
    }
}

/// A box along the axes.
#[derive(Clone, Copy, Debug)]
pub(super) struct Box3 {
    low: [f64; 3],
    high: [f64; 3],
}

impl Box3 {
    /// Round the hulls of some corners, each widened.
    pub fn round<'a>(hulls: impl Iterator<Item = (&'a [Point3], f64)>) -> Self {
        let mut out = Self {
            low: [f64::INFINITY; 3],
            high: [f64::NEG_INFINITY; 3],
        };
        for (corners, fat) in hulls {
            for corner in corners {
                for k in 0..3 {
                    out.low[k] = out.low[k].min(corner.0[k] - fat);
                    out.high[k] = out.high[k].max(corner.0[k] + fat);
                }
            }
        }
        out
    }

    /// The box widened all round.
    pub fn grown(&self, by: f64) -> Aabb3 {
        let [low, high] = [(self.low, -by), (self.high, by)]
            .map(|([x, y, z], by)| Point3::new(x + by, y + by, z + by));
        Aabb3 {
            min: low,
            max: high,
        }
    }

    /// Where the box begins along `x`.
    pub const fn start(&self) -> f64 {
        self.low[0]
    }

    /// Where the box ends along `x`.
    pub const fn end(&self) -> f64 {
        self.high[0]
    }

    pub fn apart(&self, other: &Self, gap: f64) -> bool {
        (0..3).any(|k| self.low[k] > other.high[k] + gap || other.low[k] > self.high[k] + gap)
    }
}

/// Whether two hulls, each widened by its `fat`, are proven more than `gap`
/// apart along a coordinate axis or one of `axes`.
pub(super) fn apart(
    (p, fat_p): (&[Point3], f64),
    (q, fat_q): (&[Point3], f64),
    axes: &[Vec3],
    gap: f64,
) -> bool {
    let reach = fat_p + fat_q + gap;
    let clear = |span_p: (f64, f64), span_q: (f64, f64)| {
        span_p.0 - span_q.1 > reach || span_q.0 - span_p.1 > reach
    };
    let span = |points: &[Point3], read: &dyn Fn(Point3) -> f64| {
        points
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), &x| {
                let value = read(x);
                (low.min(value), high.max(value))
            })
    };
    for k in 0..3 {
        if clear(span(p, &|x| x.0[k]), span(q, &|x| x.0[k])) {
            return true;
        }
    }
    // Read about a point of the pair, so a far placement does not round.
    let about = p[0];
    axes.iter().any(|&axis| {
        clear(
            span(p, &|x| (x - about).dot(axis)),
            span(q, &|x| (x - about).dot(axis)),
        )
    })
}
