//! Regression: the convex route of `material_distance` answers zero only
//! for a common point it confirms in both bodies, and a positive gap only
//! with a separation certificate above zero (review of #2852).
//!
//! Witnesses within rounding of each other once settled contact and
//! overlap at the witnesses' distance, with no proof of either. Far from
//! the origin the rounding band grew past the linear tolerance: a cone and
//! a box sharing a point 1.33e-5 deep in both read 1.6e-6 apart, and a
//! cone and a box at least 1e-7 apart read as touching, a polytope witness
//! lying 8.6e-8 outside its body.
//!
//! The oracle is independent of the kernel. Every body is read from its own
//! frame and closed forms: membership of a point (a cone by its meridian,
//! a box by its slabs, a ball by its radius), the support function, and a
//! nearest-point map. A gap is constructed exactly: a point of one body
//! where it has a unique outward normal `n`, and a point of the other whose
//! normal cone holds `-n`, placed `g` along `n`. Two parallel supporting
//! planes `g` apart prove the gap is `g`; for `g < 0` a common interior
//! point is found and checked by membership in both. The scene is shifted
//! as a whole after it is built, and the shift's rounding is charged.
//!
//! Far from the origin a refusal is allowed; a wrong sign never is, and a
//! positive gap must be accurate. Near the origin every contact and
//! overlap is pinned to zero, so the route cannot pass by refusing.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::many_single_char_names,
    clippy::too_many_lines,
    clippy::similar_names,
    clippy::cast_precision_loss,
    clippy::float_cmp,
    clippy::disallowed_methods,
    clippy::print_stdout
)]

use remus_math::mat::Mat4;
use remus_operations::distance::{material_distance, solid_interference};
use remus_operations::primitives::{make_box, make_cone, make_sphere};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

type V = [f64; 3];

fn add(a: V, b: V) -> V {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn mul(a: V, s: f64) -> V {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn norm(a: V) -> f64 {
    dot(a, a).sqrt()
}
fn unit(a: V) -> V {
    mul(a, 1.0 / norm(a))
}

/// An orthonormal right-handed frame.
#[derive(Clone, Copy, Debug)]
struct Frame {
    o: V,
    x: V,
    y: V,
    z: V,
}

impl Frame {
    /// From an origin and two directions, made orthonormal.
    fn new(o: V, x: V, y: V) -> Self {
        let x = unit(x);
        let y = unit(sub(y, mul(x, dot(y, x))));
        Self {
            o,
            x,
            y,
            z: cross(x, y),
        }
    }
    fn world(&self, p: V) -> V {
        add(self.o, self.dir(p))
    }
    fn dir(&self, d: V) -> V {
        add(add(mul(self.x, d[0]), mul(self.y, d[1])), mul(self.z, d[2]))
    }
    fn local(&self, p: V) -> V {
        let d = sub(p, self.o);
        [dot(d, self.x), dot(d, self.y), dot(d, self.z)]
    }
    fn local_dir(&self, d: V) -> V {
        [dot(d, self.x), dot(d, self.y), dot(d, self.z)]
    }
    fn shifted(&self, s: V) -> Self {
        Self {
            o: add(self.o, s),
            ..*self
        }
    }
    fn matrix(&self) -> Mat4 {
        let (o, x, y, z) = (self.o, self.x, self.y, self.z);
        Mat4([
            [x[0], y[0], z[0], o[0]],
            [x[1], y[1], z[1], o[1]],
            [x[2], y[2], z[2], o[2]],
            [0.0, 0.0, 0.0, 1.0],
        ])
    }
}

#[derive(Clone, Copy, Debug)]
enum Kind {
    /// Radius `r0` at local `z = 0`, `r1` at `z = h`.
    Cone(f64, f64, f64),
    Box(V),
    Ball(f64),
}

#[derive(Clone, Copy, Debug)]
struct Body {
    frame: Frame,
    kind: Kind,
}

/// The nearest point of segment `ab` to `p`, in the meridian plane.
fn segment_2d(p: [f64; 2], a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    let d = [b[0] - a[0], b[1] - a[1]];
    let l = d[0] * d[0] + d[1] * d[1];
    let t = if l > 0.0 {
        (((p[0] - a[0]) * d[0] + (p[1] - a[1]) * d[1]) / l).clamp(0.0, 1.0)
    } else {
        0.0
    };
    [a[0] + d[0] * t, a[1] + d[1] * t]
}

impl Body {
    fn shifted(self, s: V) -> Self {
        Self {
            frame: self.frame.shifted(s),
            ..self
        }
    }

    fn build(&self, topo: &mut Topology) -> SolidId {
        let solid = match self.kind {
            Kind::Cone(r0, r1, h) => make_cone(topo, r0, r1, h).unwrap(),
            Kind::Box(d) => make_box(topo, d[0], d[1], d[2]).unwrap(),
            Kind::Ball(r) => make_sphere(topo, r, 32).unwrap(),
        };
        transform_solid(topo, solid, &self.frame.matrix())
            .unwrap_or_else(|e| panic!("{e}: {:?}", self.frame));
        solid
    }

    /// How far `p` lies outside: positive outside (at most its distance),
    /// negative inside (at most its depth in magnitude).
    fn excess(&self, p: V) -> f64 {
        let [x, y, z] = self.frame.local(p);
        match self.kind {
            Kind::Cone(r0, r1, h) => {
                let rho = x.hypot(y);
                // The wall's carrier line in the meridian plane, signed.
                let slant = h.hypot(r1 - r0);
                let wall = (rho - r0 - (r1 - r0) * z / h) * h / slant;
                wall.max(-z).max(z - h)
            }
            Kind::Box(d) => (0..3)
                .map(|k| (-[x, y, z][k]).max([x, y, z][k] - d[k]))
                .fold(f64::NEG_INFINITY, f64::max),
            Kind::Ball(r) => x.hypot(y).hypot(z) - r,
        }
    }

    fn nearest(&self, p: V) -> V {
        let l = self.frame.local(p);
        let q = match self.kind {
            Kind::Cone(r0, r1, h) => {
                let rho = l[0].hypot(l[1]);
                let m = [l[2], rho];
                let corners = [[0.0, 0.0], [0.0, r0], [h, r1], [h, 0.0]];
                let inside = m[0] >= 0.0 && m[0] <= h && m[1] <= r0 + (r1 - r0) * m[0] / h;
                let n = if inside {
                    m
                } else {
                    (0..4)
                        .map(|i| segment_2d(m, corners[i], corners[(i + 1) % 4]))
                        .min_by(|a, b| {
                            let da = (a[0] - m[0]).hypot(a[1] - m[1]);
                            let db = (b[0] - m[0]).hypot(b[1] - m[1]);
                            da.total_cmp(&db)
                        })
                        .unwrap()
                };
                let (c, s) = if rho > 0.0 {
                    (l[0] / rho, l[1] / rho)
                } else {
                    (1.0, 0.0)
                };
                [n[1] * c, n[1] * s, n[0]]
            }
            Kind::Box(d) => [
                l[0].clamp(0.0, d[0]),
                l[1].clamp(0.0, d[1]),
                l[2].clamp(0.0, d[2]),
            ],
            Kind::Ball(r) => {
                let n = norm(l);
                if n <= r { l } else { mul(l, r / n) }
            }
        };
        self.frame.world(q)
    }

    /// `min u·x` over the body.
    fn lowest(&self, u: V) -> f64 {
        let ul = self.frame.local_dir(u);
        let at = |q: V| dot(u, self.frame.world(q));
        match self.kind {
            Kind::Cone(r0, r1, h) => {
                let across = ul[0].hypot(ul[1]);
                (at([0.0, 0.0, 0.0]) - r0 * across).min(at([0.0, 0.0, h]) - r1 * across)
            }
            Kind::Box(d) => (0..8)
                .map(|i| {
                    at([
                        if i & 1 == 0 { 0.0 } else { d[0] },
                        if i & 2 == 0 { 0.0 } else { d[1] },
                        if i & 4 == 0 { 0.0 } else { d[2] },
                    ])
                })
                .fold(f64::INFINITY, f64::min),
            Kind::Ball(r) => at([0.0; 3]) - r,
        }
    }

    fn centroid(&self) -> V {
        self.frame.world(match self.kind {
            Kind::Cone(_, _, h) => [0.0, 0.0, 0.6 * h],
            Kind::Box(d) => mul(d, 0.5),
            Kind::Ball(_) => [0.0; 3],
        })
    }

    fn extent(&self) -> f64 {
        match self.kind {
            Kind::Cone(r0, r1, h) => r0.max(r1) + h,
            Kind::Box(d) => norm(d),
            Kind::Ball(r) => r,
        }
    }
}

/// Minimize `f` over `R^n` from `x0` (Nelder–Mead), returning the best.
fn minimize<const N: usize>(f: impl Fn([f64; N]) -> f64, x0: [f64; N], step: f64) -> [f64; N] {
    let mut simplex: Vec<([f64; N], f64)> = (0..=N)
        .map(|i| {
            let mut x = x0;
            if i > 0 {
                x[i - 1] += step;
            }
            (x, f(x))
        })
        .collect();
    for _ in 0..4000 {
        simplex.sort_by(|a, b| a.1.total_cmp(&b.1));
        let worst = simplex[N];
        let mut c = [0.0; N];
        for (x, _) in &simplex[..N] {
            for k in 0..N {
                c[k] += x[k] / N as f64;
            }
        }
        let lerp = |t: f64| {
            let mut x = c;
            for k in 0..N {
                x[k] = c[k] + t * (worst.0[k] - c[k]);
            }
            x
        };
        let r = lerp(-1.0);
        let fr = f(r);
        if fr < simplex[0].1 {
            let e = lerp(-2.0);
            let fe = f(e);
            simplex[N] = if fe < fr { (e, fe) } else { (r, fr) };
        } else if fr < simplex[N - 1].1 {
            simplex[N] = (r, fr);
        } else {
            let k = lerp(0.5);
            let fk = f(k);
            if fk < worst.1 {
                simplex[N] = (k, fk);
            } else {
                let best = simplex[0].0;
                for s in simplex.iter_mut().skip(1) {
                    for k in 0..N {
                        s.0[k] = best[k] + 0.5 * (s.0[k] - best[k]);
                    }
                    s.1 = f(s.0);
                }
            }
        }
    }
    simplex.sort_by(|a, b| a.1.total_cmp(&b.1));
    simplex[0].0
}

/// The deepest common point found: `(point, depth)`, depth positive when
/// the point is inside both bodies by membership.
fn common_interior(a: &Body, b: &Body) -> (V, f64) {
    let f = |p: V| a.excess(p).max(b.excess(p));
    let mut best = (a.centroid(), f(a.centroid()));
    let mut seeds = vec![
        a.centroid(),
        b.centroid(),
        mul(add(a.centroid(), b.centroid()), 0.5),
    ];
    seeds.push(a.nearest(b.centroid()));
    seeds.push(b.nearest(a.centroid()));
    for round in 0..6 {
        for &seed in &seeds {
            let step = 0.5 / f64::from(1 << round);
            let p = minimize(f, seed, step);
            if f(p) < best.1 {
                best = (p, f(p));
            }
        }
        seeds = vec![best.0];
    }
    (best.0, -best.1)
}

/// The best lower bound on the gap from support functions: along a unit
/// `u` from `b` towards `a`, `min u·a - max u·b`.
fn separation(a: &Body, b: &Body, start: V) -> f64 {
    let g = |u: V| a.lowest(u) + b.lowest(mul(u, -1.0));
    let s = unit(start);
    let theta = s[2].clamp(-1.0, 1.0).acos();
    let phi = s[1].atan2(s[0]);
    let dir = |t: [f64; 2]| [t[0].sin() * t[1].cos(), t[0].sin() * t[1].sin(), t[0].cos()];
    let best = minimize(|t| -g(dir(t)), [theta, phi], 1e-3);
    g(dir(best)).max(g(s))
}

/// A body near the origin, in a random frame. Pinned scenes stay put.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
        (z >> 11) as f64 / (1u64 << 53) as f64
    }
    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next()
    }
    fn direction(&mut self) -> V {
        loop {
            let v = [
                self.range(-1.0, 1.0),
                self.range(-1.0, 1.0),
                self.range(-1.0, 1.0),
            ];
            let n = norm(v);
            if n > 0.2 && n <= 1.0 {
                return mul(v, 1.0 / n);
            }
        }
    }
    fn frame(&mut self, o: V) -> Frame {
        let x = self.direction();
        let mut y = self.direction();
        loop {
            if norm(cross(x, y)) >= 0.3 {
                break;
            }
            y = self.direction();
        }
        Frame::new(o, x, y)
    }
}

/// A boundary point of a body in its own frame, with a unit outward normal
/// from its normal cone. `smooth` asks for a point with a unique normal well
/// clear of every edge.
fn feature(kind: Kind, rng: &mut Rng, smooth: bool) -> (V, V, &'static str) {
    let phi = rng.range(0.0, std::f64::consts::TAU);
    let (c, s) = (phi.cos(), phi.sin());
    match kind {
        Kind::Cone(r0, r1, h) => {
            let wall_normal = unit([h * c, h * s, -(r1 - r0)]);
            let pick = if smooth {
                rng.range(0.0, 2.0) as u32
            } else {
                rng.range(0.0, 4.0) as u32
            };
            match pick {
                // The wall, clear of both rims.
                0 => {
                    let z = h * rng.range(0.3, 0.7);
                    let r = r0 + (r1 - r0) * z / h;
                    ([r * c, r * s, z], wall_normal, "wall")
                }
                // The top cap, clear of its rim.
                1 => {
                    let r = r1 * rng.range(0.0, 0.6);
                    ([r * c, r * s, h], [0.0, 0.0, 1.0], "cap")
                }
                // The top rim, any normal between the cap's and the wall's.
                2 => {
                    let w = rng.next();
                    let n = unit(add(mul([0.0, 0.0, 1.0], 1.0 - w), mul(wall_normal, w)));
                    ([r1 * c, r1 * s, h], n, "rim")
                }
                // The apex of a pointed cone, any normal of its polar cone;
                // the bottom rim of a frustum.
                _ => {
                    let w = rng.next();
                    if r0 == 0.0 {
                        // Rulings lean `atan(r1 / h)` off the axis.
                        let limit = (std::f64::consts::FRAC_PI_2 - (r1 / h).atan()) * 0.95;
                        let b = limit * w;
                        ([0.0; 3], [b.sin() * c, b.sin() * s, -b.cos()], "apex")
                    } else {
                        let n = unit(add(mul([0.0, 0.0, -1.0], 1.0 - w), mul(wall_normal, w)));
                        ([r0 * c, r0 * s, 0.0], n, "rim")
                    }
                }
            }
        }
        Kind::Box(d) => {
            // Each axis: low face, high face, or free.
            let axes: Vec<usize> = if smooth {
                vec![rng.range(0.0, 3.0) as usize]
            } else {
                let k = 1 + rng.range(0.0, 3.0) as usize;
                let first = rng.range(0.0, 3.0) as usize;
                (0..k).map(|i| (first + i) % 3).collect()
            };
            let mut q = [0.0; 3];
            let mut n = [0.0; 3];
            for k in 0..3 {
                if axes.contains(&k) {
                    let high = rng.next() < 0.5;
                    q[k] = if high { d[k] } else { 0.0 };
                    n[k] = if high { 1.0 } else { -1.0 } * rng.range(0.3, 1.0);
                } else {
                    q[k] = d[k] * rng.range(0.25, 0.75);
                }
            }
            (q, unit(n), ["face", "edge", "corner"][axes.len() - 1])
        }
        Kind::Ball(r) => {
            let n = rng.direction();
            (mul(n, r), n, "sphere")
        }
    }
}

fn random_kind(rng: &mut Rng, which: u32) -> Kind {
    match which {
        0 => {
            let r0 = if rng.next() < 0.7 {
                0.0
            } else {
                rng.range(0.2, 1.0)
            };
            Kind::Cone(r0, rng.range(0.6, 3.0), rng.range(0.6, 3.0))
        }
        1 => Kind::Box([
            rng.range(0.5, 4.0),
            rng.range(0.5, 4.0),
            rng.range(0.5, 4.0),
        ]),
        _ => Kind::Ball(rng.range(0.5, 3.0)),
    }
}

/// A scene with signed gap `g`: `b` placed so that its feature point lies
/// `g` along `a`'s outward normal, its own normal opposite. Either body may
/// be the smooth one; a ball always is.
struct Scene {
    a: Body,
    b: Body,
    /// `a`'s outward normal at its feature point.
    normal: V,
    /// The features that meet: `a`'s, then `b`'s.
    features: [&'static str; 2],
    /// For `g < 0`, a common interior point and its depth.
    common: Option<(V, f64)>,
}

fn scene(rng: &mut Rng, kinds: (u32, u32), g: f64) -> Scene {
    let (ka, kb) = (random_kind(rng, kinds.0), random_kind(rng, kinds.1));
    let a_smooth = matches!(kb, Kind::Ball(_)) || rng.next() < 0.5;
    let o = [
        rng.range(-3.0, 3.0),
        rng.range(-3.0, 3.0),
        rng.range(-3.0, 3.0),
    ];
    let a = Body {
        frame: rng.frame(o),
        kind: ka,
    };
    let (qa, na, fa) = feature(ka, rng, a_smooth);
    let (qb, nb, fb) = feature(kb, rng, !a_smooth);
    let (pa, n) = (a.frame.world(qa), a.frame.dir(na));
    let pb = add(pa, mul(n, g));
    // Turn `nb` onto `-n`, with a random spin about it.
    let local = Frame::new([0.0; 3], nb, rng.direction());
    let spin = rng.direction();
    let target = Frame::new([0.0; 3], mul(n, -1.0), {
        let mut s = spin;
        if norm(cross(n, s)) < 0.3 {
            s = cross(n, [1.0, 0.0, 0.0]);
            if norm(s) < 0.3 {
                s = cross(n, [0.0, 1.0, 0.0]);
            }
        }
        s
    });
    // The rotation maps `local`'s axes onto `target`'s.
    let rot = |v: V| target.dir(local.local_dir(v));
    let (x, y) = (rot([1.0, 0.0, 0.0]), rot([0.0, 1.0, 0.0]));
    let frame_b = Frame::new([0.0; 3], x, y);
    let o = sub(pb, frame_b.dir(qb));
    let b = Body {
        frame: Frame { o, ..frame_b },
        kind: kb,
    };
    // For an overlap the smooth body's point lies |g| inside it, within
    // the other body's boundary; a hair from there towards the other
    // body's middle lies inside both.
    let common = (g < 0.0).then(|| {
        let (start, other) = if a_smooth { (pb, &b) } else { (pa, &a) };
        let into = unit(sub(other.centroid(), start));
        let p = add(start, mul(into, -g * 1e-3));
        (p, -(a.excess(p).max(b.excess(p))))
    });
    Scene {
        a,
        b,
        normal: n,
        features: [fa, fb],
        common,
    }
}

/// How one reading went against the oracle.
#[derive(Debug, PartialEq, Eq)]
enum Verdict {
    Answered,
    Refused,
    Wrong(String),
}

/// Judge a distance reading against a signed gap `g`, known to within
/// `unc` of the placed bodies, with positive answers held to `acc`.
fn judge(reading: Result<f64, String>, g: f64, unc: f64, acc: f64) -> Verdict {
    let Ok(d) = reading else {
        return Verdict::Refused;
    };
    if d.is_nan() || d < 0.0 {
        return Verdict::Wrong(format!("distance {d}"));
    }
    if g > unc {
        if d == 0.0 {
            return Verdict::Wrong(format!("gap {g} read as contact"));
        }
        if (d - g).abs() > acc {
            return Verdict::Wrong(format!("gap {g} read as {d}"));
        }
    } else if g < -unc {
        if d != 0.0 {
            return Verdict::Wrong(format!("overlap {g} read as gap {d}"));
        }
    } else if d > g.max(0.0) + acc {
        return Verdict::Wrong(format!("contact {g} read as gap {d}"));
    }
    Verdict::Answered
}

const PLACEMENTS: [V; 4] = [
    [0.0, 0.0, 0.0],
    [300.0, -200.0, 100.0],
    [1e6, -3e5, 2e5],
    [4e6, 1e6, -3e6],
];

const GAPS: [f64; 11] = [
    0.0, 1e-9, -1e-9, 1e-7, -1e-7, 1e-6, -1e-6, 1e-5, -1e-5, 1e-4, -1e-4,
];

/// `(unc, acc)` at a placement: the rounding of placing the bodies, and the
/// accuracy a positive answer is held to.
fn bands(shift: V) -> (f64, f64) {
    let reach = shift.iter().fold(0.0_f64, |m, x| m.max(x.abs())) + 20.0;
    (
        64.0 * f64::EPSILON * reach,
        1e-9 + 4096.0 * f64::EPSILON * reach,
    )
}

fn reading(topo: &Topology, a: SolidId, b: SolidId) -> Result<f64, String> {
    material_distance(topo, a, b)
        .map(|hit| hit.distance)
        .map_err(|e| e.to_string())
}

/// Every pair kind at every placement and gap, `seeds` scenes each, both
/// orders, with the interference reading on the first `checked` seeds.
fn differential(seeds: u64, checked: u64) -> (Vec<String>, Vec<String>) {
    let mut wrong = Vec::new();
    let mut unanswered = Vec::new();
    let mut table = std::collections::BTreeMap::<String, [usize; 2]>::new();
    for (pair, kinds) in [
        ("cone-cone", (0, 0)),
        ("cone-box", (0, 1)),
        ("cone-ball", (0, 2)),
    ] {
        for (pi, shift) in PLACEMENTS.iter().enumerate() {
            let (unc, acc) = bands(*shift);
            for &g in &GAPS {
                for seed in 0..seeds {
                    let mut rng = Rng(seed * 7919 + (pi as u64) * 104_729 + g.to_bits() % 1009);
                    let s = scene(&mut rng, kinds, g);
                    if let Some((_, depth)) = s.common {
                        assert!(depth > 0.0, "{pair} {g}: no common interior point");
                    } else {
                        // Two supporting planes square to `n`, `g` apart.
                        let n = s.normal;
                        let lower = s.a.lowest(mul(n, -1.0)) + s.b.lowest(n);
                        assert!(
                            (lower - g).abs() <= 1e-12 * (1.0 + s.a.extent() + s.b.extent()),
                            "{pair} {g}: supporting planes {lower} apart"
                        );
                    }
                    let (a, b) = (s.a.shifted(*shift), s.b.shifted(*shift));
                    let mut topo = Topology::new();
                    let (ia, ib) = (a.build(&mut topo), b.build(&mut topo));
                    let name = format!("{pair} shift {shift:?} g {g:e} seed {seed}");
                    for (order, x, y) in [("a b", ia, ib), ("b a", ib, ia)] {
                        let r = reading(&topo, x, y);
                        let v = judge(r, g, unc, acc);
                        let pinned = pi < 2
                            && s.features
                                .iter()
                                .any(|f| ["apex", "corner", "sphere"].contains(f));
                        if pinned && v == Verdict::Refused {
                            unanswered.push(format!("{name} ({order}) {:?}", s.features));
                        }
                        let key = format!("{pair} {:>7.0e} {g:>7.0e}", shift[0]);
                        let row = table.entry(key).or_default();
                        row[usize::from(v != Verdict::Answered)] += 1;
                        if let Verdict::Wrong(m) = v {
                            wrong.push(format!("{name} ({order}): {m}"));
                        }
                    }
                    if seed < checked {
                        let v = match solid_interference(&topo, ia, ib) {
                            Ok((volume, gap)) => {
                                if volume > 0.0 && g > unc {
                                    Verdict::Wrong(format!("shared volume {volume} across gap {g}"))
                                } else if volume > 0.0 && gap != 0.0 {
                                    Verdict::Wrong(format!("volume {volume} with gap {gap}"))
                                } else if volume > 0.0 {
                                    Verdict::Answered
                                } else {
                                    judge(Ok(gap), g, unc, acc)
                                }
                            }
                            Err(_) => Verdict::Refused,
                        };
                        if let Verdict::Wrong(m) = v {
                            wrong.push(format!("{name} interference: {m}"));
                        }
                    }
                }
            }
        }
    }
    for (k, [answered, refused]) in &table {
        println!("{k}: answered {answered} refused {refused}");
    }
    (wrong, unanswered)
}

#[test]
fn seeded_pairs_never_read_the_wrong_sign() {
    let (wrong, unanswered) = differential(8, 2);
    assert!(wrong.is_empty(), "{wrong:#?}");
    assert!(unanswered.is_empty(), "{unanswered:#?}");
}

/// The nearest points of two separated bodies, by alternating projections
/// (the oracle's own maps), `a`'s first.
fn nearest_pair(a: &Body, b: &Body) -> (V, V) {
    let mut pb = b.nearest(a.centroid());
    let mut pa = a.nearest(pb);
    for _ in 0..200_000 {
        pb = b.nearest(pa);
        pa = a.nearest(pb);
    }
    (pa, pb)
}

/// `b` moved along the line between the nearest points so the signed gap
/// becomes about `target` (negative: pushed that far into `a`).
fn moved_to(a: &Body, b: &Body, target: f64) -> Body {
    let (pa, pb) = nearest_pair(a, b);
    let gap = norm(sub(pb, pa));
    let u = unit(sub(pb, pa));
    Body {
        frame: Frame {
            o: add(b.frame.o, mul(u, target - gap)),
            ..b.frame
        },
        ..*b
    }
}

/// The review's first reproducer: a cone and a box both shifted by
/// `(4e6, 1e6, -3e6)` share a point 1.33e-5 deep in both, which the convex
/// route read as 1.6e-6 apart.
#[test]
fn overlap_far_out_is_never_a_gap() {
    let shift = [4e6, 1e6, -3e6];
    let cone = Body {
        frame: Frame::new(
            [0.0; 3],
            [0.40522, 0.44562, 0.79826],
            [0.45717, -0.85492, 0.24517],
        ),
        kind: Kind::Cone(0.0, 2.770_875_516_743_369, 0.883_452_310_157_897_3),
    };
    let block = Body {
        frame: Frame::new(
            [2.88178, -0.69904, 5.64340],
            [-0.95583, -0.29201, -0.03347],
            [0.05010, -0.04965, -0.99751],
        ),
        kind: Kind::Box([0.76925, 4.92809, 2.12808]),
    };
    let (point, depth) = common_interior(&cone, &block);
    println!("common point {point:?} depth {depth:e}");
    assert!(depth > 1e-6, "the oracle finds no overlap: {depth:e}");
    let mut topo = Topology::new();
    let (a, b) = (
        cone.shifted(shift).build(&mut topo),
        block.shifted(shift).build(&mut topo),
    );
    for (x, y) in [(a, b), (b, a)] {
        let r = reading(&topo, x, y);
        println!("material distance {r:?}");
        assert!(matches!(r, Ok(0.0) | Err(_)), "{r:?}");
    }
    let r = solid_interference(&topo, a, b);
    println!("interference {r:?}");
    assert!(matches!(r, Ok((_, 0.0)) | Err(_)), "{r:?}");
    assert!(!matches!(r, Ok((0.0, 0.0))), "{r:?}");
}

/// The review's second reproducer: a frustum and a box both shifted by
/// `(1e6, -3e5, 2e5)`, read as touching across a gap of at least 1e-7. The
/// review's frames are rounded to five places, which leaves this pair
/// 1.2e-5 apart, so the box is moved back along the line between the
/// oracle's nearest points to gaps of 1.5e-7 (read as 1.3e-10) and 2e-7
/// (read as 0) before the change.
#[test]
fn gap_far_out_is_never_contact() {
    let shift = [1e6, -3e5, 2e5];
    let cone = Body {
        frame: Frame::new(
            [0.0; 3],
            [-0.33776, 0.47557, -0.81225],
            [-0.23064, -0.87847, -0.41844],
        ),
        kind: Kind::Cone(
            0.566_006_987_977_152,
            1.186_302_010_491_005,
            1.573_939_169_915_768,
        ),
    };
    let given = Body {
        frame: Frame::new(
            [-2.21908, 2.57700, 2.76686],
            [0.59009, 0.05609, -0.80538],
            [-0.06394, -0.99120, -0.11588],
        ),
        kind: Kind::Box([1.86486, 2.45392, 0.55361]),
    };
    for target in [1.5e-7, 2e-7, 1.2e-5] {
        let block = moved_to(&cone, &given, target);
        let (pa, pb) = nearest_pair(&cone, &block);
        let upper = norm(sub(pa, pb));
        let lower = separation(&cone, &block, sub(pa, pb));
        println!("gap between {lower:e} and {upper:e}");
        assert!(
            lower >= 1e-7 && upper - lower <= 1e-12,
            "the oracle proves no gap: {lower:e}"
        );
        let mut topo = Topology::new();
        let (a, b) = (
            cone.shifted(shift).build(&mut topo),
            block.shifted(shift).build(&mut topo),
        );
        let (unc, acc) = bands(shift);
        for (x, y) in [(a, b), (b, a)] {
            let r = reading(&topo, x, y);
            println!("material distance {r:?}");
            let verdict = judge(r, lower, unc, acc);
            assert!(
                !matches!(verdict, Verdict::Wrong(_)),
                "{target}: {verdict:?}"
            );
        }
        let r = solid_interference(&topo, a, b);
        println!("interference {r:?}");
        let verdict = match r {
            Ok((0.0, gap)) => judge(Ok(gap), lower, unc, acc),
            Ok(other) => Verdict::Wrong(format!("{other:?}")),
            Err(_) => Verdict::Refused,
        };
        assert!(
            !matches!(verdict, Verdict::Wrong(_)),
            "{target}: {verdict:?}"
        );
    }
}

/// A wedge in x >= 0 and a cone in x <= -gap. The cone tip and
/// the middle of the wedge's vertical edge attain that lower bound.
/// Moving along Z does not change either X coordinate. Beyond the tip,
/// the distance to each extended side plane is only about gap / 10_000.
#[test]
fn a_cone_beyond_an_acute_wedge_is_separate() {
    use remus_math::vec::{Point3, Vec3};
    use remus_operations::extrude::extrude;
    use remus_topology::builder::make_polygon_wire;
    use remus_topology::face::{Face, FaceSurface};

    for z in [0.0, 1e5, 1e6] {
        for gap in [0.0, 3e-8, 2e-7, 1e-6, 1e-5, 1e-4] {
            let mut topo = Topology::new();
            let points = [
                Point3::new(0.0, 0.0, z - 1.0),
                Point3::new(10.0, -0.001, z - 1.0),
                Point3::new(10.0, 0.001, z - 1.0),
            ];
            let wire = make_polygon_wire(&mut topo, &points, 1e-7).unwrap();
            let up = Vec3::new(0.0, 0.0, 1.0);
            let face = topo.add_face(Face::new(
                wire,
                vec![],
                FaceSurface::Plane {
                    normal: up,
                    d: z - 1.0,
                },
            ));
            let wedge = extrude(&mut topo, face, up, 2.0).unwrap();
            let cone = make_cone(&mut topo, 1.0, 0.0, 2.0).unwrap();
            let pose = Mat4([
                [0.0, 0.0, 1.0, -2.0 - gap],
                [1.0, 0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0, z],
                [0.0, 0.0, 0.0, 1.0],
            ]);
            transform_solid(&mut topo, cone, &pose).unwrap();
            for (a, b) in [(cone, wedge), (wedge, cone)] {
                let hit = material_distance(&topo, a, b).unwrap();
                let (tip, edge) = if a == cone {
                    (hit.point_a, hit.point_b)
                } else {
                    (hit.point_b, hit.point_a)
                };
                assert!(
                    (hit.distance - gap).abs() < 1e-12,
                    "z={z} gap={gap} got {}",
                    hit.distance
                );
                assert!((tip.x() + gap).abs() < 1e-12 && edge.x().abs() < 1e-12);
                if gap > 0.0 {
                    let (volume, clearance) = solid_interference(&topo, a, b).unwrap();
                    assert_eq!(volume, 0.0);
                    assert!((clearance - gap).abs() < 1e-12);
                } else {
                    assert_eq!(hit.distance, 0.0);
                }
            }
        }
    }
}
