//! Closed test surfaces, generated.
#![allow(dead_code, missing_docs, clippy::unwrap_used)]

pub mod check;

use std::collections::BTreeMap;
use std::f64::consts::TAU;

use remus_math::vec::Point3;
use remus_tetra::TriangleSurface;

pub type P = [f64; 3];

/// Builds a surface from patches whose shared borders have equal positions.
#[derive(Default)]
pub struct Builder {
    index: BTreeMap<[i64; 3], u32>,
    pub surface: TriangleSurface,
    pub tag: u32,
}

impl Builder {
    pub fn vertex(&mut self, p: P) -> u32 {
        let key = p.map(|x| (x * 1e7).round() as i64);
        *self.index.entry(key).or_insert_with(|| {
            self.surface.positions.push(Point3::new(p[0], p[1], p[2]));
            (self.surface.positions.len() - 1) as u32
        })
    }

    pub fn tri(&mut self, a: P, b: P, c: P) {
        let t = [self.vertex(a), self.vertex(b), self.vertex(c)];
        if t[0] != t[1] && t[1] != t[2] && t[2] != t[0] {
            self.surface.triangles.push(t);
            self.surface.tags.push(self.tag);
        }
    }

    /// Patch `f(u, v)` over `nu x nv` cells, counter-clockwise in `(u, v)`
    /// seen from outside, with diagonals in alternating directions.
    pub fn patch(&mut self, nu: usize, nv: usize, f: impl Fn(f64, f64) -> P) {
        let at = |i: usize, j: usize| f(i as f64 / nu as f64, j as f64 / nv as f64);
        for i in 0..nu {
            for j in 0..nv {
                let (a, b, c, d) = (at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1));
                if (i + j) % 2 == 0 {
                    self.tri(a, b, c);
                    self.tri(a, c, d);
                } else {
                    self.tri(a, b, d);
                    self.tri(b, c, d);
                }
            }
        }
        self.tag += 1;
    }

    pub fn flat(&mut self, o: P, u: P, v: P, nu: usize, nv: usize) {
        self.patch(nu, nv, |s, t| {
            std::array::from_fn(|k| o[k] + s * u[k] + t * v[k])
        });
    }
}

/// Box from `o` with sides `d`, `n` cells per side.
pub fn add_block(b: &mut Builder, o: P, d: P, n: [usize; 3]) {
    let [x, y, z] = [[d[0], 0.0, 0.0], [0.0, d[1], 0.0], [0.0, 0.0, d[2]]];
    let at = |i: f64, j: f64, k: f64| [o[0] + i * d[0], o[1] + j * d[1], o[2] + k * d[2]];
    b.flat(o, y, x, n[1], n[0]);
    b.flat(at(0.0, 0.0, 1.0), x, y, n[0], n[1]);
    b.flat(o, x, z, n[0], n[2]);
    b.flat(at(0.0, 1.0, 0.0), z, x, n[2], n[0]);
    b.flat(o, z, y, n[2], n[1]);
    b.flat(at(1.0, 0.0, 0.0), y, z, n[1], n[2]);
}

pub fn block(d: P, n: [usize; 3]) -> TriangleSurface {
    let mut b = Builder::default();
    add_block(&mut b, [0.0; 3], d, n);
    b.surface
}

/// L-shaped prism: a `2a x 2a` square without one `a x a` quarter, height `h`.
pub fn l_shape(a: f64, h: f64, n: usize, nh: usize) -> TriangleSurface {
    let mut b = Builder::default();
    for (x, y) in [(0.0, 0.0), (a, 0.0), (0.0, a)] {
        b.flat([x, y, 0.0], [0.0, a, 0.0], [a, 0.0, 0.0], n, n);
        b.flat([x, y, h], [a, 0.0, 0.0], [0.0, a, 0.0], n, n);
    }
    let up = [0.0, 0.0, h];
    let round = [
        [0.0, 0.0],
        [a, 0.0],
        [2.0 * a, 0.0],
        [2.0 * a, a],
        [a, a],
        [a, 2.0 * a],
        [0.0, 2.0 * a],
        [0.0, a],
    ];
    for i in 0..8 {
        let (p, q) = (round[i], round[(i + 1) % 8]);
        b.flat(
            [p[0], p[1], 0.0],
            [q[0] - p[0], q[1] - p[1], 0.0],
            up,
            n,
            nh,
        );
    }
    b.surface
}

/// Subdivided icosahedron, projected on a sphere.
pub fn add_sphere(b: &mut Builder, o: P, r: f64, levels: usize, inward: bool) {
    let g = f64::midpoint(1.0, 5.0_f64.sqrt());
    let v: Vec<P> = [
        [-1.0, g, 0.0],
        [1.0, g, 0.0],
        [-1.0, -g, 0.0],
        [1.0, -g, 0.0],
        [0.0, -1.0, g],
        [0.0, 1.0, g],
        [0.0, -1.0, -g],
        [0.0, 1.0, -g],
        [g, 0.0, -1.0],
        [g, 0.0, 1.0],
        [-g, 0.0, -1.0],
        [-g, 0.0, 1.0],
    ]
    .into_iter()
    .map(normal)
    .collect();
    let mut tris: Vec<[P; 3]> = [
        [0, 11, 5],
        [0, 5, 1],
        [0, 1, 7],
        [0, 7, 10],
        [0, 10, 11],
        [1, 5, 9],
        [5, 11, 4],
        [11, 10, 2],
        [10, 7, 6],
        [7, 1, 8],
        [3, 9, 4],
        [3, 4, 2],
        [3, 2, 6],
        [3, 6, 8],
        [3, 8, 9],
        [4, 9, 5],
        [2, 4, 11],
        [6, 2, 10],
        [8, 6, 7],
        [9, 8, 1],
    ]
    .iter()
    .map(|t: &[usize; 3]| t.map(|i| v[i]))
    .collect();
    for _ in 0..levels {
        tris = tris
            .iter()
            .flat_map(|&[a, b, c]| {
                let m = |p: P, q: P| normal(std::array::from_fn(|k| p[k] + q[k]));
                let (ab, bc, ca) = (m(a, b), m(b, c), m(c, a));
                [[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]]
            })
            .collect();
    }
    for [p, q, s] in tris {
        let f = |p: P| std::array::from_fn(|k| o[k] + r * p[k]);
        if inward {
            b.tri(f(p), f(s), f(q));
        } else {
            b.tri(f(p), f(q), f(s));
        }
    }
    b.tag += 1;
}

fn normal(p: P) -> P {
    let l = p.iter().map(|x| x * x).sum::<f64>().sqrt();
    p.map(|x| x / l)
}

pub fn sphere(r: f64, levels: usize) -> TriangleSurface {
    let mut b = Builder::default();
    add_sphere(&mut b, [0.0; 3], r, levels, false);
    b.surface
}

pub fn hollow_sphere(r: f64, inner: f64, levels: usize) -> TriangleSurface {
    let mut b = Builder::default();
    add_sphere(&mut b, [0.0; 3], r, levels, false);
    add_sphere(&mut b, [0.0; 3], inner, levels, true);
    b.surface
}

fn disc_point(r: f64, i: usize, n: usize, z: f64) -> P {
    let a = TAU * (i % n) as f64 / n as f64;
    [r * a.cos(), r * a.sin(), z]
}

/// Cylinder with `n` segments; `rings` radial rows on the caps, `nz` along.
pub fn cylinder(r: f64, h: f64, n: usize, rings: usize, nz: usize) -> TriangleSurface {
    let mut b = Builder::default();
    b.patch(n, nz, |u, v| {
        disc_point(r, (u * n as f64).round() as usize, n, v * h)
    });
    for (z, up) in [(0.0, false), (h, true)] {
        // Ring k has about k * n / rings points: triangulate between rings.
        let count = |k: usize| if k == 0 { 1 } else { (n * k / rings).max(3) };
        let at = |k: usize, i: usize| {
            if k == 0 {
                [0.0, 0.0, z]
            } else {
                disc_point(r * k as f64 / rings as f64, i, count(k), z)
            }
        };
        for k in 1..=rings {
            stitch(
                &mut b,
                (count(k - 1), &|i| at(k - 1, i)),
                (count(k), &|i| at(k, i)),
                up,
            );
        }
        b.tag += 1;
    }
    b.surface
}

/// Triangles between two closed rings of points at matching angles.
fn stitch(
    b: &mut Builder,
    (n, inner): (usize, &dyn Fn(usize) -> P),
    (m, outer): (usize, &dyn Fn(usize) -> P),
    up: bool,
) {
    let mut put = |x: P, y: P, z: P| {
        if up {
            b.tri(x, y, z);
        } else {
            b.tri(x, z, y);
        }
    };
    let (mut i, mut j) = (0, 0);
    while i < n || j < m {
        let step_outer =
            i >= n || (j < m && (j + 1) as f64 / m as f64 <= (i + 1) as f64 / n as f64) || n == 1;
        if step_outer && j < m {
            put(inner(i % n), outer(j), outer((j + 1) % m));
            j += 1;
        } else {
            put(inner(i % n), outer(j % m), inner((i + 1) % n));
            i += 1;
        }
        if n == 1 && j == m {
            break;
        }
    }
}

/// Block `d` with a round bore of radius `r` through it along z.
/// `n` cells per quarter side; `rings` between bore and outline.
pub fn bored_block(d: P, r: f64, n: usize, rings: usize, nz: usize) -> TriangleSurface {
    let mut b = Builder::default();
    let m = 8 * n;
    let outline = |i: usize| -> [f64; 2] {
        // Start at the middle of the +x side, counter-clockwise.
        let s = ((i + n) % m) as f64 / (2 * n) as f64;
        let (side, t) = (s as usize, s.fract() * 2.0 - 1.0);
        let q = match side {
            0 => [1.0, t],
            1 => [-t, 1.0],
            2 => [-1.0, -t],
            _ => [t, -1.0],
        };
        [q[0] * d[0] / 2.0, q[1] * d[1] / 2.0]
    };
    let at = |k: usize, i: usize, z: f64| -> P {
        let c = disc_point(r, i, m, z);
        let o = outline(i % m);
        // Rings grow with the cell size away from the bore.
        let w = k as f64 / rings as f64;
        [c[0] + w * (o[0] - c[0]), c[1] + w * (o[1] - c[1]), z]
    };
    let ix = |u: f64, n: usize| (u * n as f64).round() as usize;
    b.patch(rings, m, |u, v| at(ix(u, rings), ix(v, m), d[2]));
    b.patch(m, rings, |v, u| at(ix(u, rings), ix(v, m), 0.0));
    b.patch(m, nz, |v, w| at(rings, ix(v, m), w * d[2]));
    b.patch(nz, m, |w, v| at(0, ix(v, m), w * d[2]));
    b.surface
}

pub fn torus(big: f64, small: f64, n: usize, m: usize) -> TriangleSurface {
    let mut b = Builder::default();
    b.patch(n, m, |u, v| {
        let i = (u * n as f64).round() as usize % n;
        let j = (v * m as f64).round() as usize % m;
        let (a, c) = (TAU * i as f64 / n as f64, TAU * j as f64 / m as f64);
        let r = big + small * c.cos();
        [r * a.cos(), r * a.sin(), small * c.sin()]
    });
    b.surface
}

/// Triangular prism whose top is turned by `angle` with side diagonals that
/// bend inwards (E. Schoenhardt, 1928). Untetrahedralizable without inside
/// points for small angles.
pub fn twisted_prism(sides: usize, angle: f64, h: f64) -> TriangleSurface {
    let mut b = Builder::default();
    let at = |i: usize, top: bool| {
        let a = TAU * (i % sides) as f64 / sides as f64 + if top { angle } else { 0.0 };
        [a.cos(), a.sin(), if top { h } else { 0.0 }]
    };
    for i in 0..sides {
        let (p, q, s, t) = (at(i, false), at(i + 1, false), at(i + 1, true), at(i, true));
        // A positive turn makes the diagonal from p to s the reflex one.
        b.tri(p, q, s);
        b.tri(p, s, t);
        if i > 0 && i + 1 < sides {
            b.tri(at(0, false), at(i + 1, false), at(i, false));
            b.tri(at(0, true), at(i, true), at(i + 1, true));
        }
    }
    b.surface
}

/// Wedge of opening angle `degrees`, sharp edge along y.
pub fn wedge(length: f64, width: f64, degrees: f64, n: usize, ny: usize) -> TriangleSurface {
    let mut b = Builder::default();
    let t = (degrees.to_radians() / 2.0).tan();
    let nz = 1.max((n as f64 * 2.0 * t).round() as usize);
    let at = |x: f64, y: f64, s: f64| [x * length, y * width, s * t * x * length];
    b.patch(n, ny, |u, v| at(u, v, 1.0));
    b.patch(ny, n, |v, u| at(u, v, -1.0));
    b.patch(ny, nz, |v, w| at(1.0, v, 2.0 * w - 1.0));
    for i in 0..n {
        let (x0, x1) = (i as f64 / n as f64, (i + 1) as f64 / n as f64);
        for (y, up) in [(0.0, true), (1.0, false)] {
            let mut put = |p: P, q: P, r: P| {
                if up { b.tri(p, q, r) } else { b.tri(p, r, q) }
            };
            if i + 1 == n && nz > 1 {
                for k in 0..nz {
                    let s = |k: usize| 2.0 * k as f64 / nz as f64 - 1.0;
                    put(at(x0, y, -1.0), at(1.0, y, s(k)), at(1.0, y, s(k + 1)));
                }
                put(at(x0, y, -1.0), at(1.0, y, 1.0), at(x0, y, 1.0));
            } else {
                put(at(x0, y, -1.0), at(x1, y, -1.0), at(x1, y, 1.0));
                put(at(x0, y, -1.0), at(x1, y, 1.0), at(x0, y, 1.0));
            }
        }
    }
    b.surface
}

/// Deterministic pseudo-random value in `-1..1`.
pub fn noise(seed: u64) -> f64 {
    let mut z = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ 0xD1B5_4A32_D192_ED03;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 52) as f64 - 1.0
}

/// Move every vertex by up to `size` per axis.
pub fn shaken(mut s: TriangleSurface, size: f64, seed: u64) -> TriangleSurface {
    for (i, p) in s.positions.iter_mut().enumerate() {
        let n = |k: u64| size * noise(seed.wrapping_mul(1_000_003) + 3 * i as u64 + k);
        *p = Point3::new(p.x() + n(0), p.y() + n(1), p.z() + n(2));
    }
    s
}

/// Turn a surface so that nothing is axis-aligned any more.
pub fn turned(mut s: TriangleSurface) -> TriangleSurface {
    let (c, d) = (0.8, 0.6);
    let (e, f) = (12.0 / 13.0, 5.0 / 13.0);
    for p in &mut s.positions {
        let (x, y, z) = (c * p.x() - d * p.y(), d * p.x() + c * p.y(), p.z());
        *p = Point3::new(x, e * y - f * z, f * y + e * z);
    }
    s
}

/// Every named shape with a sensible target size.
pub fn shapes() -> Vec<(&'static str, TriangleSurface, f64)> {
    let mut two = Builder::default();
    add_block(&mut two, [0.0; 3], [1.0; 3], [4; 3]);
    add_block(&mut two, [1.5, 0.0, 0.0], [1.0; 3], [4; 3]);
    let mut cavity = Builder::default();
    add_block(&mut cavity, [-1.0; 3], [2.0; 3], [8; 3]);
    add_sphere(&mut cavity, [0.1, 0.0, 0.0], 0.5, 2, true);
    vec![
        ("tetra", block_corner(), 1.0),
        ("box-12", block([1.0; 3], [1; 3]), 0.3),
        ("box-6", block([1.0; 3], [6; 3]), 1.0 / 6.0),
        ("box-12-turned", turned(block([1.0, 1.3, 0.7], [1; 3])), 0.3),
        ("bar-coarse", block([20.0, 1.0, 1.0], [1; 3]), 0.5),
        ("bar", block([10.0, 1.0, 1.0], [40, 4, 4]), 0.25),
        ("l-shape", l_shape(1.0, 1.0, 5, 5), 0.2),
        ("plate", block([10.0, 10.0, 0.2], [20, 20, 1]), 0.5),
        (
            "plate-turned",
            turned(block([10.0, 10.0, 0.05], [20, 20, 1])),
            0.5,
        ),
        ("sphere", sphere(1.0, 3), 0.15),
        ("sphere-coarse-in", sphere(1.0, 4), 0.3),
        ("hollow-sphere", hollow_sphere(1.0, 0.6, 3), 0.15),
        ("cylinder", cylinder(1.0, 3.0, 32, 5, 15), 0.2),
        ("cylinder-long-facets", cylinder(1.0, 10.0, 64, 1, 1), 0.3),
        (
            "bored-block",
            bored_block([4.0, 4.0, 2.0], 1.0, 4, 4, 6),
            0.35,
        ),
        ("torus", torus(2.0, 0.6, 48, 16), 0.25),
        (
            "schoenhardt",
            twisted_prism(3, 30_f64.to_radians(), 1.0),
            1.0,
        ),
        (
            "schoenhardt-45",
            twisted_prism(3, 45_f64.to_radians(), 1.0),
            1.0,
        ),
        ("twisted-6", twisted_prism(6, 20_f64.to_radians(), 0.5), 0.5),
        ("wedge-5", wedge(10.0, 3.0, 5.0, 20, 6), 0.5),
        ("two-boxes", two.surface, 0.25),
        ("cavity", cavity.surface, 0.25),
        (
            "box-shaken",
            shaken(block([1.0; 3], [6; 3]), 0.03, 5),
            1.0 / 6.0,
        ),
        (
            "torus-shaken",
            shaken(torus(2.0, 0.6, 40, 14), 0.05, 6),
            0.25,
        ),
        ("box-20", block([1.0; 3], [20; 3]), 0.05),
    ]
}

fn block_corner() -> TriangleSurface {
    let mut b = Builder::default();
    let v = [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for [i, j, k] in [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]] {
        b.tri(v[i], v[j], v[k]);
    }
    b.surface
}

/// A star-shaped body with random radii between `low` and 1 over an
/// icosphere: valid whatever the radii, with spikes and narrow valleys.
pub fn spiky(levels: usize, low: f64, seed: u64) -> TriangleSurface {
    let mut s = sphere(1.0, levels);
    for (i, p) in s.positions.iter_mut().enumerate() {
        let u = 0.5 + 0.5 * noise(seed.wrapping_mul(7_919) + i as u64);
        let r = low + (1.0 - low) * u * u;
        *p = Point3::new(r * p.x(), r * p.y(), r * p.z());
    }
    s
}

/// Scale the axes separately and move the result.
pub fn stretched(mut s: TriangleSurface, by: P, to: P) -> TriangleSurface {
    for p in &mut s.positions {
        *p = Point3::new(
            by[0] * p.x() + to[0],
            by[1] * p.y() + to[1],
            by[2] * p.z() + to[2],
        );
    }
    s
}

/// Prism over a random star-shaped polygon with `n` corners. Caps are fans
/// about corner chains found by ear clipping, so their triangles are long and
/// thin; `layers` cuts the sides.
pub fn star_prism(n: usize, low: f64, h: f64, layers: usize, seed: u64) -> TriangleSurface {
    let ring: Vec<[f64; 2]> = (0..n)
        .map(|i| {
            let a = TAU * i as f64 / n as f64;
            let u = 0.5 + 0.5 * noise(seed.wrapping_mul(104_729) + i as u64);
            let r = low + (1.0 - low) * u;
            [r * a.cos(), r * a.sin()]
        })
        .collect();
    let mut b = Builder::default();
    let at = |i: usize, k: usize| [ring[i % n][0], ring[i % n][1], h * k as f64 / layers as f64];
    for i in 0..n {
        for k in 0..layers {
            b.tri(at(i, k), at(i + 1, k), at(i + 1, k + 1));
            b.tri(at(i, k), at(i + 1, k + 1), at(i, k + 1));
        }
    }
    for [i, j, k] in ears(&ring) {
        b.tri(at(i, 0), at(k, 0), at(j, 0));
        b.tri(at(i, layers), at(j, layers), at(k, layers));
    }
    b.surface
}

/// Ear clipping of a counter-clockwise polygon.
fn ears(p: &[[f64; 2]]) -> Vec<[usize; 3]> {
    let turn = |a: [f64; 2], b: [f64; 2], c: [f64; 2]| {
        (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    };
    let mut left: Vec<usize> = (0..p.len()).collect();
    let mut out = Vec::new();
    while left.len() > 3 {
        let n = left.len();
        let ear = (0..n)
            .find(|&i| {
                let [a, b, c] = [left[(i + n - 1) % n], left[i], left[(i + 1) % n]];
                turn(p[a], p[b], p[c]) > 0.0
                    && left.iter().all(|&v| {
                        v == a
                            || v == b
                            || v == c
                            || turn(p[a], p[b], p[v]) < 0.0
                            || turn(p[b], p[c], p[v]) < 0.0
                            || turn(p[c], p[a], p[v]) < 0.0
                    })
            })
            .unwrap();
        out.push([left[(ear + n - 1) % n], left[ear], left[(ear + 1) % n]]);
        left.remove(ear);
    }
    out.push([left[0], left[1], left[2]]);
    out
}

/// Random hard surfaces, all of them valid. Cycles through families.
pub fn hard(seed: u64) -> (String, TriangleSurface) {
    let u = |k: u64| 0.5 + 0.5 * noise(seed.wrapping_mul(31) + k);
    let name = |f: &str| format!("{f}-{seed}");
    match seed % 8 {
        0 => (name("spiky-1"), spiky(1, 0.15, seed)),
        1 => (name("spiky-2"), spiky(2, 0.3, seed)),
        2 => (name("spiky-3"), spiky(3, 0.6, seed)),
        3 => {
            let n = 5 + (u(0) * 30.0) as usize;
            let layers = 1 + (u(2) * 4.0) as usize;
            (
                name("star-prism"),
                star_prism(n, 0.2, 0.05 + u(1), layers, seed),
            )
        }
        4 => {
            let s = spiky(2, 0.5, seed);
            let by = [1.0, 10_f64.powf(-2.0 * u(0)), 10_f64.powf(-2.0 * u(1))];
            (name("squashed"), stretched(s, by, [0.0; 3]))
        }
        5 => {
            let by = [1.0, 0.03 + u(0), 0.03 + u(1)];
            let s = stretched(torus(2.0, 0.6, 24, 9), by, [0.0; 3]);
            (name("flat-torus"), shaken(turned(s), 0.004, seed))
        }
        6 => {
            let n = 3 + (u(0) * 6.0) as usize;
            let angle = u(1) * 0.8 * std::f64::consts::PI / n as f64;
            let s = twisted_prism(n, angle, 0.05 + 2.0 * u(2));
            (name("twisted"), turned(s))
        }
        _ => {
            let s = star_prism(24, 0.4, 0.5, 2, seed);
            let k = 10_f64.powf(6.0 * noise(seed));
            let far = 1e4 * k * noise(seed + 5);
            (
                name("scaled"),
                stretched(turned(s), [k; 3], [far, -far, 0.5 * far]),
            )
        }
    }
}
