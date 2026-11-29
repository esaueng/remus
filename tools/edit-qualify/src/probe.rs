//! Mesh geometry for the oracle's material probes: point–triangle distance,
//! the generalized winding number, and surface sampling.

use crate::rng::SplitMix64;

/// A triangle soup in model coordinates.
#[derive(Debug, Clone, Default)]
pub struct Soup {
    /// Triangles as vertex triples.
    pub triangles: Vec<[[f64; 3]; 3]>,
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn add_scaled(a: [f64; 3], b: [f64; 3], s: f64) -> [f64; 3] {
    [
        b[0].mul_add(s, a[0]),
        b[1].mul_add(s, a[1]),
        b[2].mul_add(s, a[2]),
    ]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0].mul_add(b[0], a[1].mul_add(b[1], a[2] * b[2]))
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1].mul_add(b[2], -a[2] * b[1]),
        a[2].mul_add(b[0], -a[0] * b[2]),
        a[0].mul_add(b[1], -a[1] * b[0]),
    ]
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

impl Soup {
    /// Build from the kernel's indexed mesh.
    #[must_use]
    pub fn from_mesh(mesh: &remus_operations::tessellate::TriangleMesh) -> Self {
        let triangles = mesh
            .indices
            .chunks_exact(3)
            .filter_map(|tri| {
                let at = |i: u32| mesh.positions.get(i as usize).map(|p| p.0);
                Some([at(tri[0])?, at(tri[1])?, at(tri[2])?])
            })
            .collect();
        Self { triangles }
    }

    /// Axis-aligned bounds `(min, max)`; `None` for an empty soup.
    #[must_use]
    pub fn bounds(&self) -> Option<([f64; 3], [f64; 3])> {
        let mut iter = self.triangles.iter().flatten();
        let first = *iter.next()?;
        let (mut lo, mut hi) = (first, first);
        for p in iter {
            for axis in 0..3 {
                lo[axis] = lo[axis].min(p[axis]);
                hi[axis] = hi[axis].max(p[axis]);
            }
        }
        Some((lo, hi))
    }

    /// Total triangle area.
    #[must_use]
    pub fn area(&self) -> f64 {
        self.triangles
            .iter()
            .map(|t| 0.5 * norm(cross(sub(t[1], t[0]), sub(t[2], t[0]))))
            .sum()
    }

    /// Distance from `p` to the nearest triangle.
    #[must_use]
    pub fn distance(&self, p: [f64; 3]) -> f64 {
        self.triangles
            .iter()
            .map(|t| point_triangle_distance(p, t))
            .fold(f64::INFINITY, f64::min)
    }

    /// Generalized winding number of `p` (Van Oosterom–Strackee solid
    /// angles); 1 inside and 0 outside a closed, outward-wound mesh.
    #[must_use]
    pub fn winding(&self, p: [f64; 3]) -> f64 {
        let mut total = 0.0;
        for t in &self.triangles {
            let a = sub(t[0], p);
            let b = sub(t[1], p);
            let c = sub(t[2], p);
            let (la, lb, lc) = (norm(a), norm(b), norm(c));
            let numerator = dot(a, cross(b, c));
            let denominator = la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb;
            total += 2.0 * numerator.atan2(denominator);
        }
        total / (4.0 * std::f64::consts::PI)
    }

    /// Draw `count` surface points with unit normals: half by area, half
    /// uniformly by triangle (which concentrates on finely meshed curved
    /// faces such as blends).
    #[must_use]
    pub fn sample(&self, rng: &mut SplitMix64, count: usize) -> Vec<([f64; 3], [f64; 3])> {
        if self.triangles.is_empty() {
            return Vec::new();
        }
        let mut cumulative = Vec::with_capacity(self.triangles.len());
        let mut sum = 0.0;
        for t in &self.triangles {
            sum += 0.5 * norm(cross(sub(t[1], t[0]), sub(t[2], t[0])));
            cumulative.push(sum);
        }
        let mut samples = Vec::with_capacity(count);
        for k in 0..count {
            let index = if k % 2 == 0 && sum > 0.0 {
                let target = rng.next_f64() * sum;
                cumulative
                    .partition_point(|&c| c < target)
                    .min(self.triangles.len() - 1)
            } else {
                rng.index(self.triangles.len())
            };
            let t = &self.triangles[index];
            let normal = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            let length = norm(normal);
            if length <= 0.0 {
                continue;
            }
            let (mut u, mut v) = (rng.next_f64(), rng.next_f64());
            if u + v > 1.0 {
                (u, v) = (1.0 - u, 1.0 - v);
            }
            let p = add_scaled(add_scaled(t[0], sub(t[1], t[0]), u), sub(t[2], t[0]), v);
            samples.push((p, normal.map(|x| x / length)));
        }
        samples
    }
}

/// Offset a point along a direction.
#[must_use]
pub fn offset(p: [f64; 3], direction: [f64; 3], distance: f64) -> [f64; 3] {
    add_scaled(p, direction, distance)
}

/// Euclidean distance from `p` to triangle `t` (Ericson, *Real-Time
/// Collision Detection*, §5.1.5).
#[must_use]
pub fn point_triangle_distance(p: [f64; 3], t: &[[f64; 3]; 3]) -> f64 {
    let [a, b, c] = *t;
    let ab = sub(b, a);
    let ac = sub(c, a);
    let ap = sub(p, a);
    let d1 = dot(ab, ap);
    let d2 = dot(ac, ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return norm(ap);
    }
    let bp = sub(p, b);
    let d3 = dot(ab, bp);
    let d4 = dot(ac, bp);
    if d3 >= 0.0 && d4 <= d3 {
        return norm(bp);
    }
    let vc = d1.mul_add(d4, -d3 * d2);
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        return norm(sub(p, add_scaled(a, ab, v)));
    }
    let cp = sub(p, c);
    let d5 = dot(ab, cp);
    let d6 = dot(ac, cp);
    if d6 >= 0.0 && d5 <= d6 {
        return norm(cp);
    }
    let vb = d5.mul_add(d2, -d1 * d6);
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        return norm(sub(p, add_scaled(a, ac, w)));
    }
    let va = d3.mul_add(d6, -d5 * d4);
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return norm(sub(p, add_scaled(b, sub(c, b), w)));
    }
    let denominator = 1.0 / (va + vb + vc);
    let v = vb * denominator;
    let w = vc * denominator;
    norm(sub(p, add_scaled(add_scaled(a, ab, v), ac, w)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
    use super::*;

    fn unit_cube() -> Soup {
        let v = |x: f64, y: f64, z: f64| [x, y, z];
        let quads = [
            [v(0., 0., 0.), v(0., 1., 0.), v(1., 1., 0.), v(1., 0., 0.)],
            [v(0., 0., 1.), v(1., 0., 1.), v(1., 1., 1.), v(0., 1., 1.)],
            [v(0., 0., 0.), v(1., 0., 0.), v(1., 0., 1.), v(0., 0., 1.)],
            [v(0., 1., 0.), v(0., 1., 1.), v(1., 1., 1.), v(1., 1., 0.)],
            [v(0., 0., 0.), v(0., 0., 1.), v(0., 1., 1.), v(0., 1., 0.)],
            [v(1., 0., 0.), v(1., 1., 0.), v(1., 1., 1.), v(1., 0., 1.)],
        ];
        let mut triangles = Vec::new();
        for q in quads {
            triangles.push([q[0], q[1], q[2]]);
            triangles.push([q[0], q[2], q[3]]);
        }
        Soup { triangles }
    }

    #[test]
    fn winding_and_distance_on_a_cube() {
        let cube = unit_cube();
        assert!((cube.winding([0.5, 0.5, 0.5]) - 1.0).abs() < 1e-9);
        assert!(cube.winding([1.5, 0.5, 0.5]).abs() < 1e-9);
        assert!((cube.distance([0.5, 0.5, 0.75]) - 0.25).abs() < 1e-12);
        assert!((cube.distance([2.0, 0.5, 0.5]) - 1.0).abs() < 1e-12);
        assert!((cube.distance([2.0, 2.0, 0.5]) - 2.0_f64.sqrt()).abs() < 1e-12);
        assert!((cube.area() - 6.0).abs() < 1e-12);
        let mut rng = SplitMix64::new(1);
        for (p, n) in cube.sample(&mut rng, 50) {
            assert!(cube.distance(p) < 1e-12);
            assert!((norm(n) - 1.0).abs() < 1e-12);
        }
    }
}
