//! Mesh geometry for the oracle's material probes: point–triangle distance,
//! the generalized winding number, an indexed clearance test and ray-parity
//! classifier, and surface sampling.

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

/// Triangles per chunk of [`Indexed`].
const CHUNK: usize = 16;

/// Ray directions for [`Indexed::inside`]: three fixed unit vectors in no
/// axis plane, so a ray rarely runs along a mesh edge or face.
const RAYS: [[f64; 3]; 3] = [
    [
        0.267_261_241_912_424_4,
        0.534_522_483_824_848_8,
        0.801_783_725_737_273_2,
    ],
    [
        -0.872_871_560_943_969_6,
        0.218_217_890_235_992_4,
        0.436_435_780_471_984_8,
    ],
    [
        0.371_390_676_354_103_7,
        -0.557_086_014_531_155_6,
        -0.742_781_352_708_207_4,
    ],
];

/// A soup cut into runs of consecutive triangles (a tessellator emits them
/// face by face, so runs are compact) under a bounding-volume hierarchy,
/// for queries that skip most of the mesh.
pub struct Indexed<'a> {
    soup: &'a Soup,
    nodes: Vec<Node>,
}

/// A hierarchy node: its box, and either two children or one run's first
/// triangle.
struct Node {
    lo: [f64; 3],
    hi: [f64; 3],
    content: Content,
}

enum Content {
    Children(usize, usize),
    Run(usize),
}

fn box_distance(lo: [f64; 3], hi: [f64; 3], p: [f64; 3]) -> f64 {
    let mut squared = 0.0;
    for axis in 0..3 {
        let gap = (lo[axis] - p[axis]).max(p[axis] - hi[axis]).max(0.0);
        squared += gap * gap;
    }
    squared.sqrt()
}

fn ray_hits_box(lo: [f64; 3], hi: [f64; 3], p: [f64; 3], d: [f64; 3]) -> bool {
    let (mut near, mut far) = (0.0_f64, f64::INFINITY);
    for axis in 0..3 {
        if d[axis].abs() < 1e-300 {
            if p[axis] < lo[axis] || p[axis] > hi[axis] {
                return false;
            }
            continue;
        }
        let a = (lo[axis] - p[axis]) / d[axis];
        let b = (hi[axis] - p[axis]) / d[axis];
        near = near.max(a.min(b));
        far = far.min(a.max(b));
    }
    near <= far
}

impl Soup {
    /// Index the soup for [`Indexed::within`], [`Indexed::distance`] and
    /// [`Indexed::inside`].
    #[must_use]
    pub fn index(&self) -> Indexed<'_> {
        let mut leaves: Vec<Node> = self
            .triangles
            .chunks(CHUNK)
            .enumerate()
            .map(|(i, run)| {
                let mut lo = [f64::INFINITY; 3];
                let mut hi = [f64::NEG_INFINITY; 3];
                for p in run.iter().flatten() {
                    for axis in 0..3 {
                        lo[axis] = lo[axis].min(p[axis]);
                        hi[axis] = hi[axis].max(p[axis]);
                    }
                }
                Node {
                    lo,
                    hi,
                    content: Content::Run(i * CHUNK),
                }
            })
            .collect();
        let mut nodes = Vec::with_capacity(2 * leaves.len());
        if !leaves.is_empty() {
            let count = leaves.len();
            build(&mut nodes, &mut leaves, 0, count);
        }
        Indexed { soup: self, nodes }
    }
}

/// Build the subtree over `leaves[start..end]`, returning its node index.
/// The root is always node 0 (it is pushed first).
fn build(nodes: &mut Vec<Node>, leaves: &mut [Node], start: usize, end: usize) -> usize {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for leaf in &leaves[start..end] {
        for axis in 0..3 {
            lo[axis] = lo[axis].min(leaf.lo[axis]);
            hi[axis] = hi[axis].max(leaf.hi[axis]);
        }
    }
    let index = nodes.len();
    if end - start == 1 {
        let Content::Run(first) = leaves[start].content else {
            unreachable!("leaves hold runs")
        };
        nodes.push(Node {
            lo,
            hi,
            content: Content::Run(first),
        });
        return index;
    }
    nodes.push(Node {
        lo,
        hi,
        content: Content::Children(0, 0),
    });
    let axis = (0..3)
        .max_by(|&a, &b| (hi[a] - lo[a]).total_cmp(&(hi[b] - lo[b])))
        .unwrap_or(0);
    let middle = start + (end - start) / 2;
    leaves[start..end].select_nth_unstable_by(middle - start, |a, b| {
        (a.lo[axis] + a.hi[axis]).total_cmp(&(b.lo[axis] + b.hi[axis]))
    });
    let left = build(nodes, leaves, start, middle);
    let right = build(nodes, leaves, middle, end);
    nodes[index].content = Content::Children(left, right);
    index
}

impl Indexed<'_> {
    fn run(&self, start: usize) -> &[[[f64; 3]; 3]] {
        let end = (start + CHUNK).min(self.soup.triangles.len());
        &self.soup.triangles[start..end]
    }

    /// Distance from `p` to the nearest triangle, giving up at `limit`.
    fn nearest(&self, p: [f64; 3], limit: f64) -> f64 {
        self.nearest_by(p, limit, point_triangle_distance)
    }

    /// Smallest `measure(p, triangle)` below `limit` (else `limit`), for a
    /// measure no smaller than the distance to the triangle's box.
    fn nearest_by(
        &self,
        p: [f64; 3],
        limit: f64,
        measure: impl Fn([f64; 3], &[[f64; 3]; 3]) -> f64,
    ) -> f64 {
        let mut best = limit;
        let mut stack = Vec::new();
        if !self.nodes.is_empty() {
            stack.push(0);
        }
        while let Some(index) = stack.pop() {
            let node = &self.nodes[index];
            if box_distance(node.lo, node.hi, p) >= best {
                continue;
            }
            match node.content {
                Content::Run(start) => {
                    for t in self.run(start) {
                        best = best.min(measure(p, t));
                    }
                }
                Content::Children(left, right) => {
                    let (l, r) = (&self.nodes[left], &self.nodes[right]);
                    // Nearer child on top of the stack.
                    if box_distance(l.lo, l.hi, p) <= box_distance(r.lo, r.hi, p) {
                        stack.extend([right, left]);
                    } else {
                        stack.extend([left, right]);
                    }
                }
            }
        }
        best
    }

    /// Distance from `p` to the nearest triangle.
    #[must_use]
    pub fn distance(&self, p: [f64; 3]) -> f64 {
        self.nearest(p, f64::INFINITY)
    }

    /// Distance from `p` to the nearest mesh vertex, if one lies within
    /// `radius`. Mesh vertices are evaluated surface points, so this bounds
    /// the distance to the surface from above.
    #[must_use]
    pub fn vertex_within(&self, p: [f64; 3], radius: f64) -> Option<f64> {
        let limit = radius.next_up();
        let best = self.nearest_by(p, limit, |p, t| {
            t.iter()
                .map(|v| {
                    let d = [v[0] - p[0], v[1] - p[1], v[2] - p[2]];
                    d[0].hypot(d[1]).hypot(d[2])
                })
                .fold(f64::INFINITY, f64::min)
        });
        (best <= radius).then_some(best)
    }

    /// Whether any triangle lies within `radius` of `p`.
    #[must_use]
    pub fn within(&self, p: [f64; 3], radius: f64) -> bool {
        self.nearest(p, radius.next_up()) <= radius
    }

    /// Whether `p` is inside the closed mesh, by the parity of crossings
    /// along three rays; `None` when a ray grazes an edge or a face's plane
    /// or the rays disagree.
    #[must_use]
    pub fn inside(&self, p: [f64; 3]) -> Option<bool> {
        let mut answer = None;
        for direction in RAYS {
            let crossings = self.crossings(p, direction)?;
            let parity = crossings % 2 == 1;
            match answer {
                None => answer = Some(parity),
                Some(previous) if previous != parity => return None,
                Some(_) => {}
            }
        }
        answer
    }

    fn crossings(&self, p: [f64; 3], d: [f64; 3]) -> Option<usize> {
        let mut count = 0;
        let mut stack = Vec::new();
        if !self.nodes.is_empty() {
            stack.push(0);
        }
        while let Some(index) = stack.pop() {
            let node = &self.nodes[index];
            if !ray_hits_box(node.lo, node.hi, p, d) {
                continue;
            }
            match node.content {
                Content::Run(start) => {
                    for t in self.run(start) {
                        match ray_triangle(p, d, t) {
                            RayHit::Miss => {}
                            RayHit::Hit => count += 1,
                            RayHit::Ambiguous => return None,
                        }
                    }
                }
                Content::Children(left, right) => stack.extend([left, right]),
            }
        }
        Some(count)
    }
}

enum RayHit {
    Miss,
    Hit,
    Ambiguous,
}

/// Möller–Trumbore, calling a hit within 1e-9 (barycentric) of an edge, or
/// a ray nearly in the triangle's plane, ambiguous.
fn ray_triangle(p: [f64; 3], d: [f64; 3], t: &[[f64; 3]; 3]) -> RayHit {
    const EDGE: f64 = 1e-9;
    let e1 = sub(t[1], t[0]);
    let e2 = sub(t[2], t[0]);
    let h = cross(d, e2);
    let det = dot(e1, h);
    let scale = norm(e1) * norm(e2);
    if scale == 0.0 {
        return RayHit::Miss;
    }
    let s = sub(p, t[0]);
    if det.abs() <= 1e-12 * scale {
        // In or parallel to the plane: a miss unless the ray's line lies in it.
        let normal = cross(e1, e2);
        return if dot(s, normal).abs() <= 1e-12 * scale * norm(s).max(1.0) {
            RayHit::Ambiguous
        } else {
            RayHit::Miss
        };
    }
    let inverse = 1.0 / det;
    let u = dot(s, h) * inverse;
    let q = cross(s, e1);
    let v = dot(d, q) * inverse;
    let distance = dot(e2, q) * inverse;
    if distance <= 0.0 || u < -EDGE || v < -EDGE || u + v > 1.0 + EDGE {
        return RayHit::Miss;
    }
    if u <= EDGE || v <= EDGE || u + v >= 1.0 - EDGE {
        return RayHit::Ambiguous;
    }
    RayHit::Hit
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
        let index = cube.index();
        assert_eq!(index.inside([0.5, 0.5, 0.5]), Some(true));
        assert_eq!(index.inside([0.3, 0.7, 0.2]), Some(true));
        assert_eq!(index.inside([1.5, 0.5, 0.5]), Some(false));
        assert_eq!(index.inside([-0.5, 2.0, 0.5]), Some(false));
        assert!(index.within([0.5, 0.5, 0.75], 0.25 + 1e-12));
        assert!(!index.within([0.5, 0.5, 0.75], 0.24));
        assert_eq!(index.vertex_within([1.0, 1.0, 1.0], 1e-9), Some(0.0));
        assert_eq!(index.vertex_within([0.5, 0.5, 1.0], 0.1), None);
        let near = index.vertex_within([1.0, 1.0, 1.1], 0.2).unwrap();
        assert!((near - 0.1).abs() < 1e-12);
        for p in [[0.5, 0.5, 0.75], [2.0, 2.0, 0.5], [-1.0, 0.25, 3.0]] {
            assert!((index.distance(p) - cube.distance(p)).abs() < 1e-15);
        }
        let mut rng = SplitMix64::new(1);
        for (p, n) in cube.sample(&mut rng, 50) {
            assert!(cube.distance(p) < 1e-12);
            assert!((norm(n) - 1.0).abs() < 1e-12);
        }
    }
}
