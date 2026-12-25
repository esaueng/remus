//! Point location and point insertion by re-meshing a cavity.
//!
//! The kernel is incremental Delaunay insertion: the tets whose circumsphere
//! holds the new point are removed and the hole is filled with tets to the
//! point (A. Bowyer, "Computing Dirichlet tessellations", and D. F. Watson,
//! "Computing the n-dimensional Delaunay tessellation", both The Computer
//! Journal 24(2), 1981). With exact predicates the hole of a Delaunay mesh is
//! always star-shaped. Once faces are fixed or the mesh is no longer
//! Delaunay it need not be, so the cavity is then shrunk until every outer
//! face sees the point (P. L. George, F. Hecht and E. Saltel, "Automatic mesh
//! generator with specified boundary", Computer Methods in Applied Mechanics
//! and Engineering 92, 1991).

use remus_math::compact_sort::CompactSort;
use remus_math::vec::Point3;

use crate::geom::{Rng, V3, in_sphere, orient, xyz};
use crate::mesh::{EDGE, Mesh, NONE, code_tet};

/// Why a point was not inserted. The mesh is unchanged.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Reject {
    /// The point has the position of an existing vertex.
    Duplicate,
    /// The point lies on a fixed face or the hull.
    OnBoundary,
    /// The walk left the mesh or did not end.
    Outside,
    /// No valid cavity, or it breaks a limit set by the caller.
    Cavity,
}

/// Working storage for insertion, reused between points.
#[derive(Default)]
pub struct Cavity {
    /// Tets to remove.
    pub tets: Vec<u32>,
    /// Outer faces, each with the new point on its positive side.
    pub faces: Vec<[u32; 3]>,
    /// The leading tets that contain the point.
    core: usize,
    queue: Vec<u32>,
    new: Vec<[u32; 4]>,
    verts: Vec<u32>,
}

/// Walk from tet `from` to a tet containing `p`.
///
/// A visibility walk that starts each step at a random face, so it also ends
/// in meshes that are not Delaunay (O. Devillers, S. Pion and M. Teillaud,
/// "Walking in a triangulation", IJFCS 13(2), 2002).
pub fn locate(mesh: &Mesh, p: Point3, from: u32, rng: &mut Rng) -> Result<u32, Reject> {
    let mut t = from;
    let mut came = NONE;
    let limit = 1000 + 8 * (mesh.len() as f64).sqrt() as usize;
    for _ in 0..limit {
        let start = rng.below(4);
        let mut next = NONE;
        for k in 0..4 {
            let f = (start + k) & 3;
            let c = mesh.adj(t, f);
            if c != NONE && code_tet(c) == came {
                continue;
            }
            let [a, b, d] = mesh.face(t, f);
            if orient(mesh.p(a), mesh.p(b), mesh.p(d), p) < 0.0 {
                if c == NONE {
                    return Err(Reject::Outside);
                }
                next = code_tet(c);
                break;
            }
        }
        if next == NONE {
            return Ok(t);
        }
        came = t;
        t = next;
    }
    Err(Reject::Outside)
}

impl Cavity {
    /// Collect the tets that contain `p`, starting from one of them. More
    /// than one when `p` lies on a face or an edge.
    fn collect_core(&mut self, mesh: &mut Mesh, p: Point3, seed: u32) -> Result<u32, Reject> {
        let set = mesh.new_set();
        self.tets.clear();
        self.tets.push(seed);
        mesh.put(seed, set);
        let mut i = 0;
        while i < self.tets.len() {
            let t = self.tets[i];
            i += 1;
            let mut zero = 0;
            for f in 0..4 {
                let [a, b, c] = mesh.face(t, f);
                let o = orient(mesh.p(a), mesh.p(b), mesh.p(c), p);
                if o < 0.0 {
                    return Err(Reject::Outside);
                }
                if o > 0.0 {
                    continue;
                }
                zero += 1;
                let n = mesh.adj(t, f);
                if n == NONE || mesh.mark(t, f) != NONE {
                    return Err(Reject::OnBoundary);
                }
                let n = code_tet(n);
                if !mesh.in_set(n, set) {
                    mesh.put(n, set);
                    self.tets.push(n);
                }
            }
            if zero >= 3 {
                return Err(Reject::Duplicate);
            }
        }
        self.core = self.tets.len();
        Ok(set)
    }

    /// Find the cavity of `p`, which lies in tet `seed`: tets whose
    /// circumsphere holds `p`, reached without crossing a marked face, shrunk
    /// until it is star-shaped from `p` and loses no vertex. `fixed` names
    /// edges that must survive.
    pub fn grow(
        &mut self,
        mesh: &mut Mesh,
        p: Point3,
        seed: u32,
        fixed: &dyn Fn(u32, u32) -> bool,
    ) -> Result<(), Reject> {
        let set = self.collect_core(mesh, p, seed)?;
        self.spread(mesh, p, set, fixed)
    }

    /// Grow the cavity from its core.
    fn spread(
        &mut self,
        mesh: &mut Mesh,
        p: Point3,
        set: u32,
        fixed: &dyn Fn(u32, u32) -> bool,
    ) -> Result<(), Reject> {
        let mut i = 0;
        while i < self.tets.len() {
            let t = self.tets[i];
            i += 1;
            for f in 0..4 {
                let c = mesh.adj(t, f);
                if c == NONE || mesh.mark(t, f) != NONE {
                    continue;
                }
                let n = code_tet(c);
                if !mesh.in_set(n, set) && in_sphere(mesh.corners(n), p) > 0.0 {
                    mesh.put(n, set);
                    self.tets.push(n);
                }
            }
        }
        self.settle(mesh, p, set)?;
        if self.keeps_everything(mesh, fixed) {
            return Ok(());
        }
        // Fall back to splitting just the tets that contain the point.
        for &t in &self.tets[self.core..] {
            mesh.take(t);
        }
        self.tets.truncate(self.core);
        self.settle(mesh, p, set)?;
        if self.keeps_everything(mesh, fixed) {
            return Ok(());
        }
        Err(Reject::Cavity)
    }

    /// Drop tets until every outer face sees `p` strictly, then list the
    /// outer faces.
    fn settle(&mut self, mesh: &mut Mesh, p: Point3, set: u32) -> Result<(), Reject> {
        loop {
            let mut dropped = false;
            let mut i = 0;
            while i < self.tets.len() {
                let t = self.tets[i];
                let bad = (0..4).any(|f| {
                    let c = mesh.adj(t, f);
                    if c != NONE && mesh.mark(t, f) == NONE && mesh.in_set(code_tet(c), set) {
                        return false;
                    }
                    let [a, b, c] = mesh.face(t, f);
                    orient(mesh.p(a), mesh.p(b), mesh.p(c), p) <= 0.0
                });
                if bad {
                    if i < self.core {
                        return Err(Reject::Cavity);
                    }
                    mesh.take(t);
                    self.tets.remove(i);
                    dropped = true;
                } else {
                    i += 1;
                }
            }
            if !dropped {
                break;
            }
            self.connected(mesh, set);
        }
        self.faces.clear();
        for &t in &self.tets {
            for f in 0..4 {
                let c = mesh.adj(t, f);
                if c == NONE || mesh.mark(t, f) != NONE || !mesh.in_set(code_tet(c), set) {
                    self.faces.push(mesh.face(t, f));
                }
            }
        }
        Ok(())
    }

    /// Restrict the cavity to the part face-connected to its core.
    fn connected(&mut self, mesh: &mut Mesh, set: u32) {
        self.queue.clear();
        self.queue.extend_from_slice(&self.tets[..self.core]);
        for &t in &self.queue {
            mesh.take(t);
        }
        let mut i = 0;
        while i < self.queue.len() {
            let t = self.queue[i];
            i += 1;
            for f in 0..4 {
                let c = mesh.adj(t, f);
                if c == NONE || mesh.mark(t, f) != NONE {
                    continue;
                }
                let n = code_tet(c);
                if mesh.in_set(n, set) {
                    mesh.take(n);
                    self.queue.push(n);
                }
            }
        }
        for &t in &self.tets {
            mesh.take(t);
        }
        for &t in &self.queue {
            mesh.put(t, set);
        }
        std::mem::swap(&mut self.tets, &mut self.queue);
    }

    /// No vertex and no fixed edge lies wholly inside the cavity.
    fn keeps_everything(&mut self, mesh: &Mesh, fixed: &dyn Fn(u32, u32) -> bool) -> bool {
        self.verts.clear();
        for f in &self.faces {
            self.verts.extend_from_slice(f);
        }
        self.verts.compact_sort_unstable();
        self.verts.dedup();
        for &t in &self.tets {
            let v = mesh.tet(t);
            if v.iter().any(|x| self.verts.binary_search(x).is_err()) {
                return false;
            }
            for [i, j] in EDGE {
                if fixed(v[i], v[j])
                    && !self
                        .faces
                        .iter()
                        .any(|f| f.contains(&v[i]) && f.contains(&v[j]))
                {
                    return false;
                }
            }
        }
        true
    }

    /// Fill the cavity with tets to vertex `v`.
    pub fn fill(&mut self, mesh: &mut Mesh, v: u32) -> bool {
        self.new.clear();
        self.new
            .extend(self.faces.iter().map(|&[a, b, c]| [a, b, c, v]));
        let (tets, new) = (
            std::mem::take(&mut self.tets),
            std::mem::take(&mut self.new),
        );
        let ok = mesh.replace(&tets, &new);
        self.tets = tets;
        self.new = new;
        ok
    }
}

/// No edge is fixed.
pub const fn free_edges(_: u32, _: u32) -> bool {
    false
}

/// Add `p` to the mesh, starting the search at tet `hint`.
pub fn insert_point(
    mesh: &mut Mesh,
    cavity: &mut Cavity,
    p: Point3,
    hint: u32,
    rng: &mut Rng,
    fixed: &dyn Fn(u32, u32) -> bool,
) -> Result<u32, Reject> {
    let seed = locate(mesh, p, hint, rng)?;
    cavity.grow(mesh, p, seed, fixed)?;
    let v = mesh.add_vertex(p);
    if cavity.fill(mesh, v) {
        Ok(v)
    } else {
        mesh.pop_vertex();
        Err(Reject::Cavity)
    }
}

/// Add `p`, which lies on what the tets of `core` share up to rounding, and
/// replace at least these tets, so that what they share is gone.
pub fn insert_into(
    mesh: &mut Mesh,
    cavity: &mut Cavity,
    p: Point3,
    core: &[u32],
    fixed: &dyn Fn(u32, u32) -> bool,
) -> Result<u32, Reject> {
    let set = mesh.new_set();
    for &t in core {
        mesh.put(t, set);
    }
    cavity.tets.clear();
    cavity.tets.extend_from_slice(core);
    cavity.core = core.len();
    cavity.spread(mesh, p, set, fixed)?;
    let v = mesh.add_vertex(p);
    if cavity.fill(mesh, v) {
        Ok(v)
    } else {
        mesh.pop_vertex();
        Err(Reject::Cavity)
    }
}

/// Position along a Morton curve, for insertion in a spatially coherent order.
fn morton(p: V3, low: V3, inv: f64) -> u64 {
    let spread = |x: f64| {
        let mut v = ((x * inv * 2_097_151.0).clamp(0.0, 2_097_151.0)) as u64;
        v = (v | (v << 32)) & 0x001F_0000_0000_FFFF;
        v = (v | (v << 16)) & 0x001F_0000_FF00_00FF;
        v = (v | (v << 8)) & 0x100F_00F0_0F00_F00F;
        v = (v | (v << 4)) & 0x10C3_0C30_C30C_30C3;
        (v | (v << 2)) & 0x1249_2492_4924_9249
    };
    spread(p[0] - low[0]) | (spread(p[1] - low[1]) << 1) | (spread(p[2] - low[2]) << 2)
}

/// Insertion order: random rounds of doubling size, each along a space
/// filling curve (N. Amenta, S. Choi and G. Rote, "Incremental constructions
/// con BRIO", SoCG 2003). `points` are vertex ids.
pub fn insertion_order(pos: &[Point3], points: &mut [u32], rng: &mut Rng) {
    if points.is_empty() {
        return;
    }
    let (low, high) = bounds(points.iter().map(|&v| pos[v as usize]));
    let span = (0..3).map(|k| high[k] - low[k]).fold(0.0, f64::max);
    let inv = if span > 0.0 { 1.0 / span } else { 0.0 };
    for i in (1..points.len()).rev() {
        points.swap(i, rng.below(i + 1));
    }
    let mut end = points.len();
    while end > 0 {
        let start = if end > 32 { end / 2 } else { 0 };
        points[start..end]
            .compact_sort_unstable_by_key(|&v| (morton(xyz(pos[v as usize]), low, inv), v));
        end = start;
    }
}

/// Corners of the box around some points.
pub fn bounds(points: impl Iterator<Item = Point3>) -> (V3, V3) {
    let mut low = [f64::INFINITY; 3];
    let mut high = [f64::NEG_INFINITY; 3];
    for p in points {
        let p = xyz(p);
        for k in 0..3 {
            low[k] = low[k].min(p[k]);
            high[k] = high[k].max(p[k]);
        }
    }
    (low, high)
}

/// Delaunay mesh of `points` inside a large outer tet, whose four corners are
/// appended to the vertices. Returns the mesh and the first outer corner.
///
/// # Errors
///
/// The vertex that has the same position as an earlier one.
pub fn delaunay(points: &[Point3], rng: &mut Rng) -> Result<(Mesh, u32), u32> {
    let (low, high) = bounds(points.iter().copied());
    let span = (0..3).map(|k| high[k] - low[k]).fold(0.0, f64::max);
    let mid: V3 = std::array::from_fn(|k| 0.5 * (low[k] + high[k]));
    let r = 20.0 * span.max(f64::MIN_POSITIVE);
    let mut pos = points.to_vec();
    let first = pos.len() as u32;
    for d in [
        [1.0, 1.0, 1.0],
        [1.0, -1.0, -1.0],
        [-1.0, -1.0, 1.0],
        [-1.0, 1.0, -1.0],
    ] {
        pos.push(Point3::new(
            mid[0] + r * d[0],
            mid[1] + r * d[1],
            mid[2] + r * d[2],
        ));
    }
    let mut mesh = Mesh::new(pos);
    let outer = [first, first + 1, first + 2, first + 3];
    let seed = if mesh.positive(outer) {
        outer
    } else {
        [first + 1, first, first + 2, first + 3]
    };
    let mut hint = mesh.seed(seed);
    let mut order: Vec<u32> = (0..first).collect();
    insertion_order(&mesh.pos, &mut order, rng);
    let mut cavity = Cavity::default();
    for v in order {
        let p = mesh.p(v);
        let done = locate(&mesh, p, hint, rng)
            .and_then(|t| cavity.grow(&mut mesh, p, t, &free_edges))
            .is_ok_and(|()| cavity.fill(&mut mesh, v));
        if !done {
            return Err(v);
        }
        hint = mesh.created().first().copied().unwrap_or(hint);
    }
    Ok((mesh, first))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp)]
    use super::*;
    use crate::mesh::code_face;

    /// No vertex lies strictly inside the circumsphere of a tet across a face.
    fn assert_delaunay(m: &Mesh) {
        for t in m.live_tets() {
            for f in 0..4 {
                let c = m.adj(t, f);
                if c != NONE {
                    let v = m.tet(code_tet(c))[code_face(c)];
                    assert!(in_sphere(m.corners(t), m.p(v)) <= 0.0);
                }
            }
        }
    }

    #[test]
    fn random_points_give_a_delaunay_mesh() {
        let mut rng = Rng::new(1);
        let unit = |r: &mut Rng| (r.next() >> 11) as f64 / (1u64 << 53) as f64;
        let pts: Vec<Point3> = (0..500)
            .map(|_| Point3::new(unit(&mut rng), unit(&mut rng), unit(&mut rng)))
            .collect();
        let (m, _) = delaunay(&pts, &mut rng).unwrap();
        m.audit().unwrap();
        assert_delaunay(&m);
        assert!((0..500).all(|v| m.vertex_tet(v) != NONE));
    }

    #[test]
    fn a_lattice_of_cospherical_points_gives_a_delaunay_mesh() {
        let mut pts = Vec::new();
        for i in 0..7 {
            for j in 0..7 {
                for k in 0..7 {
                    pts.push(Point3::new(f64::from(i), f64::from(j), f64::from(k)));
                }
            }
        }
        let (m, _) = delaunay(&pts, &mut Rng::new(3)).unwrap();
        m.audit().unwrap();
        assert_delaunay(&m);
    }

    #[test]
    fn a_repeated_position_is_reported() {
        let pts = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, 1.0),
            Point3::new(1.0, 0.0, 0.0),
        ];
        assert!(matches!(delaunay(&pts, &mut Rng::new(3)), Err(1 | 4)));
    }
}
