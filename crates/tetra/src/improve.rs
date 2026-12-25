//! Raise the quality of the worst tets by flips, smoothing, inserting and
//! removing inside vertices.
//!
//! Every operation is accepted only when it raises the worst quality among
//! the tets it touches, so the mesh never gets worse. The mix of flips and
//! optimization-based smoothing follows L. A. Freitag and C. Ollivier-Gooch,
//! "Tetrahedral mesh improvement using swapping and smoothing", IJNME 40,
//! 1997; the vertex insertion and removal follow B. M. Klingner and J. R.
//! Shewchuk, "Aggressive tetrahedral mesh improvement", Proc. 16th
//! International Meshing Roundtable, 2007.

use remus_math::compact_sort::CompactSort;

use crate::flip::{Polygon, Worth, flip23, removable, ring_tets};
use crate::geom::{V3, add, axpy, cross, dot, norm, norm2, orient, point, scale, sub, unit, xyz};
use crate::mesh::{EDGE, Mesh, NONE, Ring, code_tet};
use crate::quality::{sicn, sicn_gradient, tet_sicn};

/// An operation must gain at least this much, so sequences of them end.
const GAIN: f64 = 1e-4;

/// Improvement state: qualities by tet slot and what may move.
pub struct Improver {
    q: Vec<f64>,
    /// Vertices below this are on the surface.
    fixed: u32,
    /// Further vertices on the surface (helper points not yet lifted).
    held: Vec<u32>,
    polygon: Polygon,
    ring: Ring,
    new: Vec<[u32; 4]>,
    star: Vec<u32>,
    /// Star faces towards the vertex being moved.
    faces: Vec<[V3; 3]>,
    work: Vec<u32>,
}

impl Improver {
    pub fn new(mesh: &Mesh, fixed: u32, held: &[u32]) -> Self {
        let mut held = held.to_vec();
        held.compact_sort_unstable();
        let mut s = Self {
            q: Vec::new(),
            fixed,
            held,
            polygon: Polygon::default(),
            ring: Ring::default(),
            new: Vec::new(),
            star: Vec::new(),
            faces: Vec::new(),
            work: Vec::new(),
        };
        s.refresh(mesh);
        s
    }

    /// Recompute all qualities, after edits made elsewhere.
    pub fn refresh(&mut self, mesh: &Mesh) {
        self.q.clear();
        self.q.extend((0..mesh.slots() as u32).map(|t| {
            if mesh.alive(t) {
                tet_sicn(mesh, mesh.tet(t))
            } else {
                f64::INFINITY
            }
        }));
    }

    pub fn movable(&self, v: u32) -> bool {
        v >= self.fixed && self.held.binary_search(&v).is_err()
    }

    /// Replace tets and keep the qualities up to date.
    fn apply(&mut self, mesh: &mut Mesh, old: &[u32], new: &[[u32; 4]]) -> bool {
        if !mesh.replace(old, new) {
            return false;
        }
        for &t in old {
            self.q[t as usize] = f64::INFINITY;
        }
        self.q.resize(mesh.slots(), f64::INFINITY);
        for &t in mesh.created() {
            self.q[t as usize] = tet_sicn(mesh, mesh.tet(t));
        }
        true
    }

    /// Live tets below `limit`, worst first.
    fn below(&self, mesh: &Mesh, limit: f64) -> Vec<u32> {
        let mut list: Vec<u32> = mesh
            .live_tets()
            .filter(|&t| self.q[t as usize] < limit)
            .collect();
        let q = &self.q;
        list.compact_sort_unstable_by(|&a, &b| {
            q[a as usize].total_cmp(&q[b as usize]).then(a.cmp(&b))
        });
        list
    }

    // --- flips -----------------------------------------------------------

    /// Remove edge `(u, v)` of `t` if the best triangulation of its ring
    /// beats the tets around it.
    pub fn remove_edge(&mut self, mesh: &mut Mesh, t: u32, u: u32, v: u32) -> bool {
        let mut ring = std::mem::take(&mut self.ring);
        mesh.ring(t, u, v, &mut ring);
        let mut ok = removable(mesh, u, v, &ring);
        if ok {
            let floor = GAIN
                + ring
                    .tets
                    .iter()
                    .map(|&t| self.q[t as usize])
                    .fold(f64::INFINITY, f64::min);
            let r = &ring.verts;
            let m = &*mesh;
            ok = self
                .polygon
                .solve(
                    r.len(),
                    |i, k, j| {
                        let up = [r[i], r[k], r[j], v];
                        let q = tet_sicn(m, up);
                        if q <= floor {
                            return None;
                        }
                        let down = [r[k], r[i], r[j], u];
                        let q = q.min(tet_sicn(m, down));
                        (q > floor && m.positive(up) && m.positive(down)).then_some(Worth {
                            count: 0,
                            quality: q,
                        })
                    },
                    |_, _| 0,
                )
                .is_some();
        }
        if ok {
            let mut new = std::mem::take(&mut self.new);
            ring_tets(u, v, &ring.verts, &self.polygon.tris, &mut new);
            ok = self.apply(mesh, &ring.tets, &new);
            self.new = new;
        }
        self.ring = ring;
        ok
    }

    fn flip_face(&mut self, mesh: &mut Mesh, t: u32, f: usize) -> bool {
        let Some((_, new)) = flip23(mesh, t, f) else {
            return false;
        };
        let other = code_tet(mesh.adj(t, f));
        let floor = GAIN + self.q[t as usize].min(self.q[other as usize]);
        if new
            .iter()
            .any(|&v| tet_sicn(mesh, v) <= floor || !mesh.positive(v))
        {
            return false;
        }
        self.apply(mesh, &[t, other], &new)
    }

    /// Any flip that gets rid of tet `t` and raises the local minimum.
    fn flip_tet(&mut self, mesh: &mut Mesh, t: u32) -> bool {
        let v = mesh.tet(t);
        for [i, j] in EDGE {
            if self.remove_edge(mesh, t, v[i], v[j]) {
                return true;
            }
        }
        (0..4).any(|f| self.flip_face(mesh, t, f))
    }

    /// Flip away tets below `limit`; returns the number of flips.
    pub fn flips(&mut self, mesh: &mut Mesh, limit: f64) -> usize {
        let mut count = 0;
        for _ in 0..8 {
            let list = self.below(mesh, limit);
            let mut done = 0;
            for t in list {
                if mesh.alive(t) && self.q[t as usize] < limit && self.flip_tet(mesh, t) {
                    done += 1;
                }
            }
            count += done;
            if done == 0 {
                break;
            }
        }
        count
    }

    // --- smoothing -------------------------------------------------------

    /// Load the star of `v`; returns its worst quality and a length scale.
    fn load_star(&mut self, mesh: &mut Mesh, v: u32) -> (f64, f64) {
        mesh.star(v, &mut self.star);
        self.faces.clear();
        let mut worst = f64::INFINITY;
        let mut reach = 0.0;
        let at = xyz(mesh.p(v));
        for &t in &self.star {
            worst = worst.min(self.q[t as usize]);
            let f = mesh.face(t, mesh.local(t, v) & 3);
            let f = f.map(|x| xyz(mesh.p(x)));
            for p in f {
                reach += norm(sub(p, at));
            }
            self.faces.push(f);
        }
        (worst, reach / (3.0 * self.faces.len().max(1) as f64))
    }

    fn worst_at(&self, x: V3, floor: f64) -> f64 {
        let mut worst = f64::INFINITY;
        for f in &self.faces {
            worst = worst.min(sicn(f[0], f[1], f[2], x));
            if worst <= floor {
                return worst;
            }
        }
        worst
    }

    /// Climb the worst quality of the loaded star from `x` along the
    /// steepest ascent direction of the active set.
    fn climb(&self, mut x: V3, reach: f64, steps: usize) -> (V3, f64) {
        let mut values: Vec<(f64, V3)> = Vec::with_capacity(self.faces.len());
        let mut active: Vec<V3> = Vec::new();
        let mut worst = f64::NEG_INFINITY;
        for _ in 0..steps {
            values.clear();
            values.extend(
                self.faces
                    .iter()
                    .map(|f| sicn_gradient(f[0], f[1], f[2], x)),
            );
            worst = values.iter().fold(f64::INFINITY, |a, b| a.min(b.0));
            active.clear();
            active.extend(
                values
                    .iter()
                    .filter(|v| v.0 <= worst + 0.02)
                    .map(|v| scale(v.1, reach)),
            );
            let d = least_norm(&active);
            let dd = norm2(d);
            if dd < 1e-6 {
                break;
            }
            // Step to where another tet becomes the worst, in the linear
            // model; at most a third of the star.
            let mut step = 0.33 / dd.sqrt();
            for v in &values {
                let slope = reach * dot(v.1, d);
                if slope < dd && v.0 > worst + 0.02 {
                    step = step.min((v.0 - worst) / (dd - slope));
                }
            }
            let mut moved = false;
            for _ in 0..6 {
                let y = axpy(x, step * reach, d);
                let q = self.worst_at(y, worst + GAIN);
                if q > worst + GAIN {
                    x = y;
                    worst = q;
                    moved = true;
                    break;
                }
                step *= 0.4;
            }
            if !moved {
                break;
            }
        }
        (x, worst)
    }

    /// Mean of the places where each star tet would be regular, weighted
    /// towards the poor ones.
    fn ideal(&self, x: V3) -> V3 {
        let (mut sum, mut weight) = ([0.0; 3], 0.0);
        for f in &self.faces {
            let (e1, e2, e3) = (sub(f[1], f[0]), sub(f[2], f[1]), sub(f[0], f[2]));
            let l = (norm(e1) + norm(e2) + norm(e3)) / 3.0;
            let mid = scale(add(add(f[0], f[1]), f[2]), 1.0 / 3.0);
            let apex = axpy(
                mid,
                0.816_496_580_927_726 * l,
                unit(cross(e1, sub(f[2], f[0]))),
            );
            let w = 1.0 / sicn(f[0], f[1], f[2], x).max(0.05);
            sum = axpy(sum, w, apex);
            weight += w;
        }
        scale(sum, 1.0 / weight)
    }

    /// Commit vertex `v` to `x`, unless an exact test disagrees.
    fn put(&mut self, mesh: &mut Mesh, v: u32, x: V3) -> bool {
        let p = point(x);
        let old = mesh.p(v);
        for i in 0..self.star.len() {
            let [a, b, c] = mesh.face(self.star[i], mesh.local(self.star[i], v) & 3);
            if orient(mesh.p(a), mesh.p(b), mesh.p(c), p) <= 0.0 {
                return false;
            }
        }
        if p == old {
            return false;
        }
        mesh.pos[v as usize] = p;
        for i in 0..self.star.len() {
            let t = self.star[i];
            self.q[t as usize] = tet_sicn(mesh, mesh.tet(t));
        }
        true
    }

    /// Move `v` to a better place. `gentle` first tries the averaged ideal
    /// position, which helps the many good tets.
    fn smooth_vertex(&mut self, mesh: &mut Mesh, v: u32, gentle: bool) -> bool {
        let (worst, reach) = self.load_star(mesh, v);
        if self.faces.is_empty() {
            return false;
        }
        let x = xyz(mesh.p(v));
        if gentle && worst > 0.3 {
            let goal = self.ideal(x);
            let mean = |x: V3| {
                self.faces
                    .iter()
                    .map(|f| sicn(f[0], f[1], f[2], x))
                    .sum::<f64>()
            };
            let now = mean(x);
            for w in [1.0, 0.5, 0.2] {
                let y = axpy(x, w, sub(goal, x));
                let floor = (worst - 0.02).max(0.3);
                if self.worst_at(y, floor) > floor && mean(y) > now + GAIN {
                    return self.put(mesh, v, y);
                }
            }
        }
        if worst > 0.5 {
            return false;
        }
        let (y, q) = self.climb(x, reach, 12);
        q > worst + GAIN && self.put(mesh, v, y)
    }

    /// Smooth all inside vertices once; returns how many moved.
    pub fn smooth(&mut self, mesh: &mut Mesh, gentle: bool) -> usize {
        let mut moved = 0;
        for v in self.fixed..mesh.pos.len() as u32 {
            if mesh.vertex_tet(v) != NONE && self.movable(v) && self.smooth_vertex(mesh, v, gentle)
            {
                moved += 1;
            }
        }
        moved
    }

    /// Smooth only the inside vertices of tets below `limit`.
    pub fn smooth_worst(&mut self, mesh: &mut Mesh, limit: f64) -> usize {
        let mut verts = std::mem::take(&mut self.work);
        verts.clear();
        for t in self.below(mesh, limit) {
            verts.extend(mesh.tet(t).iter().filter(|&&v| self.movable(v)));
        }
        verts.compact_sort_unstable();
        verts.dedup();
        let mut moved = 0;
        for &v in &verts {
            if self.smooth_vertex(mesh, v, false) {
                moved += 1;
            }
        }
        self.work = verts;
        moved
    }

    // --- vertex removal and insertion ------------------------------------

    /// Pull inside vertex `v` onto a neighbour if that beats its star.
    fn collapse(&mut self, mesh: &mut Mesh, v: u32) -> bool {
        let (worst, _) = self.load_star(mesh, v);
        let mut around: Vec<u32> = self
            .star
            .iter()
            .flat_map(|&t| mesh.tet(t))
            .filter(|&w| w != v)
            .collect();
        around.compact_sort_unstable();
        around.dedup();
        let far: Vec<[u32; 3]> = self
            .star
            .iter()
            .map(|&t| mesh.face(t, mesh.local(t, v) & 3))
            .collect();
        let mut best: Option<(f64, u32)> = None;
        for w in around {
            let mut low = best.map_or(worst + GAIN, |b| b.0);
            let start = low;
            let mut q = f64::INFINITY;
            for f in &far {
                if f.contains(&w) {
                    continue;
                }
                let t = [f[0], f[1], f[2], w];
                q = q.min(tet_sicn(mesh, t));
                if q <= low || !mesh.positive(t) {
                    q = f64::NEG_INFINITY;
                    break;
                }
            }
            if q > start && q.is_finite() {
                low = q;
                best = Some((low, w));
            }
        }
        let Some((_, w)) = best else { return false };
        let new: Vec<[u32; 4]> = far
            .iter()
            .filter(|f| !f.contains(&w))
            .map(|f| [f[0], f[1], f[2], w])
            .collect();
        let old = self.star.clone();
        if !self.apply(mesh, &old, &new) {
            return false;
        }
        mesh.retire_vertex(v);
        true
    }

    /// Put a new vertex into bad tet `t` with a cavity grown for quality.
    fn insert_into(&mut self, mesh: &mut Mesh, t: u32) -> bool {
        let corners = mesh.tet(t).map(|v| xyz(mesh.p(v)));
        let mid = scale(
            add(add(corners[0], corners[1]), add(corners[2], corners[3])),
            0.25,
        );
        let set = mesh.new_set();
        let mut tets = vec![t];
        mesh.put(t, set);
        // Grow while an outer face would make a tet worse than `t`'s
        // neighbourhood could be, up to a small cavity.
        let mut worst_old = self.q[t as usize];
        for _ in 0..40 {
            let mut pick: Option<(f64, u32)> = None;
            for &c in &tets {
                for f in 0..4 {
                    let n = mesh.adj(c, f);
                    if n != NONE && mesh.in_set(code_tet(n), set) {
                        continue;
                    }
                    let [a, b, d] = mesh.face(c, f).map(|v| xyz(mesh.p(v)));
                    let q = sicn(a, b, d, mid);
                    if n == NONE {
                        continue;
                    }
                    if pick.is_none_or(|p| q < p.0) {
                        pick = Some((q, code_tet(n)));
                    }
                }
            }
            let Some((q, n)) = pick else { break };
            if q > 0.25 {
                break;
            }
            // The face of the added tet must see the point too.
            mesh.put(n, set);
            tets.push(n);
            worst_old = worst_old.min(self.q[n as usize]);
        }
        // Outer faces and star-shape.
        self.faces.clear();
        let mut outer: Vec<[u32; 3]> = Vec::new();
        for &c in &tets {
            for f in 0..4 {
                let n = mesh.adj(c, f);
                if n == NONE || !mesh.in_set(code_tet(n), set) {
                    let v = mesh.face(c, f);
                    self.faces.push(v.map(|x| xyz(mesh.p(x))));
                    outer.push(v);
                }
            }
        }
        // No inside vertex may vanish.
        let mut verts: Vec<u32> = outer.iter().flatten().copied().collect();
        verts.compact_sort_unstable();
        verts.dedup();
        if tets
            .iter()
            .flat_map(|&c| mesh.tet(c))
            .any(|v| verts.binary_search(&v).is_err())
        {
            return false;
        }
        let reach = (0..4)
            .map(|i| norm(sub(corners[i], mid)))
            .fold(0.0, f64::max);
        let (x, q) = self.climb(mid, reach, 20);
        if q <= worst_old + 0.02 {
            return false;
        }
        let p = point(x);
        if outer
            .iter()
            .any(|&[a, b, c]| orient(mesh.p(a), mesh.p(b), mesh.p(c), p) <= 0.0)
        {
            return false;
        }
        let v = mesh.add_vertex(p);
        let new: Vec<[u32; 4]> = outer.iter().map(|&[a, b, c]| [a, b, c, v]).collect();
        if self.apply(mesh, &tets, &new) {
            return true;
        }
        mesh.pop_vertex();
        false
    }

    /// One round of vertex removal and insertion at tets below `limit`.
    pub fn rebuild(&mut self, mesh: &mut Mesh, limit: f64) -> usize {
        let mut done = 0;
        for t in self.below(mesh, limit) {
            if !mesh.alive(t) || self.q[t as usize] >= limit {
                continue;
            }
            let v = mesh.tet(t);
            if v.iter().any(|&x| self.movable(x) && self.collapse(mesh, x))
                || self.insert_into(mesh, t)
            {
                done += 1;
            }
        }
        done
    }

    /// The standard schedule. Stops early when nothing changes.
    pub fn run(&mut self, mesh: &mut Mesh, rounds: usize) {
        for round in 0..rounds {
            let flips = self.flips(mesh, 0.7);
            let moved = self.smooth(mesh, true);
            if round >= 2 && flips + moved < 1 + mesh.len() / 500 {
                break;
            }
        }
        self.flips(mesh, 0.7);
        for _ in 0..12 {
            let n = self.rebuild(mesh, 0.3) + self.flips(mesh, 0.4) + self.smooth_worst(mesh, 0.4);
            if n == 0 {
                break;
            }
        }
    }
}

/// Vector of least length in the convex hull of `g`: the steepest common
/// ascent direction (P. Wolfe, "Finding the nearest point in a polytope",
/// Mathematical Programming 11, 1976), here by pairwise Frank-Wolfe steps.
fn least_norm(g: &[V3]) -> V3 {
    let Some(&first) = g.first() else {
        return [0.0; 3];
    };
    if g.len() == 1 {
        return first;
    }
    let mut w = vec![0.0_f64; g.len()];
    let start = (0..g.len())
        .min_by(|&a, &b| norm2(g[a]).total_cmp(&norm2(g[b])))
        .unwrap_or(0);
    w[start] = 1.0;
    let mut x = g[start];
    for _ in 0..40 {
        let (mut low, mut high) = (0, start);
        let (mut a, mut b) = (f64::INFINITY, f64::NEG_INFINITY);
        for (i, &v) in g.iter().enumerate() {
            let s = dot(x, v);
            if s < a {
                (a, low) = (s, i);
            }
            if w[i] > 0.0 && s > b {
                (b, high) = (s, i);
            }
        }
        if b - a < 1e-3 * norm2(x) || b - a < 1e-14 {
            break;
        }
        let d = sub(g[low], g[high]);
        let step = ((b - a) / norm2(d)).min(w[high]);
        w[low] += step;
        w[high] -= step;
        x = axpy(x, step, d);
    }
    // All active tets must gain; otherwise there is no common direction.
    if g.iter().any(|&v| dot(x, v) <= 0.0) {
        return [0.0; 3];
    }
    x
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp)]
    use super::*;

    #[test]
    fn the_least_norm_vector_of_a_hull() {
        let x = least_norm(&[[1.0, 1.0, 0.0], [1.0, -1.0, 0.0]]);
        assert!((x[0] - 1.0).abs() < 1e-9 && x[1].abs() < 1e-9);
        let x = least_norm(&[[1.0, 0.0, 0.0], [3.0, 1.0, 0.0]]);
        assert!((x[0] - 1.0).abs() < 1e-9);
        assert!(norm(least_norm(&[[1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]])) < 1e-15);
    }
}
