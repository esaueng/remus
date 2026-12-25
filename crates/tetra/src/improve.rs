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
use remus_math::det_hash::DetHashMap;

use crate::climb::{GAIN, climb, worst_at};
use crate::flip::{Polygon, Worth, flip23, removable, ring_tets};
use crate::geom::{V3, add, axpy, cross, norm, norm2, orient, point, scale, sub, unit, xyz};
use crate::mesh::{EDGE, Mesh, NONE, Ring, code_tet, triple};
use crate::quality::{sicn, tet_sicn};

/// Improvement state: qualities by tet slot and what may move.
pub struct Improver {
    q: Vec<f64>,
    /// When a tet at each vertex last changed, and when each tet was last
    /// tried by flips and by [`Self::rebuild`]. A tet is not tried again
    /// while nothing around its vertices changes.
    changed: Vec<u32>,
    tried: [Vec<u32>; 2],
    clock: u32,
    /// Goal for the tet at a thin surface triangle: a little below the best
    /// SICN any tet on that triangle can have.
    goals: DetHashMap<[u32; 3], f64>,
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
            changed: Vec::new(),
            tried: [Vec::new(), Vec::new()],
            clock: 1,
            goals: goals(mesh),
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
        self.changed.clear();
        self.changed.resize(mesh.pos.len(), self.clock);
        for tried in &mut self.tried {
            tried.clear();
            tried.resize(self.q.len(), 0);
        }
    }

    /// Set the quality of a new or moved tet.
    fn touch(&mut self, mesh: &Mesh, t: u32) {
        self.q[t as usize] = tet_sicn(mesh, mesh.tet(t));
        for v in mesh.tet(t) {
            self.changed[v as usize] = self.clock;
        }
    }

    /// Something around `t` changed since the last try of this `kind`.
    /// Counts as a try.
    fn worth_trying(&mut self, mesh: &Mesh, t: u32, kind: usize) -> bool {
        let last = self.tried[kind][t as usize];
        let fresh = mesh.tet(t).iter().any(|&v| self.changed[v as usize] > last);
        self.tried[kind][t as usize] = self.clock;
        self.clock += 1;
        fresh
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
        self.changed.resize(mesh.pos.len(), 0);
        for tried in &mut self.tried {
            tried.resize(mesh.slots(), 0);
        }
        self.clock += 1;
        for i in 0..mesh.created().len() {
            self.touch(mesh, mesh.created()[i]);
        }
        true
    }

    /// `t` is below `limit` and below what its surface triangles allow.
    fn poor(&self, mesh: &Mesh, t: u32, limit: f64) -> bool {
        let q = self.q[t as usize];
        q < limit
            && (self.goals.is_empty()
                || (0..4).all(|f| {
                    mesh.adj(t, f) != NONE
                        || self
                            .goals
                            .get(&triple(mesh.face(t, f)))
                            .is_none_or(|&goal| q < goal)
                }))
    }

    /// Live tets below `limit` that could be better, worst first.
    fn below(&self, mesh: &Mesh, limit: f64) -> Vec<u32> {
        let mut list: Vec<u32> = mesh
            .live_tets()
            .filter(|&t| self.poor(mesh, t, limit))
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
                if mesh.alive(t)
                    && self.poor(mesh, t, limit)
                    && self.worth_trying(mesh, t, 0)
                    && self.flip_tet(mesh, t)
                {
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
        self.clock += 1;
        for i in 0..self.star.len() {
            self.touch(mesh, self.star[i]);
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
                if worst_at(&self.faces, y, floor) > floor && mean(y) > now + GAIN {
                    return self.put(mesh, v, y);
                }
            }
        }
        if worst > 0.5 {
            return false;
        }
        let (y, q) = climb(&self.faces, x, reach, 12);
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

    /// Put a new vertex into bad tet `t`. The cavity grows across the face
    /// that is worst for the new vertex, which moves to its best place after
    /// each step; the best stage is taken. Inside vertices caught in the
    /// cavity go away.
    fn insert_into(&mut self, mesh: &mut Mesh, t: u32) -> bool {
        let corners = mesh.tet(t).map(|v| xyz(mesh.p(v)));
        let mut x = scale(
            add(add(corners[0], corners[1]), add(corners[2], corners[3])),
            0.25,
        );
        let reach = 0.5 * corners.iter().map(|&c| norm(sub(c, x))).fold(0.0, f64::max);
        let set = mesh.new_set();
        let mut tets = vec![t];
        mesh.put(t, set);
        let mut worst_old = self.q[t as usize];
        let mut best: Option<(f64, usize, V3)> = None;
        let mut since = 0;
        let mut outer: Vec<(u32, usize)> = Vec::new();
        while tets.len() <= 24 && since < 8 {
            self.faces.clear();
            outer.clear();
            for &c in &tets {
                for f in 0..4 {
                    let n = mesh.adj(c, f);
                    if n == NONE || !mesh.in_set(code_tet(n), set) {
                        outer.push((c, f));
                        self.faces.push(mesh.face(c, f).map(|v| xyz(mesh.p(v))));
                    }
                }
            }
            let quality;
            (x, quality) = climb(&self.faces, x, reach, 4);
            since += 1;
            if quality - worst_old > best.map_or(0.01, |b| b.0) {
                best = Some((quality - worst_old, tets.len(), x));
                since = 0;
            }
            if quality > 0.4 {
                break;
            }
            // Across the worst face that is not on the surface.
            let mut pick: Option<(f64, u32)> = None;
            for (&(c, f), p) in outer.iter().zip(&self.faces) {
                let n = mesh.adj(c, f);
                let q = sicn(p[0], p[1], p[2], x);
                if n != NONE && pick.is_none_or(|b| q < b.0) {
                    pick = Some((q, code_tet(n)));
                }
            }
            let Some((_, n)) = pick else { break };
            mesh.put(n, set);
            tets.push(n);
            worst_old = worst_old.min(self.q[n as usize]);
        }
        let Some((_, count, x)) = best else {
            return false;
        };
        for t in tets.drain(count..) {
            mesh.take(t);
        }
        let p = point(x);
        let v = mesh.pos.len() as u32;
        let mut new: Vec<[u32; 4]> = Vec::new();
        for &c in &tets {
            for f in 0..4 {
                let n = mesh.adj(c, f);
                if n == NONE || !mesh.in_set(code_tet(n), set) {
                    let [i, j, k] = mesh.face(c, f);
                    if orient(mesh.p(i), mesh.p(j), mesh.p(k), p) <= 0.0 {
                        return false;
                    }
                    new.push([i, j, k, v]);
                }
            }
        }
        let mut kept: Vec<u32> = new.iter().flat_map(|t| [t[0], t[1], t[2]]).collect();
        kept.compact_sort_unstable();
        kept.dedup();
        let mut gone: Vec<u32> = tets
            .iter()
            .flat_map(|&c| mesh.tet(c))
            .filter(|v| kept.binary_search(v).is_err())
            .collect();
        if gone.iter().any(|&v| !self.movable(v)) {
            return false;
        }
        mesh.add_vertex(p);
        if !self.apply(mesh, &tets, &new) {
            mesh.pop_vertex();
            return false;
        }
        gone.compact_sort_unstable();
        gone.dedup();
        for v in gone {
            mesh.retire_vertex(v);
        }
        true
    }

    /// One round of vertex removal and insertion at tets below `limit`.
    pub fn rebuild(&mut self, mesh: &mut Mesh, limit: f64) -> usize {
        let mut done = 0;
        for t in self.below(mesh, limit) {
            if !mesh.alive(t) || !self.poor(mesh, t, limit) || !self.worth_trying(mesh, t, 1) {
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

    /// Get rid of flat tets only: a light pass that gives helper points room
    /// to move.
    pub fn relax(&mut self, mesh: &mut Mesh) {
        for _ in 0..3 {
            if self.flips(mesh, 0.2) + self.smooth_worst(mesh, 0.2) == 0 {
                break;
            }
        }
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

/// Goals for the thin triangles on the hull, see [`Improver::goals`].
fn goals(mesh: &Mesh) -> DetHashMap<[u32; 3], f64> {
    let mut goals = DetHashMap::default();
    for t in mesh.live_tets() {
        for f in (0..4).filter(|&f| mesh.adj(t, f) == NONE) {
            let face = mesh.face(t, f);
            let p = face.map(|v| xyz(mesh.p(v)));
            let (e1, e2, e3) = (sub(p[1], p[0]), sub(p[2], p[0]), sub(p[2], p[1]));
            let n = cross(e1, e2);
            let edges = norm2(e1) + norm2(e2) + norm2(e3);
            // 1 for the regular triangle.
            let shape = 3.464_101_615_137_754_6 * norm(n) / edges;
            if shape > 0.6 {
                continue;
            }
            let length = (edges / 3.0).sqrt();
            let mid = scale(add(add(p[0], p[1]), p[2]), 1.0 / 3.0);
            let start = axpy(mid, 0.5 * length, unit(n));
            let (_, best) = climb(&[p], start, 0.5 * length, 12);
            goals.insert(triple(face), 0.8 * best);
        }
    }
    goals
}
