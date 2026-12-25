//! Make every input edge and triangle part of the mesh.
//!
//! A Delaunay mesh of the input points misses some edges and triangles of the
//! surface. Three tools bring them back, in this order:
//!
//! 1. **Flips.** Every mesh face or edge that crosses a missing edge, and
//!    every mesh edge that crosses a missing triangle, is flipped away if a
//!    flip lowers the number of crossings. Neutral flips in random (seeded)
//!    order are tried when none does. This is the reconnection stage of P. L.
//!    George, F. Hecht and E. Saltel, "Automatic mesh generator with specified
//!    boundary", CMAME 92, 1991.
//! 2. **Helper points.** What still crosses is cut at the crossing. A cut
//!    edge or triangle is recovered in parts; each cut removes a crossing, so
//!    this ends (H. Si and K. Gärtner, "3D boundary recovery by constrained
//!    Delaunay tetrahedralization", IJNME 85, 2011, bound the number of such
//!    points).
//! 3. **Moving the helper points inside.** After the outside is gone, each
//!    helper point leaves the surface and the original triangle closes behind
//!    it (`crate::suppress`), as in P. L. George, H. Borouchaki and E.
//!    Saltel, "'Ultimate' robustness in meshing an arbitrary polyhedron",
//!    IJNME 58, 2003.
//!
//! All decisions use exact predicates on the stored coordinates. A helper
//! point is rounded, so the cut surface differs from the input by about one
//! unit in the last place until step 3 restores it.

use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::vec::{Point2, Point3};

use crate::climb::{climb, worst_at};
use crate::error::TetraError;
use crate::flip::{Polygon, Worth, flip23, removable, ring_tets};
use crate::geom::{
    Rng, V3, add, axpy, cross, dot, norm, norm2, orient, point, scale, sub, unit, volume6, xyz,
};
use crate::insert::{Cavity, Reject, insert_point};
use crate::mesh::{EDGE, Mesh, NONE, Ring, code_face, code_tet, pair, triple};
use crate::quality::tet_sicn;

/// How an open segment meets a triangle that has neither end as a corner.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Hit {
    None,
    Inside,
    /// Through the edge from corner `k` to corner `k + 1`.
    Edge(usize),
    /// Through corner `k`.
    Corner(usize),
}

/// Exact test of the open segment `(a, b)` against triangle `t`. Coplanar
/// pairs report [`Hit::None`]; their crossings show up on the edges of other
/// triangles.
pub fn segment_triangle(a: Point3, b: Point3, t: [Point3; 3]) -> Hit {
    let (oa, ob) = (orient(t[0], t[1], t[2], a), orient(t[0], t[1], t[2], b));
    if !((oa > 0.0 && ob < 0.0) || (oa < 0.0 && ob > 0.0)) {
        return Hit::None;
    }
    let s = [
        orient(a, b, t[0], t[1]),
        orient(a, b, t[1], t[2]),
        orient(a, b, t[2], t[0]),
    ];
    if s.iter().any(|&x| x > 0.0) && s.iter().any(|&x| x < 0.0) {
        return Hit::None;
    }
    let zero = |k: usize| s[k] == 0.0;
    match (zero(0), zero(1), zero(2)) {
        (false, false, false) => Hit::Inside,
        (true, false, false) => Hit::Edge(0),
        (false, true, false) => Hit::Edge(1),
        (false, false, true) => Hit::Edge(2),
        (true, true, _) => Hit::Corner(1),
        (_, true, true) => Hit::Corner(2),
        (true, _, true) => Hit::Corner(0),
    }
}

/// Exact test of open segments `(a, b)` and `(p, q)` for a proper crossing.
fn segments_cross(a: Point3, b: Point3, p: Point3, q: Point3) -> bool {
    if orient(a, b, p, q) != 0.0 {
        return false;
    }
    // Coplanar: decide in the projection along the largest normal component,
    // which keeps coordinates exact.
    let n = cross(sub(xyz(b), xyz(a)), sub(xyz(q), xyz(p)));
    let m = n.map(f64::abs);
    let k = if m[0] >= m[1] && m[0] >= m[2] {
        0
    } else if m[1] >= m[2] {
        1
    } else {
        2
    };
    let flat = |v: Point3| {
        let v = xyz(v);
        Point2::new(v[(k + 1) % 3], v[(k + 2) % 3])
    };
    let (a, b, p, q) = (flat(a), flat(b), flat(p), flat(q));
    let o = remus_math::predicates::orient2d;
    let differ = |x: f64, y: f64| (x > 0.0 && y < 0.0) || (x < 0.0 && y > 0.0);
    differ(o(a, b, p), o(a, b, q)) && differ(o(p, q, a), o(p, q, b))
}

/// Exact test of whether two triangles have more in common than shared
/// corners and edges, which compare equal.
pub fn triangles_meet(s: [Point3; 3], t: [Point3; 3]) -> bool {
    let edges = |t: [Point3; 3]| [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])];
    let pierced = |s, t| {
        edges(s)
            .iter()
            .any(|&(a, b)| segment_triangle(a, b, t) != Hit::None)
    };
    let holds = |s: [Point3; 3], t| s.iter().any(|&p| point_on_triangle(p, t));
    pierced(s, t)
        || pierced(t, s)
        || holds(s, t)
        || holds(t, s)
        || edges(s)
            .iter()
            .any(|&(a, b)| edges(t).iter().any(|&(p, q)| segments_cross(a, b, p, q)))
}

/// Exact test of whether `p` lies on `t` without being a corner of it.
pub fn point_on_triangle(p: Point3, t: [Point3; 3]) -> bool {
    if t.contains(&p) || orient(t[0], t[1], t[2], p) != 0.0 {
        return false;
    }
    let n = cross(sub(xyz(t[1]), xyz(t[0])), sub(xyz(t[2]), xyz(t[0]))).map(f64::abs);
    let k = if n[0] >= n[1] && n[0] >= n[2] {
        0
    } else if n[1] >= n[2] {
        1
    } else {
        2
    };
    let flat = |v: Point3| {
        let v = xyz(v);
        Point2::new(v[(k + 1) % 3], v[(k + 2) % 3])
    };
    let o = [0, 1, 2]
        .map(|i| remus_math::predicates::orient2d(flat(t[i]), flat(t[(i + 1) % 3]), flat(p)));
    o.iter().all(|&x| x >= 0.0) || o.iter().all(|&x| x <= 0.0)
}

/// Part of an input triangle.
#[derive(Debug, Clone, Copy)]
pub struct Part {
    pub v: [u32; 3],
    /// Index of the input triangle.
    pub orig: u32,
    alive: bool,
}

/// Something that crosses a missing segment.
#[derive(Debug, Clone, Copy)]
enum Crossing {
    Face(u32, usize),
    Edge(u32, u32),
}

/// Counters for the report.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct RecoveryStats {
    pub missing_edges: usize,
    pub missing_triangles: usize,
    /// Points put on the surface.
    pub helpers: usize,
    /// Points put beside it.
    pub inside: usize,
}

/// Replace edge `(u, v)` of tet `t` by the edge between ring positions `p`
/// and `q`.
struct Turn {
    t: u32,
    u: u32,
    v: u32,
    p: usize,
    q: usize,
}

/// A worked-out [`Turn`].
struct Turned {
    /// Crossings it removes.
    gain: i64,
    /// New vertices, numbered from the end of the mesh's.
    points: Vec<Point3>,
    old: Vec<u32>,
    new: Vec<[u32; 4]>,
}

pub struct Recovery<'a> {
    pub mesh: &'a mut Mesh,
    pub parts: Vec<Part>,
    /// Directed edge to the part that has it.
    half: DetHashMap<(u32, u32), u32>,
    /// Surface edges that are in the mesh and must stay.
    locked: DetHashSet<(u32, u32)>,
    /// Points added on the surface, in order.
    pub helpers: Vec<u32>,
    pub stats: RecoveryStats,
    rng: Rng,
    limit: usize,
    cavity: Cavity,
    polygon: Polygon,
    new: Vec<[u32; 4]>,
}

/// Neutral flips tried around one missing entity before a helper point.
const TRIALS: usize = 60;

impl<'a> Recovery<'a> {
    pub fn new(mesh: &'a mut Mesh, triangles: &[[u32; 3]], seed: u64, limit: usize) -> Self {
        let mut r = Self {
            mesh,
            parts: Vec::with_capacity(triangles.len()),
            half: DetHashMap::default(),
            locked: DetHashSet::default(),
            helpers: Vec::new(),
            stats: RecoveryStats::default(),
            rng: Rng::new(seed),
            limit,
            cavity: Cavity::default(),
            polygon: Polygon::default(),
            new: Vec::new(),
        };
        for (i, &v) in triangles.iter().enumerate() {
            r.add_part(v, i as u32);
        }
        r
    }

    fn add_part(&mut self, v: [u32; 3], orig: u32) {
        let id = self.parts.len() as u32;
        for k in 0..3 {
            self.half.insert((v[k], v[(k + 1) % 3]), id);
        }
        self.parts.push(Part {
            v,
            orig,
            alive: true,
        });
    }

    /// Input triangle at a surface edge, for messages.
    fn owner(&self, a: u32, b: u32) -> u32 {
        self.half
            .get(&(a, b))
            .or_else(|| self.half.get(&(b, a)))
            .map_or(0, |&p| self.parts[p as usize].orig)
    }

    /// Recover everything.
    pub fn run(&mut self) -> Result<(), TetraError> {
        let mut present: DetHashSet<(u32, u32)> = DetHashSet::default();
        for t in 0..self.mesh.slots() as u32 {
            if self.mesh.alive(t) {
                let v = self.mesh.tet(t);
                for [i, j] in EDGE {
                    if self.half.contains_key(&(v[i], v[j])) {
                        present.insert(pair(v[i], v[j]));
                    }
                }
            }
        }
        let mut missing = Vec::new();
        for part in &self.parts {
            for k in 0..3 {
                let (a, b) = (part.v[k], part.v[(k + 1) % 3]);
                if a < b && !present.contains(&(a, b)) {
                    missing.push((a, b));
                }
            }
        }
        self.locked = present;
        self.stats.missing_edges = missing.len();
        self.recover_edges(missing)?;
        self.recover_faces()
    }

    // --- edges -----------------------------------------------------------

    fn recover_edges(&mut self, mut missing: Vec<(u32, u32)>) -> Result<(), TetraError> {
        // Flips alone first, as long as they recover something: every edge
        // recovered this way costs no point.
        loop {
            let before = missing.len();
            let mut left = Vec::new();
            for (a, b) in missing {
                if !self.edge_by_flips(a, b, TRIALS)? {
                    left.push((a, b));
                }
            }
            missing = left;
            if missing.len() == before || missing.is_empty() {
                break;
            }
        }
        // Then one edge at a time, with points inside where flips are stuck
        // and a cut of the edge itself as the last resort.
        missing.reverse();
        while let Some((a, b)) = missing.pop() {
            loop {
                if self.edge_by_flips(a, b, TRIALS)? {
                    break;
                }
                if !self.assisted_flip(a, b)? {
                    let x = self.cut_edge(a, b)?;
                    let parts = self.split_parts(a, b, x);
                    missing.extend(parts.into_iter().map(|(p, q)| pair(p, q)));
                    break;
                }
            }
        }
        Ok(())
    }

    /// Split the two parts at surface edge `(a, b)` at `x`; returns the four
    /// new edges.
    fn split_parts(&mut self, a: u32, b: u32, x: u32) -> Vec<(u32, u32)> {
        let mut edges = vec![(a, x), (x, b)];
        for (p, q) in [(a, b), (b, a)] {
            let Some(id) = self.half.remove(&(p, q)) else {
                continue;
            };
            let part = self.parts[id as usize];
            self.parts[id as usize].alive = false;
            let Some(k) = (0..3).find(|&k| part.v[k] == p) else {
                continue;
            };
            let c = part.v[(k + 2) % 3];
            self.add_part([p, x, c], part.orig);
            self.add_part([x, q, c], part.orig);
            edges.push((x, c));
        }
        edges
    }

    fn edge_by_flips(&mut self, a: u32, b: u32, limit: usize) -> Result<bool, TetraError> {
        let mut trials = 0;
        loop {
            if self.mesh.edge_tet(a, b) != NONE {
                self.locked.insert(pair(a, b));
                return Ok(true);
            }
            let crossings = self.crossings(a, b)?;
            if crossings.is_empty() {
                return Ok(false);
            }
            let mut moved = false;
            for i in 0..crossings.len() {
                // From both ends inwards: a flip at an end always helps.
                let c = crossings[if i % 2 == 0 {
                    i / 2
                } else {
                    crossings.len() - 1 - i / 2
                }];
                if self.reduce_edge_crossing(a, b, c) {
                    moved = true;
                    break;
                }
            }
            if moved {
                continue;
            }
            let mut tets: Vec<u32> = Vec::new();
            for c in &crossings {
                match *c {
                    Crossing::Face(t, f) => {
                        tets.push(t);
                        tets.push(code_tet(self.mesh.adj(t, f)));
                    }
                    Crossing::Edge(u, v) => tets.push(self.mesh.edge_tet(u, v)),
                }
            }
            loop {
                trials += 1;
                if trials > limit {
                    return Ok(false);
                }
                if self.neutral_flip(&tets, &|m, r, p, q| crossed_by(m, a, b, r, p, q)) {
                    break;
                }
            }
        }
    }

    /// Everything that crosses the open segment `(a, b)`, roughly from `a`.
    fn crossings(&mut self, a: u32, b: u32) -> Result<Vec<Crossing>, TetraError> {
        let mut out = Vec::new();
        let mut star = Vec::new();
        self.mesh.star(a, &mut star);
        let mut queue: Vec<u32> = Vec::new();
        let mut done: DetHashSet<u32> = DetHashSet::default();
        let mut edges: DetHashSet<(u32, u32)> = DetHashSet::default();
        let mut faces: DetHashSet<[u32; 3]> = DetHashSet::default();
        let (pa, pb) = (self.mesh.p(a), self.mesh.p(b));
        let mut ring = Ring::default();
        let mut i = 0;
        let mut j = 0;
        while i < star.len() || j < queue.len() {
            let t = if i < star.len() {
                i += 1;
                star[i - 1]
            } else {
                j += 1;
                queue[j - 1]
            };
            if !done.insert(t) {
                continue;
            }
            for f in 0..4 {
                let face = self.mesh.face(t, f);
                if face.contains(&a) || face.contains(&b) {
                    continue;
                }
                match segment_triangle(pa, pb, face.map(|v| self.mesh.p(v))) {
                    Hit::None => {}
                    Hit::Inside => {
                        let m = self.mesh.mark(t, f);
                        if m != NONE {
                            return Err(TetraError::SelfIntersection {
                                first: self.owner(a, b),
                                second: self.parts[m as usize].orig,
                            });
                        }
                        if faces.insert(triple(face)) {
                            out.push(Crossing::Face(t, f));
                        }
                        let c = self.mesh.adj(t, f);
                        if c != NONE {
                            queue.push(code_tet(c));
                        }
                    }
                    Hit::Edge(k) => {
                        let (u, v) = (face[k], face[(k + 1) % 3]);
                        if edges.insert(pair(u, v)) {
                            if self.locked.contains(&pair(u, v)) {
                                return Err(TetraError::SelfIntersection {
                                    first: self.owner(a, b),
                                    second: self.owner(u, v),
                                });
                            }
                            out.push(Crossing::Edge(u, v));
                            self.mesh.ring(t, u, v, &mut ring);
                            queue.extend_from_slice(&ring.tets);
                        }
                    }
                    Hit::Corner(k) => {
                        return Err(TetraError::VertexOnTriangle {
                            vertex: face[k],
                            triangle: self.owner(a, b),
                        });
                    }
                }
            }
        }
        Ok(out)
    }

    /// Flip a crossing away if that lowers the number of crossings of
    /// `(a, b)`.
    fn reduce_edge_crossing(&mut self, a: u32, b: u32, c: Crossing) -> bool {
        let count = |m: &Mesh, r: Option<u32>, p: u32, q: u32| crossed_by(m, a, b, r, p, q);
        match c {
            Crossing::Edge(u, v) => {
                let t = self.mesh.edge_tet(u, v);
                t != NONE && self.remove_edge(t, u, v, false, &count)
            }
            Crossing::Face(t, f) => {
                if self.flip_face(t, f, false, &count) {
                    return true;
                }
                let [x, y, z] = self.mesh.face(t, f);
                for (u, v) in [(x, y), (y, z), (z, x)] {
                    if self.remove_edge(t, u, v, false, &count) {
                        return true;
                    }
                }
                false
            }
        }
    }

    // --- flips -----------------------------------------------------------

    /// 2-3 flip of a face when it does not raise (`neutral`) or does lower
    /// the crossing count.
    fn flip_face(&mut self, t: u32, f: usize, neutral: bool, count: &Count) -> bool {
        let Some(([d, e], new)) = flip23(self.mesh, t, f) else {
            return false;
        };
        if new.iter().any(|&v| !self.mesh.positive(v)) {
            return false;
        }
        let [x, y, z] = self.mesh.face(t, f);
        let before = count(self.mesh, Some(x), y, z);
        let after = count(self.mesh, None, d, e)
            + [x, y, z]
                .iter()
                .map(|&r| count(self.mesh, Some(r), d, e))
                .sum::<u32>();
        if after > before || (after == before && !neutral) {
            return false;
        }
        let other = code_tet(self.mesh.adj(t, f));
        self.mesh.replace(&[t, other], &new)
    }

    /// Remove edge `(u, v)` of tet `t` by the ring triangulation with the
    /// fewest crossings, when that does not raise (`neutral`) or does lower
    /// their number.
    fn remove_edge(&mut self, t: u32, u: u32, v: u32, neutral: bool, count: &Count) -> bool {
        if self.locked.contains(&pair(u, v)) {
            return false;
        }
        let mut ring = Ring::default();
        self.mesh.ring(t, u, v, &mut ring);
        if !removable(self.mesh, u, v, &ring) {
            return false;
        }
        let r = &ring.verts;
        let mesh = &*self.mesh;
        let before =
            count(mesh, None, u, v) + r.iter().map(|&x| count(mesh, Some(x), u, v)).sum::<u32>();
        if before == 0 && !neutral {
            return false;
        }
        let worth = self.polygon.solve(
            r.len(),
            |i, k, j| {
                let up = [r[i], r[k], r[j], v];
                let down = [r[k], r[i], r[j], u];
                if !mesh.positive(up) || !mesh.positive(down) {
                    return None;
                }
                Some(Worth {
                    count: count(mesh, Some(r[i]), r[k], r[j]),
                    quality: tet_sicn(mesh, up).min(tet_sicn(mesh, down)),
                })
            },
            |i, j| {
                count(mesh, None, r[i], r[j])
                    + count(mesh, Some(u), r[i], r[j])
                    + count(mesh, Some(v), r[i], r[j])
            },
        );
        let Some(worth) = worth else { return false };
        if worth.count > before || (worth.count == before && !neutral) {
            return false;
        }
        let mut new = std::mem::take(&mut self.new);
        ring_tets(u, v, r, &self.polygon.tris, &mut new);
        let ok = self.mesh.replace(&ring.tets, &new);
        self.new = new;
        ok
    }

    /// One random flip near `tets` that does not raise the crossing count.
    fn neutral_flip(&mut self, tets: &[u32], count: &Count) -> bool {
        let t = tets[self.rng.below(tets.len())];
        if t == NONE || !self.mesh.alive(t) {
            return false;
        }
        let k = self.rng.below(10);
        if k < 4 {
            self.flip_face(t, k, true, count)
        } else {
            let [i, j] = EDGE[k - 4];
            let v = self.mesh.tet(t);
            self.remove_edge(t, v[i], v[j], true, count)
        }
    }

    // --- flips with a point inside -----------------------------------------

    /// Turn a crossing edge `(u, v)` into the other diagonal `(p, q)` of the
    /// tets around it, with a new vertex on each side where the ring between
    /// `p` and `q` is too long for a plain flip. Flat and nearly flat parts of
    /// a surface, where the wrong diagonals of the Delaunay mesh sit under
    /// many long tets, need this; the new vertices lie inside (or outside)
    /// the material and never on the surface.
    ///
    /// Takes the flip that removes most crossings of `(a, b)`, if any does.
    fn assisted_flip(&mut self, a: u32, b: u32) -> Result<bool, TetraError> {
        let mut turns: Vec<Turn> = Vec::new();
        let mut ring = Ring::default();
        for c in self.crossings(a, b)? {
            match c {
                Crossing::Edge(u, v) => {
                    let t = self.mesh.edge_tet(u, v);
                    self.mesh.ring(t, u, v, &mut ring);
                    turns.extend(self.turns_in_plane(a, b, u, v, &ring));
                }
                Crossing::Face(t, f) => {
                    let n = self.mesh.adj(t, f);
                    let (d, e) = (
                        self.mesh.tet(t)[f],
                        self.mesh.tet(code_tet(n))[code_face(n)],
                    );
                    let [x, y, z] = self.mesh.face(t, f);
                    for (u, v) in [(x, y), (y, z), (z, x)] {
                        self.mesh.ring(t, u, v, &mut ring);
                        let at = |w| ring.verts.iter().position(|&r| r == w);
                        if let (true, Some(p), Some(q)) = (ring.closed, at(d), at(e)) {
                            turns.push(Turn { t, u, v, p, q });
                        }
                        turns.extend(self.turns_in_plane(a, b, u, v, &ring));
                    }
                }
            }
        }
        let mut best: Option<(i64, usize, Turned)> = None;
        for turn in turns {
            let Some(turned) = self.turn(a, b, &turn) else {
                continue;
            };
            let key = (turned.gain, turned.points.len());
            if best
                .as_ref()
                .is_none_or(|b| key.0 > b.0 || (key.0 == b.0 && key.1 < b.1))
            {
                best = Some((key.0, key.1, turned));
            }
        }
        let Some((_, _, turned)) = best else {
            return Ok(false);
        };
        for &x in &turned.points {
            self.mesh.add_vertex(x);
        }
        if !self.mesh.replace(&turned.old, &turned.new) {
            for _ in &turned.points {
                self.mesh.pop_vertex();
            }
            return Ok(false);
        }
        self.stats.inside += turned.points.len();
        self.within_limit()?;
        Ok(true)
    }

    /// The turns of `(u, v)` that stay in the plane of `(a, b)` and
    /// `(u, v)`: to the ring vertices nearest that plane on either side, and
    /// to all that lie in it up to rounding.
    fn turns_in_plane(&self, a: u32, b: u32, u: u32, v: u32, ring: &Ring) -> Vec<Turn> {
        if !ring.closed || self.locked.contains(&pair(u, v)) {
            return Vec::new();
        }
        let at = |w: u32| xyz(self.mesh.p(w));
        let (o, axis) = (at(u), sub(at(v), at(u)));
        let n = unit(cross(sub(at(b), at(a)), axis));
        // In-plane direction across the edge, towards b.
        let m = unit(cross(axis, n));
        let m = if dot(m, sub(at(b), o)) < 0.0 {
            [-m[0], -m[1], -m[2]]
        } else {
            m
        };
        // Tangent of the angle to the plane, per side.
        let mut near = [Vec::new(), Vec::new()];
        for (i, &w) in ring.verts.iter().enumerate() {
            let d = sub(at(w), o);
            let (across, off) = (dot(d, m), dot(d, n).abs());
            near[usize::from(across > 0.0)].push((off / across.abs(), i));
        }
        let mut turns = Vec::new();
        for side in &mut near {
            let low = side.iter().map(|x| x.0).fold(f64::INFINITY, f64::min);
            side.retain(|x| x.0 <= low.max(1e-7));
        }
        for &(_, p) in near[0].iter().take(4) {
            for &(_, q) in near[1].iter().take(4) {
                turns.push(Turn {
                    t: ring.tets[0],
                    u,
                    v,
                    p,
                    q,
                });
            }
        }
        turns
    }

    /// Work out a turn. `None` when it is not valid or gains nothing.
    fn turn(&self, a: u32, b: u32, turn: &Turn) -> Option<Turned> {
        let &Turn { t, u, v, p, q } = turn;
        if self.locked.contains(&pair(u, v)) {
            return None;
        }
        let mut ring = Ring::default();
        self.mesh.ring(t, u, v, &mut ring);
        if !ring.closed
            || ring.tets.iter().any(|&t| {
                let c = self.mesh.tet(t);
                (0..4).any(|f| c[f] != u && c[f] != v && self.mesh.mark(t, f) != NONE)
            })
        {
            return None;
        }
        let r = &ring.verts;
        let n = r.len();
        let (vp, vq) = (r[p], r[q]);
        let count =
            |m: &Mesh, r: Option<u32>, x: u32, y: u32| i64::from(crossed_by(m, a, b, r, x, y));
        let before = count(self.mesh, None, u, v)
            + r.iter()
                .map(|&x| count(self.mesh, Some(x), u, v))
                .sum::<i64>();
        let mut after = count(self.mesh, None, vp, vq)
            + count(self.mesh, Some(u), vp, vq)
            + count(self.mesh, Some(v), vp, vq);
        let mut out = Turned {
            gain: 0,
            points: Vec::new(),
            old: ring.tets.clone(),
            new: Vec::new(),
        };
        let first = self.mesh.pos.len() as u32;
        for (from, to) in [(p, q), (q, p)] {
            let steps = (to + n - from) % n;
            let (s, e) = (r[from], r[to]);
            // Faces a vertex on this side must see.
            let mut faces = vec![[v, s, e], [s, u, e]];
            let apex = match steps {
                0 | 1 => return None,
                2 => r[(from + 1) % n],
                _ => {
                    for k in 0..steps {
                        let (x, y) = (r[(from + k) % n], r[(from + k + 1) % n]);
                        faces.push([v, y, x]);
                        faces.push([u, x, y]);
                    }
                    let x = self.place_apex(&faces, u, v, s, e)?;
                    out.points.push(x);
                    first + out.points.len() as u32 - 1
                }
            };
            let px = if apex >= first {
                out.points[(apex - first) as usize]
            } else {
                self.mesh.p(apex)
            };
            for &[x, y, z] in &faces {
                let (x3, y3, z3) = (self.mesh.p(x), self.mesh.p(y), self.mesh.p(z));
                if orient(x3, y3, z3, px) <= 0.0 {
                    return None;
                }
                out.new.push([x, y, z, apex]);
            }
            if apex >= first {
                // Crossings of the faces at the new vertex.
                let (pa, pb) = (self.mesh.p(a), self.mesh.p(b));
                let mut edges = vec![(s, e)];
                for k in 0..=steps {
                    let w = r[(from + k) % n];
                    edges.push((u, w));
                    edges.push((v, w));
                }
                for (x, y) in edges {
                    if ![x, y].iter().any(|w| *w == a || *w == b)
                        && segment_triangle(pa, pb, [px, self.mesh.p(x), self.mesh.p(y)])
                            == Hit::Inside
                    {
                        after += 1;
                    }
                }
            } else {
                after += count(self.mesh, Some(apex), s, e);
            }
        }
        out.gain = before - after;
        (out.gain > 0).then_some(out)
    }

    /// A place that sees all `faces`, near where `(u, v)` and `(p, q)` pass
    /// each other.
    fn place_apex(&self, faces: &[[u32; 3]], u: u32, v: u32, p: u32, q: u32) -> Option<Point3> {
        let at = |w: u32| xyz(self.mesh.p(w));
        let (o, d) = (at(u), sub(at(v), at(u)));
        let e = sub(at(q), at(p));
        let n = cross(d, e);
        let s = dot(cross(sub(at(p), o), e), n) / norm2(n);
        let foot = axpy(o, s.clamp(0.1, 0.9), d);
        let corners: Vec<[V3; 3]> = faces.iter().map(|f| f.map(at)).collect();
        let mut middle = [0.0; 3];
        for c in corners.iter().flatten() {
            middle = add(middle, *c);
        }
        let middle = scale(middle, 1.0 / (3.0 * corners.len() as f64));
        // Close enough to the edge everything on this side is visible; the
        // far corners may be those of the outer tet, so go close in steps.
        let mut best = (f64::NEG_INFINITY, foot, 1.0);
        let mut w = 0.5;
        for _ in 0..12 {
            let x = axpy(foot, w, sub(middle, foot));
            let quality = worst_at(&corners, x, best.0);
            if quality > best.0 {
                best = (quality, x, w);
            }
            w *= 0.25;
        }
        let reach = best.2 * norm(sub(middle, foot));
        let (x, quality) = climb(&corners, best.1, reach, 12);
        (quality > 0.0).then(|| point(x))
    }

    // --- helper points ---------------------------------------------------

    /// Insert `x`, near tet `hint`.
    fn insert(&mut self, x: Point3, hint: u32) -> Result<u32, Reject> {
        let locked = &self.locked;
        insert_point(
            self.mesh,
            &mut self.cavity,
            x,
            hint,
            &mut self.rng,
            &|u, v| locked.contains(&pair(u, v)),
        )
    }

    fn count_helper(&mut self, x: u32) -> Result<(), TetraError> {
        self.helpers.push(x);
        self.stats.helpers += 1;
        self.within_limit()
    }

    fn within_limit(&self) -> Result<(), TetraError> {
        if self.stats.helpers + self.stats.inside > self.limit {
            return Err(TetraError::WorkLimit {
                what: "boundary recovery points",
                limit: self.limit,
            });
        }
        Ok(())
    }

    /// Put a point on the missing edge `(a, b)`, at the crossing nearest its
    /// middle.
    fn cut_edge(&mut self, a: u32, b: u32) -> Result<u32, TetraError> {
        let (pa, pb) = (xyz(self.mesh.p(a)), xyz(self.mesh.p(b)));
        let d = sub(pb, pa);
        let mut at: Vec<(f64, u32)> = Vec::new();
        for c in self.crossings(a, b)? {
            let (t, s) = match c {
                Crossing::Face(t, f) => {
                    let [x, y, z] = self.mesh.face(t, f).map(|v| xyz(self.mesh.p(v)));
                    let (o, q) = (volume6(x, y, z, pa), volume6(x, y, z, pb));
                    (t, o / (o - q))
                }
                Crossing::Edge(u, v) => {
                    let (pu, pv) = (xyz(self.mesh.p(u)), xyz(self.mesh.p(v)));
                    let e = sub(pv, pu);
                    let n = cross(d, e);
                    let s = dot(cross(sub(pu, pa), e), n) / norm2(n);
                    (self.mesh.edge_tet(u, v), s)
                }
            };
            if s > 0.0 && s < 1.0 {
                at.push((s, t));
            }
        }
        let first = at.first().map_or_else(|| self.mesh.vertex_tet(a), |x| x.1);
        // Nearest the middle first; a stable order for ties.
        for i in 1..at.len() {
            let mut j = i;
            while j > 0 && (at[j].0 - 0.5).abs() < (at[j - 1].0 - 0.5).abs() {
                at.swap(j, j - 1);
                j -= 1;
            }
        }
        at.push((0.5, first));
        for (s, t) in at {
            if let Ok(x) = self.insert(point(axpy(pa, s, d)), t) {
                self.count_helper(x)?;
                return Ok(x);
            }
        }
        Err(TetraError::EdgeNotRecovered {
            triangle: self.owner(a, b),
            edge: [a, b],
        })
    }

    // --- faces -----------------------------------------------------------

    fn recover_faces(&mut self) -> Result<(), TetraError> {
        let mut missing: Vec<u32> = (0..self.parts.len() as u32).collect();
        let mut first = true;
        loop {
            loop {
                let before = missing.len();
                let mut left = Vec::new();
                for id in missing {
                    if self.parts[id as usize].alive && !self.face_by_flips(id, !first)? {
                        left.push(id);
                    }
                }
                missing = left;
                if first {
                    self.stats.missing_triangles = missing.len();
                    first = false;
                    if !missing.is_empty() {
                        continue;
                    }
                }
                if missing.is_empty() {
                    return Ok(());
                }
                if missing.len() == before {
                    break;
                }
            }
            let id = missing.remove(0);
            let known = self.parts.len();
            self.cut_face(id)?;
            missing.extend(known as u32..self.parts.len() as u32);
        }
    }

    /// Make part `id` a face, by flips when `flips` is set.
    fn face_by_flips(&mut self, id: u32, flips: bool) -> Result<bool, TetraError> {
        let [a, b, c] = self.parts[id as usize].v;
        let mut trials = 0;
        loop {
            if let Some((t, f)) = self.mesh.find_face(a, b, c) {
                self.mesh.set_mark(t, f, id);
                return Ok(true);
            }
            if !flips {
                return Ok(false);
            }
            let crossing = self.edges_through(id)?;
            if crossing.is_empty() {
                return Ok(false);
            }
            let corners = [a, b, c].map(|v| self.mesh.p(v));
            let count = move |m: &Mesh, r: Option<u32>, p: u32, q: u32| {
                u32::from(
                    r.is_none()
                        && ![p, q].iter().any(|x| [a, b, c].contains(x))
                        && segment_triangle(m.p(p), m.p(q), corners) != Hit::None,
                )
            };
            let mut moved = false;
            for &(p, q) in &crossing {
                let t = self.mesh.edge_tet(p, q);
                if t != NONE && self.remove_edge(t, p, q, false, &count) {
                    moved = true;
                    break;
                }
            }
            if moved {
                continue;
            }
            let mut tets = Vec::new();
            let mut ring = Ring::default();
            for &(p, q) in &crossing {
                let t = self.mesh.edge_tet(p, q);
                self.mesh.ring(t, p, q, &mut ring);
                tets.extend_from_slice(&ring.tets);
            }
            loop {
                trials += 1;
                if trials > TRIALS {
                    return Ok(false);
                }
                if self.neutral_flip(&tets, &count) {
                    break;
                }
            }
        }
    }

    /// Mesh edges through the inside of part `id`, whose own edges are all in
    /// the mesh.
    fn edges_through(&mut self, id: u32) -> Result<Vec<(u32, u32)>, TetraError> {
        let Part { v, orig, .. } = self.parts[id as usize];
        let corners = v.map(|x| self.mesh.p(x));
        let mut out = Vec::new();
        let mut known: DetHashSet<(u32, u32)> = DetHashSet::default();
        let mut done: DetHashSet<u32> = DetHashSet::default();
        let mut ring = Ring::default();
        let mut queue = Vec::new();
        for k in 0..3 {
            let t = self.mesh.edge_tet(v[k], v[(k + 1) % 3]);
            if t != NONE {
                self.mesh.ring(t, v[k], v[(k + 1) % 3], &mut ring);
                queue.extend_from_slice(&ring.tets);
            }
        }
        let mut i = 0;
        while i < queue.len() {
            let t = queue[i];
            i += 1;
            if !done.insert(t) {
                continue;
            }
            let c = self.mesh.tet(t);
            for [i, j] in EDGE {
                let (p, q) = (c[i], c[j]);
                if v.contains(&p) || v.contains(&q) || known.contains(&pair(p, q)) {
                    continue;
                }
                match segment_triangle(self.mesh.p(p), self.mesh.p(q), corners) {
                    Hit::None => {}
                    Hit::Inside => {
                        if self.locked.contains(&pair(p, q)) {
                            return Err(TetraError::SelfIntersection {
                                first: orig,
                                second: self.owner(p, q),
                            });
                        }
                        known.insert(pair(p, q));
                        out.push((p, q));
                        self.mesh.ring(t, p, q, &mut ring);
                        queue.extend_from_slice(&ring.tets);
                    }
                    Hit::Edge(_) | Hit::Corner(_) => {
                        // Its own edges are in the mesh, so nothing crosses
                        // them unless the surface touches itself.
                        return Err(TetraError::SelfIntersection {
                            first: orig,
                            second: self.owner(p, q),
                        });
                    }
                }
            }
        }
        Ok(out)
    }

    /// Put a point in the missing part `id` where an edge pierces it, as far
    /// from the part's own edges as possible.
    fn cut_face(&mut self, id: u32) -> Result<(), TetraError> {
        let Part { v, orig, .. } = self.parts[id as usize];
        let [a, b, c] = v.map(|x| xyz(self.mesh.p(x)));
        let n = cross(sub(b, a), sub(c, a));
        let mut at = Vec::new();
        for (p, q) in self.edges_through(id)? {
            let (pp, pq) = (xyz(self.mesh.p(p)), xyz(self.mesh.p(q)));
            let (o, r) = (volume6(a, b, c, pp), volume6(a, b, c, pq));
            let x = axpy(pp, o / (o - r), sub(pq, pp));
            // Smallest barycentric coordinate.
            let area = |s, t| dot(cross(sub(s, x), sub(t, x)), n);
            let low = area(a, b).min(area(b, c)).min(area(c, a)) / norm2(n);
            at.push((low, x, p, q));
        }
        for i in 1..at.len() {
            let mut j = i;
            while j > 0 && at[j].0 > at[j - 1].0 {
                at.swap(j, j - 1);
                j -= 1;
            }
        }
        for (_, x, p, q) in at {
            let hint = self.mesh.edge_tet(p, q);
            let Ok(x) = self.insert(point(x), hint) else {
                continue;
            };
            self.count_helper(x)?;
            self.parts[id as usize].alive = false;
            for k in 0..3 {
                self.add_part([v[k], v[(k + 1) % 3], x], orig);
            }
            return self.recover_edges(v.iter().map(|&w| pair(w, x)).collect());
        }
        Err(TetraError::TriangleNotRecovered { triangle: orig })
    }
}

/// Crossings of a mesh entity with the wanted edge or triangle: the edge
/// `(p, q)` when the second argument is `None`, else the triangle with it.
type Count<'c> = dyn Fn(&Mesh, Option<u32>, u32, u32) -> u32 + 'c;

/// Does triangle `(r, p, q)` or edge `(p, q)` cross segment `(a, b)`?
fn crossed_by(m: &Mesh, a: u32, b: u32, r: Option<u32>, p: u32, q: u32) -> u32 {
    if p == a || p == b || q == a || q == b {
        return 0;
    }
    let (pa, pb) = (m.p(a), m.p(b));
    match r {
        None => u32::from(segments_cross(pa, pb, m.p(p), m.p(q))),
        Some(r) if r == a || r == b => 0,
        Some(r) => u32::from(segment_triangle(pa, pb, [m.p(r), m.p(p), m.p(q)]) == Hit::Inside),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp)]
    use super::*;

    #[test]
    fn segment_and_triangle_cases() {
        let t = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(4.0, 0.0, 0.0),
            Point3::new(0.0, 4.0, 0.0),
        ];
        let through =
            |x: f64, y: f64| segment_triangle(Point3::new(x, y, -1.0), Point3::new(x, y, 1.0), t);
        assert_eq!(through(1.0, 1.0), Hit::Inside);
        assert_eq!(through(5.0, 1.0), Hit::None);
        assert_eq!(through(1.0, 0.0), Hit::Edge(0));
        assert_eq!(through(2.0, 2.0), Hit::Edge(1));
        assert_eq!(through(0.0, 1.0), Hit::Edge(2));
        assert_eq!(through(0.0, 0.0), Hit::Corner(0));
        assert_eq!(through(4.0, 0.0), Hit::Corner(1));
        assert_eq!(through(0.0, 4.0), Hit::Corner(2));
        let above = segment_triangle(Point3::new(1.0, 1.0, 1.0), Point3::new(1.0, 1.0, 2.0), t);
        assert_eq!(above, Hit::None);
    }

    #[test]
    fn coplanar_segments_cross_only_properly() {
        let p = |x: f64, y: f64| Point3::new(x, y, 3.0 * x - y);
        assert!(segments_cross(
            p(0.0, 0.0),
            p(2.0, 2.0),
            p(0.0, 2.0),
            p(2.0, 0.0)
        ));
        assert!(!segments_cross(
            p(0.0, 0.0),
            p(1.0, 1.0),
            p(0.0, 4.0),
            p(4.0, 0.0)
        ));
        assert!(!segments_cross(
            p(0.0, 0.0),
            p(2.0, 2.0),
            p(1.0, 1.0),
            p(2.0, 0.0)
        ));
    }
}
