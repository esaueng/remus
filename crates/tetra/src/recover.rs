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
//!    Where these are stuck, a flip with new vertices beside the surface
//!    often works (`crate::turn`).
//! 2. **Helper points.** What still crosses is cut at the crossing. A cut
//!    edge or triangle is recovered in parts; each cut removes a crossing, so
//!    this ends (H. Si and K. Gärtner, "3D boundary recovery by constrained
//!    Delaunay tetrahedralization", IJNME 85, 2011, bound the number of such
//!    points). Edges come first; then `crate::facet` finds the triangles.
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
use remus_math::vec::Point3;

use crate::error::TetraError;
use crate::exact::{Hit, segment_triangle, segments_cross};
use crate::flip::{Polygon, Worth, flip23, removable, ring_tets};
use crate::geom::{Rng, add, axpy, cross, dot, norm2, point, scale, sub, volume6, xyz};
use crate::insert::{Cavity, Reject, insert_into, insert_point};
use crate::mesh::{EDGE, Mesh, NONE, Ring, code_tet, pair, triple};
use crate::quality::tet_sicn;

/// A surface face of the recovered mesh: an input triangle or a part of it.
#[derive(Debug, Clone, Copy)]
pub struct Part {
    pub v: [u32; 3],
    /// Index of the input triangle.
    pub orig: u32,
}

/// Something that crosses a missing segment.
#[derive(Debug, Clone, Copy)]
pub enum Crossing {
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

pub struct Recovery<'a> {
    pub mesh: &'a mut Mesh,
    pub triangles: &'a [[u32; 3]],
    /// Surface faces of the mesh, by mark.
    pub parts: Vec<Part>,
    /// Directed side, or part of a side, to the input triangle that has it.
    pub sides: DetHashMap<(u32, u32), u32>,
    /// The input edge a helper point lies on.
    pub chain: DetHashMap<u32, (u32, u32)>,
    /// Input edges with helper points on them.
    cut: DetHashSet<(u32, u32)>,
    /// Surface edges that are in the mesh and must stay.
    pub locked: DetHashSet<(u32, u32)>,
    /// Points added on the surface, in order.
    pub helpers: Vec<u32>,
    pub stats: RecoveryStats,
    rng: Rng,
    limit: usize,
    cavity: Cavity,
    pub polygon: Polygon,
    new: Vec<[u32; 4]>,
}

/// Neutral flips tried around one missing entity before a helper point.
pub const TRIALS: usize = 60;

/// Helper points on one input edge or triangle before the attempt ends, and
/// flips with new points before they are used. Far more than any sensible
/// surface needs; rounding is in charge by then.
pub const CUTS: usize = 200;

impl<'a> Recovery<'a> {
    pub fn new(mesh: &'a mut Mesh, triangles: &'a [[u32; 3]], seed: u64, limit: usize) -> Self {
        let mut sides = DetHashMap::default();
        for (i, v) in triangles.iter().enumerate() {
            for k in 0..3 {
                sides.insert((v[k], v[(k + 1) % 3]), i as u32);
            }
        }
        Self {
            mesh,
            triangles,
            parts: Vec::with_capacity(triangles.len()),
            sides,
            chain: DetHashMap::default(),
            cut: DetHashSet::default(),
            locked: DetHashSet::default(),
            helpers: Vec::new(),
            stats: RecoveryStats::default(),
            rng: Rng::new(seed),
            limit,
            cavity: Cavity::default(),
            polygon: Polygon::default(),
            new: Vec::new(),
        }
    }

    /// Input triangle at a surface edge, for messages.
    pub fn owner(&self, a: u32, b: u32) -> u32 {
        let known = self.sides.get(&(a, b)).or_else(|| self.sides.get(&(b, a)));
        known.copied().unwrap_or(0)
    }

    /// Mesh edge `(p, q)` runs along an input edge past a helper point on it,
    /// at a distance set by rounding alone. No triangulation of the triangles
    /// there can have such an edge.
    pub fn skips(&self, p: u32, q: u32) -> bool {
        let whole = match (self.chain.get(&p), self.chain.get(&q)) {
            (None, None) => return self.cut.contains(&pair(p, q)),
            (Some(&e), Some(&f)) if e == f => e,
            (Some(&e), None) if e.0 == q || e.1 == q => e,
            (None, Some(&e)) if e.0 == p || e.1 == p => e,
            _ => return false,
        };
        whole.0 != whole.1 && !self.sides.contains_key(&(p, q))
    }

    /// Remove the edges at `helpers` that skip a helper point. Returns whether
    /// one is gone.
    pub fn clear_skips(&mut self, helpers: &[u32]) -> Result<bool, TetraError> {
        let mut any = false;
        let mut star = Vec::new();
        let mut ring = Ring::default();
        for &p in helpers {
            let Some(whole) = self.chain.get(&p) else {
                continue;
            };
            self.mesh.star(p, &mut star);
            let mut ends: Vec<(u32, u32)> = vec![*whole];
            for &t in &star {
                for q in self.mesh.tet(t) {
                    if q != p && !ends.contains(&(p, q)) && self.skips(p, q) {
                        ends.push((p, q));
                    }
                }
            }
            for (p, q) in ends {
                let t = self.mesh.edge_tet(p, q);
                if t == NONE {
                    continue;
                }
                if self.remove_edge(t, p, q, false, &|_, _, _, _| 0) {
                    any = true;
                    continue;
                }
                // A point beside the edge takes its place.
                self.mesh.ring(t, p, q, &mut ring);
                let at = |v: u32| xyz(self.mesh.p(v));
                let m = scale(add(at(p), at(q)), 0.5);
                let r = &ring.verts;
                let sides = (0..r.len()).map(|i| {
                    let w = add(at(r[i]), at(r[(i + 1) % r.len()]));
                    sub(scale(w, 0.5), m)
                });
                let places: Vec<Point3> = sides
                    .flat_map(|d| [0.5, 0.2, 0.05].map(|s| point(axpy(m, s, d))))
                    .collect();
                for x in places {
                    if self.insert_across(x, &ring.tets).is_ok() {
                        any = true;
                        self.stats.inside += 1;
                        self.within_limit()?;
                        break;
                    }
                }
            }
        }
        Ok(any)
    }

    /// The input edge that side `(a, b)` is part of.
    fn input_edge(&self, a: u32, b: u32) -> (u32, u32) {
        let known = [a, b].iter().find_map(|v| self.chain.get(v));
        known.copied().unwrap_or((a, b))
    }

    /// Recover everything.
    pub fn run(&mut self) -> Result<(), TetraError> {
        let mut present: DetHashSet<(u32, u32)> = DetHashSet::default();
        for t in 0..self.mesh.slots() as u32 {
            if self.mesh.alive(t) {
                let v = self.mesh.tet(t);
                for [i, j] in EDGE {
                    if self.sides.contains_key(&(v[i], v[j])) {
                        present.insert(pair(v[i], v[j]));
                    }
                }
            }
        }
        let mut missing = Vec::new();
        for v in self.triangles {
            for k in 0..3 {
                let (a, b) = (v[k], v[(k + 1) % 3]);
                if a < b && !present.contains(&(a, b)) {
                    missing.push((a, b));
                }
            }
        }
        self.locked = present;
        self.stats.missing_edges = missing.len();
        self.recover_sides(missing)?;
        self.recover_facets()
    }

    // --- edges -----------------------------------------------------------

    fn recover_sides(&mut self, mut missing: Vec<(u32, u32)>) -> Result<(), TetraError> {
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
        // Assisted flips and cuts so far, by input edge.
        let mut tries: DetHashMap<(u32, u32), (usize, usize)> = DetHashMap::default();
        while let Some((a, b)) = missing.pop() {
            let whole = self.input_edge(a, b);
            while !self.edge_by_flips(a, b, TRIALS)? {
                let (flips, cuts) = tries.entry(whole).or_default();
                *flips += 1;
                if *flips > CUTS || !self.assisted_flip(a, b)? {
                    *cuts += 1;
                    if *cuts > CUTS {
                        return Err(TetraError::EdgeNotRecovered {
                            triangle: self.owner(a, b),
                            edge: whole.into(),
                        });
                    }
                    let x = self.cut_edge(a, b)?;
                    self.chain.insert(x, whole);
                    self.cut.insert(pair(whole.0, whole.1));
                    for (p, q) in [(a, b), (b, a)] {
                        if let Some(orig) = self.sides.remove(&(p, q)) {
                            self.sides.insert((p, x), orig);
                            self.sides.insert((x, q), orig);
                        }
                    }
                    missing.extend([pair(a, x), pair(x, b)]);
                    break;
                }
            }
        }
        Ok(())
    }

    pub fn edge_by_flips(&mut self, a: u32, b: u32, limit: usize) -> Result<bool, TetraError> {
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
            // Every round looks at every crossing again.
            trials += crossings.len() / 20;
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
    pub fn crossings(&mut self, a: u32, b: u32) -> Result<Vec<Crossing>, TetraError> {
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
        if self.skips(d, e) {
            return false;
        }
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
    pub fn remove_edge(&mut self, t: u32, u: u32, v: u32, neutral: bool, count: &Count) -> bool {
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
        let mut polygon = std::mem::take(&mut self.polygon);
        // An edge that skips a helper point has to go, whatever else.
        let skip = |p, q| 1000 * u32::from(self.skips(p, q));
        let before = skip(u, v)
            + count(mesh, None, u, v)
            + r.iter().map(|&x| count(mesh, Some(x), u, v)).sum::<u32>();
        if before == 0 && !neutral {
            self.polygon = polygon;
            return false;
        }
        let worth = polygon.solve(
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
                skip(r[i], r[j])
                    + count(mesh, None, r[i], r[j])
                    + count(mesh, Some(u), r[i], r[j])
                    + count(mesh, Some(v), r[i], r[j])
            },
        );
        self.polygon = polygon;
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
    pub fn neutral_flip(&mut self, tets: &[u32], count: &Count) -> bool {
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

    // --- helper points ---------------------------------------------------

    /// Insert `x`, which lies on the edge or face the tets of `core` share up
    /// to rounding, so that this edge or face is gone.
    pub fn insert_across(&mut self, x: Point3, core: &[u32]) -> Result<u32, Reject> {
        let locked = &self.locked;
        let fixed = |u, v| locked.contains(&pair(u, v));
        insert_into(self.mesh, &mut self.cavity, x, core, &fixed)
    }

    /// The same if possible, else insert `x` where it is.
    fn insert(&mut self, x: Point3, core: &[u32]) -> Result<u32, Reject> {
        self.insert_across(x, core).or_else(|_| {
            let locked = &self.locked;
            let fixed = |u, v| locked.contains(&pair(u, v));
            let (mesh, cavity) = (&mut *self.mesh, &mut self.cavity);
            insert_point(mesh, cavity, x, core[0], &mut self.rng, &fixed)
        })
    }

    pub fn count_helper(&mut self, x: u32) -> Result<(), TetraError> {
        self.helpers.push(x);
        self.stats.helpers += 1;
        self.within_limit()
    }

    pub fn within_limit(&self) -> Result<(), TetraError> {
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
    pub fn cut_edge(&mut self, a: u32, b: u32) -> Result<u32, TetraError> {
        let (pa, pb) = (xyz(self.mesh.p(a)), xyz(self.mesh.p(b)));
        let d = sub(pb, pa);
        let mut at: Vec<(f64, Vec<u32>)> = Vec::new();
        let mut ring = Ring::default();
        for c in self.crossings(a, b)? {
            let (core, s) = match c {
                Crossing::Face(t, f) => {
                    let [x, y, z] = self.mesh.face(t, f).map(|v| xyz(self.mesh.p(v)));
                    let (o, q) = (volume6(x, y, z, pa), volume6(x, y, z, pb));
                    (vec![t, code_tet(self.mesh.adj(t, f))], o / (o - q))
                }
                Crossing::Edge(u, v) => {
                    let (pu, pv) = (xyz(self.mesh.p(u)), xyz(self.mesh.p(v)));
                    let e = sub(pv, pu);
                    let n = cross(d, e);
                    let s = dot(cross(sub(pu, pa), e), n) / norm2(n);
                    let t = self.mesh.edge_tet(u, v);
                    self.mesh.ring(t, u, v, &mut ring);
                    (ring.tets.clone(), s)
                }
            };
            if s > 0.0 && s < 1.0 {
                at.push((s, core));
            }
        }
        let near = at
            .first()
            .map_or_else(|| self.mesh.vertex_tet(a), |x| x.1[0]);
        // Nearest the middle first; a stable order for ties.
        for i in 1..at.len() {
            let mut j = i;
            while j > 0 && (at[j].0 - 0.5).abs() < (at[j - 1].0 - 0.5).abs() {
                at.swap(j, j - 1);
                j -= 1;
            }
        }
        // A cut close to an end would leave an edge too short to cut again.
        let ends = at.iter().position(|x| (x.0 - 0.5).abs() > 0.499);
        at.insert(ends.unwrap_or(at.len()), (0.5, vec![near]));
        for (s, core) in at {
            if let Ok(x) = self.insert(point(axpy(pa, s, d)), &core) {
                self.count_helper(x)?;
                return Ok(x);
            }
        }
        Err(TetraError::EdgeNotRecovered {
            triangle: self.owner(a, b),
            edge: self.input_edge(a, b).into(),
        })
    }
}

/// Crossings of a mesh entity with the wanted edge or triangle: the edge
/// `(p, q)` when the second argument is `None`, else the triangle with it.
pub type Count<'c> = dyn Fn(&Mesh, Option<u32>, u32, u32) -> u32 + 'c;

/// Does triangle `(r, p, q)` or edge `(p, q)` cross segment `(a, b)`?
pub fn crossed_by(m: &Mesh, a: u32, b: u32, r: Option<u32>, p: u32, q: u32) -> u32 {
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
