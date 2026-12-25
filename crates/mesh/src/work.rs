//! The editable surface mesh and its local operations.
//!
//! Every operation keeps the mesh a closed two-manifold, keeps every node on
//! exact geometry and keeps the face tags. An operation that would turn a
//! triangle over, or away from the exact normals, is refused.

use remus_math::det_hash::DetLookupHashMap;
use remus_math::vec::{Point3, Vec3};
use smallvec::SmallVec;

use crate::carrier::{FaceCarrier, distance};
use crate::seed::{Chain, Seed};
use crate::size::SizeField;

/// A metric length above this gets a new node in the middle.
pub const LONG: f64 = std::f64::consts::SQRT_2;
/// A metric length below this loses a node.
pub const SHORT: f64 = std::f64::consts::FRAC_1_SQRT_2;

/// A move smaller than this part of the wanted size does not make the
/// neighbours worth smoothing again.
const SETTLED: f64 = 0.004;

/// What a node is allowed to do.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Kind {
    /// Stays where it is.
    Fixed,
    /// Slides along a chain, at arc length `s`.
    Curve {
        /// Chain index.
        chain: u32,
        /// Arc length on the chain's edge.
        s: f64,
    },
    /// Slides on its face.
    Face,
    /// Removed.
    Dead,
}

/// How a node lies on one of its faces.
#[derive(Debug, Clone, Copy)]
pub struct Side {
    /// Face index.
    pub tag: u32,
    /// Surface parameters.
    pub uv: (f64, f64),
    /// Outward normal, where the surface has one.
    pub normal: Option<Vec3>,
}

/// All faces a node lies on.
pub type Sides = SmallVec<[Side; 2]>;

const DEAD: [u32; 3] = [u32::MAX; 3];

/// The mesh being edited.
#[derive(Debug)]
pub struct Work<'a> {
    /// Exact surfaces.
    pub faces: Vec<FaceCarrier<'a>>,
    /// Edges between faces.
    pub chains: Vec<Chain>,
    /// Node positions.
    pub pos: Vec<Point3>,
    /// Node freedom.
    pub kind: Vec<Kind>,
    /// Node faces.
    pub sides: Vec<Sides>,
    /// Wanted edge length at each node.
    pub size: Vec<f64>,
    /// Triangles; removed ones hold `u32::MAX`.
    pub tris: Vec<[u32; 3]>,
    /// Face per triangle.
    pub tags: Vec<u32>,
    /// Triangles around each node.
    ring: Vec<SmallVec<[u32; 8]>>,
    /// Chain per edge between two faces.
    features: DetLookupHashMap<(u32, u32), u32>,
    /// The size field in force.
    pub field: SizeField,
    live: usize,
    /// Quality per triangle, `NAN` when it has to be measured again.
    known: Vec<f64>,
    /// Triangles changed since the last swaps, and whether each is listed.
    changed: Vec<u32>,
    listed: Vec<bool>,
    /// Nodes whose surroundings changed since they were last smoothed.
    restless: Vec<bool>,
}

const fn key(a: u32, b: u32) -> (u32, u32) {
    if a < b { (a, b) } else { (b, a) }
}

/// Shape quality of a triangle: 1 for an equilateral one, 0 for a flat one.
#[must_use]
pub fn shape(a: Point3, b: Point3, c: Point3) -> f64 {
    let (u, v, w) = (b - a, c - a, c - b);
    let sum = u.dot(u) + v.dot(v) + w.dot(w);
    if sum > 0.0 {
        2.0 * 3.0_f64.sqrt() * u.cross(v).length() / sum
    } else {
        0.0
    }
}

impl<'a> Work<'a> {
    /// Take over a starting triangulation. Returns the face index of a node
    /// that could not be placed on its surface.
    ///
    /// # Errors
    /// Returns the face for which projection failed.
    pub fn new(seed: Seed<'a>, field: SizeField) -> Result<Self, u32> {
        let n = seed.positions.len();
        let triangles = seed.triangles.len();
        let mut work = Self {
            faces: seed.faces,
            chains: seed.chains,
            pos: seed.positions,
            kind: vec![Kind::Face; n],
            sides: vec![Sides::new(); n],
            size: vec![0.0; n],
            live: seed.triangles.len(),
            tris: seed.triangles,
            tags: seed.tags,
            ring: vec![SmallVec::new(); n],
            features: DetLookupHashMap::default(),
            field,
            known: vec![f64::NAN; triangles],
            changed: (0..triangles as u32).collect(),
            listed: vec![true; triangles],
            restless: vec![true; n],
        };
        for (t, tri) in work.tris.iter().enumerate() {
            for &v in tri {
                work.ring[v as usize].push(t as u32);
            }
        }
        for (v, &fixed) in seed.fixed.iter().enumerate() {
            if fixed {
                work.kind[v] = Kind::Fixed;
            }
        }
        for (c, chain) in work.chains.iter().enumerate() {
            for w in chain.nodes.windows(2) {
                work.features.insert(key(w[0], w[1]), c as u32);
            }
            for i in 1..chain.nodes.len() - 1 {
                let v = chain.nodes[i] as usize;
                work.kind[v] = Kind::Curve {
                    chain: c as u32,
                    s: chain.s[i],
                };
                work.pos[v] = chain.carrier.at(chain.s[i]);
            }
        }
        for v in 0..n {
            if work.ring[v].is_empty() {
                // Drawn together with a neighbour on a tiny edge.
                work.kind[v] = Kind::Dead;
                continue;
            }
            let mut tags: SmallVec<[u32; 4]> = SmallVec::new();
            for &t in &work.ring[v] {
                let tag = work.tags[t as usize];
                if !tags.contains(&tag) {
                    tags.push(tag);
                }
            }
            for &tag in &tags {
                let foot = work.faces[tag as usize]
                    .project(work.pos[v], None)
                    .ok_or(tag)?;
                work.sides[v].push(Side {
                    tag,
                    uv: foot.uv,
                    normal: foot.normal,
                });
                if work.kind[v] == Kind::Face {
                    work.pos[v] = foot.point;
                }
            }
            work.size[v] = work.field.at(work.pos[v]);
        }
        work.orient();
        Ok(work)
    }

    /// Make the exact normals point out of the solid, which is the side the
    /// closed starting triangulation faces.
    fn orient(&mut self) {
        let mut facing = vec![0.0_f64; self.faces.len()];
        for (tri, &tag) in self.tris.iter().zip(&self.tags) {
            let [a, b, c] = tri.map(|v| self.pos[v as usize]);
            let cross = (b - a).cross(c - a);
            for v in tri {
                for side in &self.sides[*v as usize] {
                    if side.tag == tag {
                        facing[tag as usize] += side.normal.map_or(0.0, |n| n.dot(cross));
                    }
                }
            }
        }
        for (face, &f) in self.faces.iter_mut().zip(&facing) {
            if f < 0.0 {
                face.turn_over();
            }
        }
        for sides in &mut self.sides {
            for side in sides {
                if facing[side.tag as usize] < 0.0 {
                    side.normal = side.normal.map(|n| -n);
                }
            }
        }
    }

    /// Move a node that lies on several faces onto all of their surfaces at
    /// once, starting from the exact edge or vertex. Imported edges and
    /// vertices are only within tolerance of their surfaces.
    pub fn settle(&mut self, v: u32) {
        let sides = self.sides[v as usize].clone();
        let from = self.pos[v as usize];
        let tags: SmallVec<[(u32, (f64, f64)); 4]> = sides.iter().map(|s| (s.tag, s.uv)).collect();
        let p = settle_point(&self.faces, &tags, from, 1e-3 * self.size[v as usize]);
        self.pos[v as usize] = p;
        for i in 0..sides.len() {
            if let Some((side, _)) = self.side(sides[i].tag, p, v) {
                self.sides[v as usize][i] = side;
            }
        }
        self.moved(v, false);
    }

    /// Number of triangles in the mesh.
    #[must_use]
    pub const fn live(&self) -> usize {
        self.live
    }

    /// Replace the size field and re-read it at every node.
    pub fn set_field(&mut self, field: SizeField) {
        self.field = field;
        for v in 0..self.pos.len() {
            if self.kind[v] != Kind::Dead {
                self.size[v] = self.field.at(self.pos[v]);
            }
        }
    }

    /// Triangles around a node.
    #[must_use]
    pub fn ring(&self, v: u32) -> &[u32] {
        &self.ring[v as usize]
    }

    /// Whether triangle `t` still exists.
    #[must_use]
    pub fn is_live(&self, t: usize) -> bool {
        self.tris[t] != DEAD
    }

    /// The chain an edge lies on, when it separates two faces.
    #[must_use]
    pub fn chain_of(&self, a: u32, b: u32) -> Option<u32> {
        if self.kind[a as usize] == Kind::Face || self.kind[b as usize] == Kind::Face {
            return None;
        }
        self.features.get(&key(a, b)).copied()
    }

    /// Every edge once, lower node first, in triangle order.
    #[must_use]
    pub fn edges(&self) -> Vec<(u32, u32)> {
        let mut out = Vec::with_capacity(self.live * 3 / 2);
        for t in &self.tris {
            if *t == DEAD {
                continue;
            }
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                if a < b {
                    out.push((a, b));
                }
            }
        }
        out
    }

    /// Whether two faces share an edge of the solid.
    #[must_use]
    pub fn meet(&self, f: u32, g: u32) -> bool {
        let pair = [f.min(g), f.max(g)];
        self.chains.iter().any(|c| c.faces == pair)
    }

    /// Whether the edge from `a` to `b` crosses a face between two edges of
    /// the solid that do not meet each other near it. The width of such a
    /// strip limits how large its triangles can be; a wedge between two
    /// meeting edges does not.
    #[must_use]
    pub fn spans_strip(&self, a: u32, b: u32) -> bool {
        let (Kind::Curve { chain: c, .. }, Kind::Curve { chain: d, .. }) =
            (self.kind[a as usize], self.kind[b as usize])
        else {
            return false;
        };
        if c == d {
            return false;
        }
        let ends = |c: u32| {
            let nodes = &self.chains[c as usize].nodes;
            [nodes[0], nodes[nodes.len() - 1]]
        };
        let other = ends(d);
        !ends(c).iter().any(|e| other.contains(e))
    }

    /// Edge length divided by the wanted length.
    #[must_use]
    pub fn metric(&self, a: u32, b: u32) -> f64 {
        let h = 0.5 * (self.size[a as usize] + self.size[b as usize]);
        distance(self.pos[a as usize], self.pos[b as usize]) / h
    }

    /// The two triangles on an edge: first the one running `a` to `b`.
    fn edge_tris(&self, a: u32, b: u32) -> Option<(u32, u32)> {
        let mut out = (None, None);
        for &t in &self.ring[a as usize] {
            let tri = self.tris[t as usize];
            for k in 0..3 {
                if tri[k] == a && tri[(k + 1) % 3] == b {
                    out.0 = Some(t);
                }
                if tri[k] == b && tri[(k + 1) % 3] == a {
                    out.1 = Some(t);
                }
            }
        }
        Some((out.0?, out.1?))
    }

    /// Whether the mesh has an edge between two nodes.
    fn has_edge(&self, a: u32, b: u32) -> bool {
        self.ring[a as usize]
            .iter()
            .any(|&t| self.tris[t as usize].contains(&b))
    }

    fn apex(&self, t: u32, a: u32, b: u32) -> u32 {
        let tri = self.tris[t as usize];
        if tri[0] != a && tri[0] != b {
            tri[0]
        } else if tri[1] != a && tri[1] != b {
            tri[1]
        } else {
            tri[2]
        }
    }

    /// Signed quality of a triangle on face `tag`: its shape, reduced where it
    /// leans away from the exact normals at its corners and negative where it
    /// faces the wrong way.
    fn quality_at(points: [Point3; 3], sides: [&Sides; 3], tag: u32) -> f64 {
        let [a, b, c] = points;
        let (u, v, w) = (b - a, c - a, c - b);
        let sum = u.dot(u) + v.dot(v) + w.dot(w);
        let cross = u.cross(v);
        let area2 = cross.length();
        if !(sum > 0.0 && area2 > 0.0) {
            return 0.0;
        }
        let mut lean = 1.0_f64;
        for side in sides.iter().flat_map(|s| s.iter()) {
            if side.tag == tag
                && let Some(n) = side.normal
            {
                lean = lean.min(cross.dot(n) / area2);
            }
        }
        // Full marks up to 45 degrees off, none at 78.
        let weight = ((lean - 0.2) * 2.0).clamp(-1.0, 1.0);
        2.0 * 3.0_f64.sqrt() * area2 / sum * weight
    }

    /// Signed quality of three nodes as a triangle on face `tag`.
    #[must_use]
    pub fn quality_of(&self, [a, b, c]: [u32; 3], tag: u32) -> f64 {
        Self::quality_at(
            [a, b, c].map(|v| self.pos[v as usize]),
            [
                &self.sides[a as usize],
                &self.sides[b as usize],
                &self.sides[c as usize],
            ],
            tag,
        )
    }

    /// Signed quality of triangle `t`.
    #[must_use]
    pub fn quality(&self, t: u32) -> f64 {
        let known = self.known[t as usize];
        if known.is_nan() {
            self.quality_of(self.tris[t as usize], self.tags[t as usize])
        } else {
            known
        }
    }

    /// Note that a triangle has a new shape.
    fn touch(&mut self, t: u32) {
        let i = t as usize;
        self.known[i] = self.quality_of(self.tris[i], self.tags[i]);
        if !std::mem::replace(&mut self.listed[i], true) {
            self.changed.push(t);
        }
        for v in self.tris[i] {
            self.restless[v as usize] = true;
        }
    }

    /// Measure the triangles around a moved node again. `stir` also makes its
    /// neighbours worth smoothing again.
    fn moved(&mut self, v: u32, stir: bool) {
        for i in 0..self.ring[v as usize].len() {
            let t = self.ring[v as usize][i];
            if stir {
                self.touch(t);
            } else {
                let i = t as usize;
                self.known[i] = self.quality_of(self.tris[i], self.tags[i]);
            }
        }
    }

    /// The edges of all triangles changed since the last call.
    pub fn take_changed(&mut self) -> Vec<(u32, u32)> {
        let changed = std::mem::take(&mut self.changed);
        let mut out = Vec::with_capacity(changed.len() * 3);
        for t in changed {
            self.listed[t as usize] = false;
            let tri = self.tris[t as usize];
            if tri != DEAD {
                for k in 0..3 {
                    out.push((tri[k], tri[(k + 1) % 3]));
                }
            }
        }
        out
    }

    /// Whether the surroundings of a node changed since it was last smoothed.
    /// Clears the mark.
    pub fn take_restless(&mut self, v: usize) -> bool {
        std::mem::replace(&mut self.restless[v], false)
    }

    fn add_node(&mut self, pos: Point3, kind: Kind, sides: Sides) -> u32 {
        let v = self.pos.len() as u32;
        self.pos.push(pos);
        self.kind.push(kind);
        self.sides.push(sides);
        self.size.push(self.field.at(pos));
        self.ring.push(SmallVec::new());
        self.restless.push(true);
        v
    }

    fn unlink(&mut self, v: u32, t: u32) {
        self.ring[v as usize].retain(|x| *x != t);
    }

    fn set_tri(&mut self, t: u32, tri: [u32; 3]) {
        let old = self.tris[t as usize];
        if old != DEAD {
            for v in old {
                self.unlink(v, t);
            }
        }
        self.tris[t as usize] = tri;
        if tri != DEAD {
            for v in tri {
                self.ring[v as usize].push(t);
            }
            self.touch(t);
        }
    }

    fn add_tri(&mut self, tri: [u32; 3], tag: u32) {
        let t = self.tris.len() as u32;
        self.tris.push(DEAD);
        self.tags.push(tag);
        self.known.push(f64::NAN);
        self.listed.push(false);
        self.set_tri(t, tri);
        self.live += 1;
    }

    /// Put a node in the middle of an edge. Returns the new node, or `None`
    /// when a triangle would turn over.
    pub fn split(&mut self, a: u32, b: u32) -> Option<u32> {
        let (t1, t2) = self.edge_tris(a, b)?;
        let (c, d) = (self.apex(t1, a, b), self.apex(t2, a, b));
        let (g1, g2) = (self.tags[t1 as usize], self.tags[t2 as usize]);
        let chain = self.chain_of(a, b);
        let (pos, kind, sides, slot) = if let Some(chain) = chain {
            let run = &self.chains[chain as usize];
            let i = segment(run, a, b)?;
            let s = 0.5 * (run.s[i] + run.s[i + 1]);
            let pos = run.carrier.at(s);
            let mut sides = Sides::new();
            for tag in [g1, g2] {
                sides.push(self.side(tag, pos, a)?.0);
            }
            (pos, Kind::Curve { chain, s }, sides, Some((chain, i, s)))
        } else {
            let mid = self.pos[a as usize] + (self.pos[b as usize] - self.pos[a as usize]) * 0.5;
            let (side, pos) = self.side(g1, mid, a)?;
            let mut sides = Sides::new();
            sides.push(side);
            (pos, Kind::Face, sides, None)
        };
        let old = self.quality(t1).min(self.quality(t2));
        let q = |x: u32, y: u32, z: u32, tag: u32| {
            // `u32::MAX` stands for the node that does not exist yet.
            let at = |v: u32| {
                if v == u32::MAX {
                    pos
                } else {
                    self.pos[v as usize]
                }
            };
            let on = |v: u32| {
                if v == u32::MAX {
                    &sides
                } else {
                    &self.sides[v as usize]
                }
            };
            Self::quality_at([at(x), at(y), at(z)], [on(x), on(y), on(z)], tag)
        };
        let m = u32::MAX;
        let new = q(a, m, c, g1)
            .min(q(m, b, c, g1))
            .min(q(b, m, d, g2))
            .min(q(m, a, d, g2));
        if new <= 0.0 && new < old {
            return None;
        }
        let m = self.add_node(pos, kind, sides);
        if let Some((chain, i, s)) = slot {
            let run = &mut self.chains[chain as usize];
            run.nodes.insert(i + 1, m);
            run.s.insert(i + 1, s);
            self.features.remove(&key(a, b));
            self.features.insert(key(a, m), chain);
            self.features.insert(key(m, b), chain);
        }
        self.set_tri(t1, [a, m, c]);
        self.set_tri(t2, [b, m, d]);
        self.add_tri([m, b, c], g1);
        self.add_tri([m, a, d], g2);
        Some(m)
    }

    /// The side of a point on face `tag`, seeded from a neighbouring node.
    fn side(&self, tag: u32, p: Point3, near: u32) -> Option<(Side, Point3)> {
        let seed = self.sides[near as usize]
            .iter()
            .find(|s| s.tag == tag)
            .map(|s| s.uv);
        let foot = self.faces[tag as usize].project(p, seed)?;
        Some((
            Side {
                tag,
                uv: foot.uv,
                normal: foot.normal,
            },
            foot.point,
        ))
    }

    /// Whether node `v` may be merged into its neighbour `w`.
    fn may_merge(&self, v: u32, w: u32) -> bool {
        match self.kind[v as usize] {
            Kind::Face => true,
            Kind::Curve { chain, .. } => self.chain_of(v, w) == Some(chain),
            Kind::Fixed | Kind::Dead => false,
        }
    }

    /// The worst triangle quality after merging `v` into `w`, or `None` when
    /// the merge would break the mesh or stretch an edge beyond `longest`.
    fn merge_quality(&self, v: u32, w: u32, longest: f64) -> Option<f64> {
        if !self.may_merge(v, w) {
            return None;
        }
        let (t1, t2) = self.edge_tris(v, w)?;
        let (c, d) = (self.apex(t1, v, w), self.apex(t2, v, w));
        if c == d {
            return None;
        }
        // Link condition: the only nodes next to both ends are the two
        // opposite corners.
        for &t in &self.ring[v as usize] {
            for x in self.tris[t as usize] {
                if x != v && x != w && x != c && x != d && self.has_edge(x, w) {
                    return None;
                }
            }
        }
        if self.ring[c as usize].len() <= 3 || self.ring[d as usize].len() <= 3 {
            return None;
        }
        let mut worst = f64::INFINITY;
        for &t in &self.ring[v as usize] {
            if t == t1 || t == t2 {
                continue;
            }
            let tri = self.tris[t as usize].map(|x| if x == v { w } else { x });
            for x in tri {
                if x != w && self.metric(x, w) > longest {
                    return None;
                }
            }
            worst = worst.min(self.quality_of(tri, self.tags[t as usize]));
        }
        worst.is_finite().then_some(worst)
    }

    /// Merge the ends of an edge if that keeps the mesh good. Returns whether
    /// it did.
    pub fn collapse(&mut self, a: u32, b: u32, floor: f64) -> bool {
        let mut best: Option<(f64, u32, u32)> = None;
        for (v, w) in [(a, b), (b, a)] {
            let (mut old, mut reach) = (f64::INFINITY, 0.0_f64);
            for &t in &self.ring[v as usize] {
                old = old.min(self.quality(t));
                for x in self.tris[t as usize] {
                    if x != v {
                        reach = reach.max(self.metric(x, v));
                    }
                }
            }
            let longest = LONG.max(reach * 1.02);
            if let Some(q) = self.merge_quality(v, w, longest)
                && q > 0.0
                && q >= old.min(floor)
                && best.is_none_or(|b| q > b.0)
            {
                best = Some((q, v, w));
            }
        }
        let Some((_, v, w)) = best else {
            return false;
        };
        self.merge(v, w);
        true
    }

    /// Merge `v` into its neighbour `w` unless the worst triangle would drop
    /// below both `floor` and what it was.
    pub fn merge_into(&mut self, v: u32, w: u32, floor: f64) -> bool {
        let old = self.ring_quality(v);
        match self.merge_quality(v, w, f64::INFINITY) {
            Some(q) if q > 0.0 && q >= old.min(floor) => {
                self.merge(v, w);
                true
            }
            _ => false,
        }
    }

    /// Merge the ends of an edge if the worst triangle around gets better.
    pub fn improve_by_merge(&mut self, a: u32, b: u32) -> bool {
        for (v, w) in [(a, b), (b, a)] {
            let old = self.ring_quality(v);
            if let Some(q) = self.merge_quality(v, w, 1.6)
                && q > old * 1.05
                && q > 0.0
            {
                self.merge(v, w);
                return true;
            }
        }
        false
    }

    /// Worst signed quality of the triangles around `v`.
    fn ring_quality(&self, v: u32) -> f64 {
        self.ring[v as usize]
            .iter()
            .map(|&t| self.quality(t))
            .fold(f64::INFINITY, f64::min)
    }

    fn merge(&mut self, v: u32, w: u32) {
        let Some((t1, t2)) = self.edge_tris(v, w) else {
            return;
        };
        if let Kind::Curve { chain, s } = self.kind[v as usize] {
            let run = &mut self.chains[chain as usize];
            let i = run.s.partition_point(|&x| x < s);
            let (before, after) = (run.nodes[i - 1], run.nodes[i + 1]);
            run.nodes.remove(i);
            run.s.remove(i);
            self.features.remove(&key(before, v));
            self.features.remove(&key(v, after));
            self.features.insert(key(before, after), chain);
        }
        self.set_tri(t1, DEAD);
        self.set_tri(t2, DEAD);
        self.live -= 2;
        for t in self.ring[v as usize].clone() {
            let tri = self.tris[t as usize].map(|x| if x == v { w } else { x });
            self.set_tri(t, tri);
        }
        self.kind[v as usize] = Kind::Dead;
    }

    /// Swap the diagonal of the two triangles on an edge if the worse of them
    /// gets better. Returns whether it did.
    pub fn flip(&mut self, a: u32, b: u32) -> bool {
        let Some((t1, t2)) = self.edge_tris(a, b) else {
            return false;
        };
        let tag = self.tags[t1 as usize];
        if tag != self.tags[t2 as usize] {
            return false;
        }
        let (c, d) = (self.apex(t1, a, b), self.apex(t2, a, b));
        if c == d || self.has_edge(c, d) {
            return false;
        }
        let old = self.quality(t1).min(self.quality(t2));
        let (n1, n2) = ([a, d, c], [d, b, c]);
        let new = self.quality_of(n1, tag).min(self.quality_of(n2, tag));
        if new <= (old * (1.0 + 1e-3) + 1e-6) {
            return false;
        }
        self.set_tri(t1, n1);
        self.set_tri(t2, n2);
        true
    }

    /// Sum of penalties over the triangles around `v` when it sits at `p`.
    fn energy(&self, v: u32, p: Point3, sides: &Sides) -> f64 {
        self.ring[v as usize]
            .iter()
            .map(|&t| {
                let tri = self.tris[t as usize];
                let points = tri.map(|x| if x == v { p } else { self.pos[x as usize] });
                let on = |x: u32| {
                    if x == v {
                        sides
                    } else {
                        &self.sides[x as usize]
                    }
                };
                penalty(Self::quality_at(
                    points,
                    [on(tri[0]), on(tri[1]), on(tri[2])],
                    self.tags[t as usize],
                ))
            })
            .sum()
    }

    /// Move a face node to where its triangles are better shaped. Returns the
    /// distance moved relative to the wanted size.
    pub fn smooth_face(&mut self, v: u32) -> f64 {
        let Some(&side) = self.sides[v as usize].first() else {
            return 0.0;
        };
        let at = self.pos[v as usize];
        let (mut sum, mut total) = (Vec3::new(0.0, 0.0, 0.0), 0.0);
        for &t in &self.ring[v as usize] {
            let tri = self.tris[t as usize];
            let k = usize::from(tri[1] == v) + 2 * usize::from(tri[2] == v);
            let (a, b) = (
                self.pos[tri[(k + 1) % 3] as usize],
                self.pos[tri[(k + 2) % 3] as usize],
            );
            let ab = b - a;
            let mut normal = ab.cross(at - a);
            if let Some(n) = side.normal
                && normal.dot(n) <= 0.0
            {
                normal = n;
            }
            // Tip of the equilateral triangle on the opposite edge.
            let Ok(up) = normal.cross(ab).normalize() else {
                continue;
            };
            let tip = a + ab * 0.5 + up * (ab.length() * 0.75_f64.sqrt());
            let weight = 1.0 / self.quality(t).max(0.1);
            sum += (tip - at) * weight;
            total += weight;
        }
        if total <= 0.0 {
            return 0.0;
        }
        let step = sum * (1.0 / total);
        let before: f64 = self.ring[v as usize]
            .iter()
            .map(|&t| penalty(self.quality(t)))
            .sum();
        for f in [1.0, 0.5, 0.2] {
            let Some((new, p)) = self.side(side.tag, at + step * f, v) else {
                continue;
            };
            let mut sides = Sides::new();
            sides.push(new);
            if self.energy(v, p, &sides) < before * (1.0 - 1e-6) {
                self.pos[v as usize] = p;
                self.sides[v as usize] = sides;
                let step = distance(p, at) / self.size[v as usize];
                self.moved(v, step > SETTLED);
                return step;
            }
        }
        0.0
    }

    /// Slide a chain node towards arc length `goal`. Returns the distance
    /// moved relative to the wanted size.
    pub fn slide(&mut self, chain: u32, i: usize, goal: f64) -> f64 {
        let run = &self.chains[chain as usize];
        let (v, s) = (run.nodes[i], run.s[i]);
        let (lo, hi) = (run.s[i - 1], run.s[i + 1]);
        let margin = 0.1 * (hi - lo);
        let goal = goal.clamp(lo + margin, hi - margin);
        if (goal - s).abs() < 1e-3 * self.size[v as usize] {
            return 0.0;
        }
        let at = self.pos[v as usize];
        let worst = |sides: &Sides, p: Point3| {
            self.ring[v as usize]
                .iter()
                .map(|&t| {
                    let tri = self.tris[t as usize];
                    let points = tri.map(|x| if x == v { p } else { self.pos[x as usize] });
                    let on = |x: u32| {
                        if x == v {
                            sides
                        } else {
                            &self.sides[x as usize]
                        }
                    };
                    Self::quality_at(
                        points,
                        [on(tri[0]), on(tri[1]), on(tri[2])],
                        self.tags[t as usize],
                    )
                })
                .fold(f64::INFINITY, f64::min)
        };
        let old = self.ring_quality(v);
        for f in [1.0, 0.5, 0.25] {
            let next = (goal - s) * f + s;
            let p = run.carrier.at(next);
            let mut sides = Sides::new();
            for side in &self.sides[v as usize] {
                match self.side(side.tag, p, v) {
                    Some((new, _)) => sides.push(new),
                    None => return 0.0,
                }
            }
            // Even spacing matters more than shape here: the triangles
            // recover afterwards, as long as none is close to flat.
            if worst(&sides, p) >= old.min(0.25) {
                self.pos[v as usize] = p;
                self.sides[v as usize] = sides;
                self.kind[v as usize] = Kind::Curve { chain, s: next };
                self.chains[chain as usize].s[i] = next;
                self.moved(v, true);
                return distance(p, at) / self.size[v as usize];
            }
        }
        0.0
    }
}

/// The point nearest to `from` that lies on all given faces, or `from` when
/// there is none within `limit`.
///
/// Each step moves by the damped least-squares solution of `n_i . d = -e_i`
/// for the distances `e_i` to the surfaces. Faces that touch without crossing
/// share the error between them.
#[must_use]
pub fn settle_point(
    faces: &[FaceCarrier<'_>],
    tags: &[(u32, (f64, f64))],
    from: Point3,
    limit: f64,
) -> Point3 {
    let reach = |p: Point3| {
        let mut worst = 0.0_f64;
        let mut feet: SmallVec<[(Vec3, f64); 4]> = SmallVec::new();
        for &(tag, uv) in tags {
            let foot = faces[tag as usize].project(p, Some(uv))?;
            let off = distance(p, foot.point);
            worst = worst.max(off);
            if let Some(n) = foot.normal {
                feet.push((n, n.dot(p - foot.point)));
            }
        }
        Some((worst, feet))
    };
    let Some((mut worst, mut feet)) = reach(from) else {
        return from;
    };
    let mut p = from;
    for _ in 0..8 {
        if worst <= 1e-14 * (1.0 + limit) {
            break;
        }
        let mut m = [[1e-9, 0.0, 0.0], [0.0, 1e-9, 0.0], [0.0, 0.0, 1e-9]];
        let mut r = [0.0; 3];
        for (n, e) in &feet {
            for i in 0..3 {
                for j in 0..3 {
                    m[i][j] += n.0[i] * n.0[j];
                }
                r[i] -= n.0[i] * e;
            }
        }
        let Some(step) = solve3(m, r) else {
            break;
        };
        let next = p + step;
        if distance(next, from) > limit {
            break;
        }
        match reach(next) {
            Some((w, f)) if w < worst => (p, worst, feet) = (next, w, f),
            _ => break,
        }
    }
    p
}

/// Solve a symmetric positive definite 3x3 system by cofactors.
fn solve3(m: [[f64; 3]; 3], r: [f64; 3]) -> Option<Vec3> {
    let row = |i: usize| Vec3::new(m[i][0], m[i][1], m[i][2]);
    let (a, b, c) = (row(0), row(1), row(2));
    let det = a.dot(b.cross(c));
    if det.abs() < 1e-300 {
        return None;
    }
    // Columns of the inverse are the cross products of the rows.
    let x = b.cross(c) * r[0] + c.cross(a) * r[1] + a.cross(b) * r[2];
    Some(x * (1.0 / det))
}

/// Index of the chain segment between two consecutive nodes.
fn segment(run: &Chain, a: u32, b: u32) -> Option<usize> {
    run.nodes
        .windows(2)
        .position(|w| (w[0] == a && w[1] == b) || (w[0] == b && w[1] == a))
}

/// Cost of a triangle: `1/q`, continued steeply through zero so that turned
/// triangles pull hardest.
fn penalty(q: f64) -> f64 {
    const EDGE: f64 = 1e-3;
    if q > EDGE {
        1.0 / q
    } else {
        (EDGE - q) * 1e6 + 1.0 / EDGE
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use remus_math::compact_sort::CompactSort;
    use remus_math::det_hash::DetHashMap;
    use remus_math::mat::Mat4;
    use remus_operations::boolean::{BooleanOp, boolean};
    use remus_operations::primitives::{make_box, make_cylinder};
    use remus_operations::transform::transform_solid;
    use remus_topology::Topology;
    use remus_topology::solid::SolidId;

    use super::*;
    use crate::seed::{seed_solid, split_node};

    fn bored_plate(topo: &mut Topology) -> SolidId {
        let plate = make_box(topo, 20.0, 16.0, 4.0).unwrap();
        let tool = make_cylinder(topo, 4.0, 8.0).unwrap();
        transform_solid(topo, tool, &Mat4::translation(9.0, 8.0, -2.0)).unwrap();
        boolean(topo, BooleanOp::Cut, plate, tool).unwrap()
    }

    fn start(topo: &Topology, solid: SolidId, size: f64) -> Work<'_> {
        let seed = seed_solid(topo, solid, size).unwrap();
        Work::new(seed, SizeField::new(size, 0.3, Vec::new())).unwrap()
    }

    /// Everything an operation must keep: a closed manifold of genus one,
    /// tags that change only across the solid's edges, nodes on their faces
    /// and curves, and up-to-date bookkeeping.
    fn verify(work: &Work<'_>) {
        let live: Vec<usize> = (0..work.tris.len()).filter(|&t| work.is_live(t)).collect();
        assert_eq!(live.len(), work.live());
        let tris: Vec<[u32; 3]> = live.iter().map(|&t| work.tris[t]).collect();
        let mut face_of: DetHashMap<(u32, u32), u32> = DetHashMap::default();
        for &t in &live {
            let tri = work.tris[t];
            for k in 0..3 {
                assert!(
                    face_of
                        .insert((tri[k], tri[(k + 1) % 3]), work.tags[t])
                        .is_none()
                );
                assert!(work.ring(tri[k]).contains(&(t as u32)));
            }
            let known = work.quality(t as u32);
            let fresh = work.quality_of(tri, work.tags[t]);
            assert!((known - fresh).abs() < 1e-12, "stale quality");
        }
        for (&(a, b), &f) in &face_of {
            let g = face_of[&(b, a)];
            assert_eq!(f != g, work.chain_of(a, b).is_some());
        }
        assert_eq!(split_node(work.pos.len(), &tris), None);
        let nodes = work.kind.iter().filter(|k| **k != Kind::Dead).count();
        assert_eq!(
            nodes as i64 - face_of.len() as i64 / 2 + tris.len() as i64,
            0
        );
        for (v, kind) in work.kind.iter().enumerate() {
            assert_eq!(*kind == Kind::Dead, work.ring(v as u32).is_empty());
            for side in &work.sides[v] {
                if *kind != Kind::Dead {
                    let foot = work.faces[side.tag as usize].project(work.pos[v], None);
                    assert!(distance(foot.unwrap().point, work.pos[v]) < 1e-9);
                }
            }
        }
        for (c, run) in work.chains.iter().enumerate() {
            for (i, (&v, &s)) in run.nodes.iter().zip(&run.s).enumerate() {
                assert!(i == 0 || run.s[i - 1] < s);
                assert!(distance(run.carrier.at(s), work.pos[v as usize]) < 1e-9);
                if let Kind::Curve { chain, s: own } = work.kind[v as usize] {
                    assert_eq!((chain, own), (c as u32, s));
                }
            }
        }
    }

    /// Merges whose ends have a third neighbour in common would pinch the
    /// mesh. Checks that all are refused and returns how many there are.
    fn count_pinching(work: &Work<'_>) -> usize {
        let near = |v: u32| {
            let mut all: Vec<u32> = work
                .ring(v)
                .iter()
                .flat_map(|&t| work.tris[t as usize])
                .filter(|&x| x != v)
                .collect();
            all.compact_sort_unstable();
            all.dedup();
            all
        };
        let mut count = 0;
        for (a, b) in work.edges() {
            let other = near(b);
            let common = near(a).iter().filter(|v| other.contains(v)).count();
            for (v, w) in [(a, b), (b, a)] {
                if common > 2 && work.may_merge(v, w) {
                    count += 1;
                    assert_eq!(work.merge_quality(v, w, f64::INFINITY), None);
                }
            }
        }
        count
    }

    #[test]
    fn every_operation_keeps_a_closed_mesh_on_the_geometry() {
        let mut topo = Topology::new();
        let solid = bored_plate(&mut topo);
        let mut work = start(&topo, solid, 4.0);
        verify(&work);
        // A fixed pseudo-random walk over all operations.
        let mut state = 7_u64;
        let mut pick = |n: usize| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            (state >> 33) as usize % n
        };
        let mut counts = [0_usize; 5];
        let mut pinching = 0;
        for step in 0..3000 {
            let t = pick(work.tris.len());
            if !work.is_live(t) {
                continue;
            }
            let k = pick(3);
            let (a, b) = (work.tris[t][k], work.tris[t][(k + 1) % 3]);
            // Grow first, shrink later.
            let op = if step < 1500 { pick(4) } else { 1 + pick(4) };
            let done = match op {
                0 => work.split(a, b).is_some(),
                1 => work.flip(a, b),
                2 => {
                    let v = a as usize;
                    work.kind[v] == Kind::Face && work.smooth_face(a) > 0.0
                }
                3 => {
                    let c = pick(work.chains.len());
                    let n = work.chains[c].nodes.len();
                    n > 2 && {
                        let i = 1 + pick(n - 2);
                        let goal = 0.5 * (work.chains[c].s[i - 1] + work.chains[c].s[i + 1]);
                        work.slide(c as u32, i, goal) > 0.0
                    }
                }
                _ => work.collapse(a, b, 0.1),
            };
            counts[op] += usize::from(done);
            if step % 100 == 0 {
                verify(&work);
                pinching += count_pinching(&work);
            }
        }
        verify(&work);
        assert!(counts.iter().all(|&c| c > 10), "{counts:?}");
        assert!(pinching > 0);
    }

    #[test]
    fn a_flip_across_an_edge_of_the_solid_is_refused() {
        let mut topo = Topology::new();
        let solid = bored_plate(&mut topo);
        let mut work = start(&topo, solid, 4.0);
        let edges: Vec<_> = work
            .edges()
            .into_iter()
            .filter(|&(a, b)| work.chain_of(a, b).is_some())
            .collect();
        assert!(edges.len() > 12);
        for (a, b) in edges {
            assert!(!work.flip(a, b));
        }
    }

    #[test]
    fn corners_never_move_or_merge() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 5.0, 4.0, 3.0).unwrap();
        let mut work = start(&topo, solid, 10.0);
        for (a, b) in work.edges() {
            assert!(!work.collapse(a, b, 0.0));
        }
        assert_eq!(work.kind.iter().filter(|k| **k == Kind::Fixed).count(), 8);
        assert_eq!(work.live(), 12);
    }

    #[test]
    fn turned_triangles_have_negative_quality() {
        let mut topo = Topology::new();
        let solid = make_box(&mut topo, 5.0, 4.0, 3.0).unwrap();
        let work = start(&topo, solid, 10.0);
        for (tri, &tag) in work.tris.iter().zip(&work.tags) {
            assert!(work.quality_of(*tri, tag) > 0.5);
            assert!(work.quality_of([tri[1], tri[0], tri[2]], tag) < 0.0);
        }
    }

    #[test]
    fn settling_finds_the_point_on_all_faces() {
        let mut topo = Topology::new();
        let solid = bored_plate(&mut topo);
        let work = start(&topo, solid, 4.0);
        let v = work
            .kind
            .iter()
            .position(|k| matches!(k, Kind::Curve { .. }))
            .unwrap();
        let tags: Vec<_> = work.sides[v].iter().map(|s| (s.tag, s.uv)).collect();
        let off = work.pos[v] + Vec3::new(1e-4, -2e-4, 1.5e-4);
        let back = settle_point(&work.faces, &tags, off, 1e-2);
        for (tag, uv) in tags {
            let foot = work.faces[tag as usize].project(back, Some(uv)).unwrap();
            assert!(distance(foot.point, back) < 1e-12);
        }
        assert!(distance(back, work.pos[v]) < 3e-4);
    }
}
