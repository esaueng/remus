//! Tetrahedra with face adjacency, changed only by replacing one set of tets
//! with another that has the same outer faces.
//!
//! Every edit in this crate (point insertion, flips, edge removal, collapse)
//! goes through [`Mesh::replace`], which checks that the new tets close the
//! hole exactly before it touches anything. An edit that does not fit leaves
//! the mesh as it was.

use remus_math::vec::Point3;

use crate::geom::orient;

/// "No tet", "no vertex" or "no mark".
pub const NONE: u32 = u32::MAX;

/// Local vertices of face `i` (opposite vertex `i`), ordered so that vertex
/// `i` is on the side the counter-clockwise normal points to.
pub const FACE: [[usize; 3]; 4] = [[1, 3, 2], [0, 2, 3], [0, 3, 1], [0, 1, 2]];

/// Local vertex pairs of the six edges.
pub const EDGE: [[usize; 2]; 6] = [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]];

/// Most tets the packed face codes can address.
pub const MAX_TETS: usize = 1 << 30;

#[inline]
pub const fn code(t: u32, f: usize) -> u32 {
    (t << 2) | f as u32
}

#[inline]
pub const fn code_tet(c: u32) -> u32 {
    c >> 2
}

#[inline]
pub const fn code_face(c: u32) -> usize {
    (c & 3) as usize
}

/// Unordered pair as a map key.
#[inline]
pub const fn pair(a: u32, b: u32) -> (u32, u32) {
    if a < b { (a, b) } else { (b, a) }
}

/// Unordered triple as a map key.
#[inline]
pub const fn triple(f: [u32; 3]) -> [u32; 3] {
    let [mut a, mut b, mut c] = f;
    if a > b {
        (a, b) = (b, a);
    }
    if b > c {
        (b, c) = (c, b);
    }
    if a > b {
        (a, b) = (b, a);
    }
    [a, b, c]
}

/// The tets around an edge `(u, v)` in turning order: tet `i` has corners
/// `(u, v, verts[i], verts[i + 1])`, positively oriented.
#[derive(Debug, Default, Clone)]
pub struct Ring {
    pub tets: Vec<u32>,
    pub verts: Vec<u32>,
    /// The tets go all the way round (an edge inside the mesh).
    pub closed: bool,
}

#[derive(Clone, Copy)]
struct Slot {
    epoch: u32,
    key: [u32; 3],
    /// Neighbour code outside the hole, with its mark, when `outer` is set.
    code: u32,
    mark: u32,
    outer: bool,
    /// Faces of new tets on this key.
    new: [u32; 2],
    count: u8,
}

const EMPTY: Slot = Slot {
    epoch: 0,
    key: [NONE; 3],
    code: NONE,
    mark: NONE,
    outer: false,
    new: [NONE; 2],
    count: 0,
};

/// The tetrahedra under construction.
pub struct Mesh {
    pub pos: Vec<Point3>,
    tet: Vec<[u32; 4]>,
    adj: Vec<[u32; 4]>,
    mark: Vec<[u32; 4]>,
    vtet: Vec<u32>,
    free: Vec<u32>,
    live: usize,
    /// Membership stamps for [`Self::replace`] and cavity growth.
    stamp: Vec<u32>,
    epoch: u32,
    /// Membership stamps for star traversal.
    seen: Vec<u32>,
    seen_epoch: u32,
    slots: Vec<Slot>,
    slot_epoch: u32,
    touched: Vec<usize>,
    created: Vec<u32>,
    stack: Vec<u32>,
}

impl Mesh {
    pub fn new(pos: Vec<Point3>) -> Self {
        let n = pos.len();
        Self {
            pos,
            tet: Vec::new(),
            adj: Vec::new(),
            mark: Vec::new(),
            vtet: vec![NONE; n],
            free: Vec::new(),
            live: 0,
            stamp: Vec::new(),
            epoch: 0,
            seen: Vec::new(),
            seen_epoch: 0,
            slots: vec![EMPTY; 256],
            slot_epoch: 0,
            touched: Vec::new(),
            created: Vec::new(),
            stack: Vec::new(),
        }
    }

    /// Number of live tets.
    pub const fn len(&self) -> usize {
        self.live
    }

    /// Number of tet slots, live or not; ids are below this.
    pub const fn slots(&self) -> usize {
        self.tet.len()
    }

    #[inline]
    pub fn alive(&self, t: u32) -> bool {
        self.tet[t as usize][0] != NONE
    }

    #[inline]
    pub fn tet(&self, t: u32) -> [u32; 4] {
        self.tet[t as usize]
    }

    #[inline]
    pub fn adj(&self, t: u32, f: usize) -> u32 {
        self.adj[t as usize][f]
    }

    #[inline]
    pub fn mark(&self, t: u32, f: usize) -> u32 {
        self.mark[t as usize][f]
    }

    /// A live tet at vertex `v`, or [`NONE`].
    #[inline]
    pub fn vertex_tet(&self, v: u32) -> u32 {
        self.vtet[v as usize]
    }

    /// Ids of the live tets, ascending.
    pub fn live_tets(&self) -> impl Iterator<Item = u32> + '_ {
        (0..self.tet.len() as u32).filter(|&t| self.alive(t))
    }

    /// Tets made by the last successful [`Self::replace`].
    pub fn created(&self) -> &[u32] {
        &self.created
    }

    #[inline]
    pub fn p(&self, v: u32) -> Point3 {
        self.pos[v as usize]
    }

    #[inline]
    pub fn corners(&self, t: u32) -> [Point3; 4] {
        self.tet(t).map(|v| self.p(v))
    }

    /// Vertices of face `f` of `t`, with the tet on the side its
    /// counter-clockwise normal points to.
    #[inline]
    pub fn face(&self, t: u32, f: usize) -> [u32; 3] {
        let v = self.tet[t as usize];
        FACE[f].map(|i| v[i])
    }

    /// Local index of vertex `v` in tet `t`, or 4.
    #[inline]
    pub fn local(&self, t: u32, v: u32) -> usize {
        let c = self.tet[t as usize];
        if c[0] == v {
            0
        } else if c[1] == v {
            1
        } else if c[2] == v {
            2
        } else if c[3] == v {
            3
        } else {
            4
        }
    }

    pub fn add_vertex(&mut self, p: Point3) -> u32 {
        self.pos.push(p);
        self.vtet.push(NONE);
        (self.pos.len() - 1) as u32
    }

    /// Drop the last vertex again; only valid while no tet uses it.
    pub fn pop_vertex(&mut self) {
        self.pos.pop();
        self.vtet.pop();
    }

    /// Record that `v` is no longer used by any tet.
    pub fn retire_vertex(&mut self, v: u32) {
        self.vtet[v as usize] = NONE;
    }

    fn alloc(&mut self, v: [u32; 4]) -> u32 {
        let t = if let Some(t) = self.free.pop() {
            self.tet[t as usize] = v;
            self.adj[t as usize] = [NONE; 4];
            self.mark[t as usize] = [NONE; 4];
            t
        } else {
            self.tet.push(v);
            self.adj.push([NONE; 4]);
            self.mark.push([NONE; 4]);
            self.stamp.push(0);
            self.seen.push(0);
            (self.tet.len() - 1) as u32
        };
        for x in v {
            self.vtet[x as usize] = t;
        }
        self.live += 1;
        t
    }

    fn release(&mut self, t: u32) {
        self.tet[t as usize] = [NONE; 4];
        self.adj[t as usize] = [NONE; 4];
        self.mark[t as usize] = [NONE; 4];
        self.free.push(t);
        self.live -= 1;
    }

    /// First tet of an empty mesh.
    pub fn seed(&mut self, v: [u32; 4]) -> u32 {
        self.alloc(v)
    }

    /// Mark face `f` of `t` and the same face of its neighbour.
    pub fn set_mark(&mut self, t: u32, f: usize, mark: u32) {
        self.mark[t as usize][f] = mark;
        let c = self.adj[t as usize][f];
        if c != NONE {
            self.mark[code_tet(c) as usize][code_face(c)] = mark;
        }
    }

    /// Remove tets for good, leaving their neighbours with an open face that
    /// keeps its mark. Vertices used only by removed tets are retired.
    pub fn discard(&mut self, tets: &[u32]) {
        for &t in tets {
            for f in 0..4 {
                let c = self.adj[t as usize][f];
                if c != NONE {
                    self.adj[code_tet(c) as usize][code_face(c)] = NONE;
                }
            }
        }
        for &t in tets {
            self.release(t);
        }
        self.vtet.fill(NONE);
        for t in 0..self.tet.len() {
            if self.tet[t][0] != NONE {
                for v in self.tet[t] {
                    self.vtet[v as usize] = t as u32;
                }
            }
        }
    }

    /// Start a new membership set over tets.
    pub fn new_set(&mut self) -> u32 {
        self.epoch += 1;
        self.epoch
    }

    #[inline]
    pub fn in_set(&self, t: u32, set: u32) -> bool {
        self.stamp[t as usize] == set
    }

    #[inline]
    pub fn put(&mut self, t: u32, set: u32) {
        self.stamp[t as usize] = set;
    }

    #[inline]
    pub fn take(&mut self, t: u32) {
        self.stamp[t as usize] = 0;
    }

    /// All tets at vertex `v`.
    pub fn star(&mut self, v: u32, out: &mut Vec<u32>) {
        out.clear();
        let start = self.vtet[v as usize];
        if start == NONE {
            return;
        }
        self.seen_epoch += 1;
        let epoch = self.seen_epoch;
        self.stack.clear();
        self.stack.push(start);
        self.seen[start as usize] = epoch;
        while let Some(t) = self.stack.pop() {
            out.push(t);
            for f in 0..4 {
                if self.tet[t as usize][f] == v {
                    continue;
                }
                let c = self.adj[t as usize][f];
                if c != NONE {
                    let n = code_tet(c);
                    if self.seen[n as usize] != epoch {
                        self.seen[n as usize] = epoch;
                        self.stack.push(n);
                    }
                }
            }
        }
    }

    /// A tet with the edge `(u, v)`, or [`NONE`].
    pub fn edge_tet(&mut self, u: u32, v: u32) -> u32 {
        let start = self.vtet[u as usize];
        if start == NONE || self.vtet[v as usize] == NONE {
            return NONE;
        }
        self.seen_epoch += 1;
        let epoch = self.seen_epoch;
        self.stack.clear();
        self.stack.push(start);
        self.seen[start as usize] = epoch;
        while let Some(t) = self.stack.pop() {
            let c = self.tet[t as usize];
            if c[0] == v || c[1] == v || c[2] == v || c[3] == v {
                return t;
            }
            for f in 0..4 {
                if c[f] == u {
                    continue;
                }
                let n = self.adj[t as usize][f];
                if n != NONE {
                    let n = code_tet(n);
                    if self.seen[n as usize] != epoch {
                        self.seen[n as usize] = epoch;
                        self.stack.push(n);
                    }
                }
            }
        }
        NONE
    }

    /// The tets around edge `(u, v)`, starting at tet `t`, which has it.
    pub fn ring(&self, t: u32, u: u32, v: u32, ring: &mut Ring) {
        ring.tets.clear();
        ring.verts.clear();
        ring.closed = false;
        let (x, y) = self.others(t, u, v);
        ring.verts.push(x);
        ring.verts.push(y);
        ring.tets.push(t);
        // Forward across the face opposite the older ring vertex.
        let (mut cur, mut old, mut last) = (t, x, y);
        loop {
            let c = self.adj[cur as usize][self.local(cur, old)];
            if c == NONE {
                break;
            }
            let n = code_tet(c);
            if n == t {
                ring.verts.pop();
                ring.closed = true;
                return;
            }
            let w = self.tet[n as usize][code_face(c)];
            ring.tets.push(n);
            ring.verts.push(w);
            (cur, old, last) = (n, last, w);
        }
        // Open: also walk backwards from the start.
        let (mut cur, mut old, mut last) = (t, y, x);
        let (mut back_tets, mut back_verts) = (Vec::new(), Vec::new());
        loop {
            let c = self.adj[cur as usize][self.local(cur, old)];
            if c == NONE {
                break;
            }
            let n = code_tet(c);
            let w = self.tet[n as usize][code_face(c)];
            back_tets.push(n);
            back_verts.push(w);
            (cur, old, last) = (n, last, w);
        }
        back_tets.reverse();
        back_verts.reverse();
        back_tets.append(&mut ring.tets);
        back_verts.append(&mut ring.verts);
        ring.tets = back_tets;
        ring.verts = back_verts;
    }

    /// The two vertices of `t` other than `u` and `v`, ordered so that
    /// `(u, v, x, y)` is positively oriented.
    pub fn others(&self, t: u32, u: u32, v: u32) -> (u32, u32) {
        let c = self.tet[t as usize];
        let f = FACE[self.local(t, u) & 3].map(|i| c[i]);
        // `(f0, f1, f2, u)` is positive, so `(u, f0, f2, f1)` is as well.
        if f[0] == v {
            (f[2], f[1])
        } else if f[1] == v {
            (f[0], f[2])
        } else {
            (f[1], f[0])
        }
    }

    /// The tet and face index of triangle `(a, b, c)`, seen from either side.
    pub fn find_face(&mut self, a: u32, b: u32, c: u32) -> Option<(u32, usize)> {
        let t = self.edge_tet(a, b);
        if t == NONE {
            return None;
        }
        let mut ring = Ring::default();
        self.ring(t, a, b, &mut ring);
        for &t in &ring.tets {
            if self.local(t, c) < 4 {
                let v = self.tet(t);
                let f = (0..4).find(|&i| v[i] != a && v[i] != b && v[i] != c)?;
                return Some((t, f));
            }
        }
        None
    }

    fn slot(&mut self, key: [u32; 3]) -> usize {
        let mask = self.slots.len() - 1;
        let mut h = (key[0] as u64)
            .wrapping_mul(0x9E37_79B9_7F4A_7C15)
            .wrapping_add((key[1] as u64).wrapping_mul(0xC2B2_AE3D_27D4_EB4F))
            .wrapping_add((key[2] as u64).wrapping_mul(0x1656_67B1_9E37_79F9));
        h ^= h >> 29;
        let mut i = (h as usize) & mask;
        loop {
            if self.slots[i].epoch != self.slot_epoch {
                self.slots[i] = Slot {
                    epoch: self.slot_epoch,
                    key,
                    ..EMPTY
                };
                self.touched.push(i);
                return i;
            }
            if self.slots[i].key == key {
                return i;
            }
            i = (i + 1) & mask;
        }
    }

    /// Replace `old` with `new`. The new tets must have exactly the outer
    /// faces of the old ones; nothing changes and `false` comes back when
    /// they do not, or when a marked face would disappear inside. Marks and
    /// neighbours of the outer faces carry over. Orientation is the caller's
    /// business.
    pub fn replace(&mut self, old: &[u32], new: &[[u32; 4]]) -> bool {
        let set = self.new_set();
        for &t in old {
            self.put(t, set);
        }
        let want = (4 * (old.len() + new.len())).next_power_of_two() * 2;
        if self.slots.len() < want {
            self.slots = vec![EMPTY; want];
            self.slot_epoch = 0;
        }
        self.slot_epoch += 1;
        self.touched.clear();
        for &t in old {
            for f in 0..4 {
                let c = self.adj[t as usize][f];
                if c != NONE && self.in_set(code_tet(c), set) {
                    if self.mark[t as usize][f] != NONE {
                        return false;
                    }
                    continue;
                }
                let s = self.slot(triple(self.face(t, f)));
                if self.slots[s].outer {
                    return false;
                }
                self.slots[s].outer = true;
                self.slots[s].code = c;
                self.slots[s].mark = self.mark[t as usize][f];
            }
        }
        for (k, v) in new.iter().enumerate() {
            for (f, face) in FACE.iter().enumerate() {
                let s = self.slot(triple(face.map(|i| v[i])));
                let slot = &mut self.slots[s];
                if slot.count as usize + usize::from(slot.outer) >= 2 {
                    return false;
                }
                slot.new[slot.count as usize] = code(k as u32, f);
                slot.count += 1;
            }
        }
        if self
            .touched
            .iter()
            .any(|&s| self.slots[s].count as usize + usize::from(self.slots[s].outer) != 2)
        {
            return false;
        }
        if self.tet.len() + new.len() > MAX_TETS {
            return false;
        }
        for &t in old {
            self.release(t);
        }
        self.created.clear();
        for &v in new {
            let t = self.alloc(v);
            self.created.push(t);
        }
        for i in 0..self.touched.len() {
            let slot = self.slots[self.touched[i]];
            let real = |c: u32| code(self.created[code_tet(c) as usize], code_face(c));
            let a = real(slot.new[0]);
            let (b, mark) = if slot.outer {
                (slot.code, slot.mark)
            } else {
                (real(slot.new[1]), NONE)
            };
            self.adj[code_tet(a) as usize][code_face(a)] = b;
            self.mark[code_tet(a) as usize][code_face(a)] = mark;
            if b != NONE {
                self.adj[code_tet(b) as usize][code_face(b)] = a;
            }
        }
        true
    }

    /// Add tets on the outside of the open faces `open`. Each new tet has its
    /// first three corners as a new open face, marked `marks[k]`; all its
    /// other faces must pair up with each other or with `open`. Nothing
    /// changes and `false` comes back when they do not.
    pub fn attach(&mut self, open: &[(u32, usize)], new: &[[u32; 4]], marks: &[u32]) -> bool {
        let want = (4 * (open.len() + new.len())).next_power_of_two() * 2;
        if self.slots.len() < want {
            self.slots = vec![EMPTY; want];
            self.slot_epoch = 0;
        }
        self.slot_epoch += 1;
        self.touched.clear();
        for &(t, f) in open {
            let s = self.slot(triple(self.face(t, f)));
            if self.slots[s].outer || self.adj[t as usize][f] != NONE {
                return false;
            }
            self.slots[s].outer = true;
            self.slots[s].code = code(t, f);
        }
        for (k, v) in new.iter().enumerate() {
            for (f, face) in FACE.iter().enumerate().take(3) {
                let s = self.slot(triple(face.map(|i| v[i])));
                let slot = &mut self.slots[s];
                if slot.count as usize + usize::from(slot.outer) >= 2 {
                    return false;
                }
                slot.new[slot.count as usize] = code(k as u32, f);
                slot.count += 1;
            }
        }
        if marks.len() != new.len()
            || self.tet.len() + new.len() > MAX_TETS
            || self
                .touched
                .iter()
                .any(|&s| self.slots[s].count as usize + usize::from(self.slots[s].outer) != 2)
        {
            return false;
        }
        self.created.clear();
        for (&v, &m) in new.iter().zip(marks) {
            let t = self.alloc(v);
            self.mark[t as usize][3] = m;
            self.created.push(t);
        }
        for i in 0..self.touched.len() {
            let slot = self.slots[self.touched[i]];
            let real = |c: u32| code(self.created[code_tet(c) as usize], code_face(c));
            let a = real(slot.new[0]);
            let b = if slot.outer {
                slot.code
            } else {
                real(slot.new[1])
            };
            for (x, y) in [(a, b), (b, a)] {
                self.adj[code_tet(x) as usize][code_face(x)] = y;
                self.mark[code_tet(x) as usize][code_face(x)] = NONE;
            }
        }
        true
    }

    /// Exact orientation of tet `v` is positive.
    #[inline]
    pub fn positive(&self, v: [u32; 4]) -> bool {
        orient(self.p(v[0]), self.p(v[1]), self.p(v[2]), self.p(v[3])) > 0.0
    }

    /// Check every structural invariant (tests and debugging).
    #[cfg(test)]
    pub fn audit(&self) -> Result<(), String> {
        for t in self.live_tets() {
            if !self.positive(self.tet(t)) {
                return Err(format!("tet {t} {:?} is not positive", self.tet(t)));
            }
            for f in 0..4 {
                let c = self.adj(t, f);
                if c == NONE {
                    continue;
                }
                let (n, g) = (code_tet(c), code_face(c));
                if !self.alive(n) || self.adj(n, g) != code(t, f) {
                    return Err(format!("face {f} of tet {t} is not mutual"));
                }
                if triple(self.face(t, f)) != triple(self.face(n, g)) {
                    return Err(format!("face {f} of tet {t} differs from its neighbour's"));
                }
                if self.mark(t, f) != self.mark(n, g) {
                    return Err(format!("face {f} of tet {t} has a one-sided mark"));
                }
            }
        }
        for (v, &t) in self.vtet.iter().enumerate() {
            if t != NONE && (!self.alive(t) || self.local(t, v as u32) == 4) {
                return Err(format!("vertex {v} points at tet {t}, which lacks it"));
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp)]
    use super::*;

    fn split_tet() -> Mesh {
        let mut m = Mesh::new(vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, 1.0),
            Point3::new(0.2, 0.2, 0.2),
        ]);
        let t = m.seed([0, 1, 2, 3]);
        let new: Vec<[u32; 4]> = (0..4)
            .map(|f| {
                let [a, b, c] = m.face(t, f);
                [a, b, c, 4]
            })
            .collect();
        assert!(m.replace(&[t], &new));
        m
    }

    #[test]
    fn splitting_a_tet_keeps_the_mesh_consistent() {
        let mut m = split_tet();
        m.audit().unwrap();
        assert_eq!(m.len(), 4);
        let mut star = Vec::new();
        m.star(4, &mut star);
        assert_eq!(star.len(), 4);
        m.star(0, &mut star);
        assert_eq!(star.len(), 3);
        let t = m.edge_tet(0, 4);
        let mut ring = Ring::default();
        m.ring(t, 0, 4, &mut ring);
        assert!(ring.closed);
        assert_eq!(ring.verts.len(), 3);
        for i in 0..3 {
            assert!(m.positive([0, 4, ring.verts[i], ring.verts[(i + 1) % 3]]));
        }
        let t = m.edge_tet(0, 1);
        m.ring(t, 0, 1, &mut ring);
        assert!(!ring.closed);
        assert_eq!(ring.tets.len(), 2);
        assert_eq!(ring.verts.len(), 3);
    }

    #[test]
    fn a_replacement_that_does_not_close_the_hole_changes_nothing() {
        let mut m = split_tet();
        let before: Vec<[u32; 4]> = m.live_tets().map(|t| m.tet(t)).collect();
        let t = m.live_tets().next().unwrap();
        assert!(!m.replace(&[t], &[[0, 1, 2, 3]]));
        let after: Vec<[u32; 4]> = m.live_tets().map(|t| m.tet(t)).collect();
        assert_eq!(before, after);
        m.audit().unwrap();
    }

    #[test]
    fn a_marked_face_cannot_disappear() {
        let mut m = split_tet();
        let (t, f) = m.find_face(0, 1, 4).unwrap();
        m.set_mark(t, f, 7);
        let old: Vec<u32> = m.live_tets().collect();
        assert!(!m.replace(&old, &[[0, 1, 2, 3]]));
        m.set_mark(t, f, NONE);
        assert!(m.replace(&old, &[[0, 1, 2, 3]]));
        m.retire_vertex(4);
        m.audit().unwrap();
    }
}
