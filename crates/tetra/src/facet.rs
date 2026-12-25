//! Recovery of the input triangles once their edges are in the mesh.

use crate::error::TetraError;
use crate::exact::{Hit, flat, largest, segment_triangle};
use crate::flip::Worth;
use crate::geom::{V3, axpy, cross, dot, norm, norm2, point, sub, volume6, xyz};
use crate::mesh::{EDGE, Mesh, NONE, Ring, pair};
use crate::recover::{CUTS, Part, Recovery, TRIALS};
use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::predicates::orient2d;

/// An input triangle while it is being recovered.
struct Facet {
    orig: u32,
    /// The corners and the helper points on its sides, counter-clockwise.
    rim: Vec<u32>,
    /// Helper points inside it.
    inner: Vec<u32>,
    /// A triangulation of these points, to tell what crosses the facet. The
    /// input triangle itself would not do: helper points are rounded, so an
    /// edge can pass between it and the mesh edges at its rim.
    cover: Vec<[u32; 3]>,
}

impl Facet {
    fn has(&self, v: u32) -> bool {
        self.rim.contains(&v) || self.inner.contains(&v)
    }

    /// Edges of the cover inside the facet.
    fn inner_edges(&self) -> Vec<(u32, u32)> {
        let sides = |t: &[u32; 3]| [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])];
        let all: Vec<(u32, u32)> = self.cover.iter().flat_map(sides).collect();
        let twice = |&(p, q): &(u32, u32)| p < q && all.contains(&(q, p));
        all.iter().copied().filter(twice).collect()
    }

    /// The triangle of the cover that mesh edge `(p, q)` crosses, and how.
    /// The edge can start at a vertex of the facet: rounding leaves the cover
    /// not quite flat.
    fn hit(&self, m: &Mesh, p: u32, q: u32) -> Option<(usize, Hit)> {
        self.cover.iter().enumerate().find_map(|(i, t)| {
            let hit = segment_triangle(m.p(p), m.p(q), t.map(|v| m.p(v)));
            (hit != Hit::None).then_some((i, hit))
        })
    }
}

impl Recovery<'_> {
    /// Find each input triangle in the mesh, whose edges are all there: as
    /// one face, or as several with helper points as further corners. How the
    /// mesh divides a triangle does not matter, so nothing asks for certain
    /// diagonals.
    pub fn recover_facets(&mut self) -> Result<(), TetraError> {
        let helpers = self.helpers.clone();
        self.clear_skips(&helpers)?;
        // Input triangles with helper points on their sides.
        let mut next: DetHashMap<(u32, u32), u32> = DetHashMap::default();
        for (&(p, q), &orig) in &self.sides {
            if self.chain.contains_key(&p) || self.chain.contains_key(&q) {
                next.insert((orig, p), q);
            }
        }
        let mut missing = Vec::new();
        for (i, v) in self.triangles.iter().enumerate() {
            let orig = i as u32;
            let mut rim = Vec::with_capacity(3);
            for k in 0..3 {
                let mut w = v[k];
                while w != v[(k + 1) % 3] {
                    rim.push(w);
                    w = *next.get(&(orig, w)).unwrap_or(&v[(k + 1) % 3]);
                }
            }
            let Some(cover) = self.cover(orig, &rim) else {
                return Err(TetraError::TriangleNotRecovered { triangle: orig });
            };
            let facet = Facet {
                orig,
                rim,
                inner: Vec::new(),
                cover,
            };
            if !self.facet_by_flips(&facet, false)? {
                missing.push(facet);
            }
        }
        self.stats.missing_triangles = missing.len();
        loop {
            let before = missing.len();
            let mut left = Vec::new();
            for facet in missing {
                if !self.facet_by_flips(&facet, true)? {
                    left.push(facet);
                }
            }
            missing = left;
            if missing.is_empty() {
                return Ok(());
            }
            if missing.len() == before {
                break;
            }
        }
        for mut facet in missing {
            let mut round = 0;
            while !self.facet_by_flips(&facet, true)? && !self.facet_by_edges(&facet) {
                round += 1;
                // Every other round, so that a cut always follows.
                if round % 2 == 1 && self.clear_skips(&facet.rim)? {
                    continue;
                }
                if round > CUTS {
                    return Err(TetraError::TriangleNotRecovered {
                        triangle: facet.orig,
                    });
                }
                if !self.cut_facet(&mut facet)? {
                    self.cut_cover(&mut facet)?;
                }
            }
        }
        Ok(())
    }

    /// Recover the inner edges of the cover of `facet`, which can be crossed
    /// by edges that end at a vertex of the facet, until the mesh has the
    /// facet in one way or another.
    fn facet_by_edges(&mut self, facet: &Facet) -> bool {
        let mut held = Vec::new();
        let mut found = false;
        for (p, q) in facet.inner_edges() {
            // An error is about an edge nobody asked for.
            for _ in 0..TRIALS {
                if !matches!(self.edge_by_flips(p, q, TRIALS), Ok(false))
                    || !matches!(self.assisted_flip(p, q), Ok(true))
                {
                    break;
                }
            }
            held.push(pair(p, q));
            found = matches!(self.facet_by_flips(facet, true), Ok(true));
            if found {
                break;
            }
        }
        if !found {
            for e in held {
                self.locked.remove(&e);
            }
        }
        found
    }

    /// Projection axis of input triangle `orig` and its turning sense there.
    fn view(&self, orig: u32) -> (usize, f64) {
        let [a, b, c] = self.triangles[orig as usize].map(|w| xyz(self.mesh.p(w)));
        let n = cross(sub(b, a), sub(c, a));
        let k = largest(n);
        (k, n[k].signum())
    }

    /// Exact test of whether `(a, b, c)` turns like the input triangle in
    /// the view.
    fn turns(&self, (k, sign): (usize, f64), a: u32, b: u32, c: u32) -> bool {
        let [a, b, c] = [a, b, c].map(|w| flat(self.mesh.p(w), k));
        orient2d(a, b, c) * sign > 0.0
    }

    /// Triangulate the polygon `rim` of input triangle `orig`.
    fn cover(&mut self, orig: u32, rim: &[u32]) -> Option<Vec<[u32; 3]>> {
        if let &[a, b, c] = rim {
            return Some(vec![[a, b, c]]);
        }
        let view = self.view(orig);
        let mut polygon = std::mem::take(&mut self.polygon);
        let found = polygon.solve(
            rim.len(),
            |i, k, j| {
                let v = [rim[i], rim[k], rim[j]];
                let p = v.map(|w| xyz(self.mesh.p(w)));
                let (e, f, g) = (sub(p[1], p[0]), sub(p[2], p[0]), sub(p[2], p[1]));
                (!self.in_line(v[0], v[1], v[2]) && self.turns(view, v[0], v[1], v[2])).then(|| {
                    Worth {
                        count: 0,
                        quality: norm(cross(e, f)) / (norm2(e) + norm2(f) + norm2(g)),
                    }
                })
            },
            |_, _| 0,
        );
        let cover = polygon.tris.iter().map(|t| t.map(|i| rim[i])).collect();
        self.polygon = polygon;
        found.map(|_| cover)
    }

    /// Mark the faces of the mesh that make up `facet`. With `flips`, first
    /// flip away what crosses it.
    fn facet_by_flips(&mut self, facet: &Facet, flips: bool) -> Result<bool, TetraError> {
        let mut trials = 0;
        loop {
            if self.mark_facet(facet) {
                return Ok(true);
            }
            if !flips {
                return Ok(false);
            }
            let crossing = self.edges_through(facet)?;
            if crossing.is_empty() {
                return Ok(false);
            }
            let count = |m: &Mesh, r: Option<u32>, p: u32, q: u32| {
                u32::from(r.is_none() && facet.hit(m, p, q).is_some())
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

    /// Mark the faces that make up `facet` and lock their edges, if they are
    /// all there.
    fn mark_facet(&mut self, facet: &Facet) -> bool {
        let mut faces = facet.cover.clone();
        if !faces
            .iter()
            .all(|v| self.mesh.find_face(v[0], v[1], v[2]).is_some())
        {
            let found = [false, true]
                .iter()
                .find_map(|&inside| self.faces_of(facet, inside));
            let Some(found) = found else {
                return false;
            };
            faces = found;
        }
        for v in faces {
            let Some((t, f)) = self.mesh.find_face(v[0], v[1], v[2]) else {
                return false;
            };
            self.mesh.set_mark(t, f, self.parts.len() as u32);
            self.parts.push(Part {
                v,
                orig: facet.orig,
            });
            for k in 0..3 {
                self.locked.insert(pair(v[k], v[(k + 1) % 3]));
            }
        }
        true
    }

    /// The mesh faces between the vertices of `facet` that cover it, found
    /// from its rim inwards. Flat tets between such vertices offer two ways;
    /// to fit together, the faces on the same side of them are taken
    /// everywhere: the outside, or the inside with `inside` set.
    fn faces_of(&mut self, facet: &Facet, inside: bool) -> Option<Vec<[u32; 3]>> {
        let rim = &facet.rim;
        if rim.len() == 3 && facet.inner.is_empty() {
            return None;
        }
        let view = self.view(facet.orig);
        let want = rim.len() + 2 * facet.inner.len() - 2;
        let mut faces: Vec<[u32; 3]> = Vec::with_capacity(want);
        // Directed edges that still need a face on their left.
        let mut open: Vec<(u32, u32)> = (0..rim.len())
            .map(|i| (rim[i], rim[(i + 1) % rim.len()]))
            .collect();
        let mut ring = Ring::default();
        while let Some((p, q)) = open.pop() {
            let t = self.mesh.edge_tet(p, q);
            if t == NONE || faces.len() == want {
                return None;
            }
            self.mesh.ring(t, p, q, &mut ring);
            let fits = |w: u32| facet.has(w) && !self.in_line(p, q, w) && self.turns(view, p, q, w);
            // The ring turns from the facet to the outside.
            let r = &ring.verts;
            let next = if inside { r.len() - 1 } else { 1 };
            let w = (0..r.len())
                .find(|&i| fits(r[i]) && !fits(r[(i + next) % r.len()]))
                .map(|i| r[i])?;
            faces.push([p, q, w]);
            for (x, y) in [(q, w), (w, p)] {
                if let Some(i) = open.iter().position(|&e| e == (x, y)) {
                    open.swap_remove(i);
                } else {
                    open.push((y, x));
                }
            }
        }
        (faces.len() == want).then_some(faces)
    }

    /// Three vertices of a facet are on one input edge.
    fn in_line(&self, a: u32, b: u32, c: u32) -> bool {
        let v = [a, b, c];
        let Some(&(p, q)) = v.iter().find_map(|x| self.chain.get(x)) else {
            return false;
        };
        v.iter()
            .all(|x| *x == p || *x == q || self.chain.get(x) == Some(&(p, q)))
    }

    /// Mesh edges through the inside of `facet`, whose own edges are all in
    /// the mesh.
    fn edges_through(&mut self, facet: &Facet) -> Result<Vec<(u32, u32)>, TetraError> {
        let mut out = Vec::new();
        let mut known: DetHashSet<(u32, u32)> = DetHashSet::default();
        let mut done: DetHashSet<u32> = DetHashSet::default();
        let mut ring = Ring::default();
        let mut queue = Vec::new();
        let rim = &facet.rim;
        for i in 0..rim.len() {
            let (p, q) = (rim[i], rim[(i + 1) % rim.len()]);
            let t = self.mesh.edge_tet(p, q);
            if t != NONE {
                self.mesh.ring(t, p, q, &mut ring);
                queue.extend_from_slice(&ring.tets);
            }
        }
        let mut star = Vec::new();
        for &v in &facet.inner {
            self.mesh.star(v, &mut star);
            queue.extend_from_slice(&star);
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
                if known.contains(&pair(p, q)) {
                    continue;
                }
                let Some((_, hit)) = facet.hit(self.mesh, p, q) else {
                    continue;
                };
                // Its own edges are in the mesh, so nothing crosses them
                // unless the surface touches itself.
                if self.locked.contains(&pair(p, q)) || (hit != Hit::Inside && rim.len() == 3) {
                    return Err(TetraError::SelfIntersection {
                        first: facet.orig,
                        second: self.owner(p, q),
                    });
                }
                known.insert(pair(p, q));
                out.push((p, q));
                self.mesh.ring(t, p, q, &mut ring);
                queue.extend_from_slice(&ring.tets);
            }
        }
        Ok(out)
    }

    /// Put a point where a mesh edge pierces `facet`, with as much room around
    /// as possible. That edge is gone and every new one starts on the facet,
    /// so each point leaves one edge less in the way.
    fn cut_facet(&mut self, facet: &mut Facet) -> Result<bool, TetraError> {
        let mut at: Vec<(f64, V3, (u32, u32), usize)> = Vec::new();
        for (p, q) in self.edges_through(facet)? {
            let Some((i, _)) = facet.hit(self.mesh, p, q) else {
                continue;
            };
            let [a, b, c] = facet.cover[i].map(|w| xyz(self.mesh.p(w)));
            let (pp, pq) = (xyz(self.mesh.p(p)), xyz(self.mesh.p(q)));
            let (o, r) = (volume6(a, b, c, pp), volume6(a, b, c, pq));
            let x = axpy(pp, o / (o - r), sub(pq, pp));
            let n = cross(sub(b, a), sub(c, a));
            let area = |s, t| dot(cross(sub(s, x), sub(t, x)), n);
            let room = area(a, b).min(area(b, c)).min(area(c, a)) / norm(n);
            at.push((room, x, (p, q), i));
        }
        for i in 1..at.len() {
            let mut j = i;
            while j > 0 && at[j].0 > at[j - 1].0 {
                at.swap(j, j - 1);
                j -= 1;
            }
        }
        let mut ring = Ring::default();
        for (_, x, (p, q), i) in at {
            let t = self.mesh.edge_tet(p, q);
            self.mesh.ring(t, p, q, &mut ring);
            if let Ok(x) = self.insert_across(point(x), &ring.tets) {
                facet.inner.push(x);
                let [a, b, c] = facet.cover.swap_remove(i);
                facet.cover.extend([[a, b, x], [b, c, x], [c, a, x]]);
                self.count_helper(x)?;
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Put a point on a missing inner edge of the cover of `facet`.
    fn cut_cover(&mut self, facet: &mut Facet) -> Result<(), TetraError> {
        let failed = TetraError::TriangleNotRecovered {
            triangle: facet.orig,
        };
        let mut edges = facet.inner_edges();
        edges.retain(|&(p, q)| self.mesh.edge_tet(p, q) == NONE);
        let Some(&(p, q)) = edges.first() else {
            return Err(failed);
        };
        let x = self.cut_edge(p, q).map_err(|_| failed)?;
        facet.inner.push(x);
        let old = std::mem::take(&mut facet.cover);
        for t in old {
            let k = (0..3).find(|&k| {
                let e = (t[k], t[(k + 1) % 3]);
                e == (p, q) || e == (q, p)
            });
            if let Some(k) = k {
                let c = t[(k + 2) % 3];
                facet.cover.push([t[k], x, c]);
                facet.cover.push([x, t[(k + 1) % 3], c]);
            } else {
                facet.cover.push(t);
            }
        }
        Ok(())
    }
}
