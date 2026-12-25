//! Flips that need a new vertex on one or both sides.

use crate::climb::{climb, worst_at};
use crate::error::TetraError;
use crate::exact::{Hit, segment_triangle};
use crate::geom::{V3, add, axpy, cross, dot, norm, norm2, orient, point, scale, sub, unit, xyz};
use crate::mesh::{Mesh, NONE, Ring, code_face, code_tet, pair};
use crate::recover::{Crossing, Recovery, crossed_by};
use remus_math::vec::Point3;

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

impl Recovery<'_> {
    /// Turn a crossing edge `(u, v)` into the other diagonal `(p, q)` of the
    /// tets around it, with a new vertex on each side where the ring between
    /// `p` and `q` is too long for a plain flip. Flat and nearly flat parts of
    /// a surface, where the wrong diagonals of the Delaunay mesh sit under
    /// many long tets, need this; the new vertices lie inside (or outside)
    /// the material and never on the surface.
    ///
    /// Takes the flip that removes most crossings of `(a, b)`, if any does.
    pub fn assisted_flip(&mut self, a: u32, b: u32) -> Result<bool, TetraError> {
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
            // The ring vertex between the two, if there is just one and it
            // sees both faces; else a new vertex, which sees the ring too.
            let middle = r[(from + 1) % n];
            let sees = |w: u32| {
                faces
                    .iter()
                    .all(|&[x, y, z]| self.mesh.positive([x, y, z, w]))
            };
            let apex = if steps < 2 {
                return None;
            } else if steps == 2 && sees(middle) {
                middle
            } else {
                for k in 0..steps {
                    let (x, y) = (r[(from + k) % n], r[(from + k + 1) % n]);
                    faces.push([v, y, x]);
                    faces.push([u, x, y]);
                }
                let x = self.place_apex(&faces, u, v, s, e)?;
                out.points.push(x);
                first + out.points.len() as u32 - 1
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
}
