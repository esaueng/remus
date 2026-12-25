//! Inside points at the wanted spacing.
//!
//! Points are placed from the surface inwards. A tet that is too large and
//! touches the surface or a finished tet gets a point on the axis of that
//! face, at the height that gives edges of the wanted length, and Delaunay
//! insertion connects it. This is the frontal Delaunay method of S. Rebay,
//! "Efficient unstructured mesh generation by means of Delaunay
//! triangulation and Bowyer-Watson algorithm", Journal of Computational
//! Physics 106, 1993, in three dimensions.
//!
//! The wanted edge length follows the surface triangles and goes to the
//! target with a bounded slope: at a new point it is the value nearest the
//! target that differs from no neighbour by more than `grading` times the
//! distance to it.

use std::collections::VecDeque;

use crate::error::TetraError;
use crate::geom::{Rng, V3, add, axpy, cross, dot, norm, norm2, point, scale, sub, unit, xyz};
use crate::insert::{Cavity, free_edges, locate};
use crate::mesh::{Mesh, NONE, code_tet};

/// Wanted edge length around vertices.
pub struct Sizes {
    pub at: Vec<f64>,
    target: f64,
    grading: f64,
}

impl Sizes {
    pub const fn new(at: Vec<f64>, target: f64, grading: f64) -> Self {
        Self {
            at,
            target,
            grading,
        }
    }

    /// Size at `x`, seen from some of the vertices around it.
    fn near(&self, mesh: &Mesh, x: V3, verts: impl Iterator<Item = u32>) -> f64 {
        let (mut low, mut high) = (0.0_f64, f64::INFINITY);
        for v in verts {
            let h = self.at[v as usize];
            let reach = self.grading * norm(sub(xyz(mesh.p(v)), x));
            low = low.max(h - reach);
            high = high.min(h + reach);
        }
        if low > high {
            f64::midpoint(low, high)
        } else {
            self.target.clamp(low, high)
        }
    }

    /// Give vertices added by other stages a size from their neighbours.
    pub fn complete(&mut self, mesh: &mut Mesh) {
        let mut star = Vec::new();
        for v in self.at.len() as u32..mesh.pos.len() as u32 {
            mesh.star(v, &mut star);
            let known = self.at.len() as u32;
            let around: Vec<u32> = star
                .iter()
                .flat_map(|&t| mesh.tet(t))
                .filter(|&w| w < known)
                .collect();
            let h = self.near(mesh, xyz(mesh.p(v)), around.into_iter());
            self.at.push(h);
        }
    }
}

/// Circumcentre of a tet relative to its first corner.
fn circumcentre(p: [V3; 4]) -> Option<V3> {
    let (a, b, c) = (sub(p[1], p[0]), sub(p[2], p[0]), sub(p[3], p[0]));
    let (bc, ca, ab) = (cross(b, c), cross(c, a), cross(a, b));
    let d = 2.0 * dot(a, bc);
    let x = scale(
        add(
            add(scale(bc, norm2(a)), scale(ca, norm2(b))),
            scale(ab, norm2(c)),
        ),
        1.0 / d,
    );
    x.iter().all(|v| v.is_finite()).then_some(x)
}

/// Circumcentre and circumradius of a triangle.
fn triangle_circle(p: [V3; 3]) -> (V3, f64) {
    let (a, b) = (sub(p[1], p[0]), sub(p[2], p[0]));
    let n = cross(a, b);
    let x = scale(
        add(scale(cross(b, n), -norm2(a)), scale(cross(a, n), norm2(b))),
        -0.5 / norm2(n),
    );
    (add(p[0], x), norm(x))
}

/// A tet is large enough to take a point when its circumradius exceeds this
/// times the wanted edge length (0.612 for a regular tet).
const LARGE: f64 = 0.85;

/// Closest a new point may come to a vertex, in wanted edge lengths.
const CLOSE: f64 = 0.70;

/// Closest a new point may come to a surface triangle.
const LOW: f64 = 0.42;

#[derive(Clone, Copy, PartialEq, Eq)]
enum State {
    /// Not looked at yet, or waiting for a finished neighbour.
    Open,
    /// Small enough, or no point fits.
    Done,
}

struct Refiner<'a> {
    mesh: &'a mut Mesh,
    sizes: &'a mut Sizes,
    state: Vec<State>,
    queue: VecDeque<u32>,
    cavity: Cavity,
    rng: Rng,
    max_tets: usize,
}

/// Add inside points until the tets have the wanted size.
///
/// # Errors
///
/// [`TetraError::WorkLimit`] when more than `max_tets` tets are needed.
pub fn refine(mesh: &mut Mesh, sizes: &mut Sizes, max_tets: usize) -> Result<(), TetraError> {
    sizes.complete(mesh);
    let mut r = Refiner {
        state: vec![State::Open; mesh.slots()],
        queue: mesh.live_tets().collect(),
        mesh,
        sizes,
        cavity: Cavity::default(),
        rng: Rng::new(0xF111),
        max_tets,
    };
    r.fill()
}

impl Refiner<'_> {
    fn fill(&mut self) -> Result<(), TetraError> {
        while let Some(t) = self.queue.pop_front() {
            if !self.mesh.alive(t) || self.state[t as usize] == State::Done {
                continue;
            }
            let v = self.mesh.tet(t);
            let p = v.map(|x| xyz(self.mesh.p(x)));
            let h = 0.25 * v.iter().map(|&x| self.sizes.at[x as usize]).sum::<f64>();
            let centre = circumcentre(p);
            if centre.is_some_and(|c| norm(c) <= LARGE * h) {
                self.finish(t);
                continue;
            }
            let Some(f) = self.front_face(t) else {
                continue; // comes back when a neighbour is done
            };
            let centre = centre.map(|c| add(p[0], c));
            if !self.place(t, f, centre)? {
                self.finish(t);
            }
        }
        Ok(())
    }

    /// Mark `t` done and wake its neighbours.
    fn finish(&mut self, t: u32) {
        self.state[t as usize] = State::Done;
        for f in 0..4 {
            let c = self.mesh.adj(t, f);
            if c != NONE && self.state[code_tet(c) as usize] == State::Open {
                self.queue.push_back(code_tet(c));
            }
        }
    }

    /// The face of `t` to build on: on the surface or next to a finished
    /// tet, the smallest one.
    fn front_face(&self, t: u32) -> Option<usize> {
        let mut best: Option<(f64, usize)> = None;
        for f in 0..4 {
            let c = self.mesh.adj(t, f);
            if c != NONE && self.state[code_tet(c) as usize] == State::Open {
                continue;
            }
            let (_, r) = triangle_circle(self.mesh.face(t, f).map(|v| xyz(self.mesh.p(v))));
            if best.is_none_or(|b| r < b.0) {
                best = Some((r, f));
            }
        }
        best.map(|b| b.1)
    }

    /// Try to insert a point over face `f` of `t`.
    fn place(&mut self, t: u32, f: usize, centre: Option<V3>) -> Result<bool, TetraError> {
        let face = self.mesh.face(t, f);
        let p = face.map(|v| xyz(self.mesh.p(v)));
        let n = unit(cross(sub(p[1], p[0]), sub(p[2], p[0])));
        let (foot, r) = triangle_circle(p);
        let mut h = face.iter().map(|&v| self.sizes.at[v as usize]).sum::<f64>() / 3.0;
        // No further than the circumcentre, so the face stays Delaunay.
        let limit = centre.map_or(f64::INFINITY, |c| dot(sub(c, foot), n));
        let mut x = foot;
        for _ in 0..2 {
            let edge = h.max(1.2 * r);
            let height = (edge * edge - r * r).sqrt().min(limit.max(0.5 * h));
            x = axpy(foot, height, n);
            h = self.sizes.near(self.mesh, x, face.iter().copied());
        }
        self.insert(x, t)
    }

    /// Insert `x` unless it is outside or too close to something.
    fn insert(&mut self, x: V3, hint: u32) -> Result<bool, TetraError> {
        let p = point(x);
        let Ok(seed) = locate(self.mesh, p, hint, &mut self.rng) else {
            return Ok(false);
        };
        if self.cavity.grow(self.mesh, p, seed, &free_edges).is_err() {
            return Ok(false);
        }
        let h = self
            .sizes
            .near(self.mesh, x, self.cavity.faces.iter().flatten().copied());
        let near = (CLOSE * h).powi(2);
        for f in &self.cavity.faces {
            let q = f.map(|v| xyz(self.mesh.p(v)));
            if q.iter().any(|&v| norm2(sub(v, x)) < near) {
                return Ok(false);
            }
        }
        for &t in &self.cavity.tets {
            for f in 0..4 {
                if self.mesh.adj(t, f) == NONE {
                    let q = self.mesh.face(t, f).map(|v| xyz(self.mesh.p(v)));
                    let n = unit(cross(sub(q[1], q[0]), sub(q[2], q[0])));
                    if dot(sub(x, q[0]), n) < LOW * h {
                        return Ok(false);
                    }
                }
            }
        }
        let v = self.mesh.add_vertex(p);
        if !self.cavity.fill(self.mesh, v) {
            self.mesh.pop_vertex();
            return Ok(false);
        }
        self.sizes.at.push(h);
        self.state.resize(self.mesh.slots(), State::Open);
        for i in 0..self.mesh.created().len() {
            let t = self.mesh.created()[i];
            self.state[t as usize] = State::Open;
            self.queue.push_back(t);
        }
        if self.mesh.len() > self.max_tets {
            return Err(TetraError::WorkLimit {
                what: "tets",
                limit: self.max_tets,
            });
        }
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    #[test]
    fn circumcentres_are_equidistant() {
        let p = [
            [0.1, 0.0, 0.2],
            [1.3, 0.1, 0.0],
            [0.2, 0.9, -0.1],
            [0.3, 0.2, 0.7],
        ];
        let c = add(p[0], circumcentre(p).unwrap());
        let r = norm(sub(p[0], c));
        for q in p {
            assert!((norm(sub(q, c)) - r).abs() < 1e-12);
        }
        let (c, r) = triangle_circle([p[0], p[1], p[2]]);
        for q in &p[..3] {
            assert!((norm(sub(*q, c)) - r).abs() < 1e-12);
        }
        let n = cross(sub(p[1], p[0]), sub(p[2], p[0]));
        assert!(dot(sub(c, p[0]), n).abs() < 1e-12);
    }
}
