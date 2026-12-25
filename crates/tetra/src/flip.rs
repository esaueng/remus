//! Local reconnections: the 2-3 flip and edge removal.
//!
//! Edge removal takes out the `n` tets around an edge and fills the hole with
//! `2 n - 4` tets on the best triangulation of the ring, found by dynamic
//! programming over sub-polygons (G. T. Klincsek, "Minimal triangulations of
//! polygonal domains", Annals of Discrete Mathematics 9, 1980; J. R.
//! Shewchuk, "Two discrete optimization algorithms for the topological
//! improvement of tetrahedral meshes", 2002). The 3-2 and 4-4 flips are its
//! smallest cases. L. A. Freitag and C. Ollivier-Gooch, "Tetrahedral mesh
//! improvement using swapping and smoothing", IJNME 40, 1997, describe how
//! the flips are combined.

use crate::mesh::{Mesh, NONE, Ring, code_face, code_tet};

/// Longest ring edge removal looks at.
pub const MAX_RING: usize = 16;

/// Worth of a sub-triangulation: `count` (lower is better) decides, `quality`
/// (a minimum, higher is better) breaks ties.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Worth {
    pub count: u32,
    pub quality: f64,
}

impl Worth {
    pub const FREE: Self = Self {
        count: 0,
        quality: f64::INFINITY,
    };

    pub fn better(self, other: Self) -> bool {
        self.count < other.count || (self.count == other.count && self.quality > other.quality)
    }

    const fn join(self, other: Self) -> Self {
        Self {
            count: self.count + other.count,
            quality: self.quality.min(other.quality),
        }
    }
}

/// Reusable tables for [`Polygon::solve`].
#[derive(Default)]
pub struct Polygon {
    best: Vec<Option<(Worth, usize)>>,
    /// Triangles of the last solution, corner positions ascending.
    pub tris: Vec<[usize; 3]>,
}

impl Polygon {
    /// Best triangulation of the polygon `0..n`. `tri(i, k, j)` with
    /// `i < k < j` prices a triangle (`None`: not allowed) and `chord(i, j)`
    /// adds a count for an inner chord.
    pub fn solve(
        &mut self,
        n: usize,
        mut tri: impl FnMut(usize, usize, usize) -> Option<Worth>,
        mut chord: impl FnMut(usize, usize) -> u32,
    ) -> Option<Worth> {
        self.tris.clear();
        if n < 3 {
            return None;
        }
        self.best.clear();
        self.best.resize(n * n, None);
        for i in 0..n - 1 {
            self.best[i * n + i + 1] = Some((Worth::FREE, i));
        }
        for len in 2..n {
            for i in 0..n - len {
                let j = i + len;
                let mut best: Option<(Worth, usize)> = None;
                for k in i + 1..j {
                    let (Some((left, _)), Some((right, _))) =
                        (self.best[i * n + k], self.best[k * n + j])
                    else {
                        continue;
                    };
                    let parts = left.join(right);
                    if best.is_some_and(|(b, _)| !parts.better(b)) {
                        continue;
                    }
                    let Some(own) = tri(i, k, j) else { continue };
                    let total = parts.join(own);
                    if best.is_none_or(|(b, _)| total.better(b)) {
                        best = Some((total, k));
                    }
                }
                if let Some((worth, _)) = &mut best
                    && len < n - 1
                {
                    worth.count += chord(i, j);
                }
                self.best[i * n + j] = best;
            }
        }
        let (worth, _) = self.best[n - 1]?;
        let mut stack = vec![(0, n - 1)];
        while let Some((i, j)) = stack.pop() {
            if j - i < 2 {
                continue;
            }
            let (_, k) = self.best[i * n + j]?;
            self.tris.push([i, k, j]);
            stack.push((i, k));
            stack.push((k, j));
        }
        Some(worth)
    }
}

/// The three tets of a 2-3 flip on face `f` of `t`, or `None` on the hull or
/// a marked face. Orientation is not checked. The new edge comes first.
pub fn flip23(mesh: &Mesh, t: u32, f: usize) -> Option<([u32; 2], [[u32; 4]; 3])> {
    let c = mesh.adj(t, f);
    if c == NONE || mesh.mark(t, f) != NONE {
        return None;
    }
    let d = mesh.tet(t)[f];
    let e = mesh.tet(code_tet(c))[code_face(c)];
    let [x, y, z] = mesh.face(t, f);
    Some(([d, e], [[x, y, e, d], [y, z, e, d], [z, x, e, d]]))
}

/// Tets that replace the ring of `(u, v)` for ring triangles `tris`.
pub fn ring_tets(u: u32, v: u32, verts: &[u32], tris: &[[usize; 3]], out: &mut Vec<[u32; 4]>) {
    out.clear();
    for &[i, j, k] in tris {
        let (a, b, c) = (verts[i], verts[j], verts[k]);
        out.push([a, b, c, v]);
        out.push([b, a, c, u]);
    }
}

/// The ring of `(u, v)` can be re-meshed: closed, not too long, and without
/// marked faces.
pub fn removable(mesh: &Mesh, u: u32, v: u32, ring: &Ring) -> bool {
    ring.closed
        && ring.tets.len() >= 3
        && ring.tets.len() <= MAX_RING
        && ring.tets.iter().all(|&t| {
            let c = mesh.tet(t);
            (0..4).all(|f| c[f] == u || c[f] == v || mesh.mark(t, f) == NONE)
        })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp)]
    use super::*;

    #[test]
    fn the_polygon_solver_finds_the_best_triangulation() {
        // Fan from vertex 2 is the only one whose triangles all score 1.
        let mut p = Polygon::default();
        let worth = p
            .solve(
                6,
                |i, k, j| {
                    Some(Worth {
                        count: 0,
                        quality: if [i, k, j].contains(&2) { 1.0 } else { 0.5 },
                    })
                },
                |_, _| 0,
            )
            .unwrap();
        assert!((worth.quality - 1.0).abs() < 1e-15);
        assert_eq!(p.tris.len(), 4);
        assert!(p.tris.iter().all(|t| t.contains(&2)));
    }

    #[test]
    fn chord_counts_outrank_quality() {
        let mut p = Polygon::default();
        let worth = p
            .solve(
                4,
                |i, k, j| {
                    Some(Worth {
                        count: 0,
                        quality: if [i, k, j].contains(&0) && [i, k, j].contains(&2) {
                            1.0
                        } else {
                            0.1
                        },
                    })
                },
                |i, j| u32::from((i, j) == (0, 2)),
            )
            .unwrap();
        assert_eq!(worth.count, 0);
        assert!((worth.quality - 0.1).abs() < 1e-15);
    }

    #[test]
    fn a_polygon_without_a_valid_triangle_has_no_solution() {
        let mut p = Polygon::default();
        assert!(p.solve(5, |_, _, _| None, |_, _| 0).is_none());
    }
}
