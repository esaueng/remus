//! The input surface: checks, shells and local sizes.

use remus_math::det_hash::DetHashMap;
use remus_math::predicates::orient2d;
use remus_math::vec::{Point2, Point3};

use crate::error::TetraError;
use crate::geom::{cross, dot, norm, sub, xyz};
use crate::mesh::triple;

/// A closed triangle surface around the material to fill.
///
/// Triangles turn counter-clockwise seen from outside the material. Several
/// shells are allowed: separate bodies, and cavities, whose triangles face
/// into the cavity. Every edge must be shared by exactly two triangles.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct TriangleSurface {
    /// Vertex positions. All must be used.
    pub positions: Vec<Point3>,
    /// Corner indices.
    pub triangles: Vec<[u32; 3]>,
    /// One tag per triangle, handed back with it.
    pub tags: Vec<u32>,
}

/// What the checks found out about a surface.
pub struct SurfaceFacts {
    /// Enclosed volume, cavities taken off.
    pub volume: f64,
    /// Sum of the absolute shell volumes, the scale of rounding in `volume`.
    pub gross: f64,
    /// Shells that enclose material (positive volume).
    pub bodies: usize,
    /// Size of the triangles around each vertex.
    #[allow(dead_code)] // read by the inside-point stage
    pub size: Vec<f64>,
}

impl TriangleSurface {
    fn corners(&self, t: usize) -> [Point3; 3] {
        self.triangles[t].map(|v| self.positions[v as usize])
    }

    /// Check the surface and measure it.
    pub(crate) fn examine(&self) -> Result<SurfaceFacts, TetraError> {
        if self.triangles.is_empty() {
            return Err(TetraError::EmptySurface);
        }
        if self.tags.len() != self.triangles.len() {
            return Err(TetraError::TagCount {
                triangles: self.triangles.len(),
                tags: self.tags.len(),
            });
        }
        for (i, p) in self.positions.iter().enumerate() {
            if !xyz(*p).iter().all(|c| c.is_finite()) {
                return Err(TetraError::NonFinitePosition { vertex: i as u32 });
            }
        }
        let mut used = vec![false; self.positions.len()];
        let mut half: DetHashMap<(u32, u32), u32> = DetHashMap::default();
        let mut whole: DetHashMap<[u32; 3], u32> = DetHashMap::default();
        for (i, &v) in self.triangles.iter().enumerate() {
            let i = i as u32;
            for x in v {
                if x as usize >= self.positions.len() {
                    return Err(TetraError::IndexOutOfRange {
                        triangle: i,
                        vertex: x,
                    });
                }
                used[x as usize] = true;
            }
            if v[0] == v[1] || v[1] == v[2] || v[2] == v[0] || collinear(self.corners(i as usize)) {
                return Err(TetraError::DegenerateTriangle { triangle: i });
            }
            if let Some(first) = whole.insert(triple(v), i) {
                return Err(TetraError::SelfIntersection { first, second: i });
            }
            for k in 0..3 {
                let edge = [v[k], v[(k + 1) % 3]];
                if half.insert((edge[0], edge[1]), i).is_some() {
                    return Err(TetraError::NonManifoldEdge { triangle: i, edge });
                }
            }
        }
        if let Some(v) = used.iter().position(|&u| !u) {
            return Err(TetraError::UnusedPosition { vertex: v as u32 });
        }
        for (i, v) in self.triangles.iter().enumerate() {
            for k in 0..3 {
                let edge = [v[k], v[(k + 1) % 3]];
                if !half.contains_key(&(edge[1], edge[0])) {
                    return Err(TetraError::OpenEdge {
                        triangle: i as u32,
                        edge,
                    });
                }
            }
        }
        let shells = self.shell_volumes(&half);
        Ok(SurfaceFacts {
            volume: shells.iter().sum(),
            gross: shells.iter().map(|v| v.abs()).sum(),
            bodies: shells.iter().filter(|&&v| v > 0.0).count(),
            size: self.sizes(),
        })
    }

    /// Signed volume of each edge-connected shell.
    fn shell_volumes(&self, half: &DetHashMap<(u32, u32), u32>) -> Vec<f64> {
        let mut done = vec![false; self.triangles.len()];
        let mut volumes = Vec::new();
        for start in 0..self.triangles.len() {
            if done[start] {
                continue;
            }
            done[start] = true;
            let mut stack = vec![start as u32];
            // About a vertex of the shell, which keeps the terms small.
            let o = xyz(self.corners(start)[0]);
            let (mut sum, mut lost) = (0.0_f64, 0.0_f64);
            while let Some(t) = stack.pop() {
                let v = self.triangles[t as usize];
                let [a, b, c] = self.corners(t as usize).map(|p| sub(xyz(p), o));
                // Neumaier summation.
                let x = dot(cross(a, b), c) / 6.0;
                let s = sum + x;
                lost += if sum.abs() >= x.abs() {
                    (sum - s) + x
                } else {
                    (x - s) + sum
                };
                sum = s;
                for k in 0..3 {
                    if let Some(&n) = half.get(&(v[(k + 1) % 3], v[k]))
                        && !done[n as usize]
                    {
                        done[n as usize] = true;
                        stack.push(n);
                    }
                }
            }
            volumes.push(sum + lost);
        }
        volumes
    }

    /// Edge length of the equilateral triangle with the mean area of the
    /// triangles at each vertex. For well-shaped triangles that is their edge
    /// length; for long thin ones it lies between their length and width.
    fn sizes(&self) -> Vec<f64> {
        let mut sum = vec![(0.0, 0.0); self.positions.len()];
        for (i, v) in self.triangles.iter().enumerate() {
            let [a, b, c] = self.corners(i).map(xyz);
            let area = 0.5 * norm(cross(sub(b, a), sub(c, a)));
            for x in v {
                sum[*x as usize].0 += area;
                sum[*x as usize].1 += 1.0;
            }
        }
        sum.into_iter()
            .map(|(area, n): (f64, f64)| (area / n.max(1.0) * 2.309_401_076_758_503).sqrt())
            .collect()
    }
}

/// Three points are exactly on one line.
fn collinear(p: [Point3; 3]) -> bool {
    let p = p.map(xyz);
    (0..3).all(|k| {
        let flat = p.map(|v| Point2::new(v[(k + 1) % 3], v[(k + 2) % 3]));
        orient2d(flat[0], flat[1], flat[2]) == 0.0
    })
}
