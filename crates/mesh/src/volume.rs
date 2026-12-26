//! Solid meshes: the checked surface mesh filled with tetrahedra.

use remus_math::det_hash::DetHashSet;
use remus_math::predicates::orient3d;
use remus_math::vec::{Point3, Vec3};
use remus_tetra::{TetraOptions, TetraReport, TriangleSurface, tetrahedralize};

use crate::attempt::Coarsening;
use crate::carrier::distance;
use crate::surface::{SurfaceMesh, root};
use crate::{MeshError, MeshOptions, VolumeDefect};

/// A checked mesh of four-node tetrahedra.
#[derive(Debug)]
pub struct SolidMesh<'a> {
    /// The boundary. Its nodes are the first nodes of the solid mesh.
    pub surface: SurfaceMesh<'a>,
    /// Node positions: the surface nodes, then the inside nodes.
    pub positions: Vec<Point3>,
    /// Tetrahedra with positive volume `(b - a) x (c - a) . (d - a)`.
    pub tets: Vec<[u32; 4]>,
    /// What filling the solid took.
    pub fill: TetraReport,
    /// Set when the sizes were enlarged to stay within the node limit.
    pub coarsened: Option<Coarsening>,
}

/// Fill a surface mesh with tetrahedra.
///
/// # Errors
/// Refuses when the inside cannot be filled, the result fails a check, or it
/// certainly has more nodes than the options allow.
pub fn fill_surface<'a>(
    surface: SurfaceMesh<'a>,
    options: &MeshOptions,
) -> Result<SolidMesh<'a>, MeshError> {
    let input = TriangleSurface {
        positions: surface.positions.clone(),
        triangles: surface.triangles.clone(),
        tags: surface.tags.clone(),
    };
    let mut wanted = TetraOptions {
        target_size: Some(options.max_size),
        grading: options.growth.min(1.0),
        ..TetraOptions::default()
    };
    if let Some(nodes) = options.max_nodes {
        // Ten-node elements always have more nodes than elements.
        wanted.max_tets = wanted.max_tets.min(nodes);
    }
    let filled = tetrahedralize(&input, &wanted)?;
    let mesh = SolidMesh {
        surface,
        positions: filled.positions,
        tets: filled.tets,
        fill: filled.report,
        coarsened: None,
    };
    mesh.check().map_err(MeshError::BadVolume)?;
    Ok(mesh)
}

/// Signed inverse condition number of a tetrahedron: 1 for a regular one, 0
/// for a flat one, negative for a turned one.
///
/// With the edge matrix `J` and the edge matrix `W` of a regular tetrahedron,
/// `S = J W^-1` and the result is `3 sign(det S) / (|S| |S^-1|)` in Frobenius
/// norms (Freitag and Knupp, "Tetrahedral mesh improvement via optimization of
/// the element condition number", 2002).
#[must_use]
pub fn sicn(p: [Point3; 4]) -> f64 {
    let e = [p[1] - p[0], p[2] - p[0], p[3] - p[0]];
    // Columns of S, from the inverse of W = [[1, 1/2, 1/2], [0, s3/2, s3/6],
    // [0, 0, s6/3]].
    let (s3, s6) = (3.0_f64.sqrt(), 6.0_f64.sqrt());
    let s = [
        e[0],
        e[1] * (2.0 / s3) - e[0] * (1.0 / s3),
        e[2] * (3.0 / s6) - e[0] * (1.0 / s6) - e[1] * (1.0 / s6),
    ];
    let det = s[0].dot(s[1].cross(s[2]));
    let norm = |v: [Vec3; 3]| v.iter().map(|x| x.dot(*x)).sum::<f64>().sqrt();
    // The rows of the inverse are the cross products over the determinant.
    let adjugate = [s[1].cross(s[2]), s[2].cross(s[0]), s[0].cross(s[1])];
    let scale = norm(s) * norm(adjugate);
    if scale > 0.0 { 3.0 * det / scale } else { 0.0 }
}

impl SolidMesh<'_> {
    /// Corner positions of a tetrahedron.
    #[must_use]
    pub fn corners(&self, t: usize) -> [Point3; 4] {
        self.tets[t].map(|v| self.positions[v as usize])
    }

    /// Number of nodes of the ten-node mesh with these elements.
    ///
    /// One node per corner and edge. The edges follow from the Euler
    /// characteristic, which is half that of the boundary for any solid.
    #[must_use]
    pub fn ten_node_count(&self) -> usize {
        let (nodes, outer) = (self.positions.len(), self.surface.positions.len());
        let four_edges =
            4 * (nodes + self.tets.len()) + 3 * self.surface.triangles.len() - 2 * outer;
        nodes + four_edges / 4
    }

    /// Check the mesh without trusting how it was made.
    ///
    /// Tetrahedra that are all positive, whose shared faces match in pairs
    /// and whose free faces are exactly the closed surface, cover the inside
    /// once: a second layer would need more volume than the surface encloses,
    /// and that is checked too.
    ///
    /// # Errors
    /// Returns the first defect found.
    pub fn check(&self) -> Result<(), VolumeDefect> {
        let nodes = self.positions.len();
        let mut used = vec![false; nodes];
        let mut faces: DetHashSet<[u32; 3]> = DetHashSet::default();
        let mut parent: Vec<u32> = (0..nodes as u32).collect();
        let mut volume = 0.0;
        for (i, tet) in self.tets.iter().enumerate() {
            if tet.iter().any(|&v| v as usize >= nodes) {
                return Err(VolumeDefect::Orientation { tet: i as u32 });
            }
            let [a, b, c, d] = self.corners(i);
            // The exact sign; `orient3d` is negative for a positive tet.
            if orient3d(a, b, c, d) >= 0.0 {
                return Err(VolumeDefect::Orientation { tet: i as u32 });
            }
            volume += (b - a).cross(c - a).dot(d - a) / 6.0;
            let [a, b, c, d] = *tet;
            for v in tet {
                used[*v as usize] = true;
                let (x, y) = (root(&mut parent, a), root(&mut parent, *v));
                parent[x.max(y) as usize] = x.min(y);
            }
            // Faces seen from outside the tet; a neighbour lists the same
            // face the other way round and both drop out.
            for f in [[a, c, b], [a, b, d], [b, c, d], [a, d, c]] {
                let turned = first_low([f[0], f[2], f[1]]);
                if !faces.remove(&turned) && !faces.insert(first_low(f)) {
                    return Err(VolumeDefect::Boundary { count: 1 });
                }
            }
        }
        let missing = self
            .surface
            .triangles
            .iter()
            .filter(|t| !faces.remove(&first_low(**t)))
            .count();
        if missing + faces.len() > 0 {
            return Err(VolumeDefect::Boundary {
                count: missing + faces.len(),
            });
        }
        let mut places: DetHashSet<[u64; 3]> = DetHashSet::default();
        let stray = used.iter().filter(|u| !**u).count()
            + self
                .positions
                .iter()
                .filter(|p| !places.insert(p.0.map(|c| (c + 0.0).to_bits())))
                .count();
        if stray > 0 {
            return Err(VolumeDefect::StrayNodes { count: stray });
        }
        let moved = self
            .surface
            .positions
            .iter()
            .zip(&self.positions)
            .any(|(a, b)| distance(*a, *b) > 0.0);
        if moved || nodes < self.surface.positions.len() {
            return Err(VolumeDefect::MovedBoundary);
        }
        let enclosed = self.surface.report.flat_volume;
        if (volume - enclosed).abs() > 1e-9 * enclosed.abs() {
            return Err(VolumeDefect::Volume {
                filled: volume,
                enclosed,
            });
        }
        let pieces = (0..nodes).filter(|&v| parent[v] as usize == v).count();
        if pieces != self.surface.report.lumps {
            return Err(VolumeDefect::Pieces { count: pieces });
        }
        Ok(())
    }
}

/// Rotate a triangle so that its lowest node comes first.
fn first_low(t: [u32; 3]) -> [u32; 3] {
    if t[0] < t[1] && t[0] < t[2] {
        t
    } else if t[1] < t[2] {
        [t[1], t[2], t[0]]
    } else {
        [t[2], t[0], t[1]]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sicn_of_known_shapes() {
        let s = 0.5_f64.sqrt();
        let regular = [
            Point3::new(1.0, 0.0, -s),
            Point3::new(-1.0, 0.0, -s),
            Point3::new(0.0, 1.0, s),
            Point3::new(0.0, -1.0, s),
        ];
        assert!((sicn(regular).abs() - 1.0).abs() < 1e-14);
        // Swapping two corners flips the sign and nothing else.
        let mut turned = regular;
        turned.swap(0, 1);
        assert!((sicn(regular) + sicn(turned)).abs() < 1e-14);
        // The corner of a cube, J = I: |W^-1| = sqrt(9/2) and |W| = sqrt(3)
        // give 3 / sqrt(27/2).
        let corner = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, 1.0),
        ];
        assert!(
            (sicn(corner) - 3.0 / 13.5_f64.sqrt()).abs() < 1e-14,
            "{}",
            sicn(corner)
        );
        let flat = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
        ];
        assert!(sicn(flat).abs() < 1e-15);
    }
}
