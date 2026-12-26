//! The finished surface mesh and its checks.

use remus_math::det_hash::{DetHashSet, DetLookupHashMap};
use remus_math::vec::{Point3, Vec3};
use remus_operations::measure::solid_volume;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;

use crate::carrier::{EdgeCarrier, FaceCarrier, distance};
use crate::crossing::crossing_pairs;
use crate::remesh::remesh;
use crate::seed::{seed_solid, split_node};
use crate::size::{SizeDemand, SizeField};
use crate::work::{Kind, Sides, Work, settle_point, shape};
use crate::{MeshError, MeshOptions, SurfaceDefect};

/// Relative disagreement with the exact volume that the surface with curved
/// edges may have. Flat triangles are further off by design.
pub(crate) const VOLUME_TOL: f64 = 0.01;

/// How far a node may be from the exact surface of one of its faces, as a
/// part of the element size there. Faces and edges of imported parts meet
/// within a tolerance; an edge further away than this is not on its face.
const OFF_SURFACE_TOL: f64 = 0.01;

/// Mesh edges along one edge of the solid.
#[derive(Debug, Clone)]
pub struct CurveNodes {
    /// The exact edge.
    pub edge: EdgeId,
    /// Its geometry.
    pub carrier: EdgeCarrier,
    /// The faces on both sides, as indices into [`SurfaceMesh::faces`].
    pub faces: [u32; 2],
    /// Nodes from one end to the other.
    pub nodes: Vec<u32>,
    /// Arc length of each node.
    pub s: Vec<f64>,
}

/// A closed triangle mesh of a solid's boundary on exact geometry.
#[derive(Debug)]
pub struct SurfaceMesh<'a> {
    /// The solid's faces; `tags` index into this.
    pub faces: Vec<FaceId>,
    /// Their exact surfaces.
    pub carriers: Vec<FaceCarrier<'a>>,
    /// Node positions.
    pub positions: Vec<Point3>,
    /// The faces each node lies on, with its parameters and normal there.
    pub sides: Vec<Sides>,
    /// Triangles, counter-clockwise seen from outside.
    pub triangles: Vec<[u32; 3]>,
    /// Face index per triangle.
    pub tags: Vec<u32>,
    /// Nodes along the edges between faces.
    pub curves: Vec<CurveNodes>,
    /// Middle node of every mesh edge, on the exact edge or face it belongs
    /// to, keyed by the edge's nodes in ascending order.
    pub middles: DetLookupHashMap<(u32, u32), Point3>,
    /// The size field the mesh was made for, usable inside the solid as well.
    pub size: SizeField,
    /// What the checks measured.
    pub report: SurfaceReport,
}

/// Measurements taken by the checks.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct SurfaceReport {
    /// Exact volume of the solid.
    pub exact_volume: f64,
    /// Volume enclosed by the flat triangles.
    pub flat_volume: f64,
    /// Volume enclosed by the triangles with curved edges.
    pub curved_volume: f64,
    /// Largest distance of a node from the exact surface of any of its faces.
    pub off_surface: f64,
    /// Worst triangle shape, 1 for equilateral.
    pub min_shape: f64,
    /// Number of separate closed surfaces: one per lump and one per void.
    pub shells: usize,
    /// Separate pieces of material. More than one only when the options allow
    /// it.
    pub lumps: usize,
}

/// Mesh the boundary of `solid`.
///
/// # Errors
/// Refuses instead of returning a mesh that fails a check: see [`MeshError`].
pub fn mesh_surface<'a>(
    topo: &'a Topology,
    solid: SolidId,
    options: &MeshOptions,
) -> Result<SurfaceMesh<'a>, MeshError> {
    mesh_surface_with(topo, solid, options, &[])
}

/// [`mesh_surface`] with further size demands.
pub(crate) fn mesh_surface_with<'a>(
    topo: &'a Topology,
    solid: SolidId,
    options: &MeshOptions,
    extra: &[SizeDemand],
) -> Result<SurfaceMesh<'a>, MeshError> {
    options.validate()?;
    let seed = seed_solid(topo, solid, options.max_size)?;
    let lumps = count_lumps(&shell_volumes(&seed.positions, &seed.triangles));
    if lumps > 1 && !options.separate_lumps {
        return Err(MeshError::SeparateLumps { count: lumps });
    }
    let mut work = remesh(seed, options, extra)?;
    for v in 0..work.pos.len() {
        if matches!(work.kind[v], Kind::Fixed | Kind::Curve { .. }) {
            work.settle(v as u32);
        }
    }
    let exact = solid_volume(topo, solid, 0.002 * options.max_size)?;
    finish(solid_faces(topo, solid)?, work, exact)
}

/// Compact the edited mesh and check it.
fn finish(faces: Vec<FaceId>, work: Work<'_>, exact: f64) -> Result<SurfaceMesh<'_>, MeshError> {
    let mut new_id = vec![u32::MAX; work.pos.len()];
    let mut positions = Vec::new();
    let mut sides = Vec::new();
    let mut triangles = Vec::with_capacity(work.live());
    let mut tags = Vec::with_capacity(work.live());
    // Order the triangles by face, so that a face is one contiguous run.
    let mut order: Vec<Vec<u32>> = vec![Vec::new(); work.faces.len()];
    for t in 0..work.tris.len() {
        if work.is_live(t) {
            order[work.tags[t] as usize].push(t as u32);
        }
    }
    for t in order.into_iter().flatten() {
        let tri = work.tris[t as usize].map(|v| {
            let slot = &mut new_id[v as usize];
            if *slot == u32::MAX {
                *slot = positions.len() as u32;
                positions.push(work.pos[v as usize]);
                sides.push(work.sides[v as usize].clone());
            }
            *slot
        });
        triangles.push(tri);
        tags.push(work.tags[t as usize]);
    }
    debug_assert!(
        work.kind
            .iter()
            .zip(&new_id)
            .all(|(k, &i)| { (*k == Kind::Dead) == (i == u32::MAX) })
    );
    let curves = work
        .chains
        .into_iter()
        .map(|c| CurveNodes {
            edge: c.edge,
            carrier: c.carrier,
            faces: c.faces,
            nodes: c.nodes.iter().map(|&v| new_id[v as usize]).collect(),
            s: c.s,
        })
        .collect();
    let mut mesh = SurfaceMesh {
        faces,
        carriers: work.faces,
        positions,
        sides,
        triangles,
        tags,
        curves,
        middles: DetLookupHashMap::default(),
        size: work.field,
        report: SurfaceReport {
            exact_volume: exact,
            ..SurfaceReport::default()
        },
    };
    mesh.middles = mesh.middle_nodes();
    mesh.check().map_err(MeshError::BadSurface)?;
    Ok(mesh)
}

impl SurfaceMesh<'_> {
    fn middle_nodes(&self) -> DetLookupHashMap<(u32, u32), Point3> {
        let mut out = DetLookupHashMap::default();
        for curve in &self.curves {
            for i in 1..curve.nodes.len() {
                let (a, b) = (curve.nodes[i - 1], curve.nodes[i]);
                let mid = curve.carrier.at(f64::midpoint(curve.s[i - 1], curve.s[i]));
                let tags = curve.faces.map(|f| {
                    let foot = self.carriers[f as usize].project(mid, None);
                    (f, foot.map_or((0.0, 0.0), |f| f.uv))
                });
                let limit = 1e-3 * (curve.s[i] - curve.s[i - 1]);
                let mid = settle_point(&self.carriers, &tags, mid, limit);
                out.insert((a.min(b), a.max(b)), mid);
            }
        }
        for (tri, &tag) in self.triangles.iter().zip(&self.tags) {
            for k in 0..3 {
                let (a, b) = (tri[k], tri[(k + 1) % 3]);
                let key = (a.min(b), a.max(b));
                if out.contains_key(&key) {
                    continue;
                }
                let (p, q) = (
                    self.positions[key.0 as usize],
                    self.positions[key.1 as usize],
                );
                let mid = p + (q - p) * 0.5;
                let carrier = &self.carriers[tag as usize];
                let on = if carrier.is_planar() {
                    mid
                } else {
                    carrier.project(mid, None).map_or(mid, |f| f.point)
                };
                out.insert(key, on);
            }
        }
        out
    }

    /// Check the mesh and fill in the report.
    ///
    /// # Errors
    /// Returns the first defect found.
    pub fn check(&mut self) -> Result<(), SurfaceDefect> {
        let nodes = self.positions.len();
        // Every edge shared by exactly two triangles that run it both ways.
        let mut directed: DetHashSet<(u32, u32)> = DetHashSet::default();
        let mut open = 0;
        for t in &self.triangles {
            for k in 0..3 {
                open += usize::from(!directed.insert((t[k], t[(k + 1) % 3])));
            }
        }
        open += directed
            .iter()
            .filter(|&&(a, b)| !directed.contains(&(b, a)))
            .count();
        if open > 0 {
            return Err(SurfaceDefect::OpenEdges { count: open });
        }
        if let Some(node) = split_node(nodes, &self.triangles) {
            return Err(SurfaceDefect::SplitNode { node });
        }
        let mut used = vec![false; nodes];
        let mut places: DetHashSet<[u64; 3]> = DetHashSet::default();
        for &v in self.triangles.iter().flatten() {
            used[v as usize] = true;
        }
        let stray = used.iter().filter(|u| !**u).count()
            + self
                .positions
                .iter()
                .filter(|p| !places.insert(p.0.map(|c| (c + 0.0).to_bits())))
                .count();
        if stray > 0 {
            return Err(SurfaceDefect::StrayNodes { count: stray });
        }
        let mut seen = vec![false; self.faces.len()];
        for &tag in &self.tags {
            seen[tag as usize] = true;
        }
        if let Some(face) = seen.iter().position(|s| !s) {
            return Err(SurfaceDefect::EmptyFace { face: face as u32 });
        }

        self.report.off_surface = 0.0;
        for (node, (&p, sides)) in self.positions.iter().zip(&self.sides).enumerate() {
            for side in sides {
                let away = self.carriers[side.tag as usize]
                    .project(p, Some(side.uv))
                    .map_or(f64::INFINITY, |f| distance(f.point, p));
                if away > OFF_SURFACE_TOL * self.size.at(p) {
                    return Err(SurfaceDefect::OffSurface {
                        node: node as u32,
                        face: side.tag,
                        distance: away,
                    });
                }
                self.report.off_surface = self.report.off_surface.max(away);
            }
        }
        // Every triangle's corners must list its face, or the loop above
        // would not have seen them.
        self.report.min_shape = f64::INFINITY;
        for (i, (t, &tag)) in self.triangles.iter().zip(&self.tags).enumerate() {
            let on = t.map(|v| self.sides[v as usize].iter().find(|s| s.tag == tag));
            if let Some(k) = on.iter().position(Option::is_none) {
                return Err(SurfaceDefect::OffSurface {
                    node: t[k],
                    face: tag,
                    distance: f64::INFINITY,
                });
            }
            let [a, b, c] = t.map(|v| self.positions[v as usize]);
            let q = shape(a, b, c);
            self.report.min_shape = self.report.min_shape.min(q);
            let normal = (b - a).cross(c - a);
            let middle = a + ((b - a) + (c - a)) * (1.0 / 3.0);
            let exact = self.carriers[tag as usize]
                .project(middle, on[0].map(|s| s.uv))
                .and_then(|f| f.normal);
            if q <= 0.0 || exact.is_some_and(|n| normal.dot(n) <= 0.0) {
                return Err(SurfaceDefect::Orientation {
                    triangle: i as u32,
                    face: tag,
                });
            }
        }
        let crossings = crossing_pairs(&self.positions, &self.triangles, 1000);
        if let Some(&first) = crossings.first() {
            return Err(SurfaceDefect::SelfIntersection {
                count: crossings.len(),
                first,
            });
        }

        let shells = shell_volumes(&self.positions, &self.triangles);
        self.report.shells = shells.len();
        self.report.lumps = count_lumps(&shells);
        let origin = self.positions[0];
        self.report.flat_volume = self
            .triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|v| self.positions[v as usize] - origin);
                a.dot(b.cross(c)) / 6.0
            })
            .sum();
        let middles = &self.middles;
        self.report.curved_volume = self
            .triangles
            .iter()
            .map(|t| {
                let p = t.map(|v| self.positions[v as usize] - origin);
                let m = [0, 1, 2].map(|k| {
                    let (a, b) = (t[k], t[(k + 1) % 3]);
                    middles
                        .get(&(a.min(b), a.max(b)))
                        .map_or(Vec3::new(0.0, 0.0, 0.0), |&m| m - origin)
                });
                curved_cone_volume(p, m)
            })
            .sum();
        let exact = self.report.exact_volume;
        let enclosed = self.report.curved_volume;
        if (enclosed - exact).abs() > VOLUME_TOL * exact.abs() || self.report.flat_volume <= 0.0 {
            return Err(SurfaceDefect::Volume { enclosed, exact });
        }
        Ok(())
    }
}

fn count_lumps(shells: &[f64]) -> usize {
    shells.iter().filter(|v| **v > 0.0).count()
}

/// Signed volume of every separate closed surface, in the order of their
/// first nodes: positive around a lump of material, negative around a void.
fn shell_volumes(positions: &[Point3], triangles: &[[u32; 3]]) -> Vec<f64> {
    let mut parent: Vec<u32> = (0..positions.len() as u32).collect();
    for t in triangles {
        for k in 1..3 {
            let (a, b) = (root(&mut parent, t[0]), root(&mut parent, t[k]));
            parent[a.max(b) as usize] = a.min(b);
        }
    }
    let mut volume = vec![0.0; positions.len()];
    for t in triangles {
        // From a point of the shell itself, to lose as few digits as possible.
        let shell = root(&mut parent, t[0]) as usize;
        let [a, b, c] = t.map(|v| positions[v as usize] - positions[shell]);
        volume[shell] += a.dot(b.cross(c)) / 6.0;
    }
    (0..positions.len())
        .filter(|&v| parent[v] as usize == v)
        .map(|v| volume[v])
        .collect()
}

/// Representative of `v` in a union-find forest.
pub(crate) fn root(parent: &mut [u32], mut v: u32) -> u32 {
    while parent[v as usize] != v {
        parent[v as usize] = parent[parent[v as usize] as usize];
        v = parent[v as usize];
    }
    v
}

/// Signed volume between the origin and a six-node triangle: corners `p`,
/// middle nodes `m` of the edges 01, 12 and 20.
///
/// The integrand is a polynomial of degree four in the triangle, so the
/// six-point rule of degree four (Dunavant 1985) is exact.
#[must_use]
pub fn curved_cone_volume(p: [Vec3; 3], m: [Vec3; 3]) -> f64 {
    const RULE: [(f64, f64); 2] = [
        (0.445_948_490_915_965, 0.223_381_589_678_011),
        (0.091_576_213_509_771, 0.109_951_743_655_322),
    ];
    let mut sum = 0.0;
    for (a, w) in RULE {
        let b = 2.0_f64 * -a + 1.0;
        for [l0, l1, l2] in [[b, a, a], [a, b, a], [a, a, b]] {
            let shape = [
                l0 * (2.0 * l0 - 1.0),
                l1 * (2.0 * l1 - 1.0),
                l2 * (2.0 * l2 - 1.0),
                4.0 * l0 * l1,
                4.0 * l1 * l2,
                4.0 * l2 * l0,
            ];
            // Derivatives along the first and second barycentric directions,
            // l1 and l2 with l0 = 1 - l1 - l2.
            let d1 = [
                1.0 - 4.0 * l0,
                4.0 * l1 - 1.0,
                0.0,
                4.0 * (l0 - l1),
                4.0 * l2,
                -4.0 * l2,
            ];
            let d2 = [
                1.0 - 4.0 * l0,
                0.0,
                4.0 * l2 - 1.0,
                -4.0 * l1,
                4.0 * l1,
                4.0 * (l0 - l2),
            ];
            let nodes = [p[0], p[1], p[2], m[0], m[1], m[2]];
            let mix = |c: &[f64; 6]| {
                nodes
                    .iter()
                    .zip(c)
                    .fold(Vec3::new(0.0, 0.0, 0.0), |s, (&n, &c)| s + n * c)
            };
            sum += w * mix(&shape).dot(mix(&d1).cross(mix(&d2)));
        }
    }
    sum / 6.0
}
