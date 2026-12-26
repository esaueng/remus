//! Ten-node tetrahedra with middle nodes on the exact surface.
//!
//! The middle nodes of boundary edges go onto the exact edge or face, all
//! others stay in the middle. A ten-node tetrahedron with one curved side can
//! fold over even though its corners are fine, so every one is checked: the
//! determinant of its Jacobian is a cubic polynomial, and a cubic polynomial
//! in Bernstein form is positive wherever all its coefficients are, with
//! subdivision deciding the cases the coefficients leave open (Johnen, Remacle
//! and Geuzaine, "Geometrical validity of curvilinear finite elements", 2013).
//! That proves the sign everywhere in the element and not just at sample
//! points.
//!
//! An element that would fold gets straight edges again, one at a time and
//! only as many as it takes. Those middle nodes leave the exact surface, and
//! stresses near them lose accuracy. [`mesh_quadratic`] first tries smaller
//! elements there; [`QuadraticMesh::straightened`] lists the edges that
//! remain, with their place, face and distance. They always remain where two
//! faces touch at an angle of zero: no element between them can have both of
//! its sides curved.
//!
//! [`mesh_quadratic`]: crate::mesh_quadratic

use remus_math::det_hash::{DetHashSet, DetLookupHashMap};
use remus_math::vec::{Point3, Vec3};

use crate::carrier::distance;
use crate::surface::{VOLUME_TOL, curved_cone_volume};
use crate::volume::SolidMesh;
use crate::{MeshError, VolumeDefect};

/// Corners of the edge that carries middle node `4 + i`.
pub const TET_EDGES: [[usize; 2]; 6] = [[0, 1], [1, 2], [0, 2], [0, 3], [1, 3], [2, 3]];

/// Smallest value the Jacobian determinant may take anywhere in an element,
/// as a part of that of the element with straight edges.
const MIN_JACOBIAN: f64 = 0.05;

/// How often an element may be halved to decide the sign of its Jacobian.
const MAX_HALVINGS: usize = 12;

/// A checked mesh of ten-node tetrahedra.
#[derive(Debug, Clone, PartialEq)]
pub struct QuadraticMesh {
    /// The nodes of the four-node mesh, then the middle nodes.
    pub positions: Vec<Point3>,
    /// Four corners, then the middle nodes of the edges in [`TET_EDGES`].
    pub tets: Vec<[u32; 10]>,
    /// Boundary triangles: three corners counter-clockwise seen from outside,
    /// then the middle nodes of the edges 01, 12 and 20.
    pub triangles: Vec<[u32; 6]>,
    /// Face index per boundary triangle.
    pub tags: Vec<u32>,
    /// Boundary edges that had to stay straight to keep an element from
    /// folding.
    pub straightened: Vec<Straightened>,
    /// What the checks measured.
    pub report: QuadraticReport,
}

/// A boundary edge with its middle node on the straight line instead of the
/// exact surface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Straightened {
    /// The faces on both sides, as indices like [`QuadraticMesh::tags`];
    /// twice the same inside a face.
    pub faces: [u32; 2],
    /// Where the middle node would be on the exact surface.
    pub at: Point3,
    /// Distance from there to where it is.
    pub by: f64,
    /// Length of the edge.
    pub length: f64,
}

/// Measurements taken while curving the elements.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct QuadraticReport {
    /// Boundary edges whose middle node is off the straight line.
    pub curved_edges: usize,
    /// Boundary edges made straight again to keep an element from folding.
    pub straightened_edges: usize,
    /// Largest distance between a straightened middle node and the place on
    /// the exact surface it was moved from.
    pub straightened_by: f64,
    /// Smallest proven lower bound of the Jacobian determinant over all
    /// elements, as a part of that of the straight element.
    pub min_jacobian: f64,
    /// Sum of the curved element volumes.
    pub volume: f64,
}

impl SolidMesh<'_> {
    /// Turn the mesh into ten-node tetrahedra.
    ///
    /// # Errors
    /// Refuses when the curved elements do not add up to the volume inside the
    /// curved boundary, or miss the exact volume of the solid.
    pub fn to_quadratic(&self) -> Result<QuadraticMesh, MeshError> {
        let mesh = self.curve()?;
        mesh.check_exact(self.surface.report.exact_volume)?;
        Ok(mesh)
    }

    /// [`Self::to_quadratic`] without the comparison to the exact volume.
    pub(crate) fn curve(&self) -> Result<QuadraticMesh, MeshError> {
        let exact = &self.surface.middles;
        let mut positions = self.positions.clone();
        let mut middle: DetLookupHashMap<(u32, u32), u32> = DetLookupHashMap::default();
        // Per middle node: where the straight edge has it.
        let mut straight: Vec<Point3> = Vec::new();
        let mut ends: Vec<(u32, u32)> = Vec::new();
        let first = positions.len();
        let mut tets = Vec::with_capacity(self.tets.len());
        for t in &self.tets {
            let mut ten = [0; 10];
            ten[..4].copy_from_slice(t);
            for (i, [a, b]) in TET_EDGES.into_iter().enumerate() {
                let key = (t[a].min(t[b]), t[a].max(t[b]));
                ten[4 + i] = *middle.entry(key).or_insert_with(|| {
                    let (p, q) = (positions[key.0 as usize], positions[key.1 as usize]);
                    let half = p + (q - p) * 0.5;
                    straight.push(half);
                    ends.push(key);
                    positions.push(exact.get(&key).copied().unwrap_or(half));
                    (positions.len() - 1) as u32
                });
            }
            tets.push(ten);
        }
        let mut report = QuadraticReport::default();
        let mut around: DetLookupHashMap<u32, Vec<u32>> = DetLookupHashMap::default();
        // Rounding puts the middle of a straight edge beside its line.
        let slack = 1e-9 * self.surface.size.max_size();
        let is_curved = |positions: &[Point3], v: u32| {
            distance(positions[v as usize], straight[v as usize - first]) > slack
        };
        let mut queue = Vec::new();
        for (i, t) in tets.iter().enumerate() {
            let mut any = false;
            for &v in &t[4..] {
                if is_curved(&positions, v) {
                    around.entry(v).or_default().push(i as u32);
                    any = true;
                }
            }
            if any {
                queue.push(i as u32);
            }
        }
        report.curved_edges = around.len();
        let mut bound = vec![1.0_f64; tets.len()];
        let mut straightened: Vec<Straightened> = Vec::new();
        let mut moved: DetLookupHashMap<(u32, u32), usize> = DetLookupHashMap::default();
        while let Some(i) = queue.pop() {
            let t = tets[i as usize];
            let mut p = t.map(|v| positions[v as usize]);
            let now = min_jacobian(&p);
            bound[i as usize] = now;
            if now >= MIN_JACOBIAN {
                continue;
            }
            // Straighten the one edge that helps most.
            let mut best: Option<(f64, u32)> = None;
            for k in 4..10 {
                if is_curved(&positions, t[k]) {
                    let curved = std::mem::replace(&mut p[k], straight[t[k] as usize - first]);
                    let then = min_jacobian(&p);
                    p[k] = curved;
                    if best.is_none_or(|(b, _)| then > b) {
                        best = Some((then, t[k]));
                    }
                }
            }
            // Without a curved edge the element is as good as its corners.
            let Some((_, v)) = best else { continue };
            let to = straight[v as usize - first];
            let (a, b) = ends[v as usize - first];
            straightened.push(Straightened {
                faces: [u32::MAX; 2],
                at: positions[v as usize],
                by: distance(positions[v as usize], to),
                length: distance(positions[a as usize], positions[b as usize]),
            });
            moved.insert((a, b), straightened.len() - 1);
            positions[v as usize] = to;
            if let Some(near) = around.get(&v) {
                queue.extend(near);
            }
        }
        // The first triangle on an edge gives the first face, the other one
        // the second.
        for (t, &tag) in self.surface.triangles.iter().zip(&self.surface.tags) {
            if moved.is_empty() {
                break;
            }
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                if let Some(&i) = moved.get(&(a.min(b), a.max(b))) {
                    let faces = &mut straightened[i].faces;
                    faces[usize::from(faces[0] != u32::MAX)] = tag;
                }
            }
        }
        report.straightened_edges = straightened.len();
        report.straightened_by = straightened.iter().map(|s| s.by).fold(0.0, f64::max);
        report.min_jacobian = bound.iter().copied().fold(1.0, f64::min);
        report.volume = tets
            .iter()
            .map(|t| volume(&t.map(|v| positions[v as usize])))
            .sum();
        let triangles = self
            .surface
            .triangles
            .iter()
            .map(|t| {
                let mut six = [t[0], t[1], t[2], u32::MAX, u32::MAX, u32::MAX];
                for k in 0..3 {
                    let (a, b) = (t[k], t[(k + 1) % 3]);
                    if let Some(&m) = middle.get(&(a.min(b), a.max(b))) {
                        six[3 + k] = m;
                    }
                }
                six
            })
            .collect();
        let mesh = QuadraticMesh {
            positions,
            tets,
            triangles,
            tags: self.surface.tags.clone(),
            straightened,
            report,
        };
        mesh.check().map_err(MeshError::BadVolume)?;
        Ok(mesh)
    }
}

impl QuadraticMesh {
    /// Refuse a mesh that misses the exact volume of the solid, because too
    /// many edges had to stay straight.
    pub(crate) fn check_exact(&self, exact: f64) -> Result<(), MeshError> {
        let filled = self.report.volume;
        if (filled - exact).abs() > VOLUME_TOL * exact.abs() {
            return Err(MeshError::BadVolume(VolumeDefect::Inexact {
                filled,
                exact,
            }));
        }
        Ok(())
    }

    /// Check the mesh without trusting how it was made: no element folds, no
    /// middle node is missing or shared by two edges, and the elements add up
    /// to the volume inside the curved boundary triangles.
    ///
    /// # Errors
    /// Returns the first defect found.
    pub fn check(&self) -> Result<(), VolumeDefect> {
        let nodes = self.positions.len() as u32;
        let mut owner: DetLookupHashMap<u32, (u32, u32)> = DetLookupHashMap::default();
        let mut edges: DetHashSet<(u32, u32)> = DetHashSet::default();
        let mut stray = 0;
        let mut filled = 0.0;
        for (i, t) in self.tets.iter().enumerate() {
            if t.iter().any(|&v| v >= nodes) {
                return Err(VolumeDefect::Orientation { tet: i as u32 });
            }
            for (k, [a, b]) in TET_EDGES.into_iter().enumerate() {
                let key = (t[a].min(t[b]), t[a].max(t[b]));
                edges.insert(key);
                stray += usize::from(*owner.entry(t[4 + k]).or_insert(key) != key);
            }
            let p = t.map(|v| self.positions[v as usize]);
            let form = jacobian_form(&p);
            if form_minimum(&p, &form) <= 0.0 {
                return Err(VolumeDefect::Orientation { tet: i as u32 });
            }
            filled += form_volume(&form);
        }
        // One middle node per edge, and none that is not used.
        stray += edges.len().abs_diff(owner.len());
        if stray > 0 {
            return Err(VolumeDefect::StrayNodes { count: stray });
        }
        let Some(&origin) = self.positions.first() else {
            return Err(VolumeDefect::Boundary { count: 0 });
        };
        let mut enclosed = 0.0;
        for t in &self.triangles {
            if t.iter().any(|&v| v >= nodes) {
                return Err(VolumeDefect::Boundary { count: 1 });
            }
            let p = t.map(|v| self.positions[v as usize] - origin);
            enclosed += curved_cone_volume([p[0], p[1], p[2]], [p[3], p[4], p[5]]);
        }
        if (filled - enclosed).abs() > 1e-9 * enclosed.abs() {
            return Err(VolumeDefect::Volume { filled, enclosed });
        }
        Ok(())
    }
}

/// The Jacobian determinant of a ten-node tetrahedron as a symmetric form:
/// its value at barycentric coordinates `l` is the sum of
/// `l[a] l[b] l[c] form[a][b][c]`.
type Form = [[[f64; 4]; 4]; 4];

fn jacobian_form(p: &[Point3; 10]) -> Form {
    // Bernstein control points of the quadratic map, relative to corner 0.
    let mut control = [[Vec3::new(0.0, 0.0, 0.0); 4]; 4];
    for a in 0..4 {
        control[a][a] = p[a] - p[0];
    }
    for (i, [a, b]) in TET_EDGES.into_iter().enumerate() {
        let c = (p[4 + i] - p[0]) * 2.0 - (control[a][a] + control[b][b]) * 0.5;
        control[a][b] = c;
        control[b][a] = c;
    }
    // Column k of the Jacobian is the sum of l[a] * slope[k][a].
    let slope: [[Vec3; 4]; 3] = [1, 2, 3]
        .map(|k: usize| [0, 1, 2, 3].map(|a: usize| (control[a][k] - control[a][0]) * 2.0));
    let det = |x: usize, y: usize, z: usize| slope[0][x].dot(slope[1][y].cross(slope[2][z]));
    let mut form = [[[0.0; 4]; 4]; 4];
    for a in 0..4 {
        for b in a..4 {
            for c in b..4 {
                // The six ways to deal a, b and c out to the columns.
                let ways = [
                    [a, b, c],
                    [b, c, a],
                    [c, a, b],
                    [a, c, b],
                    [c, b, a],
                    [b, a, c],
                ];
                let mean = ways.iter().map(|w| det(w[0], w[1], w[2])).sum::<f64>() / 6.0;
                for [x, y, z] in ways {
                    form[x][y][z] = mean;
                }
            }
        }
    }
    form
}

/// Volume of a ten-node tetrahedron with curved edges: the mean of the twenty
/// Bernstein coefficients of the determinant, over six.
#[must_use]
pub fn volume(p: &[Point3; 10]) -> f64 {
    form_volume(&jacobian_form(p))
}

fn form_volume(form: &Form) -> f64 {
    coefficients(form).iter().sum::<f64>() / 120.0
}

/// The twenty different Bernstein coefficients.
fn coefficients(form: &Form) -> [f64; 20] {
    let mut out = [0.0; 20];
    let mut n = 0;
    for a in 0..4 {
        for b in a..4 {
            for c in b..4 {
                out[n] = form[a][b][c];
                n += 1;
            }
        }
    }
    out
}

/// A lower bound for the Jacobian determinant anywhere in a ten-node
/// tetrahedron, as a part of that of the same corners with straight edges.
///
/// The bound is the true minimum where that is at a corner, and is refined by
/// halving the element where it decides whether the element is usable. It is
/// negative for corners in the wrong order.
#[must_use]
pub fn min_jacobian(p: &[Point3; 10]) -> f64 {
    form_minimum(p, &jacobian_form(p))
}

fn form_minimum(p: &[Point3; 10], form: &Form) -> f64 {
    let scale = (p[1] - p[0]).dot((p[2] - p[0]).cross(p[3] - p[0]));
    if scale <= 0.0 {
        return -1.0;
    }
    bound(form, MIN_JACOBIAN * scale, 0) / scale
}

fn bound(form: &Form, enough: f64, depth: usize) -> f64 {
    let low = coefficients(form).into_iter().fold(f64::INFINITY, f64::min);
    let corner = (0..4).map(|a| form[a][a][a]).fold(f64::INFINITY, f64::min);
    // Decided: good everywhere, or bad at a corner, where the coefficient is
    // the value itself.
    if low >= enough || corner < enough || depth == MAX_HALVINGS {
        return low;
    }
    // Halve edge after edge so that all six get shorter in turn.
    let [a, b] = TET_EDGES[depth % 6];
    let half = |keep: usize, replace: usize| {
        // Corner `replace` moves to the middle of the edge.
        let mut form = *form;
        for x in 0..4 {
            for y in 0..4 {
                form[replace][x][y] = f64::midpoint(form[replace][x][y], form[keep][x][y]);
            }
        }
        for x in 0..4 {
            for y in 0..4 {
                form[x][replace][y] = f64::midpoint(form[x][replace][y], form[x][keep][y]);
            }
        }
        for x in 0..4 {
            for y in 0..4 {
                form[x][y][replace] = f64::midpoint(form[x][y][replace], form[x][y][keep]);
            }
        }
        bound(&form, enough, depth + 1)
    };
    half(a, b).min(half(b, a))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn straight(c: [Point3; 4]) -> [Point3; 10] {
        let mut p = [c[0]; 10];
        p[..4].copy_from_slice(&c);
        for (i, [a, b]) in TET_EDGES.into_iter().enumerate() {
            p[4 + i] = c[a] + (c[b] - c[a]) * 0.5;
        }
        p
    }

    fn unit() -> [Point3; 10] {
        straight([
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, 1.0),
        ])
    }

    /// The determinant from the shape functions, by differences.
    fn sampled(p: &[Point3; 10], x: [f64; 3]) -> f64 {
        let at = |x: [f64; 3]| {
            let l = [1.0 - x[0] - x[1] - x[2], x[0], x[1], x[2]];
            let mut sum = Vec3::new(0.0, 0.0, 0.0);
            let origin = Point3::new(0.0, 0.0, 0.0);
            for a in 0..4 {
                sum += (p[a] - origin) * (l[a] * (2.0 * l[a] - 1.0));
            }
            for (i, [a, b]) in TET_EDGES.into_iter().enumerate() {
                sum += (p[4 + i] - origin) * (4.0 * l[a] * l[b]);
            }
            sum
        };
        let h = 1e-5;
        let d = [0, 1, 2].map(|k| {
            let (mut up, mut down) = (x, x);
            up[k] += h;
            down[k] -= h;
            (at(up) - at(down)) * (0.5 / h)
        });
        d[0].dot(d[1].cross(d[2]))
    }

    #[test]
    fn middle_nodes_follow_the_common_order() {
        // The order VTK and the solvers use: 01, 12, 20, 03, 13, 23.
        let p = unit();
        let wanted = [
            [0.5, 0.0, 0.0],
            [0.5, 0.5, 0.0],
            [0.0, 0.5, 0.0],
            [0.0, 0.0, 0.5],
            [0.5, 0.0, 0.5],
            [0.0, 0.5, 0.5],
        ];
        for (at, [x, y, z]) in p[4..].iter().zip(wanted) {
            assert!(distance(*at, Point3::new(x, y, z)) < 1e-15);
        }
    }

    #[test]
    fn straight_element_has_a_constant_jacobian() {
        let p = unit();
        assert!((min_jacobian(&p) - 1.0).abs() < 1e-14);
        assert!((volume(&p) - 1.0 / 6.0).abs() < 1e-15);
        let mut turned = p;
        turned.swap(0, 1);
        assert!(min_jacobian(&turned) < 0.0);
    }

    #[test]
    fn the_form_is_the_determinant_of_the_shape_functions() {
        let mut p = unit();
        p[4] = Point3::new(0.52, -0.09, -0.04);
        p[5] = Point3::new(0.61, 0.58, 0.03);
        p[8] = Point3::new(0.55, 0.02, 0.57);
        let form = jacobian_form(&p);
        let mut low = f64::INFINITY;
        for i in 0..=8 {
            for j in 0..=(8 - i) {
                for k in 0..=(8 - i - j) {
                    let x = [i, j, k].map(|v| f64::from(v) / 8.0);
                    let l = [1.0 - x[0] - x[1] - x[2], x[0], x[1], x[2]];
                    let mut value = 0.0;
                    for a in 0..4 {
                        for b in 0..4 {
                            for c in 0..4 {
                                value += l[a] * l[b] * l[c] * form[a][b][c];
                            }
                        }
                    }
                    assert!((value - sampled(&p, x)).abs() < 1e-8);
                    low = low.min(value);
                }
            }
        }
        let bound = min_jacobian(&p);
        assert!(bound <= low + 1e-12 && bound > 0.0, "{bound} {low}");
    }

    #[test]
    fn a_fold_is_found_wherever_it_is() {
        // Bending edge 01 inwards by d leaves 1 - 4 d at its ends: the element
        // folds from d = 1/4 on.
        for (d, valid) in [(0.2, true), (0.24, false), (0.26, false), (0.4, false)] {
            let mut p = unit();
            p[4] = Point3::new(0.5, d, 0.0);
            let bound = min_jacobian(&p);
            assert_eq!(bound >= MIN_JACOBIAN, valid, "{d}: {bound}");
            assert_eq!(bound > 0.0, d < 0.25, "{d}: {bound}");
        }
        // Pushing a middle node along its edge folds it past the quarter
        // points.
        let mut p = unit();
        p[4] = Point3::new(0.27, 0.0, 0.0);
        assert!(min_jacobian(&p) > MIN_JACOBIAN);
        p[4] = Point3::new(0.23, 0.0, 0.0);
        assert!(min_jacobian(&p) < 0.0);
    }

    #[test]
    fn halving_settles_what_the_coefficients_leave_open() {
        // All corners fine, one coefficient negative, still valid everywhere.
        let mut p = unit();
        p[5] = Point3::new(0.3, 0.3, 0.0);
        p[4] = Point3::new(0.5, 0.12, 0.0);
        p[6] = Point3::new(0.12, 0.5, 0.0);
        let form = jacobian_form(&p);
        let low = coefficients(&form)
            .into_iter()
            .fold(f64::INFINITY, f64::min);
        let mut sample = f64::INFINITY;
        for i in 0..=20 {
            for j in 0..=(20 - i) {
                sample = sample.min(sampled(&p, [f64::from(i) / 20.0, f64::from(j) / 20.0, 0.0]));
            }
        }
        let bound = min_jacobian(&p);
        assert!(low <= bound, "{low} {bound}");
        assert!(bound <= sample + 1e-9, "{bound} {sample}");
        assert_eq!(
            bound >= MIN_JACOBIAN,
            sample >= MIN_JACOBIAN,
            "{bound} {sample}"
        );
    }
}
