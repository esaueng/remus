//! What the triangles of a closed set of faces enclose, and whether that is
//! anything at all.
//!
//! For callers that have the triangles already and need no more than a
//! volume as good as they are. Nothing here reaches the exact integration of
//! [`super::solid_volume`], which is most of what that weighs in a browser.

use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::{FaceId, FaceSurface};

use crate::OperationsError;
use crate::tessellate::TriangleMesh;

/// What [`enclosed_by_triangles`] read.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct EnclosedVolume {
    /// The volume, positive where the triangles look outward.
    pub volume: f64,
    /// How far [`Self::volume`] may lie from that of the faces themselves:
    /// what fits between curved faces and triangles within the deflection of
    /// them, and [`Self::rounding`].
    pub error: f64,
    /// How far it may be off for rounding alone: that of the arithmetic, and
    /// of corners that lie a unit in the last place of each coordinate from
    /// where they are meant to. The second part grows with the distance from
    /// the origin, as the coordinates get coarser there; the first does not.
    pub rounding: f64,
    /// Whether it is anything at all.
    pub encloses: Encloses,
}

/// Whether closed faces enclose anything.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Encloses {
    /// More than the limit asked about, and more than rounding could feign.
    Something,
    /// No more than the limit, as far as the coordinates tell, which is to
    /// within a thousand times the limit.
    Nothing,
    /// It cannot be told. The coordinates are too coarse for a body of this
    /// size so far from the origin, or its curved faces lie so near each
    /// other that the triangles do not show what is between them.
    Unknown,
}

/// Triangles that enclose more than this many times the limit are no reason
/// to look closer, and rounding of more than this many leaves no reading of
/// nothing.
const CLEAR: f64 = 1e3;

/// Points a triangle is read at per side, coarse and fine, where the
/// triangles alone do not tell.
const PARTS: [u32; 2] = [2, 4];

/// How many times the readings with both must differ less than they say.
const SURE: f64 = 4.0;

/// What the product of three edges is off by at most, in units of the
/// machine epsilon and of the product of their lengths, with what is lost in
/// summing such products by [`Sum`]. The product alone takes less than 5.3:
/// three and a half for the eight roundings on the way to it, times the one
/// and a half by which its six terms can add up to more than the lengths.
const PRODUCT: f64 = 8.0;

/// A sum that carries what each addition loses (Neumaier), so that its own
/// error does not grow with the number of terms.
#[derive(Debug, Clone, Copy, Default)]
struct Sum {
    sum: f64,
    lost: f64,
}

impl Sum {
    fn add(&mut self, term: f64) {
        let sum = self.sum + term;
        self.lost += if self.sum.abs() >= term.abs() {
            (self.sum - sum) + term
        } else {
            (term - sum) + self.sum
        };
        self.sum = sum;
    }

    fn value(self) -> f64 {
        self.sum + self.lost
    }
}

/// The volumes of several bodies together, and how far that may be off.
#[derive(Debug, Clone, Copy, Default)]
pub struct VolumeTotal {
    volume: Sum,
    error: Sum,
    size: f64,
    bodies: usize,
}

impl VolumeTotal {
    /// Add a body of `volume`, known to within `error`.
    pub fn add(&mut self, volume: f64, error: f64) {
        self.volume.add(volume);
        self.error.add(error);
        self.size += volume.abs();
        self.bodies += 1;
    }

    /// The volume of all bodies.
    #[must_use]
    pub fn volume(self) -> f64 {
        self.volume.value()
    }

    /// How far [`Self::volume`] may be off: what the bodies may be off by,
    /// and the rounding of the sum.
    #[must_use]
    pub fn error(self) -> f64 {
        let error = self.error.value();
        if self.bodies < 2 {
            return error;
        }
        // The sum itself is off by less than one epsilon of the sizes, for
        // up to some fifty million bodies: half of one for its last
        // addition, and a term that grows with the square of their number
        // and of half an epsilon. What is lost in adding up errors is as
        // small a share of them.
        (error + f64::EPSILON * self.size) * (1.0 + 4.0 * f64::EPSILON)
    }
}

/// The volume that triangles enclose, summed from a point near them, and what
/// rounding leaves in doubt of it.
#[derive(Debug, Clone, Copy)]
pub struct TriangleVolume {
    about: Point3,
    six: Sum,
    products: f64,
    area: f64,
    place: [f64; 3],
}

impl TriangleVolume {
    pub fn about(about: Point3) -> Self {
        Self {
            about,
            six: Sum::default(),
            products: 0.0,
            area: 0.0,
            place: [0.0; 3],
        }
    }

    /// Add the triangles of `mesh`, turned round unless `as_wound`. Their
    /// area.
    pub fn add(&mut self, mesh: &TriangleMesh, as_wound: bool) -> f64 {
        let mut own = 0.0;
        for corners in triangles(mesh) {
            let [a, b, c] = from_widest_corner(corners);
            let (from, along, across) = (a - self.about, b - a, c - a);
            let doubled = along.cross(across);
            let six = from.dot(doubled);
            self.six.add(if as_wound { six } else { -six });
            self.products += from.length() * along.length() * across.length();
            own += doubled.length() / 2.0;
        }
        for point in &mesh.positions {
            for (most, at) in self.place.iter_mut().zip(point.0) {
                *most = most.max(at.abs());
            }
        }
        self.area += own;
        own
    }

    /// Positive where the triangles look outward.
    pub fn volume(&self) -> f64 {
        self.six.value() / 6.0
    }

    /// How far a corner may lie from where it is meant to, for rounding.
    pub fn step(&self) -> f64 {
        let [x, y, z] = self.place;
        f64::EPSILON * Vec3::new(x, y, z).length()
    }

    /// How far [`Self::volume`] may be off for rounding.
    pub fn rounding(&self) -> f64 {
        // Corners that move by no more than some length sweep no more than
        // that times the area.
        PRODUCT * f64::EPSILON * self.products / 6.0 + self.step() * self.area
    }
}

/// Measure what `faces`, each with its triangles, enclose.
///
/// The faces must close. The triangles must lie within `deflection` of them,
/// as [`crate::tessellate`] makes them, and be wound the same way out.
///
/// The volume is summed from a corner of the triangles, so that it is as
/// good far from the origin as the coordinates are there.
///
/// # Errors
///
/// Returns an error if a face is not in `topo`.
pub fn enclosed_by_triangles<'a>(
    topo: &Topology,
    faces: impl Iterator<Item = (FaceId, &'a TriangleMesh)> + Clone,
    deflection: f64,
    limit: f64,
) -> Result<EnclosedVolume, OperationsError> {
    let Some(about) = faces
        .clone()
        .find_map(|(_, mesh)| mesh.positions.first().copied())
    else {
        return Ok(EnclosedVolume {
            volume: 0.0,
            error: 0.0,
            rounding: 0.0,
            encloses: Encloses::Nothing,
        });
    };
    let mut summed = TriangleVolume::about(about);
    let mut curved_area = 0.0;
    for (face, mesh) in faces.clone() {
        let own = summed.add(mesh, true);
        if !topo.face(face)?.surface().is_planar() {
            curved_area += own;
        }
    }
    let rounding = summed.rounding();
    // The solid and its triangles differ by points within the deflection of
    // a curved face, on either side of it.
    let between = 2.0 * deflection * curved_area;
    let mut read = EnclosedVolume {
        volume: summed.volume(),
        error: between + rounding,
        rounding,
        encloses: Encloses::Unknown,
    };
    if !(read.volume.is_finite() && read.error.is_finite()) {
        return Ok(read);
    }
    let least = limit.max(rounding);
    let coarse = rounding > CLEAR * limit;
    if curved_area <= 0.0 || read.volume.abs() > least.max(CLEAR * limit) {
        read.encloses = if read.volume.abs() > least {
            Encloses::Something
        } else if read.volume.abs() <= limit && !coarse {
            Encloses::Nothing
        } else {
            Encloses::Unknown
        };
        return Ok(read);
    }
    // A thin solid of curved faces. What lies between each triangle and its
    // face is most of what the triangles miss.
    let mut missed = [Sum::default(); 2];
    for (face, mesh) in faces {
        let surface = topo.face(face)?.surface();
        if surface.is_planar() {
            continue;
        }
        for corners in triangles(mesh) {
            for (missed, parts) in missed.iter_mut().zip(PARTS) {
                let Some(under) = under_face(surface, corners, parts, deflection) else {
                    return Ok(read);
                };
                missed.add(under);
            }
        }
    }
    let [rough, fine] = missed.map(|missed| read.volume + missed.value());
    let unsure = SURE * (fine - rough).abs();
    read.volume = fine;
    read.encloses = if fine.abs() > least.max(unsure) {
        Encloses::Something
    } else if fine.abs() <= limit && unsure <= limit && !coarse {
        Encloses::Nothing
    } else {
        Encloses::Unknown
    };
    Ok(read)
}

fn triangles(mesh: &TriangleMesh) -> impl Iterator<Item = [Point3; 3]> + '_ {
    mesh.indices
        .chunks_exact(3)
        .map(|corners| [0, 1, 2].map(|at| mesh.positions[corners[at] as usize]))
}

/// The corners of a triangle in their order, from the one its two shorter
/// sides meet in.
///
/// Rounding of their product grows with their lengths. Two long sides of a
/// sliver leave more of it than the sliver has area.
fn from_widest_corner([a, b, c]: [Point3; 3]) -> [Point3; 3] {
    let [ab, bc, ca] = [b - a, c - b, a - c].map(Vec3::length_squared);
    if ab > bc && ab >= ca {
        [c, a, b]
    } else if ca > bc {
        [b, c, a]
    } else {
        [a, b, c]
    }
}

/// The volume between a triangle and its face, positive where the face lies
/// on the side the triangle looks to, from the middles of `parts²` equal
/// parts of it. `None` where the face is not where the triangle says.
fn under_face(
    surface: &FaceSurface,
    [a, b, c]: [Point3; 3],
    parts: u32,
    deflection: f64,
) -> Option<f64> {
    let (along, across) = (b - a, c - a);
    let doubled: Vec3 = along.cross(across);
    if doubled.length() <= 0.0 {
        return Some(0.0);
    }
    let step = f64::from(parts).recip();
    let mut sum = 0.0;
    let mut read = |i: u32, j: u32, third: f64| {
        let point =
            a + along * ((f64::from(i) + third) * step) + across * ((f64::from(j) + third) * step);
        let (u, v) = surface.project_point(point)?;
        let off = surface.evaluate(u, v)? - point;
        // Off by more than a mesh of this deflection can be.
        if off.length() > 4.0 * deflection {
            return None;
        }
        sum += off.dot(doubled);
        Some(())
    };
    for i in 0..parts {
        for j in 0..parts - i {
            read(i, j, 1.0 / 3.0)?;
            if i + j + 1 < parts {
                read(i, j, 2.0 / 3.0)?;
            }
        }
    }
    Some(sum / 2.0 * step * step)
}

#[cfg(test)]
mod tests {
    #![allow(
        clippy::unwrap_used,
        clippy::cast_precision_loss,
        clippy::cast_possible_truncation
    )]

    use std::f64::consts::PI;

    use remus_math::mat::Mat4;
    use remus_topology::explorer::solid_faces;
    use remus_topology::solid::SolidId;

    use super::*;
    use crate::boolean::{BooleanOp, boolean};
    use crate::primitives::{make_box, make_cylinder, make_sphere};
    use crate::tessellate::tessellate;
    use crate::transform::transform_solid;

    fn meshes(topo: &Topology, faces: &[FaceId], deflection: f64) -> Vec<(FaceId, TriangleMesh)> {
        faces
            .iter()
            .map(|&face| (face, tessellate(topo, face, deflection).unwrap()))
            .collect()
    }

    fn read(topo: &Topology, solid: SolidId, deflection: f64, limit: f64) -> EnclosedVolume {
        let meshes = meshes(topo, &solid_faces(topo, solid).unwrap(), deflection);
        let faces = meshes.iter().map(|(face, mesh)| (*face, mesh));
        enclosed_by_triangles(topo, faces, deflection, limit).unwrap()
    }

    #[test]
    fn the_error_holds_the_volume_of_round_and_flat_bodies() {
        for scale in [1e-3, 1.0, 1e3] {
            for away in [0.0, 1e4] {
                let mut topo = Topology::new();
                let bodies = [
                    (make_box(&mut topo, scale, 2.0 * scale, 3.0 * scale), 6.0),
                    (
                        make_cylinder(&mut topo, 2.0 * scale, 3.0 * scale),
                        12.0 * PI,
                    ),
                    (make_sphere(&mut topo, 2.0 * scale, 16), 32.0 / 3.0 * PI),
                ];
                for (index, (body, volume)) in bodies.into_iter().enumerate() {
                    let body = body.unwrap();
                    transform_solid(&mut topo, body, &Mat4::translation(away, -away, away))
                        .unwrap();
                    let volume = volume * scale.powi(3);
                    let read = read(&topo, body, 0.01 * scale, 0.0);
                    assert!(
                        (read.volume - volume).abs() <= read.error,
                        "{read:?} {volume}"
                    );
                    assert_eq!(read.encloses, Encloses::Something, "{read:?}");
                    let share = if index == 0 { 1e-6 } else { 0.05 };
                    assert!(read.error <= share * volume, "{read:?} {volume}");
                }
            }
        }
    }

    /// A needle with a base of three millionths and a length of a thousand,
    /// whichever corner its triangles are stated from.
    #[test]
    fn rounding_of_a_needle_stays_below_its_volume() {
        const WIDE: f64 = 3e-6;
        let corners = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(WIDE, 0.0, 0.0),
            Point3::new(0.0, WIDE, 0.0),
            Point3::new(0.0, 0.0, 1e3),
        ];
        let volume = WIDE * WIDE * 1e3 / 6.0;
        for turn in 0..3 {
            let mesh = TriangleMesh {
                positions: corners.to_vec(),
                indices: [[0_u32, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]]
                    .iter()
                    .flat_map(|of| [0, 1, 2].map(|at| of[(at + turn) % 3]))
                    .collect(),
                ..TriangleMesh::default()
            };
            for about in corners {
                let mut read = TriangleVolume::about(about);
                read.add(&mesh, true);
                assert!((read.volume() - volume).abs() <= read.rounding());
                assert!(read.rounding() < 1e-3 * volume, "{read:?}");
            }
        }
    }

    /// Against sums in whole numbers, of bodies of very different size, large
    /// and small ones first and mixed.
    #[test]
    fn the_error_of_a_total_holds_what_adding_up_loses() {
        let unit = 2.0_f64.powi(-60);
        let mut state = 7_u64;
        let mut random = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let mut lost_plainly = 0;
        for round in 0..300 {
            let mut volumes: Vec<u128> = (0..2 + random() % 2000)
                .map(|_| u128::from(random() >> 11) << (random() % 60))
                .collect();
            match round % 3 {
                0 => volumes.sort_unstable(),
                1 => volumes.sort_unstable_by(|a, b| b.cmp(a)),
                _ => {}
            }
            let (mut total, mut plain) = (VolumeTotal::default(), 0.0);
            for &volume in &volumes {
                // Exact: each has 53 bits.
                let volume = volume as f64 * unit;
                total.add(volume, 0.0);
                plain += volume;
            }
            let exact: u128 = volumes.iter().sum();
            let off = |value: f64| exact.abs_diff((value / unit) as u128) as f64 * unit;
            assert!(off(total.volume()) <= total.error(), "{total:?}");
            assert!(total.error() <= 1e-15 * total.volume(), "{total:?}");
            lost_plainly += usize::from(off(plain) > total.error());
        }
        assert!(lost_plainly > 100, "{lost_plainly}");
    }

    /// Two balls that overlap by a lens far thinner than the deflection: its
    /// triangles may be flat, and enclose nothing.
    #[test]
    fn a_lens_thinner_than_the_deflection_is_not_empty() {
        let (radius, height) = (100.0, 0.002);
        let mut topo = Topology::new();
        let one = make_sphere(&mut topo, radius, 16).unwrap();
        let other = make_sphere(&mut topo, radius, 16).unwrap();
        let apart = 2.0 * (radius - height);
        transform_solid(&mut topo, other, &Mat4::translation(0.0, 0.0, apart)).unwrap();
        let lens = boolean(&mut topo, BooleanOp::Intersect, one, other).unwrap();
        let volume = 2.0 * PI * height * height * (radius - height / 3.0);
        let read = read(&topo, lens, 0.01, 1e-12);
        assert_eq!(read.encloses, Encloses::Something, "{read:?}");
        assert!(
            (read.volume - volume).abs() < 0.05 * volume,
            "{read:?} {volume}"
        );
    }

    /// The same curved face twice, once from each side.
    #[test]
    fn a_curved_face_on_itself_is_empty() {
        let mut topo = Topology::new();
        let cylinder = make_cylinder(&mut topo, 5.0, 8.0).unwrap();
        let wall = solid_faces(&topo, cylinder)
            .unwrap()
            .into_iter()
            .find(|&face| !topo.face(face).unwrap().surface().is_planar())
            .unwrap();
        let mesh = tessellate(&topo, wall, 0.02).unwrap();
        let mut back = mesh.clone();
        for corners in back.indices.chunks_exact_mut(3) {
            corners.swap(1, 2);
        }
        let faces = [(wall, &mesh), (wall, &back)].into_iter();
        let read = enclosed_by_triangles(&topo, faces, 0.02, 1e-12).unwrap();
        assert_eq!(read.encloses, Encloses::Nothing, "{read:?}");
    }

    #[test]
    fn a_film_between_two_walls_is_not_empty() {
        let mut topo = Topology::new();
        let outer = make_cylinder(&mut topo, 5.0, 8.0).unwrap();
        let inner = make_cylinder(&mut topo, 5.0 - 1e-4, 8.0).unwrap();
        let film = boolean(&mut topo, BooleanOp::Cut, outer, inner).unwrap();
        let read = read(&topo, film, 0.02, 1e-12);
        let volume = 8.0 * PI * (25.0 - (5.0f64 - 1e-4).powi(2));
        assert_eq!(read.encloses, Encloses::Something, "{read:?} {volume}");
    }

    /// A closed mesh as one planar face: how its triangles are spread over
    /// faces does not matter here.
    fn read_mesh(points: Vec<Point3>, corners: &[[usize; 3]], limit: f64) -> EnclosedVolume {
        let mut topo = Topology::new();
        let cube = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        let face = solid_faces(&topo, cube).unwrap()[0];
        let mesh = TriangleMesh {
            positions: points,
            indices: corners
                .iter()
                .flatten()
                .map(|&at| u32::try_from(at).unwrap())
                .collect(),
            ..TriangleMesh::default()
        };
        enclosed_by_triangles(&topo, [(face, &mesh)].into_iter(), 0.0, limit).unwrap()
    }

    /// The sides of a cube, each in `parts`² squares, as corners on a grid.
    fn cube(parts: i64) -> (Vec<[i64; 3]>, Vec<[usize; 3]>) {
        let (mut points, mut corners) = (Vec::new(), Vec::new());
        let mut places = std::collections::BTreeMap::new();
        let mut place = |at: [i64; 3]| {
            *places.entry(at).or_insert_with(|| {
                points.push(at);
                points.len() - 1
            })
        };
        for axis in 0..3 {
            for side in [0, parts] {
                for i in 0..parts {
                    for j in 0..parts {
                        let mut at = |i: i64, j: i64| {
                            let mut at = [0; 3];
                            at[axis] = side;
                            at[(axis + 1) % 3] = i;
                            at[(axis + 2) % 3] = j;
                            place(at)
                        };
                        let [a, b, c, d] = [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)];
                        for [a, b, c] in [[a, b, c], [a, c, d]] {
                            corners.push(if side == 0 { [a, c, b] } else { [a, b, c] });
                        }
                    }
                }
            }
        }
        (points, corners)
    }

    /// 60,000 triangles, whose rounding adds up if they are simply added.
    #[test]
    fn the_error_holds_a_sum_over_many_triangles() {
        let (points, corners) = cube(100);
        for away in [0.0, 1.0, 1e3] {
            let points = points
                .iter()
                .map(|at| {
                    let [x, y, z] = at.map(|at| at as f64 / 100.0 + away);
                    Point3::new(x, y, z)
                })
                .collect();
            let read = read_mesh(points, &corners, 1e-12);
            let off = (read.volume - 1.0).abs();
            assert!(off <= read.error, "{off:e} {read:?}");
            assert!(read.error < 1e-14 * (1.0 + 10.0 * away), "{read:?}");
            assert_eq!(read.encloses, Encloses::Something);
        }
    }

    /// Meshes with corners on a fine grid, so that integers give their
    /// volume without any error.
    #[test]
    fn the_error_holds_against_exact_volumes_of_random_meshes() {
        let mut state = 0x9E37_79B9_7F4A_7C15_u64;
        let mut random = |below: i64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            i64::try_from(state >> 1).unwrap() % below
        };
        let mut worst = 0.0_f64;
        for round in 0..600_i32 {
            let (mut points, corners) = cube(1 + random(9));
            // Stretch and shake it, more than enough to fold it over, and
            // put it anywhere; 2^-20 is one step of the grid.
            let size = 1 << (4 + random(26));
            let shake = 1 + random(size);
            let away = [0, 1 << 30, 1 << 40, 1 << 50][usize::try_from(round % 4).unwrap()];
            let shift = [0; 3].map(|_: i32| if away == 0 { 0 } else { away + random(away) });
            for point in &mut points {
                for (at, shift) in point.iter_mut().zip(shift) {
                    *at = *at * size + random(shake) + shift;
                }
            }
            let six: i128 = corners
                .iter()
                .map(|&at| {
                    let [a, b, c] = at.map(|at| points[at]);
                    let from = |p: [i64; 3], q: [i64; 3]| {
                        [0, 1, 2].map(|axis| i128::from(p[axis] - q[axis]))
                    };
                    let (p, u, v) = (from(a, points[0]), from(b, a), from(c, a));
                    p[0] * (u[1] * v[2] - u[2] * v[1])
                        + p[1] * (u[2] * v[0] - u[0] * v[2])
                        + p[2] * (u[0] * v[1] - u[1] * v[0])
                })
                .sum();
            let grid = 2.0_f64.powi(-20);
            let places = points
                .iter()
                .map(|at| {
                    let [x, y, z] = at.map(|at| at as f64 * grid);
                    Point3::new(x, y, z)
                })
                .collect();
            let read = read_mesh(places, &corners, 0.0);
            // In steps of the grid, whose cubes an f64 holds as they are.
            let steps = read.volume * 6.0 / grid.powi(3);
            let whole = steps.trunc();
            assert!(whole.abs() < 1e38, "{steps:e}");
            let off = ((six - whole as i128) as f64 - (steps - whole)).abs() * grid.powi(3) / 6.0;
            assert!(off <= read.error, "{round}: {off:e} {read:?}");
            // The corners are exact here, so the arithmetic alone must hold
            // it too.
            let [x, y, z] = [0, 1, 2]
                .map(|axis| points.iter().map(|at| at[axis].abs()).max().unwrap() as f64 * grid);
            let area: f64 = corners
                .iter()
                .map(|&at| {
                    let [a, b, c] = at.map(|at| {
                        let [x, y, z] = points[at].map(|at| at as f64 * grid);
                        Point3::new(x, y, z)
                    });
                    (b - a).cross(c - a).length() / 2.0
                })
                .sum();
            let moved = f64::EPSILON * Vec3::new(x, y, z).length() * area;
            if away == 0 {
                let arithmetic = read.rounding - moved;
                worst = worst.max(off / arithmetic);
            }
        }
        assert!(worst < 1.0, "{worst}");
    }

    /// A healthy little solid, wherever it is, and a flat one: what the
    /// coordinates can no longer tell is called unknown, never nothing.
    #[test]
    fn place_changes_no_volume_and_coarse_coordinates_are_said_to_be() {
        let corners = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [0, 3, 2]];
        let tetrahedron = |height: f64, away: f64| {
            let at = |x, y, z| Point3::new(x + away, y + away, z + away);
            let points = vec![
                at(0.0, 0.0, 0.0),
                at(1.0, 0.0, 0.0),
                at(0.0, 1.0, 0.0),
                at(0.25, 0.25, height),
            ];
            read_mesh(points, &corners, 1e-12)
        };
        for away in [0.0, 1e3, 1e6, 1e9, 1e12, 1e15] {
            let read = tetrahedron(1.0, away);
            assert!(
                (read.volume - 1.0 / 6.0).abs() <= read.error,
                "{away}: {read:?}"
            );
            let expected = if away < 1e15 {
                Encloses::Something
            } else {
                Encloses::Unknown
            };
            assert_eq!(read.encloses, expected, "{away}: {read:?}");
            assert!(read.error < 2e-15 * (1.0 + away), "{read:?}");
        }
        for (away, expected) in [
            (0.0, Encloses::Nothing),
            (1e3, Encloses::Nothing),
            (1e9, Encloses::Unknown),
            (1e15, Encloses::Unknown),
        ] {
            let read = tetrahedron(0.0, away);
            assert_eq!(read.encloses, expected, "{away}: {read:?}");
        }
        let read = tetrahedron(f64::INFINITY, 0.0);
        assert_eq!(read.encloses, Encloses::Unknown, "{read:?}");
    }
}
