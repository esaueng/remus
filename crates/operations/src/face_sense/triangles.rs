//! Which faces of a closed body look outward, from their triangles.
//!
//! [`super::inward_faces`] reads the faces themselves, and leaves a face
//! undecided whose trim it cannot step off or whose neighbours it cannot
//! relate. The triangles of a body tell of every face that has some. Where
//! the triangles of two faces share a stretch of their boundary, they run
//! along it in opposite directions if and only if both look out or both look
//! in; and a ray from a face crosses the others an even number of times where
//! it leaves into the air.

use std::collections::VecDeque;

use remus_math::aabb::Aabb3;
use remus_math::bvh::Bvh;
use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::DetHashMap;
use remus_math::vec::{Point3, Vec3};

use crate::tessellate::TriangleMesh;
use crate::triangle_intersection::triangles_cross;

/// The triangles of one face, and what is known of it.
#[derive(Debug, Clone, Copy)]
pub struct FaceTriangles<'a> {
    /// They are wound counter-clockwise about the normal of the face. Those
    /// of its neighbours start from equal points where they meet.
    pub mesh: &'a TriangleMesh,
    /// How far they may lie from the face.
    pub off: f64,
    /// Whether the normal points out of the material, if that is known.
    pub outward: Option<bool>,
}

/// What [`sides_by_triangles`] read.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct TriangleSides {
    /// For each face whether its normal points out of the material; `None`
    /// where the triangles do not tell either.
    pub outward: Vec<Option<bool>>,
    /// Whether neighbours contradict each other, or what was known of them:
    /// some of these triangles look in while others look out, whatever
    /// [`Self::outward`] says.
    pub contradicted: bool,
    /// Whether all faces are related to each other. Then they look the same
    /// way or contradict each other, also where nobody knows which way.
    pub related: bool,
}

/// Rays one body may cost, and boxes of triangles they may meet. Bodies whose
/// faces are not related by their triangles take a few rays for each.
const MAX_RAYS: usize = 1 << 16;
const MAX_MET: usize = 1 << 26;

/// Pairs of triangles held against each other.
const MAX_PAIRS: usize = 1 << 24;

/// Faces of a group of related ones that rays are sent from, and triangles of
/// each.
const ANCHORS: usize = 4;
const TRIANGLES: usize = 6;

/// Triangles of a face that must agree, where it has as many that can tell.
const WANTED: usize = 3;

/// Complete what is known of the faces of a closed body from their triangles.
///
/// What is known already is taken as given and held against the neighbours.
#[must_use]
pub fn sides_by_triangles(faces: &[FaceTriangles<'_>]) -> TriangleSides {
    let mut contradicted = false;
    let neighbours = related(faces);
    let mut outward: Vec<Option<bool>> = vec![None; faces.len()];
    // Whether each face looks as the first of its group does.
    let mut as_first: Vec<Option<bool>> = vec![None; faces.len()];
    let mut rays = None;
    let mut groups = 0;
    for first in 0..faces.len() {
        if as_first[first].is_some() {
            continue;
        }
        as_first[first] = Some(true);
        groups += 1;
        let mut group = Vec::new();
        let mut queue = VecDeque::from([(first, true)]);
        let mut first_outward: Option<bool> = None;
        while let Some((face, own)) = queue.pop_front() {
            group.push((face, own));
            if let Some(known) = faces[face].outward {
                let says = known == own;
                contradicted |= first_outward.is_some_and(|said| said != says);
                first_outward = first_outward.or(Some(says));
            }
            for &(next, alike) in &neighbours[face] {
                if let Some(side) = as_first[next] {
                    contradicted |= side != (own == alike);
                } else {
                    as_first[next] = Some(own == alike);
                    queue.push_back((next, own == alike));
                }
            }
        }
        if first_outward.is_none() {
            let rays = rays.get_or_insert_with(|| Rays::new(faces));
            first_outward = rays.first_looks_outward(faces, &group);
        }
        for (face, own) in group {
            outward[face] = first_outward.map(|first| first == own);
        }
    }
    TriangleSides {
        outward,
        contradicted,
        related: groups < 2,
    }
}

/// Whether the triangles of the faces at the places `of` run through those of
/// another face, farther than either may lie off its face.
///
/// At most some millions of pairs of triangles are looked at; what is not by
/// then is taken not to.
#[must_use]
pub fn run_through_others(faces: &[FaceTriangles<'_>], of: &[usize]) -> bool {
    /// How many times what two faces are off by they must run through.
    const CLEAR: f64 = 4.0;

    if of.is_empty() || faces.len() < 2 {
        return false;
    }
    let triangles: Vec<(usize, [Point3; 3])> = faces
        .iter()
        .enumerate()
        .flat_map(|(index, face)| corners(face.mesh).map(move |corners| (index, corners)))
        .collect();
    let boxes: Vec<(usize, Aabb3)> = triangles
        .iter()
        .enumerate()
        .map(|(index, (_, corners))| (index, Aabb3::from_points(*corners)))
        .collect();
    let tree = Bvh::build(&boxes);
    let mut near = Vec::new();
    let mut left = MAX_PAIRS;
    for &place in of {
        for own in corners(faces[place].mesh) {
            tree.query_overlap_into(&Aabb3::from_points(own), &mut near);
            let Some(rest) = left.checked_sub(near.len()) else {
                return false;
            };
            left = rest;
            for &(other, corners) in near.iter().map(|&index| &triangles[index]) {
                let off = CLEAR * (faces[place].off + faces[other].off);
                if other != place && triangles_cross(own, corners, off, off) {
                    return true;
                }
            }
        }
    }
    false
}

/// A point by its coordinates, equal where they are.
fn place(point: Point3) -> [u64; 3] {
    // No negative zero.
    point.0.map(|at| (at + 0.0).to_bits())
}

/// For each face those its triangles share a stretch of boundary with, and
/// whether both look the same way.
fn related(faces: &[FaceTriangles<'_>]) -> Vec<Vec<(usize, bool)>> {
    /// The faces at a stretch of boundary, each with whether it runs from the
    /// lower end to the higher, and how many there are.
    struct Stretch {
        first: (usize, bool),
        second: Option<(usize, bool)>,
        count: usize,
    }
    let mut stretches: DetHashMap<[[u64; 3]; 2], Stretch> = DetHashMap::default();
    let mut sides = Vec::new();
    for (index, face) in faces.iter().enumerate() {
        boundary(face.mesh, &mut sides);
        for &(from, to) in &sides {
            let forward = from < to;
            let ends = if forward { [from, to] } else { [to, from] };
            let used = (index, forward);
            stretches
                .entry(ends)
                .and_modify(|stretch| {
                    stretch.second.get_or_insert(used);
                    stretch.count += 1;
                })
                .or_insert(Stretch {
                    first: used,
                    second: None,
                    count: 1,
                });
        }
    }
    // How many stretches of two faces say they look the same way, and how
    // many that they do not.
    let mut pairs: DetHashMap<[usize; 2], [usize; 2]> = DetHashMap::default();
    for stretch in stretches.values() {
        if let (2, (a, a_forward), Some((b, b_forward))) =
            (stretch.count, stretch.first, stretch.second)
            && a != b
        {
            pairs.entry([a.min(b), a.max(b)]).or_default()[usize::from(a_forward == b_forward)] +=
                1;
        }
    }
    let mut neighbours = vec![Vec::new(); faces.len()];
    for (&[a, b], &[alike, unlike]) in &pairs {
        // Triangles that fold over each other at a corner say either.
        if alike != unlike {
            neighbours[a].push((b, alike > unlike));
            neighbours[b].push((a, alike > unlike));
        }
    }
    for of_one in &mut neighbours {
        of_one.compact_sort_unstable();
    }
    neighbours
}

/// The sides of the triangles of `mesh` that no other of them has, as they
/// run.
fn boundary(mesh: &TriangleMesh, sides: &mut Vec<([u64; 3], [u64; 3])>) {
    sides.clear();
    for corners in mesh.indices.chunks_exact(3) {
        let [a, b, c] = [0, 1, 2].map(|at| mesh.positions.get(corners[at] as usize).copied());
        let (Some(a), Some(b), Some(c)) = (a, b, c) else {
            continue;
        };
        let [a, b, c] = [a, b, c].map(place);
        sides.extend([(a, b), (b, c), (c, a)].into_iter().filter(|(a, b)| a != b));
    }
    let ends = |side: &([u64; 3], [u64; 3])| (side.0.min(side.1), side.0.max(side.1));
    sides.compact_sort_unstable_by(|a, b| ends(a).cmp(&ends(b)).then(a.cmp(b)));
    let mut kept = 0;
    let mut at = 0;
    while at < sides.len() {
        let same = sides[at..]
            .iter()
            .take_while(|side| ends(side) == ends(&sides[at]))
            .count();
        if same == 1 {
            sides[kept] = sides[at];
            kept += 1;
        }
        at += same;
    }
    sides.truncate(kept);
}

/// The triangles of a whole body, to be met by rays.
struct Rays {
    triangles: Vec<([Point3; 3], f64)>,
    tree: Bvh,
    /// Less than this apart, coordinates do not tell two points from one.
    rounding: f64,
    met: Vec<usize>,
    /// Rays and boxes that may still be asked for.
    unsent: usize,
    unmet: usize,
}

impl Rays {
    fn new(faces: &[FaceTriangles<'_>]) -> Self {
        let triangles: Vec<([Point3; 3], f64)> = faces
            .iter()
            .flat_map(|face| corners(face.mesh).map(|corners| (corners, face.off)))
            .collect();
        let most = triangles
            .iter()
            .flat_map(|(corners, _)| corners)
            .flat_map(|corner| corner.0)
            .fold(0.0_f64, |most, at| most.max(at.abs()));
        let rounding = 64.0 * f64::EPSILON * most;
        let boxes: Vec<(usize, Aabb3)> = triangles
            .iter()
            .enumerate()
            .map(|(index, (corners, _))| {
                let bounds = Aabb3::from_points(*corners);
                (index, bounds.expanded(rounding))
            })
            .collect();
        Self {
            tree: Bvh::build(&boxes),
            triangles,
            rounding,
            met: Vec::new(),
            unsent: MAX_RAYS,
            unmet: MAX_MET,
        }
    }

    /// Whether the first face of a group looks outward, by the largest of its
    /// faces; each is given with whether it looks as the first does.
    fn first_looks_outward(
        &mut self,
        faces: &[FaceTriangles<'_>],
        group: &[(usize, bool)],
    ) -> Option<bool> {
        let size = |face: usize| -> f64 { corners(faces[face].mesh).map(doubled_area).sum() };
        let mut sized: Vec<(f64, usize, bool)> = group
            .iter()
            .map(|&(face, own)| (size(face), face, own))
            .collect();
        sized.compact_sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
        sized.into_iter().take(ANCHORS).find_map(|(_, face, own)| {
            let outward = self.looks_outward(faces[face])?;
            Some(outward == own)
        })
    }

    /// Whether a face looks outward. `None` unless every one of a few of its
    /// triangles that can tell says the same.
    fn looks_outward(&mut self, face: FaceTriangles<'_>) -> Option<bool> {
        let mut largest: Vec<[Point3; 3]> = corners(face.mesh).collect();
        largest.compact_sort_by(|a, b| doubled_area(*b).total_cmp(&doubled_area(*a)));
        // From all over the larger half.
        let step = (largest.len() / (2 * TRIANGLES)).max(1);
        let mut verdict = None;
        let mut agreeing = 0;
        for (index, &corners) in largest.iter().step_by(step).take(TRIANGLES).enumerate() {
            let Some(outward) = self.triangle_looks_outward(corners, face.off, index) else {
                continue;
            };
            if verdict.is_some_and(|said| said != outward) {
                return None;
            }
            verdict = Some(outward);
            agreeing += 1;
            if agreeing == WANTED {
                break;
            }
        }
        verdict
    }

    /// Whether a triangle looks outward: a ray ahead of it crosses others an
    /// even number of times, and one behind it an odd number of times.
    fn triangle_looks_outward(
        &mut self,
        [a, b, c]: [Point3; 3],
        off: f64,
        turn: usize,
    ) -> Option<bool> {
        let normal = (b - a).cross(c - a).normalize().ok()?;
        let along = (b - a).normalize().ok()?;
        let across = normal.cross(along);
        // Askew, so that it runs along no wall that stands square on this one.
        #[allow(clippy::cast_precision_loss)]
        let (sin, cos) = (turn as f64).mul_add(1.3, 0.37).sin_cos();
        let way = (normal + along * (0.31 * cos) + across * (0.31 * sin))
            .normalize()
            .ok()?;
        let middle = a + ((b - a) + (c - a)) * (1.0 / 3.0);
        let ahead = self.crossed(middle, way, [a, b, c], off)?;
        let behind = self.crossed(middle, -way, [a, b, c], off)?;
        (ahead % 2 != behind % 2).then_some(ahead % 2 == 0)
    }

    /// Triangles other than `own` that a ray crosses. `None` where it passes
    /// through a side or corner of one, or one lies so near that the faces may
    /// be the other way round.
    fn crossed(&mut self, from: Point3, way: Vec3, own: [Point3; 3], off: f64) -> Option<usize> {
        /// Nearer than this share of a triangle to one of its sides, a ray
        /// may have missed it.
        const SIDE: f64 = 1e-9;

        self.unsent = self.unsent.checked_sub(1)?;
        let mut met = std::mem::take(&mut self.met);
        self.tree.query_ray_into(from, way, &mut met);
        let allowed = self.unmet.checked_sub(met.len());
        self.unmet = allowed.unwrap_or(0);
        let mut count = allowed.map(|_| 0);
        for (corners, other_off) in met.iter().map(|&index| self.triangles[index]) {
            if count.is_none() {
                break;
            }
            if corners == own {
                continue;
            }
            let [a, b, c] = corners;
            let (along, across) = (b - a, c - a);
            let doubled = along.cross(across);
            let slope = way.dot(doubled);
            if slope.abs() <= 1e-12 * doubled.length() {
                continue;
            }
            let distance = (a - from).dot(doubled) / slope;
            let hit = from + way * distance;
            let size = doubled.dot(doubled);
            let v = (hit - a).cross(across).dot(doubled) / size;
            let w = along.cross(hit - a).dot(doubled) / size;
            let inside = (1.0 - v - w).min(v).min(w);
            if inside < -SIDE {
                continue;
            }
            let near = 2.0 * (off + other_off) + self.rounding;
            if distance.abs() <= near || (inside <= SIDE && distance > 0.0) {
                count = None;
            } else if distance > 0.0 {
                count = count.map(|count| count + 1);
            }
        }
        self.met = met;
        count
    }
}

fn doubled_area([a, b, c]: [Point3; 3]) -> f64 {
    (b - a).cross(c - a).length()
}

/// The triangles of `mesh` that have an area.
fn corners(mesh: &TriangleMesh) -> impl Iterator<Item = [Point3; 3]> + '_ {
    mesh.indices
        .chunks_exact(3)
        .filter_map(|corners| {
            let at = |at: usize| mesh.positions.get(corners[at] as usize).copied();
            Some([at(0)?, at(1)?, at(2)?])
        })
        .filter(|&corners| doubled_area(corners) > 0.0)
}
