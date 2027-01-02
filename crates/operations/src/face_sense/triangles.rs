//! Which faces of a closed body look outward, from their triangles.
//!
//! [`super::inward_faces`] reads the faces themselves, and leaves a face
//! undecided whose trim it cannot step off or whose neighbours it cannot
//! relate. The triangles of a body tell of every face that has some. Where
//! the triangles of two faces share a stretch of their boundary, they run
//! along it in opposite directions if and only if both look out or both look
//! in. Where the triangles of related faces close, the sign of the volume they
//! enclose says whether they look out of it or into it, and a ray from any of
//! them that leaves them out themselves, whether that is material or a void
//! in some. Where they do not close, a ray from a face crosses the others an
//! even number of times where it leaves into the air.

use std::collections::VecDeque;

use remus_math::aabb::Aabb3;
use remus_math::bvh::Bvh;
use remus_math::compact_sort::CompactSort;
use remus_math::det_hash::DetHashMap;
use remus_math::vec::{Point3, Vec3};

use crate::measure::enclosed::TriangleVolume;
use crate::tessellate::TriangleMesh;
use crate::triangle_intersection::{closest_point_on_triangle, triangles_cross};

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
}

/// Rays one body may cost that are held against all of it, those held against
/// one part of it, and boxes of triangles either may meet. Bodies whose faces
/// are not related by their triangles take a few of the first for each face,
/// and closed groups a few of the second for each other whose box they lie in.
const MAX_RAYS: usize = 1 << 16;
const MAX_RAYS_AT_PARTS: usize = 1 << 22;
const MAX_MET: usize = 1 << 26;

/// Pairs of triangles held against each other.
const MAX_PAIRS: usize = 1 << 24;

/// Faces of a group of related ones that rays are sent from, and triangles of
/// each.
const ANCHORS: usize = 4;
const TRIANGLES: usize = 6;

/// Triangles of a face that must agree, where it has as many that can tell.
const WANTED: usize = 3;

/// Corners of a closed group that are tried to see what it lies in.
const CORNERS: usize = 8;

/// Whether the faces at some places, which close, hold each of some points.
pub type Hold<'a> = dyn FnMut(&[usize], &[Point3]) -> Vec<Option<bool>> + 'a;

/// A group of related faces, each with whether it looks as the first does.
type Group = Vec<(usize, bool)>;

/// Complete what is known of the faces of a closed body from their triangles.
///
/// What is known already is taken as given and held against the neighbours.
///
/// Where the triangles of some of the faces come too near points to say whether
/// they hold them, `hold` is asked that for each point, with the places of
/// those faces, which close; it may not know either.
#[must_use]
pub fn sides_by_triangles(faces: &[FaceTriangles<'_>], hold: &mut Hold<'_>) -> TriangleSides {
    let Related {
        groups,
        closed,
        contradicted,
    } = Related::of(faces);
    let mut told = TriangleSides {
        outward: vec![None; faces.len()],
        contradicted,
    };
    // For each group whether its first face looks outward.
    let mut outward: Vec<Option<bool>> = vec![None; groups.len()];
    let mut by_volume = Vec::new();
    for (index, group) in groups.iter().enumerate() {
        for &(face, own) in group {
            if let Some(known) = faces[face].outward {
                let says = known == own;
                told.contradicted |= outward[index].is_some_and(|said| said != says);
                outward[index] = outward[index].or(Some(says));
            }
        }
        if outward[index].is_none()
            && closed[index]
            && let Some(out_of_it) = encloses(faces, group)
        {
            by_volume.push((index, out_of_it));
        }
    }
    let asked: Vec<usize> = by_volume.iter().map(|&(index, _)| index).collect();
    let lie_in = lie_in_others(faces, &groups, &closed, &asked, hold);
    for ((index, out_of_it), lies_in) in by_volume.iter().zip(lie_in) {
        outward[*index] = lies_in.map(|lies_in| *out_of_it != lies_in);
    }
    let mut rays = None;
    for (group, mut first_outward) in groups.iter().zip(outward) {
        if first_outward.is_none() {
            let (body, work) =
                rays.get_or_insert_with(|| (Body::of(faces, groups.iter()), Work::of(MAX_RAYS)));
            first_outward = body.first_looks_outward(faces, group, work);
        }
        for &(face, own) in group {
            told.outward[face] = first_outward.map(|first| first == own);
        }
    }
    told
}

/// Whether `faces`, which close, look out of what they enclose, whatever
/// else may be around them: not so where they bound a void.
///
/// `None` where their triangles do not tell, or those of some say the
/// opposite of others.
#[must_use]
pub fn look_out_of_their_own(faces: &[FaceTriangles<'_>]) -> Option<bool> {
    let Related {
        groups,
        closed,
        contradicted,
    } = Related::of(faces);
    let mut all = None;
    for (group, is_closed) in groups.iter().zip(closed) {
        if contradicted || !is_closed || group.iter().any(|&(_, own)| !own) {
            return None;
        }
        let own = encloses(faces, group)?;
        if all.is_some_and(|all| all != own) {
            return None;
        }
        all = Some(own);
    }
    all
}

/// Whether the first face of a group whose triangles close looks out of what
/// they enclose, as the sign of its volume says. `None` where that is not
/// known for sure.
///
/// The faces themselves enclose as much but for what fits between them and
/// their triangles. Of a group thinner than that the triangles are asked as
/// what they are, a closed body of their own. Where no two of them run
/// through each other its volume has the right sign, however small it is.
fn encloses(faces: &[FaceTriangles<'_>], group: &[(usize, bool)]) -> Option<bool> {
    /// Corners may have moved by some steps of their coordinates, and two
    /// triangles run through each other by as much.
    const STEPS: f64 = 16.0;

    let about = group
        .iter()
        .find_map(|&(face, _)| faces[face].mesh.positions.first().copied())?;
    let mut summed = TriangleVolume::about(about);
    let mut between = 0.0;
    for &(face, own) in group {
        between += 2.0 * faces[face].off * summed.add(faces[face].mesh, own);
    }
    let (volume, rounding) = (summed.volume(), STEPS * summed.rounding());
    let is_clear = volume.abs() > rounding
        && (volume.abs() > between + rounding
            || !runs_through_itself(faces, group, STEPS * summed.step()));
    is_clear.then_some(volume > 0.0)
}

/// For each of the groups `asked`, which close, whether it lies in an odd
/// number of others, in the material or in a void of some. `None` unless all
/// of a few of its corners that can tell say the same.
///
/// Most parts of most bodies lie beside each other, and a corner in the box of
/// no other group lies in none. It is held only against those whose boxes it
/// lies in, one by one, so that the work grows with how many parts come into
/// each other's boxes and not with how many lie behind them. Of a group none of
/// whose corners the triangles can tell, `hold` is asked, once for each other.
fn lie_in_others(
    faces: &[FaceTriangles<'_>],
    groups: &[Group],
    closed: &[bool],
    asked: &[usize],
    hold: &mut Hold<'_>,
) -> Vec<Option<bool>> {
    // What may hold a part: each group that closes, and all that do not as
    // one, as only together they bound anything.
    let (whole, open): (Vec<usize>, Vec<usize>) =
        (0..groups.len()).partition(|&group| closed[group]);
    let holders: Vec<Vec<usize>> = whole
        .into_iter()
        .map(|group| vec![group])
        .chain((!open.is_empty()).then_some(open))
        .collect();
    let boxes: Vec<(usize, Aabb3)> = holders
        .iter()
        .enumerate()
        .filter_map(|(index, holder)| {
            let members = || holder.iter().flat_map(|&group| &groups[group]);
            let points = members().flat_map(|&(face, _)| &faces[face].mesh.positions);
            let bounds = Aabb3::try_from_points(points.copied())?;
            let off = members().map(|&(face, _)| faces[face].off);
            Some((index, bounds.expanded(2.0 * off.fold(0.0, f64::max))))
        })
        .collect();
    let tree = Bvh::build(&boxes);
    let mut bodies: Vec<Option<Body>> = Vec::new();
    bodies.resize_with(holders.len(), || None);
    let mut work = Work::of(MAX_RAYS_AT_PARTS);
    let mut around = Vec::new();
    // For each group its corners, those the triangles tell of or else some that
    // are left to ask of some holders, which may turn what is said of them.
    let mut told: Vec<Vec<(bool, Point3, Vec<usize>)>> = Vec::with_capacity(asked.len());
    for &group in asked {
        let meshes = || groups[group].iter().map(|&(face, _)| faces[face].mesh);
        let count: usize = meshes().map(|mesh| mesh.positions.len()).sum();
        let some = meshes()
            .flat_map(|mesh| mesh.positions.iter().copied())
            .step_by((count / CORNERS).max(1))
            .take(CORNERS);
        let (mut sure, mut unsure) = (Vec::new(), Vec::new());
        for (turn, corner) in some.enumerate() {
            tree.query_overlap_into(&Aabb3::from_points([corner]), &mut around);
            around.retain(|&holder| holders[holder] != [group]);
            let (mut is_in, mut left) = (false, Vec::new());
            for &holder in &around {
                let body = bodies[holder].get_or_insert_with(|| {
                    Body::of(faces, holders[holder].iter().map(|&group| &groups[group]))
                });
                match body.holds(corner, turn, &mut work) {
                    Some(is_held) => is_in ^= is_held,
                    None => left.push(holder),
                }
            }
            if left.is_empty() {
                sure.push((is_in, corner, left));
                if sure.len() == WANTED {
                    break;
                }
            } else {
                unsure.push((is_in, corner, left));
            }
        }
        if sure.is_empty() {
            unsure.compact_sort_by(|a, b| a.2.len().cmp(&b.2.len()));
            unsure.truncate(WANTED);
            sure = unsure;
        }
        told.push(sure);
    }

    let mut questions: Vec<Vec<(usize, usize)>> = vec![Vec::new(); holders.len()];
    for (index, corners) in told.iter().enumerate() {
        for (at, (_, _, left)) in corners.iter().enumerate() {
            for &holder in left {
                questions[holder].push((index, at));
            }
        }
    }
    for (holder, questions) in questions.iter().enumerate() {
        if questions.is_empty() {
            continue;
        }
        let members = holders[holder].iter().flat_map(|&group| &groups[group]);
        let places: Vec<usize> = members.map(|&(face, _)| face).collect();
        let points: Vec<Point3> = questions.iter().map(|&(of, at)| told[of][at].1).collect();
        for (&(of, at), is_held) in questions.iter().zip(hold(&places, &points)) {
            if let Some(is_held) = is_held {
                let (is_in, _, left) = &mut told[of][at];
                *is_in ^= is_held;
                left.retain(|&other| other != holder);
            }
        }
    }

    told.iter()
        .map(|corners| {
            let mut sure = corners.iter().filter(|(_, _, left)| left.is_empty());
            let &(is_in, ..) = sure.next()?;
            sure.all(|&(other, ..)| other == is_in).then_some(is_in)
        })
        .collect()
}

/// Whether any two triangles of a group run through each other by more than
/// `depth`, or are too many to see.
fn runs_through_itself(faces: &[FaceTriangles<'_>], group: &[(usize, bool)], depth: f64) -> bool {
    let triangles: Vec<[Point3; 3]> = group
        .iter()
        .flat_map(|&(face, _)| corners(faces[face].mesh))
        .collect();
    let boxes: Vec<(usize, Aabb3)> = triangles
        .iter()
        .enumerate()
        .map(|(index, corners)| (index, Aabb3::from_points(*corners)))
        .collect();
    let tree = Bvh::build(&boxes);
    let mut near = Vec::new();
    let mut left = MAX_PAIRS;
    for (index, &own) in triangles.iter().enumerate() {
        tree.query_overlap_into(&boxes[index].1, &mut near);
        let Some(rest) = left.checked_sub(near.len()) else {
            return true;
        };
        left = rest;
        if near
            .iter()
            .any(|&other| other > index && triangles_cross(own, triangles[other], depth, depth))
        {
            return true;
        }
    }
    false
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
    let boxes: Vec<(usize, Aabb3)> = faces
        .iter()
        .enumerate()
        .filter_map(|(index, face)| {
            let points = face.mesh.positions.iter().copied();
            Some((index, Aabb3::try_from_points(points)?))
        })
        .collect();
    let mut is_asked = vec![false; faces.len()];
    for &place in of {
        is_asked[place] = true;
    }
    let (asked, others): (Vec<_>, Vec<_>) = boxes.iter().partition(|(index, _)| is_asked[*index]);
    // Most triangles of most faces come near no other face: only those are
    // held against each other that lie in the box of one.
    let (asked, others) = (Bvh::build(&asked), Bvh::build(&others));
    let mut near = Vec::new();
    let mut meets = |tree: &Bvh, index: usize, corners: [Point3; 3]| {
        tree.query_overlap_into(&Aabb3::from_points(corners), &mut near);
        near.iter().any(|&other| other != index)
    };
    let mut triangles: Vec<(usize, [Point3; 3])> = Vec::new();
    let mut asking = Vec::new();
    for (index, face) in faces.iter().enumerate() {
        for corners in corners(face.mesh) {
            let meets_asked = meets(&asked, index, corners);
            if is_asked[index] && (meets_asked || meets(&others, index, corners)) {
                asking.push((index, corners));
            }
            if meets_asked {
                triangles.push((index, corners));
            }
        }
    }
    let boxes: Vec<(usize, Aabb3)> = triangles
        .iter()
        .enumerate()
        .map(|(index, (_, corners))| (index, Aabb3::from_points(*corners)))
        .collect();
    let tree = Bvh::build(&boxes);
    let mut left = MAX_PAIRS;
    for (place, own) in asking {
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
    false
}

/// A point by its coordinates, equal where they are.
fn place(point: Point3) -> [u64; 3] {
    // No negative zero.
    point.0.map(|at| (at + 0.0).to_bits())
}

/// Faces by what their triangles say of each other.
struct Related {
    groups: Vec<Group>,
    /// For each group whether its triangles close.
    closed: Vec<bool>,
    /// Whether some say two things of each other.
    contradicted: bool,
}

impl Related {
    fn of(faces: &[FaceTriangles<'_>]) -> Self {
        let (neighbours, closes) = neighbours(faces);
        let mut related = Self {
            groups: Vec::new(),
            closed: Vec::new(),
            contradicted: false,
        };
        // Whether each face looks as the first of its group does.
        let mut as_first: Vec<Option<bool>> = vec![None; faces.len()];
        for first in 0..faces.len() {
            if as_first[first].is_some() {
                continue;
            }
            as_first[first] = Some(true);
            let mut group = Vec::new();
            let mut queue = VecDeque::from([(first, true)]);
            while let Some((face, own)) = queue.pop_front() {
                group.push((face, own));
                for &(next, alike) in &neighbours[face] {
                    if let Some(side) = as_first[next] {
                        related.contradicted |= side != (own == alike);
                    } else {
                        as_first[next] = Some(own == alike);
                        queue.push_back((next, own == alike));
                    }
                }
            }
            related
                .closed
                .push(group.iter().all(|&(face, _)| closes[face]));
            related.groups.push(group);
        }
        related
    }
}

/// For each face those its triangles share a stretch of boundary with, and
/// whether both look the same way; and whether all of its boundary is shared
/// so, each stretch with one other face and all those with one face alike.
fn neighbours(faces: &[FaceTriangles<'_>]) -> (Vec<Vec<(usize, bool)>>, Vec<bool>) {
    /// The faces at a stretch of boundary, each with whether it runs from the
    /// lower end to the higher, and how many there are.
    struct Stretch {
        first: (usize, bool),
        second: Option<(usize, bool)>,
        count: usize,
    }
    let mut closes = Vec::with_capacity(faces.len());
    let mut stretches: DetHashMap<[[u64; 3]; 2], Stretch> = DetHashMap::default();
    let mut sides = Vec::new();
    for (index, face) in faces.iter().enumerate() {
        closes.push(boundary(face.mesh, &mut sides) && !face.mesh.indices.is_empty());
        for &(from, to) in &sides {
            let forward = from < to;
            let ends = if forward { [from, to] } else { [to, from] };
            let used = (index, forward);
            let stretch = stretches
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
            if stretch.count > 2 {
                closes[index] = false;
            }
        }
    }
    // How many stretches of two faces say they look the same way, and how
    // many that they do not.
    let mut pairs: DetHashMap<[usize; 2], [usize; 2]> = DetHashMap::default();
    for stretch in stretches.values() {
        let (a, a_forward) = stretch.first;
        match stretch.second {
            Some((b, b_forward)) if stretch.count == 2 => {
                pairs.entry([a.min(b), a.max(b)]).or_default()
                    [usize::from(a_forward == b_forward)] += 1;
            }
            second => {
                closes[a] = false;
                if let Some((b, _)) = second {
                    closes[b] = false;
                }
            }
        }
    }
    let mut neighbours = vec![Vec::new(); faces.len()];
    for (&[a, b], &[alike, unlike]) in &pairs {
        // Triangles that fold over each other at a corner say either.
        if alike > 0 && unlike > 0 {
            closes[a] = false;
            closes[b] = false;
        }
        if alike != unlike {
            neighbours[a].push((b, alike > unlike));
            neighbours[b].push((a, alike > unlike));
        }
    }
    for of_one in &mut neighbours {
        of_one.compact_sort_unstable();
    }
    (neighbours, closes)
}

/// The sides of the triangles of `mesh` that no other of them has, as they
/// run. Whether each of the rest is one of two that run against each other.
fn boundary(mesh: &TriangleMesh, sides: &mut Vec<([u64; 3], [u64; 3])>) -> bool {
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
    let mut in_pairs = true;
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
        } else {
            in_pairs &= same == 2 && sides[at] != sides[at + 1];
        }
        at += same;
    }
    sides.truncate(kept);
    in_pairs
}

/// A triangle of a body.
#[derive(Clone, Copy)]
struct BodyTriangle {
    corners: [Point3; 3],
    /// How far it may lie from its face.
    off: f64,
}

/// What rays may still cost.
struct Work {
    rays: usize,
    boxes: usize,
    /// The triangles whose boxes the last one met.
    met: Vec<usize>,
}

impl Work {
    const fn of(rays: usize) -> Self {
        Self {
            rays,
            boxes: MAX_MET,
            met: Vec::new(),
        }
    }
}

/// The triangles of a body or of a part of it, to be met by rays.
struct Body {
    triangles: Vec<BodyTriangle>,
    tree: Bvh,
    /// Less than this apart, coordinates do not tell two points from one.
    rounding: f64,
}

impl Body {
    fn of<'a>(faces: &[FaceTriangles<'_>], groups: impl Iterator<Item = &'a Group>) -> Self {
        let triangles: Vec<BodyTriangle> = groups
            .flatten()
            .flat_map(|&(face, _)| {
                let FaceTriangles { mesh, off, .. } = faces[face];
                corners(mesh).map(move |corners| BodyTriangle { corners, off })
            })
            .collect();
        let most = triangles
            .iter()
            .flat_map(|triangle| triangle.corners)
            .flat_map(|corner| corner.0)
            .fold(0.0_f64, |most, at| most.max(at.abs()));
        let rounding = 64.0 * f64::EPSILON * most;
        // As far round each as its face may be.
        let boxes: Vec<(usize, Aabb3)> = triangles
            .iter()
            .enumerate()
            .map(|(index, triangle)| {
                let bounds = Aabb3::from_points(triangle.corners);
                (index, bounds.expanded(2.0 * triangle.off + rounding))
            })
            .collect();
        Self {
            tree: Bvh::build(&boxes),
            triangles,
            rounding,
        }
    }

    /// Whether `corner`, of none of these triangles, lies inside them.
    /// `turn` picks the ways the rays go.
    fn holds(&self, corner: Point3, turn: usize, work: &mut Work) -> Option<bool> {
        /// Ways tried.
        const WAYS: usize = 3;

        if self.is_near(corner, work)? {
            return None;
        }
        (0..WAYS).find_map(|way| {
            #[allow(clippy::cast_precision_loss)]
            let at = (turn * WAYS + way) as f64;
            let (sin, cos) = at.mul_add(1.3, 0.37).sin_cos();
            let up = at.mul_add(2.1, 0.19).sin();
            let way = Vec3::new(cos, sin, up).normalize().ok()?;
            let crossed = self.crossed(corner, way, None, work)?;
            Some(crossed % 2 == 1)
        })
    }

    /// Whether these come so near `point` that it may lie on either side of
    /// them. `None` where that costs too much.
    fn is_near(&self, point: Point3, work: &mut Work) -> Option<bool> {
        self.tree
            .query_overlap_into(&Aabb3::from_points([point]), &mut work.met);
        work.boxes = work.boxes.checked_sub(work.met.len())?;
        Some(work.met.iter().any(|&index| {
            let BodyTriangle {
                corners: [a, b, c],
                off,
            } = self.triangles[index];
            (closest_point_on_triangle(point, a, b, c) - point).length()
                <= 2.0 * off + self.rounding
        }))
    }

    /// Whether the first face of a group looks outward, by the largest of its
    /// faces; each is given with whether it looks as the first does.
    fn first_looks_outward(
        &self,
        faces: &[FaceTriangles<'_>],
        group: &[(usize, bool)],
        work: &mut Work,
    ) -> Option<bool> {
        let size = |face: usize| -> f64 { corners(faces[face].mesh).map(doubled_area).sum() };
        let mut sized: Vec<(f64, usize, bool)> = group
            .iter()
            .map(|&(face, own)| (size(face), face, own))
            .collect();
        sized.compact_sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
        sized.into_iter().take(ANCHORS).find_map(|(_, face, own)| {
            let outward = self.looks_outward(faces[face], work)?;
            Some(outward == own)
        })
    }

    /// Whether a face looks outward. `None` unless every one of a few of its
    /// triangles that can tell says the same.
    fn looks_outward(&self, face: FaceTriangles<'_>, work: &mut Work) -> Option<bool> {
        let mut largest: Vec<[Point3; 3]> = corners(face.mesh).collect();
        largest.compact_sort_by(|a, b| doubled_area(*b).total_cmp(&doubled_area(*a)));
        // From all over the larger half.
        let step = (largest.len() / (2 * TRIANGLES)).max(1);
        let mut verdict = None;
        let mut agreeing = 0;
        for (index, &corners) in largest.iter().step_by(step).take(TRIANGLES).enumerate() {
            let Some(outward) = self.triangle_looks_outward(corners, face.off, index, work) else {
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
        &self,
        [a, b, c]: [Point3; 3],
        off: f64,
        turn: usize,
        work: &mut Work,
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
        let own = BodyTriangle {
            corners: [a, b, c],
            off,
        };
        let ahead = self.crossed(middle, way, Some(own), work)?;
        let behind = self.crossed(middle, -way, Some(own), work)?;
        (ahead % 2 != behind % 2).then_some(ahead % 2 == 0)
    }

    /// Triangles other than its `own` that a ray crosses. `None` where it passes
    /// through a side or corner of one, or one lies so near that the faces may
    /// be the other way round.
    fn crossed(
        &self,
        from: Point3,
        way: Vec3,
        own: Option<BodyTriangle>,
        work: &mut Work,
    ) -> Option<usize> {
        /// Nearer than this share of a triangle to one of its sides, a ray
        /// may have missed it.
        const SIDE: f64 = 1e-9;

        work.rays = work.rays.checked_sub(1)?;
        self.tree.query_ray_into(from, way, &mut work.met);
        let Some(boxes) = work.boxes.checked_sub(work.met.len()) else {
            work.boxes = 0;
            return None;
        };
        work.boxes = boxes;
        let mut count = 0;
        for other in work.met.iter().map(|&index| self.triangles[index]) {
            if own.is_some_and(|own| own.corners == other.corners) {
                continue;
            }
            let [a, b, c] = other.corners;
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
            let off = own.map_or(0.0, |own| own.off) + other.off;
            if distance.abs() <= 2.0 * off + self.rounding || (inside <= SIDE && distance > 0.0) {
                return None;
            }
            if distance > 0.0 {
                count += 1;
            }
        }
        Some(count)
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
