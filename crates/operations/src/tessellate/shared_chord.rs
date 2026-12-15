//! Interior chords two faces' triangulations both draw between the same
//! shared boundary vertices (#2375, 3e-8 past the cross drill's tangency).
//!
//! Where two faces bound a sliver thinner than the deflection between the
//! same two boundary chains (a bar wall and a drill wall either side of a
//! tongue a few microns thick), each face may triangulate the sliver with
//! no interior vertex. Both then connect the same pair of shared boundary
//! vertices by an interior chord: an edge used twice by each face, four
//! times in the mesh, so the closed mesh is non-manifold although every
//! face's own mesh is sound and the B-rep is valid. Where the two faces also
//! draw the same triangle, the coincident-triangle pass that runs later
//! cancels the pair and joins the faces' meshes through the sliver: closed,
//! but with a handle the solid does not have.
//!
//! The chord is the faces' common secant, so each face's surface lies off it
//! by its own sag there. This pass keeps one face's chord and splits the
//! others' at the point of their own surface nearest the chord's middle: the
//! two triangles each split face has on the chord become four through that
//! vertex, which no other face uses. Each split face's mesh stays a 2-manifold
//! with the same boundary, every new vertex lies on its face's carrier, and
//! the chord is left with the two triangles of the face kept.
//!
//! The pass reads only edges joining two vertices of the shared boundary
//! pool (only those can be drawn by two faces), and acts only on an edge it
//! can bring to exactly two uses: every curved face using it draws it as an
//! interior chord (once each way), and the other uses are none (one curved
//! face keeps its chord) or two (by faces the pass does not split, such as a
//! planar face). A face is split only if each of the four triangles it
//! would get faces out of the face (along its outward normal, reversed
//! faces included) by a margin clear of rounding: a split point past a
//! triangle's side of the chord, which would turn it over, or onto its far
//! edge, which would flatten it, leaves every use of the chord as it was. Its work is
//! `n log n` in the triangles plus the pool, and a mesh with no pool edge
//! used more than twice is returned untouched.

use remus_math::compact_sort::CompactSort;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::FaceId;

use super::TriangleMesh;
use super::cone_chart::chart_face;
use super::surface_normal::{face_chart_normal_checked, face_chart_normal_with_grid};

/// Rounds of detection and splitting. A round skips a chord whose triangles
/// an earlier split of the same round changed, and splitting never draws a
/// new chord between pool vertices, so each round can only shrink the set.
const MAX_ROUNDS: usize = 8;

/// How far a split's new triangle must face out of its face: its area
/// vector's component along the outward normal at its centroid, against its
/// longest edge squared. Twice the triangle's height over that edge, in
/// units of the edge: far above rounding (about `1e-16` relative), far below
/// what the split triangles of the K10 cuts show (`2e-3` and up).
const MIN_OUTWARD: f64 = 1e-9;

/// The triangles `[start, end)` one curved face appended to the mesh.
#[derive(Debug, Clone, Copy)]
pub(super) struct FaceTriangles {
    /// The face that produced them.
    pub face: FaceId,
    /// Its index in the face set, for the parallel triangle attribution.
    pub face_index: u32,
    /// First triangle.
    pub start: usize,
    /// One past the last triangle.
    pub end: usize,
}

/// One use of an undirected pool edge `(lo, hi)` by triangle `tri`.
#[derive(Debug, Clone, Copy)]
struct EdgeUse {
    hi: u32,
    tri: u32,
}

/// Split every interior chord that two faces share (module docs).
///
/// `pool_len` bounds the shared boundary pool: vertices below it may be on
/// several faces' boundaries, vertices from it on belong to one face.
/// `ranges` are the faces that may be split, in triangle order; triangles
/// outside them are kept as they are. `tri_faces`, when tracked, gains the
/// face index of every appended triangle. Returns the number of chords split.
///
/// # Errors
///
/// Returns an error if a face of `ranges` cannot be read.
pub(super) fn split_shared_interior_chords(
    topo: &Topology,
    mesh: &mut TriangleMesh,
    pool_len: usize,
    ranges: &[FaceTriangles],
    mut tri_faces: Option<&mut Vec<u32>>,
) -> Result<usize, crate::OperationsError> {
    #[cfg(test)]
    if test_hooks::disabled() {
        return Ok(0);
    }
    #[cfg(test)]
    test_hooks::reset_steps();
    #[cfg(test)]
    let mut record = test_hooks::Record {
        triangles_in: mesh.indices.len() / 3,
        vertices_in: mesh.positions.len(),
        overused_uses: 0,
        owner_steps: 0,
        splits: 0,
        triangles_out: 0,
        vertices_out: 0,
    };
    let original_tris = mesh.indices.len() / 3;
    // Owner (index into `ranges`) of every triangle a split appended.
    let mut appended: Vec<usize> = Vec::new();
    let mut split_count = 0;
    for _ in 0..MAX_ROUNDS {
        let groups = overused_pool_edges(mesh, pool_len);
        #[cfg(test)]
        if appended.is_empty() {
            record.overused_uses = groups.iter().map(|(_, uses)| uses.len()).sum();
        }
        if groups.is_empty() {
            break;
        }
        let owner = |tri: usize| -> Option<usize> {
            if tri >= original_tris {
                return appended.get(tri - original_tris).copied();
            }
            let at = ranges.partition_point(|r| r.end <= tri);
            ranges
                .get(at)
                .filter(|r| r.start <= tri && tri < r.end)
                .map(|_| at)
        };
        let mut touched = vec![false; mesh.indices.len() / 3];
        let mut plans: Vec<Split> = Vec::new();
        for (lo, uses) in &groups {
            if uses.iter().any(|u| touched[u.tri as usize]) {
                continue;
            }
            let Some(group) = plan_group(topo, mesh, *lo, uses, ranges, &owner)? else {
                continue;
            };
            for split in &group {
                for &tri in &split.tris {
                    touched[tri] = true;
                }
            }
            plans.extend(group);
        }
        if plans.is_empty() {
            break;
        }
        for split in plans {
            let p = u32::try_from(mesh.positions.len()).map_err(|_| {
                crate::OperationsError::InvalidInput {
                    reason: "mesh vertex count exceeds u32".into(),
                }
            })?;
            if mesh.normals.len() == mesh.positions.len() {
                mesh.normals.push(split.normal);
            }
            mesh.positions.push(split.point);
            for tri in split.tris {
                let [u, v, w] = rotated_to_edge(mesh, tri, split.a, split.b);
                mesh.indices[tri * 3..tri * 3 + 3].copy_from_slice(&[u, p, w]);
                mesh.indices.extend_from_slice(&[p, v, w]);
                appended.push(split.range);
                if let Some(tf) = tri_faces.as_deref_mut() {
                    tf.push(ranges[split.range].face_index);
                }
            }
            split_count += 1;
        }
    }
    #[cfg(test)]
    {
        record.owner_steps = test_hooks::steps();
        record.splits = split_count;
        record.triangles_out = mesh.indices.len() / 3;
        record.vertices_out = mesh.positions.len();
        test_hooks::push(record);
    }
    Ok(split_count)
}

/// Pool edges used more than twice, as `(lo, uses)` with every use's `hi`
/// equal within a group, in increasing `(lo, hi)` order.
fn overused_pool_edges(mesh: &TriangleMesh, pool_len: usize) -> Vec<(u32, Vec<EdgeUse>)> {
    let pool = u32::try_from(pool_len).unwrap_or(u32::MAX);
    let pool_edge = |a: u32, b: u32| a < pool && b < pool && a != b;
    // Counting sort of pool-edge uses by their smaller vertex.
    let mut start = vec![0_u32; pool_len + 1];
    for tri in mesh.indices.chunks_exact(3) {
        for (a, b) in [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])] {
            if pool_edge(a, b) {
                start[a.min(b) as usize + 1] += 1;
            }
        }
    }
    for i in 1..start.len() {
        start[i] += start[i - 1];
    }
    let total = start[pool_len] as usize;
    let mut cursor = start.clone();
    let mut uses = vec![EdgeUse { hi: 0, tri: 0 }; total];
    for (t, tri) in mesh.indices.chunks_exact(3).enumerate() {
        for (a, b) in [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])] {
            if pool_edge(a, b) {
                let slot = &mut cursor[a.min(b) as usize];
                #[allow(clippy::cast_possible_truncation)]
                {
                    uses[*slot as usize] = EdgeUse {
                        hi: a.max(b),
                        tri: t as u32,
                    };
                }
                *slot += 1;
            }
        }
    }
    let mut groups = Vec::new();
    for (lo, bucket) in start.windows(2).enumerate() {
        let (from, to) = (bucket[0] as usize, bucket[1] as usize);
        if to - from < 3 {
            continue;
        }
        let bucket = &mut uses[from..to];
        // Keys `(hi, tri)` are distinct per use but for a triangle using
        // one edge twice, whose two uses are identical: any order is one.
        bucket.compact_sort_unstable_by_key(|u| (u.hi, u.tri));
        let mut i = 0;
        while i < bucket.len() {
            let mut j = i + 1;
            while j < bucket.len() && bucket[j].hi == bucket[i].hi {
                j += 1;
            }
            if j - i > 2 {
                #[allow(clippy::cast_possible_truncation)]
                groups.push((lo as u32, bucket[i..j].to_vec()));
            }
            i = j;
        }
    }
    groups
}

/// One face's split of one chord `a`–`b`.
struct Split {
    range: usize,
    a: u32,
    b: u32,
    tris: Vec<usize>,
    point: Point3,
    normal: Vec3,
}

/// The splits that bring one over-used pool edge to exactly two uses, or
/// `None` when no such set of splits exists or a split point is not sound.
fn plan_group(
    topo: &Topology,
    mesh: &TriangleMesh,
    lo: u32,
    uses: &[EdgeUse],
    ranges: &[FaceTriangles],
    owner: &impl Fn(usize) -> Option<usize>,
) -> Result<Option<Vec<Split>>, crate::OperationsError> {
    let hi = uses[0].hi;
    let (a, b) = (mesh.positions[lo as usize], mesh.positions[hi as usize]);
    let mid = Point3::new(
        0.5 * (a.x() + b.x()),
        0.5 * (a.y() + b.y()),
        0.5 * (a.z() + b.z()),
    );
    let half = 0.5 * (b - a).length();
    if half.is_nan() || half <= 0.0 {
        return Ok(None);
    }
    // Per owning face: its triangles on the edge, with their direction,
    // grouped by sorting the owned uses (`n log n` however many faces).
    let mut fixed_uses = 0;
    let mut owned: Vec<(usize, usize, bool)> = Vec::with_capacity(uses.len());
    for u in uses {
        let tri = u.tri as usize;
        match owner(tri) {
            Some(range) => owned.push((range, tri, directed(mesh, tri, lo, hi))),
            None => fixed_uses += 1,
        }
    }
    // Keys `(range, tri)` repeat only for a triangle using the edge twice,
    // whose two entries are identical: any order of them is one.
    owned.compact_sort_unstable_by_key(|&(range, tri, _)| {
        #[cfg(test)]
        test_hooks::step();
        (range, tri)
    });
    let faces: Vec<&[(usize, usize, bool)]> = owned.chunk_by(|x, y| x.0 == y.0).collect();
    // Every owned use must be one face's interior chord: once each way.
    if faces
        .iter()
        .any(|list| list.len() != 2 || list[0].2 == list[1].2)
    {
        return Ok(None);
    }
    let keep_one = match fixed_uses {
        0 if faces.len() >= 2 => true,
        2 if !faces.is_empty() => false,
        _ => return Ok(None),
    };
    let mut candidates = Vec::with_capacity(faces.len());
    for list in faces {
        let range = list[0].0;
        let face_id = ranges[range].face;
        let charted = chart_face(topo, face_id)?;
        let surface = charted.surface();
        let reversed = charted.is_reversed();
        let Some(point) = surface
            .project_point(mid)
            .and_then(|(u, v)| surface.evaluate(u, v))
        else {
            return Ok(None);
        };
        let sag = (point - mid).length();
        // A point farther than half the chord from its middle is not the
        // surface across this chord (a projection onto another branch).
        if !sag.is_finite() || sag > half {
            return Ok(None);
        }
        let mut grid = None;
        let Some(normal) = face_chart_normal_with_grid(surface, point, &mut grid) else {
            return Ok(None);
        };
        let normal = if reversed {
            Vec3::new(-normal.x(), -normal.y(), -normal.z())
        } else {
            normal
        };
        let tris: Vec<usize> = list.iter().map(|&(_, tri, _)| tri).collect();
        for &tri in &tris {
            let [u, v, w] = rotated_to_edge(mesh, tri, lo, hi);
            let [pu, pv, pw] = [u, v, w].map(|i| mesh.positions[i as usize]);
            if !faces_out(surface, reversed, &mut grid, [pu, point, pw])
                || !faces_out(surface, reversed, &mut grid, [point, pv, pw])
            {
                return Ok(None);
            }
        }
        candidates.push((
            sag,
            Split {
                range,
                a: lo,
                b: hi,
                tris,
                point,
                normal,
            },
        ));
    }
    if keep_one {
        // Keep the face lying closest to the chord (the first such face on a
        // tie, in face order): it needs no vertex there.
        let flattest = candidates
            .iter()
            .enumerate()
            .min_by(|(_, x), (_, y)| {
                x.0.total_cmp(&y.0).then(
                    ranges[x.1.range]
                        .face_index
                        .cmp(&ranges[y.1.range].face_index),
                )
            })
            .map(|(i, _)| i);
        if let Some(i) = flattest {
            candidates.remove(i);
        }
    }
    Ok(Some(candidates.into_iter().map(|(_, s)| s).collect()))
}

/// Whether triangle `[a, b, c]` faces out of its face on `surface`
/// (`reversed` as the face takes it) by [`MIN_OUTWARD`]: wound round the
/// outward normal at its centroid, and not collapsed onto an edge.
fn faces_out(
    surface: &remus_topology::face::FaceSurface,
    reversed: bool,
    grid: &mut Option<remus_math::nurbs::projection::SurfaceSeedGrid>,
    [a, b, c]: [Point3; 3],
) -> bool {
    let centroid = Point3::new(
        (a.x() + b.x() + c.x()) / 3.0,
        (a.y() + b.y() + c.y()) / 3.0,
        (a.z() + b.z() + c.z()) / 3.0,
    );
    let Some(normal) = face_chart_normal_checked(surface, centroid, grid) else {
        return false;
    };
    let outward = (b - a).cross(c - a).dot(normal);
    let outward = if reversed { -outward } else { outward };
    let longest = [(b - a), (c - b), (a - c)]
        .iter()
        .map(|e| e.dot(*e))
        .fold(0.0, f64::max);
    outward.is_finite() && outward > MIN_OUTWARD * longest
}

/// Whether triangle `tri` runs its edge `lo`–`hi` from `lo` to `hi`.
fn directed(mesh: &TriangleMesh, tri: usize, lo: u32, hi: u32) -> bool {
    let t = &mesh.indices[tri * 3..tri * 3 + 3];
    (0..3).any(|k| t[k] == lo && t[(k + 1) % 3] == hi)
}

/// Triangle `tri`'s corners `[u, v, w]` in its own cyclic order, with
/// `u`–`v` its edge between `a` and `b` (either way round).
fn rotated_to_edge(mesh: &TriangleMesh, tri: usize, a: u32, b: u32) -> [u32; 3] {
    let t = [
        mesh.indices[tri * 3],
        mesh.indices[tri * 3 + 1],
        mesh.indices[tri * 3 + 2],
    ];
    let k = (0..3)
        .find(|&k| {
            let (u, v) = (t[k], t[(k + 1) % 3]);
            (u == a && v == b) || (u == b && v == a)
        })
        .unwrap_or(0);
    [t[k], t[(k + 1) % 3], t[(k + 2) % 3]]
}

/// Test-only switch and work log of the pass.
#[cfg(test)]
pub(super) mod test_hooks {
    use std::cell::{Cell, RefCell};

    /// The work of one call of the pass.
    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    pub(in crate::tessellate) struct Record {
        /// Triangles and vertices of the mesh handed to the pass.
        pub triangles_in: usize,
        pub vertices_in: usize,
        /// Uses of pool edges used more than twice in that mesh.
        pub overused_uses: usize,
        /// Steps grouping the over-used chords' uses by owning face (calls
        /// of the sort's key, two per comparison).
        pub owner_steps: u64,
        /// Chords split, one per face split along one.
        pub splits: usize,
        /// Triangles and vertices of the mesh the pass returned.
        pub triangles_out: usize,
        pub vertices_out: usize,
    }

    thread_local! {
        static DISABLED: Cell<bool> = const { Cell::new(false) };
        static LOG: RefCell<Vec<Record>> = const { RefCell::new(Vec::new()) };
        static STEPS: Cell<u64> = const { Cell::new(0) };
    }

    pub(super) fn reset_steps() {
        STEPS.with(|s| s.set(0));
    }

    pub(super) fn step() {
        STEPS.with(|s| s.set(s.get() + 1));
    }

    pub(super) fn steps() -> u64 {
        STEPS.with(Cell::get)
    }

    pub(super) fn disabled() -> bool {
        DISABLED.with(Cell::get)
    }

    pub(super) fn push(record: Record) {
        LOG.with(|log| log.borrow_mut().push(record));
    }

    /// Run `f` with the pass on (`true`) or off on this thread, returning
    /// its value and the record of every call of the pass it made.
    pub(in crate::tessellate) fn with_pass<T>(on: bool, f: impl FnOnce() -> T) -> (T, Vec<Record>) {
        struct Reset;
        impl Drop for Reset {
            fn drop(&mut self) {
                DISABLED.with(|d| d.set(false));
            }
        }
        LOG.with(|log| log.borrow_mut().clear());
        DISABLED.with(|d| d.set(!on));
        let _reset = Reset;
        let value = f();
        (
            value,
            LOG.with(|log| std::mem::take(&mut *log.borrow_mut())),
        )
    }
}
