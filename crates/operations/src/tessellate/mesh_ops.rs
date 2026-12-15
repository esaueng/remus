//! Mesh validation and boundary operations.

use remus_math::det_hash::{DetHashMap, DetHashSet};
use remus_math::filtered::filtered_orient2d;
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

use super::TriangleMesh;
use super::edge_sampling::sample_edge;
use remus_math::compact_sort::CompactSort;

/// 1µm position-quantization grid for coincident-triangle dedupe: tight
/// enough that legitimately distinct CAD features (down to ~10µm geometry
/// like thin plates) keep separate keys, while still merging post-merge
/// floating-point noise in coincident vertices that boundary-vertex welding
/// didn't catch. Shared with the mesh-boolean output self-check so both
/// measure manifoldness on the same weld grid.
pub const COINCIDENT_DEDUPE_GRID: f64 = 1e-6;

/// Check if a mesh is a closed 2-manifold.
///
/// Returns `true` iff the mesh contains at least one triangle and every edge
/// is shared by exactly 2 triangles: no gaps (boundary edges), no branching
/// (non-manifold edges). Useful for
/// validating that `tessellate_solid` produces watertight meshes suitable
/// for slicers and downstream geometric operations.
#[must_use]
pub fn is_watertight(mesh: &TriangleMesh) -> bool {
    !mesh.indices.is_empty()
        && mesh.indices.len().is_multiple_of(3)
        && edge_census(mesh)
            == MeshEdgeCensus {
                boundary_edges: 0,
                non_manifold_edges: 0,
            }
}

/// Count boundary (one-sided) edges in a mesh.
///
/// A boundary edge is one where the half-edge `(a, b)` exists but `(b, a)`
/// does not. Returns the number of such edges. A watertight mesh has 0.
#[must_use]
pub fn boundary_edge_count(mesh: &TriangleMesh) -> usize {
    edge_census(mesh).boundary_edges
}

/// Count non-manifold (branching) edges in a mesh.
///
/// An undirected edge `{a, b}` is non-manifold when 3 or more triangles
/// reference it. A 2-manifold mesh has 0 such edges. Distinct from
/// [`boundary_edge_count`], which counts 1-sided edges. Use both together
/// to validate that a tessellated solid is a closed 2-manifold.
#[must_use]
pub fn non_manifold_edge_count(mesh: &TriangleMesh) -> usize {
    edge_census(mesh).non_manifold_edges
}

/// [`boundary_edge_count`] and [`non_manifold_edge_count`] of one mesh, from
/// one pass over its index list.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MeshEdgeCensus {
    /// Distinct half-edges `(a, b)` whose reverse `(b, a)` no triangle runs.
    pub boundary_edges: usize,
    /// Undirected edges (a degenerate `(a, a)` edge included) that three or
    /// more triangle sides use.
    pub non_manifold_edges: usize,
}

/// Both edge counts of `mesh`'s triangles (trailing indices short of a
/// triangle ignored), as [`boundary_edge_count`] and
/// [`non_manifold_edge_count`] define them.
///
/// Every side is keyed by its undirected edge with its direction in the low
/// bits, so sorting the keys groups each undirected edge's uses: its count is
/// the run's length, and the edge holds a boundary half-edge for each
/// direction present without the other (a degenerate side is its own
/// reverse). Index lists whose vertices fit `positions` are bucketed under
/// the smaller endpoint by a counting sort and each short bucket sorted;
/// others sort all keys at once. The hash-set and hash-map counts this
/// replaces are its oracle (see the tests).
#[must_use]
pub fn edge_census(mesh: &TriangleMesh) -> MeshEdgeCensus {
    let triangles = mesh.indices.chunks_exact(3);
    let sides = |tri: &[u32]| [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])];
    // The larger endpoint above two direction bits: 0 down, 1 degenerate,
    // 2 up. Sorting a bucket groups its uses by edge.
    let key = |i: u32, j: u32| -> u64 {
        let direction = match i.cmp(&j) {
            std::cmp::Ordering::Less => 2,
            std::cmp::Ordering::Equal => 1,
            std::cmp::Ordering::Greater => 0,
        };
        (u64::from(i.max(j)) << 2) | direction
    };
    let mut census = MeshEdgeCensus {
        boundary_edges: 0,
        non_manifold_edges: 0,
    };
    let mut tally = |run: &[u64]| {
        if run.len() > 2 {
            census.non_manifold_edges += 1;
        }
        let up = run.iter().any(|&k| k & 3 == 2);
        // Direction bits `00`: the side runs down.
        let down = run.iter().any(|&k| k.trailing_zeros() >= 2);
        census.boundary_edges += usize::from(up != down);
    };
    let Some(&max) = triangles.clone().flatten().max() else {
        return census;
    };
    let vertex_count = max as usize;
    if vertex_count < mesh.positions.len() {
        let vertex_count = vertex_count + 1;
        let mut starts = vec![0_usize; vertex_count + 1];
        for tri in triangles.clone() {
            for (i, j) in sides(tri) {
                starts[i.min(j) as usize + 1] += 1;
            }
        }
        for v in 0..vertex_count {
            starts[v + 1] += starts[v];
        }
        let mut fill = starts.clone();
        let mut keyed = vec![0_u64; starts[vertex_count]];
        for tri in triangles {
            for (i, j) in sides(tri) {
                let slot = &mut fill[i.min(j) as usize];
                keyed[*slot] = key(i, j);
                *slot += 1;
            }
        }
        for v in 0..vertex_count {
            let bucket = &mut keyed[starts[v]..starts[v + 1]];
            // Keys equal only when identical, so the unstable order is the
            // stable one.
            bucket.compact_sort_unstable();
            for run in bucket.chunk_by(|a, b| a >> 2 == b >> 2) {
                tally(run);
            }
        }
    } else {
        // Indices past the vertex list: no bucket per vertex.
        let mut keyed: Vec<(u32, u64)> = triangles
            .flat_map(|tri| sides(tri).map(|(i, j)| (i.min(j), key(i, j))))
            .collect();
        keyed.compact_sort_unstable();
        for run in keyed.chunk_by(|a, b| a.0 == b.0 && a.1 >> 2 == b.1 >> 2) {
            let keys: Vec<u64> = run.iter().map(|&(_, k)| k).collect();
            tally(&keys);
        }
    }
    census
}

#[cfg(test)]
mod edge_census_oracle_tests;

/// Position-welded mesh quality metrics.
///
/// Unlike the index-based [`boundary_edge_count`] / [`non_manifold_edge_count`],
/// these are computed after quantizing vertex positions to
/// the 1 µm coincident-dedupe grid, so position-duplicate vertices (distinct indices
/// at coincident coordinates) cannot mask a leak or fake a boundary.
#[derive(Debug, Clone, Copy)]
pub struct WeldedMeshQuality {
    /// Non-degenerate triangles retained after position welding.
    pub triangle_count: usize,
    /// Edges used by exactly one triangle (0 for a watertight mesh).
    pub boundary_edges: usize,
    /// Edges used by three or more triangles.
    pub non_manifold_edges: usize,
    /// Euler characteristic `V - E + F` of the welded mesh (2 for a single
    /// closed genus-0 shell).
    pub euler_characteristic: i64,
}

impl WeldedMeshQuality {
    /// True when the welded mesh is non-empty and has no boundary or
    /// non-manifold edges.
    #[must_use]
    pub const fn is_watertight(&self) -> bool {
        self.triangle_count > 0 && self.boundary_edges == 0 && self.non_manifold_edges == 0
    }
}

/// Compute position-welded boundary/non-manifold edge counts and the Euler
/// characteristic of a mesh.
///
/// Vertices are quantized to the coincident-dedupe grid (1 µm) so that
/// coincident-but-distinct indices weld together; degenerate (collapsed)
/// triangles are skipped.
#[must_use]
pub fn welded_mesh_quality(mesh: &TriangleMesh) -> WeldedMeshQuality {
    compact_welded_mesh_quality(mesh).unwrap_or_else(|| sparse_welded_mesh_quality(mesh))
}

/// Hash the positions of referenced corners directly for small or sparse inputs.
fn sparse_welded_mesh_quality(mesh: &TriangleMesh) -> WeldedMeshQuality {
    type Q = (i64, i64, i64);
    let s = 1.0 / COINCIDENT_DEDUPE_GRID;
    #[allow(clippy::cast_possible_truncation)]
    let q = |p: Point3| -> Q {
        (
            (p.x() * s).round() as i64,
            (p.y() * s).round() as i64,
            (p.z() * s).round() as i64,
        )
    };

    let mut verts: DetHashSet<Q> = DetHashSet::default();
    let mut edges: DetHashMap<(Q, Q), u32> = DetHashMap::default();
    let mut face_count: i64 = 0;
    for tri in mesh.indices.chunks_exact(3) {
        let Some((&pa, &pb, &pc)) = tri
            .first()
            .and_then(|&a| mesh.positions.get(a as usize))
            .zip(tri.get(1).and_then(|&b| mesh.positions.get(b as usize)))
            .zip(tri.get(2).and_then(|&c| mesh.positions.get(c as usize)))
            .map(|((a, b), c)| (a, b, c))
        else {
            return WeldedMeshQuality {
                triangle_count: 0,
                boundary_edges: usize::MAX,
                non_manifold_edges: usize::MAX,
                euler_characteristic: 0,
            };
        };
        let a = q(pa);
        let b = q(pb);
        let c = q(pc);
        if a == b || b == c || a == c {
            continue;
        }
        face_count += 1;
        for v in [a, b, c] {
            verts.insert(v);
        }
        for (p, r) in [(a, b), (b, c), (c, a)] {
            let key = if p <= r { (p, r) } else { (r, p) };
            *edges.entry(key).or_default() += 1;
        }
    }

    #[allow(clippy::cast_possible_wrap)]
    WeldedMeshQuality {
        triangle_count: face_count as usize,
        boundary_edges: edges.values().filter(|&&c| c == 1).count(),
        non_manifold_edges: edges.values().filter(|&&c| c > 2).count(),
        euler_characteristic: verts.len() as i64 - edges.len() as i64 + face_count,
    }
}

/// Compare compact welded vertex IDs instead of pairs of coordinate triples.
fn compact_welded_mesh_quality(mesh: &TriangleMesh) -> Option<WeldedMeshQuality> {
    // Avoid work proportional to unused source positions on sparse inputs.
    if mesh.positions.len() > mesh.indices.len() || mesh.indices.len() < 300 {
        return None;
    }
    let ids = quantized_vertex_ids(mesh)?;
    let mut referenced = vec![false; ids.distinct];
    // Count incident sides by lower endpoint. Ordinary manifold vertices have
    // few neighbours, so compare only the upper endpoints inside each bucket.
    let mut starts = vec![0_usize; ids.distinct + 1];
    let mut triangle_count = 0;
    for triangle in mesh.indices.chunks_exact(3) {
        let a = *ids.of.get(triangle[0] as usize)?;
        let b = *ids.of.get(triangle[1] as usize)?;
        let c = *ids.of.get(triangle[2] as usize)?;
        if a == b || a == c || b == c {
            continue;
        }
        triangle_count += 1;
        for (from, to) in [(a, b), (b, c), (c, a)] {
            referenced[from as usize] = true;
            starts[from.min(to) as usize + 1] += 1;
        }
    }
    let vertex_count = referenced.into_iter().filter(|used| *used).count();
    // A surface normally has about two triangles per welded vertex. Repeated
    // facets can have arbitrarily more. Hash their distinct edges instead of
    // materializing three endpoints for every duplicate.
    if triangle_count > vertex_count.saturating_mul(16) {
        return None;
    }
    for endpoint in 0..ids.distinct {
        starts[endpoint + 1] += starts[endpoint];
    }
    let mut ends = vec![0_u32; triangle_count * 3];
    let mut next = starts.clone();
    // All complete triples were bounds-checked in the counting pass.
    for triangle in mesh.indices.chunks_exact(3) {
        let a = ids.of[triangle[0] as usize];
        let b = ids.of[triangle[1] as usize];
        let c = ids.of[triangle[2] as usize];
        if a == b || a == c || b == c {
            continue;
        }
        for (from, to) in [(a, b), (b, c), (c, a)] {
            let slot = &mut next[from.min(to) as usize];
            ends[*slot] = from.max(to);
            *slot += 1;
        }
    }
    let mut unique_edges = 0_i64;
    let mut boundary_edges = 0;
    let mut non_manifold_edges = 0;
    for span in starts.windows(2) {
        let bucket = &mut ends[span[0]..span[1]];
        bucket.compact_sort_unstable();
        for run in bucket.chunk_by(|a, b| a == b) {
            unique_edges += 1;
            match run.len() {
                1 => boundary_edges += 1,
                2 => (),
                _ => non_manifold_edges += 1,
            }
        }
    }
    #[allow(clippy::cast_possible_wrap)]
    Some(WeldedMeshQuality {
        triangle_count,
        boundary_edges,
        non_manifold_edges,
        euler_characteristic: vertex_count as i64 - unique_edges + triangle_count as i64,
    })
}

/// Remove duplicate triangles, cancelling opposing pairs and dedup same-winding pairs.
///
/// Workaround for issue #696: when a boolean leaves overlapping coplanar faces
/// in its output (the GFA path can do this without breaking Euler), tessellating
/// each face independently produces multiple triangles on the same 3D positions.
/// Slicers see this as branching (an edge shared by 3+ triangles), then "repair"
/// it by dropping pieces — turning hollow baseplates into solid blocks.
///
/// Triangles are keyed by their **quantized vertex positions** (sorted), not
/// global vertex IDs — boundary-vertex welding only runs on edges that already
/// look like boundaries, so two coplanar interior overlaps can survive with
/// distinct IDs at coincident positions. Pairs with matching winding
/// (sort-permutation parity equal) deduplicate to one triangle; pairs with
/// opposite winding cancel (both removed) — that's the signature of two faces
/// tessellated from opposite sides of the same plane.
/// A two-triangle candidate is retained when strict separation in their common
/// dominant projection proves that the filled facets do not coincide. The grid
/// alone cannot distinguish very thin, disjoint polar facets at fine deflections.
/// `tri_faces` is a parallel tri -> face attribution array (one entry per
/// triangle); entries for removed triangles are filtered alongside so group
/// offsets recomputed from it stay aligned.
///
/// Returns whether any triangle was removed.
#[cfg(test)]
pub(super) fn dedupe_coincident_triangles(
    mesh: &mut TriangleMesh,
    tri_faces: Option<&mut Vec<u32>>,
) -> bool {
    dedupe_coincident_triangles_cached(mesh, tri_faces, None)
}

pub(super) fn dedupe_coincident_triangles_cached(
    mesh: &mut TriangleMesh,
    tri_faces: Option<&mut Vec<u32>>,
    mut reuse: Option<&mut super::reuse::Session>,
) -> bool {
    #[cfg(test)]
    if super::tests::mesh_passes::use_reference_passes() {
        super::tests::mesh_passes::reference::dedupe_coincident_triangles(mesh, tri_faces);
        return true;
    }
    let tri_count = mesh.indices.len() / 3;
    if tri_count < 2 {
        return false;
    }

    // PERF-D07: quantize each vertex once and give every distinct quantized
    // position a compact id, then group triangles by their sorted id
    // triples with a counting sort on the smallest id. This replaces one
    // 72-byte hash key (and one heap list) per triangle. The grouping is the
    // same: two triangles share a key exactly when their quantized corner
    // positions are equal as sets. Sorting ids instead of quantized tuples
    // may relabel which winding class of a group counts as "even", but the
    // removal rule below is symmetric in the two classes, and triangles
    // within a group stay in index order, so the kept set is unchanged.
    let Some(ids) = quantized_vertex_ids(mesh) else {
        return false;
    };

    if reuse
        .as_mut()
        .is_some_and(|session| session.clean(&mesh.indices, &ids.of))
    {
        return false;
    }

    let mut keys: Vec<[u32; 3]> = Vec::with_capacity(tri_count);
    let mut parity: Vec<bool> = Vec::with_capacity(tri_count);
    let mut by_min = vec![0_u32; ids.distinct + 1];
    for tri in mesh.indices.chunks_exact(3) {
        let mut k = [
            ids.of[tri[0] as usize],
            ids.of[tri[1] as usize],
            ids.of[tri[2] as usize],
        ];
        // Sort ascending; track parity of the sort permutation.
        let mut parity_even = true;
        if k[0] > k[1] {
            k.swap(0, 1);
            parity_even = !parity_even;
        }
        if k[1] > k[2] {
            k.swap(1, 2);
            parity_even = !parity_even;
        }
        if k[0] > k[1] {
            k.swap(0, 1);
            parity_even = !parity_even;
        }
        // Degenerate triangles (collapsed to <3 distinct positions) never
        // take part.
        if k[0] == k[1] || k[1] == k[2] {
            k = [u32::MAX; 3];
        } else {
            by_min[k[0] as usize] += 1;
        }
        keys.push(k);
        parity.push(parity_even);
    }

    // Counting sort of the non-degenerate triangles by their smallest id;
    // each bucket keeps triangle index order.
    let mut start = Vec::with_capacity(by_min.len() + 1);
    let mut total = 0_u32;
    start.push(0);
    for count in &by_min {
        total += count;
        start.push(total);
    }
    let mut cursor = start.clone();
    let mut sorted = vec![0_u32; total as usize];
    for (t, k) in keys.iter().enumerate() {
        if k[0] != u32::MAX {
            let slot = &mut cursor[k[0] as usize];
            #[allow(clippy::cast_possible_truncation)]
            {
                sorted[*slot as usize] = t as u32;
            }
            *slot += 1;
        }
    }

    let mut keep = vec![true; tri_count];
    let mut done = vec![false; sorted.len()];
    let mut group: Vec<(usize, bool)> = Vec::new();
    for bucket in start.windows(2) {
        let (lo, hi) = (bucket[0] as usize, bucket[1] as usize);
        if hi - lo < 2 {
            continue;
        }
        for i in lo..hi {
            if done[i] {
                continue;
            }
            let ti = sorted[i] as usize;
            group.clear();
            group.push((ti, parity[ti]));
            for j in i + 1..hi {
                let tj = sorted[j] as usize;
                if !done[j] && keys[tj] == keys[ti] {
                    done[j] = true;
                    group.push((tj, parity[tj]));
                }
            }
            if group.len() == 2
                && (strictly_separated_facets(mesh, group[0].0, group[1].0)
                    || grid_unresolved_facets(mesh, &ids.of, group[0].0, group[1].0))
            {
                continue;
            }
            if group.len() >= 2 {
                resolve_coincident_group(&group, &mut keep);
            }
        }
    }

    if keep.iter().all(|&k| k) {
        if let Some(session) = reuse {
            session.store_clean(&mesh.indices, &ids.of);
        }
        return false;
    }

    let mut new_indices = Vec::with_capacity(mesh.indices.len());
    let mut new_tri_faces = Vec::with_capacity(tri_faces.as_ref().map_or(0, |tf| tf.len()));
    for (t, &k) in keep.iter().enumerate().take(tri_count) {
        if k {
            new_indices.extend_from_slice(&mesh.indices[t * 3..t * 3 + 3]);
            if let Some(&f) = tri_faces.as_ref().and_then(|tf| tf.get(t)) {
                new_tri_faces.push(f);
            }
        }
    }
    if let Some(tf) = tri_faces {
        *tf = new_tri_faces;
    }

    // Compact the position/normal buffers: drop any vertex no longer
    // referenced by a surviving triangle. Downstream consumers that iterate
    // `mesh.positions` directly (e.g. bbox passes, exporters that walk
    // vertices rather than triangle indices) would otherwise see phantom
    // vertices from removed triangles.
    let n_verts = mesh.positions.len();
    let mut remap: Vec<u32> = vec![u32::MAX; n_verts];
    let mut new_positions: Vec<Point3> = Vec::new();
    let mut new_normals: Vec<Vec3> = Vec::new();
    for idx in &mut new_indices {
        let old = *idx as usize;
        if remap[old] == u32::MAX {
            #[allow(clippy::cast_possible_truncation)]
            let new_id = new_positions.len() as u32;
            remap[old] = new_id;
            new_positions.push(mesh.positions[old]);
            if old < mesh.normals.len() {
                new_normals.push(mesh.normals[old]);
            }
        }
        *idx = remap[old];
    }
    mesh.indices = new_indices;
    mesh.positions = new_positions;
    mesh.normals = new_normals;
    true
}

/// Prove noncoincidence only for a resolved two-facet candidate. A separating
/// edge in a common 2D projection separates the filled 3D triangles as well.
/// Requiring their shared dominant axis keeps overlapping projected copies on
/// the established near-coincidence policy. Displacement between supporting
/// planes alone is never a separation proof.
/// Touching, degenerate, non-finite and unresolved pairs keep the old policy.
fn strictly_separated_facets(mesh: &TriangleMesh, first: usize, second: usize) -> bool {
    let vertices =
        |t: usize| [0, 1, 2].map(|corner| mesh.positions[mesh.indices[3 * t + corner] as usize]);
    let a = vertices(first);
    let b = vertices(second);
    if a.iter()
        .chain(&b)
        .any(|p| !p.x().is_finite() || !p.y().is_finite() || !p.z().is_finite())
    {
        return false;
    }
    let dominant_axis = |p: [Point3; 3]| {
        let n = (p[1] - p[0]).cross(p[2] - p[0]);
        let components = [n.x().abs(), n.y().abs(), n.z().abs()];
        if components.iter().any(|v| !v.is_finite()) {
            return None;
        }
        let mut axis = 0;
        for i in 1..3 {
            if components[i] > components[axis] {
                axis = i;
            }
        }
        (components[axis] > 0.0).then_some(axis)
    };
    let Some(axis) = dominant_axis(a) else {
        return false;
    };
    if dominant_axis(b) != Some(axis) {
        return false;
    }
    let project = |p: Point3| match axis {
        0 => Point2::new(p.y(), p.z()),
        1 => Point2::new(p.z(), p.x()),
        _ => Point2::new(p.x(), p.y()),
    };
    let a = a.map(project);
    let b = b.map(project);
    let areas = [a, b].map(|p| filtered_orient2d(p[0], p[1], p[2]));
    if areas
        .iter()
        .any(|area| !area.is_finite() || area.abs() <= 0.0)
    {
        return false;
    }
    let separated = |a: [Point2; 3], b: [Point2; 3], interior: f64| {
        (0..3).any(|i| {
            b.iter().all(|&p| {
                let side = filtered_orient2d(a[i], a[(i + 1) % 3], p);
                side.is_finite()
                    && ((interior > 0.0 && side < 0.0) || (interior < 0.0 && side > 0.0))
            })
        })
    };
    separated(a, b, areas[0]) || separated(b, a, areas[1])
}

/// Whether two facets that share a key are distinct facets the grid cannot
/// resolve rather than copies of one facet.
///
/// The grid is absolute (1 µm), so on a small part two slivers less than a
/// micrometre thick share every cell although each lies clear of the other
/// on its own scale: where two tubes of radius 1e-4 meet at a 170° mitre,
/// one sliver of each wall on either side of a shared chord, and at a 179.5°
/// mitre two walls half a degree apart near the mitre's tip. Cancelling such
/// a pair opened both walls.
///
/// Copies differ by rounding at most, so a pair counts as distinct only when
/// some pair of corners in one cell differs on some axis by more than that
/// axis's rounding floor (`64 ε` times the larger of the two coordinates
/// compared there, so a difference along an axis near zero is not dismissed
/// because another axis is far out), and then only when the facets' planes
/// meet at an angle (sine at least 1e-3, and at least four times the tilt
/// rounding, `8 ε` times the largest coordinate, can give the thinner facet)
/// or their corners lie at least a twentieth of the thinner facet's least
/// altitude apart. A fold
/// is read from the planes, not the corner distance, so a shallow fold of a
/// wide facet is kept as well as a sharp one. Degenerate facets keep the old
/// policy.
fn grid_unresolved_facets(
    mesh: &TriangleMesh,
    cell_of: &[u32],
    first: usize,
    second: usize,
) -> bool {
    let corner = |t: usize, k: usize| mesh.indices[3 * t + k] as usize;
    let points = |t: usize| [0, 1, 2].map(|k| mesh.positions[corner(t, k)]);
    let (a, b) = (points(first), points(second));
    // Rounding of a coordinate is relative to that coordinate, so a corner
    // difference is resolved when one of its components exceeds `64 ε` times
    // the larger of the two coordinates it compares on that axis. A pair
    // with no resolved component differs by rounding alone.
    let floor = |u: f64, v: f64| 64.0 * f64::EPSILON * u.abs().max(v.abs());
    let mut apart = 0.0_f64;
    let mut resolved = false;
    for (i, &p) in a.iter().enumerate() {
        let cell = cell_of[corner(first, i)];
        let Some(j) = (0..3).find(|&j| cell_of[corner(second, j)] == cell) else {
            return false;
        };
        let q = b[j];
        resolved |= (p.x() - q.x()).abs() > floor(p.x(), q.x())
            || (p.y() - q.y()).abs() > floor(p.y(), q.y())
            || (p.z() - q.z()).abs() > floor(p.z(), q.z());
        apart = apart.max((p - q).length());
    }
    if !(resolved && apart.is_finite()) {
        return false;
    }
    // The tilt rounding can give a facet: a few units of the largest
    // coordinate's rounding over the facet's thickness.
    let magnitude = a
        .iter()
        .chain(&b)
        .map(|p| p.x().abs().max(p.y().abs()).max(p.z().abs()))
        .fold(0.0_f64, f64::max);
    let rounding = 8.0 * f64::EPSILON * magnitude;
    // The least altitude: twice the area over the longest side.
    let normal = |p: [Point3; 3]| (p[1] - p[0]).cross(p[2] - p[0]);
    let thickness = |p: [Point3; 3]| {
        let longest = (p[1] - p[0])
            .length()
            .max((p[2] - p[1]).length())
            .max((p[0] - p[2]).length());
        normal(p).length() / longest
    };
    let thinner = thickness(a).min(thickness(b));
    if !thinner.is_finite() || thinner <= 0.0 {
        return false;
    }
    let (na, nb) = (normal(a), normal(b));
    let sine = na.cross(nb).length() / (na.length() * nb.length());
    let folded = sine.is_finite() && sine >= (4.0 * rounding / thinner).max(1e-3);
    folded || apart >= 0.05 * thinner
}

/// Removal rule for one group of position-coincident triangles (in index
/// order, with the parity of their corner sort): opposite windings cancel
/// pairwise (both removed), and of the survivors of each winding only the
/// first is kept. Symmetric in the two winding classes.
fn resolve_coincident_group(tris: &[(usize, bool)], keep: &mut [bool]) {
    let (even, odd): (Vec<_>, Vec<_>) = tris.iter().partition(|&&(_, p)| p);
    let cancel_pairs = even.len().min(odd.len());
    for &(t, _) in even.iter().take(cancel_pairs) {
        keep[t] = false;
    }
    for &(t, _) in odd.iter().take(cancel_pairs) {
        keep[t] = false;
    }
    for &(t, _) in even.iter().skip(cancel_pairs).skip(1) {
        keep[t] = false;
    }
    for &(t, _) in odd.iter().skip(cancel_pairs).skip(1) {
        keep[t] = false;
    }
}

/// Compact ids of the distinct quantized vertex positions (1 µm grid).
struct QuantizedIds {
    /// Id of every vertex's quantized position.
    of: Vec<u32>,
    /// Number of distinct ids.
    distinct: usize,
}

/// Quantize every vertex to the coincident-dedupe grid and number the
/// distinct cells; `None` when the vertex count does not fit the id type.
fn quantized_vertex_ids(mesh: &TriangleMesh) -> Option<QuantizedIds> {
    let s = 1.0 / COINCIDENT_DEDUPE_GRID;
    let mut cells = super::PointMergeMap::with_capacity_and_hasher(
        mesh.positions.len(),
        remus_math::det_hash::DetLookupState,
    );
    let mut of = Vec::with_capacity(mesh.positions.len());
    for p in &mesh.positions {
        #[allow(clippy::cast_possible_truncation)]
        let key = (
            (p.x() * s).round() as i64,
            (p.y() * s).round() as i64,
            (p.z() * s).round() as i64,
        );
        // `u32::MAX` marks a degenerate triangle in the caller.
        let next = u32::try_from(cells.len()).ok().filter(|&n| n != u32::MAX)?;
        of.push(*cells.entry(key).or_insert(next));
    }
    Some(QuantizedIds {
        distinct: cells.len(),
        of,
    })
}

/// Edge polyline data for wireframe visualization.
///
/// Contains flattened position data for all edges in a solid, plus offsets
/// to identify where each edge's polyline starts.
#[derive(Debug, Clone, Default)]
pub struct EdgeLines {
    /// Vertex positions for all edge polylines (concatenated).
    pub positions: Vec<Point3>,
    /// Start index (in vertex count, not float count) of each edge polyline.
    /// The i-th edge's points are `positions[offsets[i]..offsets[i+1]]`
    /// (or `..positions.len()` for the last edge).
    pub offsets: Vec<usize>,
}

/// Check whether two face surfaces represent the same geometric surface.
fn surfaces_equivalent(a: &FaceSurface, b: &FaceSurface) -> bool {
    let tol = remus_math::tolerance::Tolerance::new();
    let lin = tol.linear;
    let ang = tol.angular;

    match (a, b) {
        (FaceSurface::Plane { normal: na, d: da }, FaceSurface::Plane { normal: nb, d: db }) => {
            let dot = na.dot(*nb);
            (dot.abs() - 1.0).abs() < ang && (da - db * dot.signum()).abs() < lin
        }
        (FaceSurface::Cylinder(ca), FaceSurface::Cylinder(cb)) => {
            (ca.radius() - cb.radius()).abs() < lin
                && ca.axis().dot(cb.axis()).abs() > 1.0 - ang
                && {
                    let d = cb.origin() - ca.origin();
                    let cross = d.cross(ca.axis());
                    cross.dot(cross) < lin * lin
                }
        }
        (FaceSurface::Cone(ca), FaceSurface::Cone(cb)) => {
            (ca.half_angle() - cb.half_angle()).abs() < ang
                && ca.axis().dot(cb.axis()).abs() > 1.0 - ang
                && {
                    let d = cb.apex() - ca.apex();
                    d.dot(d) < lin * lin
                }
        }
        (FaceSurface::Sphere(sa), FaceSurface::Sphere(sb)) => {
            (sa.radius() - sb.radius()).abs() < lin && {
                let d = sb.center() - sa.center();
                d.dot(d) < lin * lin
            }
        }
        (FaceSurface::Torus(ta), FaceSurface::Torus(tb)) => {
            (ta.major_radius() - tb.major_radius()).abs() < lin
                && (ta.minor_radius() - tb.minor_radius()).abs() < lin
                && ta.z_axis().dot(tb.z_axis()).abs() > 1.0 - ang
                && {
                    let d = tb.center() - ta.center();
                    d.dot(d) < lin * lin
                }
        }
        (FaceSurface::Nurbs(_), FaceSurface::Nurbs(_)) => false,
        _ => false,
    }
}

/// Sample all edges of a solid into polylines for wireframe rendering.
///
/// Each edge is sampled according to the given `deflection` tolerance.
/// Returns [`EdgeLines`] containing the polyline data for all unique edges.
///
/// # Errors
///
/// Returns an error if topology traversal or edge sampling fails.
pub fn sample_solid_edges(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
) -> Result<EdgeLines, crate::OperationsError> {
    sample_solid_edges_filtered(
        topo,
        solid,
        deflection,
        remus_math::chord::DEFAULT_ANGULAR_TOL,
        true,
    )
}

/// Sample edges of a solid, optionally filtering out smooth (co-surface) edges.
///
/// When `filter_smooth` is `true`, edges shared by two faces on the same
/// underlying geometric surface are omitted. These edges arise from boolean
/// face-splitting and add wireframe clutter without representing visible creases.
///
/// `angular_tol` caps the per-segment turn angle when discretizing curved
/// edges (circles, ellipses, NURBS); a smaller value yields smoother polylines.
/// Pass [`remus_math::chord::DEFAULT_ANGULAR_TOL`] for the historical default.
///
/// # Errors
///
/// Returns an error if topology traversal or edge sampling fails.
pub fn sample_solid_edges_filtered(
    topo: &Topology,
    solid: SolidId,
    deflection: f64,
    angular_tol: f64,
    filter_smooth: bool,
) -> Result<EdgeLines, crate::OperationsError> {
    let edges = remus_topology::explorer::solid_edges(topo, solid)?;

    let edges = if filter_smooth {
        wireframe_edges(topo, solid, edges)?
    } else {
        edges
    };
    let mut result = EdgeLines {
        positions: Vec::new(),
        offsets: Vec::with_capacity(edges.len()),
    };
    for edge_id in edges {
        result.offsets.push(result.positions.len());
        let edge = topo.edge(edge_id)?;
        let points = sample_edge(topo, edge, deflection, angular_tol, false)?;
        result.positions.extend(points);
    }
    Ok(result)
}

/// Omit seams between two faces on the same surface, keeping traversal order.
pub fn wireframe_edges(
    topo: &Topology,
    solid: SolidId,
    edges: Vec<EdgeId>,
) -> Result<Vec<EdgeId>, crate::OperationsError> {
    let edge_face_map = remus_topology::explorer::edge_to_face_map(topo, solid)?;
    let mut filtered = Vec::with_capacity(edges.len());
    for edge_id in edges {
        if let Some(faces) = edge_face_map.get(&edge_id.index())
            && faces.len() == 2
            && surfaces_equivalent(
                topo.face(faces[0])?.surface(),
                topo.face(faces[1])?.surface(),
            )
        {
            continue;
        }
        filtered.push(edge_id);
    }
    Ok(filtered)
}

/// Weld remaining boundary vertices by merging coincident positions.
///
/// Uses union-find over a spatial hash grid to merge boundary vertices that
/// are within `weld_tol` of each other. Rewrites triangle indices and removes
/// degenerate triangles (where merged indices create duplicate vertices).
/// `tri_faces` is the parallel tri -> face attribution array; entries for
/// removed degenerate triangles are filtered alongside.
///
/// Returns `false` only when the mesh had no boundary half-edge (every
/// directed edge has its reverse), in which case it was left untouched.
#[cfg(test)]
pub(super) fn weld_boundary_vertices(
    mesh: &mut TriangleMesh,
    deflection: f64,
    tri_faces: Option<&mut Vec<u32>>,
) -> bool {
    weld_boundary_vertices_cached(mesh, deflection, tri_faces, None)
}

pub(super) fn weld_boundary_vertices_cached(
    mesh: &mut TriangleMesh,
    deflection: f64,
    tri_faces: Option<&mut Vec<u32>>,
    mut reuse: Option<&mut super::reuse::Session>,
) -> bool {
    #[cfg(test)]
    if super::tests::mesh_passes::use_reference_passes() {
        super::tests::mesh_passes::reference::weld_boundary_vertices(mesh, deflection, tri_faces);
        return true;
    }
    let n_verts = mesh.positions.len();
    if n_verts == 0 || mesh.indices.is_empty() {
        return true;
    }

    // A retained CSR table plus bounded edge-count deltas updates only
    // changed triangles. Every current index is compared; a large change or
    // an exhausted cache budget falls back to the complete table build.
    let retained = reuse
        .as_mut()
        .and_then(|session| session.weld(&mesh.indices, n_verts));
    let boundary_verts = if let Some(vertices) = retained {
        vertices
    } else {
        let Some(table) = HalfEdgeTable::new(&mesh.indices, n_verts) else {
            return true;
        };
        let mut is_boundary = vec![false; n_verts];
        let mut missing = Vec::new();
        for (a, b, _) in table.edges() {
            if !table.contains(b, a) {
                is_boundary[a as usize] = true;
                is_boundary[b as usize] = true;
                if reuse.is_some() {
                    missing.push((a, b));
                }
            }
        }
        let vertices: Vec<u32> = (0..n_verts)
            .filter(|&v| is_boundary[v])
            .filter_map(|v| u32::try_from(v).ok())
            .collect();
        if let Some(session) = reuse.as_mut() {
            session.store_weld(&mesh.indices, n_verts, table, &missing);
        }
        vertices
    };
    if boundary_verts.is_empty() {
        return false;
    }

    #[allow(clippy::items_after_statements)]
    fn uf_find(parent: &mut [u32], mut x: u32) -> u32 {
        while parent[x as usize] != x {
            parent[x as usize] = parent[parent[x as usize] as usize];
            x = parent[x as usize];
        }
        x
    }
    // Rooting at the smallest index makes the cluster representative a pure
    // function of the weld partition, independent of union call order.
    #[allow(clippy::items_after_statements)]
    fn uf_union(parent: &mut [u32], a: u32, b: u32) {
        let ra = uf_find(parent, a);
        let rb = uf_find(parent, b);
        if ra != rb {
            let (root, child) = (ra.min(rb), ra.max(rb));
            parent[child as usize] = root;
        }
    }

    let mut parent: Vec<u32> = (0..n_verts as u32).collect();

    let weld_tol = deflection.max(1e-6) * 2.0;
    let inv_cell = 1.0 / weld_tol;

    #[allow(clippy::cast_possible_truncation)]
    let cell_key = |p: Point3| -> (i64, i64, i64) {
        (
            (p.x() * inv_cell).floor() as i64,
            (p.y() * inv_cell).floor() as i64,
            (p.z() * inv_cell).floor() as i64,
        )
    };

    let mut grid: DetHashMap<(i64, i64, i64), Vec<u32>> = DetHashMap::default();
    for &vid in &boundary_verts {
        let p = mesh.positions[vid as usize];
        grid.entry(cell_key(p)).or_default().push(vid);
    }

    for &vid in &boundary_verts {
        let p = mesh.positions[vid as usize];
        let (cx, cy, cz) = cell_key(p);

        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(cell) = grid.get(&(cx + dx, cy + dy, cz + dz)) {
                        for &other in cell {
                            if other <= vid {
                                continue;
                            }
                            let q = mesh.positions[other as usize];
                            if (p - q).length() < weld_tol {
                                uf_union(&mut parent, vid, other);
                            }
                        }
                    }
                }
            }
        }
    }

    let mut changed = false;
    for idx in &mut mesh.indices {
        let root = uf_find(&mut parent, *idx);
        if root != *idx {
            *idx = root;
            changed = true;
        }
    }

    if changed {
        let mut new_indices = Vec::with_capacity(mesh.indices.len());
        let mut new_tri_faces = Vec::with_capacity(tri_faces.as_ref().map_or(0, |tf| tf.len()));
        for (t, tri) in mesh.indices.chunks_exact(3).enumerate() {
            let (i0, i1, i2) = (tri[0], tri[1], tri[2]);
            if i0 != i1 && i1 != i2 && i2 != i0 {
                new_indices.push(i0);
                new_indices.push(i1);
                new_indices.push(i2);
                if let Some(&f) = tri_faces.as_ref().and_then(|tf| tf.get(t)) {
                    new_tri_faces.push(f);
                }
            }
        }
        mesh.indices = new_indices;
        if let Some(tf) = tri_faces {
            *tf = new_tri_faces;
        }
    }
    true
}

/// Close a three-edge tessellation gap that is smaller than the requested
/// display resolution.
///
/// Tangential analytic intersections can leave three independently sampled
/// face triangles around a narrow cusp. When the whole gap is bounded to a
/// few deflection lengths and its shortest altitude is sub-deflection, adding
/// the missing oppositely oriented triangle restores the closed projection
/// without changing the exact B-rep.
pub(super) fn fill_sub_deflection_triangular_gaps(
    mesh: &mut TriangleMesh,
    deflection: f64,
    mut tri_faces: Option<&mut Vec<u32>>,
) {
    #[cfg(test)]
    if super::tests::mesh_passes::use_reference_passes() {
        return super::tests::mesh_passes::reference::fill_sub_deflection_triangular_gaps(
            mesh, deflection, tri_faces,
        );
    }
    if !deflection.is_finite() || deflection <= 0.0 || mesh.indices.len() < 9 {
        return;
    }

    // PERF-D07: boundary half-edges (with the first triangle using each) via
    // a vertex-indexed table instead of a hash map of every half-edge.
    let Some(table) = HalfEdgeTable::new(&mesh.indices, mesh.positions.len()) else {
        return;
    };
    let mut boundary: Vec<(u32, u32, usize)> = Vec::new();
    for (a, b, triangle) in table.edges() {
        if !table.contains(b, a) && table.first_use(a, b) == Some(triangle) {
            boundary.push((a, b, triangle));
        }
    }
    if boundary.is_empty() {
        return;
    }
    boundary.compact_sort_unstable();
    let boundary_map: DetHashMap<(u32, u32), usize> = boundary
        .iter()
        .map(|&(a, b, triangle)| ((a, b), triangle))
        .collect();
    // The candidate scan below visits boundary half-edges in `boundary_map`
    // order; index them by their start vertex once, keeping that order, so
    // each lookup visits only the half-edges leaving `b`.
    let mut leaving: DetHashMap<u32, Vec<(u32, usize)>> = DetHashMap::default();
    for (&(from, to), &triangle) in &boundary_map {
        leaving.entry(from).or_default().push((to, triangle));
    }

    let face_by_triangle = tri_faces.as_deref();
    let mut fillers = Vec::<([u32; 3], u32)>::new();
    let mut seen = DetHashSet::<[u32; 3]>::default();
    for &(a, b, ab_triangle) in &boundary {
        for &(c, bc_triangle) in leaving.get(&b).into_iter().flatten() {
            if c == a {
                continue;
            }
            let Some(&ca_triangle) = boundary_map.get(&(c, a)) else {
                continue;
            };
            let mut key = [a, b, c];
            key.compact_sort_unstable();
            if !seen.insert(key) {
                continue;
            }
            let mut sources = [ab_triangle, bc_triangle, ca_triangle];
            sources.compact_sort_unstable();
            if sources[0] == sources[2] {
                continue;
            }
            let (pa, pb, pc) = (
                mesh.positions[a as usize],
                mesh.positions[b as usize],
                mesh.positions[c as usize],
            );
            let edge_lengths = [(pb - pa).length(), (pc - pb).length(), (pa - pc).length()];
            let longest = edge_lengths.into_iter().fold(0.0_f64, f64::max);
            if longest > 8.0 * deflection || longest <= f64::EPSILON {
                continue;
            }
            let twice_area = (pb - pa).cross(pc - pa).length();
            let shortest_altitude = edge_lengths
                .into_iter()
                .filter(|&length| length > f64::EPSILON)
                .map(|length| twice_area / length)
                .fold(f64::INFINITY, f64::min);
            if shortest_altitude > deflection {
                continue;
            }

            let face = face_by_triangle.map_or(0, |faces| {
                [ab_triangle, bc_triangle, ca_triangle]
                    .into_iter()
                    .filter_map(|triangle| faces.get(triangle).copied())
                    .min()
                    .unwrap_or(0)
            });
            fillers.push(([b, a, c], face));
        }
    }

    for (triangle, face) in fillers {
        mesh.indices.extend_from_slice(&triangle);
        if let Some(faces) = tri_faces.as_deref_mut() {
            faces.push(face);
        }
    }
}

/// Directed half-edges of a triangle list, indexed by start vertex
/// (compressed rows), each with the triangle that uses it. Rows keep
/// triangle order. Replaces hash maps keyed by every half-edge in the
/// whole-mesh passes (PERF-D07).
#[derive(Clone)]
pub(super) struct HalfEdgeTable {
    /// Row start per vertex (`n + 1` entries).
    start: Vec<u32>,
    /// `(end vertex, triangle)` per half-edge, grouped by start vertex.
    entries: Vec<(u32, u32)>,
}

impl HalfEdgeTable {
    /// `None` when an index is out of range or the counts overflow `u32`.
    pub(super) fn new(indices: &[u32], n_verts: usize) -> Option<Self> {
        let tri_count = indices.len() / 3;
        let total = u32::try_from(tri_count.checked_mul(3)?).ok()?;
        let mut start = vec![0_u32; n_verts + 1];
        for &v in &indices[..tri_count * 3] {
            *start.get_mut(v as usize + 1)? += 1;
        }
        for i in 0..n_verts {
            start[i + 1] += start[i];
        }
        debug_assert_eq!(start[n_verts], total);
        let mut cursor = start.clone();
        let mut entries = vec![(0_u32, 0_u32); total as usize];
        for (t, tri) in indices.chunks_exact(3).enumerate() {
            let t = u32::try_from(t).ok()?;
            for (a, b) in [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])] {
                let slot = &mut cursor[a as usize];
                entries[*slot as usize] = (b, t);
                *slot += 1;
            }
        }
        Some(Self { start, entries })
    }

    pub(super) fn row(&self, a: u32) -> &[(u32, u32)] {
        let a = a as usize;
        &self.entries[self.start[a] as usize..self.start[a + 1] as usize]
    }

    /// Whether some triangle uses the half-edge `a -> b`.
    fn contains(&self, a: u32, b: u32) -> bool {
        self.row(a).iter().any(|&(to, _)| to == b)
    }

    /// The first triangle (lowest index) using `a -> b`.
    fn first_use(&self, a: u32, b: u32) -> Option<usize> {
        self.row(a)
            .iter()
            .find(|&&(to, _)| to == b)
            .map(|&(_, t)| t as usize)
    }

    /// Every half-edge as `(start, end, triangle)`, by start vertex.
    fn edges(&self) -> impl Iterator<Item = (u32, u32, usize)> + '_ {
        self.start.windows(2).enumerate().flat_map(move |(a, w)| {
            #[allow(clippy::cast_possible_truncation)]
            let a = a as u32;
            self.entries[w[0] as usize..w[1] as usize]
                .iter()
                .map(move |&(b, t)| (a, b, t as usize))
        })
    }
}
