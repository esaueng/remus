// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Flat-array AABB tree for broad-phase spatial queries.
//!
//! Uses SAH (Surface Area Heuristic) for tree construction, consistent
//! with the arena-based patterns used in the topology crate.

use crate::aabb::Aabb3;
use crate::vec::Point3;

/// A node in the flat-array BVH.
#[derive(Debug, Clone, Copy)]
struct BvhNode {
    /// Bounding box of this node.
    aabb: Aabb3,
    /// Caller-supplied primitive ID for leaves. Ignored for internal nodes.
    primitive: usize,
    /// Index of the left child. `usize::MAX` for leaf nodes.
    left: usize,
    /// First index past this subtree. Internal nodes are immediately
    /// followed by their right child, then the left subtree. This keeps
    /// right-first traversal in array order without a per-query stack.
    end: usize,
}

impl BvhNode {
    const fn is_leaf(&self) -> bool {
        self.left == usize::MAX
    }
}

/// A flat-array AABB tree for spatial queries.
#[derive(Debug, Clone)]
pub struct Bvh {
    nodes: Vec<BvhNode>,
}

impl Bvh {
    /// Build a BVH from a set of `(primitive_id, aabb)` pairs.
    ///
    /// Uses SAH-based construction for good query performance. If `aabbs`
    /// is empty, returns an empty BVH.
    #[must_use]
    pub fn build(aabbs: &[(usize, Aabb3)]) -> Self {
        if aabbs.is_empty() {
            return Self { nodes: Vec::new() };
        }

        let mut indices: Vec<usize> = (0..aabbs.len()).collect();
        let mut nodes = Vec::with_capacity(2 * aabbs.len());
        build_recursive(aabbs, &mut indices, 0, &mut nodes);
        Self { nodes }
    }

    /// Query all primitives whose AABB overlaps `test`.
    #[must_use]
    pub fn query_overlap(&self, test: &Aabb3) -> Vec<usize> {
        let mut results = Vec::new();
        self.query_overlap_into(test, &mut results);
        results
    }

    /// Query primitives overlapping `test`, reusing caller-provided buffers.
    ///
    /// `results` is cleared before use. This avoids per-call allocation when
    /// called in a tight loop (e.g. compound boolean inner loops).
    pub fn query_overlap_into(&self, test: &Aabb3, results: &mut Vec<usize>) {
        results.clear();
        self.collect_into(results, |aabb| aabb.intersects(*test));
    }

    /// Walk the same right-first order as pushing left then right on a stack.
    fn collect_into(&self, results: &mut Vec<usize>, intersects: impl Fn(Aabb3) -> bool) {
        let mut idx = 0;
        while let Some(node) = self.nodes.get(idx) {
            if !intersects(node.aabb) {
                idx = node.end;
                continue;
            }
            if node.is_leaf() {
                results.push(node.primitive);
            }
            idx += 1;
        }
    }

    /// Query all primitives whose AABB is intersected by a ray.
    ///
    /// `origin` is the ray start, `dir` is the ray direction (need not be
    /// normalised). Only positive-`t` hits are returned.
    #[must_use]
    pub fn query_ray(&self, origin: Point3, dir: crate::vec::Vec3) -> Vec<usize> {
        let mut results = Vec::new();
        self.query_ray_into(origin, dir, &mut results);
        results
    }

    /// Query ray-intersecting primitives, reusing caller-provided buffers.
    ///
    /// `results` is cleared before use. This avoids per-call allocation when
    /// called in a tight loop.
    pub fn query_ray_into(&self, origin: Point3, dir: crate::vec::Vec3, results: &mut Vec<usize>) {
        results.clear();
        if self.nodes.is_empty() {
            return;
        }
        // Pre-compute inverse direction for slab tests.
        let inv_dir = crate::vec::Vec3::new(1.0 / dir.x(), 1.0 / dir.y(), 1.0 / dir.z());
        // An infinite reciprocal can also come from a nonzero subnormal.
        // Keep the cached-inverse path for ordinary rays, but retain the
        // original components when zero and reciprocal overflow differ.
        let reciprocal_overflow =
            (0..3).any(|axis| dir.0[axis].abs() > 0.0 && inv_dir.0[axis].is_infinite());
        if reciprocal_overflow {
            self.collect_into(results, |aabb| aabb.ray_intersects_direction(origin, dir));
        } else {
            self.collect_into(results, |aabb| aabb.ray_intersects(origin, inv_dir));
        }
    }

    /// Find the primitive whose AABB is closest to `point`.
    ///
    /// **Note**: This returns the primitive with the closest *AABB*, which is
    /// a lower bound on the actual distance. For exact closest-primitive
    /// queries, use [`Bvh::query_closest_with_distance`] with a callback that
    /// computes the true distance to each primitive.
    ///
    /// Returns `None` if the BVH is empty.
    #[must_use]
    pub fn query_closest(&self, point: Point3) -> Option<usize> {
        if self.nodes.is_empty() {
            return None;
        }

        let mut best_id = None;
        let mut best_dist = f64::INFINITY;
        let mut stack = vec![0usize];

        while let Some(idx) = stack.pop() {
            let node = &self.nodes[idx];
            let node_dist = node.aabb.distance_squared_to_point(point);
            if node_dist >= best_dist {
                continue;
            }
            if node.is_leaf() {
                best_id = Some(node.primitive);
                best_dist = node_dist;
            } else {
                // Visit closer child first for better pruning.
                let dl = self.nodes[node.left].aabb.distance_squared_to_point(point);
                let dr = self.nodes[idx + 1].aabb.distance_squared_to_point(point);
                if dl < dr {
                    stack.push(idx + 1);
                    stack.push(node.left);
                } else {
                    stack.push(node.left);
                    stack.push(idx + 1);
                }
            }
        }

        best_id
    }

    /// Find the closest primitive to `point` using an exact distance callback.
    ///
    /// Unlike [`Bvh::query_closest`], this uses the provided `distance_sq` callback
    /// to compute the actual squared distance from `point` to each candidate
    /// primitive, ensuring the true closest primitive is returned. The BVH
    /// AABB distances are used only for pruning, so distant subtrees are
    /// skipped efficiently.
    ///
    /// Returns `None` if the BVH is empty.
    #[must_use]
    pub fn query_closest_with_distance(
        &self,
        point: Point3,
        distance_sq: &dyn Fn(usize) -> f64,
    ) -> Option<usize> {
        if self.nodes.is_empty() {
            return None;
        }

        let mut best_id = None;
        let mut best_dist = f64::INFINITY;
        let mut stack = vec![0usize];

        while let Some(idx) = stack.pop() {
            let node = &self.nodes[idx];
            let node_dist = node.aabb.distance_squared_to_point(point);
            if node_dist >= best_dist {
                continue;
            }
            if node.is_leaf() {
                let actual_dist = distance_sq(node.primitive);
                if actual_dist < best_dist {
                    best_dist = actual_dist;
                    best_id = Some(node.primitive);
                }
            } else {
                let dl = self.nodes[node.left].aabb.distance_squared_to_point(point);
                let dr = self.nodes[idx + 1].aabb.distance_squared_to_point(point);
                if dl < dr {
                    stack.push(idx + 1);
                    stack.push(node.left);
                } else {
                    stack.push(node.left);
                    stack.push(idx + 1);
                }
            }
        }

        best_id
    }
}

/// Levels below which a node is split into halves, whatever that costs its
/// queries. Boxes that all lie on each other have no better split than one
/// box against the rest, and the tree would be as deep as they are many.
/// No tree over boxes that lie apart comes near it.
const DEEP: usize = 64;

/// Recursively build the BVH, appending nodes to `nodes`.
#[allow(clippy::expect_used, clippy::cast_precision_loss)]
fn build_recursive(
    aabbs: &[(usize, Aabb3)],
    indices: &mut [usize],
    depth: usize,
    nodes: &mut Vec<BvhNode>,
) -> usize {
    let node_idx = nodes.len();

    if indices.len() == 1 {
        let i = indices[0];
        nodes.push(BvhNode {
            aabb: aabbs[i].1,
            primitive: aabbs[i].0,
            left: usize::MAX,
            end: node_idx + 1,
        });
        return node_idx;
    }

    // Compute bounding box of all primitives in this subset.
    let combined = indices
        .iter()
        .map(|&i| aabbs[i].1)
        .reduce(super::aabb::Aabb3::union)
        .expect("non-empty");

    if indices.len() == 2 {
        // Direct leaf pair.
        nodes.push(BvhNode {
            aabb: combined,
            primitive: usize::MAX,
            left: 0,
            end: 0,
        });
        build_recursive(aabbs, &mut indices[1..], depth + 1, nodes);
        nodes[node_idx].left = build_recursive(aabbs, &mut indices[..1], depth + 1, nodes);
        nodes[node_idx].end = nodes.len();
        return node_idx;
    }

    // SAH split: try each axis and find the best split.
    let parent_area = combined.surface_area();
    let mut best_cost = f64::INFINITY;
    let mut best_axis = 0;
    let mut best_split = indices.len() / 2;

    for axis in 0..3 {
        sort_by_centroid(aabbs, indices, axis);

        let n = indices.len();

        // Precompute suffix unions so each split candidate is O(1).
        let mut suffix = vec![aabbs[indices[n - 1]].1; n];
        for k in (0..n - 1).rev() {
            suffix[k] = suffix[k + 1].union(aabbs[indices[k]].1);
        }

        let mut left_aabb = aabbs[indices[0]].1;
        for split in 1..n {
            left_aabb = left_aabb.union(aabbs[indices[split - 1]].1);
            let right_aabb = suffix[split];

            let cost = (split as f64).mul_add(
                left_aabb.surface_area(),
                (n - split) as f64 * right_aabb.surface_area(),
            ) / parent_area;

            if cost < best_cost {
                best_cost = cost;
                best_axis = axis;
                best_split = split;
            }
        }
    }

    if depth >= DEEP {
        best_split = indices.len() / 2;
    }

    // Re-sort by the best axis.
    sort_by_centroid(aabbs, indices, best_axis);

    // Allocate internal node.
    nodes.push(BvhNode {
        aabb: combined,
        primitive: usize::MAX,
        left: 0,
        end: 0,
    });

    let (left_indices, right_indices) = indices.split_at_mut(best_split);
    build_recursive(aabbs, right_indices, depth + 1, nodes);
    nodes[node_idx].left = build_recursive(aabbs, left_indices, depth + 1, nodes);
    nodes[node_idx].end = nodes.len();

    node_idx
}

/// Sorts `indices` by their boxes' centroid coordinate along `axis` (the
/// standard stable sort). The per-axis sorts and the re-sort by the best axis
/// share this one instance of the sort.
fn sort_by_centroid(aabbs: &[(usize, Aabb3)], indices: &mut [usize], axis: usize) {
    // hot: BVH build sorts every primitive per axis per node, and re-sorts by
    // the best axis; 1,024+ and 321+ calls in one criterion --test + native
    // perf pass.
    #[allow(clippy::disallowed_methods)]
    indices.sort_by(|&a, &b| {
        let ca = centroid_axis(aabbs[a].1, axis);
        let cb = centroid_axis(aabbs[b].1, axis);
        ca.partial_cmp(&cb).unwrap_or(std::cmp::Ordering::Equal)
    });
}

/// Get the centroid coordinate along a specific axis.
fn centroid_axis(aabb: Aabb3, axis: usize) -> f64 {
    match axis {
        0 => aabb.center().x(),
        1 => aabb.center().y(),
        _ => aabb.center().z(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_box(id: usize, x: f64, y: f64, z: f64, size: f64) -> (usize, Aabb3) {
        (
            id,
            Aabb3::from_points([
                Point3::new(x, y, z),
                Point3::new(x + size, y + size, z + size),
            ]),
        )
    }

    #[test]
    fn stackless_queries_preserve_order_and_skip_whole_subtrees() {
        use crate::vec::Vec3;

        let boxes: Vec<_> = (0..33_u32)
            .map(|i| make_box(i as usize, 2.0 * f64::from(i), 0.0, 0.0, 1.0))
            .collect();
        let bvh = Bvh::build(&boxes);
        let mut hits = vec![99];
        for i in 0..=33_u32 {
            let start = Point3::new(2.0 * f64::from(i), 0.0, 1.0);
            // The old LIFO walk visits the rightmost leaf first, including
            // a ray exactly on the slab and an overflowing reciprocal.
            let expected: Vec<_> = (i as usize..33).rev().collect();
            for y in [0.0, -0.0, f64::from_bits(1)] {
                bvh.query_ray_into(start, Vec3::new(1.0, y, 0.0), &mut hits);
                assert_eq!(hits, expected);
            }
            let window = Aabb3::from_points([start, Point3::new(70.0, 1.0, 2.0)]);
            bvh.query_overlap_into(&window, &mut hits);
            assert_eq!(hits, expected);
        }
        let tie = Point3::new(1.5, 0.0, 0.0);
        assert_eq!(bvh.query_closest(tie), Some(1));
        assert_eq!(
            bvh.query_closest_with_distance(tie, &|i| boxes[i].1.distance_squared_to_point(tie)),
            Some(1)
        );
    }

    #[test]
    fn primitive_ids_use_the_full_usize_range() {
        let entry = make_box(usize::MAX, 0.0, 0.0, 0.0, 1.0);
        let bvh = Bvh::build(&[entry, make_box(0, 3.0, 3.0, 3.0, 1.0)]);
        let origin = entry.1.center();
        assert_eq!(bvh.query_overlap(&entry.1), [usize::MAX]);
        assert_eq!(
            bvh.query_ray(origin, crate::vec::Vec3::new(1.0, 0.0, 0.0)),
            [usize::MAX]
        );
        assert_eq!(bvh.query_closest(origin), Some(usize::MAX));
        assert_eq!(
            bvh.query_closest_with_distance(origin, &|_| 0.0),
            Some(usize::MAX)
        );
    }

    #[test]
    fn bvh_empty() {
        let bvh = Bvh::build(&[]);
        assert!(
            bvh.query_overlap(&Aabb3::from_points([Point3::new(0.0, 0.0, 0.0)]))
                .is_empty()
        );
        assert!(bvh.query_closest(Point3::new(0.0, 0.0, 0.0)).is_none());
    }

    #[test]
    fn bvh_single() {
        let aabbs = vec![make_box(42, 0.0, 0.0, 0.0, 1.0)];
        let bvh = Bvh::build(&aabbs);

        let hits = bvh.query_overlap(&Aabb3::from_points([
            Point3::new(0.5, 0.5, 0.5),
            Point3::new(0.6, 0.6, 0.6),
        ]));
        assert_eq!(hits, vec![42]);

        let miss = bvh.query_overlap(&Aabb3::from_points([
            Point3::new(5.0, 5.0, 5.0),
            Point3::new(6.0, 6.0, 6.0),
        ]));
        assert!(miss.is_empty());
    }

    #[test]
    fn bvh_multiple_overlap() {
        let aabbs = vec![
            make_box(0, 0.0, 0.0, 0.0, 1.0),
            make_box(1, 2.0, 0.0, 0.0, 1.0),
            make_box(2, 4.0, 0.0, 0.0, 1.0),
            make_box(3, 0.0, 2.0, 0.0, 1.0),
        ];
        let bvh = Bvh::build(&aabbs);

        // Query that overlaps box 0 and 1
        let test = Aabb3::from_points([Point3::new(0.5, 0.5, 0.5), Point3::new(2.5, 0.5, 0.5)]);
        let mut hits = bvh.query_overlap(&test);
        hits.sort_unstable();
        assert_eq!(hits, vec![0, 1]);
    }

    #[test]
    fn bvh_closest() {
        let aabbs = vec![
            make_box(0, 0.0, 0.0, 0.0, 1.0),
            make_box(1, 10.0, 10.0, 10.0, 1.0),
            make_box(2, 5.0, 5.0, 5.0, 1.0),
        ];
        let bvh = Bvh::build(&aabbs);

        assert_eq!(bvh.query_closest(Point3::new(0.5, 0.5, 0.5)), Some(0));
        assert_eq!(bvh.query_closest(Point3::new(10.5, 10.5, 10.5)), Some(1));
    }

    #[test]
    #[allow(clippy::cast_precision_loss)]
    fn bvh_many_primitives() {
        let aabbs: Vec<(usize, Aabb3)> = (0..100)
            .map(|i| make_box(i, i as f64 * 2.0, 0.0, 0.0, 1.0))
            .collect();
        let bvh = Bvh::build(&aabbs);

        // Query around primitive 50
        let test = Aabb3::from_points([Point3::new(99.5, 0.0, 0.0), Point3::new(100.5, 1.0, 1.0)]);
        let hits = bvh.query_overlap(&test);
        assert!(
            hits.contains(&50),
            "expected primitive 50 in hits: {hits:?}"
        );
    }

    /// Levels of the subtree at `node`.
    fn depth(bvh: &Bvh, node: usize) -> usize {
        let BvhNode { left, .. } = bvh.nodes[node];
        if bvh.nodes[node].is_leaf() {
            return 1;
        }
        1 + depth(bvh, left).max(depth(bvh, node + 1))
    }

    /// No split of boxes that lie on each other is better than any other.
    #[test]
    fn boxes_on_each_other_make_no_deep_tree() {
        for step in [0.0, 1e-9, 1e-3] {
            let boxes: Vec<_> = (0..20_000_u32)
                .map(|i| make_box(i as usize, 0.0, 0.0, f64::from(i) * step, 100.0))
                .collect();
            let bvh = Bvh::build(&boxes);
            assert!(depth(&bvh, 0) <= DEEP + 16, "{step}");
            let mut hits = bvh.query_overlap(&boxes[0].1);
            hits.sort_unstable();
            assert!(hits.iter().copied().eq(0..20_000), "{step}");
        }
    }
}
