//! Exact tests for triangles that cross or overlap.
//!
//! Every decision is the sign of an exact orientation determinant
//! (Shewchuk, "Adaptive precision floating-point arithmetic and fast robust
//! geometric predicates", 1997), so the answer is right for the coordinates
//! as stored. Touching counts as crossing, except at shared nodes and edges.

use remus_math::compact_sort::CompactSort;
use remus_math::filtered::{filtered_orient2d, filtered_orient3d};
use remus_math::vec::{Point2, Point3};

use crate::tree::{BoxTree, triangle_box};

fn sign(x: f64) -> i32 {
    i32::from(x > 0.0) - i32::from(x < 0.0)
}

/// All pairs of triangles that cross, in index order, at most `limit`.
#[must_use]
pub fn crossing_pairs(positions: &[Point3], triangles: &[[u32; 3]], limit: usize) -> Vec<[u32; 2]> {
    let boxes: Vec<_> = triangles
        .iter()
        .map(|t| triangle_box(t.map(|v| positions[v as usize])))
        .collect();
    let tree = BoxTree::new(boxes.clone());
    let mut out = Vec::new();
    let mut hits: Vec<u32> = Vec::new();
    for (i, bounds) in boxes.into_iter().enumerate() {
        hits.clear();
        tree.visit(bounds, |j| {
            if j as usize > i && cross(positions, triangles[i], triangles[j as usize]) {
                hits.push(j);
            }
        });
        // Unique keys, so the order is fully determined.
        hits.compact_sort_unstable();
        for &j in &hits {
            out.push([i as u32, j]);
            if out.len() >= limit {
                return out;
            }
        }
    }
    out
}

/// Whether two triangles of one mesh share more than their common nodes.
#[must_use]
pub fn cross(positions: &[Point3], s: [u32; 3], t: [u32; 3]) -> bool {
    let shared = s.iter().filter(|v| t.contains(v)).count();
    let at = |v: u32| positions[v as usize];
    match shared {
        0 => {
            let (p, q) = (s.map(at), t.map(at));
            if separated(p, q) || separated(q, p) {
                return false;
            }
            (0..3).any(|k| segment_meets(p[k], p[(k + 1) % 3], q))
                || (0..3).any(|k| segment_meets(q[k], q[(k + 1) % 3], p))
        }
        1 => {
            let (p, q) = (s.map(at), t.map(at));
            let opposite = |own: [u32; 3], other: [u32; 3]| {
                let k = (0..3).find(|&k| other.contains(&own[k])).unwrap_or(0);
                (at(own[(k + 1) % 3]), at(own[(k + 2) % 3]))
            };
            let (a, b) = opposite(s, t);
            let (c, d) = opposite(t, s);
            segment_meets(a, b, q) || segment_meets(c, d, p)
        }
        2 => {
            // Two triangles on one edge only overlap when folded flat onto
            // each other.
            let own = |t: [u32; 3], o: [u32; 3]| t.into_iter().find(|v| !o.contains(v));
            let (Some(x), Some(y)) = (own(s, t), own(t, s)) else {
                return true;
            };
            let edge: Vec<u32> = s.into_iter().filter(|v| t.contains(v)).collect();
            let (a, b, x, y) = (at(edge[0]), at(edge[1]), at(x), at(y));
            if filtered_orient3d(a, b, x, y) != 0.0 {
                return false;
            }
            let flat = flatten([a, b, x]);
            sign(filtered_orient2d(flat(a), flat(b), flat(x)))
                == sign(filtered_orient2d(flat(a), flat(b), flat(y)))
        }
        _ => true,
    }
}

/// Whether all corners of `p` lie strictly on one side of the plane of `q`.
fn separated(p: [Point3; 3], q: [Point3; 3]) -> bool {
    let side = p.map(|x| sign(filtered_orient3d(q[0], q[1], q[2], x)));
    side[0] != 0 && side[0] == side[1] && side[1] == side[2]
}

/// Whether the closed segment `ab` meets the closed triangle `t`.
fn segment_meets(a: Point3, b: Point3, t: [Point3; 3]) -> bool {
    let sa = sign(filtered_orient3d(t[0], t[1], t[2], a));
    let sb = sign(filtered_orient3d(t[0], t[1], t[2], b));
    if sa == 0 && sb == 0 {
        return flat_segment_meets(a, b, t);
    }
    if sa == sb {
        return false;
    }
    let turn = [0, 1, 2].map(|k| sign(filtered_orient3d(a, b, t[k], t[(k + 1) % 3])));
    turn.iter().all(|&s| s >= 0) || turn.iter().all(|&s| s <= 0)
}

/// The same for a segment in the plane of the triangle.
fn flat_segment_meets(a: Point3, b: Point3, t: [Point3; 3]) -> bool {
    let flat = flatten(t);
    let (a, b) = (flat(a), flat(b));
    let t = t.map(flat);
    let inside = |p: Point2| {
        let s = [0, 1, 2].map(|k| sign(filtered_orient2d(t[k], t[(k + 1) % 3], p)));
        s.iter().all(|&s| s >= 0) || s.iter().all(|&s| s <= 0)
    };
    if inside(a) || inside(b) {
        return true;
    }
    (0..3).any(|k| {
        let (c, d) = (t[k], t[(k + 1) % 3]);
        let s1 = sign(filtered_orient2d(a, b, c));
        let s2 = sign(filtered_orient2d(a, b, d));
        let s3 = sign(filtered_orient2d(c, d, a));
        let s4 = sign(filtered_orient2d(c, d, b));
        s1 * s2 <= 0 && s3 * s4 <= 0 && (s1, s2, s3, s4) != (0, 0, 0, 0)
    })
}

/// Drop the axis the triangle faces most, which keeps it from collapsing.
fn flatten(t: [Point3; 3]) -> impl Fn(Point3) -> Point2 {
    let n = (t[1] - t[0]).cross(t[2] - t[0]);
    let axis = (0..3)
        .max_by(|&a, &b| n.0[a].abs().total_cmp(&n.0[b].abs()))
        .unwrap_or(2);
    move |p| Point2::new(p.0[(axis + 1) % 3], p.0[(axis + 2) % 3])
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pair(points: &[[f64; 3]], s: [u32; 3], t: [u32; 3]) -> bool {
        let p: Vec<Point3> = points
            .iter()
            .map(|c| Point3::new(c[0], c[1], c[2]))
            .collect();
        let forward = cross(&p, s, t);
        assert_eq!(forward, cross(&p, t, s), "the test must be symmetric");
        forward
    }

    const BASE: [[f64; 3]; 3] = [[0.0, 0.0, 0.0], [4.0, 0.0, 0.0], [0.0, 4.0, 0.0]];

    fn with(rest: &[[f64; 3]]) -> Vec<[f64; 3]> {
        BASE.iter().chain(rest).copied().collect()
    }

    #[test]
    fn disjoint_nodes() {
        let t = [3, 4, 5];
        let pierce = with(&[[1.0, 1.0, -1.0], [1.0, 1.0, 1.0], [2.0, 9.0, 1.0]]);
        assert!(pair(&pierce, [0, 1, 2], t));
        let above = with(&[[1.0, 1.0, 0.1], [1.0, 1.0, 1.0], [2.0, 9.0, 1.0]]);
        assert!(!pair(&above, [0, 1, 2], t));
        // Straddles the plane but passes beside the triangle.
        let beside = with(&[[3.0, 3.0, -1.0], [3.0, 3.0, 1.0], [9.0, 9.0, 1.0]]);
        assert!(!pair(&beside, [0, 1, 2], t));
        // Touches from above at one point.
        let touch = with(&[[1.0, 1.0, 0.0], [1.0, 1.0, 1.0], [2.0, 9.0, 1.0]]);
        assert!(pair(&touch, [0, 1, 2], t));
        // In the same plane: inside, and next to it.
        let inside = with(&[[0.5, 0.5, 0.0], [1.0, 0.5, 0.0], [0.5, 1.0, 0.0]]);
        assert!(pair(&inside, [0, 1, 2], t));
        let next = with(&[[5.0, 0.5, 0.0], [6.0, 0.5, 0.0], [5.0, 1.0, 0.0]]);
        assert!(!pair(&next, [0, 1, 2], t));
    }

    #[test]
    fn shared_nodes() {
        // One shared node, other triangle folded through this one.
        let through = with(&[[2.0, 1.0, 1.0], [2.0, 1.0, -1.0]]);
        assert!(pair(&through, [0, 1, 2], [0, 3, 4]));
        let away = with(&[[-2.0, 1.0, 1.0], [-2.0, 1.0, -1.0]]);
        assert!(!pair(&away, [0, 1, 2], [0, 3, 4]));
        // One shared node, same plane, overlapping and not.
        let over = with(&[[1.0, 0.5, 0.0], [0.5, 1.0, 0.0]]);
        assert!(pair(&over, [0, 1, 2], [0, 3, 4]));
        let fan = with(&[[-1.0, 0.5, 0.0], [-0.5, -1.0, 0.0]]);
        assert!(!pair(&fan, [0, 1, 2], [0, 3, 4]));
        // One shared edge: folded flat, opened flat, and bent.
        assert!(pair(&with(&[[1.0, 1.0, 0.0]]), [0, 1, 2], [1, 0, 3]));
        assert!(!pair(&with(&[[1.0, -1.0, 0.0]]), [0, 1, 2], [1, 0, 3]));
        assert!(!pair(&with(&[[1.0, 1.0, 0.1]]), [0, 1, 2], [1, 0, 3]));
    }

    #[test]
    fn finds_the_pair_in_a_mesh() {
        let p: Vec<Point3> = with(&[
            [1.0, 1.0, -1.0],
            [1.0, 1.0, 1.0],
            [2.0, 9.0, 1.0],
            [50.0, 0.0, 0.0],
            [51.0, 0.0, 0.0],
            [50.0, 1.0, 0.0],
        ])
        .iter()
        .map(|c| Point3::new(c[0], c[1], c[2]))
        .collect();
        let t = [[6, 7, 8], [0, 1, 2], [3, 4, 5]];
        assert_eq!(crossing_pairs(&p, &t, 10), vec![[1, 2]]);
        let more = [t[0], t[1], t[2], t[2], t[2]];
        let found = crossing_pairs(&p, &more, 10);
        assert_eq!(found.len(), 6);
        assert_eq!(crossing_pairs(&p, &more, 4), found[..4]);
    }
}
