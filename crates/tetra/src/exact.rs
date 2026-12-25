//! Exact tests of how segments and triangles meet.

use remus_math::predicates::orient2d;
use remus_math::vec::{Point2, Point3};

use crate::geom::{V3, cross, orient, sub, xyz};

/// How an open segment meets a triangle that has neither end as a corner.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Hit {
    None,
    Inside,
    /// Through the edge from corner `k` to corner `k + 1`.
    Edge(usize),
    /// Through corner `k`.
    Corner(usize),
}

/// Exact test of the open segment `(a, b)` against triangle `t`. Coplanar
/// pairs report [`Hit::None`]; their crossings show up on the edges of other
/// triangles.
pub fn segment_triangle(a: Point3, b: Point3, t: [Point3; 3]) -> Hit {
    let (oa, ob) = (orient(t[0], t[1], t[2], a), orient(t[0], t[1], t[2], b));
    if !((oa > 0.0 && ob < 0.0) || (oa < 0.0 && ob > 0.0)) {
        return Hit::None;
    }
    let s = [
        orient(a, b, t[0], t[1]),
        orient(a, b, t[1], t[2]),
        orient(a, b, t[2], t[0]),
    ];
    if s.iter().any(|&x| x > 0.0) && s.iter().any(|&x| x < 0.0) {
        return Hit::None;
    }
    let zero = |k: usize| s[k] == 0.0;
    match (zero(0), zero(1), zero(2)) {
        (false, false, false) => Hit::Inside,
        (true, false, false) => Hit::Edge(0),
        (false, true, false) => Hit::Edge(1),
        (false, false, true) => Hit::Edge(2),
        (true, true, _) => Hit::Corner(1),
        (_, true, true) => Hit::Corner(2),
        (true, _, true) => Hit::Corner(0),
    }
}

/// Axis of the largest component.
pub fn largest(n: V3) -> usize {
    let n = n.map(f64::abs);
    if n[0] >= n[1] && n[0] >= n[2] {
        0
    } else if n[1] >= n[2] {
        1
    } else {
        2
    }
}

/// Projection along axis `k`, which leaves coordinates as they are.
pub fn flat(p: Point3, k: usize) -> Point2 {
    let p = xyz(p);
    Point2::new(p[(k + 1) % 3], p[(k + 2) % 3])
}

/// Exact test of open segments `(a, b)` and `(p, q)` for a proper crossing.
pub fn segments_cross(a: Point3, b: Point3, p: Point3, q: Point3) -> bool {
    if orient(a, b, p, q) != 0.0 {
        return false;
    }
    // Coplanar: decide in the projection along the largest normal component,
    // which keeps coordinates exact.
    let k = largest(cross(sub(xyz(b), xyz(a)), sub(xyz(q), xyz(p))));
    let [a, b, p, q] = [a, b, p, q].map(|x| flat(x, k));
    let differ = |x: f64, y: f64| (x > 0.0 && y < 0.0) || (x < 0.0 && y > 0.0);
    differ(orient2d(a, b, p), orient2d(a, b, q)) && differ(orient2d(p, q, a), orient2d(p, q, b))
}

/// Exact test of whether two triangles have more in common than shared
/// corners and edges, which compare equal.
pub fn triangles_meet(s: [Point3; 3], t: [Point3; 3]) -> bool {
    let edges = |t: [Point3; 3]| [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])];
    let pierced = |s, t| {
        edges(s)
            .iter()
            .any(|&(a, b)| segment_triangle(a, b, t) != Hit::None)
    };
    let holds = |s: [Point3; 3], t| s.iter().any(|&p| point_on_triangle(p, t));
    pierced(s, t)
        || pierced(t, s)
        || holds(s, t)
        || holds(t, s)
        || edges(s)
            .iter()
            .any(|&(a, b)| edges(t).iter().any(|&(p, q)| segments_cross(a, b, p, q)))
}

/// Exact test of whether `p` lies on `t` without being a corner of it.
pub fn point_on_triangle(p: Point3, t: [Point3; 3]) -> bool {
    if t.contains(&p) || orient(t[0], t[1], t[2], p) != 0.0 {
        return false;
    }
    let k = largest(cross(sub(xyz(t[1]), xyz(t[0])), sub(xyz(t[2]), xyz(t[0]))));
    let o = [0, 1, 2].map(|i| orient2d(flat(t[i], k), flat(t[(i + 1) % 3], k), flat(p, k)));
    o.iter().all(|&x| x >= 0.0) || o.iter().all(|&x| x <= 0.0)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp)]
    use super::*;

    #[test]
    fn segment_and_triangle_cases() {
        let t = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(4.0, 0.0, 0.0),
            Point3::new(0.0, 4.0, 0.0),
        ];
        let through =
            |x: f64, y: f64| segment_triangle(Point3::new(x, y, -1.0), Point3::new(x, y, 1.0), t);
        assert_eq!(through(1.0, 1.0), Hit::Inside);
        assert_eq!(through(5.0, 1.0), Hit::None);
        assert_eq!(through(1.0, 0.0), Hit::Edge(0));
        assert_eq!(through(2.0, 2.0), Hit::Edge(1));
        assert_eq!(through(0.0, 1.0), Hit::Edge(2));
        assert_eq!(through(0.0, 0.0), Hit::Corner(0));
        assert_eq!(through(4.0, 0.0), Hit::Corner(1));
        assert_eq!(through(0.0, 4.0), Hit::Corner(2));
        let above = segment_triangle(Point3::new(1.0, 1.0, 1.0), Point3::new(1.0, 1.0, 2.0), t);
        assert_eq!(above, Hit::None);
    }

    #[test]
    fn coplanar_segments_cross_only_properly() {
        let p = |x: f64, y: f64| Point3::new(x, y, 3.0 * x - y);
        assert!(segments_cross(
            p(0.0, 0.0),
            p(2.0, 2.0),
            p(0.0, 2.0),
            p(2.0, 0.0)
        ));
        assert!(!segments_cross(
            p(0.0, 0.0),
            p(1.0, 1.0),
            p(0.0, 4.0),
            p(4.0, 0.0)
        ));
        assert!(!segments_cross(
            p(0.0, 0.0),
            p(2.0, 2.0),
            p(1.0, 1.0),
            p(2.0, 0.0)
        ));
    }
}
