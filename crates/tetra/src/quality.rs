//! Element quality: the signed inverse condition number (SICN) and its
//! gradient.
//!
//! For a tet with edge matrix `J` and the regular unit tet's `W`, let
//! `S = J W^-1`. Then `SICN = 3 sign(det S) / (|S|_F |S^-1|_F)`: 1 for the
//! regular tet, 0 for a flat one, negative for an inverted one. It is the
//! condition-number shape measure of L. A. Freitag and P. M. Knupp,
//! "Tetrahedral mesh improvement via optimization of the element condition
//! number", IJNME 53, 2002.

use remus_math::compact_sort::CompactSort;

use crate::geom::{V3, axpy, cross, dot, norm2, scale, sub};
use crate::mesh::Mesh;

const R3: f64 = 0.577_350_269_189_625_8; // 1 / sqrt(3)
const R6: f64 = 0.408_248_290_463_863; // 1 / sqrt(6)

/// Columns of `J W^-1` for the tet `(a, b, c, d)`.
#[inline]
fn columns(a: V3, b: V3, c: V3, d: V3) -> [V3; 3] {
    let (e1, e2, e3) = (sub(b, a), sub(c, a), sub(d, a));
    let s2 = scale(axpy(scale(e2, 2.0), -1.0, e1), R3);
    let s3 = scale(axpy(axpy(scale(e3, 3.0), -1.0, e1), -1.0, e2), R6);
    [e1, s2, s3]
}

/// SICN of the tet `(a, b, c, d)`.
#[inline]
pub fn sicn(a: V3, b: V3, c: V3, d: V3) -> f64 {
    let [s1, s2, s3] = columns(a, b, c, d);
    let (c12, c23, c31) = (cross(s1, s2), cross(s2, s3), cross(s3, s1));
    let det = dot(c12, s3);
    let f = (norm2(s1) + norm2(s2) + norm2(s3)) * (norm2(c12) + norm2(c23) + norm2(c31));
    if f > 0.0 { 3.0 * det / f.sqrt() } else { 0.0 }
}

/// SICN of `(a, b, c, d)` and its gradient with respect to `d`.
#[inline]
pub fn sicn_gradient(a: V3, b: V3, c: V3, d: V3) -> (f64, V3) {
    let [s1, s2, s3] = columns(a, b, c, d);
    let (c12, c23, c31) = (cross(s1, s2), cross(s2, s3), cross(s3, s1));
    let det = dot(c12, s3);
    let n = norm2(s1) + norm2(s2) + norm2(s3);
    let m = norm2(c12) + norm2(c23) + norm2(c31);
    let f = n * m;
    if f <= 0.0 {
        return (0.0, [0.0; 3]);
    }
    let r = 1.0 / f.sqrt();
    let q = 3.0 * det * r;
    // Half gradients of n and m with respect to s3.
    let dm = axpy(
        axpy(scale(s3, norm2(s1) + norm2(s2)), -dot(s3, s1), s1),
        -dot(s3, s2),
        s2,
    );
    // d q = 3 r d(det) - q (dn / n + dm / m) with halves already taken.
    let g = axpy(axpy(scale(c12, 3.0 * r), -q / n, s3), -q / m, dm);
    (q, scale(g, 3.0 * R6))
}

/// SICN of a tet given by vertex ids.
#[inline]
pub fn tet_sicn(mesh: &Mesh, v: [u32; 4]) -> f64 {
    let [a, b, c, d] = v.map(|i| crate::geom::xyz(mesh.p(i)));
    sicn(a, b, c, d)
}

/// Quality figures of a mesh.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct QualitySummary {
    /// Smallest SICN.
    pub min: f64,
    /// SICN that 1% of the tets stay below.
    pub first_percentile: f64,
    /// Median SICN.
    pub median: f64,
    /// Mean SICN.
    pub mean: f64,
}

/// Summarise SICN values.
pub fn summarize(mut q: Vec<f64>) -> QualitySummary {
    if q.is_empty() {
        return QualitySummary::default();
    }
    q.compact_sort_unstable_by(f64::total_cmp);
    let at = |f: f64| q[((q.len() - 1) as f64 * f) as usize];
    QualitySummary {
        min: q[0],
        first_percentile: at(0.01),
        median: at(0.5),
        mean: q.iter().sum::<f64>() / q.len() as f64,
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp)]
    use super::*;

    const REGULAR: [V3; 4] = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.5, 0.866_025_403_784_438_6, 0.0],
        [0.5, 0.288_675_134_594_812_9, 0.816_496_580_927_726],
    ];

    #[test]
    fn a_regular_tet_scores_one_and_its_mirror_minus_one() {
        let [a, b, c, d] = REGULAR;
        assert!((sicn(a, b, c, d) - 1.0).abs() < 1e-12);
        assert!((sicn(b, a, c, d) + 1.0).abs() < 1e-12);
    }

    #[test]
    fn the_right_corner_tet_matches_the_matrix_definition() {
        // S = W^-1 for unit axes: |W^-1|_F = 1.5 * sqrt(2) ... evaluated
        // directly from the singular values of W.
        let [a, b, c, d] = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ];
        let w = [
            [1.0, 0.5, 0.5],
            [0.0, 0.866_025_403_784_438_6, 0.288_675_134_594_812_9],
            [0.0, 0.0, 0.816_496_580_927_726],
        ];
        let inverse = [[1.0, -R3, -R6], [0.0, 2.0 * R3, -R6], [0.0, 0.0, 3.0 * R6]];
        let f = |m: [V3; 3]| m.iter().map(|r| norm2(*r)).sum::<f64>().sqrt();
        assert!((sicn(a, b, c, d) - 3.0 / (f(w) * f(inverse))).abs() < 1e-12);
    }

    #[test]
    fn quality_does_not_depend_on_the_corner_order() {
        let t: [V3; 4] = [
            [0.1, 0.0, 0.2],
            [1.3, 0.1, 0.0],
            [0.2, 0.9, -0.1],
            [0.3, 0.2, 0.7],
        ];
        let q = sicn(t[0], t[1], t[2], t[3]);
        assert!((sicn(t[1], t[2], t[0], t[3]) - q).abs() < 1e-12);
        assert!((sicn(t[3], t[2], t[1], t[0]) - q).abs() < 1e-12);
        assert!((sicn(t[1], t[0], t[2], t[3]) + q).abs() < 1e-12);
    }

    #[test]
    fn the_gradient_matches_finite_differences() {
        let (a, b, c) = ([0.1, 0.0, 0.2], [1.3, 0.1, 0.0], [0.2, 0.9, -0.1]);
        let d = [0.3, 0.2, 0.7];
        let (q, g) = sicn_gradient(a, b, c, d);
        assert!((q - sicn(a, b, c, d)).abs() < 1e-14);
        for k in 0..3 {
            let (mut lo, mut hi) = (d, d);
            lo[k] -= 1e-6;
            hi[k] += 1e-6;
            let fd = (sicn(a, b, c, hi) - sicn(a, b, c, lo)) / 2e-6;
            assert!((fd - g[k]).abs() < 1e-7, "{k}: {fd} {}", g[k]);
        }
    }
}
