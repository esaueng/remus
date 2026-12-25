//! Best place for a vertex among fixed faces.
//!
//! The worst quality around a vertex is a minimum of smooth functions. It is
//! climbed along the direction that raises every tet close to the minimum
//! fastest (L. A. Freitag, M. Jones and P. Plassmann, "An efficient parallel
//! algorithm for mesh smoothing", Proc. 4th International Meshing Roundtable,
//! 1995).

use crate::geom::{V3, axpy, dot, norm2, scale, sub};
use crate::quality::{sicn, sicn_gradient};

/// An operation must gain at least this much, so sequences of them end.
pub const GAIN: f64 = 1e-4;

/// Worst quality of tets from `faces` to `x`; stops at `floor`.
pub fn worst_at(faces: &[[V3; 3]], x: V3, floor: f64) -> f64 {
    let mut worst = f64::INFINITY;
    for f in faces {
        worst = worst.min(sicn(f[0], f[1], f[2], x));
        if worst <= floor {
            return worst;
        }
    }
    worst
}

/// Climb the worst quality of the tets from `faces` to `x` along the
/// steepest ascent direction of the active set.
pub fn climb(faces: &[[V3; 3]], mut x: V3, reach: f64, steps: usize) -> (V3, f64) {
    let mut values: Vec<(f64, V3)> = Vec::with_capacity(faces.len());
    let mut active: Vec<V3> = Vec::new();
    let mut worst = f64::NEG_INFINITY;
    for _ in 0..steps {
        values.clear();
        values.extend(faces.iter().map(|f| sicn_gradient(f[0], f[1], f[2], x)));
        worst = values.iter().fold(f64::INFINITY, |a, b| a.min(b.0));
        active.clear();
        active.extend(
            values
                .iter()
                .filter(|v| v.0 <= worst + 0.02)
                .map(|v| scale(v.1, reach)),
        );
        let d = least_norm(&active);
        let dd = norm2(d);
        if dd < 1e-6 {
            break;
        }
        // Step to where another tet becomes the worst, in the linear
        // model; at most a third of the star.
        let mut step = 0.33 / dd.sqrt();
        for v in &values {
            let slope = reach * dot(v.1, d);
            if slope < dd && v.0 > worst + 0.02 {
                step = step.min((v.0 - worst) / (dd - slope));
            }
        }
        let mut moved = false;
        for _ in 0..6 {
            let y = axpy(x, step * reach, d);
            let q = worst_at(faces, y, worst + GAIN);
            if q > worst + GAIN {
                x = y;
                worst = q;
                moved = true;
                break;
            }
            step *= 0.4;
        }
        if !moved {
            break;
        }
    }
    (x, worst)
}

/// Vector of least length in the convex hull of `g`: the steepest common
/// ascent direction (P. Wolfe, "Finding the nearest point in a polytope",
/// Mathematical Programming 11, 1976), here by pairwise Frank-Wolfe steps.
fn least_norm(g: &[V3]) -> V3 {
    let Some(&first) = g.first() else {
        return [0.0; 3];
    };
    if g.len() == 1 {
        return first;
    }
    let mut w = vec![0.0_f64; g.len()];
    let start = (0..g.len())
        .min_by(|&a, &b| norm2(g[a]).total_cmp(&norm2(g[b])))
        .unwrap_or(0);
    w[start] = 1.0;
    let mut x = g[start];
    for _ in 0..40 {
        let (mut low, mut high) = (0, start);
        let (mut a, mut b) = (f64::INFINITY, f64::NEG_INFINITY);
        for (i, &v) in g.iter().enumerate() {
            let s = dot(x, v);
            if s < a {
                (a, low) = (s, i);
            }
            if w[i] > 0.0 && s > b {
                (b, high) = (s, i);
            }
        }
        if b - a < 1e-3 * norm2(x) || b - a < 1e-14 {
            break;
        }
        let d = sub(g[low], g[high]);
        let step = ((b - a) / norm2(d)).min(w[high]);
        w[low] += step;
        w[high] -= step;
        x = axpy(x, step, d);
    }
    // All active tets must gain; otherwise there is no common direction.
    if g.iter().any(|&v| dot(x, v) <= 0.0) {
        return [0.0; 3];
    }
    x
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp)]
    use super::*;
    use crate::geom::norm;

    #[test]
    fn the_least_norm_vector_of_a_hull() {
        let x = least_norm(&[[1.0, 1.0, 0.0], [1.0, -1.0, 0.0]]);
        assert!((x[0] - 1.0).abs() < 1e-9 && x[1].abs() < 1e-9);
        let x = least_norm(&[[1.0, 0.0, 0.0], [3.0, 1.0, 0.0]]);
        assert!((x[0] - 1.0).abs() < 1e-9);
        assert!(norm(least_norm(&[[1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]])) < 1e-15);
    }
}
