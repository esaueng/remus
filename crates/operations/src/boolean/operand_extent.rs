//! Whether an operand lies inside a box, read tighter than its control hulls.
//!
//! The fuse acceptance compares each operand's box with the result's. Both
//! are read from control hulls, and a hull is looser the more of its carrier
//! it covers: a whole spline wall's hull can stand a tenth of a unit off the
//! wall, while the result's pieces of that wall, their hulls restricted to
//! the pieces' parameter boxes, hug it. A fuse whose result holds every point
//! of the operand can then be refused because the operand's hull, never its
//! material, leaves the result's box (a spline prism turned off the axes).
//!
//! [`operand_within`] answers the containment for the operand's points
//! instead: each NURBS face's whole carrier (a superset of the face) is cut
//! into its Bézier patches and halved until every piece's control hull lies
//! in the box, and a corner of a piece (a point of the carrier) outside it
//! answers no; any other face is read by the face box the operand's own box
//! is made of. Running out of work, or a weight that is not positive and
//! finite, also answers no, so the answer is yes only when the box holds the
//! hull of every piece: it adds no acceptance the operand's points would not
//! give.
//!
//! # What the box it is held to is
//!
//! Only the operand is read tighter. The box it is compared with is the
//! result's own measured box (`solid_bounding_box`: vertices, sampled edge
//! midpoints, and the control hulls of NURBS faces over their trims), which
//! can stand off the result's material by as much as those hulls do. So the
//! acceptance this adds is "every point of the operand lies in the result's
//! measured box", not "in its material": a result that dropped a part of the
//! operand lying within that stand-off still passes, as it would with any
//! box comparison. The gate remains the necessary condition it was (a union
//! holds both operands); material is held by the boolean's other checks.

use remus_math::aabb::Aabb3;
use remus_math::nurbs::decompose::surface_to_bezier_patches;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

/// Pieces the halving may visit for one operand, all faces together.
const MAX_PIECES: usize = 1 << 14;

/// Halvings one piece may go through.
const MAX_DEPTH: u32 = 48;

/// A Bézier patch's control net in homogeneous coordinates `(w x, w y, w z,
/// w)`, rows along `u`.
type Net = Vec<Vec<[f64; 4]>>;

/// Whether every point of `operand` lies in `bounds`, reading NURBS faces by
/// their halved control hulls (see the module docs). Answers no on any doubt.
pub(super) fn operand_within(topo: &Topology, operand: SolidId, bounds: Aabb3) -> bool {
    let Ok(faces) = remus_topology::explorer::solid_faces(topo, operand) else {
        return false;
    };
    let mut budget = MAX_PIECES;
    for face_id in faces {
        let Ok(face) = topo.face(face_id) else {
            return false;
        };
        let FaceSurface::Nurbs(surface) = face.surface() else {
            let Ok(face_box) = crate::measure::face_set_bounding_box(topo, &[face_id]) else {
                return false;
            };
            if !(bounds.contains_point(face_box.min) && bounds.contains_point(face_box.max)) {
                return false;
            }
            continue;
        };
        let Ok(vertex_box) = crate::measure::face_set_vertex_bounding_box(topo, &[face_id]) else {
            return false;
        };
        if !(bounds.contains_point(vertex_box.min) && bounds.contains_point(vertex_box.max)) {
            return false;
        }
        let Ok(patches) = surface_to_bezier_patches(surface) else {
            return false;
        };
        for patch in patches {
            let Some(net) = homogeneous_net(&patch.surface) else {
                return false;
            };
            if !net_within(net, bounds, &mut budget) {
                return false;
            }
        }
    }
    true
}

/// The net of a Bézier patch in homogeneous coordinates, or `None` when a
/// weight is not positive and finite (the hull would not contain the patch).
fn homogeneous_net(surface: &remus_math::nurbs::surface::NurbsSurface) -> Option<Net> {
    let points = surface.control_points();
    let weights = surface.weights();
    if points.len() != weights.len() {
        return None;
    }
    points
        .iter()
        .zip(weights)
        .map(|(row, row_weights)| {
            if row.len() != row_weights.len() {
                return None;
            }
            row.iter()
                .zip(row_weights)
                .map(|(p, &w)| {
                    let homogeneous = [w * p.x(), w * p.y(), w * p.z(), w];
                    (w.is_normal() && w > 0.0 && homogeneous.iter().all(|c| c.is_finite()))
                        .then_some(homogeneous)
                })
                .collect()
        })
        .collect()
}

fn project(h: [f64; 4]) -> Point3 {
    Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])
}

/// Halve the patch until each piece's control hull lies in `bounds` (yes),
/// a corner of a piece lies outside it (no: the corner is a point of the
/// patch), or the work runs out (no).
fn net_within(net: Net, bounds: Aabb3, budget: &mut usize) -> bool {
    let mut stack = vec![(net, 0_u32)];
    while let Some((net, depth)) = stack.pop() {
        if *budget == 0 {
            return false;
        }
        *budget -= 1;
        let (Some(first_row), Some(last_row)) = (net.first(), net.last()) else {
            return false;
        };
        let corners = [
            first_row.first(),
            first_row.last(),
            last_row.first(),
            last_row.last(),
        ];
        for corner in corners {
            let Some(&corner) = corner else {
                return false;
            };
            if !bounds.contains_point(project(corner)) {
                return false;
            }
        }
        if net
            .iter()
            .flatten()
            .all(|&h| bounds.contains_point(project(h)))
        {
            continue;
        }
        if depth >= MAX_DEPTH {
            return false;
        }
        let (lower, upper) = if bend(&net, true) >= bend(&net, false) {
            split_u(&net)
        } else {
            split_v(&net)
        };
        stack.push((lower, depth + 1));
        stack.push((upper, depth + 1));
    }
    true
}

/// How far the projected net bends along `u` (or `v`): the largest second
/// difference of consecutive control points, zero for a degree-one direction.
fn bend(net: &Net, along_u: bool) -> f64 {
    let rows = net.len();
    let columns = net.first().map_or(0, Vec::len);
    let at = |i: usize, j: usize| project(net[i][j]);
    let mut largest = 0.0_f64;
    if along_u {
        for j in 0..columns {
            for i in 1..rows.saturating_sub(1) {
                let d = (at(i + 1, j) - at(i, j)) - (at(i, j) - at(i - 1, j));
                largest = largest.max(d.length());
            }
        }
    } else {
        for i in 0..rows {
            for j in 1..columns.saturating_sub(1) {
                let d = (at(i, j + 1) - at(i, j)) - (at(i, j) - at(i, j - 1));
                largest = largest.max(d.length());
            }
        }
    }
    largest
}

/// De Casteljau at the middle of one sequence of homogeneous points.
fn halve(points: &[[f64; 4]]) -> (Vec<[f64; 4]>, Vec<[f64; 4]>) {
    let mut work = points.to_vec();
    let n = work.len();
    let mut lower = Vec::with_capacity(n);
    let mut upper = Vec::with_capacity(n);
    for level in 0..n {
        lower.push(work[0]);
        upper.push(work[n - 1 - level]);
        for k in 0..n - 1 - level {
            let (a, b) = (work[k], work[k + 1]);
            work[k] = [
                0.5 * (a[0] + b[0]),
                0.5 * (a[1] + b[1]),
                0.5 * (a[2] + b[2]),
                0.5 * (a[3] + b[3]),
            ];
        }
    }
    upper.reverse();
    (lower, upper)
}

fn split_u(net: &Net) -> (Net, Net) {
    let rows = net.len();
    let columns = net.first().map_or(0, Vec::len);
    let mut lower = vec![Vec::with_capacity(columns); rows];
    let mut upper = vec![Vec::with_capacity(columns); rows];
    for j in 0..columns {
        let column: Vec<[f64; 4]> = net.iter().map(|row| row[j]).collect();
        let (lo, hi) = halve(&column);
        for i in 0..rows {
            lower[i].push(lo[i]);
            upper[i].push(hi[i]);
        }
    }
    (lower, upper)
}

fn split_v(net: &Net) -> (Net, Net) {
    net.iter().map(|row| halve(row)).unzip()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::float_cmp)]

    use super::*;

    #[test]
    fn halving_keeps_the_ends_and_meets_in_the_middle() {
        // A quadratic arc: 1, (1, 1)/√2·√2, 1 in homogeneous form.
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let points = [[1.0, 0.0, 0.0, 1.0], [s, s, 0.0, s], [0.0, 1.0, 0.0, 1.0]];
        let (lower, upper) = halve(&points);
        assert_eq!(lower[0], points[0]);
        assert_eq!(upper[2], points[2]);
        assert_eq!(lower[2], upper[0]);
        let mid = project(lower[2]);
        assert!((mid.x() - s).abs() < 1e-15 && (mid.y() - s).abs() < 1e-15);
    }

    /// A quarter cylinder wall whose control hull reaches the corner `(1, 1)`
    /// lies in a box that only just holds the arc, and not in one that cuts
    /// a sliver off it.
    #[test]
    fn a_quarter_cylinder_is_read_inside_a_box_its_hull_leaves() {
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let net: Net = vec![
            vec![[1.0, 0.0, 0.0, 1.0], [1.0, 0.0, 1.0, 1.0]],
            vec![[s, s, 0.0, s], [s, s, s, s]],
            vec![[0.0, 1.0, 0.0, 1.0], [0.0, 1.0, 1.0, 1.0]],
        ];
        let tight = Aabb3 {
            min: Point3::new(-1e-9, -1e-9, -1e-9),
            max: Point3::new(1.0 + 1e-9, 1.0 + 1e-9, 1.0 + 1e-9),
        };
        let mut budget = MAX_PIECES;
        assert!(net_within(net.clone(), tight, &mut budget));
        // The arc reaches x + y = √2 at 45°; the box below holds the hull's
        // corners but cuts the arc there.
        let rotated = |p: [f64; 4]| {
            let (x, y) = (p[0] / p[3], p[1] / p[3]);
            let (u, v) = ((x + y) * s, (y - x) * s);
            [u * p[3], v * p[3], p[2], p[3]]
        };
        let turned: Net = net
            .iter()
            .map(|row| row.iter().map(|&p| rotated(p)).collect())
            .collect();
        let short = Aabb3 {
            min: Point3::new(-1.0, -1.0, -1e-9),
            max: Point3::new(1.0 - 1e-6, 1.0, 1.0 + 1e-9),
        };
        let mut budget = MAX_PIECES;
        assert!(!net_within(turned.clone(), short, &mut budget));
        let holds = Aabb3 {
            min: Point3::new(-1.0, -1.0, -1e-9),
            max: Point3::new(1.0 + 1e-9, 1.0, 1.0 + 1e-9),
        };
        let mut budget = MAX_PIECES;
        assert!(net_within(turned, holds, &mut budget));
    }
}
