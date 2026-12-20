//! Native area of the complete walls made by `sweep_spline_path`.

use remus_math::nurbs::NurbsSurface;
use remus_math::nurbs::basis::ders_basis_funs_first_into;
use remus_math::quadrature::gauss_kronrod_points;
use remus_math::vec::Vec3;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::{FaceId, FaceSurface};
use std::f64::consts::TAU;

use remus_geometry::convert::{circle_to_nurbs, line_to_nurbs};

pub(super) fn area(topo: &Topology, faces: &[FaceId], deflection: f64) -> Option<f64> {
    if !(deflection.is_finite() && deflection > 0.) {
        return None;
    }
    let mut walls = Vec::new();
    let mut caps = Vec::new();
    for &id in faces {
        match topo.face(id).ok()?.surface() {
            FaceSurface::Plane { .. } => caps.push(id),
            FaceSurface::Nurbs(s) if complete(topo, id, s) => walls.push(s),
            FaceSurface::Nurbs(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_) => return None,
        }
    }
    if caps.len() != 2 {
        return None;
    }
    let mut sum = 0.;
    for cap in caps {
        sum += super::face_area(topo, cap, deflection).ok()?;
    }
    for wall in walls {
        sum += wall_area(wall)?;
    }
    sum.is_finite().then_some(sum)
}

// The constructor orders the sides as lower rim, right rail, upper rim
// backwards, left rail backwards. Compare the entire boundary curves, not
// just their vertices. A trimmed wall must keep the ordinary reading.
fn complete(topo: &Topology, id: FaceId, s: &NurbsSurface) -> bool {
    let Ok(face) = topo.face(id) else {
        return false;
    };
    let Ok(wire) = topo.wire(face.outer_wire()) else {
        return false;
    };
    let [bottom, right, top, left] = wire.edges() else {
        return false;
    };
    if !matches!(s.degree_u(), 1 | 2)
        || s.degree_v() != 7
        || !face.inner_wires().is_empty()
        || !wire.is_closed()
        || !bottom.is_forward()
        || !right.is_forward()
        || top.is_forward()
        || left.is_forward()
        || wire.edges().iter().any(|oe| {
            topo.pcurve_oriented(oe.edge(), id, oe.is_forward())
                .is_some()
        })
        || s.weights()
            .iter()
            .any(|row| row.iter().any(|w| w.to_bits() != row[0].to_bits()))
    {
        return false;
    }
    let closed = left.edge() == right.edge();
    let points = s.control_points();
    let last = points[0].len() - 1;
    let kv = s.knots_v();
    // The transported frame is a chain of clamped septic Bézier spans.
    if s.domain_v() != (0., 1.)
        || kv.first() != Some(&0.)
        || kv.last() != Some(&1.)
        || !(kv.len() - 2).is_multiple_of(7)
        || kv[1..kv.len() - 1]
            .chunks_exact(7)
            .any(|block| block.iter().any(|k| k.to_bits() != block[0].to_bits()))
        || (7..=last).step_by(7).any(|j| kv[j] >= kv[j + 1])
        || remus_topology::validation::validate_wire_closed(wire, topo).is_err()
    {
        return false;
    }
    for (oe, i) in [(left, 0), (right, points.len() - 1)] {
        let Ok(edge) = topo.edge(oe.edge()) else {
            return false;
        };
        let EdgeCurve::NurbsCurve(rail) = edge.curve() else {
            return false;
        };
        if rail.degree() != 7
            || rail.knots() != kv
            || rail.control_points() != points[i]
            || rail.weights() != s.weights()[i]
            || edge.trim() != Some(s.domain_v())
        {
            return false;
        }
    }
    // The end cap applies the terminal rigid motion to the analytic arc.
    // Converting that arc to poles commutes with placement up to rounding.
    let magnitude = points
        .iter()
        .flatten()
        .flat_map(|p| p.0)
        .map(f64::abs)
        .fold(1., f64::max);
    let rounding = (128. * f64::EPSILON * magnitude).min(1e-7);
    for (oe, j) in [(bottom, 0), (top, last)] {
        let Ok(edge) = topo.edge(oe.edge()) else {
            return false;
        };
        let (Ok(a), Ok(b), Ok(range)) = (
            topo.vertex(edge.start()),
            topo.vertex(edge.end()),
            edge.strict_domain(),
        ) else {
            return false;
        };
        if edge.is_closed() != closed {
            return false;
        }
        let (lo, hi) = range;
        let Ok(rim) = (match edge.curve() {
            EdgeCurve::Line => line_to_nurbs(a.point(), b.point()),
            EdgeCurve::Circle(c) if lo <= hi => circle_to_nurbs(c, lo, hi),
            EdgeCurve::Circle(c) => circle_to_nurbs(c, hi, lo).map(|rim| rim.reversed()),
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return false,
        }) else {
            return false;
        };
        // A closed edge's normalized knots are scaled to a full turn.
        let scale = if closed { TAU } else { 1. };
        if rim.degree() != s.degree_u()
            || rim.knots().len() != s.knots_u().len()
            || !rim
                .knots()
                .iter()
                .zip(s.knots_u())
                .all(|(&k, &u)| (k * scale).to_bits() == u.to_bits())
            || (a.point() - points[0][j]).length() > rounding
            || (b.point() - points[points.len() - 1][j]).length() > rounding
            || !rim.control_points().iter().enumerate().all(|(i, &p)| {
                rim.weights()[i].to_bits() == s.weights()[i][j].to_bits()
                    && (points[i][j] - p).length() <= rounding
            })
        {
            return false;
        }
    }
    true
}

// Nested Gauss–Kronrod 7/15 on positive densities. The difference is an
// error estimate, not a proof. Refine each axis independently: rapid twist
// can put a sharp minimum inside a profile span on *every* path span.
fn integrate(
    a: f64,
    b: f64,
    depth: u8,
    budget: &mut usize,
    f: &mut impl FnMut(f64, &mut usize) -> Option<f64>,
) -> Option<f64> {
    *budget = budget.checked_sub(1)?;
    let rule = gauss_kronrod_points(7);
    let mid = a.midpoint(b);
    let half = (b - a) * 0.5;
    let (mut fine, mut coarse) = (0., 0.);
    for (i, node) in rule.kronrod.iter().enumerate() {
        let value = f(half.mul_add(node.x, mid), budget)?;
        fine += node.w * value;
        if i % 2 == 1 {
            coarse += rule.gauss[i / 2].w * value;
        }
    }
    if !fine.is_finite() {
        return None;
    }
    if (fine - coarse).abs() <= 1e-9 * fine {
        return Some(half * fine);
    }
    let next = depth.checked_sub(1)?;
    Some(integrate(a, mid, next, budget, f)? + integrate(mid, b, next, budget, f)?)
}

fn wall_area(s: &NurbsSurface) -> Option<f64> {
    let mut sum = 0.;
    // Bound all nested panels together, including rejected panels.
    let mut budget = 1 << 22;
    let degree = s.degree_u();
    // Each profile piece is either a line or a chain of rational quadratic
    // Bézier arcs. Integrate each span in its own unit parameter.
    for j in (7..s.control_points()[0].len()).step_by(7) {
        for i in (0..s.control_points().len() - 1).step_by(degree) {
            let origin = s.control_points()[i][j - 7];
            sum += integrate(
                s.knots_v()[j],
                s.knots_v()[j + 1],
                12,
                &mut budget,
                &mut |t, work| {
                    // Weights are constant along v. Contract the polynomial
                    // rows once per station, relative to a nearby pole.
                    let mut basis = [0.; 16];
                    ders_basis_funs_first_into(j, t, 7, s.knots_v(), &mut basis);
                    let zero = Vec3::new(0., 0., 0.);
                    let mut position = [zero; 3];
                    let mut velocity = [zero; 3];
                    for k in 0..=degree {
                        let row = &s.control_points()[i + k];
                        for l in 0..8 {
                            let delta = row[j - 7 + l] - origin;
                            position[k] += delta * basis[l];
                            velocity[k] += delta * basis[8 + l];
                        }
                    }
                    let [a, b, c] = position;
                    let [da, db, dc] = velocity;
                    if degree == 1 {
                        return integrate(0., 1., 12, work, &mut |x, _| {
                            Some((b - a).cross(da * (1. - x) + db * x).length())
                        });
                    }
                    // For weights (1,w,1), differentiate the rational Bézier
                    // as differences of poles. The denominators of the profile
                    // tangent and station velocity are W² and W, respectively.
                    let w = s.weights()[i + 1][0];
                    let ab = (b - a) * w;
                    let bc = (c - b) * w;
                    let ac = c - a;
                    integrate(0., 1., 12, work, &mut |x, _| {
                        let y = 1. - x;
                        let (xx, xy, yy) = (x * x, x * y, y * y);
                        let denom = yy + 2. * w * xy + xx;
                        let tangent = ab * yy + ac * xy + bc * xx;
                        let speed = da * yy + db * (2. * w * xy) + dc * xx;
                        Some(2. * tangent.cross(speed).length() / denom.powi(3))
                    })
                },
            )?;
        }
    }
    Some(sum)
}

#[cfg(test)]
mod tests;
