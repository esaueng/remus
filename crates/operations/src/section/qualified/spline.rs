//! Area only, for a single loop of polynomial Bézier spans swept along
//! a common vector. Read the complete boundary made by the preserving
//! extrusion, without relying on face order or construction history.

use remus_math::quadrature::{MAX_ORDER, gauss_legendre_points};
use remus_topology::validation::{validate_face_loops, validate_shell_closed};

use super::{
    BTreeMap, BodyClass, Cut, EdgeCurve, FaceSurface, Point3, Result, SolidId, TAU, Tolerance,
    Topology, Vec3, dot_normal_point, unsupported,
};

fn refuse() -> crate::OperationsError {
    unsupported("unqualified polynomial prism section")
}

impl Cut {
    pub(super) fn spline_prism_area(&self, topo: &Topology, solid: SolidId) -> Result<Option<f64>> {
        let body = topo.solid(solid)?;
        let shell = topo.shell(body.outer_shell())?;
        if !body.inner_shells().is_empty() || shell.body_class() != BodyClass::Solid {
            return Ok(None);
        }
        let mut caps = Vec::new();
        let mut walls = Vec::new();
        for &id in shell.faces() {
            let face = topo.face(id)?;
            match face.surface() {
                FaceSurface::Plane { normal, d } if caps.len() < 2 => {
                    caps.push((face, *normal, *d));
                }
                FaceSurface::Nurbs(s) if s.degree_u() == 1 => walls.push((face, s)),
                FaceSurface::Plane { .. }
                | FaceSurface::Nurbs(_)
                | FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_) => return Ok(None),
            }
        }
        let [a, b] = caps.as_slice() else {
            return Ok(None);
        };
        if walls.is_empty() {
            return Ok(None);
        }
        let first = topo
            .wire(a.0.outer_wire())?
            .edges()
            .first()
            .ok_or_else(refuse)?;
        if !matches!(topo.edge(first.edge())?.curve(), EdgeCurve::NurbsCurve(_)) {
            return Ok(None);
        }
        // Keep the ordinary sectioner's certified miss for other ruled
        // solids, including rational rims and incomplete spline trims.
        let d = dot_normal_point(self.normal, self.origin);
        let (low, high) =
            crate::measure::cavity_plane_range(topo, body.outer_shell(), self.normal, d)?;
        if low > 0. || high < 0. {
            return Ok(Some(0.));
        }
        // The preserving builder stores both rims along the profile.
        // The base cap traverses them backwards and the far cap forwards.
        let [base, top] = if first.is_forward() { [b, a] } else { [a, b] };
        let axis = top.1;
        if !axis.length().is_finite()
            || (axis.length() - 1.).abs() > 32. * f64::EPSILON
            || base.1 != -axis
            || !base.2.is_finite()
            || !top.2.is_finite()
        {
            return Err(refuse());
        }
        crate::preflight_face_edge_domains(topo, shell.faces(), "solid section")?;
        validate_shell_closed(shell, topo)?;
        for &id in shell.faces() {
            validate_face_loops(topo, id)?;
            let face = topo.face(id)?;
            let wire = topo.wire(face.outer_wire())?;
            if !wire.is_closed() || !face.inner_wires().is_empty() {
                return Err(refuse());
            }
            let edges = wire.edges();
            for (i, oe) in edges.iter().enumerate() {
                let next = edges[(i + 1) % edges.len()];
                if oe.oriented_end(topo.edge(oe.edge())?)
                    != next.oriented_start(topo.edge(next.edge())?)
                {
                    return Err(refuse());
                }
            }
        }

        let mut rims = BTreeMap::new();
        let mut scale = 0_f64;
        for (cap, forward) in [(base, false), (top, true)] {
            let edges = topo.wire(cap.0.outer_wire())?.edges();
            if cap.0.is_reversed() || edges.len() != walls.len() {
                return Err(refuse());
            }
            for oe in edges {
                let edge = topo.edge(oe.edge())?;
                let EdgeCurve::NurbsCurve(c) = edge.curve() else {
                    return Err(refuse());
                };
                let n = c.degree() + 1;
                let (u, v) = c.domain();
                if oe.is_forward() != forward
                    || edge.is_closed()
                    || !(1..=MAX_ORDER).contains(&c.degree())
                    || c.control_points().len() != n
                    || c.is_rational()
                    || edge.trim() != Some((u, v))
                    || c.knots()[..n].iter().any(|t| t.to_bits() != u.to_bits())
                    || c.knots()[n..].iter().any(|t| t.to_bits() != v.to_bits())
                    || rims.insert(oe.edge(), (forward, c)).is_some()
                {
                    return Err(refuse());
                }
                for p in c.control_points() {
                    if !p.0.into_iter().all(f64::is_finite) {
                        return Err(refuse());
                    }
                    scale = p.0.into_iter().map(f64::abs).fold(scale, f64::max);
                }
            }
        }
        let error = 64. * f64::EPSILON * scale;
        if error > Tolerance::new().linear {
            return Err(refuse());
        }
        let mut sweep = None;
        let mut spans = Vec::new();
        for (wall, s) in walls {
            let edges = topo.wire(wall.outer_wire())?.edges();
            let [u0, u1, u2, u3] = s.knots_u() else {
                return Err(refuse());
            };
            if !wall.is_reversed()
                || edges.len() != 4
                || s.control_points().len() != 2
                || u0.to_bits() != u1.to_bits()
                || u2.to_bits() != u3.to_bits()
                || u1 >= u2
            {
                return Err(refuse());
            }
            // Walk the wall from the base rim in the native surface
            // orientation: decreasing v, increasing u, increasing v,
            // decreasing u. The two rulings are shared with its neighbours.
            let i = edges
                .iter()
                .position(|oe| rims.get(&oe.edge()).is_some_and(|r| !r.0))
                .ok_or_else(refuse)?;
            let at = |j: usize| edges[(i + j) % 4];
            for (j, cap) in [base, top].into_iter().enumerate() {
                let oe = at(2 * j);
                let (forward, c) = rims.remove(&oe.edge()).ok_or_else(refuse)?;
                let edge = topo.edge(oe.edge())?;
                let pts = c.control_points();
                if forward != (j == 1)
                    || oe.is_forward() != forward
                    || s.degree_v() != c.degree()
                    || s.knots_v() != c.knots()
                    || s.weights()[j] != c.weights()
                    || s.control_points()[j] != pts
                    || pts
                        .iter()
                        .any(|&p| (dot_normal_point(cap.1, p) - cap.2).abs() > error)
                    || !coincident(topo.vertex(edge.start())?.point(), pts[0], error)
                    || !coincident(topo.vertex(edge.end())?.point(), pts[c.degree()], error)
                    || !matches!(topo.edge(at(2 * j + 1).edge())?.curve(), EdgeCurve::Line)
                    || at(2 * j + 1).is_forward() != (j == 0)
                {
                    return Err(refuse());
                }
            }
            let rows = s.control_points();
            for (&p, &q) in rows[0].iter().zip(&rows[1]) {
                if !coincident(p + *sweep.get_or_insert(q - p), q, error) {
                    return Err(refuse());
                }
            }
            spans.push((&rows[0], &rows[1]));
        }
        let sweep = sweep.ok_or_else(refuse)?;
        let rise = axis.dot(sweep);
        if rise <= Tolerance::new().linear || rise <= 1e6 * error {
            return Err(refuse());
        }
        let origin = spans[0].0[0];
        let center = origin
            + spans
                .iter()
                .fold(Vec3::new(0., 0., 0.), |sum, (p, _)| sum + (p[0] - origin))
                * (1. / spans.len() as f64);
        let mut turn = 0.;
        let mut pieces = Vec::new();
        // Compute the two cap predicates independently in the original
        // plane equation. Subtracting a rounded sweep from one predicate
        // could move a cut through the other rim.
        let sign = self.normal.dot(sweep).signum();
        // A parallel section through a stored rim vertex owns the
        // closed cap. Test incidence against the supplied equation,
        // without widening it to a band. Between vertices, classify
        // the cap at its own center so rounded poles cannot create
        // partial cuts or hide a distinct plane beyond the rim.
        let parallel = if self.exactly_parallel(axis) {
            let mut near = sign * self.plane_residual(center)?;
            let anchor = spans[0].1[0];
            let far_center = anchor
                + spans
                    .iter()
                    .fold(Vec3::new(0., 0., 0.), |sum, (_, q)| sum + (q[0] - anchor))
                    * (1. / spans.len() as f64);
            let mut far = sign * self.plane_residual(far_center)?;
            for (bottom, top) in &spans {
                if near > 0. && self.plane_residual(bottom[0])? == 0. {
                    near = 0.;
                }
                if far < 0. && self.plane_residual(top[0])? == 0. {
                    far = 0.;
                }
            }
            Some((near, far))
        } else {
            None
        };
        for (bottom, top) in spans {
            let mut piece = Vec::new();
            for (&p, &q) in bottom.iter().zip(top) {
                let (low, high) = if let Some(bounds) = parallel {
                    bounds
                } else {
                    (
                        sign * self.plane_residual(p)?,
                        sign * self.plane_residual(q)?,
                    )
                };
                piece.push(Pole {
                    r: p - center,
                    low,
                    high,
                });
            }
            turn += angular_sweep(&piece, axis, error, 0)?;
            pieces.push(piece);
        }
        if (turn - TAU).abs() > 1e-6 {
            return Err(refuse());
        }
        self.projected_area(&pieces, axis, sweep, error).map(Some)
    }

    fn projected_area(
        &self,
        pieces: &[Vec<Pole>],
        axis: Vec3,
        sweep: Vec3,
        error: f64,
    ) -> Result<f64> {
        let all = |test: fn(&Pole) -> bool| pieces.iter().flatten().all(test);
        if all(|p| p.low > 0. && p.high > 0.) || all(|p| p.low < 0. && p.high < 0.) {
            return Ok(0.);
        }
        let advance = self.normal.dot(sweep).abs();
        // A cut along the generators needs a different parameterization.
        // Also refuse if the projection magnifies storage error too far.
        if advance <= 1e-6 * sweep.length()
            || error * sweep.length() > Tolerance::new().linear * advance
        {
            return Err(refuse());
        }
        let factor = axis.dot(sweep) / advance;
        let full = all(|p| p.low <= 0. && p.high >= 0.);
        let y = axis.cross(self.normal);
        let frame = if full {
            None
        } else {
            if y.length() <= 1e-6 || error > Tolerance::new().linear * y.length() {
                return Err(refuse());
            }
            let y = y.normalize()?;
            Some((y.cross(axis), y))
        };
        let mut area = 0.;
        for piece in pieces {
            area += clipped(piece, axis, frame, 0)?;
        }
        let area = area * factor;
        if !area.is_finite() || area < 0. {
            return Err(refuse());
        }
        Ok(area)
    }
}

fn coincident(a: Point3, b: Point3, error: f64) -> bool {
    (a - b).length() <= error
}

#[derive(Clone, Copy)]
struct Pole {
    r: Vec3,
    low: f64,
    high: f64,
}

fn split(piece: &[Pole]) -> (Vec<Pole>, Vec<Pole>) {
    let mut left = piece.to_vec();
    let mut right = left.clone();
    for i in (1..piece.len()).rev() {
        for j in 0..i {
            let (a, b) = (right[j], right[j + 1]);
            right[j] = Pole {
                r: (a.r + b.r) * 0.5,
                low: a.low.midpoint(b.low),
                high: a.high.midpoint(b.high),
            };
        }
        left[piece.len() - i] = right[0];
    }
    (left, right)
}

// Certify a simple loop. Both the position and tangent live in their
// Bernstein hulls. Positive cross products throughout imply strictly
// increasing polar angle in a single open half-plane per piece. Require
// exactly one revolution over the closed wire to exclude multiple covers.
fn angular_sweep(piece: &[Pole], axis: Vec3, error: f64, depth: u8) -> Result<f64> {
    if piece.windows(2).all(|ab| {
        let d = ab[1].r - ab[0].r;
        piece
            .iter()
            .all(|p| p.r.cross(d).dot(axis) > error * (p.r.length() + d.length()))
    }) {
        let a = piece[0].r;
        let b = piece[piece.len() - 1].r;
        return Ok(a
            .cross(b)
            .dot(axis)
            .atan2(a.dot(b) - a.dot(axis) * b.dot(axis)));
    }
    if depth == 8 {
        return Err(refuse());
    }
    let (l, r) = split(piece);
    Ok(angular_sweep(&l, axis, error, depth + 1)? + angular_sweep(&r, axis, error, depth + 1)?)
}

// For a cut transverse to the sweep, its projection along the sweep is
// the cap region clipped to a strip. In strip coordinates the two closing
// lines have dx = 0. Thus Green's -y dx integral only needs the surviving
// curved spans. With no clipping use the symmetric vector area instead.
fn clipped(piece: &[Pole], axis: Vec3, frame: Option<(Vec3, Vec3)>, depth: u8) -> Result<f64> {
    if piece.iter().all(|p| p.low <= 0. && p.high >= 0.) {
        let degree = piece.len() - 1;
        // Degree 2d-1 at most: d-point Gauss is exact. The last pair
        // in de Casteljau gives both the point and the tangent.
        let mut work = [Vec3::new(0., 0., 0.); MAX_ORDER + 1];
        let mut sum = 0.;
        for g in gauss_legendre_points(degree) {
            let t = (1. + g.x) * 0.5;
            for (v, p) in work.iter_mut().zip(piece) {
                *v = p.r;
            }
            for i in (2..=degree).rev() {
                for j in 0..i {
                    work[j] = work[j] * (1. - t) + work[j + 1] * t;
                }
            }
            let d = work[1] - work[0];
            let r = work[0] + d * t;
            sum += g.w
                * match frame {
                    Some((x, y)) => -r.dot(y) * d.dot(x),
                    None => 0.5 * r.cross(d).dot(axis),
                };
        }
        return Ok(sum * 0.5 * degree as f64);
    }
    if piece.iter().all(|p| p.low >= 0.) || piece.iter().all(|p| p.high <= 0.) {
        return Ok(0.);
    }
    // Only cells bracketing a boundary remain. Their parameter width
    // halves on each descent; at f64 resolution bound the omitted work.
    if depth == 52 {
        let radius = piece.iter().map(|p| p.r.length()).fold(0., f64::max);
        let length: f64 = piece.windows(2).map(|w| (w[0].r - w[1].r).length()).sum();
        // |integral y dx| <= radius * control polygon length.
        if length > 64. * f64::EPSILON * radius {
            return Err(refuse());
        }
        return Ok(0.);
    }
    let (l, r) = split(piece);
    Ok(clipped(&l, axis, frame, depth + 1)? + clipped(&r, axis, frame, depth + 1)?)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::super::{solid_section_area, solid_section_curves};
    use super::*;
    use crate::{
        boolean::{BooleanOp, boolean},
        extrude::extrude_preserving_curves,
        primitives::make_box,
    };
    use remus_math::nurbs::NurbsCurve;
    use remus_topology::{
        edge::Edge,
        face::Face,
        vertex::Vertex,
        wire::{OrientedEdge, Wire},
    };

    const X: Vec3 = Vec3::new(1., 0., 0.);
    const Z: Vec3 = Vec3::new(0., 0., 1.);
    const O: Point3 = Point3::new(0., 0., 0.);

    fn prism(curves: Vec<NurbsCurve>, z: Vec3) -> (Topology, SolidId) {
        let mut t = Topology::new();
        let vertices: Vec<_> = curves
            .iter()
            .map(|c| t.add_vertex(Vertex::new(c.control_points()[0], 1e-9)))
            .collect();
        let mut edges = Vec::new();
        for (i, c) in curves.into_iter().enumerate() {
            let domain = c.domain();
            let mut edge = Edge::new(
                vertices[i],
                vertices[(i + 1) % vertices.len()],
                EdgeCurve::NurbsCurve(c),
            );
            edge.set_trim(Some(domain));
            edges.push(OrientedEdge::new(t.add_edge(edge), true));
        }
        let d = dot_normal_point(z, t.vertex(vertices[0]).unwrap().point());
        let wire = t.add_wire(Wire::new(edges, true).unwrap());
        let face = t.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal: z, d }));
        let id = extrude_preserving_curves(&mut t, face, z, 2.).unwrap();
        (t, id)
    }

    // Between y = ±(1-x²) for -1 <= x <= 1. The two halves have
    // independent, non-unit parameter domains.
    fn lens(o: Point3, x: Vec3, z: Vec3, weight: f64) -> (Topology, SolidId) {
        let y = z.cross(x);
        let curves = [(-5., -2., 1.), (3., 8., -1.)].map(|(u, v, s)| {
            NurbsCurve::new(
                2,
                vec![u, u, u, v, v, v],
                vec![o + x * (-s), o + y * (-2. * s), o + x * s],
                vec![1., weight, 1.],
            )
            .unwrap()
        });
        prism(curves.to_vec(), z)
    }

    fn check(t: &Topology, id: SolidId, o: Point3, n: Vec3, expected: f64) {
        for normal in [n, n * (-7.)] {
            let area = solid_section_area(t, id, o, normal).unwrap();
            assert!((area - expected).abs() < 1e-11, "{area} vs {expected}");
        }
    }

    #[test]
    fn rotated_lens_clips_one_or_both_caps() {
        for (o, x, z) in [
            (O, X, Z),
            (
                Point3::new(3., -1., 7.),
                Vec3::new(0.6, 0.8, 0.),
                Vec3::new(0.48, -0.36, 0.8),
            ),
        ] {
            let (t, id) = lens(o, x, z, 1.);
            let y = z.cross(x);
            check(&t, id, o + z, z, 8. / 3.);
            check(&t, id, o + z, z - x * 0.5, 8. / 3. * 1.25_f64.sqrt());
            // z=1+2x keeps -1/2 <= x <= 1/2.
            check(&t, id, o + z, z - x * 2., 11. / 6. * 5_f64.sqrt());
            // z=y-3/4 cuts the upper parabola twice on a single span.
            check(&t, id, o + z * (-0.75), z - y, 2_f64.sqrt() / 6.);
            check(&t, id, o + z * 3., z, 0.);
            assert!(solid_section_area(&t, id, o, x).is_err());
            assert!(solid_section_curves(&t, id, o + z, z, 0.01).is_err());
        }
    }

    #[test]
    fn placed_lens_caps_follow_the_plane_and_not_individual_poles() {
        let o = Point3::new(3., -1., 7.);
        let x = Vec3::new(0.6, 0.8, 0.);
        let z = Vec3::new(0.48, -0.36, 0.8);
        let (t, id) = lens(o, x, z, 1.);
        for n in [z, z * (-8.)] {
            for h in [0., 2.] {
                let area = solid_section_area(&t, id, o + z * h, n).unwrap();
                assert!((area - 8. / 3.).abs() < 1e-11, "{area} at {h}");
            }
            // The cap is constructed through its stored rim. Test
            // both endpoints even when their dot products round apart.
            for endpoint in [o - x, o + x] {
                for anchor in [endpoint, endpoint + z * 2.] {
                    let area = solid_section_area(&t, id, anchor, n).unwrap();
                    assert!((area - 8. / 3.).abs() < 1e-11, "{area} at {anchor:?}");
                }
            }
            let outside = Point3::new(3.960_000_000_000_001, -1.72, 8.6);
            assert_eq!(
                solid_section_area(&t, id, outside, n).unwrap().to_bits(),
                0_f64.to_bits()
            );
            for h in [-1e-10, 2. + 1e-10] {
                assert_eq!(
                    solid_section_area(&t, id, o + z * h, n).unwrap().to_bits(),
                    0_f64.to_bits()
                );
            }
        }
    }

    #[test]
    fn cap_sides_and_tangency() {
        let (t, id) = lens(O, X, Z, 1.);
        for h in [0., 2.] {
            check(&t, id, O + Z * h, Z, 8. / 3.);
        }
        check(&t, id, O + Z * 2_f64.next_up(), Z, 0.);
        check(&t, id, O + Z * (-1.), Z - Z.cross(X), 0.);
        check(&t, id, O, Z - X * 1e-4, 4. / 3. * 1.000_000_01_f64.sqrt());
    }

    #[test]
    fn periodic_quadratic_after_containment() {
        // Periodic quadratic with square control polygon. Its four
        // corners each remove integral_0^1 (1-t)^2 * 2t dt = 1/6.
        let o = Point3::new(4., 4., 4.);
        let y = Z.cross(X);
        let poles = [
            (-1., -1.),
            (1., -1.),
            (1., 1.),
            (-1., 1.),
            (-1., -1.),
            (1., -1.),
        ]
        .map(|(x, b)| o + X * x + y * b);
        let c = NurbsCurve::new(
            2,
            (0..9).map(|i| i as f64 * 3. - 17.).collect(),
            poles.to_vec(),
            vec![1.; 6],
        )
        .unwrap();
        let pieces = remus_math::nurbs::decompose::curve_to_bezier_segments(&c).unwrap();
        let (mut t, id) = prism(pieces, Z);
        let block = make_box(&mut t, 8., 8., 8.).unwrap();
        let result = boolean(&mut t, BooleanOp::Intersect, id, block).unwrap();
        check(&t, result, o + Z, Z, 10. / 3.);
        check(&t, result, o, Z - X, 5. / 3. * 2_f64.sqrt());
    }

    #[test]
    fn rejects_rational_trim_and_altered_wall_or_rim() {
        let (t, id) = lens(O, X, Z, 1. + 1e-9);
        assert!(solid_section_area(&t, id, O + Z, Z).is_err());
        check(&t, id, O + Z * 4., Z, 0.);
        for mutation in 0..3 {
            let (mut t, id) = lens(O, X, Z, 1.);
            let faces = t.shell(t.solid(id).unwrap().outer_shell()).unwrap().faces();
            let wall = *faces
                .iter()
                .find(|&&f| matches!(t.face(f).unwrap().surface(), FaceSurface::Nurbs(_)))
                .unwrap();
            let face = t.face(wall).unwrap();
            if mutation == 0 {
                if let FaceSurface::Nurbs(s) = face.surface() {
                    let mut net = s.control_points().to_vec();
                    net[1][1] = net[1][1] + X * 1e-9;
                    let altered = s.with_control_points(net).unwrap();
                    t.face_mut(wall)
                        .unwrap()
                        .set_surface(FaceSurface::Nurbs(altered));
                }
            } else {
                let rim = t
                    .wire(face.outer_wire())
                    .unwrap()
                    .edges()
                    .iter()
                    .find(|e| matches!(t.edge(e.edge()).unwrap().curve(), EdgeCurve::NurbsCurve(_)))
                    .unwrap()
                    .edge();
                let edge = t.edge_mut(rim).unwrap();
                let (u, v) = edge.trim().unwrap();
                if mutation == 1 {
                    edge.set_trim(Some((u, v.next_down())));
                } else if let EdgeCurve::NurbsCurve(c) = edge.curve() {
                    let mut poles = c.control_points().to_vec();
                    poles[1] = poles[1] + X * 1e-9;
                    edge.set_curve(EdgeCurve::NurbsCurve(
                        NurbsCurve::new(2, c.knots().to_vec(), poles, vec![1.; 3]).unwrap(),
                    ));
                    edge.set_trim(Some((u, v)));
                }
            }
            assert!(solid_section_area(&t, id, O + Z, Z).is_err());
        }
    }
}
