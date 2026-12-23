//! Complete polar sectors and full affine images of rational hemispheres. Their only rim is a line
//! in parameter space: it can neither bound a UV polygon nor choose which
//! side to fill. The carrier already ends at the pole. Prove that the
//! complete wire traces its other end exactly once, without projection.

use std::f64::consts::{FRAC_1_SQRT_2, TAU};

use remus_math::nurbs::{NurbsCurve, NurbsSurface};
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::FaceId;

/// The inverse of the carrier's affine frame. Its equator becomes the unit
/// circle, even when the two conjugate diameters of the rim are oblique.
struct Frame {
    center: Point3,
    dual: [Vec3; 3],
    tol: f64,
}

impl Frame {
    fn vector(&self, v: Vec3) -> Vec3 {
        Vec3::new(
            self.dual[0].dot(v),
            self.dual[1].dot(v),
            self.dual[2].dot(v),
        )
    }

    fn point(&self, p: Point3) -> Vec3 {
        self.vector(p - self.center)
    }

    fn on_rim(&self, v: Vec3) -> bool {
        v.z().abs() <= self.tol && (v.length() - 1.0).abs() <= self.tol
    }

    /// Four rational quadratic quarter turns times a quarter meridian.
    /// Checking all controls excludes a returning or folded patch with
    /// the same two end columns. Either end can be the collapsed one.
    fn from_net(s: &NurbsSurface, rim: usize) -> Option<Self> {
        let points = s.control_points();
        let x = (points[0][rim] - points[4][rim]) * 0.5;
        let y = (points[2][rim] - points[6][rim]) * 0.5;
        let center = points[0][rim] - x;
        let z = points[0][2 - rim] - center;
        let det = x.cross(y).dot(z);
        if !det.is_finite() || det == 0.0 {
            return None;
        }
        let dual = [y.cross(z), z.cross(x), x.cross(y)].map(|v| v * det.recip());
        // The inverse acts on differences. Its arithmetic sees the size
        // of the local axes, not the distance of the part from the origin.
        let extent = [x, y, z]
            .into_iter()
            .flat_map(|v| v.0)
            .map(f64::abs)
            .fold(0.0, f64::max);
        let scale = dual.iter().map(|v| v.length()).fold(0.0, f64::max);
        let local = 256.0 * f64::EPSILON * (extent * scale).max(1.0);
        // Account separately for storing the placed coordinates. Project
        // one spacing per coordinate into the unit frame, allowing for
        // the point, reconstructed center and three reconstructed axes.
        let spacing = |i: usize| {
            let m = points
                .iter()
                .flatten()
                .map(|p| p.0[i].abs())
                .fold(0.0, f64::max);
            m.next_up() - m
        };
        let step = Vec3::new(spacing(0), spacing(1), spacing(2));
        let [dx, dy, dz] = dual.map(|v| Vec3::new(v.x().abs(), v.y().abs(), v.z().abs()).dot(step));
        let tol = local + 8.0 * Vec3::new(dx, dy, dz).length();
        if !tol.is_finite() || tol > 1e-9 {
            return None;
        }
        let frame = Self { center, dual, tol };
        let x = Vec3::new(1., 0., 0.);
        let y = Vec3::new(0., 1., 0.);
        let z = Vec3::new(0., 0., 1.);
        for (i, r) in [x, x + y, y, y - x, -x, -x - y, -y, x - y, x]
            .into_iter()
            .enumerate()
        {
            let row = &points[i];
            let w = if i % 2 == 0 { 1.0 } else { FRAC_1_SQRT_2 };
            if s.weights()[i] != [w, w * FRAC_1_SQRT_2, w]
                || !((frame.point(row[rim]) - r).length() <= tol
                    && (frame.point(row[1]) - (r + z)).length() <= tol
                    && (frame.point(row[2 - rim]) - z).length() <= tol)
            {
                return None;
            }
        }
        Some(frame)
    }

    fn sweep(&self, curve: &EdgeCurve, range: (f64, f64)) -> Option<f64> {
        let (center, a, b) = match curve {
            EdgeCurve::Circle(c) => (c.center(), c.u_axis() * c.radius(), c.v_axis() * c.radius()),
            EdgeCurve::Ellipse(e) => (
                e.center(),
                e.u_axis() * e.semi_major(),
                e.v_axis() * e.semi_minor(),
            ),
            EdgeCurve::NurbsCurve(c) => return self.rational_sweep(c, range),
            EdgeCurve::Line | EdgeCurve::Parabola(_) | EdgeCurve::Hyperbola(_) => return None,
        };
        // Equality of the entire conic up to a phase and a reversal.
        let (a, b) = (self.vector(a), self.vector(b));
        (self.point(center).length() <= self.tol
            && self.on_rim(a)
            && self.on_rim(b)
            && a.dot(b).abs() <= self.tol)
            .then_some((range.1 - range.0) * a.cross(b).z().signum())
    }

    /// Under shear the rim edges are clamped rational quadratic arcs.
    /// For unit endpoints p, q the tangent intersection is (p+q)/(2w²)
    /// and w = cos(θ/2). Verify every Bézier piece, including its sense.
    fn rational_sweep(&self, c: &NurbsCurve, range: (f64, f64)) -> Option<f64> {
        let points = c.control_points();
        let (lo, hi) = c.domain();
        let reversed = range == (hi, lo);
        if c.degree() != 2 || (!reversed && range != (lo, hi)) || !quadratic_arcs(c.knots()) {
            return None;
        }
        let mut sweep = 0.;
        for i in (0..points.len() - 1).step_by(2) {
            let p = self.point(points[i]);
            let q = self.point(points[i + 2]);
            let angle = p.cross(q).z().atan2(p.dot(q));
            let w = (angle * 0.5).cos();
            if !(self.on_rim(p)
                && self.on_rim(q)
                && w > 0.5
                && c.weights()[i].to_bits() == 1.0_f64.to_bits()
                && c.weights()[i + 2].to_bits() == 1.0_f64.to_bits()
                && (c.weights()[i + 1] - w).abs() <= self.tol
                && (self.point(points[i + 1]) - (p + q) * (0.5 / (w * w))).length() <= self.tol
                && angle.abs() > self.tol
                && sweep * angle >= 0.)
            {
                return None;
            }
            sweep += angle;
        }
        Some(if reversed { -sweep } else { sweep })
    }
}

/// Clamped degree two with double interior knots.
fn quadratic_arcs(k: &[f64]) -> bool {
    k.len() >= 6
        && k.len().is_multiple_of(2)
        && k[0].to_bits() == k[1].to_bits()
        && k[k.len() - 1].to_bits() == k[k.len() - 2].to_bits()
        && k[1..k.len() - 1]
            .chunks_exact(2)
            .all(|pair| pair[0].to_bits() == pair[1].to_bits())
        && (2..k.len() - 2).step_by(2).all(|i| k[i] < k[i + 1])
}

/// A single closed wire, with no backtracking and no gap between adjacent
/// arcs. Use the edge's actual trim, never just its underlying curve.
fn rim_turn(topo: &Topology, face: FaceId, frame: &Frame) -> Option<f64> {
    let f = topo.face(face).ok()?;
    let wire = topo.wire(f.outer_wire()).ok()?;
    if !f.inner_wires().is_empty() || !wire.is_closed() {
        return None;
    }
    let last = wire.edges().last()?;
    let mut vertex = last.oriented_end(topo.edge(last.edge()).ok()?);
    let mut total = 0.;
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        if vertex != oe.oriented_start(edge) {
            return None;
        }
        vertex = oe.oriented_end(edge);
        let range = edge.strict_domain().ok()?;
        let span = frame.sweep(edge.curve(), range)?;
        let span = if oe.is_forward() { span } else { -span };
        if span.abs() <= frame.tol || total * span < 0. {
            return None;
        }
        let a = topo.vertex(edge.start()).ok()?.point();
        let b = topo.vertex(edge.end()).ok()?.point();
        let at = |t, v| {
            let p = edge.curve().evaluate_with_endpoints(t, a, b);
            frame.vector(p - v).length() <= frame.tol
        };
        if !at(range.0, a) || !at(range.1, b) {
            return None;
        }
        total += span;
    }
    Some(total)
}

/// A polar sector has two whole meridians and, for each end that
/// does not collapse to a point, one whole parallel. Projecting a pole
/// to any single longitude clips a corner off that parameter rectangle.
/// Require the actual clamped rows/columns, including weights and trims.
pub fn polar_sector(topo: &Topology, face: FaceId, s: &NurbsSurface) -> bool {
    let rows = s.control_points();
    if s.degree_u() != 2
        || s.degree_v() != 2
        || rows.len() != 3
        || !quadratic_arcs(s.knots_u())
        || !quadratic_arcs(s.knots_v())
        || rows[0] == rows[2]
        || s.validate_weights().is_err()
    {
        return false;
    }
    let n = rows[0].len() - 1;
    let collapsed = [0, n].map(|j| rows.iter().all(|r| r[j] == rows[0][j]));
    if !collapsed.contains(&true)
        || rows[0][0] == rows[0][n]
        || rows[2][0] == rows[2][n]
        || [0, n]
            .into_iter()
            .any(|j| rows[0][j] == rows[2][j] && rows[1][j] != rows[0][j])
    {
        return false;
    }
    let Ok(f) = topo.face(face) else { return false };
    let Ok(wire) = topo.wire(f.outer_wire()) else {
        return false;
    };
    if !f.inner_wires().is_empty()
        || !wire.is_closed()
        || wire.edges().len() != 2 + usize::from(collapsed[0] != collapsed[1])
        || remus_topology::validation::validate_wire_closed(wire, topo).is_err()
    {
        return false;
    }
    let matches = |row: bool, index: usize| {
        let (knots, len) = if row {
            (s.knots_v(), n + 1)
        } else {
            (s.knots_u(), 3)
        };
        wire.edges().iter().any(|oe| {
            let Ok(e) = topo.edge(oe.edge()) else {
                return false;
            };
            let EdgeCurve::NurbsCurve(c) = e.curve() else {
                return false;
            };
            let Ok((a, b)) = e.strict_domain() else {
                return false;
            };
            let (lo, hi) = c.domain();
            let points = c.control_points();
            c.degree() == 2
                && c.knots() == knots
                && points.len() == len
                && (a.min(b), a.max(b)) == (lo, hi)
                && topo
                    .vertex(e.start())
                    .is_ok_and(|v| v.point() == points[if a < b { 0 } else { len - 1 }])
                && topo
                    .vertex(e.end())
                    .is_ok_and(|v| v.point() == points[if a < b { len - 1 } else { 0 }])
                && (0..len).all(|k| {
                    let (i, j) = if row { (index, k) } else { (k, index) };
                    points[k] == rows[i][j]
                        && c.weights()[k].to_bits() == s.weights()[i][j].to_bits()
                })
        })
    };
    matches(true, 0)
        && matches(true, 2)
        && (collapsed[0] || matches(false, 0))
        && (collapsed[1] || matches(false, n))
}

pub fn is_complete(topo: &Topology, face: FaceId, s: &NurbsSurface) -> bool {
    if polar_sector(topo, face, s) {
        return true;
    }
    if s.degree_u() != 2
        || s.degree_v() != 2
        || !s.is_periodic_u()
        || s.control_points().len() != 9
        || s.control_points()[0].len() != 3
        || !quadratic_arcs(s.knots_u())
        || !quadratic_arcs(s.knots_v())
    {
        return false;
    }
    let Some(frame) = Frame::from_net(s, 0).or_else(|| Frame::from_net(s, 2)) else {
        return false;
    };
    rim_turn(topo, face, &frame).is_some_and(|turn| (turn.abs() - TAU).abs() <= 8. * frame.tol)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use remus_math::curves::Circle3D;
    use remus_math::surfaces::CylindricalSurface;
    use remus_topology::edge::Edge;
    use remus_topology::face::{Face, FaceSurface};
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    #[test]
    fn full_rim_requires_all_arcs_and_the_unchanged_pole() {
        let mut topo = Topology::new();
        let origin = Point3::new(0., 0., 0.);
        let axis = Vec3::new(0., 0., 1.);
        let ring = CylindricalSurface::new(origin, axis, 1.)
            .unwrap()
            .to_nurbs(0., 1.)
            .unwrap();
        let points = ring
            .control_points()
            .iter()
            .map(|p| vec![p[0], p[1], origin + axis])
            .collect();
        let weights = ring
            .weights()
            .iter()
            .map(|w| vec![w[0], w[0] * FRAC_1_SQRT_2, w[0]])
            .collect();
        let surface = NurbsSurface::new(
            2,
            2,
            ring.knots_u().to_vec(),
            vec![0., 0., 0., 1., 1., 1.],
            points,
            weights,
        )
        .unwrap();
        let circle = Circle3D::new(origin, axis, 1.).unwrap();
        let v = topo.add_vertex(Vertex::new(circle.evaluate(0.), 1e-7));
        let arc =
            remus_geometry::convert::curve_to_nurbs::circle_to_nurbs(&circle, 0., TAU).unwrap();
        let mut edge = Edge::new(v, v, EdgeCurve::NurbsCurve(arc.clone()));
        edge.set_trim(Some(arc.domain()));
        let id = topo.add_edge(edge);
        let oe = OrientedEdge::new(id, true);
        let wire = topo.add_wire(Wire::new(vec![oe], true).unwrap());
        let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Nurbs(surface.clone())));
        assert!(is_complete(&topo, face, &surface));

        let twice = topo.add_wire(Wire::new(vec![oe, oe], true).unwrap());
        let double = topo.add_face(Face::new(
            twice,
            vec![],
            FaceSurface::Nurbs(surface.clone()),
        ));
        assert!(!is_complete(&topo, double, &surface));
        let holed = topo.add_face(Face::new(
            wire,
            vec![wire],
            FaceSurface::Nurbs(surface.clone()),
        ));
        assert!(!is_complete(&topo, holed, &surface));
        let mut points = surface.control_points().to_vec();
        points[3][2] = origin;
        let changed = surface.with_control_points(points).unwrap();
        assert!(!is_complete(&topo, face, &changed));

        topo.edge_mut(id).unwrap().set_trim(Some((0., 0.75)));
        assert!(!is_complete(&topo, face, &surface));
        topo.edge_mut(id).unwrap().set_trim(Some((0.75, 0.)));
        assert!(!is_complete(&topo, face, &surface));
        // Same end vertices and knots, but one arc leaves the equator.
        let mut points = arc.control_points().to_vec();
        points[3] = points[3] + axis * 1e-6;
        let changed =
            NurbsCurve::new(2, arc.knots().to_vec(), points, arc.weights().to_vec()).unwrap();
        let edge = topo.edge_mut(id).unwrap();
        edge.set_trim(Some(arc.domain()));
        edge.set_curve(EdgeCurve::NurbsCurve(changed));
        assert!(!is_complete(&topo, face, &surface));
    }
}
