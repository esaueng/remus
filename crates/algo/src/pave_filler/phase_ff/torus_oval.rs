//! A closed plane section of a ring torus can be one oval. The sample
//! spacing changes abruptly when the trace crosses a grid corner. Chord
//! interpolation then lets the spline leave the tube between the crossings.
//! Keep the walk, endpoints and order. Fit the regular arcs in their plane
//! with shared tangent directions and check each stored span on both surfaces.

use remus_math::context::OperationContext;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::surfaces::ToroidalSurface;
use remus_math::vec::{Point3, Vec3};

use super::{AlgoError, RawCurve};
use crate::pave_filler::curved_section_clip::torus_plane_span_within;
use remus_math::aabb::Aabb3;
use remus_topology::edge::EdgeCurve;

const MAX_SPANS: usize = 1365;

struct Section<'a> {
    ring: &'a ToroidalSurface,
    normal: Vec3,
    plane: (Vec3, f64),
    inside: Point3,
    iterations: usize,
    distance: f64,
}

impl Section<'_> {
    fn field(&self, p: Point3) -> Option<(f64, Vec3)> {
        let axis = self.ring.z_axis();
        let x = p - self.ring.center();
        let z = x.dot(axis);
        let xy = x - axis * z;
        let rho = xy.length();
        let offset = xy * ((rho - self.ring.major_radius()) / rho) + axis * z;
        Some((
            offset.length() - self.ring.minor_radius(),
            offset.normalize().ok()?,
        ))
    }

    /// Signed motion of a point to the tube in a chosen direction in
    /// the section plane. This suggests a control distance or a new
    /// interpolation point. The hull check never relies on convergence.
    fn correction(&self, p: Point3, direction: Vec3) -> Option<f64> {
        let (distance, n) = self.field(p)?;
        let slope = direction.dot(n);
        (slope.abs() > 1e-12).then(|| distance / slope)
    }

    /// A cubic with equal tangent lengths. Adjust both at once to
    /// place the middle point on the tube. Keep the inner controls
    /// strictly ordered when projected onto the chord.
    fn piece(&self, a: Point3, b: Point3) -> Option<([Point3; 4], f64)> {
        let chord = b - a;
        let length = chord.length();
        let first = self.normal.cross(self.field(a)?.1).normalize().ok()?;
        let last = self.normal.cross(self.field(b)?.1).normalize().ok()?;
        if first.dot(chord) <= 0. || last.dot(chord) <= 0. {
            return None;
        }
        let middle = a + chord * 0.5;
        let direction = (first - last) * 0.375;
        let mut arm = length / 3.;
        for _ in 0..self.iterations.min(3) {
            let Some(step) = self.correction(middle + direction * arm, direction) else {
                break;
            };
            if !(0.2 * length..0.45 * length).contains(&(arm - step)) {
                break;
            }
            arm -= step;
        }
        let controls = [a, a + first * arm, b - last * arm, b];
        // Project the controls into the section plane. In an open
        // half-plane about the witness the winding on this piece is
        // precisely the short turn of its endpoints.
        let start = self.normal.cross(a - self.inside);
        if controls
            .iter()
            .all(|&p| start.dot(self.normal.cross(p - self.inside)) > 0.)
            && torus_plane_span_within(
                &controls,
                self.ring,
                self.plane.0,
                self.plane.1,
                self.distance,
            )
        {
            Some((controls, arm))
        } else {
            None
        }
    }

    fn midway(&self, a: Point3, b: Point3) -> Option<Point3> {
        let chord = b - a;
        let direction = self.normal.cross(chord).normalize().ok()?;
        let mid = a + chord * 0.5;
        let mut p = mid;
        for _ in 0..self.iterations.min(6) {
            let step = self.correction(p, direction)?;
            p = p - direction * step;
            if step.abs() < self.distance * 0.01 {
                break;
            }
        }
        ((p - mid).length() < chord.length() * 0.4 && self.field(p)?.0.abs() < self.distance * 0.01)
            .then_some(p)
    }
}

/// For support height h along the unit normal, the outer tangent is
/// R sin θ + r, and the last saddle is at |R sin θ - r|. Only the
/// open interval between them gives one regular oval. The grid must
/// already have traced exactly one closed chain. Leave other traces alone.
pub(super) fn fit(
    ring: &ToroidalSurface,
    normal: Vec3,
    d: f64,
    points: &[Point3],
    context: &OperationContext,
) -> Result<Option<RawCurve>, AlgoError> {
    let (big, small) = (ring.major_radius(), ring.minor_radius());
    if points.len() < 5
        || points.len() > MAX_SPANS + 1
        || points.first() != points.last()
        || big <= small
    {
        return Ok(None);
    }
    context.check_cancelled()?;
    let plane = (normal, d);
    let norm = normal.length();
    if !(norm.is_finite() && norm > 0.) {
        return Ok(None);
    }
    let normal = normal * norm.recip();
    let origin = ring.center() - Point3::new(0., 0., 0.);
    let signed = d / norm - normal.dot(origin);
    let h = signed.abs();
    let across = normal - ring.z_axis() * normal.dot(ring.z_axis());
    let reach = big * across.length();
    let tol = context.tolerance.linear;
    let margin = tol + 64. * f64::EPSILON * (origin.length() + h + big);
    if !(tol > 0. && h > (reach - small).abs() + margin && h < reach + small - margin) {
        return Ok(None);
    }
    // The point of the centre circle nearest this plane misses it by
    // |h - reach| < r. Its projection lies strictly inside the oval.
    let nearest = ring.center() + across * (big.copysign(signed) / across.length());
    let inside = nearest + normal * (signed - normal.dot(nearest - ring.center()));
    let mut section = Section {
        ring,
        normal,
        plane,
        inside,
        iterations: context.budgets.newton_iterations,
        distance: (small * 1e-9).min(tol / 8.),
    };
    let Some((offset, _)) = section.field(inside) else {
        return Ok(None);
    };
    let Some((_, start)) = section.field(points[0]) else {
        return Ok(None);
    };
    if offset >= -tol {
        return Ok(None);
    }
    // A consistent tangent sense rules out a walk which doubles back.
    if normal.cross(start).dot(points[1] - points[0]) < 0. {
        section.normal = -normal;
    }
    let mut turn = 0.;
    let mut poles = vec![points[0]];
    let mut knots = vec![0.; 4];
    let mut width = 0.;
    let mut stack = Vec::new();
    for pair in points.windows(2) {
        stack.push((pair[0], pair[1], 0_usize));
        while let Some((a, b, depth)) = stack.pop() {
            context.check_cancelled()?;
            if poles.len() > 3 * MAX_SPANS {
                return Ok(None);
            }
            if let Some((span, arm)) = section.piece(a, b) {
                let u = normal.cross(a - inside);
                let v = normal.cross(b - inside);
                turn += normal.dot(u.cross(v)).atan2(u.dot(v));
                poles.extend_from_slice(&span[1..]);
                // Knot intervals proportional to handle lengths keep
                // equal one-sided speeds at the interpolation points.
                width += arm;
                knots.extend([width; 3]);
            } else {
                if depth >= context.budgets.subdivision_depth.min(8) {
                    return Ok(None);
                }
                let Some(mid) = section.midway(a, b) else {
                    return Ok(None);
                };
                stack.push((mid, b, depth + 1));
                stack.push((a, mid, depth + 1));
            }
        }
    }
    if !((turn.abs() - std::f64::consts::TAU).abs() < 1e-8 && width.is_finite() && width > 0.) {
        return Ok(None);
    }
    knots.push(width);
    for v in &mut knots {
        *v /= width;
    }
    // Equal knots are the stated multiplicity, not near values.
    #[allow(clippy::float_cmp)]
    let collapsed = knots
        .windows(4)
        .any(|k| k[0] != k[3] && k[3] - k[0] <= 64. * f64::EPSILON)
        || knots[3..knots.len() - 3].windows(4).any(|k| k[0] == k[3]);
    if collapsed {
        return Ok(None);
    }
    let Some(bbox) = Aabb3::try_from_points(poles.iter().copied()) else {
        return Ok(None);
    };
    let weights = vec![1.; poles.len()];
    let curve = NurbsCurve::new(3, knots, poles, weights)?;
    Ok(Some(RawCurve {
        curve: EdgeCurve::NurbsCurve(curve),
        bbox,
        t_range: (0., 1.),
        p_start: points[0],
        p_end: points[0],
    }))
}
