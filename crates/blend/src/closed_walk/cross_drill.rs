//! Constant rolling ball on a transverse bore or branch. Projecting the
//! normals into planes normal to the *sharp* saddle tilts the ball off
//! tangency. Instead the centre travels on the intersection of the two
//! offset cylinders. Its tangent is perpendicular to both true normals.
//! Fit circular sections in transverse cylinder angle, independently
//! of the knot spacing and small tangent jumps of the boolean's rim edges.

use std::f64::consts::TAU;

use remus_math::det_hash::DetHashSet;
use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::wire::OrientedEdge;

use super::{
    ClosedWalkFit, FIRST_STATIONS, MAX_STATIONS, SAMPLES_PER_SPAN, Support, build_fit, layout,
};
use crate::BlendError;
use crate::section::CircSection;
use crate::spine::Spine;

/// The closed contact replacing the rim has exactly one vertex. It must
/// be on the transverse cylinder's seam ruling, even if the chain starts
/// elsewhere. Its opposite rim is either a second opening on the shaft
/// (through-bore) or one perpendicular end circle (external branch).
fn transverse_seam(
    topo: &Topology,
    stock: &Face,
    bore: &Face,
    spine: &Spine,
) -> Result<Option<(Point3, Point3)>, BlendError> {
    if !bore.inner_wires().is_empty() {
        return Ok(None);
    }
    let wall = topo.wire(bore.outer_wire())?.edges();
    let (a, b) = match stock.inner_wires() {
        [a, b] if bore.is_reversed() => (topo.wire(*a)?.edges(), topo.wire(*b)?.edges()),
        [a] if !bore.is_reversed() => {
            let FaceSurface::Cylinder(cylinder) = bore.surface() else {
                return Ok(None);
            };
            let Some(cap) = wall.iter().find(|oe| {
                topo.edge(oe.edge()).is_ok_and(|e| {
                    let EdgeCurve::Circle(c) = e.curve() else {
                        return false;
                    };
                    e.start() == e.end()
                        && c.normal().cross(cylinder.axis()).length() <= Tolerance::new().angular
                })
            }) else {
                return Ok(None);
            };
            (topo.wire(*a)?.edges(), std::slice::from_ref(cap))
        }
        _ => return Ok(None),
    };
    let rim: DetHashSet<_> = spine.edges().iter().copied().collect();
    let selected = |wire: &[OrientedEdge]| {
        wire.len() == rim.len() && wire.iter().all(|oe| rim.contains(&oe.edge()))
    };
    if !selected(a) && (!bore.is_reversed() || !selected(b)) {
        return Ok(None);
    }
    let mut openings: DetHashSet<_> = a.iter().chain(b).map(OrientedEdge::edge).collect();
    if openings.len() != a.len() + b.len() || wall.len() != openings.len() + 2 {
        return Ok(None);
    }
    let mut other = wall.iter().filter(|oe| !openings.remove(&oe.edge()));
    let (Some(first), Some(second), None) = (other.next(), other.next(), other.next()) else {
        return Ok(None);
    };
    let seam = topo.edge(first.edge())?;
    if first.edge() != second.edge()
        || first.is_forward() == second.is_forward()
        || !matches!(seam.curve(), EdgeCurve::Line)
    {
        return Ok(None);
    }
    let mut on_rim = [false; 2];
    for id in rim {
        let e = topo.edge(id)?;
        for (i, v) in [seam.start(), seam.end()].into_iter().enumerate() {
            on_rim[i] |= e.start() == v || e.end() == v;
        }
    }
    let a = topo.vertex(seam.start())?.point();
    let b = topo.vertex(seam.end())?.point();
    Ok(match on_rim {
        [true, false] => Some((a, b)),
        [false, true] => Some((b, a)),
        _ => None,
    })
}

// A global axial extent could hide a notch. Only a doubled seam
// ruling and end rings perpendicular to the axis are admitted here.
fn end_clearance(
    topo: &Topology,
    face: &Face,
    stock: &CylindricalSurface,
    foot: Vec3,
) -> Result<Option<f64>, BlendError> {
    let mut clearance = f64::INFINITY;
    let mut seam: Option<&OrientedEdge> = None;
    for oe in topo.wire(face.outer_wire())?.edges() {
        let edge = topo.edge(oe.edge())?;
        match edge.curve() {
            EdgeCurve::Line => match seam {
                None => seam = Some(oe),
                Some(prev) if prev.edge() == oe.edge() && prev.is_forward() != oe.is_forward() => {
                    seam = None;
                }
                Some(_) => return Ok(None),
            },
            EdgeCurve::Circle(c) => {
                let sine = c.normal().cross(stock.axis()).length();
                if sine > Tolerance::new().angular {
                    return Ok(None);
                }
                let dz = (c.center() - stock.origin() - foot).dot(stock.axis());
                clearance = clearance.min(dz.abs() - sine * c.radius());
            }
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return Ok(None),
        }
    }
    Ok((seam.is_none() && clearance.is_finite()).then_some(clearance))
}

// A single cubic span uses four consecutive columns, with one rational
// quadratic across the ball arc. Keep homogeneous coordinates local.
type Pole = (Vec3, f64);
type Net = [[Pole; 4]; 3];

fn midpoint(a: Pole, b: Pole) -> Pole {
    ((a.0 + b.0) * 0.5, f64::midpoint(a.1, b.1))
}

// For H = (X,w), each rational tangent is a positive combination of
// w*dX - X*dw, where dH ranges over adjacent control differences in
// its direction. H itself is a convex combination of the active poles.
// Require every pair of tangent generators at each pole to have the
// same projected orientation. The scalar triple product with H is
// linear in H (the cross product of the tangents has one extra positive
// factor w), so this covers the entire span, including between stations.
fn regular(net: &Net, depth: u8) -> bool {
    let tangent = |p: Pole, a: Pole, b: Pole| (b.0 - a.0) * p.1 - p.0 * (b.1 - a.1);
    let anchor = net[0][0];
    let axis = tangent(anchor, anchor, net[1][0]).cross(tangent(anchor, anchor, net[0][1]));
    let Ok(axis) = axis.normalize() else {
        return false;
    };
    let consistent = net.iter().flatten().all(|&p| {
        let du: [Vec3; 8] =
            std::array::from_fn(|i| tangent(p, net[i / 4][i % 4], net[i / 4 + 1][i % 4]));
        net.iter().all(|row| {
            row.windows(2).all(|pair| {
                let dv = tangent(p, pair[0], pair[1]);
                du.iter().all(|u| {
                    let projected = u.cross(dv).dot(axis);
                    projected > 1e-10 * u.length() * dv.length()
                })
            })
        })
    });
    if consistent || depth == 0 {
        return consistent;
    }
    // The arc spans the whole section, while v initially spans just
    // one station interval. Refine u first, then alternate both axes.
    if depth <= 8 && depth.is_multiple_of(2) {
        let halves = net.map(|[a, b, c, d]| {
            let ab = midpoint(a, b);
            let bc = midpoint(b, c);
            let cd = midpoint(c, d);
            let abc = midpoint(ab, bc);
            let bcd = midpoint(bc, cd);
            let mid = midpoint(abc, bcd);
            ([a, ab, abc, mid], [mid, bcd, cd, d])
        });
        return regular(&halves.map(|h| h.0), depth - 1)
            && regular(&halves.map(|h| h.1), depth - 1);
    }
    // Tighten the tangent cones by bisecting the quadratic in u.
    let left = std::array::from_fn(|i| midpoint(net[0][i], net[1][i]));
    let right = std::array::from_fn(|i| midpoint(net[1][i], net[2][i]));
    let middle = std::array::from_fn(|i| midpoint(left[i], right[i]));
    regular(&[net[0], left, middle], depth - 1) && regular(&[middle, right, net[2]], depth - 1)
}

fn regular_band(fit: &ClosedWalkFit) -> bool {
    let points = fit.surface.control_points();
    let weights = fit.surface.weights();
    let knots = fit.surface.knots_v();
    (0..=points[0].len() - 4).all(|j| {
        if knots[j + 3] >= knots[j + 4] {
            return true;
        }
        let origin = points[0][j];
        let mut net: Net = std::array::from_fn(|row| {
            std::array::from_fn(|k| {
                let w = weights[row][j + k];
                ((points[row][j + k] - origin) * w, w)
            })
        });
        // This fit uses one uniform cubic segment with doubled interior
        // knots. Insert each boundary once in homogeneous coordinates:
        // the shared Bezier endpoint is the midpoint of the adjacent
        // poles. The two clamped endpoints are already interpolated.
        for row in &mut net {
            if j > 0 {
                row[0] = midpoint(row[0], row[1]);
            }
            if j + 4 < points[0].len() {
                row[3] = midpoint(row[2], row[3]);
            }
        }
        regular(&net, 13)
    })
}

struct Roll<'a> {
    stock: &'a CylindricalSurface,
    bore: &'a CylindricalSurface,
    stock_first: bool,
    offset_radius: f64,
    radius: f64,
    // In the stock's transverse plane, x points along the bore toward
    // the selected opening. y is perpendicular to both cylinder axes.
    x: Vec3,
    y: Vec3,
    start: f64,
    sweep: f64,
}

impl Roll<'_> {
    // In a section normal to the stock axis, every point on the
    // offset bore ruling has the same y. Solve x²+y²=(R±r)² for its
    // positive x (the chosen mouth), then recover the ruling parameter.
    fn section(&self, t: f64) -> CircSection {
        let u = self.sweep.mul_add(t, self.start);
        let q = self.bore.origin() + self.bore.normal(u, 0.0) * (self.bore.radius() + self.radius);
        let d = q - self.stock.origin();
        let y = d.dot(self.y);
        let r = self.offset_radius;
        let x = ((r - y) * (r + y)).sqrt();
        let v = (x - d.dot(self.x)) / self.bore.axis().dot(self.x);
        let center = q + self.bore.axis() * v;
        let (su, sv) = self.stock.project_point(center);
        let shaft = (self.stock.evaluate(su, sv), (su, sv));
        let hole = (self.bore.evaluate(u, v), (u, v));
        let ((p1, uv1), (p2, uv2)) = if self.stock_first {
            (shaft, hole)
        } else {
            (hole, shaft)
        };
        CircSection {
            p1,
            p2,
            center,
            radius: self.radius,
            uv1,
            uv2,
            t,
        }
    }

    /// In addition to both contact and pcurve checks, measure position
    /// against the ball arc and tangency to each support between stations.
    /// The band is a measured NURBS fit, never marked exact.
    fn matches(&self, fit: &ClosedWalkFit, stations: &[f64], budget: f64) -> bool {
        let samples = SAMPLES_PER_SPAN + 1;
        let mut orientation = 0.0;
        for span in stations.windows(2) {
            for i in 0..=samples {
                let t = (span[1] - span[0]).mul_add(i as f64 / samples as f64, span[0]);
                let sec = self.section(t);
                let Ok(n1) = (sec.p1 - sec.center).normalize() else {
                    return false;
                };
                let Ok(n2) = (sec.p2 - sec.center).normalize() else {
                    return false;
                };
                let Ok(mid) = (n1 + n2).normalize() else {
                    return false;
                };
                for (u, n) in [(0.0, n1), (0.5, mid), (1.0, n2)] {
                    let (p, normal) = fit.surface.point_and_normal(u, t);
                    let Ok(normal) = normal else { return false };
                    let alignment = normal.dot(n);
                    if orientation == 0.0 {
                        orientation = alignment.signum();
                    }
                    if !((p - (sec.center + n * self.radius)).length() <= budget
                        && 1.0 - orientation * alignment <= 1.0e-10)
                    {
                        return false;
                    }
                }
            }
        }
        true
    }

    fn fit(&self, edge: EdgeId) -> Result<ClosedWalkFit, BlendError> {
        let period = (Some(TAU), None);
        let mut supports: [Support<'_>; 2] = [(self.stock, period), (self.bore, period)];
        if !self.stock_first {
            supports.swap(0, 1);
        }
        let budget = Tolerance::new().linear * 0.5;
        let mut n = FIRST_STATIONS;
        loop {
            let layout = layout(&[0.0], n);
            let mut sections = Vec::with_capacity(n + 1);
            for &t in &layout.stations[..n] {
                crate::governor::charge_step()?;
                sections.push(self.section(t));
            }
            let fit = build_fit(edge, supports, &layout, sections)?;
            if fit.deviation <= budget
                && self.matches(&fit, &layout.stations, budget)
                && regular_band(&fit)
            {
                return Ok(fit);
            }
            if n >= MAX_STATIONS {
                return Err(BlendError::WalkingFailure {
                    edge,
                    t: 0.0,
                    residual: fit.deviation,
                });
            }
            n *= 2;
        }
    }
}

/// A full transverse rim with circular stock ends. The ball is outside
/// the transverse cylinder in both cases, inside the shaft for a bore
/// and outside it for an external branch. Other pairs keep their walk.
pub fn fit(
    topo: &Topology,
    spine: &Spine,
    face1: FaceId,
    face2: FaceId,
    radius: f64,
) -> Result<Option<ClosedWalkFit>, BlendError> {
    let (first, second) = (topo.face(face1)?, topo.face(face2)?);
    if first.is_reversed() && second.is_reversed() {
        return Ok(None);
    }
    let branch = !first.is_reversed() && !second.is_reversed();
    let stock_first = if branch {
        !first.inner_wires().is_empty()
    } else {
        !first.is_reversed()
    };
    let (outer, inner) = if stock_first {
        (first, second)
    } else {
        (second, first)
    };
    let (FaceSurface::Cylinder(stock), FaceSurface::Cylinder(bore)) =
        (outer.surface(), inner.surface())
    else {
        return Ok(None);
    };
    let tol = Tolerance::new();
    if stock.axis().dot(bore.axis()).abs() > tol.angular {
        return Ok(None);
    }
    let Some((anchor, retained)) = transverse_seam(topo, outer, inner, spine)? else {
        return Ok(None);
    };
    let edge = spine.edges()[0];
    let y = stock.axis().cross(bore.axis()).normalize()?;
    let across = y.cross(stock.axis());
    let x = across * (anchor - stock.origin()).dot(across).signum();
    let d = bore.origin() - stock.origin();
    // Reference the bore where its axis crosses the stock's x = 0
    // plane. Its stored origin can be arbitrarily far down the tool.
    let foot = d - bore.axis() * (d.dot(x) / bore.axis().dot(x));
    let offset = foot.dot(y).abs();
    let Some(clearance) = end_clearance(topo, outer, stock, foot)? else {
        return Ok(None);
    };
    // Both roots must remain distinct for the entire circle. At equality
    // the two mouth branches touch and a regular full band ceases to exist.
    let gap = stock.radius() - offset - bore.radius();
    // Both offsets grow together for a branch. Its retained end must
    // be on the outside, not across the shaft on the other root.
    if branch && (gap <= tol.linear || (retained - anchor).dot(x) <= tol.linear) {
        return Ok(None);
    }
    if !branch {
        let max_radius = gap * 0.5;
        if max_radius - radius <= tol.linear {
            return Err(BlendError::RadiusTooLarge { edge, max_radius });
        }
    }
    check_ends(
        stock,
        bore,
        clearance,
        x,
        radius,
        edge,
        if stock_first { face1 } else { face2 },
    )?;
    let p = spine.evaluate(topo, 0.0)?;
    let radial = bore.normal(bore.project_point(p).0, 0.0);
    let direction = spine.tangent(topo, 0.0)?.dot(bore.axis().cross(radial));
    let roll = Roll {
        stock,
        bore,
        stock_first,
        offset_radius: if branch {
            stock.radius() + radius
        } else {
            stock.radius() - radius
        },
        radius,
        x,
        y,
        // Preserve the ruling through the end the fillet does not move.
        start: bore.project_point(retained).0,
        sweep: direction.signum() * TAU,
    };
    let fit = roll.fit(edge)?;
    if branch {
        let (wall, shaft, contact) = if stock_first {
            (face2, face1, &fit.contact2)
        } else {
            (face1, face2, &fit.contact1)
        };
        check_contact_ends(topo, wall, shaft, contact, edge, radius)?;
    }
    Ok(Some(fit))
}

fn check_ends(
    stock: &CylindricalSurface,
    bore: &CylindricalSurface,
    clearance: f64,
    x: Vec3,
    radius: f64,
    edge: EdgeId,
    face: FaceId,
) -> Result<(), BlendError> {
    // The centre rises at most b+r above the bore axis, with a
    // possible extra rise across the stock for a tilt within angular
    // tolerance. No part of the minor arc extends further axially.
    let tilt = stock.axis().dot(bore.axis()).abs() / bore.axis().dot(x).abs();
    let available_radius = clearance - bore.radius() - 2.0 * stock.radius().max(radius) * tilt;
    if available_radius - radius <= Tolerance::new().linear {
        return Err(BlendError::CliffEncountered {
            edge,
            face,
            requested_radius: radius,
            available_radius,
            margin_only: radius < available_radius,
        });
    }
    Ok(())
}

/// Every transverse bore keeps its end check. An exterior branch needs
/// this check only when the circular-end construction fitted the stripe.
/// A generic walk can have other trims, including oblique end ellipses.
#[derive(Clone, Copy)]
pub enum EndPolicy {
    BoreOnly,
    TransverseFit,
}

pub fn transverse(
    topo: &Topology,
    wall: FaceId,
    hole: FaceId,
    policy: EndPolicy,
) -> Result<bool, BlendError> {
    let outer = topo.face(wall)?;
    let inner = topo.face(hole)?;
    Ok(!outer.is_reversed()
        && (inner.is_reversed()
            || matches!(policy, EndPolicy::TransverseFit)
                && matches!(
                    (outer.inner_wires(), inner.inner_wires()),
                    ([_], []) | ([], [_])
                ))
        && matches!((outer.surface(), inner.surface()), (FaceSurface::Cylinder(stock), FaceSurface::Cylinder(bore))
            if stock.axis().dot(bore.axis()).abs() <= Tolerance::new().angular))
}

// Fitting precedes assembly of all stripes. An earlier end round can
// shorten the shaft after the initial clearance test.
pub fn recheck_ends(
    topo: &Topology,
    stripe: &crate::stripe::Stripe,
    current: FaceId,
    other: FaceId,
    policy: EndPolicy,
) -> Result<(), BlendError> {
    if !transverse(topo, current, other, policy)? {
        return Ok(());
    }
    let curve = if other == stripe.face2 {
        &stripe.contact1
    } else {
        &stripe.contact2
    };
    let radius = stripe
        .sections
        .iter()
        .map(|s| s.radius)
        .fold(0.0_f64, f64::max);
    check_contact_ends(topo, current, other, curve, stripe.spine.edges()[0], radius)
}

// Check the full contact, including any excursion past the cap between
// stations. A branch can clear its end at the seam but run out elsewhere.
fn check_contact_ends(
    topo: &Topology,
    current: FaceId,
    other: FaceId,
    curve: &remus_math::nurbs::NurbsCurve,
    edge: EdgeId,
    radius: f64,
) -> Result<(), BlendError> {
    let outer = topo.face(current)?;
    let inner = topo.face(other)?;
    let (FaceSurface::Cylinder(stock), FaceSurface::Cylinder(bore)) =
        (outer.surface(), inner.surface())
    else {
        return Ok(());
    };
    let x = stock
        .axis()
        .cross(bore.axis())
        .normalize()?
        .cross(stock.axis());
    let d = bore.origin() - stock.origin();
    let foot = d - bore.axis() * (d.dot(x) / bore.axis().dot(x));
    let tol = Tolerance::new().linear;
    // On an external branch the other boundary is the saddle itself.
    // Only the stock wall has two end rings. In either direction the
    // axes' closest point lies behind the retained cap.
    let branch_wall = !inner.is_reversed() && outer.inner_wires().is_empty();
    if !branch_wall && end_clearance(topo, outer, stock, foot)?.is_none() {
        return Err(BlendError::TrimmingFailure { face: current });
    }
    // A varying radius may be largest far from the cap. Bound the actual
    // stock contact on each side of the bore independently.
    for oe in topo.wire(outer.outer_wire())?.edges() {
        let EdgeCurve::Circle(c) = topo.edge(oe.edge())?.curve() else {
            continue;
        };
        let dz = (c.center() - stock.origin() - foot).dot(stock.axis());
        let axis = stock.axis() * dz.signum();
        let clearance = dz.abs() - c.normal().cross(axis).length() * c.radius();
        let gap = |p: Point3| clearance - (p - stock.origin() - foot).dot(axis);
        if !contact_clear(curve, gap, tol) {
            let available_radius = clearance - bore.radius();
            return Err(BlendError::CliffEncountered {
                edge,
                face: current,
                requested_radius: radius,
                available_radius,
                margin_only: contact_clear(curve, gap, 0.0),
            });
        }
    }
    Ok(())
}

// Positive weights make the control hull a sufficient bound. If it
// straddles the limit, refine the scalar homogeneous distance, whose
// sign is the sign of the rational curve's distance to the plane.
fn contact_clear(
    curve: &remus_math::nurbs::NurbsCurve,
    gap: impl Fn(Point3) -> f64,
    margin: f64,
) -> bool {
    if !curve.weights().iter().all(|w| *w > 0.0) {
        return false;
    }
    if curve.control_points().iter().all(|&p| gap(p) > margin) {
        return true;
    }
    let Ok(spans) = remus_math::nurbs::curve_to_bezier_segments(curve) else {
        return false;
    };
    spans.iter().all(|span| {
        let coeffs: Vec<_> = span
            .control_points()
            .iter()
            .zip(span.weights())
            .map(|(&p, w)| (gap(p) - margin) * w)
            .collect();
        positive(&coeffs, 16)
    })
}

fn positive(coeffs: &[f64], depth: u8) -> bool {
    if coeffs.iter().all(|x| *x > 0.0) {
        return true;
    }
    if depth == 0 || coeffs[0] <= 0.0 || coeffs[coeffs.len() - 1] <= 0.0 {
        return false;
    }
    let mut right = coeffs.to_vec();
    let mut left = vec![coeffs[0]];
    for n in (1..coeffs.len()).rev() {
        for k in 0..n {
            right[k] = f64::midpoint(right[k], right[k + 1]);
        }
        left.push(right[0]);
    }
    positive(&left, depth - 1) && positive(&right, depth - 1)
}
