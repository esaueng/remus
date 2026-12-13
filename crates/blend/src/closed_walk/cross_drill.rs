//! Constant rolling ball on a transverse through-bore. Projecting the
//! normals into planes normal to the *sharp* saddle tilts the ball off
//! tangency. Instead the centre travels on the intersection of the two
//! offset cylinders. Its tangent is perpendicular to both true normals.
//! Fit the resulting circular sections in bore angle, independently of
//! the knot spacing and small tangent jumps of the boolean's rim edges.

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
/// be on the bore's seam ruling, even if the chain starts elsewhere.
/// Restrict this construction to a full shaft with two openings into
/// the same unbroken bore, so no other trim can lie across the setback.
fn bore_seam(
    topo: &Topology,
    stock: &Face,
    bore: &Face,
    spine: &Spine,
) -> Result<Option<(Point3, Point3)>, BlendError> {
    let [a, b] = stock.inner_wires() else {
        return Ok(None);
    };
    if !bore.inner_wires().is_empty() {
        return Ok(None);
    }
    let a = topo.wire(*a)?.edges();
    let b = topo.wire(*b)?.edges();
    let rim: DetHashSet<_> = spine.edges().iter().copied().collect();
    let selected = |wire: &[OrientedEdge]| {
        wire.len() == rim.len() && wire.iter().all(|oe| rim.contains(&oe.edge()))
    };
    if !selected(a) && !selected(b) {
        return Ok(None);
    }
    let mut openings: DetHashSet<_> = a.iter().chain(b).map(OrientedEdge::edge).collect();
    let wall = topo.wire(bore.outer_wire())?.edges();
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

struct Roll<'a> {
    stock: &'a CylindricalSurface,
    bore: &'a CylindricalSurface,
    stock_first: bool,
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
    // offset bore ruling has the same y. Solve x²+y²=(R-r)² for its
    // positive x (the chosen mouth), then recover the ruling parameter.
    fn section(&self, t: f64) -> CircSection {
        let u = self.sweep.mul_add(t, self.start);
        let q = self.bore.origin() + self.bore.normal(u, 0.0) * (self.bore.radius() + self.radius);
        let d = q - self.stock.origin();
        let y = d.dot(self.y);
        let r = self.stock.radius() - self.radius;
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
            if fit.deviation <= budget && self.matches(&fit, &layout.stations, budget) {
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

/// Only a through-bore with a complete transverse rim and circular
/// stock ends belongs to this family. Other pairs keep their usual walk.
pub fn fit(
    topo: &Topology,
    spine: &Spine,
    face1: FaceId,
    face2: FaceId,
    radius: f64,
) -> Result<Option<ClosedWalkFit>, BlendError> {
    let (first, second) = (topo.face(face1)?, topo.face(face2)?);
    if first.is_reversed() == second.is_reversed() {
        return Ok(None);
    }
    let stock_first = !first.is_reversed();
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
    let Some((anchor, retained)) = bore_seam(topo, outer, inner, spine)? else {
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
    let max_radius = (stock.radius() - offset - bore.radius()) * 0.5;
    if max_radius - radius <= tol.linear {
        return Err(BlendError::RadiusTooLarge { edge, max_radius });
    }
    // The centre rises at most b+r above the bore axis, with a
    // possible extra rise across the stock for a tilt within angular
    // tolerance. No part of the minor arc extends further axially.
    let tilt = stock.axis().dot(bore.axis()).abs() / bore.axis().dot(x).abs();
    let available_radius = clearance - bore.radius() - 2.0 * stock.radius() * tilt;
    if available_radius - radius <= tol.linear {
        return Err(BlendError::CliffEncountered {
            edge,
            face: if stock_first { face1 } else { face2 },
            requested_radius: radius,
            available_radius,
            margin_only: radius < available_radius,
        });
    }
    let p = spine.evaluate(topo, 0.0)?;
    let radial = bore.normal(bore.project_point(p).0, 0.0);
    let direction = spine.tangent(topo, 0.0)?.dot(bore.axis().cross(radial));
    let roll = Roll {
        stock,
        bore,
        stock_first,
        radius,
        x,
        y,
        // Preserve the ruling through the end the fillet does not move.
        start: bore.project_point(retained).0,
        sweep: direction.signum() * TAU,
    };
    roll.fit(edge).map(Some)
}
