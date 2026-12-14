//! Integration on the native knot spans of a seam-crossing ruled NURBS face.

use super::{
    CheckError, DEGENERATE_UV_AREA, Face, FaceContribution, IntegrationRule, NurbsSurface, Outline,
    PatchScale, Point2, Topology, UvBounds, UvLoop, UvTrim, add_contribution, integrate_parametric,
    natural_rectangle::clamped,
};
use remus_math::tolerance::Tolerance;
use remus_topology::edge::EdgeCurve;

/// Only consider a hole-free face with one periodic axis and straight v
/// generators. The existing trim budget bounds projection work before this
/// is called. Every edge must supply its own span before we can use its samples.
pub(super) fn periodic_nurbs_trim_tolerance(
    topo: &Topology,
    face: &Face,
    surface: &NurbsSurface,
) -> Result<Option<f64>, CheckError> {
    if !face.inner_wires().is_empty()
        || !surface.is_periodic_u()
        || surface.is_periodic_v()
        || surface.degree_v() != 1
        || surface.control_points()[0].len() != 2
        || !clamped(surface.knots_u(), surface.degree_u(), surface.domain_u())
        // Matching poles alone do not give the same v at both u-images:
        // different end weights can reparameterize the straight generator.
        || surface.weights().first() != surface.weights().last()
    {
        return Ok(None);
    }
    let mut stated = Tolerance::new().linear;
    for oriented in topo.wire(face.outer_wire())?.edges() {
        let edge = topo.edge(oriented.edge())?;
        let Ok((a, b)) = edge.strict_domain() else {
            return Ok(None);
        };
        // The closed-NURBS sampler traces the full curve. Its samples only
        // represent the edge if the authoritative trim covers that domain.
        if let EdgeCurve::NurbsCurve(curve) = edge.curve()
            && edge.start() == edge.end()
            && (a, b) != curve.domain()
        {
            return Ok(None);
        }
        stated = stated
            .max(edge.tolerance().unwrap_or(0.0))
            .max(topo.vertex(edge.start())?.tolerance())
            .max(topo.vertex(edge.end())?.tolerance());
    }
    Ok(stated.is_finite().then_some(stated))
}

pub(super) struct LiftedNurbsTrim {
    boundary: UvLoop,
    bounds: UvBounds,
}

impl LiftedNurbsTrim {
    /// Lift neighbouring samples using the carrier's period. Require a
    /// closed outline spanning at most one turn, so each vertical slice
    /// represents the face once.
    ///
    /// A seam-aligned ruling can move from one end of the native window to
    /// the other without widening the bounds. Use the sample's turn to
    /// decide whether the outline needed lifting.
    pub(super) fn new(outline: &Outline, domain: (f64, f64)) -> Option<Self> {
        let period = domain.1 - domain.0;
        if !period.is_finite() || period <= 0.0 || outline.points.len() < 3 {
            return None;
        }
        let (first_u, first_v) = outline.points[0];
        let mut turns = 0.0;
        let mut moved = false;
        let mut previous = first_u;
        let mut points = Vec::with_capacity(outline.points.len());
        let mut bounds = ((first_u, first_u), (first_v, first_v));
        for &(u, v) in &outline.points {
            if !(domain.0 <= u && u <= domain.1 && v.is_finite()) {
                return None;
            }
            let step = (u - previous) / period;
            let turn = step.round();
            if (step - turn).abs() >= 0.5 {
                return None;
            }
            turns -= turn;
            moved |= turns != 0.0;
            previous = u;
            let lifted = turns.mul_add(period, u);
            bounds.0 = (bounds.0.0.min(lifted), bounds.0.1.max(lifted));
            bounds.1 = (bounds.1.0.min(v), bounds.1.1.max(v));
            points.push(Point2::new(lifted, v));
        }
        let ((lo, hi), (bottom, top)) = bounds;
        let closed = (points.last()?.x() - first_u).abs() < period * 0.5;
        if !(moved && closed && bottom < top)
            || hi - lo > period * (1.0 + super::ISO_EDGE_PARAMETER_TOLERANCE)
        {
            return None;
        }
        let twice_area = points
            .windows(2)
            .map(|pair| {
                let a = pair[0];
                let b = pair[1];
                (a.x() - first_u) * (b.y() - first_v) - (b.x() - first_u) * (a.y() - first_v)
            })
            .sum::<f64>();
        if twice_area.abs() <= 2.0 * DEGENERATE_UV_AREA {
            return None;
        }
        let mut boundary = UvLoop::new(points, false, false);
        boundary.mark_junctions(&outline.junctions);
        // Allow seam endpoints projected on slightly different u values to
        // close the loop, but integrate at most one copy of each parameter.
        bounds.0.1 = hi.min(lo + period);
        Some(Self { boundary, bounds })
    }

    pub(super) fn integrate<const AREA_ONLY: bool>(
        self,
        surface: &NurbsSurface,
        rule: IntegrationRule<'_>,
        sign: f64,
        scale: PatchScale,
    ) -> Result<FaceContribution, CheckError> {
        let ((lo, hi), v_range) = self.bounds;
        let (u0, u1) = surface.domain_u();
        let period = u1 - u0;
        let shift = ((lo - u0) / period).floor() * period;
        let seam = u1 + shift;
        let integrate_window = |a: f64, b: f64, shift: f64, flux| {
            let mut boundary = self.boundary.clone();
            for p in &mut boundary.points {
                *p = Point2::new(p.x() - shift, p.y());
            }
            integrate_parametric::<_, AREA_ONLY>(
                surface,
                (a, b),
                v_range,
                IntegrationRule { flux, ..rule },
                sign,
                &UvTrim::new(Some(&boundary), &[], &[], false),
                scale,
            )
        };
        // Each window is back in the knot domain. Quadrature must see the
        // actual knot spans on either side of the seam, since a NURBS
        // evaluator clamps an out-of-domain parameter.
        let first_flux = std::cell::Cell::new(None);
        let mut sum = integrate_window(
            (lo - shift).max(u0),
            (hi.min(seam) - shift).min(u1),
            shift,
            rule.flux.map(|_| &first_flux),
        )?;
        let mut total_flux = first_flux.get();
        if hi > seam {
            let second_flux = std::cell::Cell::new(None);
            add_contribution(
                &mut sum,
                &integrate_window(
                    u0,
                    (u0 + (hi - seam)).min(u1),
                    shift + period,
                    rule.flux.map(|_| &second_flux),
                )?,
            );
            total_flux = total_flux.zip(second_flux.get()).map(|(a, b)| a + b);
        }
        if let Some(flux) = total_flux {
            rule.record_flux(flux);
        }
        Ok(sum)
    }
}
