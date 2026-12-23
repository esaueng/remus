//! Exact moments of a cone face trimmed by fitted curves or ellipses on the
//! cone, by Green's theorem on its own boundary.
//!
//! The cone counterpart of [`super::cylinder_green`]. The general trimmed
//! path samples each trim edge into a polygon in `(u, v)` and integrates the
//! cells inside it, so a trim that is curved in `(u, v)` is chorded: a disc
//! wrapped onto a cone (`wrap_profile_on_cone`, whose rims are fitted NURBS
//! curves on two offset cones) read its volume 1.3e-4 low that way, and the
//! tip cut off a cone by a slanted plane 1.4e-6 high.
//!
//! Only faces with at least one trim that is curved there, a fitted NURBS
//! curve or an ellipse, take this path, and only for a moment (not area-only)
//! reading, the same policy the cylinder applies to fitted trims (see its
//! module docs): a reading that collects the vector area also gets the
//! certificate of its curved edges. A face trimmed only by lines and circles,
//! which run straight in `(u, v)`, keeps the sampled reading bit for bit. An
//! area-only request on such a face (`integrate_face_area`) is answered by
//! the moment reading, so it takes this path under the same guard;
//! `analytic_face_area` reduces these trims to the boundary on its own.
//!
//! On a cone `P(u, v) = A + v (cos a ρ(u) + sin a â)` the surface Jacobian
//! `∂P/∂u × ∂P/∂v` is `v` times a function of `u` and `P` is affine in `v`,
//! so every integrand the [`Accumulator`] sums is a polynomial of degree at
//! most four in `v` times a function of `u` (the second moments: `P³` times
//! the Jacobian). With `F(u, v) = ∫₀ᵛ f(u, s) ds`,
//! `∬_D f du dv = −∮_{∂D} F du` (Green, the boundary run counter-clockwise
//! in `(u, v)` about the outward normal, the kernel's wire convention).
//! `F` vanishes at the apex (`v = 0`), so a pointed face, whose `(u, v)`
//! domain runs down to the apex with no edge there, closes through it; `F`
//! is periodic in `u`, so a seam traversed both ways cancels. `F` takes
//! three Gauss points in `s` (exact for quintics), each edge composite
//! Gauss–Legendre on its own parameter.
//!
//! Each point of a curved trim is read on the cone at its own longitude: its angular
//! rate is `dP/dt · t̂(u) / ρ` with `ρ` its own distance from the axis, and
//! its `v` the cone's projection. A point further than [`NURBS_ON_SURFACE`]
//! of its radius (and [`NURBS_ON_SURFACE_ABS`]) off the cone, at or beyond
//! the apex (`v ≤ 0`, where the projection does not invert the chart), or
//! within [`APEX_CLEARANCE`] of the axis declines the path. Such an edge is
//! read span by span, an ellipse in equal shares, and again with every span
//! halved, and kept only where every term of the two readings agrees.

use remus_math::nurbs::surface::DerivativeScratch;
use remus_math::quadrature::gauss_legendre_points;
use remus_math::surfaces::ConicalSurface;
use remus_math::traits::ParametricSurface;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::Face;

use super::cylinder_green::{
    AXIAL_ORDER, EDGE_ORDER, EDGE_PIECES, EdgeMeasure, EdgeSpan, FittedEdges, GreenReading,
    NURBS_ON_SURFACE, NURBS_ON_SURFACE_ABS, finish, knot_pieces, pieces, readings_agree, velocity,
};
use super::{Accumulator, FaceContribution, IntegrationRule};
use crate::CheckError;

/// How close to the axis, relative to the face's length scale, a boundary
/// quadrature point may come before the face keeps the sampled path: near
/// the apex the angular rate is singular and the edge rule loses accuracy.
const APEX_CLEARANCE: f64 = 1e-6;

/// The share of a face's area its boundary's stored places must round by
/// before the sampled reading is any better.
const SLIVER: f64 = 1e-9;

/// The face's contribution and vector area by Green's theorem, with the
/// certificate of its curved edges.
///
/// `None` when the face has no trim that is curved in `(u, v)`
/// ([`is_curved`]), when the caller reads area only, when a boundary edge is
/// a hyperbola or parabola or has no stored domain, when a boundary point
/// leaves the cone or nears its apex, when a curved edge's two readings
/// disagree or measure something non-finite, or when the boundary does not
/// enclose positive area: the caller keeps its sampled path then.
///
/// On a sliver between ellipses a term of `sampled` stands in for the
/// boundary's own where the stored places round by more than the two differ
/// ([`keep_within`]).
pub(super) fn integrate<const AREA_ONLY: bool>(
    topo: &Topology,
    face: &Face,
    cone: &ConicalSurface,
    rule: &IntegrationRule<'_>,
    sign: f64,
    sampled: &FaceContribution,
) -> Result<Option<GreenReading>, CheckError> {
    // Curved trims only, and only for a moment reading (module docs).
    if AREA_ONLY {
        return Ok(None);
    }
    let wires: Vec<_> = std::iter::once(face.outer_wire())
        .chain(face.inner_wires().iter().copied())
        .collect();
    let (mut curved, mut fitted) = (false, false);
    let mut reach = 0.0_f64;
    let far = |p: Point3| p.0.iter().fold(0.0_f64, |most, x| most.max(x.abs()));
    let mut place = far(cone.apex());
    for &wire_id in &wires {
        for oriented in topo.wire(wire_id)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            curved |= is_curved(edge.curve());
            fitted |= matches!(edge.curve(), EdgeCurve::NurbsCurve(_));
            for vertex in [edge.start(), edge.end()] {
                let point = topo.vertex(vertex)?.point();
                reach = reach.max((point - cone.apex()).length());
                place = place.max(far(point));
            }
        }
    }
    if !(curved && reach.is_finite() && reach > 0.0) {
        return Ok(None);
    }
    let fresh = || Accumulator {
        moments: rule.moments,
        ..Accumulator::default()
    };
    let mut acc = fresh();
    let mut fitted_edges = FittedEdges::default();
    // Every term compared at its own dimension of this length: how far the
    // boundary reaches from the apex, plus how far the integration reference
    // lies from it.
    let length_scale = reach + (cone.apex() - rule.reference).length();
    let mut reading = Reading {
        cone,
        reference: rule.reference,
        axis_clearance: APEX_CLEARANCE * length_scale,
        base: 0.0,
    };
    if !fitted && let Some(base) = reading.base(topo, &wires)? {
        reading.base = base;
    }
    let mut length = 0.0;

    for wire_id in wires {
        for oriented in topo.wire(wire_id)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            let span = EdgeSpan {
                curve: edge.curve(),
                start: topo.vertex(edge.start())?.point(),
                end: topo.vertex(edge.end())?.point(),
            };
            let Ok((t0, t1)) = edge.strict_domain() else {
                return Ok(None);
            };
            let (lo, hi) = if t0 <= t1 { (t0, t1) } else { (t1, t0) };
            // A reversed use runs the domain backwards.
            let direction = if oriented.is_forward() == (t0 <= t1) {
                1.0
            } else {
                -1.0
            };
            if !is_curved(span.curve) {
                let intervals: Vec<_> = pieces(lo, hi, EDGE_PIECES).collect();
                let mut measure = EdgeMeasure::default();
                if !reading.edge::<AREA_ONLY>(&span, direction, &intervals, &mut acc, &mut measure)
                {
                    return Ok(None);
                }
                length += measure.length;
                continue;
            }
            // As on the cylinder: span by span, then every span halved, and
            // kept only where the two agree.
            let [coarse_pieces, fine_pieces] = [1, 2].map(|share| {
                if let EdgeCurve::NurbsCurve(nurbs) = span.curve {
                    knot_pieces(nurbs.knots(), lo, hi, share)
                } else {
                    pieces(lo, hi, share * EDGE_PIECES).collect()
                }
            });
            // Every term, even for a volume-only rule: the edge is kept on
            // the same agreement whatever the request, so a volume-only
            // reading takes the path the full one takes, bit for bit.
            let (mut coarse, mut fine) = (Accumulator::default(), Accumulator::default());
            let (mut coarse_measure, mut fine_measure) =
                (EdgeMeasure::default(), EdgeMeasure::default());
            if !reading.edge::<AREA_ONLY>(
                &span,
                direction,
                &coarse_pieces,
                &mut coarse,
                &mut coarse_measure,
            ) || !reading.edge::<AREA_ONLY>(
                &span,
                direction,
                &fine_pieces,
                &mut fine,
                &mut fine_measure,
            ) {
                return Ok(None);
            }
            if !readings_agree(&coarse, &fine, length_scale) {
                return Ok(None);
            }
            fitted_edges.add(
                (&coarse, coarse_measure),
                (&fine, fine_measure),
                span.end_reach(lo, hi, rule.reference),
            );
            length += fine_measure.length;
            acc.absorb(&fine);
        }
    }
    let mut reading = finish(acc, sign, &fitted_edges);
    // A strip of the boundary's length and as wide as its places round by. On
    // a sliver of a few tolerances far from the origin that is more than the
    // chords of its samples leave out, and there is nothing to better.
    let strip = f64::EPSILON * place * length;
    if !fitted
        && let Some(reading) = &mut reading
        && strip > SLIVER * reading.contribution.area
    {
        keep_within(&mut reading.contribution, sampled, strip, length_scale);
    }
    Ok(reading)
}

/// Put each of `sampled`'s terms in place of the boundary's where the two
/// differ by no more than a strip of area `strip`, within `reach` of the
/// reference, can add to it. Each term is told by itself: a low order may read
/// the area well and a moment badly.
fn keep_within(own: &mut FaceContribution, sampled: &FaceContribution, strip: f64, reach: f64) {
    for (own, sampled, power) in [
        (&mut own.area, sampled.area, 0),
        (&mut own.volume, sampled.volume, 1),
        (&mut own.centroid_x, sampled.centroid_x, 1),
        (&mut own.centroid_y, sampled.centroid_y, 1),
        (&mut own.centroid_z, sampled.centroid_z, 1),
        (&mut own.volume_moment_x, sampled.volume_moment_x, 2),
        (&mut own.volume_moment_y, sampled.volume_moment_y, 2),
        (&mut own.volume_moment_z, sampled.volume_moment_z, 2),
        (&mut own.volume_second_x, sampled.volume_second_x, 3),
        (&mut own.volume_second_y, sampled.volume_second_y, 3),
        (&mut own.volume_second_z, sampled.volume_second_z, 3),
        (&mut own.volume_product_xy, sampled.volume_product_xy, 3),
        (&mut own.volume_product_xz, sampled.volume_product_xz, 3),
        (&mut own.volume_product_yz, sampled.volume_product_yz, 3),
    ] {
        if (*own - sampled).abs() <= strip * reach.powi(power) {
            *own = sampled;
        }
    }
}

/// Whether a trim on a cone runs curved in its `(u, v)`, where the sampled
/// path reads it by chords. A ruling and a circle about the axis run straight.
pub(super) const fn is_curved(curve: &EdgeCurve) -> bool {
    matches!(curve, EdgeCurve::NurbsCurve(_) | EdgeCurve::Ellipse(_))
}

/// What every edge of one face is read against.
struct Reading<'a> {
    cone: &'a ConicalSurface,
    reference: Point3,
    axis_clearance: f64,
    /// The `v` every column starts at, `F(u, v) = ∫_base^v f(u, s) ds`.
    base: f64,
}

/// A boundary point as the cone reads it.
struct Foot {
    u: f64,
    v: f64,
    /// How far reading it at its own height moves it.
    off: f64,
    du_dt: f64,
    /// The speeds of the stored point and of its foot.
    speeds: (f64, f64),
}

impl Reading<'_> {
    /// The least `v` of the boundary, where columns may start there instead of
    /// at the apex: on a face that neither closes round the axis nor comes to
    /// the apex the line they start on changes nothing but the rounding. Two
    /// rims that all but meet are each far larger than what lies between them.
    fn base(
        &self,
        topo: &Topology,
        wires: &[remus_topology::wire::WireId],
    ) -> Result<Option<f64>, CheckError> {
        let (mut least, mut turn) = (f64::INFINITY, 0.0);
        for &wire in wires {
            for oriented in topo.wire(wire)?.edges() {
                let edge = topo.edge(oriented.edge())?;
                let [start, end] = [topo.vertex(edge.start())?, topo.vertex(edge.end())?];
                let at_apex = [start, end].iter().any(|vertex| {
                    let reach = (vertex.point() - self.cone.apex()).length();
                    reach <= self.axis_clearance + vertex.tolerance()
                });
                let Ok((from, to)) = edge.strict_domain() else {
                    return Ok(None);
                };
                if at_apex {
                    return Ok(None);
                }
                let span = EdgeSpan {
                    curve: edge.curve(),
                    start: start.point(),
                    end: end.point(),
                };
                let way = if oriented.is_forward() { 1.0 } else { -1.0 };
                for (p0, p1) in pieces(from, to, EDGE_PIECES) {
                    let half = (p1 - p0) / 2.0;
                    for gp in gauss_legendre_points(EDGE_ORDER) {
                        let Some(foot) = self.foot(&span, half.mul_add(gp.x, p0 + half)) else {
                            return Ok(None);
                        };
                        least = least.min(foot.v);
                        turn += way * gp.w * half * foot.du_dt;
                    }
                }
            }
        }
        Ok((turn.abs() < 1.0 && least.is_finite()).then_some(least))
    }

    /// The point of `span` at `t` on the cone. `None` when the edge is not a
    /// curve this path reads, or the point lies off the cone, at or beyond its
    /// apex, or too near its axis.
    fn foot(&self, span: &EdgeSpan<'_>, t: f64) -> Option<Foot> {
        let cone = self.cone;
        let axis = cone.axis();
        let (sin_a, cos_a) = cone.half_angle().sin_cos();
        let curved = is_curved(span.curve);
        let point = span.curve.evaluate_with_endpoints(t, span.start, span.end);
        let dp_dt = velocity(span.curve, t, span.start, span.end)?;
        let offset = point - cone.apex();
        let height = offset.dot(axis);
        let rho = (offset - axis * height).length();
        if rho.partial_cmp(&self.axis_clearance) != Some(std::cmp::Ordering::Greater) {
            return None;
        }
        let (u, v) = cone.project_point(point);
        if v.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
            return None;
        }
        // Distance from the generator through the point's own meridian.
        let off = if curved {
            (rho * sin_a - height * cos_a).abs()
        } else {
            0.0
        };
        if off > (NURBS_ON_SURFACE * rho).max(NURBS_ON_SURFACE_ABS) {
            return None;
        }
        let (_, du_vec, dv_vec) = cone.point_and_partials(u, v);
        // ∂P/∂u has the chart radius `v cos a` as its length; a point at its
        // own radius ρ moves in u at that radius over ρ times the plain
        // quotient. Straight trims keep the plain quotient.
        let rate_scale = if curved { du_vec.length() / rho } else { 1.0 };
        let du_dt = rate_scale * dp_dt.dot(du_vec) / du_vec.dot(du_vec);
        // The point is read at its own height (`v = h / sin a`, see
        // `ConicalSurface::project_point`), which moves it radially by
        // `off / sin a`, and at that height's rate.
        let dv_dt = dp_dt.dot(axis) / sin_a;
        Some(Foot {
            u,
            v,
            off: off / sin_a,
            du_dt,
            speeds: (dp_dt.length(), (du_vec * du_dt + dv_vec * dv_dt).length()),
        })
    }

    /// Add `−∮ F du` along `span` over `intervals` (run in `direction`), one
    /// Gauss–Legendre rule per interval, and what its points read of the edge
    /// to `measure`. `false` where [`Self::foot`] reads none of them.
    fn edge<const AREA_ONLY: bool>(
        &self,
        span: &EdgeSpan<'_>,
        direction: f64,
        intervals: &[(f64, f64)],
        acc: &mut Accumulator,
        measure: &mut EdgeMeasure,
    ) -> bool {
        let mut scratch = DerivativeScratch::new();
        let edge_points = gauss_legendre_points(EDGE_ORDER);
        let axial_points = gauss_legendre_points(AXIAL_ORDER);
        let cone = self.cone;
        for &(p0, p1) in intervals {
            let half = (p1 - p0) / 2.0;
            let mid = p0 + half;
            for gp in edge_points {
                let Some(foot) = self.foot(span, half.mul_add(gp.x, mid)) else {
                    return false;
                };
                measure.add(gp.w * half, foot.off, foot.speeds.0, foot.speeds.1);
                // −∮ F du, F(u, v) = (v − b) ∫₀¹ f(u, b + (v − b) s) ds.
                let column = foot.v - self.base;
                let line_weight = -(direction * gp.w * half) * foot.du_dt * column;
                for sp in axial_points {
                    let s = 0.5 * (sp.x + 1.0);
                    acc.add::<_, AREA_ONLY>(
                        cone,
                        foot.u,
                        self.base + column * s,
                        line_weight * 0.5 * sp.w,
                        self.reference,
                        &mut scratch,
                    );
                }
            }
        }
        true
    }
}
