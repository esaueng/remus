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
//! On a face that neither winds round the axis nor comes to the apex, `F`
//! may start on any line `v₀(u)` instead, as what it starts with is then a
//! function of `u` alone and cancels round the boundary. A face between
//! ellipses starts it on the plane of one of its trims, the one that keeps
//! the longest column shortest ([`Reading::base`]): from the apex, from the
//! lowest corner of a band that leans, or from the slanted end of a window
//! in it, columns far longer than a thin band is wide would leave its
//! moments to what their rounding does not cancel. The small gaps between the
//! ends of neighbouring edges are closed as well ([`Reading::bridge`]), so a
//! frame, little more than a window's edge, is read as well as a band. Where
//! the columns do start at the apex and reach too far ([`LONGEST_COLUMN`])
//! the face keeps the sampled path.
//!
//! Each point of a curved trim is read on the cone at its own longitude: its angular
//! rate is `dP/dt · t̂(u) / ρ` with `ρ` its own distance from the axis, and
//! its `v` the cone's projection. A point further than [`NURBS_ON_SURFACE`]
//! of its radius (and [`NURBS_ON_SURFACE_ABS`]) off the cone, at or beyond
//! the apex (`v ≤ 0`, where the projection does not invert the chart), or
//! within [`APEX_CLEARANCE`] of the axis declines the path. Such an edge is
//! read span by span, an ellipse in equal shares, and again with every span
//! halved, and kept only where every term of the two readings agrees.

use remus_math::compact_sort::CompactSort;
use remus_math::nurbs::surface::DerivativeScratch;
use remus_math::quadrature::gauss_legendre_points;
use remus_math::surfaces::ConicalSurface;
use remus_math::traits::ParametricSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::Face;

use super::cylinder_green::{
    AXIAL_ORDER, EDGE_ORDER, EDGE_PIECES, EdgeMeasure, EdgeSpan, FittedEdges, GreenReading,
    NURBS_ON_SURFACE, NURBS_ON_SURFACE_ABS, finish, knot_pieces, pieces, readings_agree, velocity,
};
use super::{Accumulator, IntegrationRule};
use crate::CheckError;

/// How close to the axis, relative to the face's length scale, a boundary
/// quadrature point may come before the face keeps the sampled path: near
/// the apex the angular rate is singular and the edge rule loses accuracy.
const APEX_CLEARANCE: f64 = 1e-6;

/// The longest column of an elliptic face whose columns start at the apex,
/// against the face's own thickness. What the ends of the edges round by grows
/// with the fourth power of it in a second moment.
const LONGEST_COLUMN: f64 = 16.0;

/// The most trims' planes tried for the columns to start on.
const MOST_PLANES: usize = 8;

/// The face's contribution and vector area by Green's theorem, with the
/// certificate of its curved edges.
///
/// `None` when the face has no trim that is curved in `(u, v)`
/// ([`is_curved`]), when the caller reads area only, when a boundary edge is
/// a hyperbola or parabola or has no stored domain, when a boundary point
/// leaves the cone or nears its apex, when a curved edge's two readings
/// disagree or measure something non-finite, or when the boundary does not
/// enclose positive area: the caller keeps its sampled path then.
pub(super) fn integrate<const AREA_ONLY: bool>(
    topo: &Topology,
    face: &Face,
    cone: &ConicalSurface,
    rule: &IntegrationRule<'_>,
    sign: f64,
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
    for &wire_id in &wires {
        for oriented in topo.wire(wire_id)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            curved |= is_curved(edge.curve());
            fitted |= matches!(edge.curve(), EdgeCurve::NurbsCurve(_));
            for vertex in [edge.start(), edge.end()] {
                let point = topo.vertex(vertex)?.point();
                reach = reach.max((point - cone.apex()).length());
            }
        }
    }
    if !(curved && reach.is_finite() && reach > 0.0) {
        return Ok(None);
    }
    let mut acc = Sum::default();
    let mut fitted_edges = FittedEdges::default();
    // Every term compared at its own dimension of this length: how far the
    // boundary reaches from the apex, plus how far the integration reference
    // lies from it.
    let length_scale = reach + (cone.apex() - rule.reference).length();
    let mut reading = Reading {
        cone,
        reference: rule.reference,
        axis_clearance: APEX_CLEARANCE * length_scale,
        base: None,
    };
    if !fitted {
        reading.base = reading.base(topo, &wires)?;
    }
    let mut columns = Columns::default();

    for wire_id in wires {
        let mut ends = Vec::new();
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
            if reading.base.is_some() {
                let way = if direction > 0.0 { [lo, hi] } else { [hi, lo] };
                let [Some(from), Some(to)] = way.map(|t| reading.foot(&span, t)) else {
                    return Ok(None);
                };
                ends.push([from, to]);
            }
            if !is_curved(span.curve) {
                let intervals: Vec<_> = pieces(lo, hi, EDGE_PIECES).collect();
                let mut measure = EdgeMeasure::default();
                let Some(more) =
                    reading.edge::<AREA_ONLY>(&span, direction, &intervals, &mut acc, &mut measure)
                else {
                    return Ok(None);
                };
                columns.add(&more);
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
            let (mut coarse, mut fine) = (Sum::default(), Sum::default());
            let (mut coarse_measure, mut fine_measure) =
                (EdgeMeasure::default(), EdgeMeasure::default());
            let (Some(_), Some(more)) = (
                reading.edge::<AREA_ONLY>(
                    &span,
                    direction,
                    &coarse_pieces,
                    &mut coarse,
                    &mut coarse_measure,
                ),
                reading.edge::<AREA_ONLY>(
                    &span,
                    direction,
                    &fine_pieces,
                    &mut fine,
                    &mut fine_measure,
                ),
            ) else {
                return Ok(None);
            };
            columns.add(&more);
            let (coarse, fine) = (coarse.total(), fine.total());
            if !readings_agree(&coarse, &fine, length_scale) {
                return Ok(None);
            }
            fitted_edges.add(
                (&coarse, coarse_measure),
                (&fine, fine_measure),
                span.end_reach(lo, hi, rule.reference),
            );
            acc.add(fine);
        }
        for (k, [_, to]) in ends.iter().enumerate() {
            let [from, _] = &ends[(k + 1) % ends.len()];
            reading.bridge::<AREA_ONLY>(to, from, &mut acc);
        }
    }
    let acc = Accumulator {
        moments: rule.moments,
        ..acc.total()
    };
    // From the apex, columns that reach far past a thin face take most of their
    // digits from each other, the higher moments' first.
    if !fitted
        && reading.base.is_none()
        && columns.longest * columns.swept > LONGEST_COLUMN * acc.area
    {
        return Ok(None);
    }
    Ok(finish(acc, sign, &fitted_edges))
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
    /// The section every column starts on, `F(u, v) = ∫_base^v f(u, s) ds`; the
    /// apex where there is none.
    base: Option<Base>,
}

/// Parts of a reading added up in pairs, then pairs of pairs. A long rim's
/// columns can come to hundreds of times the frame between it and a window, and
/// parts added one after another would each leave a rounding of that whole.
#[derive(Default)]
struct Sum {
    /// The sum of `2^k` parts at place `k`, where there is one.
    pairs: Vec<Option<Accumulator>>,
}

impl Sum {
    fn add(&mut self, mut part: Accumulator) {
        for place in &mut self.pairs {
            let Some(other) = place.take() else {
                *place = Some(part);
                return;
            };
            part.absorb(&other);
        }
        self.pairs.push(Some(part));
    }

    fn total(self) -> Accumulator {
        let mut total = Accumulator::default();
        for part in self.pairs.into_iter().flatten() {
            total.absorb(&part);
        }
        total
    }
}

/// What the columns under a boundary come to.
#[derive(Default)]
struct Columns {
    longest: f64,
    /// How far the boundary runs round the axis, either way.
    swept: f64,
}

impl Columns {
    fn add(&mut self, more: &Self) {
        self.longest = self.longest.max(more.longest);
        self.swept += more.swept;
    }
}

/// The section of the cone by the plane of one of its trims.
struct Base {
    normal: Vec3,
    /// How far the plane lies from the apex along `normal`.
    away: f64,
}

impl Base {
    /// The plane of a circle or an ellipse, seen from `apex`.
    fn of(curve: &EdgeCurve, apex: Point3) -> Option<Self> {
        let (normal, centre) = match curve {
            EdgeCurve::Circle(c) => (c.normal(), c.center()),
            EdgeCurve::Ellipse(e) => (e.normal(), e.center()),
            EdgeCurve::Line
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return None,
        };
        let away = normal.dot(centre - apex);
        Some(Self { normal, away })
    }

    /// Whether two trims lie in one plane, whichever way its normal points.
    fn is(&self, other: &Self) -> bool {
        [1.0, -1.0].iter().any(|&way| {
            (self.normal - other.normal * way).length() <= 0.0
                && way.mul_add(-other.away, self.away).abs() <= 0.0
        })
    }

    /// How far above the plane the point at `v` along a generator lies, on the
    /// generator itself: the plane cuts it where `n · w` for its direction `w`
    /// says. `None` where it does not, or behind the apex.
    fn column(&self, along: Vec3, v: f64) -> Option<f64> {
        let rate = self.normal.dot(along);
        let start = self.away / rate;
        (start > 0.0 && start.is_finite()).then(|| rate.mul_add(v, -self.away) / rate)
    }
}

/// A boundary point as the cone reads it.
struct Foot {
    u: f64,
    v: f64,
    /// The direction of its generator.
    along: Vec3,
    /// How far above the base it lies.
    column: f64,
    /// How far reading it at its own height moves it.
    off: f64,
    du_dt: f64,
    /// The speeds of the stored point and of its foot.
    speeds: (f64, f64),
}

impl Reading<'_> {
    /// Where columns may start on a section of the cone instead of at the apex:
    /// on a face that neither closes round the axis nor comes to the apex the
    /// line they start on changes nothing but the rounding. Two rims that all
    /// but meet are each far larger than what lies between them, so the columns
    /// start on the plane of a trim, the one that keeps the longest of them
    /// shortest: over a thin band that is a rim, never the slanted end of a
    /// window in it.
    fn base(
        &self,
        topo: &Topology,
        wires: &[remus_topology::wire::WireId],
    ) -> Result<Option<Base>, CheckError> {
        let mut planes: Vec<(Base, f64)> = Vec::new();
        let (mut feet, mut turn) = (Vec::new(), 0.0);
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
                let mut run = 0.0;
                for (p0, p1) in pieces(from, to, EDGE_PIECES) {
                    let half = (p1 - p0) / 2.0;
                    for gp in gauss_legendre_points(EDGE_ORDER) {
                        let Some(foot) = self.foot(&span, half.mul_add(gp.x, p0 + half)) else {
                            return Ok(None);
                        };
                        run += gp.w * half * foot.du_dt;
                        feet.push((foot.along, foot.v));
                    }
                }
                turn += if oriented.is_forward() { run } else { -run };
                if let Some(plane) = Base::of(edge.curve(), self.cone.apex()) {
                    match planes.iter_mut().find(|(known, _)| known.is(&plane)) {
                        Some((_, round)) => *round += run.abs(),
                        None => planes.push((plane, run.abs())),
                    }
                }
            }
        }
        if turn.abs() >= 1.0 {
            return Ok(None);
        }
        planes.compact_sort_by(|a, b| b.1.total_cmp(&a.1));
        planes.truncate(MOST_PLANES);
        let mut best: Option<(Base, f64)> = None;
        for (plane, _) in planes {
            let longest = feet.iter().try_fold(0.0_f64, |longest, &(along, v)| {
                Some(longest.max(plane.column(along, v)?.abs()))
            });
            if let Some(longest) = longest
                && best.as_ref().is_none_or(|(_, least)| longest < *least)
            {
                best = Some((plane, longest));
            }
        }
        Ok(best.map(|(plane, _)| plane))
    }

    /// The point of `span` at `t`, seen from the apex. A line or a conic is laid
    /// out from there: the places it would round to far from the origin are
    /// much of the width of a sliver.
    fn offset_from_apex(&self, span: &EdgeSpan<'_>, t: f64) -> Vec3 {
        let apex = self.cone.apex();
        let (sin, cos) = t.sin_cos();
        match span.curve {
            EdgeCurve::Line => (span.start - apex) + (span.end - span.start) * t,
            EdgeCurve::Circle(c) => {
                let round = c.u_axis() * cos + c.v_axis() * sin;
                (c.center() - apex) + round * c.radius()
            }
            EdgeCurve::Ellipse(e) => {
                let long = e.u_axis() * (e.semi_major() * cos);
                (e.center() - apex) + long + e.v_axis() * (e.semi_minor() * sin)
            }
            curve => curve.evaluate_with_endpoints(t, span.start, span.end) - apex,
        }
    }

    /// The point of `span` at `t` on the cone. `None` when the edge is not a
    /// curve this path reads, or the point lies off the cone, at or beyond its
    /// apex, or too near its axis.
    fn foot(&self, span: &EdgeSpan<'_>, t: f64) -> Option<Foot> {
        let cone = self.cone;
        let axis = cone.axis();
        let (sin_a, cos_a) = cone.half_angle().sin_cos();
        let curved = is_curved(span.curve);
        let offset = self.offset_from_apex(span, t);
        let dp_dt = velocity(span.curve, t, span.start, span.end)?;
        let height = offset.dot(axis);
        let rho = (offset - axis * height).length();
        if rho.partial_cmp(&self.axis_clearance) != Some(std::cmp::Ordering::Greater) {
            return None;
        }
        // The cone's own projection, with the height still at its full accuracy.
        let (u, _) = cone.project_point(cone.apex() + offset);
        let v = height / sin_a;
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
        let along = (offset - axis * height) * (cos_a / rho) + axis * sin_a;
        let column = match &self.base {
            Some(base) => base.column(along, v)?,
            None => v,
        };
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
            along,
            column,
            off: off / sin_a,
            du_dt,
            speeds: (dp_dt.length(), (du_vec * du_dt + dv_vec * dv_dt).length()),
        })
    }

    /// Add `−∫ F du` over the gap from where one edge ends to where the next
    /// begins. Places round, and each edge's own way, so the two are a little
    /// apart; round a loop left open there, a column would count by its whole
    /// length, however far below the face it starts.
    fn bridge<const AREA_ONLY: bool>(&self, from: &Foot, to: &Foot, acc: &mut Sum) {
        use std::f64::consts::{PI, TAU};
        let gap = (to.u - from.u + PI).rem_euclid(TAU) - PI;
        let column = 0.5 * (from.column + to.column);
        let v = 0.5 * (from.v + to.v);
        let mut scratch = DerivativeScratch::new();
        let mut part = Accumulator::default();
        for sp in gauss_legendre_points(AXIAL_ORDER) {
            part.add::<_, AREA_ONLY>(
                self.cone,
                0.5f64.mul_add(gap, from.u),
                column.mul_add(0.5 * (sp.x + 1.0) - 1.0, v),
                -gap * column * 0.5 * sp.w,
                self.reference,
                &mut scratch,
            );
        }
        acc.add(part);
    }

    /// Add `−∮ F du` along `span` over `intervals` (run in `direction`), one
    /// Gauss–Legendre rule per interval, and what its points read of the edge
    /// to `measure`. `None` where [`Self::foot`] does not read one of them.
    fn edge<const AREA_ONLY: bool>(
        &self,
        span: &EdgeSpan<'_>,
        direction: f64,
        intervals: &[(f64, f64)],
        acc: &mut Sum,
        measure: &mut EdgeMeasure,
    ) -> Option<Columns> {
        let mut scratch = DerivativeScratch::new();
        let edge_points = gauss_legendre_points(EDGE_ORDER);
        let axial_points = gauss_legendre_points(AXIAL_ORDER);
        let cone = self.cone;
        let cos_a = cone.half_angle().cos();
        let mut columns = Columns::default();
        for &(p0, p1) in intervals {
            let half = (p1 - p0) / 2.0;
            let mid = p0 + half;
            let mut part = Accumulator::default();
            for gp in edge_points {
                let foot = self.foot(span, half.mul_add(gp.x, mid))?;
                measure.add(gp.w * half, foot.off, foot.speeds.0, foot.speeds.1);
                // −∮ F du, F(u, v) = (v − b) ∫₀¹ f(u, b + (v − b) s) ds.
                let Foot { v, column, .. } = foot;
                let line_weight = -(direction * gp.w * half) * foot.du_dt * column;
                columns.add(&Columns {
                    longest: column.abs(),
                    swept: (gp.w * half * foot.du_dt * v * cos_a).abs(),
                });
                for sp in axial_points {
                    let s = 0.5 * (sp.x + 1.0);
                    part.add::<_, AREA_ONLY>(
                        cone,
                        foot.u,
                        column.mul_add(s - 1.0, v),
                        line_weight * 0.5 * sp.w,
                        self.reference,
                        &mut scratch,
                    );
                }
            }
            acc.add(part);
        }
        Some(columns)
    }
}
