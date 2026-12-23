// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Constraint types with analytic residuals and Jacobians.

use std::collections::HashMap;

use super::entity::{ArcId, CircleId, EllipseId, Handle, LineId, ParamRef, PointData, PointId};

/// Internal storage for a constraint.
#[derive(Debug, Clone)]
pub struct ConstraintEntry {
    /// The constraint.
    pub constraint: Constraint,
}

/// Handle to a constraint in the GCS.
pub type ConstraintId = Handle<ConstraintEntry>;

/// A geometric constraint in the GCS.
///
/// Each variant knows how to compute its residual(s) and analytic
/// Jacobian entries. Constraints reference entities by handle, so they
/// are validated at add-time and invalidated if an entity is removed.
#[derive(Debug, Clone)]
pub enum Constraint {
    /// Two points must coincide. Produces 2 residuals: `[p1.x - p2.x, p1.y - p2.y]`.
    Coincident(PointId, PointId),

    /// Distance between two points must equal `d`. Produces 1 residual
    /// using the squared form: `dx² + dy² - d²`, normalized by `max(1, 2d)`.
    Distance(PointId, PointId, f64),

    /// Signed distance from a point to a line must equal `d`. Produces 1 residual.
    /// When `d = 0`, this is "point on line".
    PointLineDistance(PointId, LineId, f64),

    /// Fix the X coordinate of a point. Produces 1 residual: `p.x - value`.
    FixX(PointId, f64),

    /// Fix the Y coordinate of a point. Produces 1 residual: `p.y - value`.
    FixY(PointId, f64),

    /// A line must be horizontal. Produces 1 residual: `p2.y - p1.y`.
    Horizontal(LineId),

    /// A line must be vertical. Produces 1 residual: `p2.x - p1.x`.
    Vertical(LineId),

    /// Angle between two lines. Uses the cross-cos form to avoid atan2
    /// discontinuities: `cross·cos(θ) - dot·sin(θ)`.
    Angle(LineId, LineId, f64),

    /// Two lines must be perpendicular. Produces 1 residual: `dot(d1, d2)`.
    Perpendicular(LineId, LineId),

    /// Two lines must be parallel. Produces one angular residual modulo π.
    Parallel(LineId, LineId),

    /// Point must lie on a circle. Produces 1 residual: `dist(pt, center) - radius`.
    PointOnCircle(PointId, CircleId),

    /// Point must lie on an arc's circle. Produces 1 residual:
    /// `dist(pt, center) - dist(start, center)`.
    PointOnArc(PointId, ArcId),

    /// A line must be tangent to an arc at a shared point.
    /// Produces 1 residual: `cross(line_dir, arc_tangent)` at the shared point.
    TangentLineArc(LineId, ArcId, PointId),

    /// Two arcs must be tangent at a shared point.
    /// Produces 1 residual: `cross(tangent1, tangent2)` at the shared point.
    TangentArcArc(ArcId, ArcId, PointId),

    /// Two arcs must have equal radius. Produces 1 residual:
    /// `dist(c1, s1) - dist(c2, s2)`.
    EqualRadiusArcArc(ArcId, ArcId),

    /// Arc and circle must have equal radius. Produces 1 residual:
    /// `dist(center_arc, start_arc) - circle_radius`.
    EqualRadiusArcCircle(ArcId, CircleId),

    /// Arc length must equal a target value. Produces 1 residual:
    /// `r * theta - target` where `r = dist(center, start)` and
    /// `theta = |atan2(cross, dot)|` of start/end vectors from center.
    ArcLength(ArcId, f64),

    /// Two arcs must be concentric. Produces 2 residuals: `[c1.x - c2.x, c1.y - c2.y]`.
    ConcentricArcArc(ArcId, ArcId),

    /// Arc and circle must be concentric. Produces 2 residuals:
    /// `[c_arc.x - c_circ.x, c_arc.y - c_circ.y]`.
    ConcentricArcCircle(ArcId, CircleId),

    /// A circle's radius must equal a target value. Produces 1 residual:
    /// `radius - target`.
    ///
    /// Radius is the kernel unit; callers working in diameter convert at
    /// their boundary.
    CircleRadius(CircleId, f64),

    /// Two circles must have equal radii. Produces 1 residual: `r1 - r2`.
    EqualRadiusCircleCircle(CircleId, CircleId),

    /// Two lines must have equal length. Produces 1 residual:
    /// `len1 - len2`.
    ///
    /// The residual is a length, so it shares the solver tolerance's units.
    /// A line whose endpoints coincide has an undefined length gradient; that
    /// line's contribution to the Jacobian is dropped rather than producing
    /// NaN.
    EqualLength(LineId, LineId),

    /// A point must lie at the midpoint of a line. Produces 2 residuals:
    /// `[p.x - (a.x + b.x)/2, p.y - (a.y + b.y)/2]`.
    ///
    /// Both residuals are linear in the parameters, so the Jacobian is exact
    /// and constant.
    Midpoint(PointId, LineId),

    /// Two points must be symmetric about an axis line. Produces 2 residuals,
    /// both normalized by the axis length so they carry length units:
    ///
    /// 1. `cross(axis_dir, midpoint - axis_p1) / |axis_dir|` — the midpoint of
    ///    the two points lies *on* the axis.
    /// 2. `dot(axis_dir, p2 - p1) / |axis_dir|` — the segment joining them is
    ///    *perpendicular* to the axis.
    ///
    /// Together these two conditions are exactly mirror symmetry: they pin the
    /// reflection of `p1` across the axis to `p2` with no residual freedom, and
    /// both are rational functions with closed-form derivatives.
    ///
    /// A degenerate axis (both defining points coincident) has no well-defined
    /// direction; the constraint reports zero residual and zero gradient rather
    /// than dividing by zero, matching [`Constraint::PointLineDistance`].
    Symmetric(PointId, PointId, LineId),

    /// A line must be tangent to a circle. Produces 1 residual:
    /// `|cross(line_dir, center - p1)| / |line_dir| - radius`.
    ///
    /// Point-free, unlike the arc tangencies: the unsigned point-line
    /// distance keeps the circle on whichever side of the line it starts,
    /// so no shared contact-point entity is needed.
    ///
    /// A degenerate line (endpoints coincident) has no direction; the
    /// residual is then `-radius` and the gradient is dropped, matching
    /// [`Constraint::PointLineDistance`].
    TangentLineCircle(LineId, CircleId),

    /// Two points must be symmetric about a center point. Produces 2
    /// residuals: `[(x1 + x2)/2 - cx, (y1 + y2)/2 - cy]`.
    ///
    /// Both residuals are linear in the parameters, so the Jacobian is
    /// exact and constant, like [`Constraint::Midpoint`].
    SymmetricAboutPoint(PointId, PointId, PointId),

    /// Point must lie on a full ellipse. Produces 1 residual from the
    /// normalized implicit form: `(u/a)² + (v/b)² - 1`, where `(u, v)` is
    /// the point in the ellipse frame (center translated, rotated by
    /// `-phi`).
    ///
    /// The residual is dimensionless, so the solver tolerance applies
    /// directly (unlike length- or area-scaled forms). The `phi` column of
    /// the Jacobian scales with `2·u·v·(1/a² - 1/b²)` and vanishes for
    /// near-circles — the documented orientation indeterminacy, not a bug.
    PointOnEllipse(PointId, EllipseId),

    /// Two ellipses must share their center. Produces 2 residuals:
    /// `[c1.x - c2.x, c1.y - c2.y]`. Axes and orientation are untouched;
    /// use [`Constraint::EqualEllipseRadii`] and [`Constraint::EllipseAngle`]
    /// to tie those.
    ConcentricEllipseEllipse(EllipseId, EllipseId),

    /// An ellipse and a circle must share their center. Produces 2
    /// residuals: `[ce.x - cc.x, ce.y - cc.y]`. The circle radius is never
    /// read, so a radius constraint on the same circle stays an independent
    /// component — mirroring [`Constraint::ConcentricArcCircle`].
    ConcentricEllipseCircle(EllipseId, CircleId),

    /// An ellipse and an arc must share their center. Produces 2 residuals:
    /// `[ce.x - ca.x, ce.y - ca.y]`.
    ConcentricEllipseArc(EllipseId, ArcId),

    /// A line must be tangent to an ellipse at a specified contact point.
    /// Produces 1 residual: `dot(line_dir, ellipse_gradient)` at the
    /// contact point, where the gradient is that of the implicit form
    /// `(u/a)² + (v/b)² - 1` mapped back to world coordinates.
    ///
    /// Contact contract (mirrors [`Constraint::TangentLineArc`]): this
    /// residual enforces tangency direction only. The caller composes it
    /// with [`Constraint::PointOnEllipse`] on the same contact point to pin
    /// the contact onto the curve, and with a point-on-line condition to pin
    /// it onto the line. Without those, the contact point is free to drift
    /// along the tangent.
    TangentLineEllipse(LineId, EllipseId, PointId),

    /// An ellipse's `a` semiaxis must equal a target value. Produces 1
    /// residual: `a - target`. The target must be finite and positive.
    EllipseAxisA(EllipseId, f64),

    /// An ellipse's `b` semiaxis must equal a target value. Produces 1
    /// residual: `b - target`. The target must be finite and positive.
    EllipseAxisB(EllipseId, f64),

    /// An ellipse's orientation must equal a target angle. Produces 1
    /// residual: `sin(phi - target)`, with `target` in radians.
    ///
    /// The sine form respects the π-periodicity of an undirected axis:
    /// targets differing by `k·π` describe the same constraint (their
    /// residuals differ only by sign). Near a solution the residual reads as
    /// the signed angular error in radians. At or near the equal-axis limit
    /// the angle is geometrically indeterminate (see
    /// [`super::entity::EllipseData`]); this
    /// constraint still solves parametrically there.
    EllipseAngle(EllipseId, f64),

    /// Two ellipses must have equal semiaxes. Produces 2 residuals:
    /// `[a1 - a2, b1 - b2]`. Orientation is untouched.
    EqualEllipseRadii(EllipseId, EllipseId),
}

/// Entity data snapshot used during residual/Jacobian evaluation.
/// Avoids borrowing the GcsSystem during computation.
///
/// Uses `HashMap` for O(1) point and line lookups instead of linear search.
#[derive(Debug)]
pub struct EntitySnapshot {
    /// Point positions keyed by handle.
    pub points: HashMap<PointId, (f64, f64)>,
    /// Line endpoint pairs keyed by handle.
    pub lines: HashMap<LineId, (PointId, PointId)>,
    /// Circle definitions keyed by handle: `(center_id, radius)`.
    pub circles: HashMap<CircleId, (PointId, f64)>,
    /// Arc definitions keyed by handle: `(center, start, end)`.
    pub arcs: HashMap<ArcId, (PointId, PointId, PointId)>,
    /// Ellipse definitions keyed by handle: `(center_id, a, b, phi)`.
    pub ellipses: HashMap<EllipseId, (PointId, f64, f64, f64)>,
}

impl EntitySnapshot {
    /// Look up a point's (x, y) by handle.
    ///
    /// Returns `(NaN, NaN)` for stale/missing handles. NaN propagates
    /// through residual and Jacobian arithmetic, causing the solver to
    /// detect non-convergence rather than silently using wrong values.
    // Out of line: the residual and Jacobian matches inline it at every use.
    #[inline(never)]
    fn point(&self, id: PointId) -> (f64, f64) {
        self.points
            .get(&id)
            .copied()
            .unwrap_or((f64::NAN, f64::NAN))
    }

    /// Look up a line's endpoint IDs.
    ///
    /// Returns dummy IDs for stale handles. When those IDs are subsequently
    /// looked up via [`Self::point`], NaN is returned, poisoning downstream
    /// arithmetic.
    // Out of line: the residual and Jacobian matches inline it at every use.
    #[inline(never)]
    fn line(&self, id: LineId) -> (PointId, PointId) {
        self.lines.get(&id).copied().unwrap_or_else(|| {
            let dummy = PointId::dummy();
            (dummy, dummy)
        })
    }

    /// Look up a circle's `(center_id, radius)`.
    ///
    /// Returns a dummy center ID and NaN radius for stale handles.
    // Out of line: the residual and Jacobian matches inline it at every use.
    #[inline(never)]
    fn circle(&self, id: CircleId) -> (PointId, f64) {
        self.circles
            .get(&id)
            .copied()
            .unwrap_or_else(|| (PointId::dummy(), f64::NAN))
    }

    /// Look up an arc's `(center_id, start_id, end_id)`.
    ///
    /// Returns dummy IDs for stale handles.
    // Out of line: the residual and Jacobian matches inline it at every use.
    #[inline(never)]
    fn arc(&self, id: ArcId) -> (PointId, PointId, PointId) {
        self.arcs.get(&id).copied().unwrap_or_else(|| {
            let dummy = PointId::dummy();
            (dummy, dummy, dummy)
        })
    }

    /// Look up an ellipse's `(center_id, a, b, phi)`.
    ///
    /// Returns a dummy center ID and NaN axes/angle for stale handles, so
    /// downstream arithmetic poisons to NaN exactly like the other lookups.
    // Out of line: the residual and Jacobian matches inline it at every use.
    #[inline(never)]
    fn ellipse(&self, id: EllipseId) -> (PointId, f64, f64, f64) {
        self.ellipses
            .get(&id)
            .copied()
            .unwrap_or_else(|| (PointId::dummy(), f64::NAN, f64::NAN, f64::NAN))
    }
}

impl Handle<PointData> {
    /// Create a dummy handle for unreachable fallback paths.
    ///
    /// Looking up a dummy handle in [`EntitySnapshot::point`] returns NaN,
    /// which propagates through the solver to signal an error.
    fn dummy() -> Self {
        Self {
            index: u32::MAX,
            generation: u32::MAX,
            _marker: std::marker::PhantomData,
        }
    }
}

/// Number of residual equations a constraint produces.
pub const fn residual_count(c: &Constraint) -> usize {
    match c {
        Constraint::Coincident(_, _)
        | Constraint::ConcentricArcArc(_, _)
        | Constraint::ConcentricArcCircle(_, _)
        | Constraint::ConcentricEllipseEllipse(_, _)
        | Constraint::ConcentricEllipseCircle(_, _)
        | Constraint::ConcentricEllipseArc(_, _)
        | Constraint::EqualEllipseRadii(_, _)
        | Constraint::Midpoint(_, _)
        | Constraint::Symmetric(_, _, _)
        | Constraint::SymmetricAboutPoint(_, _, _) => 2,
        Constraint::Distance(_, _, _)
        | Constraint::PointLineDistance(_, _, _)
        | Constraint::FixX(_, _)
        | Constraint::FixY(_, _)
        | Constraint::Horizontal(_)
        | Constraint::Vertical(_)
        | Constraint::Angle(_, _, _)
        | Constraint::Perpendicular(_, _)
        | Constraint::Parallel(_, _)
        | Constraint::PointOnCircle(_, _)
        | Constraint::PointOnArc(_, _)
        | Constraint::TangentLineArc(_, _, _)
        | Constraint::TangentArcArc(_, _, _)
        | Constraint::EqualRadiusArcArc(_, _)
        | Constraint::EqualRadiusArcCircle(_, _)
        | Constraint::ArcLength(_, _)
        | Constraint::CircleRadius(_, _)
        | Constraint::EqualRadiusCircleCircle(_, _)
        | Constraint::EqualLength(_, _)
        | Constraint::PointOnEllipse(_, _)
        | Constraint::TangentLineEllipse(_, _, _)
        | Constraint::EllipseAxisA(_, _)
        | Constraint::EllipseAxisB(_, _)
        | Constraint::EllipseAngle(_, _)
        | Constraint::TangentLineCircle(_, _) => 1,
    }
}

/// Ellipse frame read through a snapshot: center, semiaxes, and orientation.
///
/// Returns `(cx, cy, a, b, cos_phi, sin_phi)`. A stale center handle reads
/// as `(NaN, NaN)` and stale axes as NaN through [`EntitySnapshot::ellipse`];
/// callers fail those closed with an explicit NaN residual rather than
/// evaluating against garbage.
fn ellipse_frame(snap: &EntitySnapshot, id: EllipseId) -> (f64, f64, f64, f64, f64, f64) {
    let (center_id, a, b, phi) = snap.ellipse(id);
    let (cx, cy) = snap.point(center_id);
    let (sin_phi, cos_phi) = phi.sin_cos();
    (cx, cy, a, b, cos_phi, sin_phi)
}

/// Whether finite ellipse axes are usable in the implicit form.
///
/// Only finite magnitudes at or above `1e-300` qualify. Non-finite axes are
/// never "usable" either, but they must take the NaN-poisoning path, not the
/// degenerate path — hence the explicit finiteness check at each call site.
/// Magnitudes below the threshold (including transient non-positive values
/// mid-solve) take the documented degenerate contract: zero residual with
/// zero gradient, matching a degenerate line axis.
pub fn ellipse_axes_usable(a: f64, b: f64) -> bool {
    a.is_finite() && b.is_finite() && a.abs() >= 1e-300 && b.abs() >= 1e-300
}

/// Length and unit direction of a line, read through a snapshot.
///
/// Returns `(len, ux, uy)`. For a line whose endpoints coincide the direction
/// is undefined; `len` is then zero (or subnormal) and the unit components are
/// reported as zero so callers can drop the gradient contribution instead of
/// dividing by zero. Callers must test `len` rather than comparing floats.
fn line_len_dir(snap: &EntitySnapshot, id: LineId) -> (f64, f64, f64) {
    let (p1, p2) = snap.line(id);
    let (x1, y1) = snap.point(p1);
    let (x2, y2) = snap.point(p2);
    let dx = x2 - x1;
    let dy = y2 - y1;
    let len = dx.hypot(dy);
    if len < 1e-300 {
        (len, 0.0, 0.0)
    } else {
        (len, dx / len, dy / len)
    }
}

/// Compute residuals for a constraint, appending to `out`.
pub fn eval_residuals(c: &Constraint, snap: &EntitySnapshot, out: &mut Vec<f64>) {
    match c {
        Constraint::Coincident(p1, p2) => {
            let (x1, y1) = snap.point(*p1);
            let (x2, y2) = snap.point(*p2);
            out.push(x1 - x2);
            out.push(y1 - y2);
        }
        Constraint::Distance(p1, p2, d) => {
            let (x1, y1) = snap.point(*p1);
            let (x2, y2) = snap.point(*p2);
            let dx = x1 - x2;
            let dy = y1 - y2;
            let scale = 1.0_f64.max(2.0 * d);
            out.push((dx * dx + dy * dy - d * d) / scale);
        }
        Constraint::PointLineDistance(pt, line, d) => {
            let (px, py) = snap.point(*pt);
            let (lp1, lp2) = snap.line(*line);
            let (x1, y1) = snap.point(lp1);
            let (x2, y2) = snap.point(lp2);
            let ldx = x2 - x1;
            let ldy = y2 - y1;
            let len = ldx.hypot(ldy);
            if len < 1e-300 {
                out.push(-d);
                return;
            }
            // Signed distance: cross(line_dir, pt - p1) / |line_dir| - d
            let cross = ldx * (py - y1) - ldy * (px - x1);
            out.push(cross / len - d);
        }
        Constraint::FixX(p, v) => {
            let (x, _) = snap.point(*p);
            out.push(x - v);
        }
        Constraint::FixY(p, v) => {
            let (_, y) = snap.point(*p);
            out.push(y - v);
        }
        Constraint::Horizontal(line) => {
            let (p1, p2) = snap.line(*line);
            let (_, y1) = snap.point(p1);
            let (_, y2) = snap.point(p2);
            out.push(y2 - y1);
        }
        Constraint::Vertical(line) => {
            let (p1, p2) = snap.line(*line);
            let (x1, _) = snap.point(p1);
            let (x2, _) = snap.point(p2);
            out.push(x2 - x1);
        }
        Constraint::Angle(l1, l2, theta) => {
            let (l1p1, l1p2) = snap.line(*l1);
            let (l2p1, l2p2) = snap.line(*l2);
            let (x1a, y1a) = snap.point(l1p1);
            let (x1b, y1b) = snap.point(l1p2);
            let (x2a, y2a) = snap.point(l2p1);
            let (x2b, y2b) = snap.point(l2p2);
            let d1x = x1b - x1a;
            let d1y = y1b - y1a;
            let d2x = x2b - x2a;
            let d2y = y2b - y2a;
            let cross = d1x * d2y - d1y * d2x;
            let dot = d1x * d2x + d1y * d2y;
            let (sin_t, cos_t) = theta.sin_cos();
            // cross·cos(θ) - dot·sin(θ) = |d1||d2| sin(α - θ)
            out.push(cross * cos_t - dot * sin_t);
        }
        Constraint::Perpendicular(l1, l2) => {
            let (l1p1, l1p2) = snap.line(*l1);
            let (l2p1, l2p2) = snap.line(*l2);
            let (x1a, y1a) = snap.point(l1p1);
            let (x1b, y1b) = snap.point(l1p2);
            let (x2a, y2a) = snap.point(l2p1);
            let (x2b, y2b) = snap.point(l2p2);
            let dot = (x1b - x1a) * (x2b - x2a) + (y1b - y1a) * (y2b - y2a);
            out.push(dot);
        }
        Constraint::Parallel(l1, l2) => {
            let (l1p1, l1p2) = snap.line(*l1);
            let (l2p1, l2p2) = snap.line(*l2);
            let (x1a, y1a) = snap.point(l1p1);
            let (x1b, y1b) = snap.point(l1p2);
            let (x2a, y2a) = snap.point(l2p1);
            let (x2b, y2b) = snap.point(l2p2);
            let (dx, dy) = (x1b - x1a, y1b - y1a);
            let (ex, ey) = (x2b - x2a, y2b - y2a);
            if (dx == 0.0 && dy == 0.0) || (ex == 0.0 && ey == 0.0) {
                // A collapsed segment has no direction and cannot satisfy parallelism.
                out.push(std::f64::consts::FRAC_PI_2);
            } else {
                let angle = ey.atan2(ex) - dy.atan2(dx);
                let (s, c) = angle.sin_cos();
                out.push(if c < 0.0 { (-s).atan2(-c) } else { s.atan2(c) });
            }
        }
        Constraint::PointOnCircle(pt, circ) => {
            let (px, py) = snap.point(*pt);
            let (center_id, radius) = snap.circle(*circ);
            let (cx, cy) = snap.point(center_id);
            let dx = px - cx;
            let dy = py - cy;
            let dist = dx.hypot(dy);
            out.push(dist - radius);
        }
        Constraint::PointOnArc(pt, arc) => {
            let (center_id, start_id, _end_id) = snap.arc(*arc);
            let (px, py) = snap.point(*pt);
            let (cx, cy) = snap.point(center_id);
            let (sx, sy) = snap.point(start_id);
            let dist_pt = (px - cx).hypot(py - cy);
            let dist_ref = (sx - cx).hypot(sy - cy);
            out.push(dist_pt - dist_ref);
        }
        Constraint::TangentLineArc(line, arc, shared) => {
            let (lp1, lp2) = snap.line(*line);
            let (center_id, _start_id, _end_id) = snap.arc(*arc);
            let (x1, y1) = snap.point(lp1);
            let (x2, y2) = snap.point(lp2);
            let (cx, cy) = snap.point(center_id);
            let (sx, sy) = snap.point(*shared);
            let line_dx = x2 - x1;
            let line_dy = y2 - y1;
            // Arc tangent at shared point: perpendicular to radius
            let arc_tx = -(sy - cy);
            let arc_ty = sx - cx;
            out.push(line_dx * arc_ty - line_dy * arc_tx);
        }
        Constraint::TangentArcArc(arc1, arc2, shared) => {
            let (c1_id, _s1, _e1) = snap.arc(*arc1);
            let (c2_id, _s2, _e2) = snap.arc(*arc2);
            let (c1x, c1y) = snap.point(c1_id);
            let (c2x, c2y) = snap.point(c2_id);
            let (sx, sy) = snap.point(*shared);
            let t1x = -(sy - c1y);
            let t1y = sx - c1x;
            let t2x = -(sy - c2y);
            let t2y = sx - c2x;
            out.push(t1x * t2y - t1y * t2x);
        }
        Constraint::EqualRadiusArcArc(arc1, arc2) => {
            let (c1_id, s1_id, _e1) = snap.arc(*arc1);
            let (c2_id, s2_id, _e2) = snap.arc(*arc2);
            let (c1x, c1y) = snap.point(c1_id);
            let (s1x, s1y) = snap.point(s1_id);
            let (c2x, c2y) = snap.point(c2_id);
            let (s2x, s2y) = snap.point(s2_id);
            let r1 = (s1x - c1x).hypot(s1y - c1y);
            let r2 = (s2x - c2x).hypot(s2y - c2y);
            out.push(r1 - r2);
        }
        Constraint::EqualRadiusArcCircle(arc, circ) => {
            let (center_id, start_id, _end_id) = snap.arc(*arc);
            let (cx, cy) = snap.point(center_id);
            let (sx, sy) = snap.point(start_id);
            let (_circ_center, radius) = snap.circle(*circ);
            let r_arc = (sx - cx).hypot(sy - cy);
            out.push(r_arc - radius);
        }
        Constraint::ArcLength(arc, target) => {
            let (center_id, start_id, end_id) = snap.arc(*arc);
            let (cx, cy) = snap.point(center_id);
            let (sx, sy) = snap.point(start_id);
            let (ex, ey) = snap.point(end_id);
            let dsx = sx - cx;
            let dsy = sy - cy;
            let dex = ex - cx;
            let dey = ey - cy;
            let r = dsx.hypot(dsy);
            let cross = dsx * dey - dsy * dex;
            let dot = dsx * dex + dsy * dey;
            let theta = cross.atan2(dot).abs();
            out.push(r * theta - target);
        }
        Constraint::ConcentricArcArc(arc1, arc2) => {
            let (c1_id, _s1, _e1) = snap.arc(*arc1);
            let (c2_id, _s2, _e2) = snap.arc(*arc2);
            let (c1x, c1y) = snap.point(c1_id);
            let (c2x, c2y) = snap.point(c2_id);
            out.push(c1x - c2x);
            out.push(c1y - c2y);
        }
        Constraint::ConcentricArcCircle(arc, circ) => {
            let (arc_center, _s, _e) = snap.arc(*arc);
            let (circ_center, _radius) = snap.circle(*circ);
            let (acx, acy) = snap.point(arc_center);
            let (ccx, ccy) = snap.point(circ_center);
            out.push(acx - ccx);
            out.push(acy - ccy);
        }
        Constraint::CircleRadius(circ, target) => {
            let (_center, radius) = snap.circle(*circ);
            out.push(radius - target);
        }
        Constraint::EqualRadiusCircleCircle(c1, c2) => {
            let (_center1, r1) = snap.circle(*c1);
            let (_center2, r2) = snap.circle(*c2);
            out.push(r1 - r2);
        }
        Constraint::EqualLength(l1, l2) => {
            let (len1, _, _) = line_len_dir(snap, *l1);
            let (len2, _, _) = line_len_dir(snap, *l2);
            out.push(len1 - len2);
        }
        Constraint::Midpoint(pt, line) => {
            let (lp1, lp2) = snap.line(*line);
            let (px, py) = snap.point(*pt);
            let (ax, ay) = snap.point(lp1);
            let (bx, by) = snap.point(lp2);
            out.push(px - 0.5 * (ax + bx));
            out.push(py - 0.5 * (ay + by));
        }
        Constraint::Symmetric(p1, p2, axis) => {
            let (ap1, ap2) = snap.line(*axis);
            let (ax, ay) = snap.point(ap1);
            let (bx, by) = snap.point(ap2);
            let (x1, y1) = snap.point(*p1);
            let (x2, y2) = snap.point(*p2);
            let dx = bx - ax;
            let dy = by - ay;
            let len = dx.hypot(dy);
            if len < 1e-300 {
                // Degenerate axis: no direction to mirror about.
                out.push(0.0);
                out.push(0.0);
                return;
            }
            let inv_l = 1.0 / len;
            // Midpoint of the pair must lie on the axis.
            let wx = 0.5 * (x1 + x2) - ax;
            let wy = 0.5 * (y1 + y2) - ay;
            out.push((dx * wy - dy * wx) * inv_l);
            // The segment joining the pair must be perpendicular to the axis.
            let ex = x2 - x1;
            let ey = y2 - y1;
            out.push((dx * ex + dy * ey) * inv_l);
        }
        Constraint::TangentLineCircle(line, circ) => {
            let (lp1, lp2) = snap.line(*line);
            let (x1, y1) = snap.point(lp1);
            let (x2, y2) = snap.point(lp2);
            let (center_id, radius) = snap.circle(*circ);
            let (cx, cy) = snap.point(center_id);
            let ldx = x2 - x1;
            let ldy = y2 - y1;
            let len = ldx.hypot(ldy);
            if len < 1e-300 {
                out.push(-radius);
                return;
            }
            // Unsigned point-line distance of the center minus the radius.
            let cross = ldx * (cy - y1) - ldy * (cx - x1);
            out.push(cross.abs() / len - radius);
        }
        Constraint::SymmetricAboutPoint(p1, p2, center) => {
            let (x1, y1) = snap.point(*p1);
            let (x2, y2) = snap.point(*p2);
            let (cx, cy) = snap.point(*center);
            out.push(0.5 * (x1 + x2) - cx);
            out.push(0.5 * (y1 + y2) - cy);
        }
        Constraint::PointOnEllipse(pt, ell) => {
            let (px, py) = snap.point(*pt);
            let (cx, cy, a, b, cos_phi, sin_phi) = ellipse_frame(snap, *ell);
            if !a.is_finite() || !b.is_finite() {
                // Stale handle or overflowed axis: poison, never evaluate.
                out.push(f64::NAN);
                return;
            }
            if !ellipse_axes_usable(a, b) {
                // Degenerate ellipse: documented fail-quiet contract.
                out.push(0.0);
                return;
            }
            let dx = px - cx;
            let dy = py - cy;
            let u = dx * cos_phi + dy * sin_phi;
            let v = -dx * sin_phi + dy * cos_phi;
            out.push((u / a) * (u / a) + (v / b) * (v / b) - 1.0);
        }
        Constraint::ConcentricEllipseEllipse(e1, e2) => {
            let (c1_id, _, _, _) = snap.ellipse(*e1);
            let (c2_id, _, _, _) = snap.ellipse(*e2);
            let (c1x, c1y) = snap.point(c1_id);
            let (c2x, c2y) = snap.point(c2_id);
            out.push(c1x - c2x);
            out.push(c1y - c2y);
        }
        Constraint::ConcentricEllipseCircle(ell, circ) => {
            let (e_center, _, _, _) = snap.ellipse(*ell);
            let (c_center, _radius) = snap.circle(*circ);
            let (ex, ey) = snap.point(e_center);
            let (ccx, ccy) = snap.point(c_center);
            out.push(ex - ccx);
            out.push(ey - ccy);
        }
        Constraint::ConcentricEllipseArc(ell, arc) => {
            let (e_center, _, _, _) = snap.ellipse(*ell);
            let (a_center, _s, _e) = snap.arc(*arc);
            let (ex, ey) = snap.point(e_center);
            let (acx, acy) = snap.point(a_center);
            out.push(ex - acx);
            out.push(ey - acy);
        }
        Constraint::TangentLineEllipse(line, ell, contact) => {
            let (lp1, lp2) = snap.line(*line);
            let (x1, y1) = snap.point(lp1);
            let (x2, y2) = snap.point(lp2);
            let (px, py) = snap.point(*contact);
            let (cx, cy, a, b, cos_phi, sin_phi) = ellipse_frame(snap, *ell);
            if !a.is_finite() || !b.is_finite() {
                out.push(f64::NAN);
                return;
            }
            let lx = x2 - x1;
            let ly = y2 - y1;
            if lx.hypot(ly) < 1e-300 || !ellipse_axes_usable(a, b) {
                // Degenerate line or ellipse: tangency is undefined.
                out.push(0.0);
                return;
            }
            let dx = px - cx;
            let dy = py - cy;
            let u = dx * cos_phi + dy * sin_phi;
            let v = -dx * sin_phi + dy * cos_phi;
            // Implicit-form gradient mapped to world: g = R(phi)·(2u/a², 2v/b²).
            let inv_a2 = 1.0 / (a * a);
            let inv_b2 = 1.0 / (b * b);
            let gx = cos_phi * (2.0 * u * inv_a2) - sin_phi * (2.0 * v * inv_b2);
            let gy = sin_phi * (2.0 * u * inv_a2) + cos_phi * (2.0 * v * inv_b2);
            if gx.hypot(gy) < 1e-300 {
                // Contact at the center: the tangent is undefined.
                out.push(0.0);
                return;
            }
            // Tangency ⟺ line direction ⊥ gradient.
            out.push(lx * gx + ly * gy);
        }
        Constraint::EllipseAxisA(ell, target) => {
            let (_center, a, _b, _phi) = snap.ellipse(*ell);
            out.push(a - target);
        }
        Constraint::EllipseAxisB(ell, target) => {
            let (_center, _a, b, _phi) = snap.ellipse(*ell);
            out.push(b - target);
        }
        Constraint::EllipseAngle(ell, target) => {
            let (_center, _a, _b, phi) = snap.ellipse(*ell);
            out.push((phi - target).sin());
        }
        Constraint::EqualEllipseRadii(e1, e2) => {
            let (_c1, a1, b1, _p1) = snap.ellipse(*e1);
            let (_c2, a2, b2, _p2) = snap.ellipse(*e2);
            out.push(a1 - a2);
            out.push(b1 - b2);
        }
    }
}

/// Writer that places Jacobian entries into a row-major dense matrix.
pub struct JacobianWriter<'a> {
    /// Row-major Jacobian, m rows × n cols.
    pub data: &'a mut [f64],
    /// Number of columns (= number of parameters).
    pub ncols: usize,
    /// Map from `ParamRef` to column index.
    pub param_index: &'a HashMap<ParamRef, usize>,
}

/// Sink for analytic Jacobian entries (PERF-S04).
///
/// The dense [`JacobianWriter`] and the sparse CSR writer in `gcs/sparse.rs`
/// both implement this so the single [`eval_jacobian`] formula source serves
/// both layouts. `set` overwrites (for terms that own their entry) and `add`
/// accumulates (for terms that share an entry across sub-expressions);
/// missing parameters (fixed geometry) are ignored by both implementations.
pub trait JacobianSink {
    /// Write a value to row `row`, parameter `param_ref`.
    fn set(&mut self, row: usize, pr: ParamRef, val: f64);
    /// Add a value (accumulate) to row `row`, parameter `param_ref`.
    fn add(&mut self, row: usize, pr: ParamRef, val: f64);
}

impl JacobianSink for JacobianWriter<'_> {
    /// Write a value to row `row`, parameter `param_ref`.
    fn set(&mut self, row: usize, pr: ParamRef, val: f64) {
        if let Some(&col) = self.param_index.get(&pr) {
            self.data[row * self.ncols + col] = val;
        }
    }

    /// Add a value (accumulate) to row `row`, parameter `param_ref`.
    fn add(&mut self, row: usize, pr: ParamRef, val: f64) {
        if let Some(&col) = self.param_index.get(&pr) {
            self.data[row * self.ncols + col] += val;
        }
    }
}

/// Write analytic Jacobian entries for a constraint.
///
/// `row_offset` is the first residual row for this constraint.
///
/// The sink is a trait object, so one body serves both layouts: a copy per
/// sink cost the wasm kernel about 35 KB.
#[allow(clippy::too_many_lines)]
pub fn eval_jacobian(
    c: &Constraint,
    snap: &EntitySnapshot,
    jw: &mut dyn JacobianSink,
    row_offset: usize,
) {
    match c {
        Constraint::Coincident(p1, p2) => {
            // r0 = x1 - x2  → ∂r0/∂x1 = 1, ∂r0/∂x2 = -1
            // r1 = y1 - y2  → ∂r1/∂y1 = 1, ∂r1/∂y2 = -1
            jw.set(row_offset, ParamRef::PointX(*p1), 1.0);
            jw.set(row_offset, ParamRef::PointX(*p2), -1.0);
            jw.set(row_offset + 1, ParamRef::PointY(*p1), 1.0);
            jw.set(row_offset + 1, ParamRef::PointY(*p2), -1.0);
        }
        Constraint::Distance(p1, p2, d) => {
            // r = (dx² + dy² - d²) / scale, where scale = max(1, 2d)
            // ∂r/∂x1 = 2dx/scale, ∂r/∂y1 = 2dy/scale
            let (x1, y1) = snap.point(*p1);
            let (x2, y2) = snap.point(*p2);
            let dx = x1 - x2;
            let dy = y1 - y2;
            let scale = 1.0_f64.max(2.0 * d);
            let gx = 2.0 * dx / scale;
            let gy = 2.0 * dy / scale;
            jw.set(row_offset, ParamRef::PointX(*p1), gx);
            jw.set(row_offset, ParamRef::PointY(*p1), gy);
            jw.set(row_offset, ParamRef::PointX(*p2), -gx);
            jw.set(row_offset, ParamRef::PointY(*p2), -gy);
        }
        Constraint::PointLineDistance(pt, line, _d) => {
            // r = cross(line_dir, pt - p1) / |line_dir| - d
            // where cross = ldx*(py-y1) - ldy*(px-x1), L = |line_dir|
            // This has 6 nonzero partials: px, py, x1, y1, x2, y2
            let (px, py) = snap.point(*pt);
            let (lp1, lp2) = snap.line(*line);
            let (x1, y1) = snap.point(lp1);
            let (x2, y2) = snap.point(lp2);
            let ldx = x2 - x1;
            let ldy = y2 - y1;
            let len = ldx.hypot(ldy);
            if len < 1e-300 {
                return;
            }
            let inv_l = 1.0 / len;
            let cross = ldx * (py - y1) - ldy * (px - x1);

            // ∂r/∂px = -ldy / L
            jw.set(row_offset, ParamRef::PointX(*pt), -ldy * inv_l);
            // ∂r/∂py = ldx / L
            jw.set(row_offset, ParamRef::PointY(*pt), ldx * inv_l);

            // For the line endpoints, we need the full derivative.
            // Let f = cross / L where cross = ldx*(py-y1) - ldy*(px-x1)
            // Use the quotient rule: ∂f/∂var = (L * ∂cross/∂var - cross * ∂L/∂var) / L²
            let l_sq = len * len;
            let inv_l_sq = 1.0 / l_sq;

            // ∂cross/∂x1 = -ldy + (partial due to ldx change) = ...
            // Actually, x1 affects both ldx (through ldx = x2-x1) and (px-x1).
            // ∂cross/∂x1 = ∂/∂x1 [ (x2-x1)(py-y1) - (y2-y1)(px-x1) ]
            //             = -(py-y1) + (y2-y1) = -(py - y2)
            let dc_dx1 = -(py - y2);
            let dl_dx1 = -ldx * inv_l;
            let dr_dx1 = (len * dc_dx1 - cross * dl_dx1) * inv_l_sq;

            // ∂cross/∂y1 = -(x2-x1) + ... Wait, let me redo.
            // cross = (x2-x1)(py-y1) - (y2-y1)(px-x1)
            // ∂cross/∂y1 = (x2-x1)*(-1) - 0 = -(x2-x1) = -ldx
            // But y1 also doesn't appear in (y2-y1) for the second term? Wait, y1 does:
            // (y2-y1) → ∂/∂y1 = -1, so second term: -(-1)*(px-x1) = (px-x1)
            // ∂cross/∂y1 = -ldx + (px - x1)
            // Actually: cross = ldx*(py-y1) - ldy*(px-x1)
            // ∂cross/∂y1 = ldx*(-1) - (-1)*(px-x1) = -ldx + (px-x1)
            let dc_dy1 = -ldx + (px - x1);
            let dl_dy1 = -ldy * inv_l;
            let dr_dy1 = (len * dc_dy1 - cross * dl_dy1) * inv_l_sq;

            // ∂cross/∂x2: ldx = x2-x1, so ∂ldx/∂x2 = 1
            // ∂cross/∂x2 = 1*(py-y1) - 0 = (py-y1)
            let dc_dx2 = py - y1;
            let dl_dx2 = ldx * inv_l;
            let dr_dx2 = (len * dc_dx2 - cross * dl_dx2) * inv_l_sq;

            // ∂cross/∂y2: ldy = y2-y1, so ∂ldy/∂y2 = 1
            // ∂cross/∂y2 = 0 - 1*(px-x1) = -(px-x1)
            let dc_dy2 = -(px - x1);
            let dl_dy2 = ldy * inv_l;
            let dr_dy2 = (len * dc_dy2 - cross * dl_dy2) * inv_l_sq;

            jw.add(row_offset, ParamRef::PointX(lp1), dr_dx1);
            jw.add(row_offset, ParamRef::PointY(lp1), dr_dy1);
            jw.add(row_offset, ParamRef::PointX(lp2), dr_dx2);
            jw.add(row_offset, ParamRef::PointY(lp2), dr_dy2);
        }
        Constraint::FixX(p, _) => {
            jw.set(row_offset, ParamRef::PointX(*p), 1.0);
        }
        Constraint::FixY(p, _) => {
            jw.set(row_offset, ParamRef::PointY(*p), 1.0);
        }
        Constraint::Horizontal(line) => {
            let (p1, p2) = snap.line(*line);
            // r = y2 - y1 → ∂r/∂y2 = 1, ∂r/∂y1 = -1
            jw.set(row_offset, ParamRef::PointY(p2), 1.0);
            jw.set(row_offset, ParamRef::PointY(p1), -1.0);
        }
        Constraint::Vertical(line) => {
            let (p1, p2) = snap.line(*line);
            // r = x2 - x1 → ∂r/∂x2 = 1, ∂r/∂x1 = -1
            jw.set(row_offset, ParamRef::PointX(p2), 1.0);
            jw.set(row_offset, ParamRef::PointX(p1), -1.0);
        }
        Constraint::Angle(l1, l2, theta) => {
            // r = cross·cos(θ) - dot·sin(θ)
            // where cross = d1x*d2y - d1y*d2x, dot = d1x*d2x + d1y*d2y
            let (l1p1, l1p2) = snap.line(*l1);
            let (l2p1, l2p2) = snap.line(*l2);
            let (x1a, y1a) = snap.point(l1p1);
            let (x1b, y1b) = snap.point(l1p2);
            let (x2a, y2a) = snap.point(l2p1);
            let (x2b, y2b) = snap.point(l2p2);
            let d1x = x1b - x1a;
            let d1y = y1b - y1a;
            let d2x = x2b - x2a;
            let d2y = y2b - y2a;
            let (sin_t, cos_t) = theta.sin_cos();

            // ∂cross/∂d1x = d2y, ∂cross/∂d1y = -d2x, ∂cross/∂d2x = -d1y, ∂cross/∂d2y = d1x
            // ∂dot/∂d1x = d2x, ∂dot/∂d1y = d2y, ∂dot/∂d2x = d1x, ∂dot/∂d2y = d1y
            // ∂r/∂d1x = d2y*cos_t - d2x*sin_t
            // ∂r/∂d1y = -d2x*cos_t - d2y*sin_t
            // ∂r/∂d2x = -d1y*cos_t - d1x*sin_t
            // ∂r/∂d2y = d1x*cos_t - d1y*sin_t
            let dr_d1x = d2y * cos_t - d2x * sin_t;
            let dr_d1y = -d2x * cos_t - d2y * sin_t;
            let dr_d2x = -d1y * cos_t - d1x * sin_t;
            let dr_d2y = d1x * cos_t - d1y * sin_t;

            // d1x = x1b - x1a → ∂/∂x1a = -1, ∂/∂x1b = 1
            jw.set(row_offset, ParamRef::PointX(l1p1), -dr_d1x);
            jw.set(row_offset, ParamRef::PointX(l1p2), dr_d1x);
            jw.set(row_offset, ParamRef::PointY(l1p1), -dr_d1y);
            jw.set(row_offset, ParamRef::PointY(l1p2), dr_d1y);
            // Handle shared points between l1 and l2 with add() not set()
            jw.add(row_offset, ParamRef::PointX(l2p1), -dr_d2x);
            jw.add(row_offset, ParamRef::PointX(l2p2), dr_d2x);
            jw.add(row_offset, ParamRef::PointY(l2p1), -dr_d2y);
            jw.add(row_offset, ParamRef::PointY(l2p2), dr_d2y);
        }
        Constraint::Perpendicular(l1, l2) => {
            // r = dot(d1, d2) = d1x*d2x + d1y*d2y
            let (l1p1, l1p2) = snap.line(*l1);
            let (l2p1, l2p2) = snap.line(*l2);
            let (x1a, y1a) = snap.point(l1p1);
            let (x1b, y1b) = snap.point(l1p2);
            let (x2a, y2a) = snap.point(l2p1);
            let (x2b, y2b) = snap.point(l2p2);
            let d2x = x2b - x2a;
            let d2y = y2b - y2a;
            let d1x = x1b - x1a;
            let d1y = y1b - y1a;

            // ∂r/∂x1a = -d2x, ∂r/∂x1b = d2x, ∂r/∂y1a = -d2y, ∂r/∂y1b = d2y
            // ∂r/∂x2a = -d1x, ∂r/∂x2b = d1x, ∂r/∂y2a = -d1y, ∂r/∂y2b = d1y
            jw.set(row_offset, ParamRef::PointX(l1p1), -d2x);
            jw.set(row_offset, ParamRef::PointX(l1p2), d2x);
            jw.set(row_offset, ParamRef::PointY(l1p1), -d2y);
            jw.set(row_offset, ParamRef::PointY(l1p2), d2y);
            jw.add(row_offset, ParamRef::PointX(l2p1), -d1x);
            jw.add(row_offset, ParamRef::PointX(l2p2), d1x);
            jw.add(row_offset, ParamRef::PointY(l2p1), -d1y);
            jw.add(row_offset, ParamRef::PointY(l2p2), d1y);
        }
        Constraint::Parallel(l1, l2) => {
            let (a, b) = snap.line(*l1);
            let (c, d) = snap.line(*l2);
            // d atan2(y,x) = (-y dx + x dy) / length².
            let gradient = |a, b| {
                let (ax, ay) = snap.point(a);
                let (bx, by) = snap.point(b);
                let (dx, dy) = (bx - ax, by - ay);
                let length = dx.hypot(dy);
                (length > 0.0).then(|| (-(dy / length) / length, (dx / length) / length))
            };
            if let (Some((gx, gy)), Some((hx, hy))) = (gradient(a, b), gradient(c, d)) {
                for (point, x, y) in [(a, gx, gy), (b, -gx, -gy), (c, -hx, -hy), (d, hx, hy)] {
                    jw.add(row_offset, ParamRef::PointX(point), x);
                    jw.add(row_offset, ParamRef::PointY(point), y);
                }
            }
        }
        Constraint::PointOnCircle(pt, circ) => {
            // r = dist(pt, center) - radius
            // dist = sqrt((px-cx)^2 + (py-cy)^2)
            let (px, py) = snap.point(*pt);
            let (center_id, _radius) = snap.circle(*circ);
            let (cx, cy) = snap.point(center_id);
            let dx = px - cx;
            let dy = py - cy;
            let dist = dx.hypot(dy);
            if dist < 1e-300 {
                // Degenerate: point is at center, gradient undefined → 0
                jw.set(row_offset, ParamRef::CircleRadius(*circ), -1.0);
                return;
            }
            let inv_d = 1.0 / dist;
            let nx = dx * inv_d;
            let ny = dy * inv_d;
            jw.set(row_offset, ParamRef::PointX(*pt), nx);
            jw.set(row_offset, ParamRef::PointY(*pt), ny);
            jw.add(row_offset, ParamRef::PointX(center_id), -nx);
            jw.add(row_offset, ParamRef::PointY(center_id), -ny);
            jw.add(row_offset, ParamRef::CircleRadius(*circ), -1.0);
        }
        Constraint::PointOnArc(pt, arc) => {
            // r = dist(pt, center) - dist(start, center)
            let (center_id, start_id, _end_id) = snap.arc(*arc);
            let (px, py) = snap.point(*pt);
            let (cx, cy) = snap.point(center_id);
            let (sx, sy) = snap.point(start_id);
            let dpx = px - cx;
            let dpy = py - cy;
            let dsx = sx - cx;
            let dsy = sy - cy;
            let dist_pt = dpx.hypot(dpy);
            let dist_ref = dsx.hypot(dsy);
            // Partials for dist_pt w.r.t. px, py, cx, cy
            let (nx_pt, ny_pt) = if dist_pt < 1e-300 {
                (0.0, 0.0)
            } else {
                (dpx / dist_pt, dpy / dist_pt)
            };
            // Partials for dist_ref w.r.t. sx, sy, cx, cy
            let (nx_ref, ny_ref) = if dist_ref < 1e-300 {
                (0.0, 0.0)
            } else {
                (dsx / dist_ref, dsy / dist_ref)
            };
            // ∂r/∂px = nx_pt, ∂r/∂py = ny_pt
            jw.set(row_offset, ParamRef::PointX(*pt), nx_pt);
            jw.set(row_offset, ParamRef::PointY(*pt), ny_pt);
            // ∂r/∂sx = -nx_ref, ∂r/∂sy = -ny_ref
            jw.set(row_offset, ParamRef::PointX(start_id), -nx_ref);
            jw.set(row_offset, ParamRef::PointY(start_id), -ny_ref);
            // ∂r/∂cx = -nx_pt + nx_ref, ∂r/∂cy = -ny_pt + ny_ref
            jw.add(row_offset, ParamRef::PointX(center_id), -nx_pt + nx_ref);
            jw.add(row_offset, ParamRef::PointY(center_id), -ny_pt + ny_ref);
        }
        Constraint::TangentLineArc(line, arc, shared) => {
            // r = line_dx * arc_ty - line_dy * arc_tx
            // where line_dx = x2-x1, line_dy = y2-y1
            // arc_tx = -(sy - cy), arc_ty = sx - cx
            let (lp1, lp2) = snap.line(*line);
            let (center_id, _start_id, _end_id) = snap.arc(*arc);
            let (x1, y1) = snap.point(lp1);
            let (x2, y2) = snap.point(lp2);
            let (cx, cy) = snap.point(center_id);
            let (sx, sy) = snap.point(*shared);
            let line_dx = x2 - x1;
            let line_dy = y2 - y1;
            let arc_tx = -(sy - cy);
            let arc_ty = sx - cx;

            // r = line_dx * arc_ty - line_dy * arc_tx
            //   = (x2-x1)*(sx-cx) - (y2-y1)*(-(sy-cy))
            //   = (x2-x1)*(sx-cx) + (y2-y1)*(sy-cy)

            // ∂r/∂x1 = -arc_ty = -(sx-cx)
            jw.set(row_offset, ParamRef::PointX(lp1), -arc_ty);
            // ∂r/∂y1 = arc_tx = -(sy-cy)  ... wait
            // ∂r/∂y1 = -(-arc_tx) ... let me be careful
            // r = line_dx * arc_ty - line_dy * arc_tx
            // ∂r/∂y1 = 0 - (-1)*arc_tx = arc_tx
            jw.set(row_offset, ParamRef::PointY(lp1), arc_tx);
            // ∂r/∂x2 = arc_ty
            jw.set(row_offset, ParamRef::PointX(lp2), arc_ty);
            // ∂r/∂y2 = -arc_tx
            jw.set(row_offset, ParamRef::PointY(lp2), -arc_tx);

            // ∂r/∂sx: arc_ty = sx - cx → ∂arc_ty/∂sx = 1
            //   ∂r/∂sx = line_dx * 1 - line_dy * 0 = line_dx
            jw.add(row_offset, ParamRef::PointX(*shared), line_dx);
            // ∂r/∂sy: arc_tx = -(sy - cy) → ∂arc_tx/∂sy = -1
            //   ∂r/∂sy = line_dx * 0 - line_dy * (-1) = line_dy
            jw.add(row_offset, ParamRef::PointY(*shared), line_dy);

            // ∂r/∂cx: arc_ty = sx - cx → ∂arc_ty/∂cx = -1
            //   arc_tx = -(sy - cy) → ∂arc_tx/∂cx = 0
            //   ∂r/∂cx = line_dx * (-1) - line_dy * 0 = -line_dx
            jw.add(row_offset, ParamRef::PointX(center_id), -line_dx);
            // ∂r/∂cy: arc_tx = -(sy - cy) → ∂arc_tx/∂cy = 1
            //   arc_ty = sx - cx → ∂arc_ty/∂cy = 0
            //   ∂r/∂cy = line_dx * 0 - line_dy * 1 = -line_dy
            jw.add(row_offset, ParamRef::PointY(center_id), -line_dy);
        }
        Constraint::TangentArcArc(arc1, arc2, shared) => {
            // r = t1x * t2y - t1y * t2x
            // t1 = (-(sy-c1y), sx-c1x), t2 = (-(sy-c2y), sx-c2x)
            let (c1_id, _s1, _e1) = snap.arc(*arc1);
            let (c2_id, _s2, _e2) = snap.arc(*arc2);
            let (c1x, c1y) = snap.point(c1_id);
            let (c2x, c2y) = snap.point(c2_id);
            let (sx, sy) = snap.point(*shared);
            let t1x = -(sy - c1y);
            let t1y = sx - c1x;
            let t2x = -(sy - c2y);
            let t2y = sx - c2x;

            // r = t1x*t2y - t1y*t2x
            // Expand: (-(sy-c1y))*(sx-c2x) - (sx-c1x)*(-(sy-c2y))
            //       = -(sy-c1y)*(sx-c2x) + (sx-c1x)*(sy-c2y)

            // ∂r/∂sx: ∂t1y/∂sx=1, ∂t2y/∂sx=1 (t1x,t2x don't depend on sx)
            //   = t1x*1 - 1*t2x = t1x - t2x
            jw.set(row_offset, ParamRef::PointX(*shared), t1x - t2x);
            // ∂r/∂sy: ∂t1x/∂sy=-1, ∂t2x/∂sy=-1 (t1y,t2y don't depend on sy)
            //   = (-1)*t2y - t1y*(-1) = -t2y + t1y
            jw.set(row_offset, ParamRef::PointY(*shared), t1y - t2y);

            // ∂r/∂c1x: ∂t1y/∂c1x = -1, others 0
            //   = 0 - (-1)*t2x = t2x
            jw.add(row_offset, ParamRef::PointX(c1_id), t2x);
            // ∂r/∂c1y: ∂t1x/∂c1y = 1, others 0
            //   = 1*t2y - 0 = t2y
            jw.add(row_offset, ParamRef::PointY(c1_id), t2y);

            // ∂r/∂c2x: ∂t2y/∂c2x = -1, others 0
            //   = t1x*(-1) - 0 = -t1x
            jw.add(row_offset, ParamRef::PointX(c2_id), -t1x);
            // ∂r/∂c2y: ∂t2x/∂c2y = 1, others 0
            //   = 0 - t1y*1 = -t1y
            jw.add(row_offset, ParamRef::PointY(c2_id), -t1y);
        }
        Constraint::EqualRadiusArcArc(arc1, arc2) => {
            // r = dist(c1, s1) - dist(c2, s2)
            let (c1_id, s1_id, _e1) = snap.arc(*arc1);
            let (c2_id, s2_id, _e2) = snap.arc(*arc2);
            let (c1x, c1y) = snap.point(c1_id);
            let (s1x, s1y) = snap.point(s1_id);
            let (c2x, c2y) = snap.point(c2_id);
            let (s2x, s2y) = snap.point(s2_id);
            let d1x = s1x - c1x;
            let d1y = s1y - c1y;
            let d2x = s2x - c2x;
            let d2y = s2y - c2y;
            let r1 = d1x.hypot(d1y);
            let r2 = d2x.hypot(d2y);
            let (n1x, n1y) = if r1 < 1e-300 {
                (0.0, 0.0)
            } else {
                (d1x / r1, d1y / r1)
            };
            let (n2x, n2y) = if r2 < 1e-300 {
                (0.0, 0.0)
            } else {
                (d2x / r2, d2y / r2)
            };
            jw.set(row_offset, ParamRef::PointX(s1_id), n1x);
            jw.set(row_offset, ParamRef::PointY(s1_id), n1y);
            jw.add(row_offset, ParamRef::PointX(c1_id), -n1x);
            jw.add(row_offset, ParamRef::PointY(c1_id), -n1y);
            jw.add(row_offset, ParamRef::PointX(s2_id), -n2x);
            jw.add(row_offset, ParamRef::PointY(s2_id), -n2y);
            jw.add(row_offset, ParamRef::PointX(c2_id), n2x);
            jw.add(row_offset, ParamRef::PointY(c2_id), n2y);
        }
        Constraint::EqualRadiusArcCircle(arc, circ) => {
            // r = dist(center_arc, start_arc) - circle_radius
            let (center_id, start_id, _end_id) = snap.arc(*arc);
            let (cx, cy) = snap.point(center_id);
            let (sx, sy) = snap.point(start_id);
            let dx = sx - cx;
            let dy = sy - cy;
            let dist = dx.hypot(dy);
            let (nx, ny) = if dist < 1e-300 {
                (0.0, 0.0)
            } else {
                (dx / dist, dy / dist)
            };
            jw.set(row_offset, ParamRef::PointX(start_id), nx);
            jw.set(row_offset, ParamRef::PointY(start_id), ny);
            jw.add(row_offset, ParamRef::PointX(center_id), -nx);
            jw.add(row_offset, ParamRef::PointY(center_id), -ny);
            jw.add(row_offset, ParamRef::CircleRadius(*circ), -1.0);
        }
        Constraint::ArcLength(arc, _target) => {
            // r = r * theta - target
            // r = dist(center, start), theta = |atan2(cross, dot)|
            // cross = dsx*dey - dsy*dex, dot = dsx*dex + dsy*dey
            let (center_id, start_id, end_id) = snap.arc(*arc);
            let (cx, cy) = snap.point(center_id);
            let (sx, sy) = snap.point(start_id);
            let (ex, ey) = snap.point(end_id);
            let dsx = sx - cx;
            let dsy = sy - cy;
            let dex = ex - cx;
            let dey = ey - cy;
            let r = dsx.hypot(dsy);
            let cross = dsx * dey - dsy * dex;
            let dot = dsx * dex + dsy * dey;
            let raw_theta = cross.atan2(dot);
            let theta = raw_theta.abs();
            let sign_theta = if raw_theta >= 0.0 { 1.0 } else { -1.0 };

            // dr/dparam = dr_dparam * theta + r * dtheta_dparam
            // where dr is the partial of dist(center, start) and dtheta is
            // the partial of |atan2(cross, dot)|

            // atan2(y,x) → ∂/∂y = x/(x²+y²), ∂/∂x = -y/(x²+y²)
            let denom = cross * cross + dot * dot;
            if r < 1e-300 || denom < 1e-300 {
                return;
            }
            let inv_r = 1.0 / r;
            let inv_denom = 1.0 / denom;

            // Partials of cross and dot w.r.t. each variable:
            // cross = dsx*dey - dsy*dex
            // dot   = dsx*dex + dsy*dey

            // Helper: for a variable v, dtheta/dv = sign_theta * (dot*dcross_dv - cross*ddot_dv) / denom
            // and dr/dv for radius partials

            // sx partials: dsx = sx-cx, ∂dsx/∂sx = 1
            //   ∂cross/∂sx = dey, ∂dot/∂sx = dex
            //   ∂r/∂sx = dsx/r
            let dr_dsx = dsx * inv_r;
            let dtheta_dsx = sign_theta * (dot * dey - cross * dex) * inv_denom;
            jw.set(
                row_offset,
                ParamRef::PointX(start_id),
                dr_dsx * theta + r * dtheta_dsx,
            );

            // sy partials: dsy = sy-cy, ∂dsy/∂sy = 1
            //   ∂cross/∂sy = -dex, ∂dot/∂sy = dey
            //   ∂r/∂sy = dsy/r
            let dr_dsy = dsy * inv_r;
            let dtheta_dsy = sign_theta * (dot * (-dex) - cross * dey) * inv_denom;
            jw.set(
                row_offset,
                ParamRef::PointY(start_id),
                dr_dsy * theta + r * dtheta_dsy,
            );

            // ex partials: dex = ex-cx, ∂dex/∂ex = 1
            //   ∂cross/∂ex = -dsy, ∂dot/∂ex = dsx
            //   ∂r/∂ex = 0 (r doesn't depend on end)
            let dtheta_dex = sign_theta * (dot * (-dsy) - cross * dsx) * inv_denom;
            jw.set(row_offset, ParamRef::PointX(end_id), r * dtheta_dex);

            // ey partials: dey = ey-cy, ∂dey/∂ey = 1
            //   ∂cross/∂ey = dsx, ∂dot/∂ey = dsy
            //   ∂r/∂ey = 0
            let dtheta_dey = sign_theta * (dot * dsx - cross * dsy) * inv_denom;
            jw.set(row_offset, ParamRef::PointY(end_id), r * dtheta_dey);

            // cx partials:
            //   Derivatives w.r.t. cx: ∂dsx/∂cx = -1, ∂dsy/∂cx = 0, ∂dex/∂cx = -1, ∂dey/∂cx = 0
            //   ∂cross/∂cx = ∂dsx/∂cx·dey + dsx·∂dey/∂cx - ∂dsy/∂cx·dex - dsy·∂dex/∂cx
            //              = (-1)·dey + 0 - 0 - dsy·(-1) = -dey + dsy
            let dcross_dcx = -dey + dsy;
            //   ∂dot/∂cx = ∂dsx/∂cx·dex + dsx·∂dex/∂cx + ∂dsy/∂cx·dey + dsy·∂dey/∂cx
            //            = (-1)·dex + dsx·(-1) + 0 + 0 = -dex - dsx
            let ddot_dcx = -dex - dsx;
            let dr_dcx = -dsx * inv_r; // ∂r/∂cx = -dsx/r
            let dtheta_dcx = sign_theta * (dot * dcross_dcx - cross * ddot_dcx) * inv_denom;
            jw.add(
                row_offset,
                ParamRef::PointX(center_id),
                dr_dcx * theta + r * dtheta_dcx,
            );

            // cy partials:
            //   Derivatives w.r.t. cy: ∂dsx/∂cy = 0, ∂dsy/∂cy = -1, ∂dex/∂cy = 0, ∂dey/∂cy = -1
            //   ∂cross/∂cy = ∂dsx/∂cy·dey + dsx·∂dey/∂cy - ∂dsy/∂cy·dex - dsy·∂dex/∂cy
            //              = 0 + dsx·(-1) - (-1)·dex - 0 = -dsx + dex
            let dcross_dcy = -dsx + dex;
            //   ∂dot/∂cy = ∂dsx/∂cy·dex + dsx·∂dex/∂cy + ∂dsy/∂cy·dey + dsy·∂dey/∂cy
            //            = 0 + 0 + (-1)·dey + dsy·(-1) = -dey - dsy
            let ddot_dcy = -dey - dsy;
            let dr_dcy = -dsy * inv_r;
            let dtheta_dcy = sign_theta * (dot * dcross_dcy - cross * ddot_dcy) * inv_denom;
            jw.add(
                row_offset,
                ParamRef::PointY(center_id),
                dr_dcy * theta + r * dtheta_dcy,
            );
        }
        Constraint::ConcentricArcArc(arc1, arc2) => {
            let (c1_id, _s1, _e1) = snap.arc(*arc1);
            let (c2_id, _s2, _e2) = snap.arc(*arc2);
            // r0 = c1x - c2x, r1 = c1y - c2y
            jw.set(row_offset, ParamRef::PointX(c1_id), 1.0);
            jw.add(row_offset, ParamRef::PointX(c2_id), -1.0);
            jw.set(row_offset + 1, ParamRef::PointY(c1_id), 1.0);
            jw.add(row_offset + 1, ParamRef::PointY(c2_id), -1.0);
        }
        Constraint::ConcentricArcCircle(arc, circ) => {
            let (arc_center, _s, _e) = snap.arc(*arc);
            let (circ_center, _radius) = snap.circle(*circ);
            // r0 = acx - ccx, r1 = acy - ccy
            jw.set(row_offset, ParamRef::PointX(arc_center), 1.0);
            jw.add(row_offset, ParamRef::PointX(circ_center), -1.0);
            jw.set(row_offset + 1, ParamRef::PointY(arc_center), 1.0);
            jw.add(row_offset + 1, ParamRef::PointY(circ_center), -1.0);
        }
        Constraint::CircleRadius(circ, _target) => {
            // r = radius - target
            jw.add(row_offset, ParamRef::CircleRadius(*circ), 1.0);
        }
        Constraint::EqualRadiusCircleCircle(c1, c2) => {
            // r = r1 - r2. `add` rather than `set` so a self-referencing
            // constraint (c1 == c2) correctly cancels to zero.
            jw.add(row_offset, ParamRef::CircleRadius(*c1), 1.0);
            jw.add(row_offset, ParamRef::CircleRadius(*c2), -1.0);
        }
        Constraint::EqualLength(l1, l2) => {
            // r = len1 - len2. d(len)/d(endpoint) is the unit direction,
            // negated at the start point. `line_len_dir` reports a zero
            // direction for a degenerate line, which drops that line's
            // gradient contribution instead of dividing by zero.
            let (l1p1, l1p2) = snap.line(*l1);
            let (l2p1, l2p2) = snap.line(*l2);
            let (_, u1x, u1y) = line_len_dir(snap, *l1);
            let (_, u2x, u2y) = line_len_dir(snap, *l2);
            jw.add(row_offset, ParamRef::PointX(l1p2), u1x);
            jw.add(row_offset, ParamRef::PointY(l1p2), u1y);
            jw.add(row_offset, ParamRef::PointX(l1p1), -u1x);
            jw.add(row_offset, ParamRef::PointY(l1p1), -u1y);
            jw.add(row_offset, ParamRef::PointX(l2p2), -u2x);
            jw.add(row_offset, ParamRef::PointY(l2p2), -u2y);
            jw.add(row_offset, ParamRef::PointX(l2p1), u2x);
            jw.add(row_offset, ParamRef::PointY(l2p1), u2y);
        }
        Constraint::Midpoint(pt, line) => {
            // r0 = px - (ax + bx)/2, r1 = py - (ay + by)/2 — linear, so these
            // partials are exact constants.
            let (lp1, lp2) = snap.line(*line);
            jw.add(row_offset, ParamRef::PointX(*pt), 1.0);
            jw.add(row_offset, ParamRef::PointX(lp1), -0.5);
            jw.add(row_offset, ParamRef::PointX(lp2), -0.5);
            jw.add(row_offset + 1, ParamRef::PointY(*pt), 1.0);
            jw.add(row_offset + 1, ParamRef::PointY(lp1), -0.5);
            jw.add(row_offset + 1, ParamRef::PointY(lp2), -0.5);
        }
        Constraint::Symmetric(p1, p2, axis) => {
            // r0 = C/L with C = dx*wy - dy*wx, w = midpoint - axis_p1
            // r1 = D/L with D = dx*ex + dy*ey, e = p2 - p1
            // d = axis_p2 - axis_p1, L = |d|
            let (ap1, ap2) = snap.line(*axis);
            let (ax, ay) = snap.point(ap1);
            let (bx, by) = snap.point(ap2);
            let (x1, y1) = snap.point(*p1);
            let (x2, y2) = snap.point(*p2);
            let dx = bx - ax;
            let dy = by - ay;
            let len = dx.hypot(dy);
            if len < 1e-300 {
                // Degenerate axis — residuals are pinned to zero, so is the
                // gradient.
                return;
            }
            let inv_l = 1.0 / len;
            let wx = 0.5 * (x1 + x2) - ax;
            let wy = 0.5 * (y1 + y2) - ay;
            let ex = x2 - x1;
            let ey = y2 - y1;
            let r0 = (dx * wy - dy * wx) * inv_l;
            let r1 = (dx * ex + dy * ey) * inv_l;

            // ∂L/∂axis endpoints (L is independent of p1/p2).
            let dl_dax = -dx * inv_l;
            let dl_day = -dy * inv_l;
            let dl_dbx = dx * inv_l;
            let dl_dby = dy * inv_l;

            // Row 0 — midpoint-on-axis.
            // w depends on p1/p2 through the midpoint (factor 1/2); L does not.
            jw.add(row_offset, ParamRef::PointX(*p1), -0.5 * dy * inv_l);
            jw.add(row_offset, ParamRef::PointY(*p1), 0.5 * dx * inv_l);
            jw.add(row_offset, ParamRef::PointX(*p2), -0.5 * dy * inv_l);
            jw.add(row_offset, ParamRef::PointY(*p2), 0.5 * dx * inv_l);
            // Axis endpoints move both C and L; quotient rule via
            // ∂(C/L)/∂v = (∂C/∂v - r0·∂L/∂v)/L.
            jw.add(
                row_offset,
                ParamRef::PointX(ap1),
                (-wy + dy - r0 * dl_dax) * inv_l,
            );
            jw.add(
                row_offset,
                ParamRef::PointY(ap1),
                (-dx + wx - r0 * dl_day) * inv_l,
            );
            jw.add(
                row_offset,
                ParamRef::PointX(ap2),
                (wy - r0 * dl_dbx) * inv_l,
            );
            jw.add(
                row_offset,
                ParamRef::PointY(ap2),
                (-wx - r0 * dl_dby) * inv_l,
            );

            // Row 1 — pair segment perpendicular to the axis.
            let row1 = row_offset + 1;
            jw.add(row1, ParamRef::PointX(*p1), -dx * inv_l);
            jw.add(row1, ParamRef::PointY(*p1), -dy * inv_l);
            jw.add(row1, ParamRef::PointX(*p2), dx * inv_l);
            jw.add(row1, ParamRef::PointY(*p2), dy * inv_l);
            jw.add(row1, ParamRef::PointX(ap1), (-ex - r1 * dl_dax) * inv_l);
            jw.add(row1, ParamRef::PointY(ap1), (-ey - r1 * dl_day) * inv_l);
            jw.add(row1, ParamRef::PointX(ap2), (ex - r1 * dl_dbx) * inv_l);
            jw.add(row1, ParamRef::PointY(ap2), (ey - r1 * dl_dby) * inv_l);
        }
        Constraint::TangentLineCircle(line, circ) => {
            // r = |cross| / L - radius, where
            // cross = ldx*(cy-y1) - ldy*(cx-x1) and L = |line_dir|.
            // The partials of cross/L are PointLineDistance's with the
            // circle center as the point, multiplied by sign(cross); the
            // radius contributes a constant -1.
            let (lp1, lp2) = snap.line(*line);
            let (x1, y1) = snap.point(lp1);
            let (x2, y2) = snap.point(lp2);
            let (center_id, _radius) = snap.circle(*circ);
            let (cx, cy) = snap.point(center_id);
            let ldx = x2 - x1;
            let ldy = y2 - y1;
            let len = ldx.hypot(ldy);
            jw.add(row_offset, ParamRef::CircleRadius(*circ), -1.0);
            if len < 1e-300 {
                // Degenerate line: no direction, gradient dropped.
                return;
            }
            let inv_l = 1.0 / len;
            let cross = ldx * (cy - y1) - ldy * (cx - x1);
            let sign = if cross < 0.0 { -1.0 } else { 1.0 };
            let inv_l_sq = inv_l * inv_l;

            // Center partials: ∂(cross/L)/∂cx = -ldy/L, ∂/∂cy = ldx/L.
            jw.add(row_offset, ParamRef::PointX(center_id), sign * -ldy * inv_l);
            jw.add(row_offset, ParamRef::PointY(center_id), sign * ldx * inv_l);

            // Endpoint partials via the quotient rule, as in
            // PointLineDistance with (px, py) = (cx, cy).
            let dc_dx1 = -(cy - y2);
            let dl_dx1 = -ldx * inv_l;
            jw.add(
                row_offset,
                ParamRef::PointX(lp1),
                sign * (len * dc_dx1 - cross * dl_dx1) * inv_l_sq,
            );
            let dc_dy1 = -ldx + (cx - x1);
            let dl_dy1 = -ldy * inv_l;
            jw.add(
                row_offset,
                ParamRef::PointY(lp1),
                sign * (len * dc_dy1 - cross * dl_dy1) * inv_l_sq,
            );
            let dc_dx2 = cy - y1;
            let dl_dx2 = ldx * inv_l;
            jw.add(
                row_offset,
                ParamRef::PointX(lp2),
                sign * (len * dc_dx2 - cross * dl_dx2) * inv_l_sq,
            );
            let dc_dy2 = -(cx - x1);
            let dl_dy2 = ldy * inv_l;
            jw.add(
                row_offset,
                ParamRef::PointY(lp2),
                sign * (len * dc_dy2 - cross * dl_dy2) * inv_l_sq,
            );
        }
        Constraint::SymmetricAboutPoint(p1, p2, center) => {
            // Both residuals are linear: the Jacobian is exact and constant.
            jw.add(row_offset, ParamRef::PointX(*p1), 0.5);
            jw.add(row_offset, ParamRef::PointX(*p2), 0.5);
            jw.add(row_offset, ParamRef::PointX(*center), -1.0);
            let row1 = row_offset + 1;
            jw.add(row1, ParamRef::PointY(*p1), 0.5);
            jw.add(row1, ParamRef::PointY(*p2), 0.5);
            jw.add(row1, ParamRef::PointY(*center), -1.0);
        }
        Constraint::PointOnEllipse(pt, ell) => {
            // r = (u/a)² + (v/b)² - 1 with u = dx·c + dy·s, v = -dx·s + dy·c.
            let (center_id, a, b, phi) = snap.ellipse(*ell);
            if !ellipse_axes_usable(a, b) {
                // Degenerate (residual 0) or non-finite (residual NaN):
                // no gradient either way. A NaN residual still fails the
                // solve; zeros here only keep the matrix finite.
                return;
            }
            let (px, py) = snap.point(*pt);
            let (cx, cy) = snap.point(center_id);
            let (sin_phi, cos_phi) = phi.sin_cos();
            let dx = px - cx;
            let dy = py - cy;
            let u = dx * cos_phi + dy * sin_phi;
            let v = -dx * sin_phi + dy * cos_phi;
            let inv_a2 = 1.0 / (a * a);
            let inv_b2 = 1.0 / (b * b);
            let dru = 2.0 * u * inv_a2;
            let drv = 2.0 * v * inv_b2;
            // ∂r/∂px = dru·c - drv·s, ∂r/∂py = dru·s + drv·c.
            let dr_dpx = dru * cos_phi - drv * sin_phi;
            let dr_dpy = dru * sin_phi + drv * cos_phi;
            jw.add(row_offset, ParamRef::PointX(*pt), dr_dpx);
            jw.add(row_offset, ParamRef::PointY(*pt), dr_dpy);
            // u, v depend on the center only through dx, dy.
            jw.add(row_offset, ParamRef::PointX(center_id), -dr_dpx);
            jw.add(row_offset, ParamRef::PointY(center_id), -dr_dpy);
            // ∂r/∂a = -2u²/a³, ∂r/∂b = -2v²/b³.
            jw.add(
                row_offset,
                ParamRef::EllipseA(*ell),
                -2.0 * u * u / (a * a * a),
            );
            jw.add(
                row_offset,
                ParamRef::EllipseB(*ell),
                -2.0 * v * v / (b * b * b),
            );
            // ∂u/∂phi = v, ∂v/∂phi = -u, so ∂r/∂phi = 2·u·v·(1/a² - 1/b²).
            // Vanishes identically at the equal-axis limit — the documented
            // orientation indeterminacy.
            jw.add(row_offset, ParamRef::EllipsePhi(*ell), dru * v - drv * u);
        }
        Constraint::ConcentricEllipseEllipse(e1, e2) => {
            let (c1_id, _, _, _) = snap.ellipse(*e1);
            let (c2_id, _, _, _) = snap.ellipse(*e2);
            // r0 = c1x - c2x, r1 = c1y - c2y. `add` so a self-pair cancels.
            jw.add(row_offset, ParamRef::PointX(c1_id), 1.0);
            jw.add(row_offset, ParamRef::PointX(c2_id), -1.0);
            jw.add(row_offset + 1, ParamRef::PointY(c1_id), 1.0);
            jw.add(row_offset + 1, ParamRef::PointY(c2_id), -1.0);
        }
        Constraint::ConcentricEllipseCircle(ell, circ) => {
            let (e_center, _, _, _) = snap.ellipse(*ell);
            let (c_center, _radius) = snap.circle(*circ);
            jw.add(row_offset, ParamRef::PointX(e_center), 1.0);
            jw.add(row_offset, ParamRef::PointX(c_center), -1.0);
            jw.add(row_offset + 1, ParamRef::PointY(e_center), 1.0);
            jw.add(row_offset + 1, ParamRef::PointY(c_center), -1.0);
        }
        Constraint::ConcentricEllipseArc(ell, arc) => {
            let (e_center, _, _, _) = snap.ellipse(*ell);
            let (a_center, _s, _e) = snap.arc(*arc);
            jw.add(row_offset, ParamRef::PointX(e_center), 1.0);
            jw.add(row_offset, ParamRef::PointX(a_center), -1.0);
            jw.add(row_offset + 1, ParamRef::PointY(e_center), 1.0);
            jw.add(row_offset + 1, ParamRef::PointY(a_center), -1.0);
        }
        Constraint::TangentLineEllipse(line, ell, contact) => {
            // r = lx·gx + ly·gy with (gx, gy) = R(phi)·(2u/a², 2v/b²).
            let (center_id, a, b, phi) = snap.ellipse(*ell);
            if !ellipse_axes_usable(a, b) {
                return;
            }
            let (lp1, lp2) = snap.line(*line);
            let (x1, y1) = snap.point(lp1);
            let (x2, y2) = snap.point(lp2);
            let lx = x2 - x1;
            let ly = y2 - y1;
            if lx.hypot(ly) < 1e-300 {
                return;
            }
            let (px, py) = snap.point(*contact);
            let (cx, cy) = snap.point(center_id);
            let (sin_phi, cos_phi) = phi.sin_cos();
            let dx = px - cx;
            let dy = py - cy;
            let u = dx * cos_phi + dy * sin_phi;
            let v = -dx * sin_phi + dy * cos_phi;
            let inv_a2 = 1.0 / (a * a);
            let inv_b2 = 1.0 / (b * b);
            // U = 2u/a², V = 2v/b² and their axis partials.
            let uu = 2.0 * u * inv_a2;
            let vv = 2.0 * v * inv_b2;
            let gx = cos_phi * uu - sin_phi * vv;
            let gy = sin_phi * uu + cos_phi * vv;
            if gx.hypot(gy) < 1e-300 {
                return;
            }
            // Line endpoints see the gradient directly.
            jw.add(row_offset, ParamRef::PointX(lp1), -gx);
            jw.add(row_offset, ParamRef::PointY(lp1), -gy);
            jw.add(row_offset, ParamRef::PointX(lp2), gx);
            jw.add(row_offset, ParamRef::PointY(lp2), gy);
            // Chain through (u, v): ∂U/∂u = 2/a², ∂V/∂v = 2/b².
            let ku = 2.0 * inv_a2;
            let kv = 2.0 * inv_b2;
            // ∂gx/∂w = c·ku·∂u/∂w - s·kv·∂v/∂w,
            // ∂gy/∂w = s·ku·∂u/∂w + c·kv·∂v/∂w, then ∂r/∂w = lx·∂gx + ly·∂gy.
            // (du, dv) per variable: px:(c,-s), py:(s,c), cx:(-c,s), cy:(-s,-c).
            let partial = |du: f64, dv: f64| -> f64 {
                let dgx = cos_phi * ku * du - sin_phi * kv * dv;
                let dgy = sin_phi * ku * du + cos_phi * kv * dv;
                lx * dgx + ly * dgy
            };
            let dr_dpx = partial(cos_phi, -sin_phi);
            let dr_dpy = partial(sin_phi, cos_phi);
            jw.add(row_offset, ParamRef::PointX(*contact), dr_dpx);
            jw.add(row_offset, ParamRef::PointY(*contact), dr_dpy);
            jw.add(row_offset, ParamRef::PointX(center_id), -dr_dpx);
            jw.add(row_offset, ParamRef::PointY(center_id), -dr_dpy);
            // Axis partials: ∂U/∂a = -4u/a³, ∂V/∂b = -4v/b³.
            let du_da = -4.0 * u / (a * a * a);
            let dv_db = -4.0 * v / (b * b * b);
            jw.add(
                row_offset,
                ParamRef::EllipseA(*ell),
                lx * cos_phi * du_da + ly * sin_phi * du_da,
            );
            jw.add(
                row_offset,
                ParamRef::EllipseB(*ell),
                lx * (-sin_phi) * dv_db + ly * cos_phi * dv_db,
            );
            // Angle partials: ∂U/∂phi = ku·v, ∂V/∂phi = -kv·u, plus rotation.
            let du_dphi = ku * v;
            let dv_dphi = -kv * u;
            let dgx_dphi = -sin_phi * uu + cos_phi * du_dphi - cos_phi * vv - sin_phi * dv_dphi;
            let dgy_dphi = cos_phi * uu + sin_phi * du_dphi - sin_phi * vv + cos_phi * dv_dphi;
            jw.add(
                row_offset,
                ParamRef::EllipsePhi(*ell),
                lx * dgx_dphi + ly * dgy_dphi,
            );
        }
        Constraint::EllipseAxisA(ell, _target) => {
            // r = a - target.
            jw.add(row_offset, ParamRef::EllipseA(*ell), 1.0);
        }
        Constraint::EllipseAxisB(ell, _target) => {
            // r = b - target.
            jw.add(row_offset, ParamRef::EllipseB(*ell), 1.0);
        }
        Constraint::EllipseAngle(ell, target) => {
            // r = sin(phi - target) → ∂r/∂phi = cos(phi - target).
            let (_center, _a, _b, phi) = snap.ellipse(*ell);
            jw.add(row_offset, ParamRef::EllipsePhi(*ell), (phi - target).cos());
        }
        Constraint::EqualEllipseRadii(e1, e2) => {
            // r0 = a1 - a2, r1 = b1 - b2. `add` so a self-pair cancels.
            jw.add(row_offset, ParamRef::EllipseA(*e1), 1.0);
            jw.add(row_offset, ParamRef::EllipseA(*e2), -1.0);
            let row1 = row_offset + 1;
            jw.add(row1, ParamRef::EllipseB(*e1), 1.0);
            jw.add(row1, ParamRef::EllipseB(*e2), -1.0);
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::iter_on_single_items)]
mod tests;
