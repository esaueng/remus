//! Continuous chart traces of an exact unequal perpendicular cylinder
//! section on both of its supporting cylinders.
//!
//! No `Curve2D` represents these traces and none is stored: each oriented
//! use of a stored section edge derives its trace on demand from the edge's
//! defining data, the incident cylinder's own chart and the use's interval
//! and direction ([`ChartTrace::on_support`], read through the
//! `cylinder_trace_*` methods of
//! [`PerpendicularCylinderSectionCurve`]). A chart is a support only when the
//! exact construction would build this very carrier on it: the stored radius
//! and axis (either sign) bit for bit, and its axis line passing exactly
//! through the stored centre (decided without rounding, so an origin slid
//! along the line stays a support and one a rounding unit off it does not,
//! even where its line would cross the other support's within rounding of
//! the centre).
//!
//! Let `r < R` be the radii, `S` the smaller cylinder's stored axis, `L` the
//! larger's, `C` the crossing and `σ = ±1` the loop (`side = σS`). The carrier
//! is `P(t) = C + r cos t L + r sin t (S×L) + σ h(t) S` with
//! `h = hypot(g, r cos t)`, `g² = (R − r)(R + r)`.
//!
//! A chart's axis `A` is its support's axis or its negation, `A = αS` on the
//! smaller cylinder and `A = αL` on the larger (`α = ±1`, the axial sign).
//!
//! * Smaller cylinder, chart `(x, y, A)` at origin `O`: `(L, S×L, S)` is
//!   right-handed, so the chart angle is `u = φ + εt` (`φ` the chart angle of
//!   `L`, `ε = ±1` the chart's handedness about `S`, which counts `α`) and the
//!   height is `v = κ + ασh(t)`, `κ = (C − O)·A`. The trace winds once per
//!   period.
//! * Larger cylinder, chart `(x, y, A)`: the radial part is
//!   `r sin t (S×L) + σh S = R(cos ψ (S×L) + sin ψ S)` and `(S×L, S, L)` is
//!   right-handed, so `u = θ + εψ`, `ψ = atan2(σh, r sin t)`, with `θ` the
//!   chart angle of `S×L` and `ε` the chart's handedness about `L`, and
//!   `v = λ + αr cos t`, `λ = (C − O)·A`. Since
//!   `h ≥ g > 0`, `ψ` stays in one open half-turn (`σ sin ψ > 0`): the trace
//!   does not wind, and `R cos ψ = r sin t`. Its extremes are
//!   `ψ_a = atan2(σg, r)` at `t ≡ π/2` and `ψ_b = atan2(σg, −r)` at
//!   `t ≡ −π/2`; a seam a depth `δ` inside the range past either is met at
//!   `τ = 2 asin √(sin²(δ/2) + (g / 2r) sin δ)` either side of it, a form
//!   that does not cancel as `δ → 0` (from `cos τ = cos δ − (g/r) sin δ`).
//!
//! Derivatives: `dv/dt = ασh'`, `h' = −r² sin t cos t / h` on the smaller
//! chart; `dψ/dt = −σ r cos t / h` (so `|dψ/dt| ≤ 1`) and `dv/dt = −αr sin t`
//! on the larger. Both give the same speed:
//! `r² + h'² = R² ψ'² + r² sin² t`.
//!
//! A use is the carrier interval traversed from `start` to `end` (reversed
//! when `end < start`, unwrapped, at most one period, within
//! [`PARAMETER_LIMIT`] of zero). A whole turn anchored off zero may subtract
//! to a rounding over the period, as the topology's closed-turn domain
//! allows ([`TURN_ROUNDOFF`]); deciding that such a trim is a closed turn
//! is the caller's. Its angle is lifted by one constant shift
//! (a multiple of 2π, or within rounding of one) so it starts in `[0, 2π)`
//! and stays continuous, which is where chart seams show up as multiples of
//! 2π, to rounding. That shift is display only: a start a rounding below a
//! seam is lifted onto `0`, but the seams are placed by the chart's own
//! angle, and a crossing within rounding of an end is kept only if the
//! stored chart does not put it outside the use (see
//! [`TraceUse::seam_events`]).
//!
//! # Envelopes are estimates
//!
//! Every pad here (`64 ε` of the chart's scale for a height; that over the
//! chart radius plus `64 ε` of the angle's size, and on the smaller chart of
//! the parameter's, for an angle) is a stated rounding model of how far the
//! closed forms in the stored fields can sit from the stored chart. It is
//! generous and held to the stored chart by the tests, but it is not proved:
//! the [`EstimatedBox`] and the touch classification of [`SeamEvent`] are
//! estimates. Use them to size searches and to keep undecided cases undecided,
//! never to prove that a trace misses a seam, a point or another curve. The
//! same holds for any distance measured from sampled trace points.
//!
//! # Acceptance
//!
//! A trace is refused (`None`), not degraded, unless its chart resolves it: the
//! worst chart point envelope (height pad plus the chart radius times the angle
//! pad at the largest angle and parameter a use reaches) must be at most
//! `2⁻²⁰ r` (so the chart's scale, its origin counted, may reach about half the
//! qualification's limit `r / √ε`: the height and the angle each charge `64 ε`
//! of it) and at most a sixteenth of the gap `g`, so the two loops, at least
//! `2g` apart in either chart, stay many envelopes apart. A chart origin far
//! along its axis, whose heights cannot tell the loops apart, is refused there
//! while the other support's chart may still be accepted. A chart frame more
//! than [`FRAME_SKEW`] off orthonormal is refused too: the closed forms read
//! its angle and height by projection.

use super::super::AxisExpansion;
use super::Carrier;
use super::edge_carrier::PerpendicularCylinderSectionCurve;
#[cfg(test)]
use super::{PerpendicularCylinderSection, exact_perpendicular_cylinder_sections};
use crate::compact_sort::CompactSort;
use crate::surfaces::CylindricalSurface;
use crate::vec::{Point3, Vec3};
use std::cmp::Ordering;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

const EPS: f64 = f64::EPSILON;

/// The largest carrier parameter magnitude a use may hold: its own period
/// and three more either way. Beyond it a parameter's ulp, and the size of
/// the shift lifting it, would cost the lift more than its envelope; chart
/// angles passed to [`TraceUse::parameter`] share the limit.
pub(super) const PARAMETER_LIMIT: f64 = 4.0 * TAU;

/// How far past one period a use's span may round: a whole turn anchored
/// off zero (`a + 2π − a`) can subtract to a few units over `2π`. The same
/// allowance as the topology's closed-turn domain, in either direction.
const TURN_ROUNDOFF: f64 = 4.0 * EPS * TAU;

/// The largest lifted angle magnitude a use reaches: it starts in
/// `[0, 2π)` and moves at most a period (and its rounding).
const ANGLE_LIMIT: f64 = 2.0 * TAU;

/// The worst chart point envelope an accepted trace may have, per unit of
/// the smaller radius: `2⁻²⁰ = 64 √ε`.
const RESOLUTION: f64 = 1.0 / 1_048_576.0;

/// How many worst chart point envelopes the gap must hold.
const LOOP_CLEARANCE: f64 = 16.0;

/// How far a chart frame may sit from orthonormal (each axis's length from
/// one, each pair's dot product from zero): a few rounding units, as
/// [`crate::frame::Frame3`] builds frames, well inside the angle envelope's
/// `64 ε`.
const FRAME_SKEW: f64 = 32.0 * EPS;

/// Which supporting cylinder of the pair a trace lives on.
#[cfg(test)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Support {
    Run,
    Branch,
}

/// Whether the trace's chart belongs to the smaller or the larger cylinder.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Role {
    Small,
    Large,
}

/// One section's analytic trace in one support's own chart.
#[derive(Debug, Clone, Copy)]
pub(super) struct ChartTrace {
    pub(super) role: Role,
    /// Chart angle of `L` (smaller chart) or `S×L` (larger chart).
    phase: f64,
    /// ±1: the chart's handedness about its axis.
    turn: f64,
    /// Chart height of the crossing.
    offset: f64,
    /// ±1: on the smaller chart the height's sign `ασ`; on the larger the
    /// loop `σ` (`side = σS`).
    sigma: f64,
    /// ±1: the chart axis's sign `α` against its support's axis. Read on the
    /// larger chart only; on the smaller it is folded into `sigma`.
    axial: f64,
    small: f64,
    large: f64,
    gap: f64,
    /// Rounding envelope of a height, and the angle envelope before the
    /// angle's own magnitude is charged (estimates, see the module notes).
    pub(super) length_pad: f64,
    angle_pad: f64,
    /// The stored chart's `y` axis read against the stored carrier's offset
    /// from the chart origin, `u`, `v` and `side`: each dot product with the
    /// sum of its products' magnitudes (see [`Self::seam_side`]).
    probe: [(f64, f64); 4],
    /// The chart ordinate is a nonzero multiple of sin(t) alone.
    sine_only: bool,
}

/// A conservative *estimate* of a chart box: lifted angle and height
/// ranges, widened by the stated rounding envelope. Not a certified bound:
/// never use it to prove that the trace misses anything.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct EstimatedBox {
    pub(super) angle: (f64, f64),
    pub(super) height: (f64, f64),
}

/// Where a use meets its chart's seam, at a lifted angle that is a multiple
/// of 2π.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum SeamEvent {
    /// The lift passes the seam here: on the smaller chart always (its angle
    /// moves at unit rate), on the larger when the seam lies more than the
    /// envelope inside the trace's angle range.
    Crossing(f64),
    /// The larger chart's lift comes within its envelope of the seam at an
    /// extreme of the angle (`at`, clamped to the use): a tangency, or a
    /// near tangency the envelope cannot decide. One event, never two: the
    /// stored chart may touch, miss, or cross twice, but only inside
    /// `window` (clipped to the use), over which the lift stays within the
    /// envelope's reach of the seam.
    Touch { at: f64, window: (f64, f64) },
}

impl SeamEvent {
    /// The event's carrier parameter.
    pub(super) const fn parameter(&self) -> f64 {
        match *self {
            Self::Crossing(t) | Self::Touch { at: t, .. } => t,
        }
    }
}

/// A trace over one oriented carrier interval, with its continuous lift:
/// the angle starts in `[0, 2π)`.
#[derive(Debug, Clone, Copy)]
pub(super) struct TraceUse {
    pub(super) trace: ChartTrace,
    pub(super) start: f64,
    pub(super) end: f64,
    shift: f64,
    /// The trace's angle pad with, on the smaller chart, the parameters' own
    /// size charged.
    angle_pad: f64,
}

/// The defining values a trace reads: the crossing, both unit axes, the
/// loop sign, the radii `r < R` and the gap `g`.
struct Frame {
    center: Point3,
    /// The stored carrier's centre, `u = rL`, `v = r(S×L)` and `side = σS`,
    /// which the stored chart's own seam side is read from.
    carrier: (Point3, [Vec3; 3]),
    small_axis: Vec3,
    large_axis: Vec3,
    sigma: f64,
    small: f64,
    large: f64,
    gap: f64,
}

#[cfg(test)]
fn same_carrier(a: &Carrier, b: &Carrier) -> bool {
    let bits = |c: &Carrier| match c {
        Carrier::Ellipse(_) => None,
        Carrier::Quartic {
            center,
            u,
            v,
            side,
            radius,
            gap,
        } => {
            let mut out = [0_u64; 14];
            let all = center.0.iter().chain(&u.0).chain(&v.0).chain(&side.0);
            for (slot, x) in out.iter_mut().zip(all.chain([radius, gap])) {
                *slot = x.to_bits();
            }
            Some(out)
        }
    };
    bits(a).is_some_and(|x| Some(x) == bits(b))
}

/// Wrap an angle difference into `(−π, π]`.
#[cfg(test)]
pub(super) fn wrap(a: f64) -> f64 {
    let w = a.rem_euclid(TAU);
    if w > PI { w - TAU } else { w }
}

/// Whether `[lo, hi]`, widened by `slack`, holds a parameter congruent to
/// `target` modulo 2π. Errs towards yes.
fn reaches(lo: f64, hi: f64, target: f64, slack: f64) -> bool {
    representatives(lo - slack, hi + slack, target)
        .next()
        .is_some()
}

/// `t − j·2π` for a whole `j` (with the float period `2π`), rounded, and a
/// bound on that rounding: the exact errors of the product and of the
/// difference, so an exact reduction (`2π − 2π`, any `j = 0`) costs nothing.
fn reduced(t: f64, j: f64) -> (f64, f64) {
    let p = j * TAU;
    let p_err = j.mul_add(TAU, -p);
    let x = t - p;
    let back = x - t;
    let x_err = (t - (x - back)) + (-p - back);
    (x, x_err.abs() + p_err.abs())
}

/// Whether `point` lies exactly on the line through `origin` along `axis`:
/// every component of `(point − origin) × axis` is exactly zero, each of
/// its four products kept whole in an expansion. Tried at the stored scale,
/// then rescaled by a power of two when every coordinate rescales exactly;
/// `None` (undecided) when a product leaves the exact range at both.
fn on_axis_line(origin: Point3, axis: Vec3, point: Point3) -> Option<bool> {
    let exact = |unit: f64| -> Option<bool> {
        for i in 0..3 {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            let mut cross = AxisExpansion::default();
            cross.add_product(point.0[j] / unit, axis.0[k])?;
            cross.add_product(-origin.0[j] / unit, axis.0[k])?;
            cross.add_product(-point.0[k] / unit, axis.0[j])?;
            cross.add_product(origin.0[k] / unit, axis.0[j])?;
            if !cross.0.is_empty() {
                return Some(false);
            }
        }
        Some(true)
    };
    exact(1.0).or_else(|| {
        let coords = || origin.0.into_iter().chain(point.0);
        let largest = coords().fold(0.0, |m: f64, c| m.max(c.abs()));
        // A normal power of two at or below the largest coordinate.
        let unit = f64::from_bits(largest.to_bits() & 0x7ff0_0000_0000_0000);
        let lossless = coords().all(|c| ((c / unit) * unit).to_bits() == c.to_bits());
        (unit >= f64::MIN_POSITIVE && lossless)
            .then(|| exact(unit))
            .flatten()
    })
}

/// The parameters in `[lo, hi]` (under two periods wide)
/// congruent to `base` modulo 2π.
fn representatives(lo: f64, hi: f64, base: f64) -> impl Iterator<Item = f64> {
    let k = ((lo - base) / TAU).ceil();
    [k - 1.0, k, k + 1.0, k + 2.0]
        .into_iter()
        .map(move |k| k.mul_add(TAU, base))
        .filter(move |t| (lo..=hi).contains(t))
}

/// The offset from an extreme of the larger chart's angle at which a seam
/// a depth `delta ≥ 0` inside the angle range is met.
fn seam_offset(delta: f64, gap: f64, small: f64) -> f64 {
    let half = (0.5 * delta).sin();
    let x = half.mul_add(half, (0.5 * gap / small) * delta.sin());
    2.0 * x.clamp(0.0, 1.0).sqrt().asin()
}

impl ChartTrace {
    /// The trace of `section` on `support`, or `None` unless `section` is an
    /// unequal-radius carrier of exactly this `(run, branch)` pair (in either
    /// operand order), the chart frame is orthonormal to rounding, every
    /// stored field is finite and the chart resolves the trace (see the
    /// module's acceptance notes).
    #[cfg(test)]
    pub(super) fn new(
        run: &CylindricalSurface,
        branch: &CylindricalSurface,
        section: &PerpendicularCylinderSection,
        support: Support,
    ) -> Option<Self> {
        let Carrier::Quartic {
            center,
            u,
            v,
            side,
            radius,
            gap,
        } = section.carrier
        else {
            return None;
        };
        let ours = |a, b| {
            exact_perpendicular_cylinder_sections(a, b)
                .ok()
                .flatten()
                .is_some_and(|s| s.iter().any(|s| same_carrier(&s.carrier, &section.carrier)))
        };
        if !ours(run, branch) && !ours(branch, run) {
            return None;
        }
        let branch_smaller = branch.radius() < run.radius();
        let (small, large) = if branch_smaller {
            (branch, run)
        } else {
            (run, branch)
        };
        let sigma = if side == small.axis() {
            1.0
        } else if side == -small.axis() {
            -1.0
        } else {
            return None;
        };
        let (chart, role) = match (support, branch_smaller) {
            (Support::Branch, true) | (Support::Run, false) => (small, Role::Small),
            _ => (large, Role::Large),
        };
        let frame = Frame {
            center,
            carrier: (center, [u, v, side]),
            small_axis: small.axis(),
            large_axis: large.axis(),
            sigma,
            small: radius,
            large: large.radius(),
            gap,
        };
        Self::on_chart(&frame, chart, role)
    }

    /// The trace of a stored section edge's carrier in `chart`, or `None`
    /// unless `chart` is one of its two supports exactly: its radius is the
    /// stored small or large radius bit for bit, its axis that support's
    /// stored axis or its exact negation, and its axis line passes through
    /// the stored centre exactly (so it meets the other support's axis line
    /// there). Incidence is decided without rounding: an origin slid along
    /// the line is the same support, one rounded off it is refused, not
    /// snapped, even when the two lines would cross within rounding of the
    /// centre. The chart must also be orthonormal to rounding and resolve
    /// the trace (see the module's acceptance notes).
    pub(super) fn on_support(
        curve: &PerpendicularCylinderSectionCurve,
        chart: &CylindricalSurface,
    ) -> Option<Self> {
        let Carrier::Quartic {
            center,
            u,
            v,
            side,
            gap,
            ..
        } = curve.section().carrier
        else {
            return None;
        };
        let d = curve.data();
        let radius = chart.radius().to_bits();
        let (role, own) = if radius == d.small_radius.to_bits() {
            (Role::Small, d.small_axis)
        } else if radius == d.large_radius.to_bits() {
            (Role::Large, d.large_axis)
        } else {
            return None;
        };
        let bits = |v: Vec3| v.0.map(f64::to_bits);
        let axis = bits(chart.axis());
        if axis != bits(own) && axis != bits(-own) {
            return None;
        }
        // The other support's line runs through the stored centre, exactly
        // perpendicular to this axis (validated with the data); this chart's
        // line must hold the centre exactly too. A rounded crossing would
        // accept a line a rounding unit beside it whenever the two lines
        // meet within rounding of the centre.
        if on_axis_line(chart.origin(), chart.axis(), d.center) != Some(true) {
            return None;
        }
        let frame = Frame {
            center: d.center,
            carrier: (center, [u, v, side]),
            small_axis: d.small_axis,
            large_axis: d.large_axis,
            sigma: d.side.sign(),
            small: d.small_radius,
            large: d.large_radius,
            gap,
        };
        Self::on_chart(&frame, chart, role)
    }

    /// The trace of `frame` in `chart`, a cylinder of the `role` radius
    /// whose axis is that support's axis or its negation (checked).
    fn on_chart(frame: &Frame, chart: &CylindricalSurface, role: Role) -> Option<Self> {
        let (x, y, axis) = (chart.x_axis(), chart.y_axis(), chart.axis());
        let o = chart.origin();
        let stored = frame.center.0.iter().chain(&o.0).chain(&x.0).chain(&y.0);
        if !stored.chain(&axis.0).all(|c| c.is_finite()) {
            return None;
        }
        let skews = [
            x.length() - 1.0,
            y.length() - 1.0,
            axis.length() - 1.0,
            x.dot(y),
            x.dot(axis),
            y.dot(axis),
        ];
        if !skews.iter().all(|s| s.abs() <= FRAME_SKEW) {
            return None;
        }
        let (own, reference) = match role {
            Role::Small => (frame.small_axis, frame.large_axis),
            Role::Large => (frame.large_axis, frame.small_axis.cross(frame.large_axis)),
        };
        let axial = if axis == own {
            1.0
        } else if axis == -own {
            -1.0
        } else {
            return None;
        };
        let handed = x.cross(y).dot(axis);
        if handed.is_nan() || handed.abs() < 0.5 {
            return None;
        }
        let scale = frame
            .center
            .0
            .iter()
            .chain(&o.0)
            .fold(frame.large, |s, c| s.max(c.abs()));
        let rho = chart.radius();
        let read = |w: Vec3| {
            let size: f64 = w.0.iter().zip(&y.0).map(|(a, b)| (a * b).abs()).sum();
            (w.dot(y), size)
        };
        let (carrier_center, [u, v, side]) = frame.carrier;
        let offset = carrier_center - o;
        let probe = [read(offset), read(u), read(v), read(side)];
        // Prove the other terms vanish from the factors themselves.
        // Even a sum of absolute products can underflow to zero.
        let sine_only = [offset, u, side]
            .iter()
            .all(|w| w.0.iter().zip(&y.0).all(|(&a, &b)| a == 0.0 || b == 0.0))
            && probe[2].0.is_normal()
            && probe[2].0.abs() > 16.0 * EPS * probe[2].1;
        let trace = Self {
            role,
            phase: reference.dot(y).atan2(reference.dot(x)),
            turn: handed.signum() * axial,
            offset: (frame.center - o).dot(axis),
            sigma: match role {
                Role::Small => frame.sigma * axial,
                Role::Large => frame.sigma,
            },
            axial,
            small: frame.small,
            large: frame.large,
            gap: frame.gap,
            length_pad: 64.0 * EPS * scale,
            angle_pad: 64.0 * EPS * (scale / rho),
            probe,
            sine_only,
        };
        // The worst chart point envelope over every use.
        let worst = 64.0f64.mul_add(EPS * (ANGLE_LIMIT + PARAMETER_LIMIT), trace.angle_pad);
        let reach = rho.mul_add(worst, trace.length_pad);
        let fields = [
            trace.phase,
            trace.offset,
            trace.large,
            frame.small,
            frame.gap,
            reach,
        ];
        (fields.iter().all(|f| f.is_finite())
            && reach <= RESOLUTION * frame.small
            && LOOP_CLEARANCE * reach <= frame.gap)
            .then_some(trace)
    }

    /// The side of its seam the stored chart puts the stored carrier's point
    /// at `t`, read `j` float periods back (as a closed turn identifies its
    /// ends, so `2π` reads as `0`): how that point's `y` coordinate in the
    /// chart compares with zero, `None` when its rounding cannot decide it,
    /// with a rounded zero always undecided.
    ///
    /// The coordinate is `(C − O)·y + cos t (u·y) + sin t (v·y) + h (side·y)`
    /// over the stored fields. Its bound charges every product, sum, sine,
    /// cosine and `hypot` a rounding unit of its size (each dot product the
    /// sum of its products' magnitudes) sixteen times over, and the reduced
    /// parameter's rounding at the coordinate's largest rate. Near the seam
    /// the point lies on the chart's `+x` side, so this sign is the side of
    /// the seam ray itself: no closed-form angle, phase or root is read.
    fn seam_side(&self, t: f64, j: f64) -> Option<Ordering> {
        let (x, moved) = reduced(t, j);
        let (s, c) = x.sin_cos();
        let h = self.gap.hypot(self.small * c);
        let [d, u, v, w] = self.probe;
        let y = h.mul_add(w.0, s.mul_add(v.0, c.mul_add(u.0, d.0)));
        let size = h.mul_add(w.1, s.abs().mul_add(v.1, c.abs().mul_add(u.1, d.1)));
        // |dy/dt| ≤ |u·y| + |v·y| + |h'| |side·y|, with |h'| ≤ r.
        let rate = self.small.mul_add(w.1, u.1 + v.1);
        let bound = (16.0 * EPS).mul_add(size, 2.0 * moved * rate);
        let decided = y.abs() > bound;
        if decided { y.partial_cmp(&0.0) } else { None }
    }

    /// The larger chart's touch threshold: the angle envelope at the
    /// largest lifted angle, so every use of the trace classifies a seam
    /// near an extreme alike, whichever multiple of 2π it lifts it to.
    pub(super) fn seam_envelope(&self) -> f64 {
        64.0f64.mul_add(EPS * ANGLE_LIMIT, self.angle_pad)
    }

    fn h(&self, t: f64) -> f64 {
        self.gap.hypot(self.small * t.cos())
    }

    /// The lift variable: `t` on the smaller chart, `ψ(t)` on the larger.
    fn lift(&self, t: f64) -> f64 {
        match self.role {
            Role::Small => t,
            Role::Large => (self.sigma * self.h(t)).atan2(self.small * t.sin()),
        }
    }

    /// The chart angle of a lift value, before any 2π shift.
    fn angle_of(&self, lift: f64) -> f64 {
        self.turn.mul_add(lift, self.phase)
    }

    fn height(&self, t: f64) -> f64 {
        match self.role {
            Role::Small => self.sigma.mul_add(self.h(t), self.offset),
            Role::Large => (self.axial * self.small).mul_add(t.cos(), self.offset),
        }
    }

    /// `(du/dt, dv/dt)` in the chart, analytically.
    #[cfg(test)]
    pub(super) fn rates(&self, t: f64) -> (f64, f64) {
        let (s, c) = t.sin_cos();
        let h = self.h(t);
        let x = self.small * c;
        match self.role {
            Role::Small => (self.turn, self.sigma * (-self.small * s * (x / h))),
            Role::Large => (
                -self.turn * self.sigma * (x / h),
                -self.axial * self.small * s,
            ),
        }
    }

    /// The trace over the carrier interval from `start` to `end`: `None`
    /// unless both are within [`PARAMETER_LIMIT`] of zero (so not NaN or
    /// infinite) and the span is positive and at most a period, or a
    /// closed turn's rounding ([`TURN_ROUNDOFF`]) over it, either way.
    pub(super) fn over(&self, start: f64, end: f64) -> Option<TraceUse> {
        let span = (end - start).abs();
        let held = start.abs() <= PARAMETER_LIMIT && end.abs() <= PARAMETER_LIMIT;
        if !held || span <= 0.0 || span > TAU + TURN_ROUNDOFF {
            return None;
        }
        // The angle is under π + PARAMETER_LIMIT, so the floor is off by at
        // most one either way, and the trial sums are exact to rounding.
        let raw = self.angle_of(self.lift(start));
        let k = -(raw / TAU).floor();
        // Within rounding below a seam no multiple lands the start in
        // [0, 2π): the sum rounds up to 2π, or one multiple less leaves it a
        // rounding below 0 (a tiny `raw` also floors as −0). Read that start
        // on the seam: `−raw` is within rounding of a multiple of 2π and
        // lands it on exactly 0. Either way the one constant shift keeps the
        // lift continuous over the use.
        let shift = [k, k + 1.0, k - 1.0]
            .into_iter()
            .map(|k| k * TAU)
            .find(|&s| (0.0..TAU).contains(&(raw + s)))
            .unwrap_or(-raw);
        // The smaller chart's angle is the parameter itself, so the
        // parameter's size is charged there; the larger chart's reads the
        // parameter only through its sine and cosine.
        let size = match self.role {
            Role::Small => start.abs().max(end.abs()),
            Role::Large => 0.0,
        };
        let used = TraceUse {
            trace: *self,
            start,
            end,
            shift,
            angle_pad: 64.0f64.mul_add(EPS * size, self.angle_pad),
        };
        let b = used.estimated_box();
        let corners = [b.angle.0, b.angle.1, b.height.0, b.height.1];
        corners.iter().all(|c| c.is_finite()).then_some(used)
    }
}

impl TraceUse {
    /// The interval as `(lo, hi)`, whatever the direction.
    pub(super) fn interval(&self) -> (f64, f64) {
        (self.start.min(self.end), self.start.max(self.end))
    }

    fn forward(&self) -> bool {
        self.end > self.start
    }

    /// The lifted chart point `(u, v)` at carrier parameter `t`.
    pub(super) fn at(&self, t: f64) -> (f64, f64) {
        let tr = &self.trace;
        (tr.angle_of(tr.lift(t)) + self.shift, tr.height(t))
    }

    /// The estimated angle envelope at a lifted angle `u`: the trace's own,
    /// the use's parameter size (smaller chart) and `u`'s size charged.
    pub(super) fn angle_envelope(&self, u: f64) -> f64 {
        64.0f64.mul_add(EPS * u.abs(), self.angle_pad)
    }

    /// The range of each coordinate over the interval in the stored fields,
    /// read off its endpoints and the critical parameters it holds, with no
    /// envelope. Critical parameters within rounding of an end count as
    /// held, which only widens it.
    fn range(&self) -> ((f64, f64), (f64, f64)) {
        let tr = &self.trace;
        let (lo, hi) = self.interval();
        let slack = 4.0 * EPS * (lo.abs() + hi.abs() + TAU);
        let hits = |target| reaches(lo, hi, target, slack);
        let order = |a: f64, b: f64| (a.min(b), a.max(b));
        let (ca, cb) = (lo.cos(), hi.cos());
        match tr.role {
            Role::Small => {
                let c_max = if hits(0.0) || hits(PI) {
                    1.0
                } else {
                    ca.abs().max(cb.abs())
                };
                let c_min = if hits(FRAC_PI_2) || hits(-FRAC_PI_2) {
                    0.0
                } else {
                    ca.abs().min(cb.abs())
                };
                let h = |c: f64| tr.sigma.mul_add(tr.gap.hypot(tr.small * c), tr.offset);
                (
                    order(self.at(lo).0, self.at(hi).0),
                    order(h(c_min), h(c_max)),
                )
            }
            Role::Large => {
                let c_max = if hits(0.0) { 1.0 } else { ca.max(cb) };
                let c_min = if hits(PI) { -1.0 } else { ca.min(cb) };
                let psi_at = |target: f64, sign: f64| {
                    if hits(target) {
                        (tr.sigma * tr.gap).atan2(sign * tr.small)
                    } else {
                        let pick = if sign * lo.sin() >= sign * hi.sin() {
                            lo
                        } else {
                            hi
                        };
                        tr.lift(pick)
                    }
                };
                let (top, bottom) = (psi_at(FRAC_PI_2, 1.0), psi_at(-FRAC_PI_2, -1.0));
                let height = |c: f64| (tr.axial * tr.small).mul_add(c, tr.offset);
                (
                    order(
                        tr.angle_of(top) + self.shift,
                        tr.angle_of(bottom) + self.shift,
                    ),
                    order(height(c_min), height(c_max)),
                )
            }
        }
    }

    /// An estimated box holding the trace over the interval: [`Self::range`]
    /// widened by the stated envelope (heights by `64 ε` of the larger of
    /// the crossing, the chart origin and `R`; angles by that over the chart
    /// radius and `64 ε` of the angle's size, and on the smaller chart of the
    /// parameters'). An
    /// estimate, not a certified bound: see the module notes.
    pub(super) fn estimated_box(&self) -> EstimatedBox {
        let (angle, height) = self.range();
        let angle_pad = self.angle_envelope(angle.0.abs().max(angle.1.abs()));
        let length_pad = self.trace.length_pad;
        EstimatedBox {
            angle: (angle.0 - angle_pad, angle.1 + angle_pad),
            height: (height.0 - length_pad, height.1 + length_pad),
        }
    }

    /// Where the use meets its chart's seam, in the use's direction. Every
    /// multiple of 2π within a period of the unwidened angle range is tried
    /// (the estimated box sizes nothing here). On the smaller chart each is
    /// a crossing. On the larger chart the seam's depth inside the trace's
    /// angle range is measured from the nearer extreme of the range: beyond
    /// the envelope inside it is two crossings, read from the extreme with
    /// [`seam_offset`] (never from `asin` of a cosine, which splits a touch
    /// into two roots `~√ε` apart); within the envelope either side it is
    /// one [`SeamEvent::Touch`] at the extreme; beyond it outside, nothing.
    /// The envelope is [`ChartTrace::seam_envelope`], the same in every use.
    /// Seams are placed by the chart's own angle (a multiple of 2π less the
    /// phase), never by the use's display shift, so a start lifted onto `0`
    /// from a rounding below a seam does not move the seam onto it.
    /// A crossing is kept when its parameter lies in the use beyond its own
    /// rounding of either end; beyond that rounding outside an end it is
    /// dropped, however short the use. On the smaller chart that rounding is
    /// charged to the sizes the seam's lift is computed from (none when they
    /// cancel exactly, so a seam at `t = 0` is no crossing of a use from
    /// `1e-15`); on the larger, whose crossings are read through closed-form
    /// angles, to a period besides. Within that rounding of an end, the
    /// stored chart's own side of its seam at that end decides
    /// ([`Self::certified`]): outside, dropped; exactly on it, read on that
    /// end; undecided, read on that end.
    pub(super) fn seam_events(&self) -> Vec<SeamEvent> {
        let tr = &self.trace;
        let (lo, hi) = self.interval();
        let slack = 4.0 * EPS * (lo.abs() + hi.abs() + TAU);
        // The stored chart's own angles: the display shift, which may be a
        // rounding off a multiple of 2π (a start just below a seam), only
        // sizes the search and never places a seam.
        let ((a, b), _) = self.range();
        let (a, b) = (a - self.shift, b - self.shift);
        let mut events = Vec::new();
        // The range is at most a period wide: five multiples at most.
        let (first, last) = ((a / TAU).floor() - 1.0, (b / TAU).ceil() + 1.0);
        let multiples = (0..6).map(|i| first + f64::from(i));
        for m in multiples.take_while(|&m| m <= last) {
            // The lift value where the chart's angle is m 2π: the product and
            // the subtraction each round once, by at most half a unit of
            // their results (an exact one costs nothing).
            let turned = m * TAU;
            let lift = tr.turn * (turned - tr.phase);
            match tr.role {
                Role::Small => {
                    // Twice those roundings: the lifted angle `at` reads at
                    // `t` rounds as often. The angle moves with `t` at the
                    // chart's handedness.
                    let err = 2.0 * EPS * (turned.abs() + lift.abs());
                    let after = if tr.turn > 0.0 {
                        Ordering::Greater
                    } else {
                        Ordering::Less
                    };
                    if let Some(t) = self.certified(lift, err, Some(after)) {
                        events.push(SeamEvent::Crossing(t));
                    }
                }
                Role::Large => self.large_seam(lift, slack, &mut events),
            }
        }
        events.compact_sort_by(|p, q| p.parameter().total_cmp(&q.parameter()));
        events.dedup();
        if !self.forward() {
            events.reverse();
        }
        events
    }

    /// The larger chart's events at the seam `ψ = psi`.
    fn large_seam(&self, psi: f64, slack: f64, out: &mut Vec<SeamEvent>) {
        let tr = &self.trace;
        let pad = tr.seam_envelope();
        let (lo, hi) = self.interval();
        let (sg, r) = (tr.sigma * tr.gap, tr.small);
        // Depths inside the range past ψ_a (t ≡ π/2) and ψ_b (t ≡ −π/2).
        let depth_a = tr.sigma * (psi - sg.atan2(r));
        let depth_b = tr.sigma * (sg.atan2(-r) - psi);
        let (extreme, depth) = if depth_a <= depth_b {
            (FRAC_PI_2, depth_a)
        } else {
            (-FRAC_PI_2, depth_b)
        };
        if depth < -pad {
            return;
        }
        if depth <= pad {
            let w = seam_offset(depth + pad, tr.gap, r);
            for t in representatives(lo - slack - w, hi + slack + w, extreme) {
                // Clamped, the window still holds `at` (a touch found only
                // within the slack past an end).
                let at = t.clamp(lo, hi);
                let window = ((t - w).max(lo).min(at), (t + w).min(hi).max(at));
                out.push(SeamEvent::Touch { at, window });
            }
            return;
        }
        let tau = seam_offset(depth, tr.gap, r);
        for base in [extreme - tau, extreme + tau] {
            for t in representatives(lo - slack, hi + slack, base) {
                // Read through closed-form angles up to a period (the
                // extreme, the depth, `seam_offset`), not one linear step:
                // charged a period's rounding besides its own size. The angle
                // moves as `−εσ cos t`: a crossing lies more than the envelope
                // inside the range, so well clear of the extremes, and its
                // direction is undecided only when `cos t` is within that
                // rounding of zero.
                let err = 4.0 * EPS * (t.abs() + TAU);
                let c = t.cos();
                let after = (c.abs() > 2.0 * err)
                    .then(|| (-tr.turn * tr.sigma * c).partial_cmp(&0.0))
                    .flatten();
                if let Some(t) = self.certified(t, err, after) {
                    out.push(SeamEvent::Crossing(t));
                }
            }
        }
    }

    /// A seam crossing computed at `t`, within `err` of the closed form's,
    /// read in the use: `None` when it lies definitely outside; else itself,
    /// clamped to the use, unless an end within `err` of it settles where it
    /// lies against that end. At such an end the stored chart's own side of
    /// the seam ([`ChartTrace::seam_side`], read `t`'s whole periods back)
    /// is compared with `after`, the side the chart's `y` moves to as `t`
    /// grows through the crossing (the chart's angle rising puts it above
    /// zero), and which holds while the crossing stays clear of the larger
    /// chart's extremes: at the lower end already on that side,
    /// or at the upper end still on the other, the crossing lies outside
    /// the use and is dropped. A pure sine near a whole turn instead
    /// gives the crossing parameter directly.
    /// An undecided side, or an undecided direction (`after` is `None`),
    /// keeps the crossing, read on the end, as before.
    fn certified(&self, t: f64, err: f64, after: Option<Ordering>) -> Option<f64> {
        let (lo, hi) = self.interval();
        if !(lo - err <= t && t <= hi + err) {
            return None;
        }
        let at = t.clamp(lo, hi);
        let Some(after) = after else {
            return Some(at);
        };
        let periods = (t / TAU).round();
        // Near a whole turn a pure sine has exactly one possible zero.
        // Compare its parameter directly: r sin(t) can vanish in floating
        // point at both ends even when the trim excludes the crossing.
        let turn = periods * TAU;
        if self.trace.sine_only && (t - turn).abs() < FRAC_PI_2 {
            return (lo..=hi).contains(&turn).then_some(turn);
        }
        let side = |end: f64| self.trace.seam_side(end, periods);
        if (t - err < lo && side(lo) == Some(after))
            || (t + err > hi && side(hi) == Some(after.reverse()))
        {
            return None;
        }
        Some(at)
    }

    /// The parameters of [`Self::seam_events`], a touch counted once.
    #[cfg(test)]
    pub(super) fn seam_roots(&self) -> Vec<f64> {
        self.seam_events()
            .iter()
            .map(SeamEvent::parameter)
            .collect()
    }

    /// The carrier parameter in the interval whose trace point lies within
    /// `tol` of the chart point `(u, v)` (`u` lifted or not), measured as
    /// `|Δv| + ρ|Δu|` with `ρ` the chart radius: an upper bound on the
    /// distance to that section point. The parameter is read in closed form
    /// (`t = ε(u − φ)` on the smaller chart, `atan2(R cos ψ, v − λ)` on the
    /// larger, `α(v − λ)` there with the axial sign) and, outside the
    /// interval, moved to the nearer end. `None`
    /// for a non-finite or negative `tol`, a non-finite `v`, a `u` beyond
    /// [`PARAMETER_LIMIT`] (or NaN), a point of the other loop (wrong sign
    /// of `v − κ` on the smaller chart, of `sin ψ` on the larger) or farther
    /// than `tol`. A point at both ends of a whole period reads as the
    /// start.
    #[cfg(test)]
    pub(super) fn parameter(&self, u: f64, v: f64, tol: f64) -> Option<f64> {
        if !(u.abs() <= PARAMETER_LIMIT && v.is_finite() && (0.0..f64::INFINITY).contains(&tol)) {
            return None;
        }
        let tr = &self.trace;
        let lift = tr.turn * (u - self.shift - tr.phase);
        let (t0, rho) = match tr.role {
            Role::Small => {
                if tr.sigma * (v - tr.offset) <= 0.0 {
                    return None;
                }
                (lift, tr.small)
            }
            Role::Large => {
                let (s, c) = lift.sin_cos();
                if tr.sigma * s <= 0.0 {
                    return None;
                }
                ((tr.large * c).atan2(tr.axial * (v - tr.offset)), tr.large)
            }
        };
        // The first representative of `t0` from `lo`; past `hi`, the nearer
        // end, so a point within rounding of an end is still read there and
        // the distance check alone decides.
        let (lo, hi) = self.interval();
        let first = ((lo - t0) / TAU).ceil().mul_add(TAU, t0).max(lo);
        let t = if first <= hi {
            let second = first + TAU;
            if second <= hi && (second - self.start).abs() < (first - self.start).abs() {
                second
            } else {
                first
            }
        } else if lo - (first - TAU) <= first - hi {
            lo
        } else {
            hi
        };
        let (ut, vt) = self.at(t);
        ((v - vt).abs() + rho * wrap(u - ut).abs() <= tol).then_some(t)
    }
}

/// Derived per-use chart traces of a stored section edge on its supports.
///
/// Nothing is stored and no `Curve2D` stands in: each call derives the trace
/// from [`Self::data`], the cylinder's own chart and the oriented use, and
/// refuses (`None`) whatever it cannot read exactly as the module notes
/// state. The traces are exact closed forms evaluated in floating point;
/// their stated rounding envelopes are estimates, never certificates.
impl PerpendicularCylinderSectionCurve {
    /// The lifted chart point `(u, v)` of `cylinder` at carrier parameter `t`
    /// on the oriented use `start → end` of this carrier (reversed when
    /// `end < start`; at most one period, or a whole turn's rounding past it
    /// as a closed edge's anchored trim may subtract to; within `4·2π` of
    /// zero).
    ///
    /// The lift is continuous over the use and starts in `[0, 2π)`, so the
    /// chart's seams sit at multiples of `2π` (see
    /// [`Self::cylinder_trace_seams`]). On the smaller cylinder the angle
    /// moves at unit rate with `t` and winds once per period; on the larger
    /// it stays within one open half-turn.
    ///
    /// `None` unless `cylinder` is one of the carrier's two supports exactly
    /// (its radius bit for bit, its axis the support's stored axis or its
    /// exact negation, and its axis line holding the stored centre exactly:
    /// an origin slid along that line is kept, one rounded off it is
    /// refused), its frame is orthonormal to rounding, its chart resolves the
    /// trace to within `2⁻²⁰ r` and a sixteenth of the loops' gap, the use is
    /// as above, `t` lies in it and the point is finite.
    #[must_use]
    pub fn cylinder_trace_point(
        &self,
        cylinder: &CylindricalSurface,
        (start, end): (f64, f64),
        t: f64,
    ) -> Option<(f64, f64)> {
        let used = ChartTrace::on_support(self, cylinder)?.over(start, end)?;
        let (lo, hi) = used.interval();
        if !(lo..=hi).contains(&t) {
            return None;
        }
        let (u, v) = used.at(t);
        (u.is_finite() && v.is_finite()).then_some((u, v))
    }

    /// Where the oriented use `start → end` meets `cylinder`'s chart seam, in
    /// the use's direction, as `(parameter, window)`, under the conditions
    /// of [`Self::cylinder_trace_point`].
    ///
    /// `window` is `None` for a crossing: the chart's angle passes its seam
    /// there, where the lift is within rounding of a multiple of `2π` (on
    /// the smaller cylinder every meeting, even at an end of the use). A
    /// crossing within rounding of an end is reported only when the
    /// cylinder's own chart does not place that end beyond it: a seam just
    /// outside the use is omitted when the endpoint side is resolved.
    /// If rounding leaves the endpoint side undecided, the crossing
    /// estimate is retained and clamped to the trim.
    ///
    /// `window` is `Some((lo, hi))` for a touch on the larger cylinder: the
    /// seam lies within the trace's rounding envelope of an extreme of its
    /// angle, at `parameter`, and the stored chart may touch it, miss it or
    /// cross it twice, but only within `lo..=hi`. A touch is one event, never
    /// two; the envelope deciding it is an estimate, so a touch is the
    /// undecided case, not a proof that the trace stays on one side.
    #[must_use]
    // A named alias would add a public item for one return type.
    #[allow(clippy::type_complexity)]
    pub fn cylinder_trace_seams(
        &self,
        cylinder: &CylindricalSurface,
        (start, end): (f64, f64),
    ) -> Option<Vec<(f64, Option<(f64, f64)>)>> {
        let used = ChartTrace::on_support(self, cylinder)?.over(start, end)?;
        let events = used.seam_events().into_iter().map(|event| match event {
            SeamEvent::Crossing(t) => (t, None),
            SeamEvent::Touch { at, window } => (at, Some(window)),
        });
        Some(events.collect())
    }
}

#[cfg(test)]
mod tests;

#[cfg(test)]
mod support_tests;
