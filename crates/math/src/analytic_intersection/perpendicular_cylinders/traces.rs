//! Prototype, test-only: continuous chart traces of an exact unequal
//! perpendicular cylinder section on both of its supporting cylinders.
//!
//! Nothing here is reachable outside this crate's tests until a curve-on-
//! surface contract is chosen; no topology, schema or binding uses it.
//!
//! Let `r < R` be the radii, `S` the smaller cylinder's stored axis, `L` the
//! larger's, `C` the crossing and `σ = ±1` the loop (`side = σS`). The carrier
//! is `P(t) = C + r cos t L + r sin t (S×L) + σ h(t) S` with
//! `h = hypot(g, r cos t)`, `g² = (R − r)(R + r)`.
//!
//! * Smaller cylinder, chart `(x, y, S)` at origin `O`: `(L, S×L, S)` is
//!   right-handed, so the chart angle is `u = φ + εt` (`φ` the chart angle of
//!   `L`, `ε = ±1` the chart's handedness about `S`) and the height is
//!   `v = κ + σh(t)`, `κ = (C − O)·S`. The trace winds once per period.
//! * Larger cylinder, chart `(x, y, L)`: the radial part is
//!   `r sin t (S×L) + σh S = R(cos ψ (S×L) + sin ψ S)` and `(S×L, S, L)` is
//!   right-handed, so `u = θ + εψ`, `ψ = atan2(σh, r sin t)`, with `θ` the
//!   chart angle of `S×L`, and `v = λ + r cos t`, `λ = (C − O)·L`. Since
//!   `h ≥ g > 0`, `ψ` stays in one open half-turn (`σ sin ψ > 0`): the trace
//!   does not wind, and `R cos ψ = r sin t`. Its extremes are
//!   `ψ_a = atan2(σg, r)` at `t ≡ π/2` and `ψ_b = atan2(σg, −r)` at
//!   `t ≡ −π/2`; a seam a depth `δ` inside the range past either is met at
//!   `τ = 2 asin √(sin²(δ/2) + (g / 2r) sin δ)` either side of it, a form
//!   that does not cancel as `δ → 0` (from `cos τ = cos δ − (g/r) sin δ`).
//!
//! Derivatives: `dv/dt = σh'`, `h' = −r² sin t cos t / h` on the smaller
//! chart; `dψ/dt = −σ r cos t / h` (so `|dψ/dt| ≤ 1`) and `dv/dt = −r sin t`
//! on the larger. Both give the same speed:
//! `r² + h'² = R² ψ'² + r² sin² t`.
//!
//! A use is the carrier interval traversed from `start` to `end` (reversed
//! when `end < start`, unwrapped, at most one period, within
//! [`PARAMETER_LIMIT`] of zero). Its angle is lifted by one constant shift
//! (a multiple of 2π, or within rounding of one) so it starts in `[0, 2π)`
//! and stays continuous, which is where chart seams show up as multiples of
//! 2π.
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
//! never to prove that a trace misses a seam, a point or another curve.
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
//! while the other support's chart may still be accepted.

use super::{Carrier, PerpendicularCylinderSection, exact_perpendicular_cylinder_sections};
use crate::surfaces::CylindricalSurface;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

const EPS: f64 = f64::EPSILON;

/// The largest carrier parameter magnitude a use may hold: its own period
/// and three more either way. Beyond it a parameter's ulp, and the size of
/// the shift lifting it, would cost the lift more than its envelope; chart
/// angles passed to [`TraceUse::parameter`] share the limit.
pub(super) const PARAMETER_LIMIT: f64 = 4.0 * TAU;

/// The largest lifted angle magnitude a use reaches: it starts in
/// `[0, 2π)` and moves at most a period.
const ANGLE_LIMIT: f64 = 2.0 * TAU;

/// The worst chart point envelope an accepted trace may have, per unit of
/// the smaller radius: `2⁻²⁰ = 64 √ε`.
const RESOLUTION: f64 = 1.0 / 1_048_576.0;

/// How many worst chart point envelopes the gap must hold.
const LOOP_CLEARANCE: f64 = 16.0;

/// Which supporting cylinder of the pair a trace lives on.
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
    /// ±1: the loop, `side = σS`.
    sigma: f64,
    small: f64,
    large: f64,
    gap: f64,
    /// Rounding envelope of a height, and the angle envelope before the
    /// angle's own magnitude is charged (estimates, see the module notes).
    pub(super) length_pad: f64,
    angle_pad: f64,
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
    pub(super) fn new(
        run: &CylindricalSurface,
        branch: &CylindricalSurface,
        section: &PerpendicularCylinderSection,
        support: Support,
    ) -> Option<Self> {
        let Carrier::Quartic {
            center,
            side,
            radius,
            gap,
            ..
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
        let reference = match role {
            Role::Small => large.axis(),
            Role::Large => small.axis().cross(large.axis()),
        };
        let (x, y, axis) = (chart.x_axis(), chart.y_axis(), chart.axis());
        let o = chart.origin();
        let stored = center.0.iter().chain(&o.0).chain(&x.0).chain(&y.0);
        if !stored.chain(&axis.0).all(|c| c.is_finite()) {
            return None;
        }
        let handed = x.cross(y).dot(axis);
        if handed.is_nan() || handed.abs() < 0.5 {
            return None;
        }
        let scale = center
            .0
            .iter()
            .chain(&o.0)
            .fold(large.radius(), |s, c| s.max(c.abs()));
        let rho = chart.radius();
        let trace = Self {
            role,
            phase: reference.dot(y).atan2(reference.dot(x)),
            turn: handed.signum(),
            offset: (center - o).dot(axis),
            sigma,
            small: radius,
            large: large.radius(),
            gap,
            length_pad: 64.0 * EPS * scale,
            angle_pad: 64.0 * EPS * (scale / rho),
        };
        // The worst chart point envelope over every use.
        let worst = 64.0f64.mul_add(EPS * (ANGLE_LIMIT + PARAMETER_LIMIT), trace.angle_pad);
        let reach = rho.mul_add(worst, trace.length_pad);
        let fields = [trace.phase, trace.offset, trace.large, radius, gap, reach];
        (fields.iter().all(|f| f.is_finite())
            && reach <= RESOLUTION * radius
            && LOOP_CLEARANCE * reach <= gap)
            .then_some(trace)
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
            Role::Large => self.small.mul_add(t.cos(), self.offset),
        }
    }

    /// `(du/dt, dv/dt)` in the chart, analytically.
    pub(super) fn rates(&self, t: f64) -> (f64, f64) {
        let (s, c) = t.sin_cos();
        let h = self.h(t);
        let x = self.small * c;
        match self.role {
            Role::Small => (self.turn, self.sigma * (-self.small * s * (x / h))),
            Role::Large => (-self.turn * self.sigma * (x / h), -self.small * s),
        }
    }

    /// The trace over the carrier interval from `start` to `end`: `None`
    /// unless both are within [`PARAMETER_LIMIT`] of zero (so not NaN or
    /// infinite) and the span is positive and at most a period.
    pub(super) fn over(&self, start: f64, end: f64) -> Option<TraceUse> {
        let span = (end - start).abs();
        let held = start.abs() <= PARAMETER_LIMIT && end.abs() <= PARAMETER_LIMIT;
        if !held || span <= 0.0 || span > TAU {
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
                (
                    order(
                        tr.angle_of(top) + self.shift,
                        tr.angle_of(bottom) + self.shift,
                    ),
                    order(
                        tr.small.mul_add(c_min, tr.offset),
                        tr.small.mul_add(c_max, tr.offset),
                    ),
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
    /// Events within rounding of an end are clamped to it.
    pub(super) fn seam_events(&self) -> Vec<SeamEvent> {
        let tr = &self.trace;
        let (lo, hi) = self.interval();
        let slack = 4.0 * EPS * (lo.abs() + hi.abs() + TAU);
        let ((a, b), _) = self.range();
        let mut events = Vec::new();
        // The range is at most a period wide: five multiples at most.
        let (first, last) = ((a / TAU).floor() - 1.0, (b / TAU).ceil() + 1.0);
        let multiples = (0..6).map(|i| first + f64::from(i));
        for m in multiples.take_while(|&m| m <= last) {
            // The lift value where the lifted angle is m 2π.
            let lift = tr.turn * (m.mul_add(TAU, -self.shift) - tr.phase);
            match tr.role {
                Role::Small => {
                    if (lo - slack..=hi + slack).contains(&lift) {
                        events.push(SeamEvent::Crossing(lift.clamp(lo, hi)));
                    }
                }
                Role::Large => self.large_seam(lift, slack, &mut events),
            }
        }
        events.sort_by(|p, q| p.parameter().total_cmp(&q.parameter()));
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
                out.push(SeamEvent::Crossing(t.clamp(lo, hi)));
            }
        }
    }

    /// The parameters of [`Self::seam_events`], a touch counted once.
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
    /// larger) and, outside the interval, moved to the nearer end. `None`
    /// for a non-finite or negative `tol`, a non-finite `v`, a `u` beyond
    /// [`PARAMETER_LIMIT`] (or NaN), a point of the other loop (wrong sign
    /// of `v − κ` on the smaller chart, of `sin ψ` on the larger) or farther
    /// than `tol`. A point at both ends of a whole period reads as the
    /// start.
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
                ((tr.large * c).atan2(v - tr.offset), tr.large)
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

mod tests;
