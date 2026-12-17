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
//!   does not wind, and `R cos ψ = r sin t`.
//!
//! Derivatives: `dv/dt = σh'`, `h' = −r² sin t cos t / h` on the smaller
//! chart; `dψ/dt = −σ r cos t / h` (so `|dψ/dt| ≤ 1`) and `dv/dt = −r sin t`
//! on the larger. Both give the same speed:
//! `r² + h'² = R² ψ'² + r² sin² t`.
//!
//! A use is the carrier interval traversed from `start` to `end` (reversed
//! when `end < start`, unwrapped, at most one period). Its angle is lifted
//! by a multiple of 2π so it starts in `[0, 2π)` and stays continuous, which
//! is where chart seams show up as multiples of 2π.

use super::{Carrier, PerpendicularCylinderSection, exact_perpendicular_cylinder_sections};
use crate::surfaces::CylindricalSurface;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

const EPS: f64 = f64::EPSILON;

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
    /// angle's own magnitude is charged.
    pub(super) length_pad: f64,
    angle_pad: f64,
}

/// A conservative chart box: lifted angle and height ranges.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct ChartBox {
    pub(super) angle: (f64, f64),
    pub(super) height: (f64, f64),
}

/// A trace over one oriented carrier interval, with its continuous lift:
/// the angle starts in `[0, 2π)`, except that a start within rounding below
/// a seam may read a rounding below 0 (no multiple of 2π lands it inside).
#[derive(Debug, Clone, Copy)]
pub(super) struct TraceUse {
    pub(super) trace: ChartTrace,
    pub(super) start: f64,
    pub(super) end: f64,
    shift: f64,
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
    let k = ((lo - slack - target) / TAU).ceil();
    [k - 1.0, k, k + 1.0]
        .into_iter()
        .any(|k| (lo - slack..=hi + slack).contains(&k.mul_add(TAU, target)))
}

impl ChartTrace {
    /// The trace of `section` on `support`, or `None` unless `section` is an
    /// unequal-radius carrier of exactly this `(run, branch)` pair (in either
    /// operand order) and the chart frame is orthonormal to rounding.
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
        let handed = x.cross(y).dot(axis);
        if handed.is_nan() || handed.abs() < 0.5 {
            return None;
        }
        let o = chart.origin();
        let scale = center
            .0
            .iter()
            .chain(&o.0)
            .fold(large.radius(), |s, c| s.max(c.abs()));
        Some(Self {
            role,
            phase: reference.dot(y).atan2(reference.dot(x)),
            turn: handed.signum(),
            offset: (center - o).dot(axis),
            sigma,
            small: radius,
            large: large.radius(),
            gap,
            length_pad: 64.0 * EPS * scale,
            angle_pad: 64.0 * EPS * (scale / chart.radius()),
        })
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

    /// The trace over the carrier interval from `start` to `end`.
    pub(super) fn over(&self, start: f64, end: f64) -> Option<TraceUse> {
        let span = (end - start).abs();
        if !start.is_finite() || !end.is_finite() || span <= 0.0 || span > TAU {
            return None;
        }
        // The floor is off by at most one either way.
        let raw = self.angle_of(self.lift(start));
        let mut k = -(raw / TAU).floor();
        if raw + k * TAU < 0.0 {
            k += 1.0;
        } else if raw + k * TAU >= TAU {
            k -= 1.0;
        }
        Some(TraceUse {
            trace: *self,
            start,
            end,
            shift: k * TAU,
        })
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

    /// A box holding the trace over the interval: the exact range of each
    /// coordinate over the interval in the stored fields, read off its
    /// endpoints and the critical parameters it holds, widened by the
    /// rounding of the evaluation and of the carrier's distance from the
    /// chart's axis (`64 ε` of the larger of the crossing, the chart origin
    /// and `R`; angles also by that over the chart radius and the angle's
    /// own size). Critical parameters within rounding of an end count as
    /// held, which only widens the box.
    pub(super) fn bounds(&self) -> ChartBox {
        let tr = &self.trace;
        let (lo, hi) = self.interval();
        let slack = 4.0 * EPS * (lo.abs() + hi.abs() + TAU);
        let hits = |target| reaches(lo, hi, target, slack);
        let order = |a: f64, b: f64| (a.min(b), a.max(b));
        let (ca, cb) = (lo.cos(), hi.cos());
        let (angle, height) = match tr.role {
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
        };
        let angle_pad = 64.0f64.mul_add(EPS * angle.0.abs().max(angle.1.abs()), tr.angle_pad);
        ChartBox {
            angle: (angle.0 - angle_pad, angle.1 + angle_pad),
            height: (height.0 - tr.length_pad, height.1 + tr.length_pad),
        }
    }

    /// Carrier parameters in the interval where the lifted angle is a
    /// multiple of 2π (the chart seam), in the use's direction. On the
    /// larger chart a seam the trace only touches is one root; a touch
    /// within rounding of the seam is reported, never dropped.
    pub(super) fn seam_roots(&self) -> Vec<f64> {
        let tr = &self.trace;
        let (lo, hi) = self.interval();
        let slack = 4.0 * EPS * (lo.abs() + hi.abs() + TAU);
        let b = self.bounds();
        let mut roots = Vec::new();
        // The box spans at most a period and its envelope: three multiples.
        let (first, last) = ((b.angle.0 / TAU).ceil(), (b.angle.1 / TAU).floor());
        for m in [first, first + 1.0, first + 2.0] {
            if m > last {
                break;
            }
            let lift = tr.turn * (m * TAU - self.shift - tr.phase);
            let candidates = match tr.role {
                Role::Small => [Some(lift), None],
                Role::Large => {
                    if tr.sigma * lift.sin() <= 0.0 {
                        continue;
                    }
                    let s = tr.large * lift.cos() / tr.small;
                    if s.abs() > 1.0 + 4.0 * EPS {
                        continue;
                    }
                    let a = s.clamp(-1.0, 1.0).asin();
                    [Some(a), Some(PI - a)]
                }
            };
            for base in candidates.into_iter().flatten() {
                let k = ((lo - slack - base) / TAU).ceil();
                for k in [k - 1.0, k, k + 1.0] {
                    let t = k.mul_add(TAU, base);
                    if (lo - slack..=hi + slack).contains(&t) {
                        roots.push(t.clamp(lo, hi));
                    }
                }
            }
        }
        roots.sort_by(f64::total_cmp);
        roots.dedup_by(|a, b| (*a - *b).abs() <= slack);
        if !self.forward() {
            roots.reverse();
        }
        roots
    }

    /// The carrier parameter in the interval whose trace point lies within
    /// `tol` of the chart point `(u, v)` (`u` lifted or not), measured as
    /// `|Δv| + ρ|Δu|` with `ρ` the chart radius: an upper bound on the
    /// distance to that section point. The parameter is read in closed form
    /// (`t = ε(u − φ)` on the smaller chart, `atan2(R cos ψ, v − λ)` on the
    /// larger) and, outside the interval, moved to the nearer end. `None`
    /// for a point of the other loop (wrong sign of `v − κ` on the smaller
    /// chart, of `sin ψ` on the larger) or farther than `tol`. A point at
    /// both ends of a whole period reads as the start.
    pub(super) fn parameter(&self, u: f64, v: f64, tol: f64) -> Option<f64> {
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
