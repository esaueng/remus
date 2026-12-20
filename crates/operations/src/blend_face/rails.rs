//! Certificates on one final patch: where its sides lie against the
//! supports (the rails), and which side of it the ball's centre lies on.
//!
//! Both read the patch in the frame of a certified centre segment
//! ([`Frame`]): `W (P − c(σ))` and the homogeneous partials
//! `A = W H_a − W_a H = W² P_a`, `B = W H_s − W_s H = W² P_s` are Bernstein
//! polynomials, so `N = A × B = W⁴ (P_a × P_s)` is too, and every sign or
//! extreme below is read from coefficients with their rounding charged.

use super::bernstein::Poly;
use super::support::Support;
use super::{Certified, Frame, coords};

/// What one side piece of a patch proves about its rail.
#[derive(Debug, Clone, Copy)]
pub(super) struct RailPiece {
    /// Every point lies within this of the support's carrier.
    pub(super) offset: f64,
    /// Sine of the largest angle between the face's normal and the
    /// support's.
    pub(super) sin: f64,
    /// Every point lies within this of the contact rail `c − R gᵢ(c)`.
    pub(super) reach: f64,
    /// The sign of `(P_a × P_s) · gᵢ` along the piece (`0` with `sin = ∞`
    /// where the angle is not decided).
    pub(super) sign: f64,
}

fn cross(a: &[Poly; 3], b: &[Poly; 3]) -> [Poly; 3] {
    let term = |i: usize, j: usize| a[i].mul(&b[j]).add_scaled(&a[j].mul(&b[i]), -1.0);
    [term(1, 2), term(2, 0), term(0, 1)]
}

fn dot(a: &[Poly; 3], b: &[Poly; 3]) -> Poly {
    (0..3).fold(Poly::constant(0.0), |sum, k| {
        sum.add_scaled(&a[k].mul(&b[k]), 1.0)
    })
}

/// An upper bound on `|v|` over the square, from its components' bounds.
fn length(v: &[Poly; 3]) -> f64 {
    v.iter().map(|p| p.max_abs().powi(2)).sum::<f64>().sqrt()
}

/// An upper bound on `|v|`, also from `|v|²`'s coefficients (tighter when
/// the components peak apart, looser near zero, where the square's
/// rounding dominates).
fn norm(v: &[Poly; 3]) -> f64 {
    length(v).min(dot(v, v).max_value().max(0.0).sqrt())
}

/// `W² P_a × W² P_s` from `x = H − W o`, `w = W` and their partials.
fn normal(
    w: &Poly,
    x: &[Poly; 3],
    wa: &Poly,
    xa: &[Poly; 3],
    ws: &Poly,
    xs: &[Poly; 3],
) -> [Poly; 3] {
    let along = |wd: &Poly, xd: &[Poly; 3]| {
        [0, 1, 2].map(|k| w.mul(&xd[k]).add_scaled(&wd.mul(&x[k]), -1.0))
    };
    cross(&along(wa, xa), &along(ws, xs))
}

/// The rail of support `i` (on side `last` of the patch: `u = 1` rather
/// than `u = 0`), or `None` where a bound or the normal's sign is not
/// decided (the caller splits).
///
/// With `q* = c* − R g*` the contact at the true centre `c*` (`s(q*) = 0`,
/// the gradient constant along the normal line), every point `P` of the
/// side satisfies
///
/// - `|P − q*| ≤ |P − c + R g̃| + δ_c + R δ_g` (the reach);
/// - `|s(P)| ≤ |g̃·(P − c) + R| + δ_c + δ_g |P − c*| + F/2 |P − q*|²` (the
///   offset: first-order Taylor at `q*`, `F` bounding the gradient's
///   derivative over the ball of the reach about the contacts);
/// - `sin ∠(N, g(P)) ≤ (|N × g̃| + |N| δ) / (|N · g̃| − |N| δ)` with
///   `δ = δ_g + F · reach` (the angle).
pub(super) fn rail(
    f: &Frame,
    certified: &Certified,
    sigma: &Poly,
    support: &Support,
    i: usize,
    last: bool,
    radius: f64,
) -> Option<RailPiece> {
    let w = f.w.edge(last);
    // The side's own weights, not the patch's.
    let w_min = w.min_value();
    if !(w_min > 0.0) {
        return None;
    }
    let x = [0, 1, 2].map(|k| f.x[k].edge(last));
    let d = [0, 1, 2].map(|k| f.d[k].edge(last));
    let s = sigma.edge(last);
    let (g0, g1) = (coords(certified.g[i][0]), coords(certified.g[i][1]));
    let g = [0, 1, 2].map(|k| Poly::constant(g0[k]).add_scaled(&s, g1[k] - g0[k]));
    let delta_g = certified.delta_g[i];
    let to_contact = [0, 1, 2].map(|k| d[k].add_scaled(&w.mul(&g[k]), radius));
    let reach =
        norm(&to_contact) / w_min + radius.mul_add(delta_g, certified.delta_c) + f.placement;
    // The gradient's derivative over the ball of the reach about the
    // contacts read at the segment's ends.
    let lift = radius.mul_add(certified.first[i], 1.0);
    let contact = |end: usize, centre| centre - certified.g[i][end] * radius;
    let (q0, q1) = (contact(0, certified.c0), contact(1, certified.c1));
    let clear = support.reach(q0)?.min(support.reach(q1)?)
        - lift * 0.5f64.mul_add((certified.c1 - certified.c0).length(), certified.delta_c)
        - reach;
    if !(clear > 0.0) {
        return None;
    }
    let bend = support.derivatives(clear).first;
    let level = dot(&d, &g).add_scaled(&w, radius);
    let centre_distance = norm(&d) / w_min + certified.delta_c;
    let offset = level.max_abs() / w_min
        + certified.delta_c
        + delta_g * centre_distance
        + 0.5 * bend * reach * reach
        + f.placement;
    let wa = f.w.derivative(true).edge(last);
    let xa = [0, 1, 2].map(|k| f.x[k].derivative(true).edge(last));
    let ws = w.derivative(false);
    let xs = [0, 1, 2].map(|k| x[k].derivative(false));
    let n = normal(&w, &x, &wa, &xa, &ws, &xs);
    let along = dot(&n, &g);
    let (low, high) = (along.min_value(), along.max_value());
    if !(offset.is_finite() && reach.is_finite()) {
        return None;
    }
    // Where the normal's sign or size is not decided (it vanishes, at a
    // collapsed tip or a stationary column), the angle is not: `∞`.
    let undecided = RailPiece {
        offset,
        sin: f64::INFINITY,
        reach,
        sign: 0.0,
    };
    let (sign, least) = if low > 0.0 {
        (1.0, low)
    } else if high < 0.0 {
        (-1.0, -high)
    } else {
        return Some(undecided);
    };
    let size = length(&n);
    let slip = size * bend.mul_add(reach, delta_g);
    let denominator = least - slip;
    let sin = (length(&cross(&n, &g)) + slip) / denominator;
    if !(denominator > 0.0 && sin.is_finite()) {
        return Some(undecided);
    }
    Some(RailPiece {
        offset,
        sin,
        reach,
        sign,
    })
}

/// Which side of the patch the centre lies on, against `expected`, the
/// sign `(P − c)·(P_a × P_s)` takes on a blend (read from its rails).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Turn {
    /// Strictly on the expected side everywhere.
    Strict,
    /// Never on the other side (the normal may vanish).
    Weak,
    /// On the other side at a corner of the patch.
    Wrong,
    /// Not decided: split.
    Undecided,
}

/// The centre's side over the patch: `K = W (P − c)·N` read against
/// `expected`, the centre's certified error `δ_c` charged as
/// `W δ_c |N|`.
pub(super) fn turn(f: &Frame, certified: &Certified, expected: f64) -> Turn {
    let wa = f.w.derivative(true);
    let xa = [0, 1, 2].map(|k| f.x[k].derivative(true));
    let ws = f.w.derivative(false);
    let xs = [0, 1, 2].map(|k| f.x[k].derivative(false));
    let n = normal(&f.w, &f.x, &wa, &xa, &ws, &xs);
    let side = Poly::constant(0.0).add_scaled(&dot(&f.d, &n), expected);
    let slack = f.w_max * (certified.delta_c + f.placement) * length(&n);
    let low = side.min_value();
    if !(slack.is_finite() && low.is_finite()) {
        return Turn::Undecided;
    }
    if low > slack {
        Turn::Strict
    } else if low >= -slack {
        Turn::Weak
    } else if side.least_corner_upper() < -slack {
        Turn::Wrong
    } else {
        Turn::Undecided
    }
}
