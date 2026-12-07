//! The error-controlled `u` integral of the knot-aligned rule (RFC 0011 §3.3).
//!
//! Each `u` interval between breaks is tiled into initial cells as the fixed
//! rule tiles it. A cell reads its rows at the `2m + 1` Gauss–Kronrod
//! abscissae, and every requested moment twice: by the `m`-point Gauss rule
//! and by the Kronrod rule that extends it. Their difference, less a
//! rounding floor scaled by a frame-free bound on the integrand's magnitude,
//! estimates the Gauss reading's error. Cells are bisected, largest
//! normalized estimate first, until for every requested moment the
//! estimates sum to at most [`TOLERANCE`] times the moment's magnitude
//! bound over the face. The Kronrod readings are reported.
//!
//! The attempt never claims what it cannot show. Past a depth, cell or line
//! cap, on a row error, or on any value that is not finite (a cell's
//! readings, magnitudes or estimates, the face-wide sums, the assembled
//! reading), it returns no reading, and the caller reads the face by the
//! fixed rule exactly as before.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

use remus_math::fma::FusedMulAdd;
use remus_math::quadrature::{GaussPoint, gauss_kronrod_points};
use remus_math::vec::Vec3;

use super::{Accumulator, MomentRequest, knot_aligned_cells};
use crate::CheckError;

/// The accepted error relative to each moment's magnitude bound over the
/// face (RFC 0011 §3.3).
pub(super) const TOLERANCE: f64 = 1e-8;

/// Bisections from an initial cell before the attempt stops.
const MAX_DEPTH: u32 = 30;

/// Live cells allowed past sixteen per initial cell: small faces with few
/// initial cells still converge (the order-3 steep holes of RFC 0011 §5.2
/// need up to 293 cells).
const EXTRA_CELLS: usize = 1024;

/// A Gauss–Kronrod difference within this many roundings of the terms that
/// produced it is not error.
const FLOOR: f64 = 64.0 * f64::EPSILON;

/// Moment groups: area, volume, first moment, second-moment terms, centroid
/// flux and vector area.
const GROUPS: usize = 6;

/// `√(11/6)`: the second-moment terms' norm per `|p|³ |n|`.
const SECOND_MOMENT_BOUND: f64 = 1.354_006_400_772_498_3;

/// The Kronrod pairing for a requested Gauss order `p`: the `m` whose
/// `(2m + 1)`-point Kronrod rule, exact to degree `3m + 1`, is at least as
/// exact as the `p`-point Gauss rule, `m = max(2, ⌈(2p − 2)/3⌉)`. `p` is
/// clamped first to the orders the Gauss tables hold, as the fixed rule
/// clamps it ([`remus_math::quadrature::gauss_legendre_points`]).
pub(super) fn kronrod_order(order: usize) -> usize {
    let order = order.clamp(1, remus_math::quadrature::MAX_ORDER);
    (2 * order).saturating_sub(2).div_ceil(3).clamp(2, 20)
}

/// What an attempt read and spent.
#[derive(Default)]
pub(super) struct Outcome {
    /// The face's reading, or `None` when the attempt capped and the face
    /// must be read by the fixed rule.
    pub(super) reading: Option<Accumulator>,
    /// Gauss lines the attempt evaluated.
    pub(super) lines: usize,
    /// Cells bisected.
    pub(super) splits: usize,
}

/// One attempt's inputs besides its rows.
pub(super) struct Plan<'a> {
    /// The `u` breaks, sorted and distinct, ends included.
    pub(super) breaks: &'a [f64],
    /// The fixed rule's initial cell length.
    pub(super) cell_u: f64,
    /// The requested Gauss order.
    pub(super) order: usize,
    /// An empty reading with the face's moment request; rows start from it.
    pub(super) template: &'a Accumulator,
    /// Whether only the area is requested.
    pub(super) area_only: bool,
    /// Lines the attempt may spend.
    pub(super) budget: usize,
    /// A bound on any one row's lines, without its trim spans.
    pub(super) row_bound: usize,
}

/// One cell's two readings and estimate.
struct Cell {
    c0: f64,
    c1: f64,
    depth: u32,
    kronrod: Accumulator,
    magnitude: [f64; GROUPS],
    estimate: [f64; GROUPS],
}

/// Integrate over `u` with error control. `row(u, acc)` adds the `v`
/// integral at `u` to `acc` (weights exclude the `u` rule) and returns the
/// lines it spent; `count(u)` returns those lines without evaluating.
///
/// # Errors
///
/// None of its own: a row error caps the attempt, and the caller reads the
/// face by the fixed rule, which meets the same error if it is real.
pub(super) fn integrate(
    plan: &Plan<'_>,
    mut count: impl FnMut(f64) -> usize,
    mut row: impl FnMut(f64, &mut Accumulator) -> Result<usize, CheckError>,
) -> Outcome {
    let rule = gauss_kronrod_points(kronrod_order(plan.order));
    let requested = requested_groups(plan.template.moments, plan.area_only);
    let cell_lines = |c0: f64, c1: f64, count: &mut dyn FnMut(f64) -> usize| {
        let (h, mid) = half_and_mid(c0, c1);
        rule.kronrod
            .iter()
            .map(|node| count(h.fma(node.x, mid)))
            .fold(0usize, usize::saturating_add)
    };
    let static_cell = rule.kronrod.len().saturating_mul(plan.row_bound);
    let mut outcome = Outcome::default();

    let mut initial = Vec::new();
    for w in plan.breaks.windows(2) {
        let (u0, u1) = (w[0], w[1]);
        let nu = knot_aligned_cells(u1 - u0, plan.cell_u);
        #[allow(clippy::cast_precision_loss)]
        let du = (u1 - u0) / nu as f64;
        for iu in 0..nu {
            #[allow(clippy::cast_precision_loss)]
            let c0 = du.fma(iu as f64, u0);
            #[allow(clippy::cast_precision_loss)]
            let c1 = if iu + 1 == nu {
                u1
            } else {
                du.fma((iu + 1) as f64, u0)
            };
            initial.push((c0, c1));
        }
    }
    // The initial cells must fit before any is read.
    if initial.len().saturating_mul(static_cell) > plan.budget {
        let mut lines = 0usize;
        for &(c0, c1) in &initial {
            lines = lines.saturating_add(cell_lines(c0, c1, &mut count));
            if lines > plan.budget {
                return outcome;
            }
        }
    }

    let mut cells: Vec<Option<Cell>> = Vec::with_capacity(initial.len() * 2);
    let mut scale = [0.0_f64; GROUPS];
    for &(c0, c1) in &initial {
        let Some(cell) = read_cell(&rule, plan, (c0, c1, 0), requested, &mut row, &mut outcome)
        else {
            return outcome;
        };
        for (s, m) in scale.iter_mut().zip(cell.magnitude) {
            *s += m;
        }
        cells.push(Some(cell));
    }

    let mut sums = [0.0_f64; GROUPS];
    let mut heap = BinaryHeap::with_capacity(cells.len() * 2);
    for (id, cell) in cells.iter().enumerate() {
        let Some(cell) = cell else { continue };
        for (s, e) in sums.iter_mut().zip(cell.estimate) {
            *s += e;
        }
        heap.push((priority(&cell.estimate, &scale), Reverse(id)));
    }
    let max_cells = initial.len().saturating_mul(16).saturating_add(EXTRA_CELLS);
    let mut live = initial.len();
    #[cfg(test)]
    if FORCE_CAP.get() {
        return outcome;
    }
    loop {
        let finite = (0..GROUPS).all(|j| scale[j].is_finite() && sums[j].is_finite());
        if !finite {
            return outcome;
        }
        if (0..GROUPS).all(|j| !requested[j] || sums[j] <= TOLERANCE * scale[j]) {
            break;
        }
        let Some((_, Reverse(id))) = heap.pop() else {
            return outcome;
        };
        let Some(parent) = cells[id].take() else {
            return outcome;
        };
        if parent.depth >= MAX_DEPTH || live >= max_cells {
            return outcome;
        }
        let mid = f64::midpoint(parent.c0, parent.c1);
        let halves = [(parent.c0, mid), (mid, parent.c1)];
        let bound = static_cell.saturating_mul(2);
        if outcome.lines.saturating_add(bound) > plan.budget {
            let exact = halves
                .iter()
                .map(|&(a, b)| cell_lines(a, b, &mut count))
                .fold(0usize, usize::saturating_add);
            if outcome.lines.saturating_add(exact) > plan.budget {
                return outcome;
            }
        }
        for (s, e) in sums.iter_mut().zip(parent.estimate) {
            *s -= e;
        }
        outcome.splits += 1;
        live += 1;
        for (a, b) in halves {
            let Some(child) = read_cell(
                &rule,
                plan,
                (a, b, parent.depth + 1),
                requested,
                &mut row,
                &mut outcome,
            ) else {
                return outcome;
            };
            for (s, e) in sums.iter_mut().zip(child.estimate) {
                *s += e;
            }
            heap.push((priority(&child.estimate, &scale), Reverse(cells.len())));
            cells.push(Some(child));
        }
    }

    let mut reading = plan.template.clone();
    reading.bounds = false;
    for cell in cells.iter().flatten() {
        reading.absorb(&cell.kronrod);
    }
    if reading.is_finite() {
        outcome.reading = Some(reading);
    }
    outcome
}

#[cfg(test)]
thread_local! {
    /// Cap every attempt once its initial cells are read (tests).
    pub(super) static FORCE_CAP: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// The groups a reading requests. Every reading but an area-only one
/// arrives here as a full one (see `integrate_error_controlled`).
const fn requested_groups(moments: MomentRequest, area_only: bool) -> [bool; GROUPS] {
    if area_only {
        return [true, false, false, false, false, false];
    }
    match moments {
        MomentRequest::SignedVolume => [false, true, false, false, false, false],
        MomentRequest::VolumeAreaAndFlux => [true, true, false, false, false, true],
        MomentRequest::Full => [true; GROUPS],
    }
}

fn half_and_mid(c0: f64, c1: f64) -> (f64, f64) {
    let h = (c1 - c0) / 2.0;
    (h, c0 + h)
}

/// Read one cell's rows; `None` on a row error or a value that is not
/// finite.
fn read_cell(
    rule: &remus_math::quadrature::KronrodRule,
    plan: &Plan<'_>,
    (c0, c1, depth): (f64, f64, u32),
    requested: [bool; GROUPS],
    row: &mut impl FnMut(f64, &mut Accumulator) -> Result<usize, CheckError>,
    outcome: &mut Outcome,
) -> Option<Cell> {
    let (h, mid) = half_and_mid(c0, c1);
    let mut gauss = plan.template.clone();
    let mut kronrod = plan.template.clone();
    let mut magnitude = [0.0_f64; GROUPS];
    for (i, node) in rule.kronrod.iter().enumerate() {
        let mut reading = plan.template.clone();
        reading.bounds = true;
        let lines = row(h.fma(node.x, mid), &mut reading).ok()?;
        outcome.lines = outcome.lines.saturating_add(lines);
        let gauss_weight = gauss_weight(rule.gauss, i);
        if gauss_weight != 0.0 {
            gauss.add_scaled(gauss_weight * h, &reading);
        }
        kronrod.add_scaled(node.w * h, &reading);
        let bound = row_magnitude(&reading, requested);
        for (m, b) in magnitude.iter_mut().zip(bound) {
            *m += node.w * h.abs() * b;
        }
    }
    if !(magnitude.iter().all(|x| x.is_finite()) && gauss.is_finite() && kronrod.is_finite()) {
        return None;
    }
    let difference = group_norms(&gauss, &kronrod);
    let mut estimate = [0.0_f64; GROUPS];
    for j in 0..GROUPS {
        if requested[j] {
            estimate[j] = (difference[j] - FLOOR * magnitude[j]).max(0.0);
        }
    }
    if !estimate.iter().all(|e| e.is_finite()) {
        return None;
    }
    Some(Cell {
        c0,
        c1,
        depth,
        kronrod,
        magnitude,
        estimate,
    })
}

/// The Gauss weight of Kronrod node `i`: the Gauss nodes sit at the odd
/// indices.
fn gauss_weight(gauss: &[GaussPoint], i: usize) -> f64 {
    if i % 2 == 1 {
        gauss.get(i / 2).map_or(0.0, |g| g.w)
    } else {
        0.0
    }
}

/// A cell's priority: its largest estimate against its group's budget.
fn priority(estimate: &[f64; GROUPS], scale: &[f64; GROUPS]) -> u64 {
    let mut worst = 0.0_f64;
    for j in 0..GROUPS {
        let e = estimate[j];
        let ratio = if scale[j] > 0.0 {
            e / (TOLERANCE * scale[j])
        } else if e > 0.0 {
            f64::INFINITY
        } else {
            0.0
        };
        if ratio > worst {
            worst = ratio;
        }
    }
    // Non-negative values order as their bits do.
    worst.to_bits()
}

/// The row's frame-free bounds on each requested group's integrand norm
/// (RFC 0011 §3.3): `c_k · (max |p|)^k · Σ |w| |n|`.
fn row_magnitude(row: &Accumulator, requested: [bool; GROUPS]) -> [f64; GROUPS] {
    let p = row.bound_p.max(row.bound_p2.sqrt());
    let n = row.bound_n;
    let all = [
        n,
        p * n / 3.0,
        p * p * n / 2.0,
        SECOND_MOMENT_BOUND * p * p * p * n,
        p * n,
        n,
    ];
    std::array::from_fn(|j| if requested[j] { all[j] } else { 0.0 })
}

/// The norms of each group of `a − b`; the second-moment terms as the
/// vector `(qxx, qyy, qzz, √2 qxy, √2 qxz, √2 qyz)`.
fn group_norms(a: &Accumulator, b: &Accumulator) -> [f64; GROUPS] {
    let s = std::f64::consts::SQRT_2;
    [
        (a.area - b.area).abs(),
        (a.vol - b.vol).abs(),
        scaled_norm(&[a.mx - b.mx, a.my - b.my, a.mz - b.mz]),
        scaled_norm(&[
            a.qxx - b.qxx,
            a.qyy - b.qyy,
            a.qzz - b.qzz,
            s * (a.qxy - b.qxy),
            s * (a.qxz - b.qxz),
            s * (a.qyz - b.qyz),
        ]),
        scaled_norm(&[a.cx - b.cx, a.cy - b.cy, a.cz - b.cz]),
        scaled_norm(&[a.nx - b.nx, a.ny - b.ny, a.nz - b.nz]),
    ]
}

/// The Euclidean norm of `x`, divided by its largest component before
/// squaring so no square overflows or underflows; not finite when a
/// component is not.
fn scaled_norm(x: &[f64]) -> f64 {
    let m = x.iter().fold(0.0_f64, |m, c| {
        if c.is_nan() || m.is_nan() {
            f64::NAN
        } else {
            m.max(c.abs())
        }
    });
    if m == 0.0 || !m.is_finite() {
        return m;
    }
    m * x.iter().map(|c| (c / m) * (c / m)).sum::<f64>().sqrt()
}

/// [`scaled_norm`] of a vector.
pub(super) fn scaled_length(v: Vec3) -> f64 {
    scaled_norm(&[v.x(), v.y(), v.z()])
}

impl Accumulator {
    /// Every sum, in a fixed order.
    fn fields(&self) -> [f64; 17] {
        [
            self.area, self.vol, self.mx, self.my, self.mz, self.qxx, self.qyy, self.qzz, self.qxy,
            self.qxz, self.qyz, self.cx, self.cy, self.cz, self.nx, self.ny, self.nz,
        ]
    }

    /// `self += w · other`, sum for sum.
    fn add_scaled(&mut self, w: f64, other: &Self) {
        self.area = w.fma(other.area, self.area);
        self.vol = w.fma(other.vol, self.vol);
        self.mx = w.fma(other.mx, self.mx);
        self.my = w.fma(other.my, self.my);
        self.mz = w.fma(other.mz, self.mz);
        self.qxx = w.fma(other.qxx, self.qxx);
        self.qyy = w.fma(other.qyy, self.qyy);
        self.qzz = w.fma(other.qzz, self.qzz);
        self.qxy = w.fma(other.qxy, self.qxy);
        self.qxz = w.fma(other.qxz, self.qxz);
        self.qyz = w.fma(other.qyz, self.qyz);
        self.cx = w.fma(other.cx, self.cx);
        self.cy = w.fma(other.cy, self.cy);
        self.cz = w.fma(other.cz, self.cz);
        self.nx = w.fma(other.nx, self.nx);
        self.ny = w.fma(other.ny, self.ny);
        self.nz = w.fma(other.nz, self.nz);
        for (sum, term) in self.extra.iter_mut().zip(other.extra) {
            *sum = w.fma(term, *sum);
        }
    }

    /// Whether every sum is finite, the translation sums included.
    fn is_finite(&self) -> bool {
        self.fields()
            .iter()
            .chain(&self.extra)
            .all(|x| x.is_finite())
    }

    /// This full reading, taken about `R₀`, as read about `R₀ + d`.
    ///
    /// Each sum is a polynomial in `p = P − R`, so with `p = p₀ − d` it
    /// expands into sums about `R₀`: `extra` holds the ones the stored
    /// moments do not. The expansion is exact; it rounds as regrouping a sum
    /// does, which is how the face cache moves a volume term
    /// (`face_cache.rs`). A term too large for `f64` before its division
    /// (`d³ Nₓ`, with `d³ Nₓ / 3` representable) is formed in smaller units,
    /// so a moved sum overflows only where its value does not fit.
    pub(super) fn rereferenced(&self, d: Vec3) -> Self {
        let plain = self.moved(d, 1.0);
        let m = d.x().abs().max(d.y().abs()).max(d.z().abs());
        if plain.fields().iter().all(|x| x.is_finite()) || !m.is_normal() {
            return plain;
        }
        // A term can overflow before its division although the moved sum
        // fits: take `d` in units of a power of two near its size, so each
        // term is formed small and scaled up exactly. Without overflow or
        // underflow that rounds exactly as the plain move.
        let scale = f64::from_bits(m.to_bits() & 0x7ff0_0000_0000_0000);
        self.moved(d, scale)
    }

    /// The move of [`Self::rereferenced`] with `d` taken in units of
    /// `scale`, a power of two: each term of degree `j` in `d` is formed
    /// from `d / scale` and multiplied by `scale` `j` times.
    fn moved(&self, d: Vec3, scale: f64) -> Self {
        let (dx, dy, dz) = (d.x() / scale, d.y() / scale, d.z() / scale);
        let up = |mut term: f64, degree: u32| {
            for _ in 0..degree {
                term *= scale;
            }
            term
        };
        let [axx, ayy, azz, bxy, bxz, byz, cyx, czx, czy] = self.extra;
        let half = 0.5;
        Self {
            moments: self.moments,
            area: self.area,
            vol: self.vol - up((dx * self.nx + dy * self.ny + dz * self.nz) / 3.0, 1),
            mx: self.mx - up(dx * axx, 1) + up(half * dx * dx * self.nx, 2),
            my: self.my - up(dy * ayy, 1) + up(half * dy * dy * self.ny, 2),
            mz: self.mz - up(dz * azz, 1) + up(half * dz * dz * self.nz, 2),
            qxx: self.qxx - up(2.0 * dx * self.mx, 1) + up(dx * dx * axx, 2)
                - up(dx * dx * dx * self.nx / 3.0, 3),
            qyy: self.qyy - up(2.0 * dy * self.my, 1) + up(dy * dy * ayy, 2)
                - up(dy * dy * dy * self.ny / 3.0, 3),
            qzz: self.qzz - up(2.0 * dz * self.mz, 1) + up(dz * dz * azz, 2)
                - up(dz * dz * dz * self.nz / 3.0, 3),
            qxy: self.qxy - up(dy * self.mx, 1) - up(dx * bxy, 1)
                + up(dx * dy * axx, 2)
                + up(half * dx * dx * cyx, 2)
                - up(half * dx * dx * dy * self.nx, 3),
            qxz: self.qxz - up(dz * self.mx, 1) - up(dx * bxz, 1)
                + up(dx * dz * axx, 2)
                + up(half * dx * dx * czx, 2)
                - up(half * dx * dx * dz * self.nx, 3),
            qyz: self.qyz - up(dz * self.my, 1) - up(dy * byz, 1)
                + up(dy * dz * ayy, 2)
                + up(half * dy * dy * czy, 2)
                - up(half * dy * dy * dz * self.ny, 3),
            cx: self.cx - up(dx * self.area, 1),
            cy: self.cy - up(dy * self.area, 1),
            cz: self.cz - up(dz * self.area, 1),
            nx: self.nx,
            ny: self.ny,
            nz: self.nz,
            ..Self::default()
        }
    }

    /// Record a sample's offset `p − R` in the row's magnitude bound.
    #[inline]
    pub(super) fn track_offset(&mut self, offset: Vec3) {
        let squared = offset.dot(offset);
        if squared.is_normal() {
            if squared > self.bound_p2 {
                self.bound_p2 = squared;
            }
        } else {
            self.bound_p = self.bound_p.max(scaled_length(offset));
        }
    }
}
