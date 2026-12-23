//! Certified containment of a point off a closed boundary.
//!
//! The solid angle a closed oriented boundary subtends at a point off it is
//! `4π` inside the material and zero outside. Each cell contributes an
//! interval: its centre integrand over its chart area, widened by how much
//! the integrand can vary over the cell. A cell the trim leaves undecided
//! contributes anything between nothing and that. Cells are halved, the
//! least certain first, until one integer is left.

use remus_check::certified::model::{Id, Model};
use remus_check::certified::shape::{Carrier, NONE, State, Surface};
use remus_math::vec::Vec3;
use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::f64::consts::PI;

/// Cells one containment test may read.
pub(super) const BUDGET: usize = 60_000;

struct Cell {
    error: f64,
    value: f64,
    face: usize,
    node: u32,
}

impl PartialEq for Cell {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Cell {}
impl PartialOrd for Cell {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Cell {
    fn cmp(&self, other: &Self) -> Ordering {
        self.error
            .total_cmp(&other.error)
            .then_with(|| (other.face, other.node).cmp(&(self.face, self.node)))
    }
}

/// A cell whose integrand has no bound yet.
const UNBOUNDED: f64 = 1e3;

fn cell(model: &Model, face: usize, node: u32, p: Vec3) -> Cell {
    let piece = &model.faces[face];
    let n = &piece.nodes[node as usize];
    let w = n.span.c - p;
    let (far, reach) = (w.length(), n.span.reach());
    let open = Cell {
        error: UNBOUNDED,
        value: 0.0,
        face,
        node,
    };
    let near = far - reach;
    if near <= 1e-12 * far || !near.is_finite() {
        return open;
    }
    let (partials, area, weights) = match (&piece.carrier, &n.net) {
        (Carrier::Surface(_), Some(net)) => {
            let [du, dv] = net.degrees();
            (
                [0, 1].map(|i| (n.tangents[i].dir, n.tangents[i].slack)),
                du * dv,
                net.weights(),
            )
        }
        (Carrier::Surface(s), None) => (
            s.partials(n.lo, n.hi),
            (n.hi[0] - n.lo[0]) * (n.hi[1] - n.lo[1]),
            (1.0, 1.0),
        ),
        (Carrier::Curve(_), _) => return open,
    };
    let [(u, du), (v, dv)] = partials;
    // The numerator `(X − p)·(X_u × X_v)` and how far it strays over the
    // cell. On a plane it is constant.
    let normal = u.cross(v);
    let numerator = w.dot(normal);
    let (lu, lv) = (u.length(), v.length());
    let turn = du * (lv + dv) + lu * dv;
    let level = matches!(&piece.carrier, Carrier::Surface(Surface::Plane { .. }));
    let stray = if level {
        1e-14 * far * lu * lv
    } else {
        n.span.a.dot(normal).abs()
            + n.span.b.dot(normal).abs()
            + n.span.err(normal)
            + (far + reach) * turn
            + 1e-14 * far * lu * lv
    };
    let (lo, hi) = (numerator - stray, numerator + stray);
    let least = area / (weights.1 * weights.1 * (far + reach).powi(3));
    let most = area / (weights.0 * weights.0 * near.powi(3));
    let mut low = if lo >= 0.0 { lo * least } else { lo * most };
    let mut high = if hi >= 0.0 { hi * most } else { hi * least };
    if n.state == State::Maybe {
        low = low.min(0.0);
        high = high.max(0.0);
    }
    if !(low.is_finite() && high.is_finite()) || high - low > UNBOUNDED {
        return open;
    }
    let sign = if model.trims[face].reversed {
        -1.0
    } else {
        1.0
    };
    Cell {
        error: 0.5 * (high - low),
        value: sign * 0.5 * (low + high),
        face,
        node,
    }
}

/// Whether `p`, a point off the boundary, is in the material. `None` when
/// `budget` cells or an uncertified trim leave it open.
pub(super) fn contains(model: &mut Model, p: Vec3, budget: usize) -> Option<bool> {
    if model.faces.is_empty() {
        return Some(false);
    }
    // Outside a box or a half space that holds the boundary, whatever the
    // trims are.
    let axes = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    for axis in axes {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for piece in model.faces.iter().chain(&model.edges) {
            for &root in &piece.roots {
                let span = &piece.nodes[root as usize].span;
                let r = span.a.dot(axis).abs() + span.b.dot(axis).abs() + span.err(axis);
                lo = lo.min(span.c.dot(axis) - r);
                hi = hi.max(span.c.dot(axis) + r);
            }
        }
        let guard = 1e-12 * (model.size + p.length());
        if p.dot(axis) < lo - guard || p.dot(axis) > hi + guard {
            return Some(false);
        }
    }
    let mut heap = BinaryHeap::new();
    for face in 0..model.faces.len() {
        for root in model.faces[face].roots.clone() {
            heap.push(cell(model, face, root, p));
        }
    }
    let mut error = totals(&heap).1;
    for step in 0..budget {
        if step % 1024 == 1023 {
            error = totals(&heap).1;
        }
        // Up to a sixth of a turn either way leaves one integer.
        if error < 4.0 * PI / 3.0 {
            let (value, error) = totals(&heap);
            let turns = value / (4.0 * PI);
            let nearest = turns.round();
            let (off, error) = ((turns - nearest).abs(), error / (4.0 * PI));
            if off + error < 0.45 {
                // A closed boundary subtends the integer itself.
                if off > error * (1.0 + 1e-9) + 1e-4 {
                    return None;
                }
                return match nearest {
                    n if n.abs() < 0.5 => Some(false),
                    n if (n - 1.0).abs() < 0.5 => Some(true),
                    _ => None,
                };
            }
        }
        let worst = heap.pop()?;
        error -= worst.error;
        for kid in model.split(Id::Face(worst.face), worst.node) {
            if kid != NONE {
                let next = cell(model, worst.face, kid, p);
                error += next.error;
                heap.push(next);
            }
        }
    }
    None
}

fn totals(heap: &BinaryHeap<Cell>) -> (f64, f64) {
    heap.iter()
        .fold((0.0, 0.0), |(v, e), c| (v + c.value, e + c.error))
}
