//! Proof that two boundaries cross.
//!
//! Take an edge of a cell of one boundary and a cell of the other, both all
//! on their faces. Seen in the frame of the edge's direction and the cell's
//! two, each coordinate of the difference between a point of either has one
//! sign at one end of its own range and the other sign at the other end,
//! when the centres are close and the remainders small. By the
//! Poincaré–Miranda theorem the two then share a point, whatever the
//! rounding. Every remainder counts in full and rounding is added to it.

use remus_check::certified::model::{Id, Model};
use remus_check::certified::shape::{Carrier, NONE, State, Surface, Vec2};
use std::f64::consts::TAU;

/// Halvings towards the meeting.
const DEPTH: usize = 60;
/// How near the end of its range a coordinate of the crossing may be.
const WITHIN: f64 = 0.95;

/// The cells round the place `at` of a piece, coarse to fine.
fn chain(model: &mut Model, id: Id, mut at: Vec2, least: f64) -> Vec<u32> {
    let mut out = Vec::new();
    let piece = model.piece(id);
    if piece.dims == 0 || !piece.proven || model.drawn(id) {
        return out;
    }
    let dims = piece.dims;
    // A chart place may have run round the axis.
    if !matches!(piece.carrier, Carrier::Surface(Surface::Nurbs(_))) {
        for (k, x) in at.iter_mut().enumerate().take(dims) {
            while *x > piece.hi[k] && *x - TAU >= piece.lo[k] {
                *x -= TAU;
            }
            while *x < piece.lo[k] && *x + TAU <= piece.hi[k] {
                *x += TAU;
            }
        }
    }
    let holds = |model: &Model, node: u32| {
        let n = &model.piece(id).nodes[node as usize];
        (0..dims).all(|k| n.lo[k] <= at[k] && at[k] <= n.hi[k])
    };
    let roots = piece.roots.clone();
    let mut next = roots.into_iter().find(|&r| holds(model, r));
    while let Some(node) = next {
        let n = &model.piece(id).nodes[node as usize];
        if n.span.reach() <= least || out.len() >= DEPTH {
            break;
        }
        if n.state == State::Inside {
            out.push(node);
        }
        let kids = model.split(id, node);
        next = kids.into_iter().find(|&k| k != NONE && holds(model, k));
    }
    out
}

/// Whether the boundary of `a` is proven to cross that of `b` beside the
/// places given on a piece of each.
pub(super) fn crosses(
    a: &mut Model,
    on: (Id, Vec2),
    b: &mut Model,
    against: (Id, Vec2),
    round: f64,
) -> bool {
    let first = chain(a, on.0, on.1, 1e3 * round);
    let second = chain(b, against.0, against.1, 1e3 * round);
    let (p, q) = (a.piece(on.0), b.piece(against.0));
    if q.dims != 2 {
        return false;
    }
    for &x in &first {
        let s = &p.nodes[x as usize].span;
        for &y in &second {
            let t = &q.nodes[y as usize].span;
            // The edge is short beside the cell, so it stays over it.
            let share = s.reach() / t.reach();
            if !(1.0 / 64.0..1.0).contains(&share) {
                continue;
            }
            let edges = if p.dims == 1 {
                vec![(s.c, s.a)]
            } else {
                vec![
                    (s.c + s.b, s.a),
                    (s.c - s.b, s.a),
                    (s.c + s.a, s.b),
                    (s.c - s.a, s.b),
                ]
            };
            for (c, d) in edges {
                let normal = t.a.cross(t.b);
                let volume = d.dot(normal);
                if volume == 0.0 {
                    continue;
                }
                let w = c - t.c;
                // The rows that read the edge's coordinate and the cell's.
                let met = [normal, t.b.cross(d), d.cross(t.a)].iter().all(|&row| {
                    let row = row * (1.0 / volume);
                    let off = row.dot(w).abs() + s.err(row) + t.err(row) + round * row.length();
                    off <= WITHIN
                });
                if met {
                    return true;
                }
            }
        }
    }
    false
}
