//! What joining faces may cost.
//!
//! Every step but those counted here takes time and memory in proportion to
//! the faces and their edges. What is counted are the places where a pair of
//! things is looked at because they are near each other: faces stacked on
//! one another are all near each other, and there are as many pairs as the
//! square of them. Pairs are never stored, so memory stays in proportion.

use remus_topology::edge::EdgeCurve;

use super::CloseRefusal;

/// What may be spent whatever the faces are.
const BASE: usize = 1 << 23;

/// And for each edge besides: pairs, and searches along curves like its own.
/// Where triangles are compared, pairs for each of them too. Parts take a
/// seventh of this at most, without what may be spent anyway.
const PAIRS: usize = 1 << 11;
const SEARCHES: usize = 1 << 7;

/// Points a curve without a closed form is evaluated at to find the nearest,
/// rounded up.
const SEARCH: usize = 128;

/// Work that is left, in pairs of points or triangles, or points of a curve.
#[derive(Debug)]
pub(super) struct Work {
    left: usize,
    limit: usize,
}

impl Work {
    /// What joining edges on `curves` may take.
    pub(super) fn new<'a>(curves: impl Iterator<Item = &'a EdgeCurve>) -> Self {
        Self::of(curves.fold(BASE, |limit, curve| {
            limit
                .saturating_add(PAIRS)
                .saturating_add(search_cost(curve).saturating_mul(SEARCHES))
        }))
    }

    pub(super) const fn of(limit: usize) -> Self {
        Self { left: limit, limit }
    }

    /// Allow for `count` triangles that are there only now.
    pub(super) fn allow(&mut self, count: usize) {
        let more = count.saturating_mul(PAIRS);
        self.left = self.left.saturating_add(more);
        self.limit = self.limit.saturating_add(more);
    }

    /// Take `cost` off what is left.
    pub(super) fn take(&mut self, cost: usize) -> Result<(), CloseRefusal> {
        self.left = self
            .left
            .checked_sub(cost)
            .ok_or(CloseRefusal::LimitExceeded {
                resource: "pairs of edges or faces near each other",
                limit: self.limit,
            })?;
        Ok(())
    }
}

/// What it costs to find the point of a curve nearest to another.
pub(super) fn search_cost(curve: &EdgeCurve) -> usize {
    match curve {
        EdgeCurve::Line | EdgeCurve::Circle(_) => 1,
        EdgeCurve::Ellipse(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => SEARCH,
        EdgeCurve::NurbsCurve(curve) => {
            let order = curve.degree().saturating_add(1);
            (order.saturating_mul(order) / 16)
                .max(1)
                .saturating_mul(SEARCH)
        }
    }
}
