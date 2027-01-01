//! Loops whose edges do not follow one another.
//!
//! ISO 10303-42 wants the edges of an `EDGE_LOOP` listed in the order they
//! are walked: each begins at the vertex the one before it ended at, and the
//! first where the last ended. The readers take that on trust. A list that
//! breaks the rule still uses every edge once each way, so the shell counts
//! as closed while the face is another region, or none.
//!
//! Only [`super::shape`], which says what a file is, asks for it to be held
//! ([`StepBuilder::holds_loops`]). The other readers read such a loop as they
//! always did.
//!
//! What the list says twice decides what can be done about it. Each
//! `ORIENTED_EDGE` also says which way it is walked, and the neighbouring
//! face, which walks the same edge the other way, says so again. Where these
//! directions leave only one way to walk all the edges once and come back,
//! that is the order, whatever the list says: the loop is read in it and
//! reported ([`StepImportDiagnostic::LoopReordered`]). Anything else, an edge
//! missing, twice, or the wrong way round, or edges that can be walked in
//! more than one order, bounds no region anybody can name, and is refused.
//!
//! Loops are walked in space. A closed edge, a seam walked up and down and an
//! edge of no length at a pole or an apex are steps like any other.
//! `VERTEX_LOOP`s have no edges and never come here.

use std::collections::HashMap;

use remus_math::aabb::Aabb3;
use remus_math::vec::Point3;
use remus_topology::vertex::VertexId;
use remus_topology::wire::OrientedEdge;

use super::solid_audit::{REPORTED_GAP_MM, apart};
use super::{IoError, PendingPcurveUse, StepBuilder, StepImportDiagnostic};

/// Widest gap between two edges of a loop that still follow one another, as
/// a share of the loop: one of a micrometre is none in a part of a metre,
/// and is the whole of a part of a micrometre.
const GAP_SHARE: f64 = 1e-3;

impl StepBuilder<'_> {
    /// Put the edges of `EDGE_LOOP` `loop_ref` in the order they are walked.
    ///
    /// # Errors
    ///
    /// Returns [`IoError::ParseError`] where there is none, or several.
    pub(super) fn follow_loop(
        &mut self,
        loop_ref: u64,
        uses: &mut Vec<(OrientedEdge, PendingPcurveUse)>,
    ) -> Result<(), IoError> {
        if !self.holds_loops {
            return Ok(());
        }
        let mut places = Places::default();
        let mut steps = Vec::with_capacity(uses.len());
        for (oriented, _) in uses.iter() {
            let edge = self.topo.edge(oriented.edge())?;
            let mut place = |vertex: VertexId| -> Result<usize, IoError> {
                Ok(places.of(self.topo.vertex(vertex)?.point()))
            };
            steps.push((
                place(oriented.oriented_start(edge))?,
                place(oriented.oriented_end(edge))?,
            ));
        }
        if follows(&steps) {
            return Ok(());
        }
        if let Some(order) = only_circuit(&steps, places.points.len()) {
            *uses = order.into_iter().map(|index| uses[index]).collect();
            self.diagnostics.push(StepImportDiagnostic::LoopReordered {
                edge_loop_entity: loop_ref,
                edge_count: uses.len(),
            });
            return Ok(());
        }
        // Vertices of their own where two edges meet, a rounding apart.
        let size = Aabb3::try_from_points(places.points.iter().copied())
            .map_or(0.0, |bounds| (bounds.max - bounds.min).length());
        let allowed = self
            .model_tolerance_cap
            .max(REPORTED_GAP_MM.min(size * GAP_SHARE));
        for (index, &(_, end)) in steps.iter().enumerate() {
            let next = (index + 1) % steps.len();
            let (from, to) = (places.points[end], places.points[steps[next].0]);
            let gap = apart(to - from, from);
            if gap > allowed {
                let name = |at: usize| uses[at].1.edge_curve_ref.unwrap_or(0);
                return Err(IoError::ParseError {
                    reason: format!(
                        "the edges of EDGE_LOOP #{loop_ref} do not follow one another, nor \
                         is there exactly one order in which they do: EDGE_CURVE #{} ends \
                         {gap:.3e} mm from where EDGE_CURVE #{} begins",
                        name(index),
                        name(next),
                    ),
                });
            }
        }
        Ok(())
    }
}

/// The places edges of a loop end at. Vertices at the same coordinates are
/// one, as many files give every edge vertices of its own.
#[derive(Default)]
struct Places {
    found: HashMap<[u64; 3], usize>,
    points: Vec<Point3>,
}

impl Places {
    fn of(&mut self, point: Point3) -> usize {
        // Negative zero is the same place.
        let key = point.0.map(|value| (value + 0.0).to_bits());
        *self.found.entry(key).or_insert_with(|| {
            self.points.push(point);
            self.points.len() - 1
        })
    }
}

/// Whether each step, from one place to another, begins where the one before
/// it ended.
fn follows(steps: &[(usize, usize)]) -> bool {
    let next = steps.iter().cycle().skip(1);
    steps.iter().zip(next).all(|(step, next)| step.1 == next.0)
}

/// The order, from the first step on, in which `steps` between `places`
/// places can all be walked once and end where they began, if there is just
/// one.
///
/// Time and memory are in proportion to the steps.
fn only_circuit(steps: &[(usize, usize)], places: usize) -> Option<Vec<usize>> {
    let mut leaving: Vec<Vec<usize>> = vec![Vec::new(); places];
    let mut arriving = vec![0_usize; places];
    for (index, &(from, to)) in steps.iter().enumerate() {
        leaving[from].push(index);
        arriving[to] += 1;
    }
    // What lies between three visits of a place can be walked in two orders.
    let fits = |(leaving, &arriving): (&Vec<usize>, &usize)| {
        leaving.len() == arriving && leaving.len() <= 2
    };
    if !leaving.iter().zip(&arriving).all(fits) {
        return None;
    }

    // Walk on while there is a step left, and where there is none put the
    // last one walked in front of those already behind it.
    let mut walked = Vec::with_capacity(steps.len());
    let mut pending: Vec<usize> = Vec::new();
    let mut at = steps.first()?.0;
    loop {
        if let Some(step) = leaving[at].pop() {
            pending.push(step);
            at = steps[step].1;
        } else if let Some(step) = pending.pop() {
            walked.push(step);
            at = steps[step].0;
        } else {
            break;
        }
    }
    if walked.len() != steps.len() {
        return None;
    }
    walked.reverse();

    // Two places visited twice each, in turns, leave two parts between them
    // that can change places; and if no two are, nothing can.
    let twice = |place: usize| arriving[place] == 2;
    let mut open = Vec::new();
    let mut is_open = vec![false; places];
    for &step in &walked {
        let place = steps[step].0;
        if !twice(place) {
            continue;
        }
        if !is_open[place] {
            is_open[place] = true;
            open.push(place);
        } else if open.pop() != Some(place) {
            return None;
        }
    }
    let first = walked.iter().position(|&step| step == 0)?;
    walked.rotate_left(first);
    Some(walked)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every order of `steps` from the first on that can be walked.
    fn circuits(steps: &[(usize, usize)]) -> Vec<Vec<usize>> {
        fn walk(steps: &[(usize, usize)], order: &mut Vec<usize>, found: &mut Vec<Vec<usize>>) {
            let last = steps[order[order.len() - 1]].1;
            if order.len() == steps.len() {
                if last == steps[0].0 {
                    found.push(order.clone());
                }
                return;
            }
            for next in 1..steps.len() {
                if steps[next].0 == last && !order.contains(&next) {
                    order.push(next);
                    walk(steps, order, found);
                    order.pop();
                }
            }
        }
        let mut found = Vec::new();
        walk(steps, &mut vec![0], &mut found);
        found
    }

    /// Against every order there is, over random steps between few places:
    /// closed ones, pairs there and back, places visited often, steps too
    /// many or too few.
    #[test]
    fn an_order_is_found_where_there_is_just_one() {
        let mut state = 0x9E37_79B9_7F4A_7C15_u64;
        let mut random = |below: usize| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            usize::try_from(state % below as u64).unwrap_or(0)
        };
        let mut seen = [0_usize; 3];
        for round in 0..20_000 {
            let places = 1 + random(6);
            let count = 1 + random(7);
            // A walk through the places, shuffled; every fourth one broken.
            let walk: Vec<usize> = (0..count).map(|_| random(places)).collect();
            let mut steps: Vec<(usize, usize)> = (0..count)
                .map(|index| (walk[index], walk[(index + 1) % count]))
                .collect();
            for index in (1..count).rev() {
                steps.swap(index, random(index + 1));
            }
            if round % 4 == 0 {
                let broken = random(count);
                steps[broken].1 = random(places);
            }
            let all = circuits(&steps);
            seen[all.len().min(2)] += 1;
            let expected = (all.len() == 1).then(|| all[0].clone());
            assert_eq!(only_circuit(&steps, places), expected, "{steps:?}");
            let stated: Vec<usize> = (0..count).collect();
            assert_eq!(follows(&steps), all.contains(&stated), "{steps:?}");
        }
        assert!(seen.iter().all(|&count| count > 1_000), "{seen:?}");
    }

    /// A seam walked up and down between two closed rims, listed anyhow.
    #[test]
    fn a_seam_between_two_rims_has_one_order() {
        let (rim, up, top, down) = ((0, 0), (0, 1), (1, 1), (1, 0));
        assert!(follows(&[rim, up, top, down]));
        let order = only_circuit(&[rim, down, top, up], 2);
        assert_eq!(order, Some(vec![0, 3, 2, 1]));
    }

    /// Two slits from one corner: which comes first is not in the steps.
    #[test]
    fn two_slits_from_one_corner_have_two_orders() {
        let steps = [(0, 1), (2, 0), (1, 0), (0, 2), (0, 0)];
        assert_eq!(only_circuit(&steps, 3), None);
    }
}
