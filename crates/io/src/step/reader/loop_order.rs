//! Loops whose edges do not follow one another.
//!
//! ISO 10303-42 wants the edges of an `EDGE_LOOP` listed in the order they
//! are walked: each begins at the vertex the one before it ended at, and the
//! first where the last ended. The readers take that on trust. A list that
//! breaks the rule still uses every edge once each way, so the shell counts
//! as closed while the face is another region, or none.
//!
//! Only [`super::shape`], which says what a file is, asks for it to be held
//! ([`StepBuilder::judges_bodies`]). The other readers read such a loop as they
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
//! Edges may have vertices of their own in one place, a rounding apart. Those
//! are joined to find the order as well ([`order_within`]), but never so that
//! the ends of an edge become one: in a loop no larger than what the file is
//! known to, nobody can tell them from its corners.
//!
//! Loops are walked in space. A closed edge, a seam walked up and down and an
//! edge of no length at a pole or an apex are steps like any other.
//! `VERTEX_LOOP`s have no edges and never come here.

use std::collections::HashMap;

use remus_math::aabb::Aabb3;
use remus_math::det_hash::DetHashMap;
use remus_math::vec::Point3;
use remus_topology::vertex::VertexId;
use remus_topology::wire::OrientedEdge;

use super::shared_uncertainty::Groups;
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
        if !self.judges_bodies {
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
        let size = Aabb3::try_from_points(places.points.iter().copied())
            .map_or(0.0, |bounds| (bounds.max - bounds.min).length());
        let allowed = self
            .audit_tolerance
            .max(REPORTED_GAP_MM.min(size * GAP_SHARE));
        match order_of(&steps, &places.points, allowed) {
            Ok(None) => Ok(()),
            Ok(Some(order)) => {
                *uses = order.into_iter().map(|index| uses[index]).collect();
                self.diagnostics.push(StepImportDiagnostic::LoopReordered {
                    edge_loop_entity: loop_ref,
                    edge_count: uses.len(),
                });
                Ok(())
            }
            Err(Apart { step, gap }) => {
                let name = |at: usize| uses[at].1.edge_curve_ref.unwrap_or(0);
                Err(IoError::ParseError {
                    reason: format!(
                        "the edges of EDGE_LOOP #{loop_ref} do not follow one another, nor \
                         is there exactly one order in which they do: EDGE_CURVE #{} ends \
                         {gap:.3e} mm from where EDGE_CURVE #{} begins",
                        name(step),
                        name((step + 1) % uses.len()),
                    ),
                })
            }
        }
    }
}

/// A step of a loop that ends apart from where the next one begins.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Apart {
    step: usize,
    gap: f64,
}

/// The order in which `steps` between `points` follow one another, `None`
/// where it is the one they are in.
///
/// Ends may lie up to `allowed` apart and still be one place. Which ends are
/// is only asked where no order joins them exactly.
fn order_of(
    steps: &[(usize, usize)],
    points: &[Point3],
    allowed: f64,
) -> Result<Option<Vec<usize>>, Apart> {
    if let Some(order) = only_circuit(steps, points.len()) {
        return Ok(Some(order));
    }
    let gap_after = |end: usize, start: usize| apart(points[start] - points[end], points[end]);
    let gaps = steps
        .iter()
        .zip(steps.iter().cycle().skip(1))
        .map(|(step, next)| gap_after(step.1, next.0));
    let mut first = None;
    let mut widest = 0.0_f64;
    for (step, gap) in gaps.enumerate() {
        widest = widest.max(gap);
        if first.is_none() && (gap > allowed || gap.is_nan()) {
            first = Some(Apart { step, gap });
        }
    }
    let shortest = steps
        .iter()
        .filter(|(from, to)| from != to)
        .map(|&(from, to)| (points[to] - points[from]).length())
        .fold(f64::INFINITY, f64::min);
    // Gaps this small against every edge are no step that was left out.
    if first.is_none() && widest * 10.0 < shortest {
        return Ok(None);
    }
    if let Some(order) = order_within(steps, points, allowed)
        && order
            .iter()
            .zip(order.iter().cycle().skip(1))
            .all(|(&step, &next)| gap_after(steps[step].1, steps[next].0) <= allowed)
    {
        return Ok((!order.is_sorted()).then_some(order));
    }
    first.map_or(Ok(None), Err)
}

/// [`only_circuit`] once ends near each other are one place.
///
/// How near is not known beforehand, only that it is no more than `allowed`,
/// which two corners of a small loop may be as well. So it is worked up to in
/// steps of two, and the first order counts: ends are then joined no farther
/// than twice what it takes to join all of them. As soon as an edge would
/// begin and end in one place, corners can no longer be told from ends of
/// one, and there is no order.
///
/// Time and memory are in proportion to the steps.
fn order_within(steps: &[(usize, usize)], points: &[Point3], allowed: f64) -> Option<Vec<usize>> {
    let mut places = points.len();
    for power in (0..=12).rev() {
        let widest = allowed * 0.1_f64.powi(power);
        if matches!(joined(points, widest), Joined::Places(_, count) if count == places) {
            // No more is joined at any distance up to this one.
            continue;
        }
        for part in [0.125, 0.25, 0.5, 1.0] {
            let (place, count) = match joined(points, widest * part) {
                Joined::Places(place, count) => (place, count),
                Joined::TooNearToTell => continue,
                Joined::TooMany => return None,
            };
            if steps.iter().any(|&(a, b)| a != b && place[a] == place[b]) {
                return None;
            }
            let steps: Vec<_> = steps.iter().map(|&(a, b)| (place[a], place[b])).collect();
            if let Some(order) = only_circuit(&steps, count) {
                return Some(order);
            }
            places = count;
        }
    }
    None
}

/// What [`joined`] finds.
enum Joined {
    /// The place of each point, and how many places there are.
    Places(Vec<usize>, usize),
    /// So small a reach is lost in the numbers.
    TooNearToTell,
    /// More points are in one place than edges of a loop can end at.
    TooMany,
}

/// Most points in a cube as wide as the reach. Each step leaves one place and
/// arrives at one, and no place is visited more than twice
/// ([`only_circuit`]), so at most four ends are in one; and points in the same
/// eighth of such a cube are in one place.
const MOST_IN_A_CELL: usize = 4 * 8;

/// Make one place of points no more than `reach` apart, and of what hangs
/// together by such points. The points must all be different.
///
/// They are filed in cells as wide as `reach`, and each is measured against
/// those of the cells round it, which are never more than
/// [`MOST_IN_A_CELL`] each.
fn joined(points: &[Point3], reach: f64) -> Joined {
    let Some(bounds) = Aabb3::try_from_points(points.iter().copied()) else {
        return Joined::TooNearToTell;
    };
    let across = (bounds.max - bounds.min).length() / reach;
    if across >= 1e15 || across.is_nan() {
        return Joined::TooNearToTell;
    }
    // How many points a cell has, and the last one; of each point, the one
    // that was filed before it.
    let mut cells: DetHashMap<[i64; 3], (usize, usize)> = DetHashMap::default();
    let mut filed_before = vec![None; points.len()];
    let mut groups = Groups::new(points.len());
    for (index, &point) in points.iter().enumerate() {
        let way = point - bounds.min;
        #[allow(clippy::cast_possible_truncation)]
        let [x, y, z] = way.0.map(|value| (value / reach).floor() as i64);
        for side in 0..27 {
            let near = [x + side % 3 - 1, y + side / 3 % 3 - 1, z + side / 9 - 1];
            let mut next = cells.get(&near).map(|&(_, last)| last);
            while let Some(other) = next {
                if (points[other] - point).length() <= reach {
                    groups.join(index, other);
                }
                next = filed_before[other];
            }
        }
        let (count, last) = cells.entry([x, y, z]).or_insert((0, index));
        if *count == MOST_IN_A_CELL {
            return Joined::TooMany;
        }
        filed_before[index] = (*count > 0).then_some(*last);
        (*count, *last) = (*count + 1, index);
    }
    let mut numbers: HashMap<usize, usize> = HashMap::new();
    let place = (0..points.len())
        .map(|index| {
            let next = numbers.len();
            *numbers.entry(groups.of(index)).or_insert(next)
        })
        .collect();
    Joined::Places(place, numbers.len())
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
    #![allow(clippy::unwrap_used)]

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

    /// Steps between `corners`, in the order of `listed`, each with ends of
    /// its own up to `off` from them.
    fn loose(
        corners: &[[f64; 3]],
        listed: &[usize],
        off: f64,
    ) -> (Vec<(usize, usize)>, Vec<Point3>) {
        let mut points = Vec::new();
        let mut end = |corner: usize| {
            let by = [0.0, off, -off][points.len() % 3];
            let [x, y, z] = corners[corner % corners.len()];
            points.push(Point3::new(x + by, y, z - by / 2.0));
            points.len() - 1
        };
        let steps = listed.iter().map(|&at| (end(at), end(at + 1))).collect();
        (steps, points)
    }

    /// Ends a rounding apart are one place, in any order, however small the
    /// loop, as long as its corners are farther apart than that.
    #[test]
    fn ends_near_each_other_are_one_place() {
        for (size, off, allowed) in [
            (10.0, 1e-9, 1e-7),
            (10.0, 1e-8, 1e-7),
            (1e6, 1e-9, 1e-3),
            // All of the loop is within what the file is known to.
            (1e-6, 1e-12, 1e-3),
            (1e-3, 1e-7, 0.1),
        ] {
            let corners = [
                [0.0; 3],
                [size, 0.0, 0.0],
                [size, size, 0.0],
                [0.0, size, 0.0],
            ];
            let order = |listed: &[usize]| {
                let (steps, points) = loose(&corners, listed, off);
                order_of(&steps, &points, allowed)
            };
            assert_eq!(order(&[0, 1, 2, 3]), Ok(None), "{size}");
            for listed in [[0, 2, 1, 3], [0, 3, 2, 1], [0, 1, 3, 2], [0, 2, 3, 1]] {
                let found = order(&listed).unwrap().unwrap();
                let walked: Vec<usize> = found.iter().map(|&at| listed[at]).collect();
                assert_eq!(walked, [0, 1, 2, 3], "{size} {listed:?}");
            }
            // One missing, and one the wrong way round.
            assert!(order(&[0, 2, 3]).is_err() || size < allowed);
            let (mut steps, points) = loose(&corners, &[0, 2, 1, 3], off);
            steps[1] = (steps[1].1, steps[1].0);
            assert_eq!(order_within(&steps, &points, allowed), None);
        }
    }

    /// Two corners across a neck, nearer to each other than the file is known
    /// to, stay two where the ends at each are nearer still; and an edge no
    /// longer than the noise is not shrunk to a point to find an order.
    #[test]
    fn corners_are_not_joined() {
        let neck = [
            [0.0, 0.0, 0.0],
            [5.0, 5.0, 0.0],
            [-5.0, 5.0, 0.0],
            [-1e-6, 0.0, 0.0],
            [-5.0, -5.0, 0.0],
            [5.0, -5.0, 0.0],
        ];
        let listed = [0, 3, 1, 5, 2, 4];
        let (steps, points) = loose(&neck, &listed, 1e-9);
        let found = order_of(&steps, &points, 1e-3).unwrap().unwrap();
        let walked: Vec<usize> = found.iter().map(|&at| listed[at]).collect();
        assert_eq!(walked, [0, 1, 2, 3, 4, 5]);

        let short = [
            [0.0; 3],
            [10.0, 0.0, 0.0],
            [10.0, 1e-8, 0.0],
            [0.0, 10.0, 0.0],
        ];
        for off in [2e-9, 4e-9, 8e-9, 1e-8, 2e-8, 3e-8] {
            let listed = [0, 2, 1, 3];
            let (steps, points) = loose(&short, &listed, off);
            let found = order_of(&steps, &points, 1e-7);
            assert_eq!(found, Ok(Some(vec![0, 2, 1, 3])), "{off}");
        }
        // Where the gap is wider than an edge is long there is no telling.
        let (steps, mut points) = loose(&short, &[0, 2, 1, 3], 0.0);
        points[1] = Point3::new(10.0 + 3e-8, 0.0, 0.0);
        assert!(order_of(&steps, &points, 1e-7).is_err());
        // In order it is let pass, as the gaps are.
        let (steps, points) = loose(&short, &[0, 1, 2, 3], 1e-8);
        assert_eq!(order_of(&steps, &points, 1e-7), Ok(None));
    }

    /// Ends more than twice as far apart as those that meet are never taken
    /// for one place, whatever the numbers, and wherever in its corner the
    /// loose end lies.
    #[test]
    fn twice_the_gap_tells_corners_apart() {
        for scale in 0..60 {
            let gap = 1e-9 * 1.25_f64.powi(scale);
            for way in [[1.0_f64, 0.0], [0.0, 1.0], [0.0, -1.0], [0.6, 0.8]] {
                let wide = gap * (2.01 + way[1].abs());
                let corners = [
                    [0.0; 3],
                    [12.0, 0.0, 0.0],
                    [12.0, wide, 0.0],
                    [0.0, wide, 0.0],
                ];
                for listed in [[0, 2, 1, 3], [0, 3, 2, 1], [0, 1, 3, 2], [0, 2, 3, 1]] {
                    let (steps, mut points) = loose(&corners, &listed, 0.0);
                    points[0] = Point3::new(gap * way[0], gap * way[1], 0.0);
                    let found = order_of(&steps, &points, gap * 30.0).unwrap().unwrap();
                    let walked: Vec<usize> = found.iter().map(|&at| listed[at]).collect();
                    assert_eq!(walked, [0, 1, 2, 3], "{gap} {way:?} {listed:?}");
                }
            }
        }
    }

    /// The ends of very many edges are looked at in cells, not in pairs.
    #[test]
    fn a_long_loop_is_put_in_order() {
        let count = 50_000;
        let corner = |at: usize| {
            let (sin, cos) = (std::f64::consts::TAU * at as f64 / count as f64).sin_cos();
            [1e3 * cos, 1e3 * sin, 0.0]
        };
        let corners: Vec<[f64; 3]> = (0..count).map(corner).collect();
        let listed: Vec<usize> = (0..count).map(|at| at * 7 % count).collect();
        let (steps, points) = loose(&corners, &listed, 1e-9);
        let found = order_of(&steps, &points, 1e-7).unwrap().unwrap();
        assert!(
            found
                .iter()
                .enumerate()
                .all(|(at, &step)| listed[step] == at)
        );
    }
}
