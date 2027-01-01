//! The uncertainty each shape representation takes from those it is joined to.
//!
//! Representations joined by a relationship, or by a body both list, form one
//! group with one uncertainty: the largest any of them states. A group that is
//! placed in an assembly takes the assembly's too, if that is larger, and so
//! on upwards. Every group is settled once, so the work grows with what the
//! file states and not with how often it repeats a body.

use std::collections::HashMap;

use remus_math::tolerance::Tolerance;

/// The largest uncertainty each representation reaches, never below the
/// linear tolerance. `stated` holds every representation's own; `joined` pairs
/// two that share one, and `placed_in` a component with its assembly. Both
/// name only representations in `stated`.
pub(super) fn reached_uncertainties(
    stated: &HashMap<u64, f64>,
    joined: &[(u64, u64)],
    placed_in: &[(u64, u64)],
) -> HashMap<u64, f64> {
    let index: HashMap<u64, usize> = stated
        .keys()
        .enumerate()
        .map(|(index, &representation)| (representation, index))
        .collect();
    let mut groups = Groups::new(index.len());
    for (first, second) in joined {
        groups.join(index[first], index[second]);
    }
    let mut largest = vec![Tolerance::new().linear; index.len()];
    for (representation, &uncertainty) in stated {
        let group = groups.of(index[representation]);
        largest[group] = largest[group].max(uncertainty);
    }
    let mut components: Vec<Vec<usize>> = vec![Vec::new(); index.len()];
    for (component, assembly) in placed_in {
        components[groups.of(index[assembly])].push(groups.of(index[component]));
    }

    // Handed down from the largest, so the first value to reach a group is
    // its last, also where a file places assemblies in each other.
    let mut order: Vec<usize> = (0..index.len()).filter(|&at| groups.of(at) == at).collect();
    order.sort_by(|&a, &b| largest[b].total_cmp(&largest[a]));
    let mut settled = vec![false; index.len()];
    for root in order {
        let uncertainty = largest[root];
        let mut pending = vec![root];
        while let Some(group) = pending.pop() {
            #[cfg(test)]
            tests::record_step();
            if !settled[group] {
                settled[group] = true;
                largest[group] = uncertainty;
                pending.extend_from_slice(&components[group]);
            }
        }
    }
    index
        .into_iter()
        .map(|(representation, index)| (representation, largest[groups.of(index)]))
        .collect()
}

/// Union-find over dense indices.
pub(super) struct Groups {
    parent: Vec<usize>,
    size: Vec<usize>,
}

impl Groups {
    pub(super) fn new(count: usize) -> Self {
        Self {
            parent: (0..count).collect(),
            size: vec![1; count],
        }
    }

    /// The index that stands for the group of `at`.
    pub(super) fn of(&mut self, mut at: usize) -> usize {
        while self.parent[at] != at {
            #[cfg(test)]
            tests::record_step();
            self.parent[at] = self.parent[self.parent[at]];
            at = self.parent[at];
        }
        at
    }

    pub(super) fn join(&mut self, first: usize, second: usize) {
        let (mut larger, mut smaller) = (self.of(first), self.of(second));
        if larger == smaller {
            return;
        }
        if self.size[larger] < self.size[smaller] {
            std::mem::swap(&mut larger, &mut smaller);
        }
        self.parent[smaller] = larger;
        self.size[larger] += self.size[smaller];
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::cell::Cell;
    use std::collections::{HashMap, HashSet};
    use std::fmt::Write as _;

    use remus_math::tolerance::Tolerance;
    use remus_topology::Topology;
    use remus_topology::test_utils::make_unit_cube_manifold;

    use super::reached_uncertainties;
    use crate::step::{read_step_with_report, write_step};

    thread_local! {
        static STEPS: Cell<usize> = const { Cell::new(0) };
    }

    pub(super) fn record_step() {
        STEPS.with(|steps| steps.set(steps.get() + 1));
    }

    fn steps_of<T>(run: impl FnOnce() -> T) -> (T, usize) {
        STEPS.with(|steps| steps.set(0));
        let result = run();
        (result, STEPS.with(Cell::get))
    }

    /// The walk this module replaces: from every representation to all it
    /// reaches.
    fn walked(
        stated: &HashMap<u64, f64>,
        joined: &[(u64, u64)],
        placed_in: &[(u64, u64)],
    ) -> HashMap<u64, f64> {
        let mut next: HashMap<u64, Vec<u64>> = HashMap::new();
        for &(first, second) in joined {
            next.entry(first).or_default().push(second);
            next.entry(second).or_default().push(first);
        }
        for &(component, assembly) in placed_in {
            next.entry(component).or_default().push(assembly);
        }
        stated
            .keys()
            .map(|&from| {
                let mut pending = vec![from];
                let mut visited = HashSet::new();
                let mut largest = Tolerance::new().linear;
                while let Some(at) = pending.pop() {
                    if visited.insert(at) {
                        largest = largest.max(stated[&at]);
                        pending.extend(next.get(&at).into_iter().flatten());
                    }
                }
                (from, largest)
            })
            .collect()
    }

    #[test]
    fn each_representation_reaches_what_a_walk_from_it_would() {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut below = |limit: u64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state % limit
        };
        for round in 0..2000 {
            let count = 1 + below(12);
            let stated: HashMap<u64, f64> = (0..count)
                .map(|at| {
                    (
                        10 * at,
                        [1e-9, 1e-7, 1e-5, 0.003, 0.02, 0.5][below(6) as usize],
                    )
                })
                .collect();
            let mut pairs = |limit: u64| -> Vec<(u64, u64)> {
                (0..below(limit))
                    .map(|_| (10 * below(count), 10 * below(count)))
                    .collect()
            };
            // Placements run either way, so some close a cycle.
            let (joined, placed_in) = (pairs(8), pairs(14));
            let bits = |found: HashMap<u64, f64>| -> HashMap<u64, u64> {
                found.into_iter().map(|(at, v)| (at, v.to_bits())).collect()
            };
            assert_eq!(
                bits(reached_uncertainties(&stated, &joined, &placed_in)),
                bits(walked(&stated, &joined, &placed_in)),
                "round {round}: {stated:?} {joined:?} {placed_in:?}"
            );
        }
    }

    #[test]
    fn a_deep_assembly_is_settled_in_one_pass() {
        const LEVELS: u64 = 100_000;
        let stated: HashMap<u64, f64> = (0..=LEVELS)
            .map(|at| (at, if at == LEVELS { 0.02 } else { 1e-5 }))
            .collect();
        let placed_in: Vec<_> = (0..LEVELS).map(|at| (at, at + 1)).collect();
        let (reached, steps) = steps_of(|| reached_uncertainties(&stated, &[], &placed_in));
        assert!(
            reached
                .values()
                .all(|value| value.to_bits() == 0.02_f64.to_bits())
        );
        assert!(steps <= 3 * stated.len(), "{steps}");
    }

    /// A solid listed again by thousands of representations, plainly and
    /// joined in a chain. A walk from each took the square of their number.
    #[test]
    fn a_solid_listed_thousands_of_times_is_read_in_linear_work() {
        const LISTINGS: usize = 4000;
        let mut topo = Topology::new();
        let cube = make_unit_cube_manifold(&mut topo);
        let text = write_step(&topo, &[cube]).unwrap();
        let representation = text
            .lines()
            .find(|line| line.contains("ADVANCED_BREP_SHAPE_REPRESENTATION("))
            .unwrap();
        let (_, attrs) = representation.split_once("REPRESENTATION(").unwrap();
        for chained in [false, true] {
            let mut lines = String::new();
            for at in 0..LISTINGS {
                let id = 1_000_000 + at;
                writeln!(lines, "#{id}=SHAPE_REPRESENTATION({attrs}").unwrap();
                if chained && at > 0 {
                    writeln!(
                        lines,
                        "#{}=SHAPE_REPRESENTATION_RELATIONSHIP('','',#{},#{id});",
                        id + LISTINGS,
                        id - 1
                    )
                    .unwrap();
                }
            }
            let end = text.rfind("ENDSEC;").unwrap();
            let repeated = format!("{}{lines}{}", &text[..end], &text[end..]);
            let (solids, steps) = steps_of(|| {
                read_step_with_report(&repeated, &mut Topology::new())
                    .unwrap()
                    .solids()
                    .len()
            });
            assert_eq!(solids, 1);
            assert!((LISTINGS / 2..20 * LISTINGS).contains(&steps), "{steps}");
        }
    }
}
