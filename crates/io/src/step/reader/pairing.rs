//! Pairs among things of which only some go together, as many as there can
//! be, so that how many are left alone does not depend on the order they come
//! in.

use std::collections::{HashMap, VecDeque};

/// Those of `links` that are linked to one another, from one to the next. Each
/// of `links` holds the others that one goes together with, and is held by
/// them.
pub(super) fn groups(links: &[Vec<usize>]) -> Vec<Vec<usize>> {
    let mut seen = vec![false; links.len()];
    let mut groups = Vec::new();
    for first in 0..links.len() {
        if std::mem::replace(&mut seen[first], true) {
            continue;
        }
        let mut group = vec![first];
        let mut next = 0;
        while let Some(&one) = group.get(next) {
            for &other in &links[one] {
                if !std::mem::replace(&mut seen[other], true) {
                    group.push(other);
                }
            }
            next += 1;
        }
        groups.push(group);
    }
    groups
}

/// Pair up one of the [`groups`] so that as few as there can be are left alone
/// but for those that are to `spare`. Any other that `partners` already pairs
/// stays paired, though maybe with others. `spend` is told of each link looked
/// at; its `None` ends the search.
pub(super) fn pair_up(
    group: &[usize],
    links: &[Vec<usize>],
    spare: &[bool],
    partners: &mut [Option<usize>],
    spend: &mut impl FnMut(usize) -> Option<()>,
) -> Option<()> {
    let alone = group.iter().filter(|&&one| partners[one].is_none());
    let (may_be, may_not): (Vec<usize>, Vec<usize>) = alone.partition(|&&one| spare[one]);
    // One left alone has no other to be paired with, however the rest are.
    let settled = may_not.len() == 1 && may_be.is_empty() && !group.iter().any(|&one| spare[one]);
    if may_not.is_empty() || settled {
        return Some(());
    }
    // The group by itself.
    let place: HashMap<usize, usize> = group.iter().zip(0..).map(|(&one, at)| (one, at)).collect();
    let inside: Vec<Vec<usize>> = group
        .iter()
        .map(|&one| links[one].iter().map(|other| place[other]).collect())
        .collect();
    let spare: Vec<bool> = group.iter().map(|&one| spare[one]).collect();
    let mut search = Search {
        links: &inside,
        spare: &spare,
        partners: group
            .iter()
            .map(|&one| partners[one].map(|other| place[&other]))
            .collect(),
        from: Vec::new(),
        base: Vec::new(),
        even: Vec::new(),
    };
    for root in 0..group.len() {
        if search.partners[root].is_none() && !spare[root] {
            // Where there is none now, there is none later either.
            if let Some(end) = search.way_from(root, spend)? {
                search.swap_to(end);
            }
        }
    }
    for (at, &one) in group.iter().enumerate() {
        partners[one] = search.partners[at].map(|other| group[other]);
    }
    Some(())
}

/// A search by Edmonds' method for a way from one left alone to another that
/// takes a link and a pair by turns: its links paired instead of its pairs
/// make one pair more. A way that ends with the pair of one to spare leaves
/// that alone instead. A ring of an odd number on the way can be gone round
/// either way, so all in it count as one, its base.
struct Search<'a> {
    links: &'a [Vec<usize>],
    /// Which of them may be left alone.
    spare: &'a [bool],
    partners: Vec<Option<usize>>,
    /// What each was reached from by a link.
    from: Vec<Option<usize>>,
    /// The one that stands for the rings each is in.
    base: Vec<usize>,
    /// Whether each was reached by a pair, or is where the search started.
    even: Vec<bool>,
}

impl Search<'_> {
    /// The end of the last link of such a way from `root`, if there is any;
    /// it is alone then. The outer `None` means that `spend` ended it.
    #[allow(clippy::option_option)]
    fn way_from(
        &mut self,
        root: usize,
        spend: &mut impl FnMut(usize) -> Option<()>,
    ) -> Option<Option<usize>> {
        let links = self.links;
        let count = links.len();
        spend(count)?;
        self.from = vec![None; count];
        self.base = (0..count).collect();
        self.even = vec![false; count];
        self.even[root] = true;
        let mut queue = VecDeque::from([root]);
        while let Some(one) = queue.pop_front() {
            spend(links[one].len())?;
            for &other in &links[one] {
                if self.base[one] == self.base[other] || self.partners[one] == Some(other) {
                    continue;
                }
                let partner = self.partners[other];
                if other == root || partner.is_some_and(|partner| self.from[partner].is_some()) {
                    spend(count)?;
                    let before = queue.len();
                    self.close_ring(one, other, &mut queue);
                    let found = queue.iter().skip(before).copied();
                    if let Some(spare) = found.into_iter().find(|&at| self.spare[at]) {
                        return Some(self.part(spare));
                    }
                } else if self.from[other].is_none() {
                    self.from[other] = Some(one);
                    let Some(partner) = partner else {
                        return Some(Some(other));
                    };
                    if self.spare[partner] {
                        return Some(self.part(partner));
                    }
                    self.even[partner] = true;
                    queue.push_back(partner);
                }
            }
        }
        Some(None)
    }

    /// Leave this one and its partner alone, and return the latter.
    fn part(&mut self, one: usize) -> Option<usize> {
        let partner = self.partners[one].take()?;
        self.partners[partner] = None;
        Some(partner)
    }

    /// The base before this one on the way back to the root.
    fn before(&self, base: usize) -> Option<usize> {
        let partner = self.partners[base]?;
        self.from[partner].map(|from| self.base[from])
    }

    /// Make one of the ring that the link between two even ones closes.
    fn close_ring(&mut self, one: usize, other: usize, queue: &mut VecDeque<usize>) {
        let count = self.links.len();
        let mut passed = vec![false; count];
        let mut at = Some(self.base[one]);
        while let Some(base) = at {
            passed[base] = true;
            at = self.before(base);
        }
        let mut shared = self.base[other];
        while !passed[shared] {
            let Some(before) = self.before(shared) else {
                break;
            };
            shared = before;
        }
        let mut in_ring = vec![false; count];
        for (mut at, mut next) in [(one, other), (other, one)] {
            while self.base[at] != shared {
                let Some(partner) = self.partners[at] else {
                    break;
                };
                in_ring[self.base[at]] = true;
                in_ring[self.base[partner]] = true;
                self.from[at] = Some(next);
                next = partner;
                let Some(from) = self.from[partner] else {
                    break;
                };
                at = from;
            }
        }
        for at in 0..count {
            if in_ring[self.base[at]] {
                self.base[at] = shared;
                if !std::mem::replace(&mut self.even[at], true) {
                    queue.push_back(at);
                }
            }
        }
    }

    /// Pair the links on the way to `end` instead of its pairs.
    fn swap_to(&mut self, end: usize) {
        let mut at = Some(end);
        while let Some(one) = at {
            let Some(from) = self.from[one] else {
                break;
            };
            at = self.partners[from];
            self.partners[one] = Some(from);
            self.partners[from] = Some(one);
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    /// How few of `left`, a bit for each, are alone at least that are not to
    /// spare, by trying.
    fn fewest(
        links: &[Vec<usize>],
        spare: &[bool],
        left: u32,
        known: &mut [Option<usize>],
    ) -> usize {
        if left == 0 {
            return 0;
        }
        if let Some(known) = known[left as usize] {
            return known;
        }
        let first = left.trailing_zeros() as usize;
        let rest = left & !(1 << first);
        let mut found = usize::from(!spare[first]) + fewest(links, spare, rest, known);
        for &other in &links[first] {
            if rest & (1 << other) != 0 {
                found = found.min(fewest(links, spare, rest & !(1 << other), known));
            }
        }
        known[left as usize] = Some(found);
        found
    }

    /// Pairs found from the first that offers, then as many as there can be,
    /// and then as many as it takes with some to spare.
    fn check_pairs(links: &[Vec<usize>], spare: &[bool]) {
        let count = links.len();
        let mut partners = vec![None; links.len()];
        for one in 0..links.len() {
            let free = links[one].iter().find(|&&other| partners[other].is_none());
            if let (None, Some(&other)) = (partners[one], free) {
                partners[one] = Some(other);
                partners[other] = Some(one);
            }
        }
        for spare in [&vec![false; count][..], spare] {
            let before = partners.clone();
            for group in groups(links) {
                pair_up(&group, links, spare, &mut partners, &mut |_| Some(())).unwrap();
            }
            for (one, partner) in partners.iter().enumerate() {
                if let Some(other) = *partner {
                    assert!(links[one].contains(&other) && partners[other] == Some(one));
                }
                assert!(partner.is_some() || before[one].is_none() || spare[one]);
            }
            let alone = (0..count).filter(|&one| partners[one].is_none() && !spare[one]);
            let known = &mut vec![None; 1 << count];
            let fewest = fewest(links, spare, (1 << count) - 1, known);
            assert_eq!(alone.count(), fewest, "{links:?} {spare:?}");
        }
    }

    fn check(count: usize, spare: &[bool], linked: impl Fn(usize, usize) -> bool) {
        let mut links = vec![Vec::new(); count];
        for one in 0..count {
            for other in 0..one {
                if linked(one, other) {
                    links[one].push(other);
                    links[other].push(one);
                }
            }
        }
        check_pairs(&links, spare);
    }

    /// Every way six can be linked, and many ways ten and fourteen can, rings
    /// of three within rings of five among them, with this or that to spare.
    #[test]
    fn there_are_as_many_pairs_as_there_can_be() {
        let bit = |one: usize, other: usize| one * (one - 1) / 2 + other;
        for set in 0_u32..1 << 15 {
            for spares in 0..=6 {
                let spare: Vec<bool> = (0..6).map(|one| one < spares).collect();
                check(6, &spare, |one, other| set & (1 << bit(one, other)) != 0);
            }
        }
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        for round in 0..3000_u64 {
            let count = if round % 10 == 0 { 14 } else { 10 };
            let set: Vec<bool> = (0..count * count)
                .map(|_| {
                    state ^= state << 13;
                    state ^= state >> 7;
                    state ^= state << 17;
                    state % 100 < 12 + round % 20
                })
                .collect();
            // The pairs of one with itself, which there are none of.
            let spare: Vec<bool> = (0..count).map(|one| set[one * count + one]).collect();
            check(count, &spare, |one, other| set[one * count + other]);
        }
    }

    #[test]
    fn a_search_ends_with_its_allowance() {
        // A row in which the pairs taken first leave both ends alone.
        let links = [vec![1], vec![0, 2], vec![1, 3], vec![2]];
        let start = [None, Some(2), Some(1), None];
        for (allowed, found) in [(5, false), (100, true)] {
            let mut left: usize = allowed;
            let mut partners = start;
            let done = pair_up(
                &[0, 1, 2, 3],
                &links,
                &[false; 4],
                &mut partners,
                &mut |cost| {
                    left = left.checked_sub(cost)?;
                    Some(())
                },
            );
            assert_eq!(done.is_some(), found);
            assert_eq!(partners.iter().all(Option::is_some), found);
        }
    }
}
