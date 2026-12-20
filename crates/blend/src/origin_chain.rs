//! Composing the face records of blends run one after another
//! ([`BlendFaceOrigins::then`]).
//!
//! A selection built a step at a time (a seam, then the edges running into
//! it) has one record per step. A later step trims and can remove what an
//! earlier one built, so the selection's record is the steps' records
//! composed, never their concatenation.

use remus_topology::face::FaceId;

use crate::BlendFaceOrigins;

impl BlendFaceOrigins {
    /// The record of this blend followed by `next`, a blend run on this one's
    /// result: input faces of the first to result faces of the second.
    ///
    /// A blend that runs into an earlier one trims the faces that one built
    /// and can remove them, so the two records are composed rather than
    /// concatenated:
    ///
    /// - an input face survives into each image `next` gives each of its
    ///   images, and is deleted when it had images and `next` left none;
    /// - a face the first blend created follows its images the same way, and
    ///   drops out of the record when `next` removed it;
    /// - a face `next` created is traced to the first blend's input: a base
    ///   that carries an input face names that face, a base the first blend
    ///   created names that face's own bases, and a base nobody could
    ///   attribute leaves the new face unattributed too.
    ///
    /// Returns `None` when the records do not chain: `next` neither carries
    /// nor deletes a face this record put in the result, it carries, deletes
    /// or builds on a face this record never put there, or the two together
    /// give one result face two origins (a new face that is also a carried
    /// one, or one built twice). A composed record would then claim more
    /// than either blend recorded: a face `next` merged with one this record
    /// does not know would otherwise read as carried from one face alone.
    #[must_use]
    pub fn then(&self, next: &Self) -> Option<Self> {
        use std::collections::{BTreeMap, BTreeSet};

        let mut images: BTreeMap<usize, Vec<FaceId>> = BTreeMap::new();
        for &(from, to) in &next.survived {
            images.entry(from.index()).or_default().push(to);
        }
        let mut removed = BTreeSet::new();
        removed.extend(next.deleted.iter().map(|face| face.index()));
        // Where `next` took a face of this record's result: its images, or
        // none when it was removed. `None` when `next` says nothing of it.
        let follow = |face: FaceId| -> Option<&[FaceId]> {
            match images.get(&face.index()) {
                Some(found) => Some(found.as_slice()),
                None if removed.contains(&face.index()) => Some(&[]),
                None => None,
            }
        };

        let mut out = Self {
            deleted: self.deleted.clone(),
            ..Self::default()
        };
        // What each face of this record's result stands for in its input.
        let mut carried: BTreeMap<usize, Vec<FaceId>> = BTreeMap::new();
        let mut made: BTreeMap<usize, &[FaceId]> = BTreeMap::new();
        let mut unattributed: BTreeSet<usize> = BTreeSet::new();
        let mut kept: BTreeMap<usize, bool> = BTreeMap::new();
        for &(from, to) in &self.survived {
            carried.entry(to.index()).or_default().push(from);
            let found = follow(to)?;
            *kept.entry(from.index()).or_default() |= !found.is_empty();
            // A face split and joined again reaches one image twice.
            for &image in found {
                if !out.survived.contains(&(from, image)) {
                    out.survived.push((from, image));
                }
            }
        }
        for &(from, _) in &self.survived {
            if kept.remove(&from.index()) == Some(false) {
                out.deleted.push(from);
            }
        }
        for (face, bases) in &self.created {
            made.insert(face.index(), bases.as_slice());
            for &image in follow(*face)? {
                out.created.push((image, bases.clone()));
            }
        }
        for &face in &self.created_unattributed {
            unattributed.insert(face.index());
            out.created_unattributed.extend(follow(face)?);
        }
        // `next` ran on this record's result: a face it carries or deletes
        // that this record never put there is one the composition cannot
        // account for.
        let in_result = |face: &FaceId| {
            carried.contains_key(&face.index())
                || made.contains_key(&face.index())
                || unattributed.contains(&face.index())
        };
        if !next
            .survived
            .iter()
            .map(|(from, _)| from)
            .chain(&next.deleted)
            .all(in_result)
        {
            return None;
        }
        for (face, bases) in &next.created {
            let mut traced: Vec<FaceId> = Vec::new();
            let mut attributed = true;
            for base in bases {
                let sources: &[FaceId] = if let Some(sources) = carried.get(&base.index()) {
                    sources
                } else if let Some(sources) = made.get(&base.index()) {
                    sources
                } else if unattributed.contains(&base.index()) {
                    attributed = false;
                    &[]
                } else {
                    return None;
                };
                for &source in sources {
                    if !traced.contains(&source) {
                        traced.push(source);
                    }
                }
            }
            if attributed {
                out.created.push((*face, traced));
            } else {
                out.created_unattributed.push(*face);
            }
        }
        out.created_unattributed
            .extend(next.created_unattributed.iter().copied());
        // One origin per result face: a carried face is not also a new one,
        // and a new face is built once.
        let mut claimed = BTreeSet::new();
        claimed.extend(out.survived.iter().map(|(_, to)| to.index()));
        let built = out
            .created
            .iter()
            .map(|(face, _)| face)
            .chain(&out.created_unattributed);
        for face in built {
            if !claimed.insert(face.index()) {
                return None;
            }
        }
        Some(out)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use remus_math::vec::Point3;
    use remus_topology::Topology;
    use remus_topology::builder::make_planar_face;
    use remus_topology::face::FaceId;

    use crate::BlendFaceOrigins;

    /// `count` distinct face handles (the faces themselves are never read).
    fn faces(count: usize) -> Vec<FaceId> {
        let mut topo = Topology::new();
        let triangle = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ];
        (0..count)
            .map(|_| make_planar_face(&mut topo, &triangle, 1e-7).unwrap())
            .collect()
    }

    fn sorted(mut pairs: Vec<(FaceId, FaceId)>) -> Vec<(usize, usize)> {
        pairs.sort_by_key(|(from, to)| (from.index(), to.index()));
        pairs
            .into_iter()
            .map(|(from, to)| (from.index(), to.index()))
            .collect()
    }

    #[test]
    fn a_later_blend_trims_what_an_earlier_one_built() {
        // a, b, c: the input. First: a -> a1, b kept, band p between a, b.
        // Next: p trimmed to p1, c -> c1, band q between p and c.
        let f = faces(8);
        let [a, b, c, a1, p, p1, c1, q] = [f[0], f[1], f[2], f[3], f[4], f[5], f[6], f[7]];
        let first = BlendFaceOrigins {
            survived: vec![(a, a1), (b, b), (c, c)],
            created: vec![(p, vec![a, b])],
            ..BlendFaceOrigins::default()
        };
        let next = BlendFaceOrigins {
            survived: vec![(a1, a1), (b, b), (c, c1), (p, p1)],
            created: vec![(q, vec![p, c])],
            ..BlendFaceOrigins::default()
        };
        let both = first.then(&next).unwrap();
        assert_eq!(
            sorted(both.survived),
            sorted(vec![(a, a1), (b, b), (c, c1)])
        );
        assert!(both.deleted.is_empty());
        assert!(both.created_unattributed.is_empty());
        // The first band follows its trim; the second names the first
        // band's bases where it was built on that band.
        assert_eq!(both.created, vec![(p1, vec![a, b]), (q, vec![a, b, c])]);
    }

    #[test]
    fn a_face_the_later_blend_removed_is_deleted_or_dropped() {
        let f = faces(5);
        let [a, b, a1, p, q] = [f[0], f[1], f[2], f[3], f[4]];
        let first = BlendFaceOrigins {
            survived: vec![(a, a1), (b, b)],
            created: vec![(p, vec![a, b])],
            ..BlendFaceOrigins::default()
        };
        // The later blend consumes the trimmed input face and the band.
        let next = BlendFaceOrigins {
            survived: vec![(b, b)],
            deleted: vec![a1, p],
            created: vec![(q, vec![b])],
            ..BlendFaceOrigins::default()
        };
        let both = first.then(&next).unwrap();
        assert_eq!(sorted(both.survived), vec![(b.index(), b.index())]);
        assert_eq!(both.deleted, vec![a]);
        assert_eq!(both.created, vec![(q, vec![b])]);
    }

    #[test]
    fn a_split_face_is_deleted_only_when_every_piece_is() {
        let f = faces(4);
        let [a, a1, a2, a3] = [f[0], f[1], f[2], f[3]];
        let first = BlendFaceOrigins {
            survived: vec![(a, a1), (a, a2)],
            ..BlendFaceOrigins::default()
        };
        let one_left = BlendFaceOrigins {
            survived: vec![(a2, a3)],
            deleted: vec![a1],
            ..BlendFaceOrigins::default()
        };
        let both = first.then(&one_left).unwrap();
        assert_eq!(sorted(both.survived), vec![(a.index(), a3.index())]);
        assert!(both.deleted.is_empty());

        let none_left = BlendFaceOrigins {
            deleted: vec![a1, a2],
            ..BlendFaceOrigins::default()
        };
        let both = first.then(&none_left).unwrap();
        assert!(both.survived.is_empty());
        assert_eq!(both.deleted, vec![a]);
    }

    #[test]
    fn a_face_built_on_an_unattributed_face_is_unattributed() {
        let f = faces(4);
        let [a, u, u1, q] = [f[0], f[1], f[2], f[3]];
        let first = BlendFaceOrigins {
            survived: vec![(a, a)],
            created_unattributed: vec![u],
            ..BlendFaceOrigins::default()
        };
        let next = BlendFaceOrigins {
            survived: vec![(a, a), (u, u1)],
            created: vec![(q, vec![a, u])],
            ..BlendFaceOrigins::default()
        };
        let both = first.then(&next).unwrap();
        assert!(both.created.is_empty());
        assert_eq!(both.created_unattributed, vec![u1, q]);
    }

    #[test]
    fn records_that_do_not_chain_compose_to_nothing() {
        let f = faces(5);
        let [a, b, p, q, stray] = [f[0], f[1], f[2], f[3], f[4]];
        let first = BlendFaceOrigins {
            survived: vec![(a, a), (b, b)],
            created: vec![(p, vec![a, b])],
            ..BlendFaceOrigins::default()
        };
        // The later record says nothing of the band the first one built.
        let silent = BlendFaceOrigins {
            survived: vec![(a, a), (b, b)],
            ..BlendFaceOrigins::default()
        };
        assert!(first.then(&silent).is_none());
        // The later record builds on a face the first never mentions.
        let unknown = BlendFaceOrigins {
            survived: vec![(a, a), (b, b), (p, p)],
            created: vec![(q, vec![a, stray])],
            ..BlendFaceOrigins::default()
        };
        assert!(first.then(&unknown).is_none());
        // The later record carries an input face and the band onto one face.
        let folded = BlendFaceOrigins {
            survived: vec![(a, a), (b, b), (p, a)],
            ..BlendFaceOrigins::default()
        };
        assert!(first.then(&folded).is_none());
        // The later record merges an input face with one the first never
        // put in its result: `a` alone is not what the merged face carries.
        let merged = BlendFaceOrigins {
            survived: vec![(a, a), (b, b), (p, p), (stray, a)],
            ..BlendFaceOrigins::default()
        };
        assert!(first.then(&merged).is_none());
        // The later record deletes such a face.
        let removed = BlendFaceOrigins {
            survived: vec![(a, a), (b, b), (p, p)],
            deleted: vec![stray],
            ..BlendFaceOrigins::default()
        };
        assert!(first.then(&removed).is_none());
    }

    #[test]
    fn a_face_split_and_joined_again_is_carried_once() {
        let f = faces(4);
        let [a, a1, a2, joined] = [f[0], f[1], f[2], f[3]];
        let first = BlendFaceOrigins {
            survived: vec![(a, a1), (a, a2)],
            ..BlendFaceOrigins::default()
        };
        let next = BlendFaceOrigins {
            survived: vec![(a1, joined), (a2, joined)],
            ..BlendFaceOrigins::default()
        };
        let both = first.then(&next).unwrap();
        assert_eq!(both.survived, vec![(a, joined)]);
        assert!(both.deleted.is_empty());
    }
}
