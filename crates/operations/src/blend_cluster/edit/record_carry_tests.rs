//! Oracles for [`super::members_by_record`] and [`super::proven`]: which
//! member identities a group edit's own records prove.
//!
//! The topology is synthetic (one hexagonal prism standing for the source,
//! a second for the result) and only the handles are read: the records are
//! a face map, so plane faces stand in for blends and supports alike.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_topology::Topology;
use remus_topology::face::FaceId;

use super::identity_carry_tests::{band, prism};
use super::{carry, members_by_record, proven};
use crate::blend_cluster::BlendCluster;
use crate::evolution::EvolutionMap;

struct Part {
    topo: Topology,
    /// Source faces: top, bottom, then the six sides.
    s: Vec<FaceId>,
    /// Result faces, in the same order.
    r: Vec<FaceId>,
}

const TOP: usize = 0;
const BOTTOM: usize = 1;
/// Side `k` of a prism.
const fn side(k: usize) -> usize {
    k + 2
}

fn part() -> Part {
    let mut topo = Topology::new();
    let (_, top, bottom, sides) = prism(&mut topo);
    let (_, top_r, bottom_r, sides_r) = prism(&mut topo);
    Part {
        topo,
        s: [vec![top, bottom], sides].concat(),
        r: [vec![top_r, bottom_r], sides_r].concat(),
    }
}

/// The group of `members` (each a band: its faces and its supports, as
/// indices into the source faces).
fn group(part: &Part, members: &[(&[usize], &[usize])]) -> BlendCluster {
    let at = |faces: &[usize]| faces.iter().map(|&face| part.s[face]).collect::<Vec<_>>();
    BlendCluster {
        seed: part.s[members[0].0[0]],
        seed_is_member: true,
        members: members
            .iter()
            .map(|(faces, supports)| band(at(faces), at(supports)))
            .collect(),
        supports: Vec::new(),
        boundary_faces: Vec::new(),
        sharp_edges: Vec::new(),
        sharp_vertices: Vec::new(),
        reblend_order: Vec::new(),
    }
}

/// The route's composed record: `kept` faces carried to their namesakes,
/// `removed` member faces deleted, and each `built` result face generated
/// from the source faces it was built between.
fn record(
    part: &Part,
    kept: &[usize],
    removed: &[usize],
    built: &[(usize, &[usize])],
) -> EvolutionMap {
    let mut map = EvolutionMap::exact();
    for &face in kept {
        map.add_modified(part.s[face].index(), part.r[face].index());
    }
    for &face in removed {
        map.add_deleted(part.s[face].index());
    }
    for &(face, between) in built {
        for &source in between {
            map.add_generated(part.s[source].index(), part.r[face].index());
        }
    }
    map
}

fn pairs(part: &Part, pairs: &[(usize, usize)]) -> Vec<(usize, usize)> {
    let mut pairs: Vec<_> = pairs
        .iter()
        .map(|&(from, to)| (part.s[from].index(), part.r[to].index()))
        .collect();
    pairs.sort_unstable();
    pairs
}

/// Two bands on different support pairs, each rebuilt between its own.
#[test]
fn a_member_is_the_face_rebuilt_between_its_supports() {
    let part = part();
    let group = group(
        &part,
        &[(&[side(0)], &[TOP, side(1)]), (&[side(2)], &[TOP, side(3)])],
    );
    let map = record(
        &part,
        &[TOP, BOTTOM, side(1), side(3)],
        &[side(0), side(2)],
        &[(side(0), &[TOP, side(1)]), (side(2), &[TOP, side(3)])],
    );
    assert_eq!(
        members_by_record(&part.topo, &group, &map),
        pairs(&part, &[(side(0), side(0)), (side(2), side(2))])
    );
}

/// A member rolling on another member (a corner patch on its bands) lies
/// on that member's supports too, and is the face rebuilt between them all.
#[test]
fn a_member_on_another_member_reads_that_members_supports() {
    let part = part();
    let group = group(
        &part,
        &[
            (&[side(0)], &[TOP, side(1)]),
            (&[side(4)], &[side(0), side(3)]),
        ],
    );
    let map = record(
        &part,
        &[TOP, BOTTOM, side(1), side(3)],
        &[side(0), side(4)],
        &[
            (side(0), &[TOP, side(1)]),
            (side(4), &[TOP, side(1), side(3)]),
        ],
    );
    assert_eq!(
        members_by_record(&part.topo, &group, &map),
        pairs(&part, &[(side(0), side(0)), (side(4), side(4))])
    );
}

/// Two members between the same supports, or two faces rebuilt between
/// them, cannot be told apart by the record: neither is named.
#[test]
fn members_or_rebuilt_faces_sharing_their_supports_are_not_named() {
    let part = part();
    let twins = group(
        &part,
        &[
            (&[side(0)], &[TOP, BOTTOM]),
            (&[side(2)], &[TOP, BOTTOM]),
            (&[side(4)], &[TOP, side(5)]),
        ],
    );
    let map = record(
        &part,
        &[TOP, BOTTOM, side(5)],
        &[side(0), side(2), side(4)],
        &[
            (side(0), &[TOP, BOTTOM]),
            (side(2), &[TOP, BOTTOM]),
            (side(4), &[TOP, side(5)]),
        ],
    );
    assert_eq!(
        members_by_record(&part.topo, &twins, &map),
        pairs(&part, &[(side(4), side(4))])
    );

    // One member, but the re-blend built two faces between its supports.
    let single = group(&part, &[(&[side(0)], &[TOP, BOTTOM])]);
    let split = record(
        &part,
        &[TOP, BOTTOM],
        &[side(0)],
        &[(side(0), &[TOP, BOTTOM]), (side(1), &[TOP, BOTTOM])],
    );
    assert!(members_by_record(&part.topo, &single, &split).is_empty());
}

/// A band of several faces, a member the removal did not delete, and a
/// rebuilt face that is already an image or has no settled origin name
/// nothing.
#[test]
fn only_a_removed_single_face_member_and_an_unclaimed_face_pair() {
    let part = part();
    let several = group(&part, &[(&[side(0), side(1)], &[TOP, BOTTOM])]);
    let map = record(
        &part,
        &[TOP, BOTTOM],
        &[side(0), side(1)],
        &[(side(0), &[TOP, BOTTOM])],
    );
    assert!(members_by_record(&part.topo, &several, &map).is_empty());

    let single = group(&part, &[(&[side(0)], &[TOP, BOTTOM])]);
    let kept = record(
        &part,
        &[TOP, BOTTOM, side(0)],
        &[],
        &[(side(1), &[TOP, BOTTOM])],
    );
    assert!(members_by_record(&part.topo, &single, &kept).is_empty());

    let mut claimed = record(
        &part,
        &[TOP, BOTTOM],
        &[side(0)],
        &[(side(0), &[TOP, BOTTOM])],
    );
    claimed.add_modified(part.s[side(3)].index(), part.r[side(0)].index());
    assert!(members_by_record(&part.topo, &single, &claimed).is_empty());

    let mut unsettled = record(
        &part,
        &[TOP, BOTTOM],
        &[side(0)],
        &[(side(0), &[TOP, BOTTOM])],
    );
    unsettled.add_unresolved(part.r[side(0)].index(), Vec::new());
    assert!(members_by_record(&part.topo, &single, &unsettled).is_empty());
}

/// An identity is construction history only when incidence finds it and
/// the records name it: the records must name everything incidence carried,
/// and a pair only the records name is left out.
#[test]
fn only_identities_the_records_and_incidence_both_find_are_proven() {
    let part = part();
    let composed = record(
        &part,
        &[TOP, BOTTOM],
        &[side(0), side(2)],
        &[(side(0), &[TOP, BOTTOM]), (side(2), &[TOP, side(3)])],
    );
    let named = pairs(&part, &[(side(0), side(0))]);
    let bind = |bound: &[(usize, usize)]| {
        let mut inferred = composed.clone();
        for &(from, to) in bound {
            carry(&mut inferred, part.s[from].index(), part.r[to].index());
        }
        inferred
    };
    // Incidence carried exactly what the records name.
    assert_eq!(
        proven(&named, &composed, &bind(&[(side(0), side(0))])),
        Some(named.clone())
    );
    // Incidence carried nothing: the recorded pair is not an identity. A
    // face a later stage built from a rebuilt band composes to that band's
    // supports, and only the records would call it the band.
    assert_eq!(proven(&named, &composed, &bind(&[])), Some(Vec::new()));
    // Incidence carried a member the records do not name.
    assert_eq!(
        proven(
            &named,
            &composed,
            &bind(&[(side(0), side(0)), (side(2), side(2))])
        ),
        None
    );
    // Incidence carried the named member onto another face.
    assert_eq!(
        proven(&named, &composed, &bind(&[(side(0), side(2))])),
        None
    );
}
