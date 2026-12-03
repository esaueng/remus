//! Trim membership on cylinder faces whose holes touch the outer wire at
//! vertices of a doubled seam (reviews of #2114).
//!
//! The outer walk passes each such vertex twice, once on each side of the
//! cut-open chart. Splicing a hole into one of those visits put it on the
//! wrong side for some outer-wire starts (round 2), for rims stored with
//! descending trims (round 3, finding 1), for a hole leaving along the seam
//! beside a second hole (finding 2), and could not represent a hole across
//! the seam at all (finding 3). Such holes are never spliced: they keep
//! their stored reading, which answers every probe correctly whatever the
//! storage.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use super::surface_point_in_face;
use remus_topology::Topology;
use remus_topology::test_utils::{
    SeamCylinderSpec, SeamHole, make_seam_cylinder_face, unit_cylinder_point,
};

/// The left triangle's corners, `(du, v)` from the seam.
const LEFT: [(f64, f64); 3] = [(0.0, 0.0), (-0.4, 1.5), (-0.1, 3.0)];
/// The right triangle (the left one mirrored, in wire order).
const RIGHT: [(f64, f64); 3] = [(0.0, 0.0), (0.1, 3.0), (0.4, 1.5)];
/// A diamond across the seam between its split vertices at `v = 1, 3`.
const DIAMOND: [(f64, f64); 4] = [(0.0, 1.0), (-0.4, 2.0), (0.0, 3.0), (0.4, 2.0)];

/// Probes `(du, v, on the face)` for the left triangle alone.
const LEFT_PROBES: [(f64, f64, bool); 9] = [
    // Inside the hole.
    (-0.167, 1.5, false),
    (-0.2, 2.0, false),
    (-0.08, 0.5, false),
    (-0.15, 2.5, false),
    // Wall beside it, across the seam and far round.
    (-0.35, 2.0, true),
    (-0.02, 2.0, true),
    (0.2, 2.0, true),
    (0.05, 0.5, true),
    (-1.5, 1.0, true),
];

/// Classifies every probe on the face `spec` builds, for every outer-wire
/// start and both stored rim directions, and returns the misreadings.
fn misreadings(splits: &[f64], holes: &[SeamHole<'_>], probes: &[(f64, f64, bool)]) -> Vec<String> {
    let mut failures = Vec::new();
    let outer_len = 2 + 2 * (splits.len() + 1);
    for outer_start in 0..outer_len {
        for descending_rims in [false, true] {
            let mut topo = Topology::new();
            let spec = SeamCylinderSpec {
                seam_splits: splits,
                holes,
                outer_start,
                descending_rims,
            };
            let fixture = make_seam_cylinder_face(&mut topo, &spec);
            for &(du, v, on_face) in probes {
                let point = unit_cylinder_point(du, v);
                let read = surface_point_in_face(&topo, fixture.face, point).unwrap();
                if read != on_face {
                    failures.push(format!(
                        "outer start {outer_start}, descending {descending_rims}: \
                         ({du}, {v}) read {read}"
                    ));
                }
            }
        }
    }
    failures
}

fn plain(corners: &[(f64, f64)]) -> SeamHole<'_> {
    SeamHole {
        corners,
        seam_tangent: false,
    }
}

/// Round 2: a triangle pinched to the seam's bottom vertex, on either side.
#[test]
fn pinched_hole_reads_alike_from_every_outer_start() {
    let mirrored: Vec<_> = LEFT_PROBES
        .iter()
        .map(|&(du, v, on)| (-du, v, on))
        .collect();
    let mut failures = misreadings(&[], &[plain(&LEFT)], &LEFT_PROBES);
    failures.extend(misreadings(&[], &[plain(&RIGHT)], &mirrored));
    assert!(failures.is_empty(), "{failures:#?}");
}

/// Round 3, finding 1: the rims stored with descending trims and used
/// reversed (the same face) read exactly as ascending ones; covered by
/// [`misreadings`] for every case, pinned here for the reviewer's probe.
#[test]
fn descending_rim_trims_keep_the_pinched_hole() {
    let probe = [(-0.167, 1.5, false)];
    let failures = misreadings(&[], &[plain(&LEFT)], &probe);
    assert!(failures.is_empty(), "{failures:#?}");
}

/// Round 3, finding 2: a hole leaving and arriving along the seam beside a
/// second hole at the same vertex, in either inner-wire order.
#[test]
fn a_seam_tangent_hole_keeps_its_neighbour_at_the_same_vertex() {
    let tangent_left = SeamHole {
        corners: &LEFT,
        seam_tangent: true,
    };
    let probes = [
        (-0.167, 1.5, false),
        (-0.2, 2.0, false),
        (-0.15, 2.5, false),
        (0.167, 1.5, false),
        (0.2, 2.0, false),
        (0.15, 2.5, false),
        (-0.35, 2.0, true),
        (0.35, 2.0, true),
        (-0.03, 2.0, true),
        (0.03, 2.0, true),
        (-1.5, 1.0, true),
        (1.5, 3.5, true),
    ];
    let mut failures = misreadings(&[], &[tangent_left, plain(&RIGHT)], &probes);
    failures.extend(misreadings(&[], &[plain(&RIGHT), tangent_left], &probes));
    assert!(failures.is_empty(), "{failures:#?}");
}

/// Round 3, finding 3: a diamond across the doubled seam, its top and
/// bottom corners on the seam's split vertices.
#[test]
fn a_hole_across_the_doubled_seam_reads_as_a_hole() {
    let probes = [
        (-0.2, 2.0, false),
        (0.2, 2.0, false),
        (-0.05, 1.5, false),
        (0.05, 2.5, false),
        (-0.35, 1.3, true),
        (0.35, 2.7, true),
        (0.5, 2.0, true),
        (-0.5, 2.0, true),
        (0.05, 0.5, true),
        (-0.05, 3.5, true),
        (2.0, 1.0, true),
    ];
    let failures = misreadings(&[1.0, 3.0], &[plain(&DIAMOND)], &probes);
    assert!(failures.is_empty(), "{failures:#?}");
}
