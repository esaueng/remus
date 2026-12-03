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
//!
//! Round 4: a slit on a partial wall, which has no periodic seam (finding
//! 1), and a ring drifting in height past the tolerance (finding 3) are not
//! spliced, and their trims are the stored ones exactly; a bottom rim
//! stored as a rational NURBS circle with short spans (finding 2) is
//! spliced and classifies correctly.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use super::surface_point_in_face;
use crate::util::{face_hole_polygons, face_polygon, face_trim_polygons};
use remus_topology::Topology;
use remus_topology::face::FaceId;
use remus_topology::test_utils::{
    OffSeamSlitSpec, RingedCylinderSpec, SeamCylinderSpec, SeamHole, make_off_seam_slit_face,
    make_ringed_cylinder_face, make_seam_cylinder_face, unit_cylinder_point,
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

/// The trim polygons are the stored outer and hole polygons, bit for bit.
fn assert_stored_trims(topo: &Topology, face: FaceId, what: &str) {
    let (outer, holes) = face_trim_polygons(topo, face).unwrap();
    assert_eq!(outer, face_polygon(topo, face).unwrap(), "{what}: outer");
    assert_eq!(
        holes,
        face_hole_polygons(topo, face).unwrap(),
        "{what}: holes"
    );
}

/// Probes the face and returns the misreadings.
fn misread(topo: &Topology, face: FaceId, probes: &[(f64, f64, bool)], what: &str) -> Vec<String> {
    probes
        .iter()
        .filter_map(|&(du, v, on_face)| {
            let read = surface_point_in_face(topo, face, unit_cylinder_point(du, v)).unwrap();
            (read != on_face).then(|| format!("{what}: ({du}, {v}) read {read}"))
        })
        .collect()
}

/// Round 4, finding 1: a doubled ruling on a partial wall (no periodic
/// seam) beside a pocket keeps the stored trims, and the pocket stays a
/// hole, for every start of every wire and both inner-wire orders.
#[test]
fn a_slit_off_the_seam_keeps_the_stored_trims() {
    let probes = [
        (1.5, 2.5, false),
        (1.35, 2.1, false),
        (0.5, 1.0, true),
        (1.02, 1.0, true),
        (0.98, 1.0, true),
        (1.5, 1.0, true),
        (1.0, 3.5, true),
        (1.9, 2.5, true),
        (3.0, 2.0, false),
        (-1.0, 2.0, false),
    ];
    let mut failures = Vec::new();
    for outer_start in 0..5 {
        for slit_start in 0..2 {
            for pocket_start in 0..4 {
                for pocket_first in [false, true] {
                    let spec = OffSeamSlitSpec {
                        outer_start,
                        slit_start,
                        pocket_start,
                        pocket_first,
                    };
                    let mut topo = Topology::new();
                    let face = make_off_seam_slit_face(&mut topo, &spec);
                    let what = format!("{spec:?}");
                    assert_stored_trims(&topo, face, &what);
                    failures.extend(misread(&topo, face, &probes, &what));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

fn ringed(ring_arcs: usize, ring_start: usize, tail: bool) -> RingedCylinderSpec {
    RingedCylinderSpec {
        outer_arcs: 1,
        outer_start: 0,
        ring_arcs,
        ring_start,
        tail,
        descending_rims: false,
        ring_winds_with_outer: false,
        ring_first: false,
        outer_nurbs: false,
        ring_lift: 0.0,
        outer_nurbs_descending: false,
        second_slit: None,
    }
}

/// The whole wall `z ∈ [0, 4]` is on the face, nothing above or below.
const WALL_PROBES: [(f64, f64, bool); 8] = [
    (0.3, 0.5, true),
    (2.0, 2.0, true),
    (-2.5, 3.5, true),
    (-0.05, 3.0, true),
    (0.5, 4.5, false),
    (2.0, -0.5, false),
    (-2.0, 4.2, false),
    (-0.05, -0.2, false),
];

/// Round 4, finding 2: a bottom rim stored as one rational NURBS circle with
/// three short quarter spans is spliced, and the wall classifies whole, for
/// every ring start and tail.
#[test]
fn a_nurbs_rim_with_short_spans_classifies_the_whole_wall() {
    let mut failures = Vec::new();
    for tail in [false, true] {
        for ring_start in 0..4 + if tail { 2 } else { 0 } {
            let spec = RingedCylinderSpec {
                outer_nurbs: true,
                ..ringed(4, ring_start, tail)
            };
            let mut topo = Topology::new();
            let face = make_ringed_cylinder_face(&mut topo, &spec).face;
            failures.extend(misread(&topo, face, &WALL_PROBES, &format!("{spec:?}")));
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

/// Round 4, finding 3: a ring drifting `1.5 tol` in height end to end is no
/// ring; its trims are the stored ones from every arc it starts at.
#[test]
fn a_drifting_ring_keeps_the_stored_trims_from_every_start() {
    for tail in [false, true] {
        for ring_start in 0..3 + if tail { 2 } else { 0 } {
            let spec = RingedCylinderSpec {
                ring_lift: 7.5e-8,
                ..ringed(3, ring_start, tail)
            };
            let mut topo = Topology::new();
            let face = make_ringed_cylinder_face(&mut topo, &spec).face;
            assert_stored_trims(&topo, face, &format!("{spec:?}"));
        }
    }
}

/// Round 5, finding 2: the short-span NURBS rim reversed and stored under
/// the descending trim `(1, 0)` (the same rim, run the same way round)
/// classifies the whole wall as the ascending encoding does.
#[test]
fn a_descending_nurbs_rim_classifies_as_the_ascending_one() {
    let mut failures = Vec::new();
    for tail in [false, true] {
        for ring_start in 0..4 + if tail { 2 } else { 0 } {
            for outer_nurbs_descending in [false, true] {
                let spec = RingedCylinderSpec {
                    outer_nurbs: true,
                    outer_nurbs_descending,
                    ..ringed(4, ring_start, tail)
                };
                let mut topo = Topology::new();
                let face = make_ringed_cylinder_face(&mut topo, &spec).face;
                failures.extend(misread(&topo, face, &WALL_PROBES, &format!("{spec:?}")));
            }
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

/// Round 5, finding 1: a second doubled ruling from rim to rim at `u = π/2`
/// beside the boss-wall slit and ring is no boss wall: the trims are the
/// stored ones, so every point reads the same whatever the order of the
/// inner wires.
#[test]
fn two_slits_keep_the_stored_trims_in_every_order() {
    let probes = [(1.0, 2.0), (0.3, 0.5), (2.0, 2.0), (-2.5, 3.5), (0.5, 4.5)];
    let mut readings: Vec<(String, Vec<bool>)> = Vec::new();
    for tail in [false, true] {
        for ring_first in [false, true] {
            for position in 0..3 {
                let spec = RingedCylinderSpec {
                    outer_arcs: 4,
                    second_slit: Some(position),
                    ring_first,
                    ..ringed(4, 0, tail)
                };
                let mut topo = Topology::new();
                let face = make_ringed_cylinder_face(&mut topo, &spec).face;
                let what = format!("{spec:?}");
                assert_stored_trims(&topo, face, &what);
                let read = probes
                    .iter()
                    .map(|&(du, v)| {
                        surface_point_in_face(&topo, face, unit_cylinder_point(du, v)).unwrap()
                    })
                    .collect();
                readings.push((what, read));
            }
        }
    }
    for (what, read) in &readings[1..] {
        assert_eq!(read, &readings[0].1, "{what} against {}", readings[0].0);
    }
}
