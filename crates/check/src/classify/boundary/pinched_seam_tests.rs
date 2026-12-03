//! Trim membership on a cylinder face whose hole is pinched to the outer
//! wire at a doubled seam vertex (review of #2114).
//!
//! The outer walk passes the seam's bottom vertex twice, once on each side
//! of the cut-open chart. Splicing the hole into the first visit the stored
//! wire happened to reach put it on the wrong side for three of the four
//! starts: the hole's interior read as material and intact wall beside the
//! seam as void. Every start must give the same, correct answers.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use super::surface_point_in_face;
use remus_topology::Topology;
use remus_topology::test_utils::{SeamPinchedCylinder, make_seam_pinched_cylinder_face};

/// `(du, v)` from the seam on the `u = 2π` side, and whether the point is on
/// the face. The hole's corners are `(0, 0)`, `(-0.4, 1.5)`, `(-0.1, 3)`.
const PROBES: [(f64, f64, bool); 9] = [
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

#[test]
fn pinched_hole_reads_alike_from_every_outer_start() {
    for mirrored in [false, true] {
        let side = if mirrored { -1.0 } else { 1.0 };
        for outer_start in 0..4 {
            let mut topo = Topology::new();
            let fixture = make_seam_pinched_cylinder_face(&mut topo, outer_start, mirrored);
            for (du, v, on_face) in PROBES {
                let point = SeamPinchedCylinder::point(side * du, v);
                assert_eq!(
                    surface_point_in_face(&topo, fixture.face, point).unwrap(),
                    on_face,
                    "mirrored {mirrored}, outer start {outer_start}: ({}, {v})",
                    side * du
                );
            }
        }
    }
}
