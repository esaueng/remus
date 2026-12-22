//! Run-out clearance readings against closed forms.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::vec::Vec3;

use super::*;
use crate::distance::exact_trim::homogeneous;
use crate::distance::exact_trim::tests::{angle, unit_cylinder};

/// A band patch crossing a cap's plane `0.0025` inside its rim, with a
/// bounding ball far smaller than that, is not taken as clear of the cap.
#[test]
fn a_patch_through_a_disk_near_its_rim_is_refused() {
    let mut topo = Topology::new();
    let (caps, _) = unit_cylinder(&mut topo);
    let exempt = Exempt::new(Vec::new(), 1.0);
    for (face, height) in caps {
        let context =
            FaceContext::read(&topo, face, &Frame::at(Point3::new(0.0, 0.0, 0.0))).unwrap();
        for k in 0..32 {
            let (s, c) = angle(k, 32).sin_cos();
            let centre = Point3::new(0.9975 * c, 0.9975 * s, height);
            let along = Vec3::new(-s, c, 0.0) * 3e-4;
            let up = Vec3::new(0.0, 0.0, 3e-4);
            let patch: Patch = vec![
                vec![
                    homogeneous(centre - along - up, 1.0),
                    homogeneous(centre + along - up, 1.0),
                ],
                vec![
                    homogeneous(centre - along + up, 1.0),
                    homogeneous(centre + along + up, 1.0),
                ],
            ];
            let met = band_meets_face(patch, &context, &exempt, &mut work_budget(), 0).unwrap();
            assert!(met.is_some(), "cap at {height}, angle {k}: taken as clear");
            // The same patch outside the rim is clear.
            let outside = Point3::new(1.0025 * c, 1.0025 * s, height);
            let patch: Patch = vec![
                vec![
                    homogeneous(outside - along - up, 1.0),
                    homogeneous(outside + along - up, 1.0),
                ],
                vec![
                    homogeneous(outside - along + up, 1.0),
                    homogeneous(outside + along + up, 1.0),
                ],
            ];
            let met = band_meets_face(patch, &context, &exempt, &mut work_budget(), 0).unwrap();
            assert!(met.is_none(), "cap at {height}, angle {k}: outside refused");
        }
    }
}

/// Far from the origin, read relative to a vertex of the part, a box about a
/// run-out vertex carries the rounding allowance of the part's size: at
/// `2^28` an allowance read from the coordinates alone would be a
/// half-diagonal of about `4.6e-4`, past the `4e-4` ball.
#[test]
fn far_out_boxes_keep_the_part_s_rounding() {
    let far = Point3::new(268_435_456.0, 15.0, 0.0);
    let global = Bounds::of(&[homogeneous(far, 1.0)]).unwrap();
    assert!(global.half_diagonal() > 4e-4);
    let frame = Frame::at(Point3::new(268_435_441.0, 0.0, 0.0));
    let vertex = frame.local(far);
    assert_eq!((vertex.x(), vertex.y(), vertex.z()), (15.0, 15.0, 0.0));
    assert!(frame.global(vertex) == far);
    let exempt = Exempt::new(vec![vertex], 2.0);
    let local = Bounds::of(&[homogeneous(vertex, 1.0)]).unwrap();
    assert!(local.half_diagonal() < 1e-10);
    assert!(exempt.covers(&local));
    // The shift's own rounding: a few units in the last place at `2^28`.
    assert!(frame.error > 0.0 && frame.error < 1e-6);
    assert!((exempt_radius(2.0) - 4e-4).abs() < 1e-18);
    assert!((exempt_radius(40.0) - 4e-3).abs() < 1e-15);
}
