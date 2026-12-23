#![allow(clippy::unwrap_used, clippy::float_cmp, clippy::panic)]

use super::{BooleanOp, OperationsError, SolidId, Topology, boolean};
use crate::compound_ops::merge_disjoint_solids;
use crate::distance::{material_distance, solid_interference, solid_to_solid_distance};
use crate::primitives::{make_box, make_cylinder, make_sphere, make_torus};
use crate::transform::transform_solid;
use remus_math::mat::Mat4;
use std::f64::consts::PI;

fn block(t: &mut Topology, size: [f64; 3], at: [f64; 3]) -> SolidId {
    let [x, y, z] = size;
    let id = make_box(t, x, y, z).unwrap();
    let [x, y, z] = at;
    transform_solid(t, id, &Mat4::translation(x, y, z)).unwrap();
    id
}

#[track_caller]
fn check(t: &Topology, a: SolidId, b: SolidId, volume: f64, gap: f64) {
    let before = (
        t.cache_identity(),
        t.mutation_ticks(),
        t.allocated_slot_count(),
    );
    let result = solid_interference(t, a, b).unwrap();
    assert_eq!(solid_interference(t, b, a).unwrap(), result);
    assert_eq!(
        (
            t.cache_identity(),
            t.mutation_ticks(),
            t.allocated_slot_count()
        ),
        before
    );
    assert!(
        (result.0 - volume).abs() <= 1e-9 * volume,
        "{result:?} expected {volume}, {gap}"
    );
    assert!(
        (result.1 - gap).abs() <= 1e-10 * gap,
        "{result:?} expected {volume}, {gap}"
    );
    assert!((material_distance(t, a, b).unwrap().distance - gap).abs() <= 1e-10 * gap);
}

#[test]
fn boxes_from_clearance_to_coincidence() {
    let mut t = Topology::new();
    let a = make_box(&mut t, 4., 5., 6.).unwrap();
    check(&t, a, a, 120., 0.);
    for (at, volume, gap) in [
        ([7., 9., 2.], 0., 5.),
        ([4., 0., 0.], 0., 0.),
        ([4., 5., 0.], 0., 0.),
        ([4., 5., 6.], 0., 0.),
        ([2., 1., 3.], 24., 0.),
        ([1., 0., 0.], 90., 0.),
        ([0.; 3], 120., 0.),
    ] {
        let b = block(&mut t, [4., 5., 6.], at);
        check(&t, a, b, volume, gap);
    }
}

#[test]
fn placed_crossing_bars_without_inside_vertices() {
    let mut t = Topology::new();
    let a = block(&mut t, [12., 2., 4.], [-6., -1., -2.]);
    let b = block(&mut t, [4., 16., 2.], [-2., -8., -1.]);
    let placement =
        Mat4::translation(29., -125., 17.) * Mat4::rotation_y(0.43) * Mat4::rotation_z(-0.87);
    for id in [a, b] {
        transform_solid(&mut t, id, &placement).unwrap();
    }
    check(&t, a, b, 4. * 2. * 2., 0.);
}

#[test]
fn cavities_and_disjoint_boundaries() {
    let mut t = Topology::new();
    let outer = make_box(&mut t, 10., 10., 10.).unwrap();
    let void = block(&mut t, [6.; 3], [2.; 3]);
    let hollow = boolean(&mut t, BooleanOp::Cut, outer, void).unwrap();
    let inset = block(&mut t, [1.; 3], [0.5; 3]);
    let plug = block(&mut t, [2.; 3], [4.; 3]);
    let jacket = block(&mut t, [8.; 3], [1.; 3]);
    let large = block(&mut t, [12.; 3], [-1.; 3]);
    let straddle = block(&mut t, [2.; 3], [1., 4., 4.]);
    let placement = Mat4::translation(-24., 6., 5.) * Mat4::rotation_y(0.71);
    for id in [hollow, inset, plug, jacket, large, straddle] {
        transform_solid(&mut t, id, &placement).unwrap();
    }
    check(&t, hollow, hollow, 1000. - 216., 0.);
    check(&t, hollow, inset, 1., 0.);
    check(&t, hollow, plug, 0., 2.);
    check(&t, hollow, jacket, 512. - 216., 0.);
    check(&t, hollow, large, 1000. - 216., 0.);
    check(&t, hollow, straddle, 4., 0.);
    assert!(
        (solid_to_solid_distance(&t, hollow, jacket)
            .unwrap()
            .distance
            - 1.)
            .abs()
            < 1e-10
    );
}

#[test]
fn all_components_contribute_independently() {
    let mut t = Topology::new();
    let a = make_box(&mut t, 4., 4., 4.).unwrap();
    let b = block(&mut t, [4.; 3], [8., 0., 0.]);
    let both = merge_disjoint_solids(&mut t, &[a, b]).unwrap();
    let slice = block(&mut t, [16., 2., 2.], [-1., 1., 1.]);
    let one = block(&mut t, [8., 6., 6.], [6., -1., -1.]);
    let between = block(&mut t, [1.; 3], [6., 1., 1.]);
    check(&t, both, between, 0., 1.);
    check(&t, both, one, 64., 0.);
    check(&t, both, slice, 2. * 4. * 2. * 2., 0.);
}

#[test]
fn sphere_lens_and_nested_balls() {
    let mut t = Topology::new();
    let a = make_sphere(&mut t, 3., 16).unwrap();
    check(&t, a, a, 36. * PI, 0.);
    for (d, volume, gap) in [
        (0., 4. * PI / 3., 0.),
        (2., 4. * PI / 3., 0.),
        (3., 7. * PI / 12., 0.),
        (4., 0., 0.),
        (4.0_f64.next_up(), 0., 4.0_f64.next_up() - 4.),
    ] {
        let b = make_sphere(&mut t, 1., 16).unwrap();
        transform_solid(&mut t, b, &Mat4::translation(d, 0., 0.)).unwrap();
        check(&t, a, b, volume, gap);
    }
}

#[test]
fn ball_clearance_to_a_cavity_wall_and_a_corner() {
    let mut t = Topology::new();
    let outer = make_box(&mut t, 12., 12., 12.).unwrap();
    let void = block(&mut t, [8.; 3], [2.; 3]);
    let hollow = boolean(&mut t, BooleanOp::Cut, outer, void).unwrap();
    let inset = make_sphere(&mut t, 0.5, 16).unwrap();
    transform_solid(&mut t, inset, &Mat4::translation(1., 6., 6.)).unwrap();
    check(&t, outer, inset, PI / 6., 0.);
    for (x, y, gap) in [(6., 6., 3.), (3., 6., 0.), (-3., -4., 4.)] {
        let ball = make_sphere(&mut t, 1., 16).unwrap();
        transform_solid(&mut t, ball, &Mat4::translation(x, y, 6.)).unwrap();
        for (a, b) in [(ball, hollow), (hollow, ball)] {
            assert_eq!(solid_interference(&t, a, b).unwrap(), (0., gap));
        }
    }
}

#[test]
fn curved_intersection_uses_the_trimmed_wall() {
    let mut t = Topology::new();
    let a = make_box(&mut t, 10., 20., 30.).unwrap();
    let b = make_cylinder(&mut t, 5., 20.).unwrap();
    check(&t, a, b, PI * 25. * 20. / 4., 0.);
}

#[test]
fn a_far_ring_reads_its_gap_and_an_empty_body_fails() {
    let mut t = Topology::new();
    let ring = make_torus(&mut t, 6., 1., 32).unwrap();
    let far = block(&mut t, [1.; 3], [50.; 3]);
    let empty = t.add_empty_solid();
    let before = t.cache_identity();
    // The block's near corner against the ring's centre circle.
    let gap = (50. * 2_f64.sqrt() - 6.).hypot(50.) - 1.;
    for (a, b) in [(far, ring), (ring, far)] {
        let (volume, read) = solid_interference(&t, a, b).unwrap();
        assert_eq!(volume, 0.);
        assert!((read - gap).abs() < 2.6e-8, "{read} against {gap}");
    }
    for (a, b) in [(empty, empty), (empty, far)] {
        assert!(solid_interference(&t, a, b).is_err());
    }
    assert_eq!(t.cache_identity(), before);
}

#[test]
fn rounded_center_distance_does_not_certify_contact() {
    let mut t = Topology::new();
    let dy = 2.0_f64.powi(-26);
    let a = make_sphere(&mut t, 3., 16).unwrap();
    let b = make_sphere(&mut t, 1., 16).unwrap();
    transform_solid(&mut t, b, &Mat4::translation(4., dy, 0.)).unwrap();
    for (u, v) in [(a, b), (b, a)] {
        let (volume, gap) = solid_interference(&t, u, v).unwrap();
        assert_eq!(volume, 0.);
        assert_eq!(gap, dy * dy / 8.);
    }
}

#[test]
fn rounded_corner_distance_does_not_certify_contact() {
    let mut t = Topology::new();
    let dz = 2.0_f64.powi(-26);
    let a = make_box(&mut t, 10., 10., 10.).unwrap();
    for z in [0., -dz] {
        let b = make_sphere(&mut t, 5., 16).unwrap();
        transform_solid(&mut t, b, &Mat4::translation(-3., -4., z)).unwrap();
        for (u, v) in [(a, b), (b, a)] {
            assert_eq!(solid_interference(&t, u, v).unwrap(), (0., z * z / 10.));
        }
    }
}

#[test]
fn oblique_touching_boxes_have_neither_overlap_nor_clearance() {
    let mut t = Topology::new();
    let a = make_box(&mut t, 4., 5., 6.).unwrap();
    let b = block(&mut t, [4., 5., 6.], [4., 0., 0.]);
    for id in [a, b] {
        transform_solid(&mut t, id, &Mat4::rotation_z(0.73)).unwrap();
    }
    check(&t, a, b, 0., 0.);
}

#[test]
fn tangent_ball_on_cylinder_is_not_a_rounded_projection_gap() {
    let mut t = Topology::new();
    let wall = make_cylinder(&mut t, 1., 10.).unwrap();
    for (radius, gap) in [(4., 0.), (4.0_f64.next_down(), 4. - 4.0_f64.next_down())] {
        let ball = make_sphere(&mut t, radius, 16).unwrap();
        transform_solid(&mut t, ball, &Mat4::translation(3., 4., 5.)).unwrap();
        for (a, b) in [(wall, ball), (ball, wall)] {
            assert_eq!(solid_interference(&t, a, b).unwrap(), (0., gap));
        }
    }
}

#[test]
fn axis_normal_cap_contact_does_not_extrapolate_the_wall() {
    let mut t = Topology::new();
    let wall = make_cylinder(&mut t, 1., 10.).unwrap();
    for z in [-4., 14., 14.0_f64.next_up()] {
        let ball = make_sphere(&mut t, 4., 16).unwrap();
        transform_solid(&mut t, ball, &Mat4::translation(0.3, 0.4, z)).unwrap();
        let gap = (z - z.clamp(0., 10.)).abs() - 4.;
        assert_eq!(solid_interference(&t, wall, ball).unwrap(), (0., gap));
    }
}

#[test]
fn tangency_on_large_cylinder_is_independent_of_rounded_wall_foot() {
    let mut t = Topology::new();
    let wall = make_cylinder(&mut t, 5121., 10.).unwrap();
    for radius in [4., 4.0_f64.next_down()] {
        let ball = make_sphere(&mut t, radius, 16).unwrap();
        transform_solid(&mut t, ball, &Mat4::translation(3075., 4100., 5.)).unwrap();
        for (a, b) in [(wall, ball), (ball, wall)] {
            assert_eq!(solid_interference(&t, a, b).unwrap(), (0., 4. - radius));
        }
    }
}

// A rigid placement as an assembly writes it: the turn, then the part's own
// offset carried by the turn and added to the slot's position.
fn turned(angles: [f64; 3], slot: [f64; 3], offset: [f64; 3]) -> Mat4 {
    let [x, y, z] = slot;
    let [u, v, w] = offset;
    Mat4::translation(x, y, z)
        * Mat4::rotation_z(angles[0])
        * Mat4::rotation_y(angles[1])
        * Mat4::rotation_x(angles[2])
        * Mat4::translation(u, v, w)
}

const TURNS: [[f64; 3]; 8] = [
    [0.43, -0.87, 1.91],
    [2.71, 0.35, -0.62],
    [-1.18, 1.27, 0.08],
    [0.97, 2.21, -2.83],
    [-2.49, -0.51, 1.37],
    [1.61, -1.94, 0.74],
    [0.19, 0.66, -1.52],
    [-0.83, 2.97, 2.18],
];

// Material that is really shared, however thin, is never read as contact:
// the pair reports its volume or is refused, the same in either order.
#[track_caller]
fn never_contact(t: &Topology, a: SolidId, b: SolidId, expected: Option<f64>) {
    let before = (t.cache_identity(), t.mutation_ticks());
    let (ab, ba) = (solid_interference(t, a, b), solid_interference(t, b, a));
    assert_eq!((t.cache_identity(), t.mutation_ticks()), before);
    match (ab, ba) {
        (Ok(x), Ok(y)) => {
            assert_eq!(x, y);
            assert!(x.0 > 0. && x.1 == 0., "{x:?}");
            if let Some(volume) = expected {
                assert!(
                    (x.0 - volume).abs() <= 1e-7 * volume,
                    "{x:?} against {volume}"
                );
            }
        }
        (
            Err(OperationsError::ExactOnlyUnattainable { .. }),
            Err(OperationsError::ExactOnlyUnattainable { .. }),
        ) => {}
        // For a long beam the distance qualifier can reject the boundary
        // before the exact Boolean is attempted. Require the same cause.
        (
            Err(OperationsError::Check(remus_check::CheckError::DistanceFailed(x))),
            Err(OperationsError::Check(remus_check::CheckError::DistanceFailed(y))),
        ) if x == y && x.starts_with("a certified solid boundary minimum requires") => {}
        (x, y) => panic!("{x:?} against {y:?}"),
    }
}

#[test]
fn thin_shared_material_is_never_contact() {
    // Each pair once read as contact, its shared slab within a band of 64
    // roundings of the largest coordinate.
    let mut t = Topology::new();
    let unit = make_box(&mut t, 1., 1., 1.).unwrap();
    for depth in [1e-14, 1e-15, 2.0_f64.powi(-52)] {
        let b = block(&mut t, [1.; 3], [1. - depth, 0., 0.]);
        never_contact(&t, unit, b, Some(1. - (1. - depth)));
    }
    // A beam 4e5 long ending 5e-9 inside a unit block at the origin.
    let beam = block(&mut t, [4e5, 1., 1.], [-4e5 + 5e-9, 0., 0.]);
    never_contact(&t, unit, beam, Some(4e5 + (-4e5 + 5e-9)));
    let beam = block(&mut t, [4e5, 1., 1.], [1. - 5e-9, 0., 0.]);
    never_contact(&t, unit, beam, Some(1. - (1. - 5e-9)));
    // Plates 4e5 wide sharing a 5e-9 slab: 800 cubic units.
    let low = make_box(&mut t, 4e5, 4e5, 1.).unwrap();
    let high = block(&mut t, [4e5, 4e5, 1.], [0., 0., 1. - 5e-9]);
    never_contact(&t, low, high, Some(4e5 * 4e5 * (1. - (1. - 5e-9))));
    // Turned blocks pushed into each other past their roundings.
    for angles in TURNS {
        for depth in [1e-13, 1e-12, 5e-9] {
            let slot = [60., 30., 90.];
            let mut t = Topology::new();
            let a = make_box(&mut t, 3., 3., 3.).unwrap();
            let b = make_box(&mut t, 3., 3., 3.).unwrap();
            transform_solid(&mut t, a, &turned(angles, slot, [0.; 3])).unwrap();
            transform_solid(&mut t, b, &turned(angles, slot, [3. - depth, 0., 0.])).unwrap();
            never_contact(&t, a, b, None);
        }
    }
}

// Contact certified exactly, a gap the rounded placement left, or a
// refusal. Never shared material: rounding that tilts the faces into each
// other shares a sliver no exact reading measures, so the pair is refused.
// Returns whether contact was certified.
#[track_caller]
fn contact_or_refused(t: &Topology, a: SolidId, b: SolidId, magnitude: f64) -> bool {
    let before = (t.cache_identity(), t.mutation_ticks());
    let (ab, ba) = (solid_interference(t, a, b), solid_interference(t, b, a));
    assert_eq!((t.cache_identity(), t.mutation_ticks()), before);
    match (ab, ba) {
        (Ok(x), Ok(y)) => {
            assert_eq!(x, y);
            let (volume, gap) = x;
            let band = 64. * f64::EPSILON * magnitude;
            assert_eq!(volume, 0.);
            assert!((0. ..=band).contains(&gap), "gap {gap} past {band}");
            let distance = material_distance(t, a, b).unwrap().distance;
            assert!((distance - gap).abs() <= band, "{distance} against {gap}");
            gap == 0.
        }
        (Err(x), Err(y)) => {
            for e in [x, y] {
                assert!(
                    matches!(e, OperationsError::ExactOnlyUnattainable { .. }),
                    "{e:?}"
                );
            }
            false
        }
        (x, y) => panic!("{x:?} against {y:?}"),
    }
}

#[test]
fn turned_blocks_meeting_face_to_face_are_in_contact_or_refused() {
    // Rounding both placements leaves the shared faces a few units in the
    // last place apart, either way. Where a plane through stored corners
    // separates them the contact is exact; otherwise they are refused.
    // Certified contacts of equal and of unequal blocks.
    let mut certified = [0_usize; 2];
    for scale in [1e-3, 1e-1, 1., 10.] {
        let slots = [
            [0.; 3],
            [90. * scale, 60. * scale, 30.],
            [-1e5, 3e4, 7e4],
            [3e7, -1e7, 2e7],
        ];
        for slot in slots {
            for angles in TURNS {
                let mut t = Topology::new();
                let s = 3. * scale;
                let a = make_box(&mut t, s, s, s).unwrap();
                let b = make_box(&mut t, s, s, s).unwrap();
                transform_solid(&mut t, a, &turned(angles, slot, [0.; 3])).unwrap();
                transform_solid(&mut t, b, &turned(angles, slot, [s, 0., 0.])).unwrap();
                let magnitude = slot.iter().fold(10. * scale, |m: f64, x| m.max(x.abs()));
                certified[0] += usize::from(contact_or_refused(&t, a, b, magnitude));
                // Unequal blocks sharing part of a face.
                let c = make_box(&mut t, 2. * scale, 5. * scale, scale).unwrap();
                let at = [-2. * scale, -scale, 0.5 * scale];
                transform_solid(&mut t, c, &turned(angles, slot, at)).unwrap();
                certified[1] += usize::from(contact_or_refused(&t, a, c, magnitude));
            }
        }
    }
    // Many such placements keep a separating plane (about half of these).
    assert!(certified[0] > 0, "no contact confirmed for equal blocks");
    assert!(certified[1] > 0, "no contact confirmed for unequal blocks");
}

#[test]
fn turned_blocks_keep_a_resolved_gap_or_overlap() {
    for angles in TURNS {
        for (shift, volume, gap) in [(1e-4, 0., 1e-4), (-1e-3, 9e-3, 0.), (-1., 9., 0.)] {
            let mut t = Topology::new();
            let a = make_box(&mut t, 3., 3., 3.).unwrap();
            let b = make_box(&mut t, 3., 3., 3.).unwrap();
            let slot = [60., 30., 90.];
            transform_solid(&mut t, a, &turned(angles, slot, [0.; 3])).unwrap();
            transform_solid(&mut t, b, &turned(angles, slot, [3. + shift, 0., 0.])).unwrap();
            let (v, g) = solid_interference(&t, a, b).unwrap();
            assert_eq!(solid_interference(&t, b, a).unwrap(), (v, g));
            assert!((v - volume).abs() <= 1e-9 * 27., "{v} against {volume}");
            assert!((g - gap).abs() <= 1e-9 * 3., "{g} against {gap}");
            assert_eq!(v > 0., volume > 0.);
            assert_eq!(g > 0., gap > 0.);
        }
    }
}

#[test]
fn turned_block_on_a_hollow_block_is_in_contact_or_refused() {
    let mut certified = 0;
    for angles in TURNS {
        let mut t = Topology::new();
        let outer = make_box(&mut t, 10., 10., 10.).unwrap();
        let void = block(&mut t, [6.; 3], [2.; 3]);
        let hollow = boolean(&mut t, BooleanOp::Cut, outer, void).unwrap();
        let lid = block(&mut t, [4., 4., 1.], [3., 3., 10.]);
        let slot = [-30., 45., 15.];
        for id in [hollow, lid] {
            transform_solid(&mut t, id, &turned(angles, slot, [0.; 3])).unwrap();
        }
        certified += usize::from(contact_or_refused(&t, hollow, lid, 60.));
    }
    assert!(certified > 0);
}
