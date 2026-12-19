#![allow(clippy::unwrap_used, clippy::float_cmp)]

use super::{BooleanOp, SolidId, Topology, boolean};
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
fn unsupported_minimum_and_empty_body_fail() {
    let mut t = Topology::new();
    let ring = make_torus(&mut t, 6., 1., 32).unwrap();
    let far = block(&mut t, [1.; 3], [50.; 3]);
    let empty = t.add_empty_solid();
    let before = t.cache_identity();
    for (a, b) in [(far, ring), (ring, far), (empty, empty), (empty, far)] {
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
