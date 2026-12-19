//! Closed-form all-hit checks against native solid constructors.
#![cfg(not(target_arch = "wasm32"))]
#![allow(clippy::unwrap_used)]

use remus_check::classify::solid_ray_distances;
use remus_math::mat::Mat4;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::primitives::{make_box, make_cone, make_cylinder, make_sphere, make_torus};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::solid::Solid;

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn check(actual: &[f64], expected: &[f64]) {
    assert_eq!(actual.len(), expected.len(), "{actual:?} vs {expected:?}");
    for (a, b) in actual.iter().zip(expected) {
        assert!((a - b).abs() < 1e-10, "{actual:?} vs {expected:?}");
    }
}

#[test]
fn batch_keeps_order_and_lengths_including_extreme_scales() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 3.0, 4.0, 5.0).unwrap();
    let p = Point3::new(-2.0, 2.0, 1.0);
    let rays = [
        (p, X * 7.0),
        (p, -X),
        (Point3::new(1.0, 1.0, 1.0), -Z),
        (p, X * f64::MAX),
        (p, X * f64::from_bits(1)),
        (Point3::new(0.0, 1.0, 1.0), X),
    ];
    let hits = solid_ray_distances(&topo, solid, &rays).unwrap();
    assert_eq!(hits.len(), rays.len());
    for i in [0, 3, 4] {
        check(&hits[i], &[2.0, 5.0]);
    }
    check(&hits[1], &[]);
    check(&hits[2], &[1.0]);
    check(&hits[5], &[3.0]);
    assert!(solid_ray_distances(&topo, solid, &[]).unwrap().is_empty());
}

#[test]
fn closed_rims_and_vertices_are_kept_per_incident_face() {
    let mut topo = Topology::new();
    let solid = make_cylinder(&mut topo, 2.0, 4.0).unwrap();
    let rays = [
        (Point3::new(-3.0, 0.0, -1.0), X + Z),
        (Point3::new(-3.0, 0.0, 5.0), X),
        (Point3::new(-3.0, 0.0, 2.0), X),
        (
            Point3::new(1.999 * 0.1_f64.cos(), 1.999 * 0.1_f64.sin(), -1.0),
            Z,
        ),
    ];
    let hits = solid_ray_distances(&topo, solid, &rays).unwrap();
    let d = 2.0_f64.sqrt();
    check(&hits[0], &[d, d, 5.0 * d, 5.0 * d]);
    check(&hits[1], &[]);
    check(&hits[2], &[1.0, 5.0]);
    check(&hits[3], &[1.0, 5.0]);
    let cube = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    let hits = solid_ray_distances(
        &topo,
        cube,
        &[(Point3::new(-1.0, -1.0, -1.0), Vec3::new(2.0, 2.0, 2.0))],
    )
    .unwrap();
    let r = 3.0_f64.sqrt();
    check(&hits[0], &[r, r, r, 2.0 * r, 2.0 * r, 2.0 * r]);
}

#[test]
fn spherical_cavity_includes_both_shells_and_excludes_rear_hits() {
    let mut topo = Topology::new();
    let outer = make_sphere(&mut topo, 5.0, 8).unwrap();
    let inner = make_sphere(&mut topo, 3.0, 8).unwrap();
    let shell = |id| topo.solid(id).unwrap().outer_shell();
    let hollow = topo.add_solid(Solid::new(shell(outer), vec![shell(inner)]));
    let hits = solid_ray_distances(
        &topo,
        hollow,
        &[
            (Point3::new(0.0, 0.0, -7.0), Z),
            (Point3::new(0.0, 0.0, 0.0), Z),
            (Point3::new(-7.0, 0.0, 0.0), X),
        ],
    )
    .unwrap();
    check(&hits[0], &[2.0, 4.0, 10.0, 12.0]);
    check(&hits[1], &[3.0, 5.0]);
    check(&hits[2], &[2.0, 2.0, 4.0, 4.0, 10.0, 10.0, 12.0, 12.0]);
}

#[test]
fn drilled_plate_rejects_hits_inside_cap_holes() {
    let mut topo = Topology::new();
    let plate = make_box(&mut topo, 6.0, 6.0, 2.0).unwrap();
    let tool = make_cylinder(&mut topo, 1.0, 4.0).unwrap();
    transform_solid(&mut topo, tool, &Mat4::translation(3.0, 3.0, -1.0)).unwrap();
    let solid = boolean(&mut topo, BooleanOp::Cut, plate, tool).unwrap();
    let hits = solid_ray_distances(
        &topo,
        solid,
        &[
            (Point3::new(3.0, 3.0, -1.0), Z),
            (Point3::new(1.0, 3.0, -1.0), Z),
            (Point3::new(-1.0, 3.0, 1.0), X),
        ],
    )
    .unwrap();
    check(&hits[0], &[]);
    check(&hits[1], &[1.0, 3.0]);
    check(&hits[2], &[1.0, 3.0, 5.0, 7.0]);
}

#[test]
fn cone_and_frustum_clip_the_double_cone() {
    let mut topo = Topology::new();
    for top in [0.0, 1.0] {
        let solid = make_cone(&mut topo, 3.0, top, 4.0).unwrap();
        let hits = solid_ray_distances(
            &topo,
            solid,
            &[
                (Point3::new(-5.0, 0.0, 2.0), X),
                (Point3::new(-5.0, 0.0, 9.0), X),
                (Point3::new(1.5, 0.0, -1.0), Z),
                (Point3::new(0.0, 0.0, -1.0), Z),
            ],
        )
        .unwrap();
        let r = f64::midpoint(3.0, top);
        check(&hits[0], &[5.0 - r, 5.0 + r]);
        check(&hits[1], &[]);
        check(&hits[2], &[1.0, 1.0 + 6.0 / (3.0 - top)]);
        check(&hits[3], &[1.0, 5.0]);
    }
}

#[test]
fn torus_returns_all_four_crossings_and_preserves_the_bore() {
    let mut topo = Topology::new();
    let torus = make_torus(&mut topo, 3.0, 1.0, 8).unwrap();
    let hits = solid_ray_distances(
        &topo,
        torus,
        &[
            (Point3::new(-5.0, 0.0, 0.0), X * 8.0),
            (Point3::new(0.0, 0.0, -2.0), Z),
            (Point3::new(0.0, 0.0, 0.0), X),
        ],
    )
    .unwrap();
    check(&hits[0], &[1.0, 3.0, 7.0, 9.0]);
    check(&hits[1], &[]);
    check(&hits[2], &[2.0, 4.0]);
    assert!(solid_ray_distances(&topo, torus, &[(Point3::new(-5.0, 4.0, 0.0), X)]).is_err());
}

#[test]
fn graze_shallow_chord_and_unresolved_pair_are_distinct() {
    let mut topo = Topology::new();
    let solid = make_cylinder(&mut topo, 1.0, 2.0).unwrap();
    let ray = |y| (Point3::new(-2.0, y, 1.0), X);
    let y = 1.0 - 1e-8;
    let hits = solid_ray_distances(&topo, solid, &[ray(1.0), ray(y)]).unwrap();
    check(&hits[0], &[]);
    let half = ((1.0 - y) * (1.0 + y)).sqrt();
    check(&hits[1], &[2.0 - half, 2.0 + half]);
    assert!(solid_ray_distances(&topo, solid, &[ray(1.0_f64.next_down())]).is_err());
    assert!(solid_ray_distances(&topo, solid, &[(Point3::new(1.0, 0.0, -1.0), Z)]).is_err());
}

#[test]
fn invalid_ray_or_freeform_face_refuses_the_batch() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    let p = Point3::new(0.5, 0.5, 0.5);
    for bad in [
        (p, X * 0.0),
        (p, Vec3::new(f64::NAN, 0.0, 0.0)),
        (Point3::new(f64::INFINITY, 0.0, 0.0), X),
        (Point3::new(-1e200, 0.5, 0.5), X),
    ] {
        assert!(solid_ray_distances(&topo, solid, &[(p, X), bad]).is_err());
    }
    let knots = vec![0.0, 0.0, 1.0, 1.0];
    let patch = NurbsSurface::new(
        1,
        1,
        knots.clone(),
        knots,
        vec![
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
            vec![Point3::new(0.0, 1.0, 0.0), Point3::new(1.0, 1.0, 0.0)],
        ],
        vec![vec![1.0; 2]; 2],
    )
    .unwrap();
    let face = solid_faces(&topo, solid).unwrap()[0];
    topo.face_mut(face)
        .unwrap()
        .set_surface(FaceSurface::Nurbs(patch));
    assert!(solid_ray_distances(&topo, solid, &[(p, X)]).is_err());
    assert!(solid_ray_distances(&topo, solid, &[]).unwrap().is_empty());
}

// A hemisphere is closed only up to its rim. A ray just above or
// below the equator must not acquire extra hits from the other half.
#[test]
fn near_equator_is_not_a_shared_edge() {
    let mut topo = Topology::new();
    let sphere = make_sphere(&mut topo, 5.0, 8).unwrap();
    for z in [
        5e-11,
        -5e-11,
        1e-14,
        -1e-14,
        f64::MIN_POSITIVE,
        -f64::MIN_POSITIVE,
    ] {
        let hits = solid_ray_distances(&topo, sphere, &[(Point3::new(-7.0, 0.0, z), X)]).unwrap();
        check(&hits[0], &[2.0, 12.0]);
    }
}

#[test]
fn coplanar_ray_outside_disk_is_a_miss() {
    let mut topo = Topology::new();
    let solid = make_cylinder(&mut topo, 1.0, 2.0).unwrap();
    let p = Point3::new(0.9, 0.9, 0.0);
    let hits =
        solid_ray_distances(&topo, solid, &[(p, X), (p, Vec3::new(1.0, -1.0, 0.0))]).unwrap();
    for list in hits {
        check(&list, &[]);
    }
    assert!(solid_ray_distances(&topo, solid, &[(p, -X)]).is_err());
}

#[test]
fn oblique_ray_through_virtual_apex_crosses_two_caps() {
    let mut topo = Topology::new();
    let solid = make_cone(&mut topo, 3.0, 1.0, 4.0).unwrap();
    let direction = Vec3::new(-1.0, 0.0, 7.0);
    let hits =
        solid_ray_distances(&topo, solid, &[(Point3::new(1.0, 0.0, -1.0), direction)]).unwrap();
    let step = direction.length() / 7.0;
    check(&hits[0], &[step, 5.0 * step]);
}

#[test]
fn distant_oblique_ray_through_equator_keeps_the_rim() {
    let mut topo = Topology::new();
    let sphere = make_sphere(&mut topo, 5.0, 8).unwrap();
    // Travel exactly 5k to (5, 0, 0), then six more units to
    // the second hit. The root and the reconstruction both round.
    for k in [1_001., 10_003., 30_017., 50_000., 100_001.] {
        let p = Point3::new(5.0 + 3.0 * k, 0.0, 4.0 * k);
        let hits = solid_ray_distances(&topo, sphere, &[(p, Vec3::new(-3., 0., -4.))]).unwrap();
        let d = 5.0 * k;
        assert_eq!(hits[0].len(), 3, "{k}: {hits:?}");
        for (hit, expected) in hits[0].iter().zip([d, d, d + 6.]) {
            assert!((hit - expected).abs() <= 8.0 * f64::EPSILON * d);
        }
    }
}

#[test]
fn shifted_distant_oblique_ray_does_not_double_count() {
    let mut topo = Topology::new();
    let sphere = make_sphere(&mut topo, 5.0, 8).unwrap();
    let k = 100_001.;
    for dz in [1.0e-9, -1.0e-9] {
        let p = Point3::new(5.0 + 3.0 * k, 0.0, 4.0 * k + dz);
        let hits = solid_ray_distances(&topo, sphere, &[(p, Vec3::new(-3., 0., -4.))]).unwrap();
        assert_eq!(hits[0].len(), 2, "{dz}: {hits:?}");
    }
}
