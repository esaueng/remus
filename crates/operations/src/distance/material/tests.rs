#![allow(clippy::unwrap_used, clippy::float_cmp)]

use super::*;
use crate::primitives::{make_box, make_cone, make_cylinder, make_sphere, make_torus};
use crate::transform::transform_solid;
use remus_math::mat::Mat4;

#[track_caller]
fn check(t: &Topology, a: SolidId, b: SolidId, expected: f64) {
    for (first, second) in [(a, b), (b, a)] {
        let result = material_distance(t, first, second).unwrap();
        assert!((result.distance - expected).abs() < 1e-10, "{result:?}");
        assert!(((result.point_b - result.point_a).length() - expected).abs() < 1e-10);
        if expected == 0.0 {
            assert_eq!(result.distance, 0.0);
            assert_eq!(result.point_a, result.point_b);
        }
    }
}

fn cube(t: &mut Topology, size: f64, offset: f64) -> SolidId {
    let id = make_box(t, size, size, size).unwrap();
    transform_solid(t, id, &Mat4::translation(offset, offset, offset)).unwrap();
    id
}

fn hollow(t: &mut Topology, size: f64, offset: f64) -> SolidId {
    let id = cube(t, size, offset);
    let cavity = cube(t, size - 2.0, offset + 1.0);
    let shell = t.solid(cavity).unwrap().outer_shell();
    t.solid_mut(id).unwrap().add_inner_shell(shell);
    id
}

#[test]
fn nested_hollow_boxes_and_contained_material() {
    let mut t = Topology::new();
    let outer = hollow(&mut t, 10.0, 0.0);
    let inner = hollow(&mut t, 6.0, 2.0);
    let plug = cube(&mut t, 2.0, 4.0);
    let inset = cube(&mut t, 0.5, 0.25);
    let full = cube(&mut t, 14.0, -2.0);
    for moved in [false, true] {
        if moved {
            for id in [outer, inner, plug, inset, full] {
                transform_solid(
                    &mut t,
                    id,
                    &(Mat4::translation(-4.0, 8.0, 1.0) * Mat4::rotation_y(0.63)),
                )
                .unwrap();
            }
        }
        check(&t, outer, inner, 1.0);
        check(&t, inner, plug, 1.0);
        check(&t, outer, plug, 3.0);
        check(&t, outer, inset, 0.0);
        check(&t, full, outer, 0.0);
        assert!((solid_to_solid_distance(&t, full, outer).unwrap().distance - 2.0).abs() < 1e-10);
    }
}

#[test]
fn separated_balls_keep_equatorial_gaps_below_the_vertex_margin() {
    // Even when the sum of the radii rounds to the centre distance,
    // the axial endpoints can still resolve two distinct points.
    for (ra, rb, dx) in [
        (
            9.601_022_491_146_22,
            8.934_647_693_640_077,
            18.535_670_184_786_298,
        ),
        (3.0, 1.0, 4.0_f64.next_up()),
        (3.0, 1.0, 4.0 + 1e-10),
    ] {
        let mut t = Topology::new();
        let a = make_sphere(&mut t, ra, 32).unwrap();
        let b = make_sphere(&mut t, rb, 32).unwrap();
        transform_solid(&mut t, b, &Mat4::translation(dx, 0.0, 0.0)).unwrap();
        let gap = (dx - rb) - ra;
        assert!(gap > 0.0);
        for (first, second) in [(a, b), (b, a)] {
            let result = material_distance(&t, first, second).unwrap();
            assert_eq!(result.distance, gap);
            assert_eq!((result.point_b - result.point_a).length(), gap);
        }
    }
}

#[test]
fn unequal_balls_resolve_the_large_radius_rounding_band() {
    let mut t = Topology::new();
    let radius = 2.0_f64.powi(501);
    let tiny = 2.0_f64.powi(452);
    let a = make_sphere(&mut t, radius, 8).unwrap();
    let b = make_sphere(&mut t, tiny, 8).unwrap();
    transform_solid(&mut t, b, &Mat4::translation(0., 0., radius + 2. * tiny)).unwrap();
    check(&t, a, b, tiny);
}

#[test]
fn large_ball_pair_avoids_unscaled_squares() {
    let mut t = Topology::new();
    let a = make_sphere(&mut t, 1e150, 8).unwrap();
    let b = make_sphere(&mut t, 1e150, 8).unwrap();
    transform_solid(&mut t, b, &Mat4::translation(0., 0., 4e150)).unwrap();
    for (first, second) in [(a, b), (b, a)] {
        let hit = material_distance(&t, first, second).unwrap();
        assert!((hit.distance / 2e150 - 1.).abs() < 1e-14);
    }
}

#[test]
fn spheres_from_containment_through_external_tangency() {
    for (delta, gap) in [
        (0.0, 0.0),
        (1.0, 0.0),
        (3.5, 0.0),
        (4.0, 0.0),
        (4.000_000_01, 1e-8),
        (6.0, 2.0),
    ] {
        let mut t = Topology::new();
        let a = make_sphere(&mut t, 3.0, 8).unwrap();
        let b = make_sphere(&mut t, 1.0, 12).unwrap();
        transform_solid(&mut t, b, &Mat4::translation(0.0, 0.0, delta)).unwrap();
        check(&t, a, b, gap);
        if delta == 1.0 {
            assert_eq!(solid_to_solid_distance(&t, a, b).unwrap().distance, 1.0);
        }
    }
}

#[test]
fn curved_interior_without_a_shared_vertex() {
    let mut t = Topology::new();
    let a = make_cylinder(&mut t, 1.0, 4.0).unwrap();
    let b = make_cylinder(&mut t, 1.0, 4.0).unwrap();
    transform_solid(&mut t, b, &Mat4::translation(0.0, 1.99, 0.0)).unwrap();
    let cone = make_cone(&mut t, 1.0, 0.0, 4.0).unwrap();
    let ring = make_torus(&mut t, 2.0, 0.5, 8).unwrap();
    for moved in [false, true] {
        if moved {
            for id in [a, b, cone, ring] {
                transform_solid(
                    &mut t,
                    id,
                    &(Mat4::translation(12.0, 31.0, -50.0) * Mat4::rotation_x(0.94)),
                )
                .unwrap();
            }
        }
        check(&t, a, b, 0.0);
        check(&t, a, cone, 0.0);
        check(&t, ring, b, 0.0);
        // The rod stands in the ring's hole: 2 - 0.5 - 1.
        for (first, second) in [(a, ring), (ring, a)] {
            let hit = material_distance(&t, first, second).unwrap();
            assert!((hit.distance - 0.5).abs() < 2.6e-8, "{hit:?}");
            let apart = (hit.point_b - hit.point_a).length();
            assert!((apart - hit.distance).abs() < 1e-10, "{hit:?}");
        }
    }
}

#[test]
fn off_center_skew_rods_straddle_tangency() {
    for delta in [-1e-7, 1e-7] {
        let mut t = Topology::new();
        let a = make_cylinder(&mut t, 1.0, 10.0).unwrap();
        let b = make_cylinder(&mut t, 2.0, 12.0).unwrap();
        transform_solid(
            &mut t,
            b,
            &(Mat4::translation(-2.0, 3.0 + delta, 8.0)
                * Mat4::rotation_y(std::f64::consts::FRAC_PI_2)),
        )
        .unwrap();
        if delta < 0.0 {
            check(&t, a, b, 0.0);
            let p = material_distance(&t, a, b).unwrap().point_a;
            assert!(p.x().hypot(p.y()) < 1.0 && (p.y() - 3.0 - delta).hypot(p.z() - 8.0) < 2.0);
        } else {
            for (first, second) in [(a, b), (b, a)] {
                // A quarter of the gap is the certificate's accuracy.
                let hit = material_distance(&t, first, second).unwrap();
                assert!((hit.distance - delta).abs() < 2.6e-8, "{hit:?}");
            }
        }
    }
}

#[test]
fn closest_material_keeps_interiors_and_respects_cavities() {
    let mut t = Topology::new();
    let shell = hollow(&mut t, 10.0, 0.0);
    let p = Point3::new(0.5, 4.0, 5.0);
    assert_eq!(point_to_material_distance(&t, p, shell).unwrap().point_b, p);
    assert_eq!(
        super::super::point_to_solid_distance(&t, p, shell)
            .unwrap()
            .distance,
        0.5
    );
    let void = Point3::new(2.0, 4.0, 5.0);
    let hit = point_to_material_distance(&t, void, shell).unwrap();
    assert_eq!(hit.point_b, Point3::new(1.0, 4.0, 5.0));
    assert_eq!(hit.distance, 1.0);
    assert!(point_to_material_distance(&t, Point3::new(f64::NAN, 0.0, 0.0), shell).is_err());
}

#[test]
fn closest_material_on_moved_analytic_primitives() {
    let mut t = Topology::new();
    let ball = make_sphere(&mut t, 2.0, 8).unwrap();
    let rod = make_cylinder(&mut t, 1.0, 4.0).unwrap();
    let ring = make_torus(&mut t, 3.0, 1.0, 8).unwrap();
    let cone = make_cone(&mut t, 2.0, 0.0, 2.0).unwrap();
    let frustum = make_cone(&mut t, 2.0, 1.0, 1.0).unwrap();
    let motion = Mat4::translation(15.0, -8.0, 1.0) * Mat4::rotation_y(0.72);
    for id in [ball, rod, ring, cone, frustum] {
        transform_solid(&mut t, id, &motion).unwrap();
    }
    for (id, x, z, u, w) in [
        (ball, 0.0, 0.0, 0.0, 0.0),
        (ball, 4.0, 0.0, 2.0, 0.0),
        (rod, 0.4, 2.0, 0.4, 2.0),
        (rod, 3.0, 6.0, 1.0, 4.0),
        (rod, 0.5, -1.0, 0.5, 0.0),
        (ring, 0.5, 0.0, 2.0, 0.0),
        (ring, 3.0, 0.5, 3.0, 0.5),
        (cone, 0.0, 3.0, 0.0, 2.0),
        (cone, 2.0, 2.0, 1.0, 1.0),
        (frustum, 2.0, 1.0, 1.5, 0.5),
        (frustum, 0.5, 2.0, 0.5, 1.0),
    ] {
        let p = motion.mul_point(Point3::new(x, 0.0, z));
        let q = motion.mul_point(Point3::new(u, 0.0, w));
        let hit = point_to_material_distance(&t, p, id).unwrap();
        assert_eq!(hit.point_a, p);
        assert!((hit.point_b - q).length() < 1e-10, "{hit:?} vs {q:?}");
        assert!((hit.distance - (p - q).length()).abs() < 1e-10);
    }
}

#[test]
fn tilted_ring_axis_never_projects_into_material() {
    for angle in [0.02, 0.41, 0.72, 0.97, 1.12] {
        let mut t = Topology::new();
        let ring = make_torus(&mut t, 3.0, 1.0, 8).unwrap();
        let motion = Mat4::rotation_y(angle);
        transform_solid(&mut t, ring, &motion).unwrap();
        let p = motion.mul_point(Point3::new(0.0, 0.0, 3.0));
        let hit = point_to_material_distance(&t, p, ring).unwrap();
        assert!((hit.distance - (18.0_f64.sqrt() - 1.0)).abs() < 1e-12);
    }
}

#[test]
fn batch_keeps_order_and_refuses_a_partial_ring() {
    use remus_topology::wire::{OrientedEdge, Wire};
    let mut t = Topology::new();
    let shell = hollow(&mut t, 10.0, 0.0);
    let points = [
        Point3::new(2.0, 3.0, 4.0),
        Point3::new(0.5, 2.0, 3.0),
        Point3::new(-2.0, 2.0, 3.0),
    ];
    let batch = points_to_material_distance(&t, &points, shell).unwrap();
    assert_eq!(
        batch.iter().map(|r| r.distance).collect::<Vec<_>>(),
        [1.0, 0.0, 2.0]
    );
    assert!(
        points_to_material_distance(
            &t,
            &[points[0], Point3::new(0.0, f64::INFINITY, 0.0)],
            shell
        )
        .is_err()
    );
    let ring = make_torus(&mut t, 3.0, 1.0, 8).unwrap();
    let fid = solid_faces(&t, ring).unwrap()[0];
    let wire = t.face(fid).unwrap().outer_wire();
    let edge = t.wire(wire).unwrap().edges()[0].edge();
    let partial = Wire::new(
        vec![
            OrientedEdge::new(edge, true),
            OrientedEdge::new(edge, false),
        ],
        true,
    )
    .unwrap();
    t.replace_boundary_wire(wire, partial).unwrap();
    assert!(point_to_material_distance(&t, Point3::new(3.0, 0.0, 0.0), ring).is_err());
}

#[test]
fn far_center_rounds_only_the_final_witness() {
    let mut t = Topology::new();
    let far = 2.0_f64.powi(53);
    let offset = Vec3::new(far, 0.0, 0.0);
    let ring = make_torus(&mut t, 5.0, 1.0, 8).unwrap();
    let ball = make_sphere(&mut t, 5.0, 8).unwrap();
    let rod = make_cylinder(&mut t, 5.0, 6.0).unwrap();
    let almost = make_sphere(&mut t, 5.999_999_95, 8).unwrap();
    let tangent = make_sphere(&mut t, far, 8).unwrap();
    for id in [ring, ball, rod, almost, tangent] {
        // Preserve the local frames explicitly. Reconstructing them by
        // translating unit basis points loses the +X direction at 2^53.
        for vid in solid_vertices(&t, id).unwrap() {
            let v = t.vertex_mut(vid).unwrap();
            v.set_point(v.point() + offset);
        }
        for eid in remus_topology::explorer::solid_edges(&t, id).unwrap() {
            use remus_topology::edge::EdgeCurve;
            let e = t.edge_mut(eid).unwrap();
            if let EdgeCurve::Circle(c) = e.curve() {
                let circle = remus_math::curves::Circle3D::new_with_ref(
                    c.center() + offset,
                    c.normal(),
                    c.radius(),
                    c.u_axis(),
                )
                .unwrap();
                e.set_curve(EdgeCurve::Circle(circle));
            }
        }
        for fid in solid_faces(&t, id).unwrap() {
            let f = t.face_mut(fid).unwrap();
            f.set_surface(match f.surface() {
                FaceSurface::Sphere(s) => FaceSurface::Sphere(s.translated(offset)),
                FaceSurface::Torus(s) => FaceSurface::Torus(s.translated(offset)),
                FaceSurface::Cylinder(s) => FaceSurface::Cylinder(s.translated(offset)),
                // Caps are horizontal, so their plane offsets stay fixed.
                other => other.clone(),
            });
        }
    }
    for x in [-1.0, 0.0, 1.0] {
        let hit = point_to_material_distance(&t, Point3::new(x, 0.0, 0.0), tangent).unwrap();
        assert_eq!(hit.point_b, Point3::new(x.max(0.0), 0.0, 0.0));
        assert_eq!(hit.distance, (-x).max(0.0));
    }
    let p = Point3::new(far + 8.0, 0.0, 0.0);
    let hit = point_to_material_distance(&t, p, ring).unwrap();
    assert_eq!(hit.point_b, Point3::new(far + 6.0, 0.0, 0.0));
    assert_eq!(hit.distance, 2.0);
    // A radius error under the linear tolerance still puts the rounded
    // witness outside this ball. A huge ring loses the local tube radius
    // even though the world origin is exact.
    assert!(point_to_material_distance(&t, p, almost).is_err());
    let huge = make_torus(&mut t, far, 1.0, 8).unwrap();
    assert!(point_to_material_distance(&t, p, huge).is_err());
    // The radius-five witness along +X is not representable.
    assert!(point_to_material_distance(&t, p, ball).is_err());
    assert!(point_to_material_distance(&t, Point3::new(far + 8.0, 0.0, 3.0), rod).is_err());
}

#[test]
fn witness_survives_world_rounding_and_cancelling_torus_offsets() {
    let mut t = Topology::new();
    let ball = make_sphere(&mut t, 0.3, 8).unwrap();
    transform_solid(&mut t, ball, &Mat4::translation(1000.0, 0.0, 0.0)).unwrap();
    let hit = point_to_material_distance(&t, Point3::new(1001.0, 0.0, 0.0), ball).unwrap();
    assert_eq!(hit.point_b, Point3::new(1000.3, 0.0, 0.0));
    assert!((hit.distance - 0.7).abs() < 1e-12);

    let far = 2.0_f64.powi(53);
    let ring = make_torus(&mut t, far, 1.0, 8).unwrap();
    let offset = Vec3::new(-far, 0.0, 0.0);
    for id in solid_vertices(&t, ring).unwrap() {
        let v = t.vertex_mut(id).unwrap();
        v.set_point(v.point() + offset);
    }
    for id in solid_faces(&t, ring).unwrap() {
        let f = t.face_mut(id).unwrap();
        let FaceSurface::Torus(s) = f.surface() else {
            unreachable!()
        };
        f.set_surface(FaceSurface::Torus(s.translated(offset)));
    }
    let hit = point_to_material_distance(&t, Point3::new(8.0, 0.0, 0.0), ring).unwrap();
    assert_eq!(hit.point_b, Point3::new(1.0, 0.0, 0.0));
    assert_eq!(hit.distance, 7.0);
}

#[test]
fn large_oblique_ball_contact_keeps_its_exact_witness() {
    let mut t = Topology::new();
    let scale = 2.0_f64.powi(27);
    let ball = make_sphere(&mut t, 5.0 * scale, 8).unwrap();
    let p = Point3::new(3.0 * scale, 4.0 * scale, 0.0);
    for (x, inside) in [
        (p.x().next_down(), true),
        (p.x(), true),
        (p.x().next_up(), false),
    ] {
        let query = Point3::new(x, p.y(), p.z());
        let result = point_to_material_distance(&t, query, ball);
        if inside {
            let hit = result.unwrap();
            assert_eq!(hit.distance, 0.0);
            assert_eq!(hit.point_b, query);
        } else if let Ok(hit) = result {
            assert!(hit.distance > 0.0);
        }
    }
}

// A solid of revolution about the local z axis: `(r0, r1, height)` placed
// by `motion` after a local translation `(x, 0, z)`.
type Revolved = (f64, f64, f64);

fn revolved(t: &mut Topology, (r0, r1, h): Revolved, x: f64, z: f64, motion: &Mat4) -> SolidId {
    let id = if r0 == r1 {
        make_cylinder(t, r0, h).unwrap()
    } else {
        make_cone(t, r0, r1, h).unwrap()
    };
    transform_solid(t, id, &(*motion * Mat4::translation(x, 0.0, z))).unwrap();
    id
}

// Independent membership: the local point lies within `slack` of the
// solid `{0 <= z <= h, rho <= r0 + (r1 - r0) z / h}`.
fn holds(local: Point3, (r0, r1, h): Revolved, x: f64, z: f64, slack: f64) -> bool {
    let (px, pz) = (local.x() - x, local.z() - z);
    let rho = px.hypot(local.y());
    let station = pz.clamp(0.0, h);
    (pz - station).abs() <= slack && rho <= r0 + (r1 - r0) * station / h + slack
}

#[track_caller]
fn parallel_case(a: Revolved, b: Revolved, x: f64, z: f64, expected: f64, tolerance: f64) {
    let motions = [
        Mat4::translation(0.0, 0.0, 0.0),
        Mat4::translation(12.5, -31.0, 7.25) * Mat4::rotation_x(0.83) * Mat4::rotation_z(-1.1),
        Mat4::translation(1.0e6, -2.0e6, 5.0e5) * Mat4::rotation_y(2.4),
    ];
    for (k, motion) in motions.iter().enumerate() {
        let mut t = Topology::new();
        let first = revolved(&mut t, a, 0.0, 0.0, motion);
        let second = revolved(&mut t, b, x, z, motion);
        let back = motion.inverse().unwrap();
        // Far placements round every stored coordinate at their own scale.
        let slack = if k == 2 { 1e-8 } else { 1e-12 };
        let allowed = tolerance.max(if k == 2 { 1e-8 } else { 0.0 });
        for swap in [false, true] {
            let (ida, idb) = if swap {
                (second, first)
            } else {
                (first, second)
            };
            let hit = material_distance(&t, ida, idb).unwrap();
            assert!(
                (hit.distance - expected).abs() <= allowed,
                "{a:?} {b:?} x={x} z={z} motion {k}: {hit:?} against {expected}"
            );
            assert_eq!((hit.point_b - hit.point_a).length(), hit.distance);
            let (pa, pb) = if swap {
                (hit.point_b, hit.point_a)
            } else {
                (hit.point_a, hit.point_b)
            };
            assert!(holds(back.mul_point(pa), a, 0.0, 0.0, slack), "{hit:?}");
            assert!(holds(back.mul_point(pb), b, x, z, slack), "{hit:?}");
            if hit.distance == 0.0 {
                assert_eq!(hit.point_a, hit.point_b);
            }
        }
    }
}

#[test]
fn parallel_rods_from_overlap_through_clearance() {
    // Cartesian products: the lateral and axial gaps add in quadrature.
    let (a, b) = ((1.5, 1.5, 4.0), (0.75, 0.75, 4.0));
    for x in [0.0, 1.0, 2.25 - 1e-6, 2.25, 2.25 + 1e-6, 3.0, 7.5] {
        for z in [0.0, 2.0, 4.0, 4.0 + 1e-7, 5.5, -6.0] {
            let lateral = (x - 2.25_f64).max(0.0);
            let axial = (z - 4.0_f64).max(-z - 4.0).max(0.0);
            parallel_case(a, b, x, z, lateral.hypot(axial), 1e-12);
        }
    }
}

#[test]
fn parallel_rods_straddle_line_contact() {
    // Lines of contact within, at and past the arithmetic of their placement.
    for (ra, rb) in [(3.255_416_9, 0.885_034_1), (2.503_6, 2.440_3), (1.0, 2.0)] {
        for delta in [-1e-9, -1e-12, 0.0, 1e-12, 1e-9] {
            let x = ra + rb + delta;
            parallel_case((ra, ra, 5.8), (rb, rb, 8.1), x, 0.2, delta.max(0.0), 1e-13);
        }
        // Internal contact: the narrow rod runs along the wide rod's wall.
        parallel_case((ra + rb, ra + rb, 5.8), (rb, rb, 3.0), ra, 1.0, 0.0, 1e-13);
    }
}

#[test]
fn coaxial_cylinders_measure_their_axial_gap() {
    for (a, b, z, expected) in [
        ((1.5, 1.5, 2.0), (2.0, 2.0, 6.0), 4.0, 2.0),
        ((1.0, 1.0, 4.0), (3.5, 3.5, 3.0), 5.0, 1.0),
        ((1.0, 1.0, 3.0), (8.0, 8.0, 3.0), -3.0, 0.0),
        ((7.5, 7.5, 12.0), (6.0, 6.0, 2.0), -4.0, 2.0),
        ((1.0, 1.0, 4.0), (3.5, 3.5, 3.0), 0.5, 0.0),
        ((7.0, 7.0, 8.0), (1.0, 1.0, 2.0), 3.0, 0.0),
    ] {
        parallel_case(a, b, 0.0, z, expected, 1e-12);
    }
}

#[test]
fn coaxial_cones_and_cylinders_measure_their_axial_gap() {
    // From the qualification suite: frustums, pointed cones either way up.
    for (a, b, z, expected) in [
        ((6.0, 3.0, 4.0), (0.5, 0.5, 3.0), 7.0, 3.0),
        ((6.0, 4.0, 7.0), (2.0, 2.0, 5.0), 7.0, 0.0),
        ((1.0, 0.0, 5.0), (3.5, 3.5, 5.0), 7.0, 2.0),
        ((0.0, 3.0, 6.0), (8.0, 8.0, 4.0), 7.0, 1.0),
        ((0.0, 8.0, 3.0), (8.0, 8.0, 12.0), 8.0, 5.0),
        ((4.0, 3.0, 5.0), (2.0, 2.0, 3.0), -4.0, 1.0),
        ((5.0, 7.0, 3.0), (7.5, 7.5, 4.0), -4.0, 0.0),
        ((0.3, 0.8, 0.3), (0.3, 0.3, 0.2), -0.4, 0.2),
        ((2.0, 0.0, 4.0), (1.0, 0.0, 2.0), 4.0 + 1e-7, 1e-7),
        ((2.0, 0.0, 4.0), (0.0, 1.0, 2.0), 3.0, 0.0),
    ] {
        parallel_case(a, b, 0.0, z, expected, 1e-12);
    }
}

#[test]
fn frustum_beside_a_parallel_rod() {
    // Meridian polygon `(0, +-2), (4, +-1)` against a rod of radius 0.5.
    let frustum = (2.0, 1.0, 4.0);
    // Perpendicular to the slant from the rod's lower corner `(1, 2.5)`.
    parallel_case(
        frustum,
        (0.5, 0.5, 2.0),
        3.0,
        1.0,
        3.0 / 17.0_f64.sqrt(),
        1e-12,
    );
    // The wide rim faces the rod's wall.
    parallel_case(frustum, (0.5, 0.5, 4.0), 3.0, 0.0, 0.5, 1e-12);
    // Corner to corner: `(4, 1)` against `(5, 3.5)`.
    parallel_case(
        frustum,
        (0.5, 0.5, 2.0),
        4.0,
        5.0,
        1.0_f64.hypot(2.5),
        1e-12,
    );
    // Above the narrow rim within its radius: the axial gap.
    parallel_case(frustum, (0.5, 0.5, 2.0), 1.2, 4.5, 0.5, 1e-12);
    // Overlapping the slant.
    parallel_case(frustum, (0.5, 0.5, 2.0), 2.0, 1.0, 0.0, 0.0);
}

fn faces_of(t: &Topology, id: SolidId) -> Vec<remus_topology::face::FaceId> {
    solid_faces(t, id).unwrap()
}

#[test]
fn rim_trims_and_cap_orientation_are_read_from_the_solid() {
    let separated = |t: &mut Topology| {
        let a = make_cylinder(t, 1.0, 4.0).unwrap();
        let b = make_cylinder(t, 0.5, 4.0).unwrap();
        transform_solid(t, b, &Mat4::translation(4.0, 0.0, 1.0)).unwrap();
        (a, b)
    };
    // A full turn trimmed the other way round reads alike.
    let mut t = Topology::new();
    let (a, b) = separated(&mut t);
    for fid in faces_of(&t, a) {
        let face = t.face(fid).unwrap();
        if matches!(face.surface(), FaceSurface::Plane { .. }) {
            let eid = t.wire(face.outer_wire()).unwrap().edges()[0].edge();
            let (s, e) = t.edge(eid).unwrap().strict_domain().unwrap();
            t.edge_mut(eid).unwrap().set_trim(Some((e, s)));
        }
    }
    check(&t, a, b, 2.5);

    // The same cap stored reversed, with its plane's normal negated.
    let mut t = Topology::new();
    let (a, b) = separated(&mut t);
    for fid in faces_of(&t, a) {
        if let FaceSurface::Plane { normal, d } = t.face(fid).unwrap().surface().clone() {
            let face = t.face_mut(fid).unwrap();
            face.set_surface(FaceSurface::Plane {
                normal: -normal,
                d: -d,
            });
            face.set_reversed(true);
        }
    }
    check(&t, a, b, 2.5);

    // A cap facing into its own material is no frustum: no closed form.
    let mut t = Topology::new();
    let (a, b) = separated(&mut t);
    let cap = faces_of(&t, a)
        .into_iter()
        .find(|&f| matches!(t.face(f).unwrap().surface(), FaceSurface::Plane { .. }))
        .unwrap();
    t.face_mut(cap).unwrap().set_reversed(true);
    for (first, second) in [(a, b), (b, a)] {
        assert!(material_distance(&t, first, second).is_err());
    }
}

#[test]
fn tilted_cavities_and_unequal_rims_keep_the_general_route() {
    // A residual tilt far above rounding is not a parallel pair. The two
    // rods are skew convex bodies, whose support-function bound closes on
    // the gap across the axes, 4 - 1 - 0.5.
    let mut t = Topology::new();
    let a = make_cylinder(&mut t, 1.0, 4.0).unwrap();
    let b = make_cylinder(&mut t, 0.5, 4.0).unwrap();
    transform_solid(
        &mut t,
        b,
        &(Mat4::translation(4.0, 0.0, 0.0) * Mat4::rotation_x(1e-9)),
    )
    .unwrap();
    for (first, second) in [(a, b), (b, a)] {
        let hit = material_distance(&t, first, second).unwrap();
        assert!((hit.distance - 2.5).abs() < 1e-8);
    }

    // A rod inside another's cavity is never measured to the outer wall.
    let mut t = Topology::new();
    let a = make_cylinder(&mut t, 4.0, 10.0).unwrap();
    let void = make_cylinder(&mut t, 3.0, 8.0).unwrap();
    transform_solid(&mut t, void, &Mat4::translation(0.0, 0.0, 1.0)).unwrap();
    let shell = t.solid(void).unwrap().outer_shell();
    t.solid_mut(a).unwrap().add_inner_shell(shell);
    let rod = make_cylinder(&mut t, 1.0, 2.0).unwrap();
    transform_solid(&mut t, rod, &Mat4::translation(0.5, 0.0, 4.0)).unwrap();
    for (first, second) in [(a, rod), (rod, a)] {
        assert!(material_distance(&t, first, second).is_err());
    }

    // A cap circle off the wall's radius certifies nothing.
    let mut t = Topology::new();
    let a = make_cylinder(&mut t, 1.0, 4.0).unwrap();
    let b = make_cylinder(&mut t, 0.5, 4.0).unwrap();
    transform_solid(&mut t, b, &Mat4::translation(4.0, 0.0, 0.0)).unwrap();
    for fid in faces_of(&t, a) {
        if let FaceSurface::Cylinder(c) = t.face(fid).unwrap().surface().clone() {
            let wider =
                remus_math::surfaces::CylindricalSurface::new(c.origin(), c.axis(), 1.01).unwrap();
            t.face_mut(fid)
                .unwrap()
                .set_surface(FaceSurface::Cylinder(wider));
        }
    }
    for (first, second) in [(a, b), (b, a)] {
        assert!(material_distance(&t, first, second).is_err());
    }
}

#[test]
fn revolved_tips_resolve_axial_gaps_even_for_narrow_cones() {
    // Offsetting the axis a little still leaves the tips closest.
    // Check both witness positions after rotation and far translation.
    parallel_case(
        (0.05, 0., 10.),
        (0., 0.05, 10.),
        1e-7,
        10. + 1e-5,
        1e-5_f64.hypot(1e-7),
        1e-12,
    );
    for (x, gap) in [(0., 1e-11), (1e6, 1e-5)] {
        let mut t = Topology::new();
        let z = 10. + gap;
        let a = revolved(&mut t, (0.05, 0., 10.), x, 0., &Mat4::identity());
        let b = revolved(&mut t, (0., 0.05, 10.), x, z, &Mat4::identity());
        for (first, second) in [(a, b), (b, a)] {
            let hit = material_distance(&t, first, second).unwrap();
            assert!((hit.distance - (z - 10.)).abs() < 1e-14, "{hit:?}");
        }
    }
}

#[test]
fn revolved_tips_far_apex_cannot_hide_a_tilted_cap() {
    let mut t = Topology::new();
    let a = make_cone(&mut t, 1., 1. + 1e-8, 1.).unwrap();
    let b = revolved(&mut t, (1., 1., 1.), 0., 4., &Mat4::identity());
    check(&t, a, b, 3.);
    let cap = faces_of(&t, a)
        .into_iter()
        .find(|&id| {
            matches!(
                t.face(id).unwrap().surface(), FaceSurface::Plane { d, .. } if *d == 0.
            )
        })
        .unwrap();
    let face = t.face_mut(cap).unwrap();
    let FaceSurface::Plane { normal, d } = face.surface().clone() else {
        unreachable!()
    };
    face.set_surface(FaceSurface::Plane {
        normal: (normal + Vec3::new(1e-6, 0., 0.)).normalize().unwrap(),
        d,
    });
    for (first, second) in [(a, b), (b, a)] {
        assert!(material_distance(&t, first, second).is_err());
    }
    // Change only the offset of the original plane. Inspect the
    // certificate directly, independently of the general distance path.
    t.face_mut(cap).unwrap().set_surface(FaceSurface::Plane {
        normal,
        d: d + 1e-6,
    });
    let left = Body::prepare(&t, a).unwrap();
    let right = Body::prepare(&t, b).unwrap();
    for (first, second) in [(&left, &right), (&right, &left)] {
        assert!(
            super::revolved::parallel_pair(&t, first, second)
                .unwrap()
                .is_none()
        );
    }
}

#[cfg(not(target_arch = "wasm32"))]
mod separated {
    use super::{
        Body, Mat4, Point3, SolidId, Topology, Vec3, convex, cube, hollow, make_box, make_cone,
        make_cylinder, make_sphere, make_torus, material_distance, transform_solid,
    };
    use crate::distance::point_to_solid_distance;
    // Certified convex pairs and a ball beside a ring torus. Each case is
    // checked in both operand orders, with witnesses on their own material.

    fn placed(t: &mut Topology, id: SolidId, motion: &Mat4) -> SolidId {
        transform_solid(t, id, motion).unwrap();
        id
    }

    fn ball_at(t: &mut Topology, radius: f64, c: Point3) -> SolidId {
        let id = make_sphere(t, radius, 8).unwrap();
        placed(t, id, &Mat4::translation(c.x(), c.y(), c.z()))
    }

    #[track_caller]
    fn check_witnessed(t: &Topology, a: SolidId, b: SolidId, expected: f64, tolerance: f64) {
        for (first, second) in [(a, b), (b, a)] {
            let hit = material_distance(t, first, second).unwrap();
            assert!(
                (hit.distance - expected).abs() <= tolerance,
                "{hit:?} vs {expected}"
            );
            assert_eq!(hit.distance, (hit.point_b - hit.point_a).length());
            for (p, id) in [(hit.point_a, first), (hit.point_b, second)] {
                let on = point_to_solid_distance(t, p, id).unwrap();
                assert!(on.distance < 1e-9, "{p:?} is {} off its solid", on.distance);
            }
        }
    }

    /// Contact or overlap is zero or a refusal, never a positive gap.
    #[track_caller]
    fn never_apart(t: &Topology, a: SolidId, b: SolidId) {
        for (first, second) in [(a, b), (b, a)] {
            if let Ok(hit) = material_distance(t, first, second) {
                assert_eq!(hit.distance, 0.0, "{hit:?}");
            }
        }
    }

    fn motions() -> [Mat4; 2] {
        [
            Mat4::identity(),
            Mat4::translation(37.0, -12.5, 8.25) * Mat4::rotation_x(0.61) * Mat4::rotation_z(-1.3),
        ]
    }

    #[test]
    fn ball_beside_a_cube_face_edge_and_corner() {
        let r = 1.5;
        let unit = |v: Vec3| v.normalize().unwrap();
        for motion in motions() {
            for gap in [2.0, 1e-3, 1e-6] {
                for (foot, normal) in [
                    (Point3::new(1.2, 2.5, 4.0), Vec3::new(0.0, 0.0, 1.0)),
                    (Point3::new(4.0, 1.7, 4.0), unit(Vec3::new(1.0, 0.0, 0.4))),
                    (Point3::new(4.0, 4.0, 4.0), unit(Vec3::new(0.3, 1.0, 0.8))),
                ] {
                    let mut t = Topology::new();
                    let cube = make_box(&mut t, 4.0, 4.0, 4.0).unwrap();
                    let ball = ball_at(&mut t, r, foot + normal * (r + gap));
                    placed(&mut t, cube, &motion);
                    placed(&mut t, ball, &motion);
                    check_witnessed(&t, cube, ball, gap, 1e-10);
                    let hit = material_distance(&t, cube, ball).unwrap();
                    assert!((hit.point_a - motion.mul_point(foot)).length() < 1e-9);
                }
            }
        }
    }

    #[test]
    fn ball_touching_or_entering_a_cube_is_never_apart() {
        for motion in motions() {
            for gap in [0.0, -1e-9, -1e-3, -0.5] {
                for normal in [Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 1.0, 1.0)] {
                    let normal = normal.normalize().unwrap();
                    let foot = if normal.x() > 0.0 {
                        Point3::new(4.0, 4.0, 4.0)
                    } else {
                        Point3::new(2.0, 2.0, 4.0)
                    };
                    let mut t = Topology::new();
                    let cube = make_box(&mut t, 4.0, 4.0, 4.0).unwrap();
                    let ball = ball_at(&mut t, 1.0, foot + normal * (1.0 + gap));
                    placed(&mut t, cube, &motion);
                    placed(&mut t, ball, &motion);
                    never_apart(&t, cube, ball);
                }
            }
        }
    }

    #[test]
    fn notched_and_hollow_blocks_are_not_read_as_their_hulls() {
        use crate::boolean::{BooleanOp, boolean};
        let mut t = Topology::new();
        let block = make_box(&mut t, 4.0, 4.0, 4.0).unwrap();
        let notch = make_box(&mut t, 2.0, 6.0, 2.0).unwrap();
        placed(&mut t, notch, &Mat4::translation(2.0, -1.0, 2.0));
        let l_block = boolean(&mut t, BooleanOp::Cut, block, notch).unwrap();
        // In the notch: one unit from both of its walls, inside the hull.
        let ball = ball_at(&mut t, 0.5, Point3::new(3.5, 2.0, 3.5));
        for (first, second) in [(l_block, ball), (ball, l_block)] {
            if let Ok(hit) = material_distance(&t, first, second) {
                assert!((hit.distance - 1.0).abs() < 1e-10, "{hit:?}");
            }
        }
        // In a cavity: three units from every wall, inside the outer box.
        let shell = hollow(&mut t, 10.0, 0.0);
        let inner = ball_at(&mut t, 1.0, Point3::new(5.0, 5.0, 5.0));
        for (first, second) in [(shell, inner), (inner, shell)] {
            if let Ok(hit) = material_distance(&t, first, second) {
                assert!((hit.distance - 3.0).abs() < 1e-10, "{hit:?}");
            }
        }
    }

    #[test]
    fn ball_in_a_ring_torus_hole_and_beside_its_tube() {
        for motion in motions() {
            for gap in [1.5, 1e-3, 1e-6] {
                let mut t = Topology::new();
                let ring = make_torus(&mut t, 5.0, 1.0, 8).unwrap();
                let ball = ball_at(&mut t, 4.0 - gap, Point3::new(0.0, 0.0, 0.0));
                placed(&mut t, ring, &motion);
                placed(&mut t, ball, &motion);
                check_witnessed(&t, ring, ball, gap, 1e-10);
            }
            for (centre, radius, expected) in [
                (Point3::new(1.0, 0.0, 0.0), 2.5, 0.5),
                (Point3::new(0.0, 0.0, 4.0), 1.0, 41.0_f64.sqrt() - 2.0),
                (Point3::new(-9.0, 0.0, 0.0), 1.0, 2.0),
                (Point3::new(3.0, 4.0, 3.5), 0.5, 2.0),
            ] {
                let mut t = Topology::new();
                let ring = make_torus(&mut t, 5.0, 1.0, 8).unwrap();
                let ball = ball_at(&mut t, radius, centre);
                placed(&mut t, ring, &motion);
                placed(&mut t, ball, &motion);
                check_witnessed(&t, ring, ball, expected, 1e-10);
            }
            // Filling the hole, then reaching into the tube.
            for radius in [4.0, 4.0 + 1e-9, 4.5] {
                let mut t = Topology::new();
                let ring = make_torus(&mut t, 5.0, 1.0, 8).unwrap();
                let ball = ball_at(&mut t, radius, Point3::new(0.0, 0.0, 0.0));
                placed(&mut t, ring, &motion);
                placed(&mut t, ball, &motion);
                never_apart(&t, ring, ball);
            }
        }
    }

    #[test]
    fn cone_apex_above_a_box() {
        // Half angle atan(2/5); a tilt under its complement keeps the apex lowest.
        for motion in motions() {
            for tilt in [0.0, 0.3, 0.9] {
                for gap in [2.0, 1e-2, 1e-5] {
                    let mut t = Topology::new();
                    let cone = make_cone(&mut t, 0.0, 2.0, 5.0).unwrap();
                    placed(
                        &mut t,
                        cone,
                        &(Mat4::translation(0.5, -0.25, gap) * Mat4::rotation_y(tilt)),
                    );
                    let slab = make_box(&mut t, 20.0, 20.0, 10.0).unwrap();
                    placed(&mut t, slab, &Mat4::translation(-10.0, -10.0, -10.0));
                    placed(&mut t, cone, &motion);
                    placed(&mut t, slab, &motion);
                    check_witnessed(&t, cone, slab, gap, 1e-10);
                    let hit = material_distance(&t, cone, slab).unwrap();
                    let apex = motion.mul_point(Point3::new(0.5, -0.25, gap));
                    assert!((hit.point_a - apex).length() < 1e-9, "{hit:?}");
                }
            }
            // Touching, and tilted past the side so the wall dips below.
            for (tilt, gap) in [(0.3, 0.0), (1.3, 1e-3), (0.0, -1e-3)] {
                let mut t = Topology::new();
                let cone = make_cone(&mut t, 0.0, 2.0, 5.0).unwrap();
                placed(
                    &mut t,
                    cone,
                    &(Mat4::translation(0.5, -0.25, gap) * Mat4::rotation_y(tilt)),
                );
                let slab = make_box(&mut t, 20.0, 20.0, 10.0).unwrap();
                placed(&mut t, slab, &Mat4::translation(-10.0, -10.0, -10.0));
                placed(&mut t, cone, &motion);
                placed(&mut t, slab, &motion);
                never_apart(&t, cone, slab);
            }
        }
    }

    #[test]
    fn ball_beside_a_rod_side_rim_and_cap() {
        let unit = |v: Vec3| v.normalize().unwrap();
        for motion in motions() {
            for gap in [1.0, 1e-4, 1e-6] {
                for (foot, normal) in [
                    (Point3::new(1.0, 0.0, 2.0), Vec3::new(1.0, 0.0, 0.0)),
                    (Point3::new(0.3, 0.2, 4.0), Vec3::new(0.0, 0.0, 1.0)),
                    (
                        Point3::new(0.6, -0.8, 0.0),
                        unit(Vec3::new(0.6, -0.8, -1.3)),
                    ),
                ] {
                    let mut t = Topology::new();
                    let rod = make_cylinder(&mut t, 1.0, 4.0).unwrap();
                    let ball = ball_at(&mut t, 0.5, foot + normal * (0.5 + gap));
                    placed(&mut t, rod, &motion);
                    placed(&mut t, ball, &motion);
                    check_witnessed(&t, rod, ball, gap, 1e-10);
                }
            }
            let mut t = Topology::new();
            let rod = make_cylinder(&mut t, 1.0, 4.0).unwrap();
            let ball = ball_at(&mut t, 0.5, Point3::new(1.5, 0.0, 2.0));
            placed(&mut t, rod, &motion);
            placed(&mut t, ball, &motion);
            never_apart(&t, rod, ball);
        }
    }

    #[test]
    fn rods_standing_and_lying_above_a_box() {
        for motion in motions() {
            for gap in [1.0, 1e-3, 1e-6] {
                for lying in [false, true] {
                    let mut t = Topology::new();
                    let rod = make_cylinder(&mut t, 1.0, 4.0).unwrap();
                    let pose = if lying {
                        Mat4::translation(-2.0, 0.5, 1.0 + gap)
                            * Mat4::rotation_y(std::f64::consts::FRAC_PI_2)
                    } else {
                        Mat4::translation(0.5, 0.5, gap)
                    };
                    placed(&mut t, rod, &pose);
                    let slab = make_box(&mut t, 20.0, 20.0, 10.0).unwrap();
                    placed(&mut t, slab, &Mat4::translation(-10.0, -10.0, -10.0));
                    placed(&mut t, rod, &motion);
                    placed(&mut t, slab, &motion);
                    check_witnessed(&t, rod, slab, gap, 1e-10);
                }
            }
        }
    }

    // A rod end rim and a box edge determine a diagonal gap. Neither the rod
    // axis nor a single box normal is the separating direction at the minimum.
    #[test]
    fn rod_rim_to_box_edge() {
        for motion in motions() {
            let mut t = Topology::new();
            let block = make_box(&mut t, 4.0, 4.0, 4.0).unwrap();
            let rod = make_cylinder(&mut t, 1.0, 4.0).unwrap();
            placed(&mut t, rod, &Mat4::translation(6.0, 2.0, 5.0));
            placed(&mut t, block, &motion);
            placed(&mut t, rod, &motion);
            check_witnessed(&t, block, rod, 2.0_f64.sqrt(), 1e-10);
            for (a, b) in [(block, rod), (rod, block)] {
                let (volume, gap) = crate::distance::solid_interference(&t, a, b).unwrap();
                assert_eq!(volume, 0.0);
                assert!((gap - 2.0_f64.sqrt()).abs() < 1e-10);
            }
        }
    }

    #[test]
    fn scaled_and_distant_ball_gaps() {
        for (scale, offset) in [(1e-3, 0.0), (1e3, 0.0), (1.0, 1e6)] {
            let mut t = Topology::new();
            let block = cube(&mut t, 4.0 * scale, offset);
            let ball = ball_at(
                &mut t,
                scale,
                Point3::new(
                    offset + 2.0 * scale,
                    offset + 2.0 * scale,
                    offset + 5.5 * scale,
                ),
            );
            check_witnessed(&t, block, ball, 0.5 * scale, 1e-9);
        }
    }

    #[test]
    fn hulls_do_not_certify_notches_or_cavities_even_at_positive_clearance() {
        use crate::boolean::{BooleanOp, boolean};
        let mut t = Topology::new();
        let block = make_box(&mut t, 4.0, 4.0, 4.0).unwrap();
        let notch = make_box(&mut t, 2.0, 6.0, 2.0).unwrap();
        placed(&mut t, notch, &Mat4::translation(2.0, -1.0, 2.0));
        let l_block = boolean(&mut t, BooleanOp::Cut, block, notch).unwrap();
        let shell = hollow(&mut t, 10.0, 0.0);
        let ball = ball_at(&mut t, 1.0, Point3::new(-4.0, 2.0, 2.0));
        let sphere = Body::prepare(&t, ball).unwrap();
        for id in [l_block, shell] {
            let body = Body::prepare(&t, id).unwrap();
            assert!(
                convex::separated_pair(&t, (id, &body), (ball, &sphere))
                    .unwrap()
                    .is_none()
            );
        }
    }
}
