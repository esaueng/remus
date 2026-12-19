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
        assert!(material_distance(&t, a, ring).is_err());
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
                assert!(material_distance(&t, first, second).is_err());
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
