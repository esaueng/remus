//! A point 0.00153 inside the R12 boss wall can lie outside a chord of
//! its 0.1-deflection mesh. The mesh depends on where the seam lies.
//! Check the public robust classifier against the cylinder radius and
//! analytic ray casting across the wall of the #2408 fillet (#2446).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::classify::{
    PointClassification, classify_point, classify_point_robust, classify_point_winding,
};
use remus_operations::heal::unify_faces;
use remus_operations::primitives::{make_box, make_cone, make_cylinder, make_sphere, make_torus};
use remus_operations::query::filter_filletable_edges;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::solid_edges;
use remus_topology::solid::SolidId;

const BOSS: f64 = 12.0;
const TOP: f64 = 24.0;
/// The WASM bindings' mesh deflection and the reviewer's tolerance.
const DEFLECTION: f64 = 0.1;
const TOL: f64 = 1e-6;

/// The #2408 body with the boss's seam at `seam_deg`, unified and rounded
/// R1 on the convex top edge, the concave ruling and the concave top arc,
/// selected and filtered as the `fillet` binding does.
fn rounded(topo: &mut Topology, seam_deg: f64) -> SolidId {
    let boss = make_cylinder(topo, BOSS, 40.0).unwrap();
    transform_solid(topo, boss, &Mat4::rotation_z(seam_deg.to_radians())).unwrap();
    let block = make_box(topo, 30.0, 18.0, TOP).unwrap();
    let fused = boolean(topo, BooleanOp::Fuse, block, boss).unwrap();
    unify_faces(topo, fused).unwrap();
    let near = |p: Point3, q: Point3| (p - q).length() < 1e-6;
    let on_arc = |q: Point3| {
        (q.z() - TOP).abs() < 1e-6
            && (q.x().hypot(q.y()) - BOSS).abs() < 1e-6
            && q.x() > -1e-6
            && q.y() > -1e-6
    };
    let corner = Point3::new(BOSS, 0.0, TOP);
    let picked: Vec<_> = solid_edges(topo, fused)
        .unwrap()
        .into_iter()
        .filter(|&edge_id| {
            let edge = topo.edge(edge_id).unwrap();
            let a = topo.vertex(edge.start()).unwrap().point();
            let b = topo.vertex(edge.end()).unwrap().point();
            let joins =
                |p: Point3, q: Point3| (near(a, p) && near(b, q)) || (near(a, q) && near(b, p));
            joins(corner, Point3::new(30.0, 0.0, TOP))
                || joins(corner, Point3::new(BOSS, 0.0, 0.0))
                || (matches!(edge.curve(), EdgeCurve::Circle(_)) && on_arc(a) && on_arc(b))
        })
        .collect();
    assert!(picked.len() >= 3, "seam {seam_deg}: selection {picked:?}");
    let edges = filter_filletable_edges(topo, fused, &picked).unwrap();
    fillet_cascade(topo, fused, &edges, 1.0)
        .unwrap_or_else(|error| panic!("seam {seam_deg}: {error:?}"))
        .solid
}

/// A point `r` from the boss axis at `deg` degrees, height `z`.
fn polar(r: f64, deg: f64, z: f64) -> Point3 {
    let (s, c) = deg.to_radians().sin_cos();
    Point3::new(r * c, r * s, z)
}

/// On the boss's own wall (below the block's top, clockwise of the seam
/// band's contact at -4.41173°), the side of the wall a point at `r` lies.
fn wall_side(r: f64) -> PointClassification {
    if (r - BOSS).abs() <= TOL {
        PointClassification::OnBoundary
    } else if r < BOSS {
        PointClassification::Inside
    } else {
        PointClassification::Outside
    }
}

#[test]
fn robust_classification_reads_the_boss_wall_exactly_beside_the_corner() {
    for seam in [180.0, -4.41173, 0.0] {
        let mut topo = Topology::new();
        let solid = rounded(&mut topo, seam);

        // The review's probe.
        let probe = Point3::new(11.96, -0.96, 23.68);
        assert_eq!(
            classify_point(&topo, solid, probe, DEFLECTION, TOL).unwrap(),
            PointClassification::Inside,
            "seam {seam}: exact"
        );
        assert_eq!(
            classify_point_robust(&topo, solid, probe, DEFLECTION, TOL).unwrap(),
            PointClassification::Inside,
            "seam {seam}: robust"
        );

        // A small caller tolerance alone must not suppress the correction.
        assert_eq!(
            classify_point_robust(&topo, solid, probe, DEFLECTION, 1e-13).unwrap(),
            PointClassification::Inside,
            "seam {seam}: robust with tight tolerance"
        );

        // Across the wall at the probe's angle and its neighbours, near
        // outside, on the boundary and near inside, at the probe's height
        // and lower down the wall.
        let probe_deg = probe.y().atan2(probe.x()).to_degrees();
        for deg in [probe_deg, -4.5, -5.0, -6.0, -7.8261, -10.0, -20.0] {
            for z in [23.68, 23.0, 20.0, 12.0] {
                for offset in [
                    -0.25, -0.05, -0.01, -0.00153, -1e-4, -1e-5, -5e-7, 0.0, 5e-7, 1e-5, 1e-4,
                    0.00153, 0.01, 0.05, 0.25,
                ] {
                    let r = BOSS + offset;
                    let point = polar(r, deg, z);
                    let label = format!("seam {seam} at {deg}°, z {z}, r {r}");
                    let exact = classify_point(&topo, solid, point, DEFLECTION, TOL).unwrap();
                    assert_eq!(exact, wall_side(r), "{label}: exact");
                    assert_eq!(
                        classify_point_robust(&topo, solid, point, DEFLECTION, TOL).unwrap(),
                        exact,
                        "{label}: robust"
                    );
                }
            }
        }

        // Far from every face the winding verdict stands, in both
        // classifiers.
        for (point, expected) in [
            (polar(11.5, probe_deg, 23.68), PointClassification::Inside),
            (Point3::new(20.0, 9.0, 12.0), PointClassification::Inside),
            (Point3::new(0.0, 0.0, 30.0), PointClassification::Inside),
            (polar(13.0, probe_deg, 23.68), PointClassification::Outside),
            (Point3::new(20.0, 9.0, 30.0), PointClassification::Outside),
            (Point3::new(20.0, -5.0, 12.0), PointClassification::Outside),
        ] {
            assert_eq!(
                classify_point_robust(&topo, solid, point, DEFLECTION, TOL).unwrap(),
                expected,
                "seam {seam}: robust {point:?}"
            );
            assert_eq!(
                classify_point_winding(&topo, solid, point, DEFLECTION, TOL).unwrap(),
                expected,
                "seam {seam}: winding {point:?}"
            );
        }
    }
}

/// A ray can discard an exit or entry closer than its forward-hit cutoff.
/// Test both sides of each box face and the caps of a curved solid, with
/// a boundary tolerance small enough to distinguish the two sides.
#[test]
fn robust_keeps_winding_inside_the_ray_origin_cutoff() {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let cylinder = make_cylinder(&mut topo, 10.0, 10.0).unwrap();
    for (solid, axes) in [(block, 0..3), (cylinder, 2..3)] {
        for axis in axes {
            for (wall, outward) in [(10.0, 1.0), (0.0, -1.0)] {
                for (delta, expected) in [
                    (-4e-13, PointClassification::Inside),
                    (4e-13, PointClassification::Outside),
                    (-2e-12, PointClassification::Inside),
                    (2e-12, PointClassification::Outside),
                    (-5e-14, PointClassification::OnBoundary),
                    (0.0, PointClassification::OnBoundary),
                    (5e-14, PointClassification::OnBoundary),
                ] {
                    let mut xyz = [2.0, 3.0, 4.0];
                    xyz[axis] = wall + outward * delta;
                    let p = Point3::new(xyz[0], xyz[1], xyz[2]);
                    let actual = classify_point_robust(&topo, solid, p, DEFLECTION, 1e-13).unwrap();
                    assert_eq!(actual, expected, "{solid:?} {p:?}");
                }
            }
        }
    }
}

/// Neither the chord nor a ray that drops its first crossing can distinguish
/// the two sides here. The bore uses the opposite orientation to the wall.
#[test]
fn robust_reads_curved_walls_inside_the_ray_origin_cutoff() {
    let mut topo = Topology::new();
    let cylinder = make_cylinder(&mut topo, 10.0, 10.0).unwrap();
    let tool = make_cylinder(&mut topo, 5.0, 10.0).unwrap();
    let tube = boolean(&mut topo, BooleanOp::Cut, cylinder, tool).unwrap();
    let sphere = make_sphere(&mut topo, 10.0, 24).unwrap();
    let cone = make_cone(&mut topo, 10.0, 5.0, 10.0).unwrap();
    let torus = make_torus(&mut topo, 12.0, 5.0, 24).unwrap();
    // A horizontal section of each solid, away from rims and poles.
    for (solid, radius, z, outward) in [
        (tube, 10.0, 3.0, 1.0),
        (tube, 5.0, 3.0, -1.0),
        (sphere, 8.0, 6.0, 1.0),
        (cone, 8.0, 4.0, 1.0),
        (torus, 16.0, 3.0, 1.0),
        (torus, 8.0, 3.0, -1.0),
    ] {
        for i in 0..12 {
            let deg = 0.02_f64.to_degrees() + 30.0 * f64::from(i);
            for (delta, expected) in [
                (-4e-13, PointClassification::Inside),
                (4e-13, PointClassification::Outside),
                (-1.5e-12, PointClassification::Inside),
                (1.5e-12, PointClassification::Outside),
                (0.0, PointClassification::OnBoundary),
            ] {
                let p = polar(radius + outward * delta, deg, z);
                let actual = classify_point_robust(&topo, solid, p, DEFLECTION, 1e-13).unwrap();
                assert_eq!(
                    actual, expected,
                    "{solid:?}, radius {radius}, angle {deg}, offset {delta}"
                );
            }
        }
    }
}

/// A point on the extension of the box top is still beside the boss wall.
#[test]
fn robust_ignores_a_plane_outside_its_trim_at_the_boss_rim() {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 30.0, 18.0, TOP).unwrap();
    let boss = make_cylinder(&mut topo, BOSS, 40.0).unwrap();
    let solid = boolean(&mut topo, BooleanOp::Fuse, block, boss).unwrap();
    for z in [TOP, TOP - 3e-12, TOP + 3e-12] {
        for dr in [-1.5e-12, 1.5e-12, -4e-13, 4e-13] {
            let p = polar(BOSS + dr, (-0.08_f64).to_degrees(), z);
            let expected = if dr < 0.0 {
                PointClassification::Inside
            } else {
                PointClassification::Outside
            };
            assert_eq!(
                classify_point_robust(&topo, solid, p, DEFLECTION, 1e-13).unwrap(),
                expected,
                "{p:?}"
            );
        }
    }
}

/// The two sides of a chord can disagree with the wall in either direction.
/// Near a rim the cap may also be within reach of the ray-origin cutoff.
#[test]
fn robust_reads_both_sides_of_the_outer_rim_and_the_bore() {
    let mut topo = Topology::new();
    let cylinder = make_cylinder(&mut topo, 10.0, 10.0).unwrap();
    let tool = make_cylinder(&mut topo, 5.0, 10.0).unwrap();
    let tube = boolean(&mut topo, BooleanOp::Cut, cylinder, tool).unwrap();
    for (solid, radius, outward) in [(cylinder, 10.0, 1.0), (tube, 5.0, -1.0)] {
        for cap in [1.5e-12, 4e-13, 3e-12, -1.5e-12, -4e-13] {
            for z in [cap, 10.0 - cap] {
                for dr in [
                    -1.5e-12, 1.5e-12, -4e-13, 4e-13, -3e-12, 3e-12, -0.001, 0.001,
                ] {
                    let p = polar(radius + dr, 0.02_f64.to_degrees(), z);
                    let expected = if cap > 0.0 && dr * outward < 0.0 {
                        PointClassification::Inside
                    } else {
                        PointClassification::Outside
                    };
                    assert_eq!(
                        classify_point_robust(&topo, solid, p, DEFLECTION, 1e-13).unwrap(),
                        expected,
                        "{solid:?} {p:?}"
                    );
                }
            }
        }
    }
}

/// The ray used for planar trim membership is aligned with the endpoint
/// of the box top's circular cutout. Its uncertainty must not mask the
/// boss wall on the opposite side of the axis.
#[test]
fn robust_excludes_a_remote_plane_with_an_unresolved_arc_endpoint() {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 30.0, 18.0, TOP).unwrap();
    let boss = make_cylinder(&mut topo, BOSS, 40.0).unwrap();
    let solid = boolean(&mut topo, BooleanOp::Fuse, block, boss).unwrap();
    for dz in [1.5e-12, 3e-12, 0.0, 4e-13, -3e-12, -1.5e-12, -4e-13] {
        for dr in [
            -0.001, 0.001, -1.5e-12, 1.5e-12, -4e-13, 4e-13, -3e-12, 3e-12,
        ] {
            for x in [0.0, 1e-14, -1e-14, 1e-9, -1e-9] {
                let p = Point3::new(x, -(BOSS + dr), TOP + dz);
                let expected = if dr < 0.0 {
                    PointClassification::Inside
                } else {
                    PointClassification::Outside
                };
                assert_eq!(
                    classify_point_robust(&topo, solid, p, DEFLECTION, 1e-13).unwrap(),
                    expected,
                    "{p:?}"
                );
            }
        }
    }
}

/// The same endpoint ambiguity directly over the top must not discard
/// the face. A ray alone can miss the exit immediately above the point.
#[test]
fn robust_keeps_a_nearby_plane_with_an_unresolved_arc_endpoint() {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 30.0, 18.0, TOP).unwrap();
    transform_solid(&mut topo, block, &Mat4::translation(0.0, 6.0, 0.0)).unwrap();
    let boss = make_cylinder(&mut topo, BOSS, 40.0).unwrap();
    let solid = boolean(&mut topo, BooleanOp::Fuse, block, boss).unwrap();
    // The arc ends where the cylinder meets the translated front at y=6.
    let x = (BOSS * BOSS - 36.0).sqrt();
    for (dz, expected) in [
        (-4e-13, PointClassification::Inside),
        (0.0, PointClassification::OnBoundary),
        (4e-13, PointClassification::Outside),
    ] {
        let p = Point3::new(x, 15.0, TOP + dz);
        assert_eq!(
            classify_point_robust(&topo, solid, p, DEFLECTION, 1e-13).unwrap(),
            expected,
            "{p:?}"
        );
    }
}
