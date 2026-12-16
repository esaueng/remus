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
use remus_operations::primitives::{make_box, make_cylinder};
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
