//! Remus #2158: an oversize coaxial cutter clears the boss and notches the block.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::{tessellate_solid, welded_mesh_quality};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;

#[test]
fn oversize_cutter_removes_the_boss_and_cuts_a_half_disc() {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 20.0, 20.0, 8.0).unwrap();
    let boss = make_cylinder(&mut topo, 5.0, 8.0).unwrap();
    transform_solid(&mut topo, boss, &Mat4::translation(20.0, 10.0, 0.0)).unwrap();
    let lug = boolean(&mut topo, BooleanOp::Fuse, block, boss).unwrap();
    let radius = 5.001;
    let tool = make_cylinder(&mut topo, radius, 10.0).unwrap();
    transform_solid(&mut topo, tool, &Mat4::translation(20.0, 10.0, -1.0)).unwrap();

    let notched = boolean(&mut topo, BooleanOp::Cut, lug, tool).unwrap();
    let validation = remus_operations::validate::validate_solid(&topo, notched).unwrap();
    assert!(validation.is_valid(), "{validation:?}");
    let faces = solid_faces(&topo, notched).unwrap();
    assert_eq!(faces.len(), 8);
    let cylindrical = faces.iter().filter(|&&face| {
        matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(c) if (c.radius() - radius).abs() < 1e-12)
    });
    assert_eq!(cylindrical.count(), 1);

    let expected = 20.0 * 20.0 * 8.0 - 4.0 * std::f64::consts::PI * radius * radius;
    let volume = solid_volume(&topo, notched, 0.0005).unwrap();
    assert!((volume - expected).abs() < 0.001, "{volume} vs {expected}");
    let mesh = tessellate_solid(&topo, notched, 0.0005).unwrap();
    assert!(welded_mesh_quality(&mesh).is_watertight());

    for ([x, y, z], expected) in [
        ([17.0, 10.0, 4.0], PointClassification::Outside),
        ([22.0, 10.0, 4.0], PointClassification::Outside),
        ([15.01, 10.0, 4.0], PointClassification::Outside),
        ([14.99, 10.0, 4.0], PointClassification::Inside),
        ([19.0, 4.0, 4.0], PointClassification::Inside),
        ([19.0, 16.0, 4.0], PointClassification::Inside),
    ] {
        assert_eq!(
            classify_point(
                &topo,
                notched,
                Point3::new(x, y, z),
                &ClassifyOptions::default()
            )
            .unwrap(),
            expected,
            "({x}, {y}, {z})",
        );
    }
}
