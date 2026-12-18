//! Regression: a ball cut from a concentric ball (the hollow ball the AI CAD
//! demo's turned bowl, `turned-bowl-0`, starts from).
//!
//! The cut leaves the inner sphere as a cavity, and the result's outer
//! shell is the outer sphere's two hemispheres. The boolean's lenient
//! validation reads the outer shell and admitted a two-face shell only as a
//! curved face closed by a planar one (a spherical cap and its disc), so the
//! exact cut was refused. Two analytic faces closing on each other, edge for
//! edge in opposite senses, not folded back onto each other and not inside
//! out, now pass.
//!
//! Every result is held to its closed form (sphere volumes), validation, a
//! closed manifold mesh, the face census, the cavity shell and ray-cast
//! probes, at three scales and two placements, off-centre cavities included.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::mass_properties;
use remus_operations::primitives::make_sphere;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::solid::SolidId;

fn place(topo: &mut Topology, solid: SolidId, scale: f64, at: Vec3) {
    transform_solid(topo, solid, &Mat4::scale(scale, scale, scale)).unwrap();
    transform_solid(topo, solid, &Mat4::translation(at.x(), at.y(), at.z())).unwrap();
}

fn check(
    what: &str,
    topo: &Topology,
    body: SolidId,
    census: (usize, usize),
    cavities: usize,
    volume: f64,
    probes: &[(Point3, bool)],
) {
    let (mut planes, mut spheres) = (0, 0);
    for f in solid_faces(topo, body).unwrap() {
        match topo.face(f).unwrap().surface().type_tag() {
            "plane" => planes += 1,
            "sphere" => spheres += 1,
            other => panic!("{what}: unexpected {other} face"),
        }
    }
    assert_eq!((planes, spheres), census, "{what}: face census");
    assert_eq!(
        topo.solid(body).unwrap().inner_shells().len(),
        cavities,
        "{what}: cavity shells"
    );
    let report = validate_solid(topo, body).unwrap();
    assert!(report.is_valid(), "{what}: {:#?}", report.issues);
    let mesh = tessellate_solid(topo, body, 0.002 * volume.cbrt()).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "{what}: open mesh");
    assert_eq!(
        non_manifold_edge_count(&mesh),
        0,
        "{what}: non-manifold mesh"
    );
    let mass = mass_properties(topo, body).unwrap().mass;
    assert!(
        (mass - volume).abs() <= 1e-9 * volume,
        "{what}: volume {mass} vs {volume}"
    );
    for &(p, inside) in probes {
        let got = classify_point(topo, body, p, &ClassifyOptions::default()).unwrap();
        let want = if inside {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        };
        assert_eq!(got, want, "{what}: probe {p:?}");
    }
}

/// A ball of radius 50 hollowed by one of radius 47.
#[test]
fn hollow_ball() {
    for scale in [0.01, 1.0, 100.0] {
        for at in [Vec3::new(0.0, 0.0, 0.0), Vec3::new(700.0, -300.0, 45.0)] {
            let at = at * scale;
            let what = format!("hollow ball scale {scale} at {at:?}");
            let p = |x: f64, y: f64, z: f64| {
                Point3::new(
                    x.mul_add(scale, at.x()),
                    y.mul_add(scale, at.y()),
                    z.mul_add(scale, at.z()),
                )
            };
            for tool_first in [false, true] {
                let mut topo = Topology::new();
                let (outer, inner) = if tool_first {
                    let inner = make_sphere(&mut topo, 47.0, 16).unwrap();
                    (make_sphere(&mut topo, 50.0, 16).unwrap(), inner)
                } else {
                    let outer = make_sphere(&mut topo, 50.0, 16).unwrap();
                    (outer, make_sphere(&mut topo, 47.0, 16).unwrap())
                };
                place(&mut topo, outer, scale, at);
                place(&mut topo, inner, scale, at);
                let shell = boolean(&mut topo, BooleanOp::Cut, outer, inner)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                check(
                    &what,
                    &topo,
                    shell,
                    (0, 4),
                    1,
                    (4.0 / 3.0) * PI * (50f64.powi(3) - 47f64.powi(3)) * scale.powi(3),
                    &[
                        (p(48.5, 0.0, 0.0), true),
                        (p(0.0, 0.0, -48.5), true),
                        (p(0.0, 30.0, 38.0), true),
                        (p(0.0, 0.0, 0.0), false),
                        (p(0.0, 0.0, 45.0), false),
                        (p(0.0, 0.0, 51.0), false),
                    ],
                );
            }
        }
    }
}

/// An off-centre cavity: the inner sphere's hemispheres are no longer
/// concentric with the outer's, so its shell is closed by its own seam
/// alone.
#[test]
fn off_centre_cavity() {
    for (dx, dz) in [(5.0, 0.0), (0.0, -9.0), (3.0, 4.0)] {
        let what = format!("cavity moved ({dx}, 0, {dz})");
        let mut topo = Topology::new();
        let outer = make_sphere(&mut topo, 50.0, 16).unwrap();
        let inner = make_sphere(&mut topo, 40.0, 16).unwrap();
        transform_solid(&mut topo, inner, &Mat4::translation(dx, 0.0, dz)).unwrap();
        let shell = boolean(&mut topo, BooleanOp::Cut, outer, inner)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        check(
            &what,
            &topo,
            shell,
            (0, 4),
            1,
            (4.0 / 3.0) * PI * (50f64.powi(3) - 40f64.powi(3)),
            &[
                (Point3::new(dx, 0.0, dz), false),
                // Midway between the cavity and the outer sphere along +x.
                (
                    Point3::new(0.5 * (dx + 40.0 + dz.mul_add(-dz, 2500.0).sqrt()), 0.0, dz),
                    true,
                ),
                (Point3::new(-49.0, 0.0, 0.0), true),
                (Point3::new(0.0, 0.0, 51.0), false),
            ],
        );
    }
}
