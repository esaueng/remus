//! #2292. Rebuilt faces can all wind correctly after opposite sides cross.
//! Exercise the native default directly, without the operations preflight.
#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_offset::{
    OffsetError, OffsetOptions, RefusalKind, offset_solid, offset_solid_with_face_map,
};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cone, make_cylinder};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::{Topology, solid::SolidId};

fn placements() -> impl Iterator<Item = (f64, Mat4)> {
    [1e-3, 1e-2, 1.0, 1e3].into_iter().flat_map(|s| {
        let moved = Mat4::translation(300.0 * s, 100.0 * s, -400.0 * s);
        [
            (s, Mat4::identity()),
            (s, moved * Mat4::rotation_x(0.7) * Mat4::rotation_z(-1.1)),
        ]
    })
}

/// Both routes must refuse before allocating even a retired handle, without
/// changing any source geometry, liveness, attributes or journal state.
fn refuse(topo: &mut Topology, solid: SolidId, d: f64, slab: bool) {
    let before = format!("{:?}", topo.to_image());
    for mapped in [false, true] {
        let options = OffsetOptions::default();
        let result = if mapped {
            offset_solid_with_face_map(topo, solid, d, options).map(|r| r.solid)
        } else {
            offset_solid(topo, solid, d, options)
        };
        let err = result.expect_err("inward collapse must refuse");
        let typed = if slab {
            matches!(err, OffsetError::CollapsedSolid)
        } else {
            matches!(err, OffsetError::TopologyChange { edge: Some(_), .. })
        };
        assert!(typed, "d={d}, mapped={mapped}: {err:?}");
        assert_eq!(err.refusal_kind(), RefusalKind::Limit);
        assert_eq!(format!("{:?}", topo.to_image()), before);
    }
}

fn check_material(
    topo: &Topology,
    result: SolidId,
    scale: f64,
    placement: Mat4,
    volume: f64,
    inside: [f64; 3],
    outside: &[[f64; 3]],
) {
    let report = validate_solid(topo, result).unwrap();
    assert!(report.is_valid(), "{report:?}");
    let expected = volume * scale.powi(3);
    let got = solid_volume(topo, result, 1e-5 * scale).unwrap();
    assert!(
        (got - expected).abs() < 1e-8 * expected,
        "{got} vs {expected}"
    );
    let mesh = tessellate_solid(topo, result, 1e-3 * scale).unwrap();
    assert!(!mesh.indices.is_empty());
    assert_eq!(boundary_edge_count(&mesh), 0);
    assert_eq!(non_manifold_edge_count(&mesh), 0);

    let probe = |[x, y, z]: [f64; 3]| {
        let p = placement.mul_point(Point3::new(x * scale, y * scale, z * scale));
        classify_point(topo, result, p, &ClassifyOptions::default()).unwrap()
    };
    assert_eq!(probe(inside), PointClassification::Inside);
    for &p in outside {
        assert_eq!(probe(p), PointClassification::Outside, "{p:?} at {scale}");
    }
}

#[test]
fn caps_must_stay_in_order() {
    for (s, placement) in placements() {
        for (bottom, top, height, past) in [
            (10.0_f64, 10.0_f64, 10.0, &[5.5, 6.0, 9.0][..]),
            (5.0, 3.0, 2.0, &[1.5][..]),
        ] {
            let mut topo = Topology::new();
            let solid = if (bottom - top).abs() < f64::EPSILON {
                make_cylinder(&mut topo, bottom * s, height * s).unwrap()
            } else {
                make_cone(&mut topo, bottom * s, top * s, height * s).unwrap()
            };
            transform_solid(&mut topo, solid, &placement).unwrap();
            let mid = height / 2.0;
            refuse(&mut topo, solid, -mid * s, true);
            for &d in past {
                refuse(&mut topo, solid, -d * s, true);
            }
            // The wall contracts by d / cos(angle) at a fixed height.
            // The two caps cut it at mid ± 0.01.
            let d = mid - 0.01;
            let result = offset_solid(&mut topo, solid, -d * s, OffsetOptions::default()).unwrap();
            let slope = (bottom - top) / height;
            let r = bottom.midpoint(top) - d * slope.hypot(1.0);
            let (a, b) = (r + 0.01 * slope, r - 0.01 * slope);
            let volume = PI * 0.02 * (a * a + a * b + b * b) / 3.0;
            check_material(
                &topo,
                result,
                s,
                placement,
                volume,
                [r - 0.02, 0.0, mid],
                &[
                    [r + 0.02, 0.0, mid],
                    [0.0, 0.0, mid - 0.02],
                    [0.0, 0.0, mid + 0.02],
                ],
            );
        }
    }
}

#[test]
fn boxes_can_collapse_along_one_two_or_three_axes() {
    for (s, placement) in placements() {
        for (y, z) in [(3.0, 3.0), (1.0, 3.0), (1.0, 1.0)] {
            let mut topo = Topology::new();
            let solid = make_box(&mut topo, s, y * s, z * s).unwrap();
            transform_solid(&mut topo, solid, &placement).unwrap();
            for d in [0.5, 0.51, 0.9] {
                refuse(&mut topo, solid, -d * s, true);
            }
            let result =
                offset_solid(&mut topo, solid, -0.49 * s, OffsetOptions::default()).unwrap();
            check_material(
                &topo,
                result,
                s,
                placement,
                0.02 * (y - 0.98) * (z - 0.98),
                [0.5, y / 2.0, z / 2.0],
                &[[0.48, y / 2.0, z / 2.0], [0.52, y / 2.0, z / 2.0]],
            );
        }
    }
}

/// A source-relative allowance of 1e-12 would refuse this 2^-15 slab,
/// even though its thickness exceeds 300 linear tolerances (#2291).
#[test]
fn a_large_box_can_leave_a_thin_slab_with_detection_off() {
    let mut topo = Topology::new();
    let width = 2f64.powi(26);
    let side = width + 1.0;
    let solid = make_box(&mut topo, width, side, side).unwrap();
    let placement = Mat4::translation(-width / 2.0, -side / 2.0, -side / 2.0);
    transform_solid(&mut topo, solid, &placement).unwrap();
    let thin = 2f64.powi(-15);
    let result = offset_solid(
        &mut topo,
        solid,
        (thin - width) / 2.0,
        OffsetOptions::default(),
    )
    .unwrap();
    let wide = 1.0 + thin;
    let bounds = remus_operations::measure::solid_bounding_box(&topo, result).unwrap();
    let span = bounds.max - bounds.min;
    assert!((span - Vec3::new(thin, wide, wide)).length() < 1e-9);
    check_material(
        &topo,
        result,
        1.0,
        Mat4::identity(),
        thin * wide * wide,
        [0.0, 0.0, 0.0],
        &[[-thin, 0.0, 0.0], [thin, 0.0, 0.0]],
    );
}

fn prism(topo: &mut Topology, scale: f64, profile: &[[f64; 2]]) -> SolidId {
    let points: Vec<_> = profile
        .iter()
        .map(|p| Point3::new(p[0] * scale, p[1] * scale, 0.0))
        .collect();
    let face =
        remus_topology::builder::make_planar_face(topo, &points, 1e-7 * scale.min(1.0)).unwrap();
    remus_operations::extrude::extrude(topo, face, Vec3::new(0.0, 0.0, 1.0), 3.0 * scale).unwrap()
}

#[test]
fn triangular_prism_empties_before_its_slab_closes() {
    for (s, placement) in placements() {
        let mut topo = Topology::new();
        let r = 3f64.sqrt() / 6.0;
        let solid = prism(&mut topo, s, &[[0.0, 0.0], [1.0, 0.0], [0.5, 3.0 * r]]);
        transform_solid(&mut topo, solid, &placement).unwrap();
        for d in [r, 0.3, 0.4] {
            refuse(&mut topo, solid, -d * s, false);
        }
        let d = r - 0.01;
        let result = offset_solid(&mut topo, solid, -d * s, OffsetOptions::default()).unwrap();
        // A similar triangle with inradius 0.01.
        check_material(
            &topo,
            result,
            s,
            placement,
            3.0 * 3f64.sqrt() * 0.01_f64.powi(2) * (3.0 - 2.0 * d),
            [0.5, r, 1.5],
            &[[0.5, r - 0.02, 1.5], [0.5, r + 0.03, 1.5]],
        );
    }
}

#[test]
fn a_vanishing_chamfer_changes_topology_without_emptying_the_body() {
    for (s, placement) in placements() {
        let mut topo = Topology::new();
        let solid = prism(
            &mut topo,
            s,
            &[[0.0, 0.0], [3.0, 0.0], [3.0, 2.75], [2.75, 3.0], [0.0, 3.0]],
        );
        transform_solid(&mut topo, solid, &placement).unwrap();
        // x+y = 5.75 - sqrt(2)*d reaches x=y=3-d.
        for d in [0.25 / (2.0 - 2f64.sqrt()), 0.45, 0.6] {
            refuse(&mut topo, solid, -d * s, false);
        }
    }
}
