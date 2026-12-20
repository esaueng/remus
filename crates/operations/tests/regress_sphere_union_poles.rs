//! A long equator arc and a short section must still bound a pole.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::collections::BTreeMap;
use std::f64::consts::{PI, TAU};

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{
    BooleanOp, BooleanQuality, boolean_with_context, boolean_with_entity_evolution,
};
use remus_operations::measure::{solid_bounding_box, solid_surface_area, solid_volume};
use remus_operations::primitives::make_sphere;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

fn check_section(topo: &Topology, result: SolidId, a: Point3, b: Point3) {
    let mut uses = BTreeMap::new();
    for fid in solid_faces(topo, result).unwrap() {
        let face = topo.face(fid).unwrap();
        let FaceSurface::Sphere(s) = face.surface() else {
            panic!("expected a spherical patch");
        };
        assert!(!face.is_reversed());
        assert!(face.inner_wires().is_empty());
        let wire = topo.wire(face.outer_wire()).unwrap();
        remus_topology::validation::validate_wire_closed(wire, topo).unwrap();
        for oe in wire.edges() {
            uses.entry(oe.edge())
                .or_insert_with(Vec::new)
                .push((oe.is_forward(), s.center()));
        }
    }
    let mut turn = 0.0;
    for (id, pair) in uses {
        assert_eq!(pair.len(), 2);
        assert_ne!(pair[0].0, pair[1].0);
        if pair[0].1 == pair[1].1 {
            continue;
        }
        let e = topo.edge(id).unwrap();
        let EdgeCurve::Circle(c) = e.curve() else {
            panic!("non-circular section");
        };
        let (lo, hi) = e.strict_domain().unwrap();
        // Along a union seam the directed circle normal points toward
        // the sphere that owns the retained patch, away from its neighbour.
        let increasing = pair[0].0 == (hi > lo);
        let normal = if increasing { c.normal() } else { -c.normal() };
        assert!(normal.dot(pair[0].1 - pair[1].1) > 0.0);
        turn += (hi - lo).abs();
        for t in [lo, f64::midpoint(lo, hi), hi] {
            let p = c.evaluate(t);
            assert!(((p - a).length() - 2.0).abs() < 1e-10);
            assert!(((p - b).length() - 3.0).abs() < 1e-10);
        }
    }
    assert!((turn - TAU).abs() < 1e-10);
}

#[test]
fn union_keeps_poles_and_shares_a_complete_oriented_section() {
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for d in [4.999_998_f64, 4.9, 1.000_002, 1.01] {
        // Lens volume and exposed spherical cap areas for radii 2 and 3.
        let lens = PI * (5.0 - d).powi(2) * (d * d + 10.0 * d - 3.0) / (12.0 * d);
        let volume = 4.0 * PI * 35.0 / 3.0 - lens;
        let x = (d * d - 5.0) / (2.0 * d);
        let area = TAU * (2.0 * (2.0 + x) + 3.0 * (3.0 + d - x));
        for placement in [
            Mat4::identity(),
            Mat4::translation(11.0, -5.0, 9.0) * Mat4::rotation_y(0.52) * Mat4::rotation_z(0.31),
        ] {
            let mut topo = Topology::new();
            let a = make_sphere(&mut topo, 2.0, 16).unwrap();
            let b = make_sphere(&mut topo, 3.0, 16).unwrap();
            transform_solid(&mut topo, a, &placement).unwrap();
            transform_solid(&mut topo, b, &(placement * Mat4::translation(d, 0.0, 0.0))).unwrap();
            let point = |x, y, z| placement.mul_point(Point3::new(x, y, z));
            let ca = point(0.0, 0.0, 0.0);
            let cb = point(d, 0.0, 0.0);
            for (a, b) in [(a, b), (b, a)] {
                let out = boolean_with_context(&mut topo, BooleanOp::Fuse, a, b, &context).unwrap();
                assert_eq!(out.quality, BooleanQuality::Exact);
                let id = out.solid;
                assert!(
                    remus_operations::validate::validate_solid(&topo, id)
                        .unwrap()
                        .is_valid()
                );
                check_section(&topo, id, ca, cb);
                let bounds = solid_bounding_box(&topo, id).unwrap().expanded(1e-10);
                for (center, r) in [(ca, 2.0), (cb, 3.0)] {
                    for sign in [-1.0, 1.0] {
                        let p = center + Vec3::new(sign * r, sign * r, sign * r);
                        assert!(bounds.contains_point(p));
                    }
                }
                let v = solid_volume(&topo, id, 0.01).unwrap();
                let ar = solid_surface_area(&topo, id, 0.01).unwrap();
                assert!((v - volume).abs() < 1e-8, "d={d}: {v} vs {volume}");
                assert!((ar - area).abs() < 1e-8, "d={d}: {ar} vs {area}");
                let opts = ClassifyOptions {
                    tolerance: context.tolerance.linear,
                    ..Default::default()
                };
                for (p, inside) in [
                    (point(-2.0 + (d - 1.0) * 0.5, 0.0, 0.0), true),
                    (point(d, 0.0, 2.9), true),
                    (point(d, 0.0, -2.9), true),
                    (point(x, 0.0, 0.0), true),
                    (point(x, 0.0, (4.0 - x * x).sqrt() * 1.2), false),
                    (point(-2.01, 0.0, 0.0), false),
                ] {
                    let expected = if inside {
                        PointClassification::Inside
                    } else {
                        PointClassification::Outside
                    };
                    assert_eq!(
                        classify_point(&topo, id, p, &opts).unwrap(),
                        expected,
                        "d={d}, p={p:?}"
                    );
                }
            }
        }
    }
}

#[test]
fn complementary_lens_stays_local_and_union_retains_source_hemispheres() {
    let mut topo = Topology::new();
    let a = make_sphere(&mut topo, 2.0, 16).unwrap();
    let b = make_sphere(&mut topo, 3.0, 16).unwrap();
    transform_solid(&mut topo, b, &Mat4::translation(4.999_998, 0.0, 0.0)).unwrap();
    // The same section on the lens bounds two small caps, neither with
    // a pole. Including either whole sphere here would hide a lost trim.
    let lens = remus_operations::boolean::boolean(&mut topo, BooleanOp::Intersect, a, b).unwrap();
    let bounds = solid_bounding_box(&topo, lens).unwrap();
    assert!(bounds.min.x() > 1.99 && bounds.max.x() < 2.01);
    assert!(bounds.min.z() > -0.003 && bounds.max.z() < 0.003);

    let (result, evolution) =
        boolean_with_entity_evolution(&mut topo, BooleanOp::Fuse, a, b).unwrap();
    let faces = solid_faces(&topo, result).unwrap();
    for src in [a, b]
        .into_iter()
        .flat_map(|s| solid_faces(&topo, s).unwrap())
    {
        assert!(
            evolution
                .faces
                .iter()
                .any(|&(out, input)| input == Some(src.index())
                    && faces.iter().any(|f| f.index() == out))
        );
    }
}
