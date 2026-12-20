//! Circular cuts through a chart pole, of a ball or of a ball-shaped cavity,
//! or across the two hemispheres of a ball.
#![allow(clippy::unwrap_used)]

use std::f64::consts::{FRAC_PI_4, PI};

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::{
    context::{FallbackPolicy, OperationContext},
    mat::Mat4,
    vec::Point3,
};
use remus_operations::{
    boolean::{BooleanOp, BooleanQuality, boolean_with_context},
    measure::mass_properties,
    primitives::{make_box, make_cylinder, make_sphere},
    transform::transform_solid,
    validate::validate_solid,
};
use remus_topology::{
    Topology,
    edge::EdgeCurve,
    explorer::solid_faces,
    face::{Face, FaceSurface},
    solid::SolidId,
};

fn exact(topo: &mut Topology, op: BooleanOp, a: SolidId, b: SolidId) -> SolidId {
    let result = boolean_with_context(
        topo,
        op,
        a,
        b,
        &OperationContext::new().with_fallback(FallbackPolicy::ExactOnly),
    )
    .unwrap();
    assert!(matches!(result.quality, BooleanQuality::Exact));
    let report = validate_solid(topo, result.solid).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    result.solid
}

fn check_material(topo: &Topology, solid: SolidId, probes: &[(Point3, PointClassification)]) {
    for &(point, expected) in probes {
        assert_eq!(
            classify_point(topo, solid, point, &ClassifyOptions::default()).unwrap(),
            expected,
            "at {point:?}"
        );
    }
}

#[test]
fn circular_rim_through_either_pole_opposes_the_cut_plane() {
    // The rim passes through the pole and just touches the equator at 45
    // degrees. At the shallower tilt it stays inside one hemisphere.
    let place = Mat4::translation(3.0, -2.0, 5.0) * Mat4::rotation_x(0.43) * Mat4::rotation_y(0.23);
    for tilt in [FRAC_PI_4, 0.8_f64.acos()] {
        let height = 5.0 * tilt.cos();
        for theta in [tilt, PI - tilt] {
            let mut topo = Topology::new();
            let ball = make_sphere(&mut topo, 5.0, 16).unwrap();
            let tool = make_box(&mut topo, 12.0, 12.0, 2.0).unwrap();
            transform_solid(
                &mut topo,
                ball,
                &(place * Mat4::rotation_y(theta) * Mat4::rotation_z(0.7)),
            )
            .unwrap();
            transform_solid(
                &mut topo,
                tool,
                &(place * Mat4::translation(-6.0, -6.0, height)),
            )
            .unwrap();
            let body = exact(&mut topo, BooleanOp::Cut, ball, tool);
            // The complete circular trim is shared with the planar disc.
            let holes: Vec<_> = solid_faces(&topo, body)
                .unwrap()
                .into_iter()
                .map(|id| topo.face(id).unwrap())
                .filter(|face| matches!(face.surface(), FaceSurface::Sphere(_)))
                .flat_map(Face::inner_wires)
                .collect();
            assert_eq!(holes.len(), 1);
            let rim = topo.wire(*holes[0]).unwrap().edges();
            assert_eq!(rim.len(), 1);
            let edge = topo.edge(rim[0].edge()).unwrap();
            let EdgeCurve::Circle(circle) = edge.curve() else {
                unreachable!("expected a circular rim")
            };
            let center = place.mul_point(Point3::new(0.0, 0.0, height));
            assert!((circle.center() - center).length() < 1e-7);
            assert!((circle.radius() - 5.0 * tilt.sin()).abs() < 1e-7);
            let (start, end) = edge.strict_domain().unwrap();
            assert!(((end - start).abs() - std::f64::consts::TAU).abs() < 1e-12);
            let cap = 5.0 - height;
            let expected = PI / 3.0 * (4.0 * 5.0_f64.powi(3) - cap * cap * (15.0 - cap));
            let volume = mass_properties(&topo, body).unwrap().mass;
            assert!(
                (volume - expected).abs() < 1e-4 * expected,
                "{theta}: {volume} vs {expected}"
            );
            check_material(
                &topo,
                body,
                &[
                    (
                        place.mul_point(Point3::new(0.0, 0.0, height - 0.2)),
                        PointClassification::Inside,
                    ),
                    (
                        place.mul_point(Point3::new(0.0, 0.0, height + 0.2)),
                        PointClassification::Outside,
                    ),
                    (
                        place.mul_point(Point3::new(0.0, 0.0, -4.2)),
                        PointClassification::Inside,
                    ),
                ],
            );
        }
    }
}

#[test]
fn circular_rim_through_a_reversed_cavity_pole_keeps_one_edge_sense() {
    // A block less a ball keeps the ball's hemispheres as reversed cavity
    // faces: the boolean flips their flag and leaves their wires as stored.
    // A pocket whose floor crosses the cavity through the chart pole then
    // splits a reversed hemisphere along one complete small circle.
    let place = Mat4::translation(3.0, -2.0, 5.0) * Mat4::rotation_x(0.43) * Mat4::rotation_y(0.23);
    for tilt in [FRAC_PI_4, 0.8_f64.acos()] {
        let height = 5.0 * tilt.cos();
        for theta in [tilt, PI - tilt] {
            let mut topo = Topology::new();
            let ball = make_sphere(&mut topo, 5.0, 16).unwrap();
            let block = make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();
            let tool = make_box(&mut topo, 12.0, 12.0, 20.0).unwrap();
            transform_solid(
                &mut topo,
                ball,
                &(place * Mat4::rotation_y(theta) * Mat4::rotation_z(0.7)),
            )
            .unwrap();
            transform_solid(
                &mut topo,
                block,
                &(place * Mat4::translation(-10.0, -10.0, -10.0)),
            )
            .unwrap();
            transform_solid(
                &mut topo,
                tool,
                &(place * Mat4::translation(-6.0, -6.0, height)),
            )
            .unwrap();
            let cavity = exact(&mut topo, BooleanOp::Cut, block, ball);
            let body = exact(&mut topo, BooleanOp::Cut, cavity, tool);
            let mut holes = Vec::new();
            for id in solid_faces(&topo, body).unwrap() {
                let face = topo.face(id).unwrap();
                if matches!(face.surface(), FaceSurface::Sphere(_)) {
                    assert!(face.is_reversed(), "cavity faces face the ball centre");
                    holes.extend(face.inner_wires().iter().copied());
                }
            }
            assert_eq!(holes.len(), 1);
            let rim = topo.wire(holes[0]).unwrap().edges();
            assert_eq!(rim.len(), 1);
            let rim = rim[0].edge();
            assert!(matches!(
                topo.edge(rim).unwrap().curve(),
                EdgeCurve::Circle(_)
            ));
            // The validator reads a use's direction as its stored sense
            // composed with its face's flag. The reversed sphere remainder
            // and the reversed pocket floor must cross the rim opposite ways.
            let mut senses = Vec::new();
            for id in solid_faces(&topo, body).unwrap() {
                let face = topo.face(id).unwrap();
                for wire in
                    std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
                {
                    for oe in topo.wire(wire).unwrap().edges() {
                        if oe.edge() == rim {
                            senses.push(oe.is_forward() != face.is_reversed());
                        }
                    }
                }
            }
            assert_eq!(senses.len(), 2);
            assert_ne!(senses[0], senses[1]);
            let cap = 5.0 - height;
            let removed = 4.0 * PI / 3.0 * 125.0 + 144.0 * (10.0 - height)
                - PI / 3.0 * cap * cap * (15.0 - cap);
            let expected = 8000.0 - removed;
            let volume = mass_properties(&topo, body).unwrap().mass;
            assert!(
                (volume - expected).abs() < 1e-4 * expected,
                "{theta}: {volume} vs {expected}"
            );
            check_material(
                &topo,
                body,
                &[
                    (
                        place.mul_point(Point3::new(0.0, 0.0, height - 0.2)),
                        PointClassification::Outside,
                    ),
                    (
                        place.mul_point(Point3::new(0.0, 0.0, height + 0.2)),
                        PointClassification::Outside,
                    ),
                    (
                        place.mul_point(Point3::new(0.0, 0.0, -7.0)),
                        PointClassification::Inside,
                    ),
                    (
                        place.mul_point(Point3::new(8.0, 0.0, 8.0)),
                        PointClassification::Inside,
                    ),
                ],
            );
        }
    }
}

#[test]
fn oblique_centered_cylinder_keeps_both_sides_of_each_spherical_cap() {
    let (r, b) = (2.0_f64, 0.52_f64);
    // The intersection fills the cylinder up to |z| = h in its own frame,
    // then follows the ball. Each end crosses the equator in two points.
    let h = (r * r - b * b).sqrt();
    let expected = 4.0 * PI / 3.0 * (r.powi(3) - h.powi(3));
    for theta in [1.34, 1.8] {
        for swapped in [false, true] {
            let mut topo = Topology::new();
            let ball = make_sphere(&mut topo, r, 8).unwrap();
            let tool = make_cylinder(&mut topo, b, 4.0 * r).unwrap();
            let rotate = Mat4::rotation_x(theta);
            transform_solid(
                &mut topo,
                tool,
                &(rotate * Mat4::translation(0.0, 0.0, -2.0 * r)),
            )
            .unwrap();
            let (first, second) = if swapped { (tool, ball) } else { (ball, tool) };
            let body = exact(&mut topo, BooleanOp::Intersect, first, second);
            let volume = mass_properties(&topo, body).unwrap().mass;
            assert!(
                (volume - expected).abs() < 1e-6 * expected,
                "{theta}: {volume} vs {expected}"
            );
            let mut patches = 0;
            for id in solid_faces(&topo, body).unwrap() {
                let face = topo.face(id).unwrap();
                if matches!(face.surface(), FaceSurface::Sphere(_)) {
                    patches += 1;
                    for oe in topo.wire(face.outer_wire()).unwrap().edges() {
                        let edge = topo.edge(oe.edge()).unwrap();
                        let EdgeCurve::Circle(circle) = edge.curve() else {
                            unreachable!("expected a circular arc")
                        };
                        let (start, end) = edge.strict_domain().unwrap();
                        let p = circle.evaluate(f64::midpoint(start, end));
                        let q = rotate.inverse().unwrap().mul_point(p);
                        assert!(q.x().hypot(q.y()) <= b + 1e-7);
                    }
                }
            }
            assert_eq!(patches, 4);
            check_material(
                &topo,
                body,
                &[
                    (
                        rotate.mul_point(Point3::new(0.0, 0.0, 1.96)),
                        PointClassification::Inside,
                    ),
                    (
                        rotate.mul_point(Point3::new(0.0, 0.0, -1.96)),
                        PointClassification::Inside,
                    ),
                    (Point3::new(1.0, 0.0, 0.0), PointClassification::Outside),
                ],
            );
        }
    }
}
