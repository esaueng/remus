//! A sphere cut out of a block opens through the front wall. A second,
//! oblique plane cuts a circle entirely in the upper patch of the cavity.
//! The lower patch used to receive that same circle as a hole.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::TAU;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::primitives::{make_box, make_sphere};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

/// One complete circle is shared by the plane and the cavity, with
/// opposite traversal. Its position and radius follow from the plane
/// offset and the radius of the removed ball.
fn assert_section(topo: &Topology, solid: SolidId, centre: Point3, radius: f64) {
    let mut uses = vec![];
    for id in solid_faces(topo, solid).unwrap() {
        let face = topo.face(id).unwrap();
        for wire in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
            for oe in topo.wire(*wire).unwrap().edges() {
                let edge = topo.edge(oe.edge()).unwrap();
                let EdgeCurve::Circle(circle) = edge.curve() else {
                    continue;
                };
                if (circle.center() - centre).length() > 1e-9 {
                    continue;
                }
                assert!((circle.radius() - radius).abs() < 1e-9);
                let (start, end) = edge.strict_domain().unwrap();
                assert!(((end - start).abs() - TAU).abs() < 1e-10);
                let cavity = matches!(face.surface(), FaceSurface::Sphere(_)) && face.is_reversed();
                assert!(cavity || matches!(face.surface(), FaceSurface::Plane { .. }));
                uses.push((oe.edge(), cavity, oe.is_forward() != face.is_reversed()));
            }
        }
    }
    assert_eq!(uses.len(), 2);
    assert_eq!(uses[0].0, uses[1].0);
    assert_ne!(uses[0].1, uses[1].1);
    assert_ne!(uses[0].2, uses[1].2);
}

#[test]
fn the_oblique_section_belongs_to_one_cavity_patch() {
    for (angle, offset, y) in [
        (0.4_f64, 0.8_f64, 1.9),
        (0.399, 0.8, 1.9),
        (0.401, 0.8, 1.9),
        (0.4, 1.5, 1.75),
    ] {
        let mut topo = Topology::new();
        let stock = make_box(&mut topo, 20., 20., 20.).unwrap();
        let ball = make_sphere(&mut topo, 2., 32).unwrap();
        let centre = Point3::new(10., y, 10.);
        transform_solid(&mut topo, ball, &Mat4::translation(10., y, 10.)).unwrap();
        let blank = boolean(&mut topo, BooleanOp::Cut, stock, ball).unwrap();
        let tool = make_box(&mut topo, 60., 60., 60.).unwrap();
        let (s, c) = angle.sin_cos();
        let n = Vec3::new(0., s, c);
        let placement = Mat4([
            [1., 0., 0., -20.],
            [0., c, s, y + offset * s - 30. * c],
            [0., -s, c, 10. + offset * c + 30. * s],
            [0., 0., 0., 1.],
        ]);
        transform_solid(&mut topo, tool, &placement).unwrap();
        let radius = (4. - offset * offset).sqrt();
        assert!(offset * c > radius * s && y + offset * s > radius * c);
        for (op, a, b) in [
            (BooleanOp::Fuse, blank, tool),
            (BooleanOp::Fuse, tool, blank),
            (BooleanOp::Cut, blank, tool),
        ] {
            let result = boolean(&mut topo, op, a, b).unwrap();
            let report = validate_solid(&topo, result).unwrap();
            assert!(report.is_valid(), "{angle} {op:?}: {:?}", report.issues);
            assert_section(&topo, result, centre + n * offset, radius);
            // The first two probes are in the removed ball, on opposite
            // sides of the new plane. The others lie in the remaining
            // stock and above the stock inside the tool, respectively.
            for (point, inside) in [
                (centre, false),
                (centre + n * offset.midpoint(2.), op == BooleanOp::Fuse),
                (centre + Vec3::new(3., 0., 0.), true),
                (centre + n * 15., op == BooleanOp::Fuse),
            ] {
                let got =
                    classify_point(&topo, result, point, &ClassifyOptions::default()).unwrap();
                let want = if inside {
                    PointClassification::Inside
                } else {
                    PointClassification::Outside
                };
                assert_eq!(got, want, "{angle} {op:?} {point:?}");
            }
        }
    }
}

/// One wall opening is wholly on a single hemisphere. The new section
/// lies on the opposite one. Neither circle may be repeated as a hole.
#[test]
fn turned_cavity_with_an_opening_clear_of_the_equator() {
    let frame = Mat4::rotation_x(-1.892_732_866_348_732_6)
        * Mat4::rotation_z(2.596_686_611_866_652_5)
        * Mat4::rotation_y(-0.293_232_066_140_176_5);
    cavity_section(
        1.165_392_266_110_188_3,
        frame,
        1.517_969_109_741_545_5,
        2.382_512_661_202_075_5,
        1.123_941_978_201_775_7,
        8,
    );
}

/// An extra copy of this circle on the opposite hemisphere used to
/// pass validation. Check the actual two uses as well as the material.
#[test]
fn a_validated_cavity_must_not_repeat_the_circle_across_the_equator() {
    let frame = Mat4::rotation_x(-1.803_634_462_250_453_2)
        * Mat4::rotation_z(4.697_568_181_427_521)
        * Mat4::rotation_y(0.119_378_007_743_139_95);
    cavity_section(
        0.744_833_050_766_070_9,
        frame,
        1.305_212_977_163_712,
        3.832_424_947_073_274_5,
        1.463_049_919_155_338_3,
        8,
    );
}

/// The sign of a sampled longitude integral changes as the circle
/// passes the pole. The orientation of the stored circle must not.
#[test]
fn cavity_hole_near_the_pole() {
    let h = 1.8624_f64;
    for delta in [-0.003, 0., 0.003, 0.03] {
        cavity_section(
            0.8719,
            Mat4::identity(),
            (h / 2.).acos() + delta,
            2.0467,
            h,
            32,
        );
    }
}

fn cavity_section(y: f64, frame: Mat4, theta: f64, phi: f64, h: f64, segments: usize) {
    let mut topo = Topology::new();
    let stock = make_box(&mut topo, 20., 20., 20.).unwrap();
    let ball = make_sphere(&mut topo, 2., segments).unwrap();
    let translation = Mat4::translation(10., y, 10.);
    transform_solid(&mut topo, ball, &(translation * frame)).unwrap();
    let blank = boolean(&mut topo, BooleanOp::Cut, stock, ball).unwrap();
    assert!(validate_solid(&topo, blank).unwrap().is_valid());
    let tool = make_box(&mut topo, 80., 80., 80.).unwrap();
    let rot = Mat4::rotation_z(phi) * Mat4::rotation_x(theta);
    transform_solid(
        &mut topo,
        tool,
        &(translation * rot * Mat4::translation(-40., -40., h)),
    )
    .unwrap();
    let centre = Point3::new(10., y, 10.);
    let n = rot.mul_point(Point3::new(0., 0., 1.)) - Point3::new(0., 0., 0.);
    let radius = (4. - h * h).sqrt();
    for (op, a, b) in [
        (BooleanOp::Fuse, blank, tool),
        (BooleanOp::Fuse, tool, blank),
        (BooleanOp::Cut, blank, tool),
        (BooleanOp::Intersect, blank, tool),
        (BooleanOp::Intersect, tool, blank),
    ] {
        let out = boolean(&mut topo, op, a, b).unwrap();
        let report = validate_solid(&topo, out).unwrap();
        assert!(report.is_valid(), "{theta} {op:?} {:?}", report.issues);
        assert_section(&topo, out, centre + n * h, radius);
        for d in [0., h.midpoint(2.), 2.2] {
            let point = centre + n * d;
            let stock_contains = d > 2.;
            let tool_contains = d > h;
            let inside = match op {
                BooleanOp::Fuse => stock_contains || tool_contains,
                BooleanOp::Cut => stock_contains && !tool_contains,
                BooleanOp::Intersect => stock_contains && tool_contains,
            };
            let expected = if inside {
                PointClassification::Inside
            } else {
                PointClassification::Outside
            };
            let actual = classify_point(&topo, out, point, &ClassifyOptions::default()).unwrap();
            assert_eq!(actual, expected, "{theta} {op:?} {point:?}");
        }
    }
}
