//! The affine image of a unit ball has volume 4π|det A|/3 and central
//! second-moment matrix m A Aᵀ/5. The two polar caps have only their
//! shared equator as a trim, so a projected UV polygon loses both.
#![allow(clippy::unwrap_used, clippy::panic)]

use super::*;
use remus_check::classify::{ClassifyOptions, PointClassification, PreparedSolid, classify_point};
use remus_check::properties::face_integrator::integrate_face_area;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use std::f64::consts::PI;

#[test]
fn affine_sphere_caps() {
    for matrix in [
        Mat4::scale(2., 1.5, 1.),
        Mat4::scale(1., 1., 3.),
        Mat4::scale(1., 2., 1.5),
        Mat4([
            [-1.5, 0.6, -0.4, 13.],
            [0., 2., 0.7, -7.],
            [0., 0., 1., 2.],
            [0., 0., 0., 1.],
        ]),
    ] {
        let mut topo = Topology::new();
        let source = crate::primitives::make_sphere(&mut topo, 1., 32).unwrap();
        let (solid, _) = crate::copy::copy_and_transform_solid_detailed(
            &mut topo,
            source,
            &matrix,
            crate::transform::TransformPolicy::ExactOnly,
        )
        .unwrap();
        let center = matrix.mul_point(Point3::new(0., 0., 0.));
        let prepared = PreparedSolid::prepare(&topo, solid).unwrap();
        let options = ClassifyOptions::default();
        for (point, expected) in [
            (center, PointClassification::Inside),
            (
                matrix.mul_point(Point3::new(0.8, -0.1, 0.2)),
                PointClassification::Inside,
            ),
            (
                matrix.mul_point(Point3::new(0.8, -0.1, 0.9)),
                PointClassification::Outside,
            ),
        ] {
            assert_eq!(
                classify_point(&topo, solid, point, &options).unwrap(),
                expected
            );
            assert_eq!(prepared.classify_point(point, &options).unwrap(), expected);
        }
        let mass = 4. * PI;
        let props = mass_properties(&topo, solid).unwrap();
        assert!((props.mass - mass).abs() < 1e-9, "{matrix:?} {props:?}");
        assert!(
            (props.center - center).length() < 1e-9,
            "{matrix:?} {props:?}"
        );
        let [x, y, z, _] = matrix.0.map(|r| Vec3::new(r[0], r[1], r[2]));
        let moments = [
            y.dot(y) + z.dot(z),
            x.dot(x) + z.dot(z),
            x.dot(x) + y.dot(y),
            x.dot(y),
            x.dot(z),
            y.dot(z),
        ];
        for (actual, moment) in props.inertia.into_iter().zip(moments) {
            assert!(
                (actual - mass * moment / 5.).abs() < 1e-8,
                "{matrix:?} {props:?}"
            );
        }
        for f in remus_topology::explorer::solid_faces(&topo, solid).unwrap() {
            let remus_topology::face::FaceSurface::Nurbs(s) = topo.face(f).unwrap().surface()
            else {
                panic!()
            };
            let p = s.evaluate(0.75, (s.domain_v().0 + s.domain_v().1) * 0.5);
            assert!(remus_check::classify::surface_point_in_face(&topo, f, p).unwrap());
            assert!(
                remus_check::classify::PreparedFaceTrim::new(&topo, f)
                    .unwrap()
                    .contains(p)
                    .unwrap()
            );
            if matrix == Mat4::scale(1., 1., 3.) {
                // Prolate spheroid, equatorial radius one and polar radius three.
                let e = (8.0_f64 / 9.0).sqrt();
                let cap_area = PI * (1. + 3. * e.asin() / e);
                let area = integrate_face_area(&topo, f, 8).unwrap();
                assert!((area - cap_area).abs() < 1e-8, "{area} vs {cap_area}");
            }
        }
    }
}

#[test]
fn translated_affine_sphere_keeps_its_caps() {
    let mut topo = Topology::new();
    let source = crate::primitives::make_sphere(&mut topo, 1., 32).unwrap();
    let matrix = Mat4::translation(100_000., 0., 0.) * Mat4::scale(2., 1.5, 1.);
    let (solid, _) = crate::copy::copy_and_transform_solid_detailed(
        &mut topo,
        source,
        &matrix,
        crate::transform::TransformPolicy::ExactOnly,
    )
    .unwrap();
    let props = mass_properties(&topo, solid).unwrap();
    let center = Point3::new(100_000., 0., 0.);
    assert!((props.mass - 4. * PI).abs() < 1e-9, "{props:?}");
    assert!((props.center - center).length() < 1e-9, "{props:?}");
    assert_eq!(
        classify_point(&topo, solid, center, &ClassifyOptions::default()).unwrap(),
        PointClassification::Inside
    );
}

#[test]
fn sheared_sphere_allows_a_reversed_rational_arc() {
    use remus_topology::wire::OrientedEdge;

    let mut topo = Topology::new();
    let source = crate::primitives::make_sphere(&mut topo, 1., 32).unwrap();
    let mut matrix = Mat4::scale(2., 1.5, 1.);
    matrix.0[0][1] = 0.6;
    let (solid, _) = crate::copy::copy_and_transform_solid_detailed(
        &mut topo,
        source,
        &matrix,
        crate::transform::TransformPolicy::ExactOnly,
    )
    .unwrap();

    // Reverse just one edge in storage. Both neighboring arcs keep their
    // sense, so the signed sweep must account for the descending domain.
    let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
    let rim = topo.face(faces[0]).unwrap().outer_wire();
    let id = topo.wire(rim).unwrap().edges()[0].edge();
    let edge = topo.edge_mut(id).unwrap();
    assert!(matches!(
        edge.curve(),
        remus_topology::edge::EdgeCurve::NurbsCurve(_)
    ));
    let (a, b) = edge.strict_domain().unwrap();
    let (start, end) = (edge.start(), edge.end());
    edge.set_start(end);
    edge.set_end(start);
    edge.set_trim(Some((b, a)));
    for f in faces {
        let rim = topo.face(f).unwrap().outer_wire();
        let mut wire = topo.wire(rim).unwrap().clone();
        let oe = wire
            .edges_mut()
            .iter_mut()
            .find(|oe| oe.edge() == id)
            .unwrap();
        *oe = OrientedEdge::new(id, !oe.is_forward());
        topo.replace_boundary_wire(rim, wire).unwrap();
        remus_topology::validation::validate_face_loops(&topo, f).unwrap();
    }
    let props = mass_properties(&topo, solid).unwrap();
    assert!((props.mass - 4. * PI).abs() < 1e-9, "{props:?}");
}
