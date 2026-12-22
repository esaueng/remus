//! A shallow opening in a box cuts each spherical hemisphere along a
//! semicircle. A sloping second cut removes a complete cap from just one
//! hemisphere. Its circle lies inside the two-arc boundary, even where
//! the longitude chart misses the entire opening.

#![allow(clippy::unwrap_used)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::{
    context::{FallbackPolicy, OperationContext},
    mat::Mat4,
    vec::{Point3, Vec3},
};
use remus_operations::{
    boolean::{BooleanOp, BooleanQuality, boolean_with_context},
    measure::{face_area, mass_properties, solid_volume},
    primitives::{make_box, make_sphere},
    transform::transform_solid,
    validate::validate_solid,
};
use remus_topology::{Topology, explorer::solid_faces, face::FaceSurface, solid::SolidId};

const R: f64 = 2.;
const OFFSET: f64 = 1.75;
const HEIGHT: f64 = 1.5;

fn exact(t: &mut Topology, op: BooleanOp, a: SolidId, b: SolidId) -> SolidId {
    let result = boolean_with_context(
        t,
        op,
        a,
        b,
        &OperationContext::new().with_fallback(FallbackPolicy::ExactOnly),
    )
    .unwrap();
    assert!(matches!(result.quality, BooleanQuality::Exact));
    assert!(validate_solid(t, result.solid).unwrap().is_valid());
    result.solid
}

/// Volume and axial first moment about the sphere centre, by integrating
/// circular slices perpendicular to the pole.
fn cap(d: f64) -> (f64, f64) {
    (
        PI * (R - d).powi(2) * (2. * R + d) / 3.,
        PI * (R * R - d * d).powi(2) / 4.,
    )
}

fn check(t: &Topology, solid: SolidId, mass: f64, moment: Vec3, spherical: f64) {
    let props = mass_properties(t, solid).unwrap();
    let actual = (props.center - Point3::new(0., 0., 0.)) * props.mass;
    let area: f64 = solid_faces(t, solid)
        .unwrap()
        .into_iter()
        .filter(|&f| matches!(t.face(f).unwrap().surface(), FaceSurface::Sphere(_)))
        .map(|f| face_area(t, f, 0.01).unwrap())
        .sum();
    let volume = solid_volume(t, solid, 0.01).unwrap();
    assert!(
        (area - spherical).abs() < 1e-8,
        "sphere area {area} vs {spherical}"
    );
    assert!(
        (volume - mass).abs() < 1e-9 * mass,
        "volume {volume} vs {mass}"
    );
    assert!(
        (props.mass - mass).abs() < 1e-9 * mass,
        "mass {} vs {mass}",
        props.mass
    );
    assert!(
        (actual - moment).length() < 1e-8 * mass,
        "first moment {actual:?} vs {moment:?}"
    );
}

#[test]
fn a_complete_cap_inside_a_two_arc_opening() {
    let mut t = Topology::new();
    let c = Vec3::new(10., OFFSET, 10.);
    let block = make_box(&mut t, 20., 20., 20.).unwrap();
    let ball = make_sphere(&mut t, R, 32).unwrap();
    let pose = Mat4::translation(c.x(), c.y(), c.z());
    transform_solid(&mut t, ball, &pose).unwrap();
    let blank = exact(&mut t, BooleanOp::Cut, block, ball);
    let tool = make_box(&mut t, 60., 60., 60.).unwrap();
    let n = Vec3::new(0., 7. / 25., 24. / 25.);
    let turn = Mat4::rotation_x(-n.y().atan2(n.z()));
    let place = pose * turn * Mat4::translation(-30., -30., HEIGHT);
    transform_solid(&mut t, tool, &place).unwrap();

    // The lower tool plane cuts every vertical column of the block
    // at z = a - b*y. Integrate that linear height over [0,20]².
    let b = n.y() / n.z();
    let a = 10. + HEIGHT / n.z() + OFFSET * b;
    let below = 400. * (a - 10. * b);
    let below_m = Vec3::new(
        10. * below,
        20. * (200. * a - 8000. * b / 3.),
        10. * (20. * a * a - 400. * a * b + 8000. * b * b / 3.),
    );
    let (bottom, first) = cap(OFFSET);
    let void = 4. * PI * R.powi(3) / 3. - bottom;
    let void_m = c * void + Vec3::new(0., first, 0.);
    let (top, axial) = cap(HEIGHT);
    let cut = below - void + top;
    let cut_m = below_m - void_m + c * top + n * axial;
    let common = 8000. - below - top;
    let common_m = Vec3::new(80000., 80000., 80000.) - void_m - cut_m;
    let kept_area = 2. * PI * R * (OFFSET + HEIGHT);
    let tool_m = (c + n * (HEIGHT + 30.)) * 216_000.;
    let difference = exact(&mut t, BooleanOp::Cut, blank, tool);
    check(&t, difference, cut, cut_m, kept_area);
    for (p, expected) in [
        (Point3::new(10., OFFSET, 10.), PointClassification::Outside),
        (Point3::new(10., OFFSET, 7.), PointClassification::Inside),
        (Point3::new(10., OFFSET, 13.), PointClassification::Outside),
    ] {
        assert_eq!(
            classify_point(&t, difference, p, &ClassifyOptions::default()).unwrap(),
            expected
        );
    }
    for (x, y) in [(blank, tool), (tool, blank)] {
        let union = exact(&mut t, BooleanOp::Fuse, x, y);
        check(&t, union, 216_000. + cut, tool_m + cut_m, kept_area);
        let intersection = exact(&mut t, BooleanOp::Intersect, x, y);
        check(
            &t,
            intersection,
            common,
            common_m,
            2. * PI * R * (R - HEIGHT),
        );
    }
}
