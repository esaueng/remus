//! Closed-form oracles for `cylinder_span_off_face`: a span of a
//! cross-section circle of a cylinder face certified off the face by its
//! rulings and coaxial arcs (a wall notched from its top edge, the notch's
//! floor split where a seam would stand), and the circles and spans it does
//! not read (tests).
#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::f64::consts::TAU;

use remus_math::curves::Circle3D;
use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::FaceId;

use super::cylinder_span_off_face;
use crate::ruling_trim::tests::{ChartEdge, chart_face};

const R: f64 = 2.0;

/// An R2 wall about `z` through `centre` over `u` in `[0.5, 6]` and `v` in
/// `[0, 10]`, notched from its top over `u` in `[2, 3]` down to `v = 6`,
/// the notch's floor two arcs meeting at `u = 2.5`.
fn notched_wall(topo: &mut Topology, centre: Point3) -> (FaceId, CylindricalSurface) {
    let surface = CylindricalSurface::new(centre, Vec3::new(0.0, 0.0, 1.0), R).unwrap();
    let outline: &[ChartEdge] = &[
        ((0.5, 0.0), (6.0, 0.0), true),
        ((6.0, 0.0), (6.0, 10.0), false),
        ((3.0, 10.0), (6.0, 10.0), true),
        ((3.0, 6.0), (3.0, 10.0), false),
        ((2.5, 6.0), (3.0, 6.0), true),
        ((2.0, 6.0), (2.5, 6.0), true),
        ((2.0, 6.0), (2.0, 10.0), false),
        ((0.5, 10.0), (2.0, 10.0), true),
        ((0.5, 0.0), (0.5, 10.0), false),
    ];
    let face = chart_face(topo, &surface, &[outline]);
    (face, surface)
}

/// The cross-section of `surface` at level `v`, its parameter the chart's
/// `u` (turning with it) or `−u` (against it).
fn section(surface: &CylindricalSurface, v: f64, with_u: bool, radius: f64) -> Circle3D {
    let normal = if with_u {
        surface.axis()
    } else {
        -surface.axis()
    };
    Circle3D::new_with_ref(
        surface.origin() + surface.axis() * v,
        normal,
        radius,
        surface.x_axis(),
    )
    .unwrap()
}

/// The parameter span of `circle` over chart angles `u0` to `u1`.
fn span(with_u: bool, u0: f64, u1: f64) -> (f64, f64) {
    if with_u {
        (u0, u1)
    } else {
        (TAU - u1, TAU - u0)
    }
}

fn off(topo: &Topology, face: FaceId, circle: &Circle3D, span: (f64, f64)) -> bool {
    cylinder_span_off_face(topo, face, circle, span, Tolerance::default()).unwrap()
}

#[test]
fn a_span_across_the_notch_is_off_the_wall() {
    for centre in [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1000.0, -700.0, 400.0),
    ] {
        for with_u in [true, false] {
            let mut topo = Topology::new();
            let (face, surface) = notched_wall(&mut topo, centre);
            let circle = section(&surface, 8.0, with_u, R);
            // Across the notch from side to side, the floor's joint at its
            // middle included.
            assert!(off(&topo, face, &circle, span(with_u, 2.0, 3.0)));
            // Off the wall's partial turn, from its last ruling round to its
            // first.
            assert!(off(&topo, face, &circle, span(with_u, 6.0, 0.5 + TAU)));
        }
    }
}

#[test]
fn spans_holding_material_are_not_off() {
    for with_u in [true, false] {
        let mut topo = Topology::new();
        let (face, surface) = notched_wall(&mut topo, Point3::new(0.0, 0.0, 0.0));
        let high = section(&surface, 8.0, with_u, R);
        // Beside the notch, and partly across it.
        assert!(!off(&topo, face, &high, span(with_u, 1.0, 2.0)));
        assert!(!off(&topo, face, &high, span(with_u, 1.0, 2.5)));
        assert!(!off(&topo, face, &high, span(with_u, 2.5, 4.0)));
        // Under the notch's floor.
        let low = section(&surface, 4.0, with_u, R);
        assert!(!off(&topo, face, &low, span(with_u, 2.0, 3.0)));
        // The long way round from the notch's far side to its near side.
        let (t0, t1) = span(with_u, 3.0, 2.0 + TAU);
        assert!(!off(&topo, face, &high, (t0, t1)));
    }
}

#[test]
fn circles_other_than_its_cross_sections_are_not_read() {
    let mut topo = Topology::new();
    let (face, surface) = notched_wall(&mut topo, Point3::new(0.0, 0.0, 0.0));
    // A radius off the wall's.
    let wide = section(&surface, 8.0, true, R + 1e-3);
    assert!(!off(&topo, face, &wide, (2.0, 3.0)));
    // A centre off the axis.
    let shifted = Circle3D::new_with_ref(
        Point3::new(1e-3, 0.0, 8.0),
        surface.axis(),
        R,
        surface.x_axis(),
    )
    .unwrap();
    assert!(!off(&topo, face, &shifted, (2.0, 3.0)));
    // A plane tilted off square to the axis.
    let tilted = Circle3D::new(
        Point3::new(0.0, 0.0, 8.0),
        Vec3::new(1e-3, 0.0, 1.0).normalize().unwrap(),
        R,
    )
    .unwrap();
    assert!(!off(&topo, face, &tilted, (2.0, 3.0)));
    // A whole turn, and an empty span.
    let circle = section(&surface, 8.0, true, R);
    assert!(!off(&topo, face, &circle, (0.0, TAU)));
    assert!(!off(&topo, face, &circle, (2.5, 2.5)));
}

/// A span starting a hair before the notch's side holds a sliver of the
/// wall narrower than the band the reading leaves undecided (#2533 review:
/// a plane boundary crossing collected `2e-7` before the wall's ruling, the
/// two deduplicated as one point). It is not read as off; a start only
/// rounding away from the ruling still is.
#[test]
fn a_sliver_of_wall_beside_an_end_keeps_the_span_on() {
    for centre in [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1000.0, -700.0, 400.0),
    ] {
        for with_u in [true, false] {
            let mut topo = Topology::new();
            let (face, surface) = notched_wall(&mut topo, centre);
            let circle = section(&surface, 8.0, with_u, R);
            for sliver in [2e-7, 1e-6, 1e-5] {
                assert!(!off(&topo, face, &circle, span(with_u, 2.0 - sliver, 3.0)));
                assert!(!off(&topo, face, &circle, span(with_u, 2.0, 3.0 + sliver)));
            }
            assert!(off(&topo, face, &circle, span(with_u, 2.0 - 1e-13, 3.0)));
            assert!(off(&topo, face, &circle, span(with_u, 2.0, 3.0 + 1e-13)));
        }
    }
}

/// A span off the wall that ends inside the notch, or past the wall's
/// partial turn, where the wall does not resume, ends on some other curve
/// there (a tool's wall crossing the level, #2533's blend-qualify notch),
/// which the reading says nothing of: it is not read as off, so dropping it
/// never leaves that curve hanging. An end over the joint of the notch's
/// floor, an arc end at another level, is no boundary here either (#2533
/// re-check).
#[test]
fn a_span_ending_off_the_wall_where_it_does_not_resume_is_not_read() {
    for with_u in [true, false] {
        let mut topo = Topology::new();
        let (face, surface) = notched_wall(&mut topo, Point3::new(0.0, 0.0, 0.0));
        let circle = section(&surface, 8.0, with_u, R);
        assert!(!off(&topo, face, &circle, span(with_u, 2.0, 2.4)));
        assert!(!off(&topo, face, &circle, span(with_u, 2.6, 3.0)));
        assert!(!off(&topo, face, &circle, span(with_u, 2.2, 2.8)));
        assert!(!off(&topo, face, &circle, span(with_u, 6.0, 6.2)));
        assert!(!off(&topo, face, &circle, span(with_u, 6.1, 0.5 + TAU)));
        assert!(!off(&topo, face, &circle, span(with_u, 2.0, 2.5)));
        assert!(!off(&topo, face, &circle, span(with_u, 2.5, 3.0)));
    }
}
