//! The trace against the recognisers, on bodies both read.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::mat::Mat4;
use remus_topology::Topology;

use super::super::{Cut, FaceSurface, Point3, SolidId, Vec3};
use super::{Body, Rims};
use crate::OperationsError;
use crate::boolean::{BooleanOp, boolean};
use crate::primitives::{make_box, make_cone, make_cylinder, make_sphere};
use crate::transform::transform_solid;

const OFFSETS: [f64; 9] = [1e-12, 1e-10, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2];

/// A half space's block, its face through `at` square to the turned z axis.
fn beyond(topo: &mut Topology, turn: Mat4, at: Vec3) -> SolidId {
    let block = make_box(topo, 40., 40., 20.).unwrap();
    let place =
        Mat4::translation(at.x(), at.y(), at.z()) * turn * Mat4::translation(-20., -20., 0.);
    transform_solid(topo, block, &place).unwrap();
    block
}

/// Both readings of a plane agree, or one refuses. Returns whether the trace
/// answered.
fn agree(topo: &Topology, solid: SolidId, at: Point3, n: Vec3) -> bool {
    let cut = Cut::new(at, n).unwrap();
    let traced = match cut.traced_area(topo, solid) {
        Ok(area) => area,
        Err(OperationsError::Unsupported { .. }) => return false,
        Err(e) => panic!("{e}"),
    };
    if let Ok(area) = cut.recognised_area(topo, solid) {
        assert!(
            (traced - area).abs() <= 1e-9 * area.max(1.),
            "{at:?} {n:?}: {traced} against {area}"
        );
    }
    true
}

/// A wall or a ball ending on an oblique rim, with planes beside that rim:
/// the whole curve is on the face on one side, and off it on the other.
#[test]
fn whole_curves_beside_an_oblique_rim() {
    let turn = Mat4::rotation_z(0.6) * Mat4::rotation_x(0.4) * Mat4::rotation_y(0.3);
    let n = turn.mul_point(Point3::new(0., 0., 1.)) - Point3::new(0., 0., 0.);
    let at = Vec3::new(0.1, -0.2, 1.1);
    for kind in 0..3 {
        let mut topo = Topology::new();
        let blank = match kind {
            0 => make_cylinder(&mut topo, 2., 6.),
            1 => make_cone(&mut topo, 2.5, 1.5, 6.),
            _ => make_sphere(&mut topo, 3., 32),
        }
        .unwrap();
        if kind < 2 {
            transform_solid(&mut topo, blank, &Mat4::translation(0., 0., -3.)).unwrap();
        }
        let tool = beyond(&mut topo, turn, at);
        let solid = boolean(&mut topo, BooleanOp::Cut, blank, tool).unwrap();
        let rim = Point3::new(at.x(), at.y(), at.z());
        for offset in OFFSETS {
            // Beyond the rim there is nothing, however near it lies.
            let past = Cut::new(rim + n * offset, n).unwrap();
            if let Ok(area) = past.traced_area(&topo, solid) {
                assert!(area == 0., "{kind} {offset}: {area}");
            } else {
                // A cone or a ball could go on past its rim to close there.
                assert!(kind > 0 || offset < 1e-6, "{kind} {offset}");
            }
            let near = Cut::new(rim - n * offset, n).unwrap();
            if let Ok(area) = near.traced_area(&topo, solid) {
                assert!(area > 6., "{kind} {offset}: {area}");
            }
            agree(&topo, solid, rim - n * offset, n);
        }
    }
}

#[test]
fn the_trace_and_the_recognisers_agree() {
    let mut answered = 0;
    let mut total = 0;
    for kind in 0..6 {
        let mut topo = Topology::new();
        let t = &mut topo;
        let solid = match kind {
            0 => make_box(t, 3., 2., 4.),
            1 => make_cylinder(t, 1.5, 4.),
            2 => make_cone(t, 2., 0., 4.),
            3 => make_cone(t, 2., 1., 4.),
            4 => make_sphere(t, 2.5, 32),
            _ => {
                let block = make_box(t, 4., 4., 4.).unwrap();
                let bore = make_cylinder(t, 0.8, 9.).unwrap();
                transform_solid(t, bore, &Mat4::translation(1.7, 2.1, -2.)).unwrap();
                boolean(t, BooleanOp::Cut, block, bore)
            }
        }
        .unwrap();
        for i in 0..60 {
            let a = f64::from(i);
            let n = Vec3::new((1.7 * a).sin(), (2.3 * a).cos(), (0.9 * a + 0.4).sin());
            let at = Point3::new(
                0.9 + (3.1 * a).sin(),
                0.8 + (1.3 * a).cos(),
                1.6 + 1.5 * (0.7 * a).sin(),
            );
            total += 1;
            answered += usize::from(agree(&topo, solid, at, n));
        }
    }
    assert!(answered * 100 >= total * 95, "{answered} of {total}");
}

/// Points over a drilled, dented cylinder's carriers are placed on its
/// patches as its implicit description places them.
#[test]
fn membership_by_the_nearest_boundary_point() {
    let mut topo = Topology::new();
    let t = &mut topo;
    let mut solid = make_cylinder(t, 2., 6.).unwrap();
    let ball = make_sphere(t, 1.1, 32).unwrap();
    transform_solid(t, ball, &Mat4::translation(1.9, 0.3, 1.7)).unwrap();
    let bore = make_cylinder(t, 0.6, 8.).unwrap();
    let across = Mat4::translation(0.2, 4., 4.3) * Mat4::rotation_x(1.6);
    transform_solid(t, bore, &across).unwrap();
    for tool in [ball, bore] {
        solid = boolean(t, BooleanOp::Cut, solid, tool).unwrap();
    }
    let a = across.mul_point(Point3::new(0., 0., 0.));
    let axis = across.mul_point(Point3::new(0., 0., 1.)) - a;
    let bored = |p: Point3| (p - a).cross(axis).length() - 0.6;
    let dent = |p: Point3| (p - Point3::new(1.9, 0.3, 1.7)).length() - 1.1;
    let blank = |p: Point3| (p.x().hypot(p.y()) - 2.).max(-p.z()).max(p.z() - 6.);
    let cut = Cut::new(Point3::new(0., 0., 3.), Vec3::new(0.3, 0.2, 1.)).unwrap();
    let body = Body::read(&cut, &topo, solid).unwrap();
    let (mut asked, mut decided) = (0, 0);
    for (index, patch) in body.patches.iter().enumerate() {
        let rims = Rims::new(&body, index).unwrap();
        for i in 0..400 {
            let i = f64::from(i);
            let (u, x) = (2.399_963 * i, (i + 0.5) / 400.);
            let p = match patch.surface {
                FaceSurface::Cylinder(s) => {
                    let v = if s.radius() > 1. {
                        9. * x - 1.5
                    } else {
                        8. * x
                    };
                    remus_math::traits::ParametricSurface::evaluate(s, u, v)
                }
                FaceSurface::Sphere(s) => {
                    remus_math::traits::ParametricSurface::evaluate(s, u, (2. * x - 1.).asin())
                }
                FaceSurface::Plane { d, normal } => {
                    let r = 2.6 * x.sqrt();
                    Point3::new(r * u.cos(), r * u.sin(), d * normal.z())
                }
                FaceSurface::Cone(_) | FaceSurface::Torus(_) | FaceSurface::Nurbs(_) => {
                    panic!("no such face")
                }
            };
            // Outside every tool and inside the blank, its own carrier apart.
            let level = [blank(p), -bored(p), -dent(p)]
                .into_iter()
                .filter(|level| level.abs() > 1e-9)
                .fold(f64::NEG_INFINITY, f64::max);
            asked += 1;
            if let Some(inside) = rims.contains(p) {
                decided += 1;
                assert_eq!(inside, level < 0., "{} {p:?}", patch.surface.type_tag());
            }
        }
    }
    assert!(decided * 100 >= asked * 97, "{decided} of {asked}");
}
