//! The clear-boundary proof against points sampled on the faces it covers,
//! and its bounds on work.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::cell::Cell;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::builder::make_planar_face;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::{solid_faces, solid_vertices};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;

use super::body::Body;
use super::pieces::{Tree, Work, apart};
use super::{Relation, holds, relation};
use crate::boolean::separation::junction::flat_joints_merged;
use crate::boolean::separation::plane_junctions;
use crate::boolean::{BooleanOp, boolean};
use crate::distance::exact_trim::{Frame, homogeneous};
use crate::primitives::{make_box, make_cone, make_cylinder, make_sphere, make_torus};
use crate::transform::transform_solid;

const LINEAR: f64 = 1e-7;

fn at(topo: &mut Topology, solid: SolidId, by: &Mat4) -> SolidId {
    transform_solid(topo, solid, by).unwrap();
    solid
}

fn never() -> bool {
    false
}

/// Bodies whose curved faces are trimmed every way a cover reads: whole and
/// partial walls, windows, notches, pointed and cut cones, ring sectors and
/// discs, sphere patches, swept walls.
fn bodies(topo: &mut Topology) -> Vec<(&'static str, SolidId)> {
    let mut out = Vec::new();
    let cylinder = make_cylinder(topo, 2.0, 5.0).unwrap();
    out.push(("cylinder", cylinder));
    out.push(("cone", make_cone(topo, 2.0, 0.0, 3.0).unwrap()));
    out.push(("frustum", make_cone(topo, 1.0, 2.5, 3.0).unwrap()));
    out.push(("ball", make_sphere(topo, 1.5, 32).unwrap()));
    out.push(("ring", make_torus(topo, 3.0, 1.0, 32).unwrap()));
    let less = |topo: &mut Topology, blank, tool| boolean(topo, BooleanOp::Cut, blank, tool);

    let wall = make_cylinder(topo, 2.0, 5.0).unwrap();
    let drill = make_cylinder(topo, 0.8, 6.0).unwrap();
    at(topo, drill, &Mat4::rotation_y(FRAC_PI_2));
    at(topo, drill, &Mat4::translation(0.0, 0.3, 2.5));
    out.push(("window", less(topo, wall, drill).unwrap()));

    let wall = make_cylinder(topo, 2.0, 5.0).unwrap();
    let slot = make_box(topo, 4.0, 1.0, 2.0).unwrap();
    at(topo, slot, &Mat4::translation(0.5, -0.4, 3.5));
    out.push(("notch", less(topo, wall, slot).unwrap()));

    let cone = make_cone(topo, 2.0, 0.0, 4.0).unwrap();
    let half = make_box(topo, 6.0, 6.0, 6.0).unwrap();
    at(topo, half, &Mat4::translation(0.4, -3.0, -1.0));
    out.push(("cone cut beside its apex", less(topo, cone, half).unwrap()));

    let ring = make_torus(topo, 3.0, 1.0, 32).unwrap();
    let quarter = make_box(topo, 5.0, 5.0, 4.0).unwrap();
    at(topo, quarter, &Mat4::translation(0.2, 0.1, -2.0));
    if let Ok(cut) = less(topo, ring, quarter) {
        out.push(("ring sector", cut));
    }

    let ball = make_sphere(topo, 1.5, 32).unwrap();
    let flat = make_box(topo, 4.0, 4.0, 4.0).unwrap();
    at(topo, flat, &Mat4::translation(-2.0, -2.0, 0.6));
    out.push(("ball with a flat", less(topo, ball, flat).unwrap()));

    let corners =
        [(2.0, -0.5), (3.0, -0.5), (3.0, 0.5), (2.0, 0.5)].map(|(x, z)| Point3::new(x, 0.0, z));
    let profile = make_planar_face(topo, &corners, 1e-7).unwrap();
    let axis = Vec3::new(0.0, 0.0, 1.0);
    let origin = Point3::new(0.0, 0.0, 0.0);
    out.push((
        "open ring",
        crate::revolve::revolve(topo, profile, origin, axis, 1.3 * PI).unwrap(),
    ));
    out.push(("flat-sided bend", flat_sided_bend(topo)));
    out
}

/// A square bar run straight, round a third of a turn and straight on: its
/// flat sides run on as one plane through both joints. Built in a turned
/// frame, so that their normals agree there only to rounding.
fn flat_sided_bend(topo: &mut Topology) -> SolidId {
    let by = Mat4::rotation_x(0.7) * Mat4::rotation_z(1.9);
    let at = |x, y, z| by.mul_point(Point3::new(x, y, z));
    let origin = Point3::new(0.0, 0.0, 0.0);
    let corners = [(2.0, -0.5), (3.0, -0.5), (3.0, 0.5), (2.0, 0.5)].map(|(x, z)| at(x, -1.5, z));
    let profile = make_planar_face(topo, &corners, 1e-7).unwrap();
    let axis = at(0.0, 0.0, 1.0) - origin;
    let circle = remus_math::curves::Circle3D::new(origin, axis, 2.5).unwrap();
    let (sin, cos) = (TAU / 3.0).sin_cos();
    let ends = [
        at(2.5, -1.5, 0.0),
        at(2.5, 0.0, 0.0),
        at(2.5 * cos, 2.5 * sin, 0.0),
        at(2.5 * cos - 1.2 * sin, 2.5 * sin + 1.2 * cos, 0.0),
    ];
    let from = circle.project(ends[1]);
    let [start, bend, straight, on] = ends.map(|p| topo.add_vertex(Vertex::new(p, 1e-7)));
    let mut arc = Edge::new(bend, straight, EdgeCurve::Circle(circle));
    arc.set_trim(Some((from, from + TAU / 3.0)));
    let path = [
        topo.add_edge(Edge::new(start, bend, EdgeCurve::Line)),
        topo.add_edge(arc),
        topo.add_edge(Edge::new(straight, on, EdgeCurve::Line)),
    ];
    crate::exact_sweep::sweep_exact(topo, profile, &path).unwrap()
}

/// Planes that run on as one through a vertex make no corner; those of a
/// blade do, however thin it is.
#[test]
fn flat_joints_are_no_corners() {
    let mut topo = Topology::new();
    let vertex = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
    let turn = 1e-14_f64;
    let flat = Vec3::new(0.0, 0.0, 1.0);
    let uses = [
        (vertex, flat, 1e-15),
        (vertex, Vec3::new(turn, 0.0, 1.0), 1e-15),
        (vertex, Vec3::new(0.0, 1.0, 0.0), 1e-15),
    ];
    let corner = |outward: [f64; 3]| {
        let mut merged = flat_joints_merged(&uses, &outward, 10.0);
        let mut bound = 0.0;
        plane_junctions(&mut merged, &mut bound).map(|()| bound)
    };
    for outward in [[1.0; 3], [-1.0, -1.0, 1.0]] {
        let bound = corner(outward).unwrap();
        assert!((1e-13..1e-12).contains(&bound), "{bound}");
    }
    assert_eq!(corner([1.0, -1.0, 1.0]), None);
}

/// A fitted wall's corners are not certified, so nothing is read of it.
#[test]
fn a_fitted_wall_is_not_read() {
    let mut topo = Topology::new();
    let corners =
        [(2.0, -0.5), (3.0, -0.5), (3.0, 0.5), (2.0, 0.5)].map(|(x, z)| Point3::new(x, 0.0, z));
    let profile = make_planar_face(&mut topo, &corners, 1e-7).unwrap();
    let axis = Vec3::new(0.0, 0.0, 1.0);
    let origin = Point3::new(0.0, 0.0, 0.0);
    let coil = crate::helix::helical_sweep_in_place(&mut topo, profile, origin, axis, 1.6, 1.4);
    assert!(Body::read(&topo, coil.unwrap(), &Frame::at(origin)).is_none());
}

/// No point of a face reads as clear of the pieces that stand for the
/// boundary, wherever the body lies.
#[test]
fn covers_hold_every_point_of_their_faces() {
    let placements = [
        Mat4::identity(),
        Mat4::translation(3e4, -2e4, 1e4) * Mat4::rotation_x(0.7) * Mat4::rotation_z(1.9),
    ];
    for by in placements {
        let mut topo = Topology::new();
        for (name, solid) in bodies(&mut topo) {
            at(&mut topo, solid, &by);
            let origin = topo
                .vertex(solid_vertices(&topo, solid).unwrap()[0])
                .unwrap()
                .point();
            let frame = Frame::at(origin);
            let mut body = Body::read(&topo, solid, &frame).unwrap_or_else(|| panic!("{name}"));
            let roots: Vec<usize> = body.curved.clone();
            let slack = body.slack;
            assert!((LINEAR..1e-6).contains(&slack), "{name}: slack {slack}");
            let mut seen = 0;
            for face in solid_faces(&topo, solid).unwrap() {
                let surface = topo.face(face).unwrap().surface().clone();
                let (us, vs) = match &surface {
                    FaceSurface::Plane { .. } => continue,
                    FaceSurface::Cylinder(_) | FaceSurface::Cone(_) => ((0.0, TAU), (-7.0, 7.0)),
                    FaceSurface::Sphere(_) => ((0.0, TAU), (-FRAC_PI_2, FRAC_PI_2)),
                    FaceSurface::Torus(_) => ((0.0, TAU), (0.0, TAU)),
                    FaceSurface::Nurbs(_) => panic!("{name}: a fitted wall"),
                };
                let trim = remus_check::classify::PreparedFaceTrim::new(&topo, face).unwrap();
                for i in 0..23 {
                    for j in 0..41 {
                        let part = |(lo, hi): (f64, f64), k: i32, n: f64| {
                            (hi - lo).mul_add((f64::from(k) + 0.37) / n, lo)
                        };
                        let p = surface
                            .evaluate(part(us, i, 23.0), part(vs, j, 41.0))
                            .unwrap();
                        if !trim.contains(p).unwrap_or(false) {
                            continue;
                        }
                        seen += 1;
                        let mut point = Tree::default();
                        let q = homogeneous(frame.local(p), 1.0);
                        let node = point
                            .push(vec![vec![q, q]], None, 0, &body.carriers)
                            .unwrap();
                        let mut work = Work::new(&never);
                        let clear = roots.iter().all(|&root| {
                            let carriers = [&body.carriers, &body.carriers];
                            let trees = [&mut point, &mut body.tree];
                            apart(trees, [node, root], carriers, slack, &mut work)
                        });
                        assert!(!clear, "{name}: {p:?} lies off its own face's cover");
                    }
                }
            }
            assert!(seen > 20, "{name}: {seen} points read");
        }
    }
}

/// A side is read right, or not at all, for points in and out of each body.
#[test]
fn sides_agree_with_the_classifier() {
    let mut topo = Topology::new();
    let mut decided = 0;
    for (name, solid) in bodies(&mut topo) {
        for i in 0..7 {
            for j in 0..7 {
                for k in 0..7 {
                    let x = |n: i32| f64::from(n).mul_add(1.31, -3.95);
                    let p = Point3::new(x(i), x(j) + 0.013, x(k) + 1.017);
                    let Some(inside) = holds(&topo, solid, p, LINEAR, &never) else {
                        continue;
                    };
                    decided += 1;
                    let class = remus_check::classify::classify_point(
                        &topo,
                        solid,
                        p,
                        &remus_check::classify::ClassifyOptions::default(),
                    )
                    .unwrap();
                    assert_eq!(
                        inside,
                        class == remus_check::classify::PointClassification::Inside,
                        "{name} at {p:?}"
                    );
                }
            }
        }
    }
    assert!(decided > 1500, "{decided} decided");
}

/// Nesting is told apart from standing clear, either way round, and a tool
/// whose void lies inside the blank holds neither.
#[test]
fn nested_solids_are_told_apart() {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 6.0, 6.0, 6.0).unwrap();
    let ball = make_sphere(&mut topo, 2.0, 32).unwrap();
    at(&mut topo, ball, &Mat4::translation(3.0, 3.0, 3.0));
    let read = |topo: &Topology, a, b| relation(topo, a, b, LINEAR, &never);
    assert_eq!(read(&topo, ball, block), Some(Relation::Inside));
    assert_eq!(read(&topo, block, ball), None);

    let speck = make_box(&mut topo, 1.6, 1.6, 1.6).unwrap();
    at(&mut topo, speck, &Mat4::translation(2.2, 2.2, 2.2));
    let hollow = boolean(&mut topo, BooleanOp::Cut, block, speck).unwrap();
    assert_eq!(
        read(&topo, ball, hollow),
        None,
        "the void lies in the blank"
    );
    let grain = make_sphere(&mut topo, 0.5, 32).unwrap();
    at(&mut topo, grain, &Mat4::translation(3.1, 3.0, 3.0));
    assert_eq!(read(&topo, grain, hollow), Some(Relation::Apart));
}

/// A proof the caller stops proves nothing, and asks often enough.
#[test]
fn a_stopped_proof_proves_nothing() {
    let mut topo = Topology::new();
    let a = make_torus(&mut topo, 4.0, 1.0, 32).unwrap();
    let b = make_torus(&mut topo, 3.0, 0.8, 32).unwrap();
    at(&mut topo, b, &Mat4::rotation_x(FRAC_PI_2));
    at(&mut topo, b, &Mat4::translation(5.0, 0.0, 0.0));
    assert_eq!(relation(&topo, a, b, LINEAR, &never), Some(Relation::Apart));
    let asked = Cell::new(0);
    let stop = || {
        asked.set(asked.get() + 1);
        true
    };
    assert_eq!(relation(&topo, a, b, LINEAR, &stop), None);
    assert_eq!(asked.get(), 1, "asked once, and stopped");
}

/// Touching boundaries spend a bounded amount of work and are not certified.
#[test]
fn contacts_are_never_clear() {
    let mut topo = Topology::new();
    let a = make_torus(&mut topo, 4.0, 1.0, 32).unwrap();
    let b = make_torus(&mut topo, 3.0, 0.8, 32).unwrap();
    at(&mut topo, b, &Mat4::rotation_x(FRAC_PI_2));
    at(&mut topo, b, &Mat4::translation(5.2, 0.0, 0.0));
    let asked = Cell::new(0_usize);
    let count = || {
        asked.set(asked.get() + 1);
        false
    };
    assert_eq!(relation(&topo, a, b, LINEAR, &count), None);
    assert!(asked.get() <= 513, "{} readings", asked.get());
}

/// A point in the plane of a face but off the face is read like any other;
/// one on the boundary has no side.
#[test]
fn a_point_in_a_faces_plane_has_a_side() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    let side = |x, y, z| holds(&topo, solid, Point3::new(x, y, z), LINEAR, &never);
    assert_eq!(side(3.0, 0.5, 1.0), Some(false));
    assert_eq!(side(3.0, 1.0, 1.0), Some(false));
    assert_eq!(side(0.3, 0.4, 0.5), Some(true));
    for (x, y, z) in [(0.3, 0.4, 1.0), (1.0, 0.4, 1.0), (1.0, 1.0, 1.0)] {
        assert_eq!(side(x, y, z), None);
    }
}
