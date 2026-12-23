//! The corners and edges two bodies are proven to make, against their places
//! worked out by hand.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use remus_math::context::OperationContext;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::builder::{make_circle_edge, make_planar_face};
use remus_topology::explorer::solid_faces;
use remus_topology::face::Face;
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::wire::{OrientedEdge, Wire};

use super::body::{Body, Trim};
use super::{Scale, Work, corners, pierce, tangle, trace};
use crate::boolean::{BooleanOp, boolean};
use crate::primitives::{make_box, make_cylinder, make_sphere};
use crate::transform::transform_solid;

fn block(topo: &mut Topology, from: [f64; 3], to: [f64; 3], place: &Mat4) -> SolidId {
    let [x, y, z] = [0, 1, 2].map(|i| to[i] - from[i]);
    let solid = make_box(topo, x, y, z).unwrap();
    let at = Mat4::translation(from[0], from[1], from[2]);
    transform_solid(topo, solid, &(*place * at)).unwrap();
    solid
}

/// As built, small, and turned far out.
fn places() -> [Mat4; 3] {
    let turn = Mat4::rotation_x(0.4) * Mat4::rotation_y(-1.1) * Mat4::rotation_z(2.0);
    [
        Mat4::identity(),
        Mat4::scale(0.01, 0.01, 0.01),
        Mat4::translation(900.0, -700.0, 400.0) * turn * Mat4::scale(20.0, 20.0, 20.0),
    ]
}

/// The corners proven of two bodies, each of `want` once and no others.
fn make(topo: &Topology, [a, b]: [SolidId; 2], want: &[[f64; 3]], place: &Mat4) {
    let bodies = [a, b].map(|solid| Body::read(topo, solid).unwrap());
    let bodies = [&bodies[0], &bodies[1]];
    let scale = Scale::of(bodies);
    let context = OperationContext::default();
    let work = Work::limited(&context, u64::MAX);
    let got: Vec<Point3> = pierce::evident(topo, bodies, scale, &work)
        .into_iter()
        .filter_map(|met| met.sharp.then_some(met.point))
        .collect();
    assert_eq!(got.len(), want.len(), "{got:?}");
    for &[x, y, z] in want {
        let at = place.mul_point(Point3::new(x, y, z));
        let near = got
            .iter()
            .map(|&p| (p - at).length())
            .fold(f64::INFINITY, f64::min);
        assert!(near < 1e-9 * scale.size.max(1.0), "{at:?}: {near:e} away");
    }
}

#[test]
fn two_blocks_that_share_a_corner_make_six() {
    for place in places() {
        let mut topo = Topology::new();
        let a = block(&mut topo, [0.0; 3], [4.0, 5.0, 6.0], &place);
        let b = block(&mut topo, [1.0, 2.0, 3.0], [9.0; 3], &place);
        let want = [
            [4.0, 2.0, 3.0],
            [1.0, 5.0, 3.0],
            [1.0, 2.0, 6.0],
            [1.0, 5.0, 6.0],
            [4.0, 2.0, 6.0],
            [4.0, 5.0, 3.0],
        ];
        make(&topo, [a, b], &want, &place);
        make(&topo, [b, a], &want, &place);
    }
}

#[test]
fn a_block_whose_corner_lies_in_a_ball_makes_three() {
    // Edges from (1, 2, 3)/2 out through the sphere of radius 4.
    let [x, y, z] = [0.5, 1.0, 1.5_f64];
    let out = |a: f64, b: f64| (16.0 - a * a - b * b).sqrt();
    for place in places() {
        let mut topo = Topology::new();
        let ball = make_sphere(&mut topo, 4.0, 32).unwrap();
        transform_solid(&mut topo, ball, &place).unwrap();
        let corner = block(&mut topo, [x, y, z], [9.0; 3], &place);
        let want = [[out(y, z), y, z], [x, out(x, z), z], [x, y, out(x, y)]];
        make(&topo, [ball, corner], &want, &place);
        make(&topo, [corner, ball], &want, &place);
    }
}

#[test]
fn a_rod_across_a_blocks_edges_makes_two_an_edge() {
    // The rod of radius 2 along `z` holds the edges at x = 1, y = 0 of a
    // block from z = 1 to 3, which leave it at y = √3; its rims lie clear.
    let far = 3.0_f64.sqrt();
    for place in places() {
        let mut topo = Topology::new();
        let rod = make_cylinder(&mut topo, 2.0, 5.0).unwrap();
        transform_solid(&mut topo, rod, &place).unwrap();
        let slab = block(&mut topo, [1.0, -7.0, 1.0], [8.0, 6.0, 3.0], &place);
        let want = [
            [1.0, far, 1.0],
            [1.0, far, 3.0],
            [1.0, -far, 1.0],
            [1.0, -far, 3.0],
        ];
        make(&topo, [rod, slab], &want, &place);
    }
}

/// Points proven of the edges two bodies make, each within a hair of zero of
/// what `off` says of it back where the bodies were built.
fn trace(
    topo: &Topology,
    [a, b]: [SolidId; 2],
    place: &Mat4,
    off: impl Fn(Point3) -> f64,
) -> usize {
    let bodies = [a, b].map(|solid| Body::read(topo, solid).unwrap());
    let bodies = [&bodies[0], &bodies[1]];
    let context = OperationContext::default();
    let work = Work::limited(&context, u64::MAX);
    let got = trace::evident(topo, bodies, Scale::of(bodies), &work);
    let back = place.inverse().unwrap();
    for &at in &got {
        let far = off(back.mul_point(at));
        assert!(far.abs() < 1e-8, "{at:?}: {far:e} off");
    }
    got.len()
}

/// Bodies whose edges meet nothing of each other make edges and no corner:
/// circles where a ball leaves a face and where two balls cross, and the loops
/// of a rod run through a thicker one.
#[test]
fn faces_that_cross_clear_of_their_boundaries_make_edges() {
    for place in places() {
        let mut topo = Topology::new();
        let base = block(&mut topo, [0.0; 3], [4.0; 3], &place);
        let ball = |topo: &mut Topology, at: [f64; 3], r: f64| {
            let ball = make_sphere(topo, r, 32).unwrap();
            let to = place * Mat4::translation(at[0], at[1], at[2]);
            transform_solid(topo, ball, &to).unwrap();
            ball
        };
        let dome = ball(&mut topo, [2.0, 1.8, 3.6], 1.0);
        let other = ball(&mut topo, [2.0, 1.8, 5.2], 1.0);
        let thin = make_cylinder(&mut topo, 1.0, 12.0).unwrap();
        transform_solid(
            &mut topo,
            thin,
            &(place * Mat4::translation(0.0, 0.0, -6.0)),
        )
        .unwrap();
        let thick = make_cylinder(&mut topo, 2.0, 12.0).unwrap();
        let lie = Mat4::rotation_x(std::f64::consts::FRAC_PI_2) * Mat4::translation(0.0, 0.0, -6.0);
        transform_solid(&mut topo, thick, &(place * lie)).unwrap();

        let circle =
            |x: Point3, z: f64, r: f64| (x.z() - z).hypot((x.x() - 2.0).hypot(x.y() - 1.8) - r);
        let rods = |x: Point3| (x.x().hypot(x.y()) - 1.0).hypot(x.x().hypot(x.z()) - 2.0);
        assert!(
            trace(&topo, [base, dome], &place, |x| circle(
                x,
                4.0,
                0.84_f64.sqrt()
            )) > 0
        );
        assert!(trace(&topo, [dome, other], &place, |x| circle(x, 4.4, 0.6)) > 0);
        assert!(trace(&topo, [thin, thick], &place, rods) > 1);
        for pair in [[base, dome], [dome, other], [thin, thick]] {
            make(&topo, pair, &[], &place);
            for op in [BooleanOp::Fuse, BooleanOp::Cut, BooleanOp::Intersect] {
                let made = boolean(&mut topo, op, pair[0], pair[1]).unwrap();
                assert!(corners::stand(&topo, pair, &[made]), "{op:?}");
            }
            assert!(!corners::stand(&topo, pair, &[pair[0]]));
            assert!(!corners::stand(&topo, pair, &pair));
            assert!(!corners::stand(&topo, pair, &[]));
        }
    }
}

/// Bodies that touch, run along each other or lie apart prove nothing, and
/// nothing is then asked of a result.
#[test]
fn bodies_that_touch_are_asked_for_nothing() {
    let place = Mat4::identity();
    let mut topo = Topology::new();
    let base = block(&mut topo, [0.0; 3], [4.0; 3], &place);
    let ball = make_sphere(&mut topo, 1.0, 32).unwrap();
    transform_solid(&mut topo, ball, &Mat4::translation(2.0, 2.0, 5.0)).unwrap();
    let others = [
        // Standing on it, flush with a side of it, and clear of it.
        block(&mut topo, [1.0, 1.0, 4.0], [3.0, 3.0, 6.0], &place),
        block(&mut topo, [4.0, 0.0, 0.0], [6.0, 4.0, 4.0], &place),
        block(&mut topo, [7.0, 0.0, 0.0], [9.0, 4.0, 4.0], &place),
        ball,
    ];
    for other in others {
        make(&topo, [base, other], &[], &place);
        assert_eq!(trace(&topo, [base, other], &place, |_| f64::NAN), 0);
        assert!(corners::stand(&topo, [base, other], &[]));
    }
}

/// A right result has every corner; an operand, or nothing at all, has not.
#[test]
fn a_result_is_held_to_its_corners() {
    for place in places() {
        let mut topo = Topology::new();
        let a = block(&mut topo, [0.0; 3], [4.0, 5.0, 6.0], &place);
        let b = block(&mut topo, [1.0, 2.0, 3.0], [9.0; 3], &place);
        for op in [BooleanOp::Fuse, BooleanOp::Cut, BooleanOp::Intersect] {
            let made = boolean(&mut topo, op, a, b).unwrap();
            assert!(corners::stand(&topo, [a, b], &[made]), "{op:?}");
        }
        assert!(!corners::stand(&topo, [a, b], &[a]));
        assert!(!corners::stand(&topo, [a, b], &[a, b]));
        assert!(!corners::stand(&topo, [a, b], &[]));
    }
}

/// A square of side 4 with a round hole, as a solid of the two faces of a
/// sheet.
fn pane(topo: &mut Topology, at: [f64; 2], r: f64, place: &Mat4) -> SolidId {
    let corners = [[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]];
    let corners = corners.map(|[x, y]| Point3::new(x, y, 0.0));
    let face = make_planar_face(topo, &corners, 1e-7).unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let rim = make_circle_edge(topo, Point3::new(at[0], at[1], 0.0), up, r, 1e-7).unwrap();
    let hole = Wire::new(vec![OrientedEdge::new(rim, false)], true).unwrap();
    let hole = topo.add_wire(hole);
    let square = topo.face(face).unwrap();
    let (outline, plane) = (square.outer_wire(), square.surface().clone());
    let sides = [
        topo.add_face(Face::new(outline, vec![hole], plane.clone())),
        topo.add_face(Face::new_reversed(outline, vec![hole], plane)),
    ];
    let shell = topo.add_shell(Shell::new(sides.to_vec()).unwrap());
    let solid = topo.add_solid(Solid::new(shell, Vec::new()));
    transform_solid(topo, solid, place).unwrap();
    solid
}

/// A hole that leaves its face runs across the outline; one that touches it
/// or lies clear does not.
#[test]
fn boundaries_that_run_across_each_other_are_found() {
    for place in places() {
        let mut topo = Topology::new();
        let mut across = |at: [f64; 2], r: f64| {
            let solid = pane(&mut topo, at, r, &place);
            let body = Body::unpatched(&topo, solid).unwrap();
            tangle::crossed(&body, 1e-3 * body.edges[0].pieces[0].size())
        };
        for (at, r) in [([2.0, 2.0], 1.0), ([3.0, 2.0], 1.0), ([2.0, 2.0], 1.999)] {
            assert!(across(at, r).is_none(), "{at:?} {r}");
        }
        let back = place.inverse().unwrap();
        for (at, r) in [([3.5, 2.0], 1.0), ([2.0, 0.2], 1.3), ([2.0, 2.0], 2.01)] {
            let x = back.mul_point(across(at, r).unwrap());
            let on_rim = (x.x() - at[0]).hypot(x.y() - at[1]) - r;
            let on_side = [x.x(), x.y(), 4.0 - x.x(), 4.0 - x.y()]
                .into_iter()
                .fold(f64::INFINITY, f64::min);
            assert!(on_rim.abs() < 1e-7 && on_side.abs() < 1e-7, "{x:?}");
        }
    }
}

/// Faces that disagree on an edge refuse a result, but holes of flat faces
/// stored the other way round do not: a boolean turns those last.
#[test]
fn faces_of_a_result_agree_on_every_edge() {
    let place = Mat4::identity();
    let mut topo = Topology::new();
    let base = block(&mut topo, [0.0; 3], [4.0; 3], &place);
    let rod = make_cylinder(&mut topo, 1.0, 6.0).unwrap();
    transform_solid(&mut topo, rod, &Mat4::translation(2.0, 2.0, -1.0)).unwrap();
    let made = boolean(&mut topo, BooleanOp::Cut, base, rod).unwrap();
    assert!(corners::stand(&topo, [base, rod], &[made]));
    let faces = solid_faces(&topo, made).unwrap();
    let holed: Vec<_> = faces
        .iter()
        .copied()
        .filter(|&f| !topo.face(f).unwrap().inner_wires().is_empty())
        .collect();
    assert_eq!(holed.len(), 2);
    for &face in &holed {
        let hole = topo.face(face).unwrap().inner_wires()[0];
        let turned: Vec<OrientedEdge> = topo
            .wire(hole)
            .unwrap()
            .edges()
            .iter()
            .rev()
            .map(|e| OrientedEdge::new(e.edge(), !e.is_forward()))
            .collect();
        let turned = topo.add_wire(Wire::new(turned, true).unwrap());
        let outline = topo.face(face).unwrap().outer_wire();
        topo.set_face_boundary_wires(face, outline, vec![turned])
            .unwrap();
        assert!(corners::stand(&topo, [base, rod], &[made]));
    }
    let side = faces.iter().find(|f| !holed.contains(f)).copied().unwrap();
    let face = topo.face_mut(side).unwrap();
    let reversed = face.is_reversed();
    face.set_reversed(!reversed);
    assert!(!corners::stand(&topo, [base, rod], &[made]));
}

/// A wall's outline has corners of its own along each rim. A point right over
/// one is on the wall like any other, on whichever turn it is asked for.
#[test]
fn a_wall_holds_the_points_over_its_outlines_corners() {
    for place in places() {
        for radius in [0.5, 1.5, 2.0] {
            let mut topo = Topology::new();
            let rod = make_cylinder(&mut topo, radius, 5.0).unwrap();
            transform_solid(&mut topo, rod, &place).unwrap();
            let body = Body::read(&topo, rod).unwrap();
            let is_wall = |f: &&super::body::FaceG| !f.is_plane();
            let index = body.faces.iter().position(|f| is_wall(&f)).unwrap();
            let wall = &body.faces[index];
            let trim = Trim::new(&topo, wall.id);
            let low = wall.patches.iter().map(|p| p.v.0).fold(f64::MAX, f64::min);
            let high = wall.patches.iter().map(|p| p.v.1).fold(f64::MIN, f64::max);
            for k in -256..=256 {
                let u = f64::from(k) * std::f64::consts::PI / 64.0;
                for (share, want) in [(0.5, true), (1.5, false), (-0.5, false)] {
                    let v = (high - low).mul_add(share, low);
                    let x = wall.first_order(u, v).0;
                    let on = body.on_face(index, &trim, x, (u, v), 1e-9);
                    assert!(
                        matches!(on, Ok(on) if on == want),
                        "radius {radius}, u {u}, share {share}: {on:?}"
                    );
                }
            }
        }
    }
}
