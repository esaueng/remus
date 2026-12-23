//! A ball with something joined to its side, before and after `unify_faces`
//! merges its two halves.
//!
//! What is left of the ball is then one face with one loop, the rim of what
//! joins it: all of the ball but the small cap inside the loop. Its area was
//! the cap's. And a small ball hollowed out of such a body was refused, since
//! the box by which a cavity finds the lump it lies in was read off the lump's
//! vertices, which all lie near the rod.
#![allow(clippy::unwrap_used)]

use std::f64::consts::{PI, TAU};

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::copy::copy_face;
use remus_operations::heal::unify_faces;
use remus_operations::transform::transform_solid;
use remus_operations::{measure, primitives, tessellate, validate};
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};
use remus_topology::{BodyClass, Topology};

/// The ball's radius, the rod's and how far the rod reaches from the ball's
/// centre, all before scaling.
const BALL: f64 = 2.0;
const ROD: f64 = 0.6;
const REACH: f64 = 3.0;

fn exact(topo: &mut Topology, op: BooleanOp, a: SolidId, b: SolidId) -> SolidId {
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    boolean_with_context(topo, op, a, b, &context)
        .unwrap()
        .solid
}

/// A ball with a rod out of it, or a round hole into it, `tilt` away from its
/// own axis, and with its faces merged.
struct Body {
    topo: Topology,
    solid: SolidId,
    scale: f64,
    op: BooleanOp,
}

impl Body {
    fn new(op: BooleanOp, scale: f64, tilt: f64, turn: f64) -> Self {
        let mut topo = Topology::new();
        let ball = primitives::make_sphere(&mut topo, BALL * scale, 32).unwrap();
        let rod = primitives::make_cylinder(&mut topo, ROD * scale, REACH * scale).unwrap();
        let place = Mat4::rotation_z(turn) * Mat4::rotation_y(tilt);
        transform_solid(&mut topo, rod, &place).unwrap();
        let solid = exact(&mut topo, op, ball, rod);
        Self {
            topo,
            solid,
            scale,
            op,
        }
    }

    fn ball_faces(&self) -> Vec<FaceId> {
        let mut faces = solid_faces(&self.topo, self.solid).unwrap();
        faces.retain(|&face| {
            let surface = self.topo.face(face).unwrap().surface();
            matches!(surface, FaceSurface::Sphere(_))
        });
        faces
    }

    /// Every loop of the body run the other way, as a solid extruded against
    /// its profile's normal stores them.
    fn wind_the_other_way(&mut self) {
        let mut turned = Vec::new();
        for face in solid_faces(&self.topo, self.solid).unwrap() {
            let face = self.topo.face(face).unwrap().clone();
            let mut wires = Vec::new();
            for &wire in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
                let mut uses = self.topo.wire(wire).unwrap().edges().to_vec();
                uses.reverse();
                for used in &mut uses {
                    *used = OrientedEdge::new(used.edge(), !used.is_forward());
                }
                wires.push(self.topo.add_wire(Wire::new(uses, true).unwrap()));
            }
            let inner = wires.split_off(1);
            let mut copy = Face::new(wires[0], inner, face.surface().clone());
            copy.set_reversed(face.is_reversed());
            turned.push(self.topo.add_face(copy));
        }
        let shell = self.topo.add_shell(Shell::new(turned).unwrap());
        self.solid = self.topo.add_solid(Solid::new(shell, vec![]));
    }

    /// The areas in closed form: of the ball's faces, and of all of them. The
    /// rod's rim lies at `c` from the ball's centre and cuts off a cap.
    fn areas(&self) -> (f64, f64) {
        let c = ROD.mul_add(-ROD, BALL * BALL).sqrt();
        let ball = 2.0 * TAU * BALL * BALL - TAU * BALL * (BALL - c);
        // Outside the ball the rod shows its wall past the rim; a hole shows
        // it from the ball's centre up to the rim. Either has one flat end.
        let wall = if self.op == BooleanOp::Fuse {
            REACH - c
        } else {
            c
        };
        let all = ball + TAU * ROD * wall + PI * ROD * ROD;
        let square = self.scale * self.scale;
        (ball * square, all * square)
    }

    /// The areas of the ball's faces, asked one by one, and of the body.
    fn check(&self, what: &str) {
        let (ball, _) = self.areas();
        let near = |got: f64, want: f64| (got - want).abs() < 1e-9 * want;
        let faces = self.ball_faces();
        let got: f64 = faces
            .iter()
            .map(|&face| measure::face_area(&self.topo, face, 0.01 * self.scale).unwrap())
            .sum();
        assert!(near(got, ball), "{what}: ball {got} for {ball}");
        self.check_whole(what);
    }

    fn check_whole(&self, what: &str) {
        let (_, all) = self.areas();
        let got = measure::solid_surface_area(&self.topo, self.solid, 0.01 * self.scale).unwrap();
        assert!(
            (got - all).abs() < 1e-9 * all,
            "{what}: all {got} for {all}"
        );
    }
}

#[test]
fn a_merged_ball_has_its_own_area() {
    for op in [BooleanOp::Fuse, BooleanOp::Cut] {
        for scale in [1.0, 1e-2, 1e3] {
            for (tilt, turn) in [
                (1.45, 0.0),
                (1.45, 0.7),
                (1.57, 2.0),
                (1.1, 4.0),
                (0.5, 1.4),
            ] {
                let what = format!("{op:?} at {scale}, tilt {tilt}, turn {turn}");
                let mut body = Body::new(op, scale, tilt, turn);
                body.check(&what);
                let halves = body.ball_faces().len();
                unify_faces(&mut body.topo, body.solid).unwrap();
                // A rod across the equator leaves one face, one clear of it
                // the two halves it started with.
                let across = tilt > 1.4;
                assert!(halves == 2, "{what}: {halves} halves");
                let merged = body.ball_faces().len();
                assert!(merged == if across { 1 } else { 2 }, "{what}: {merged}");
                body.check(&format!("{what}, merged"));
                body.wind_the_other_way();
                body.check_whole(&format!("{what}, merged, wound the other way"));
            }
        }
    }
}

/// The cap a ball loses where a rod joins it is one face with the same loop run
/// the other way, and stays the small side of it.
#[test]
fn the_cap_a_rod_shares_with_a_ball_has_the_small_side() {
    let c = ROD.mul_add(-ROD, BALL * BALL).sqrt();
    let cap = TAU * BALL * (BALL - c);
    for tilt in [0.0, 0.5, 1.1, 1.45, 1.57] {
        let mut body = Body::new(BooleanOp::Intersect, 1.0, tilt, 0.7);
        for merged in [false, true] {
            if merged {
                unify_faces(&mut body.topo, body.solid).unwrap();
            }
            for _ in 0..2 {
                let faces = body.ball_faces();
                let got: f64 = faces
                    .iter()
                    .map(|&face| measure::face_area(&body.topo, face, 0.01).unwrap())
                    .sum();
                assert!((got - cap).abs() < 1e-9, "tilt {tilt}: {got} for {cap}");
                body.wind_the_other_way();
            }
        }
    }
}

/// The areas of a copy of `face` in no shell, and in a sheet of its own.
fn alone(topo: &mut Topology, face: FaceId) -> [f64; 2] {
    let copy = copy_face(topo, face).unwrap();
    let by_itself = measure::face_area(topo, copy, 0.01).unwrap();
    let sheet = topo.add_shell(Shell::new(vec![copy]).unwrap());
    topo.set_shell_body_class(sheet, BodyClass::Sheet).unwrap();
    [
        by_itself,
        measure::sheet_surface_area(topo, sheet, 0.01).unwrap(),
    ]
}

/// A ball face with nothing beside it to tell which way its loop runs reads as
/// it always has: by the loop's direction round the ball's axis, else as the
/// lesser side.
#[test]
fn a_ball_face_by_itself_is_read_without_its_body() {
    // A circle round the ball's axis, run either way: most of the ball above
    // it, or the rest below.
    let mut topo = Topology::new();
    let ball = SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), BALL).unwrap();
    let (low, up) = (Point3::new(0.0, 0.0, -1.6), Vec3::new(0.0, 0.0, 1.0));
    let rim = Circle3D::new(low, up, 1.2).unwrap();
    let start = topo.add_vertex(Vertex::new(rim.evaluate(0.0), 1e-7));
    let mut rim = Edge::new(start, start, EdgeCurve::Circle(rim));
    rim.set_trim(Some((0.0, TAU)));
    let rim = topo.add_edge(rim);
    for (forward, height) in [(true, BALL + 1.6), (false, BALL - 1.6)] {
        let rim = Wire::new(vec![OrientedEdge::new(rim, forward)], true).unwrap();
        let rim = topo.add_wire(rim);
        let cap = topo.add_face(Face::new(rim, vec![], FaceSurface::Sphere(ball.clone())));
        let want = TAU * BALL * height;
        for got in alone(&mut topo, cap) {
            assert!((got - want).abs() < 1e-9 * want, "{got} for {want}");
        }
    }

    // The cap a rod shares with a ball, off the ball's axis, run either way.
    let c = ROD.mul_add(-ROD, BALL * BALL).sqrt();
    let want = TAU * BALL * (BALL - c);
    let mut body = Body::new(BooleanOp::Intersect, 1.0, PI / 2.0, 0.0);
    unify_faces(&mut body.topo, body.solid).unwrap();
    for _ in 0..2 {
        let faces = body.ball_faces();
        assert_eq!(faces.len(), 1);
        for got in alone(&mut body.topo, faces[0]) {
            assert!((got - want).abs() < 1e-9 * want, "{got} for {want}");
        }
        body.wind_the_other_way();
    }
}

/// A bubble anywhere in a ball with a rod out of its side: the rod's vertices
/// and the ball's equator say little about how far the ball reaches.
#[test]
fn a_ball_with_a_rod_takes_a_bubble_anywhere() {
    let bubble = 0.35;
    let c = ROD.mul_add(-ROD, BALL * BALL).sqrt();
    let cap = PI * (BALL - c) * (BALL - c) * (2.0 * BALL + c) / 3.0;
    let whole = 4.0 / 3.0 * PI * BALL.powi(3) + PI * ROD * ROD * (REACH - c) - cap;
    let left = whole - 4.0 / 3.0 * PI * f64::powi(bubble, 3);
    for turn in [0.0, 0.7] {
        for at in [(-0.5, -0.6, -0.4), (0.0, 0.0, 1.4), (0.2, -0.3, -1.5)] {
            let mut body = Body::new(BooleanOp::Fuse, 1.0, 1.45, turn);
            let tool = primitives::make_sphere(&mut body.topo, bubble, 32).unwrap();
            let place = Mat4::translation(at.0, at.1, at.2);
            transform_solid(&mut body.topo, tool, &place).unwrap();
            let cut = exact(&mut body.topo, BooleanOp::Cut, body.solid, tool);
            let what = format!("turn {turn}, bubble at {at:?}");
            assert!(
                body.topo.solid(cut).unwrap().inner_shells().len() == 1,
                "{what}"
            );
            let report = validate::validate_solid(&body.topo, cut).unwrap();
            assert!(report.is_valid(), "{what}: {:?}", report.issues);
            let got = measure::solid_volume(&body.topo, cut, 0.01).unwrap();
            assert!((got - left).abs() < 1e-9 * left, "{what}: {got} for {left}");
            let mesh = tessellate::tessellate_solid(&body.topo, cut, 0.02).unwrap();
            assert!(tessellate::is_watertight(&mesh), "{what}");
            let middle = remus_check::classify::classify_point(
                &body.topo,
                cut,
                Point3::new(at.0, at.1, at.2),
                &remus_check::classify::ClassifyOptions::default(),
            );
            let outside = remus_check::classify::PointClassification::Outside;
            assert!(middle.unwrap() == outside, "{what}");
        }
    }
}
