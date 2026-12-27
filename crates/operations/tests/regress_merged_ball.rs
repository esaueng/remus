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
use remus_math::surfaces::{CylindricalSurface, SphericalSurface, ToroidalSurface};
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

/// `solid` with every loop run the other way, as a solid extruded against its
/// profile's normal stores them.
fn wound_the_other_way(topo: &mut Topology, solid: SolidId) -> SolidId {
    let mut turned = Vec::new();
    for face in solid_faces(topo, solid).unwrap() {
        let face = topo.face(face).unwrap().clone();
        let mut wires = Vec::new();
        for &wire in std::iter::once(&face.outer_wire()).chain(face.inner_wires()) {
            let mut uses = topo.wire(wire).unwrap().edges().to_vec();
            uses.reverse();
            for used in &mut uses {
                *used = OrientedEdge::new(used.edge(), !used.is_forward());
            }
            wires.push(topo.add_wire(Wire::new(uses, true).unwrap()));
        }
        let inner = wires.split_off(1);
        let mut copy = Face::new(wires[0], inner, face.surface().clone());
        copy.set_reversed(face.is_reversed());
        turned.push(topo.add_face(copy));
    }
    in_one_shell(topo, turned)
}

fn in_one_shell(topo: &mut Topology, faces: Vec<FaceId>) -> SolidId {
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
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

    fn wind_the_other_way(&mut self) {
        self.solid = wound_the_other_way(&mut self.topo, self.solid);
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

/// The round wall of a [`capped_body`].
#[derive(Clone, Copy, Debug, PartialEq)]
enum Wall {
    /// A cylinder.
    Straight,
    /// The outside of a ring round the axis.
    Bulge(Parts),
    /// The inside of one.
    Waist(Parts),
}

/// How the band of a ring is stored.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Parts {
    /// Closed along a seam round the tube.
    Seam,
    /// Between its two rims alone.
    Rims,
    /// The same, with a slit from one rim part of the way to the other.
    Slit,
    /// Two sectors, 135 and 225 degrees of it.
    Sectors,
}

/// A body of a round wall from `-half` to `half` on the x axis and a ball face
/// beyond each of its rims, the lesser part of the ball or the `wide` one, with
/// the wall's faces and their area. Its loops run as the kernel runs them or,
/// `turned`, the other way.
fn capped_body(
    topo: &mut Topology,
    wall: Wall,
    half: f64,
    wide: bool,
    turned: bool,
) -> (SolidId, Vec<FaceId>, f64) {
    let axis = Vec3::new(1.0, 0.0, 0.0);
    let middle = Point3::new(0.0, 0.0, 0.0);
    let radius = (BALL * BALL * 0.75).sqrt();
    let (parts, waist) = match wall {
        Wall::Straight => (Parts::Seam, false),
        Wall::Bulge(parts) => (parts, false),
        Wall::Waist(parts) => (parts, true),
    };
    let starts = match parts {
        Parts::Sectors => vec![0.0, 0.75 * PI],
        Parts::Seam | Parts::Rims | Parts::Slit => vec![0.0],
    };
    // The rims' vertices, and the arcs from each of them to the next.
    let (mut corners, mut arcs) = (vec![], vec![]);
    for x in [-half, half] {
        let rim = Circle3D::new(middle + axis * x, axis, radius).unwrap();
        let on: Vec<_> = starts
            .iter()
            .map(|&u| topo.add_vertex(Vertex::new(rim.evaluate(u), 1e-7)))
            .collect();
        let run = (0..on.len()).map(|k| {
            let mut arc = Edge::new(
                on[k],
                on[(k + 1) % on.len()],
                EdgeCurve::Circle(rim.clone()),
            );
            arc.set_trim(Some((starts[k], *starts.get(k + 1).unwrap_or(&TAU))));
            topo.add_edge(arc)
        });
        arcs.push(run.collect::<Vec<_>>());
        corners.push(on);
    }
    // The tube's middle lies this far off the rims, inside them or outside.
    let off = if waist { 0.75_f64.sqrt() } else { 0.2 };
    let (tube, turn) = (half.hypot(off), half.atan2(off));
    let major = if waist { radius + off } else { radius - off };
    let (surface, area) = if wall == Wall::Straight {
        let wall = CylindricalSurface::new(middle, axis, radius).unwrap();
        (FaceSurface::Cylinder(wall), 2.0 * TAU * radius * half)
    } else {
        let ring = ToroidalSurface::with_axis(middle, major, tube, axis).unwrap();
        let lean = if waist { -tube } else { tube };
        let area = 2.0 * TAU * tube * major.mul_add(turn, lean * turn.sin());
        (FaceSurface::Torus(ring), area)
    };
    // From the one rim to the other, or `to` of that way round the tube.
    let across = |topo: &mut Topology, k: usize, to: f64| {
        let ends = [corners[0][k], corners[1][k]];
        if wall == Wall::Straight {
            return topo.add_edge(Edge::new(ends[0], ends[1], EdgeCurve::Line));
        }
        let start = topo.vertex(ends[0]).unwrap().point();
        let out = (start - (middle - axis * half)) * (1.0 / radius);
        let (towards, about) = if waist {
            (-out, axis.cross(out))
        } else {
            (out, out.cross(axis))
        };
        let round = Circle3D::new_with_ref(middle + out * major, about, tube, towards).unwrap();
        let reach = 2.0f64.mul_add(to * turn, -turn);
        let end = if to < 1.0 {
            topo.add_vertex(Vertex::new(round.evaluate(reach), 1e-7))
        } else {
            ends[1]
        };
        let mut edge = Edge::new(ends[0], end, EdgeCurve::Circle(round));
        edge.set_trim(Some((-turn, reach)));
        topo.add_edge(edge)
    };
    // Each face's loops as they run on a wall that faces out.
    let (low, high) = (&arcs[0], &arcs[1]);
    let mut walls = match parts {
        Parts::Seam => {
            let seam = across(topo, 0, 1.0);
            vec![vec![vec![
                (low[0], true),
                (seam, true),
                (high[0], false),
                (seam, false),
            ]]]
        }
        Parts::Rims => vec![vec![vec![(low[0], true)], vec![(high[0], false)]]],
        Parts::Slit => {
            let slit = across(topo, 0, 0.25);
            let slit = vec![(low[0], true), (slit, true), (slit, false)];
            vec![vec![slit, vec![(high[0], false)]]]
        }
        Parts::Sectors => {
            let [a, b] = [0, 1].map(|k| across(topo, k, 1.0));
            vec![
                vec![vec![
                    (low[0], true),
                    (b, true),
                    (high[0], false),
                    (a, false),
                ]],
                vec![vec![
                    (low[1], true),
                    (a, true),
                    (high[1], false),
                    (b, false),
                ]],
            ]
        }
    };
    let below: Vec<_> = low.iter().rev().map(|&arc| (arc, false)).collect();
    let above: Vec<_> = high.iter().map(|&arc| (arc, true)).collect();
    let mut caps = vec![below, above];
    let turn_round = |run: &mut Vec<(_, bool)>| {
        run.reverse();
        for (_, forward) in run {
            *forward = !*forward;
        }
    };
    // Inside a ring its normal points at the axis, away from the material.
    if waist != turned {
        walls.iter_mut().flatten().for_each(turn_round);
    }
    if turned {
        caps.iter_mut().for_each(turn_round);
    }
    let looped = |topo: &mut Topology, run: Vec<(_, bool)>| {
        let used = run
            .into_iter()
            .map(|(edge, on)| OrientedEdge::new(edge, on));
        topo.add_wire(Wire::new(used.collect(), true).unwrap())
    };
    let mut faces = vec![];
    for runs in walls {
        let wires: Vec<_> = runs.into_iter().map(|run| looped(topo, run)).collect();
        let mut face = Face::new(wires[0], wires[1..].to_vec(), surface.clone());
        face.set_reversed(waist);
        faces.push(topo.add_face(face));
    }
    let walls = faces.clone();
    let reach = if wide { -1.0 } else { 1.0 };
    for (cap, x) in caps.into_iter().zip([reach - half, half - reach]) {
        let ball = SphericalSurface::new(middle + axis * x, BALL).unwrap();
        let cap = looped(topo, cap);
        faces.push(topo.add_face(Face::new(cap, vec![], FaceSurface::Sphere(ball))));
    }
    (in_one_shell(topo, faces), walls, area)
}

/// A pin between two ball caps, and a bar between two balls most of which are
/// there: no flat face tells how the loops run, but the wall does. The loops of
/// a ring's band bound the rest of the ring as well, and there they are taken to
/// run as the kernel's do.
#[test]
fn ball_ends_of_a_pin_are_on_their_own_side_of_its_rims() {
    let parts = [Parts::Seam, Parts::Rims, Parts::Slit, Parts::Sectors];
    let walls = parts
        .iter()
        .flat_map(|&parts| [Wall::Bulge(parts), Wall::Waist(parts)]);
    for wall in walls.chain([Wall::Straight]) {
        let told = wall == Wall::Straight;
        let (closed, slit) = match wall {
            Wall::Straight => (true, false),
            Wall::Bulge(parts) | Wall::Waist(parts) => (
                matches!(parts, Parts::Seam | Parts::Sectors),
                parts == Parts::Slit,
            ),
        };
        for (half, wide, turned) in [0.5, 1.5].iter().flat_map(|&half| {
            [(false, false), (true, false), (false, true), (true, true)]
                .map(|(wide, turned)| (half, wide, turned))
        }) {
            if turned && !told {
                continue;
            }
            let mut topo = Topology::new();
            let (body, sides, side) = capped_body(&mut topo, wall, half, wide, turned);
            let end = TAU * BALL * if wide { BALL + 1.0 } else { BALL - 1.0 };
            let what = format!("{wall:?}, half {half}, wide {wide}, turned {turned}");
            let own: f64 = sides
                .iter()
                .map(|&face| measure::face_area(&topo, face, 0.01).unwrap())
                .sum();
            // Without a seam a band is measured as the rest of its ring where
            // the lesser part is the inner one.
            assert!(!closed || (own - side).abs() < 1e-9 * side, "{what}: {own}");
            let got = measure::solid_surface_area(&topo, body, 0.01).unwrap();
            let want = 2.0f64.mul_add(end, own);
            assert!((got - want).abs() < 1e-9 * want, "{what}: {got} for {want}");
            // The mesher takes a loop with the lesser part of its ball on the
            // left for that part, whatever its body says. By itself it leaves
            // the outside of a ring open where no seam closes it.
            let open = slit || wall == Wall::Bulge(Parts::Rims);
            if !(wide && turned || open) {
                let mesh = tessellate::tessellate_solid(&topo, body, 0.01).unwrap();
                assert!(tessellate::is_watertight(&mesh), "{what}");
            }
            // Asked about by itself, a face whose loop has the lesser part of
            // its ball on the left is taken for that part, and so is one whose
            // side nothing tells.
            if wide && (turned || !told) {
                continue;
            }
            for &face in &solid_faces(&topo, body).unwrap()[sides.len()..] {
                let got = measure::face_area(&topo, face, 0.01).unwrap();
                assert!((got - end).abs() < 1e-9 * end, "{what}: {got} for {end}");
            }
        }
    }
}

/// Two pins with ball ends in one shell, as joining bodies that do not touch
/// leaves them: each is read by its own wall, however the other's loops run.
#[test]
fn a_pin_is_read_by_its_own_wall_beside_another() {
    let ways = [false, true];
    let pairs = ways
        .iter()
        .flat_map(|&wide| ways.map(|first| (wide, first)));
    for (wide, first, second) in
        pairs.flat_map(|(wide, first)| ways.map(|second| (wide, first, second)))
    {
        let mut topo = Topology::new();
        let mut faces = vec![];
        let mut side = 0.0;
        for (turned, at) in [(first, 0.0), (second, 12.0)] {
            let (pin, _, area) = capped_body(&mut topo, Wall::Straight, 0.5, wide, turned);
            transform_solid(&mut topo, pin, &Mat4::translation(0.0, at, 0.0)).unwrap();
            faces.extend(solid_faces(&topo, pin).unwrap());
            side += area;
        }
        let both = in_one_shell(&mut topo, faces);
        let end = TAU * BALL * if wide { BALL + 1.0 } else { BALL - 1.0 };
        let want = 4.0f64.mul_add(end, side);
        let what = format!("wide {wide}, turned {first} and {second}");
        let got = measure::solid_surface_area(&topo, both, 0.01).unwrap();
        assert!((got - want).abs() < 1e-9 * want, "{what}: {got} for {want}");
    }
}

/// A block says nothing of a body in the same shell that it does not touch: not
/// of a pin, whose wall tells, nor of a lens of two balls, where nothing does.
#[test]
fn a_block_does_not_tell_a_ball_it_does_not_touch() {
    for (lens, wide, turned) in [
        (true, false, false),
        (true, false, true),
        (false, false, false),
        (false, false, true),
        (false, true, false),
        (false, true, true),
    ] {
        let mut topo = Topology::new();
        let (part, area) = if lens {
            let [a, b] = [0.0, 0.5].map(|_| primitives::make_sphere(&mut topo, BALL, 32).unwrap());
            transform_solid(&mut topo, b, &Mat4::translation(2.0, 0.0, 0.0)).unwrap();
            let lens = exact(&mut topo, BooleanOp::Intersect, a, b);
            (lens, 2.0 * TAU * BALL * (BALL - 1.0))
        } else {
            let (pin, _, side) = capped_body(&mut topo, Wall::Straight, 0.5, wide, false);
            let end = TAU * BALL * if wide { BALL + 1.0 } else { BALL - 1.0 };
            (pin, 2.0f64.mul_add(end, side))
        };
        let mut block = primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        transform_solid(&mut topo, block, &Mat4::translation(0.0, 12.0, 0.0)).unwrap();
        if turned {
            block = wound_the_other_way(&mut topo, block);
        }
        for block_first in [true, false] {
            let mut order = [part, block];
            if block_first {
                order.reverse();
            }
            let faces = order
                .map(|solid| solid_faces(&topo, solid).unwrap())
                .concat();
            let both = in_one_shell(&mut topo, faces);
            let got = measure::solid_surface_area(&topo, both, 0.01).unwrap();
            let want = area + 6.0;
            assert!(
                (got - want).abs() < 1e-9 * want,
                "lens {lens}, wide {wide}, turned {turned}, first {block_first}: {got} for {want}"
            );
        }
    }
}

/// A ball sunk halfway into the outside of a ring, whose one face is the ring
/// less the hole the ball sits in. The hole's loop bounds what was taken out as
/// well as what is left, and does not tell which part of the ball is there,
/// whether the loop goes round the ball's own axis or not.
#[test]
fn a_ring_with_one_loop_does_not_tell_a_ball_in_it() {
    let (major, minor, small) = (3.0, 1.0, 0.7);
    let mut topo = Topology::new();
    let ring = primitives::make_torus(&mut topo, major, minor, 32).unwrap();
    let ball = primitives::make_sphere(&mut topo, small, 32).unwrap();
    // The ball's own axis along the way out, clear of the rim.
    let place = Mat4::translation(major + minor, 0.0, 0.0) * Mat4::rotation_y(PI / 2.0);
    transform_solid(&mut topo, ball, &place).unwrap();
    let joined = exact(&mut topo, BooleanOp::Fuse, ring, ball);
    let ring = solid_faces(&topo, joined)
        .unwrap()
        .into_iter()
        .map(|face| topo.face(face).unwrap().clone())
        .find(|face| matches!(face.surface(), FaceSurface::Torus(_)))
        .unwrap();
    assert_eq!(ring.inner_wires().len(), 1);
    let hole = ring.inner_wires()[0];
    let mut rim = topo.wire(hole).unwrap().edges().to_vec();
    rim.reverse();
    for used in &mut rim {
        *used = OrientedEdge::new(used.edge(), !used.is_forward());
    }
    let rim = topo.add_wire(Wire::new(rim, true).unwrap());
    let rest = topo.add_face(Face::new(hole, vec![], ring.surface().clone()));
    let own = measure::face_area(&topo, rest, 0.01).unwrap();

    // At each angle round the way out, how far from it the ball meets the ring.
    let depth = |cos: f64, about: f64| {
        let sin = cos.mul_add(-cos, 1.0).sqrt();
        let x = small.mul_add(cos, major + minor);
        let y = small * sin * about.cos();
        (x.hypot(y) - major).hypot(small * sin * about.sin()) - minor
    };
    let steps = 256;
    let shown = (0..steps).map(|k| {
        let about = TAU * f64::from(k) / f64::from(steps);
        let (mut under, mut over) = (-1.0, 1.0);
        for _ in 0..60 {
            let cos = 0.5 * (under + over);
            if depth(cos, about) < 0.0 {
                under = cos;
            } else {
                over = cos;
            }
        }
        (1.0 - under) * small * small
    });
    let want = shown.sum::<f64>() * TAU / f64::from(steps);
    for axis in [Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)] {
        let middle = Point3::new(major + minor, 0.0, 0.0);
        let ball = SphericalSurface::with_axis(middle, small, axis).unwrap();
        let ball = topo.add_face(Face::new(rim, vec![], FaceSurface::Sphere(ball)));
        let body = in_one_shell(&mut topo, vec![rest, ball]);
        let got = measure::solid_surface_area(&topo, body, 0.01).unwrap() - own;
        assert!(
            (got - want).abs() < 1e-6 * want,
            "{axis:?}: {got} for {want}"
        );
    }
}

/// A sheet laid round a ball's rim, wound the other way, says nothing of the
/// ball's side of it.
#[test]
fn a_sheet_beside_a_ball_does_not_tell_its_side() {
    for sheet_first in [true, false] {
        for turned in [false, true] {
            let mut topo = Topology::new();
            let up = Vec3::new(0.0, 0.0, 1.0);
            let low = Point3::new(0.0, 0.0, -1.6);
            let [rim, brim] = [1.2, 2.2].map(|radius| {
                let circle = Circle3D::new(low, up, radius).unwrap();
                let start = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
                let mut edge = Edge::new(start, start, EdgeCurve::Circle(circle));
                edge.set_trim(Some((0.0, TAU)));
                topo.add_edge(edge)
            });
            let ring = |topo: &mut Topology, edge, forward| {
                let used = OrientedEdge::new(edge, forward != turned);
                topo.add_wire(Wire::new(vec![used], true).unwrap())
            };
            // The sheet's loops run the other way about its normal.
            let lay = |topo: &mut Topology| {
                let (outer, inner) = (ring(topo, brim, false), ring(topo, rim, true));
                let plane = FaceSurface::Plane {
                    normal: up,
                    d: low.z(),
                };
                let face = topo.add_face(Face::new(outer, vec![inner], plane));
                let sheet = topo.add_shell(Shell::new(vec![face]).unwrap());
                topo.set_shell_body_class(sheet, BodyClass::Sheet).unwrap();
            };
            if sheet_first {
                lay(&mut topo);
            }
            let ball = SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), BALL).unwrap();
            let above = ring(&mut topo, rim, true);
            let above = topo.add_face(Face::new(above, vec![], FaceSurface::Sphere(ball)));
            let below = ring(&mut topo, rim, false);
            let plane = FaceSurface::Plane {
                normal: -up,
                d: -low.z(),
            };
            let below = topo.add_face(Face::new(below, vec![], plane));
            let shell = topo.add_shell(Shell::new(vec![above, below]).unwrap());
            let solid = topo.add_solid(Solid::new(shell, vec![]));
            if !sheet_first {
                lay(&mut topo);
            }
            let want = TAU * BALL * (BALL + 1.6);
            let got = measure::face_area(&topo, above, 0.01).unwrap();
            let what = format!("sheet first {sheet_first}, turned {turned}");
            // By itself the cap is taken for the lesser part where that lies on
            // the left of its loop.
            let asked = turned || (got - want).abs() < 1e-9 * want;
            assert!(asked, "{what}: {got} for {want}");
            let want = (PI * 1.2).mul_add(1.2, want);
            let got = measure::solid_surface_area(&topo, solid, 0.01).unwrap();
            assert!((got - want).abs() < 1e-9 * want, "{what}: {got} for {want}");
        }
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
