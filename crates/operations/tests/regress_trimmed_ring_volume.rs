//! `solid_volume` of ring segments that a cut has trimmed, and of a bored
//! prism whose top a tangent tool has split, against closed forms (#2916).
//!
//! The rims of a partial revolve are NURBS arcs. After a cut the walls were
//! read as their whole rectangle, over the angles of the whole arc and not of
//! the part the edge still uses, and the flat ends came from their own mesh,
//! which walked a rim stored against its curve the wrong way and folded back
//! over itself. A quarter ring cut along a chord read 62 % heavy.
//!
//! The bored prism's top is split along a line that crosses the bore, as a
//! tangent tool left it. One of the pieces keeps the bore as a whole hole
//! although it only borders half of it, and its own mesh covers twice its
//! area. The boolean no longer gives such a body, so it is made here.
//!
//! A full rim split into a few trims of unequal length leaves a wide gap
//! between its angles, and a tapered wall was read as only a part of the turn.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_check::properties::{PropertiesOptions, solid_properties};
use remus_geometry::convert::curve_to_nurbs::circle_to_nurbs;
use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::extrude::extrude;
use remus_operations::heal::unify_faces;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cone, make_cylinder};
use remus_operations::revolve::revolve;
use remus_operations::tessellate::tessellate;
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::builder::{make_face_from_wire, make_polygon_wire};
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

const DEFLECTION: f64 = 1e-3;

fn polygon(topo: &mut Topology, corners: &[Point3]) -> FaceId {
    let wire = make_polygon_wire(topo, corners, 1e-7).unwrap();
    make_face_from_wire(topo, wire).unwrap()
}

fn block(topo: &mut Topology, lo: [f64; 3], hi: [f64; 3]) -> SolidId {
    let solid = make_box(topo, hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]).unwrap();
    transform_solid(topo, solid, &Mat4::translation(lo[0], lo[1], lo[2])).unwrap();
    solid
}

/// A ring 8 high with a bore of radius 6, turned from the x axis towards y.
#[derive(Clone, Copy)]
struct Ring {
    degrees: f64,
    /// Its outer radius at the bottom and at the top.
    outer: [f64; 2],
}

const STRAIGHT: [f64; 2] = [10.0, 10.0];
const TAPERED: [f64; 2] = [12.0, 9.0];

impl Ring {
    fn build(self, topo: &mut Topology) -> SolidId {
        let corners = [
            (6.0, 0.0),
            (self.outer[0], 0.0),
            (self.outer[1], 8.0),
            (6.0, 8.0),
        ];
        let profile = polygon(topo, &corners.map(|(x, z)| Point3::new(x, 0.0, z)));
        let (origin, axis) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        revolve(topo, profile, origin, axis, self.degrees.to_radians()).unwrap()
    }

    fn outer_at(self, z: f64) -> f64 {
        (self.outer[1] - self.outer[0]).mul_add(z / 8.0, self.outer[0])
    }

    /// The area at height `z` between the x axis and the line at `y`, which
    /// has to cross the ring before its other end begins.
    fn area_below(self, z: f64, y: f64) -> f64 {
        let slice = |r: f64| {
            let x = r.mul_add(r, -(y * y)).sqrt();
            0.5 * y.mul_add(x, r * r * (y / r).asin())
        };
        slice(self.outer_at(z)) - slice(6.0)
    }

    fn area(self, z: f64) -> f64 {
        0.5 * self.degrees.to_radians() * self.outer_at(z).mul_add(self.outer_at(z), -36.0)
    }
}

/// Simpson's rule, far finer than the comparisons need for these areas.
fn integral(from: f64, to: f64, area: impl Fn(f64) -> f64) -> f64 {
    const STEPS: u32 = 400;
    let h = (to - from) / f64::from(STEPS);
    let sum: f64 = (0..=STEPS)
        .map(|i| {
            let weight = match i {
                0 | STEPS => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * area(f64::from(i).mul_add(h, from))
        })
        .sum();
    sum * h / 3.0
}

fn assert_close(got: f64, want: f64, what: &str) {
    assert!(
        (got / want - 1.0).abs() < 1e-8,
        "{what}: {got:.9}, expected {want:.9}"
    );
}

/// Both volumes, as built, turned and moved, and scaled.
fn assert_volume(topo: &Topology, solid: SolidId, want: f64, what: &str) {
    let placed = Mat4::translation(130.0, -70.0, 45.0) * Mat4::rotation_x(0.7);
    for (frame, scale) in [
        (Mat4::identity(), 1.0),
        (placed * Mat4::rotation_z(1.1), 1.0),
        (Mat4::scale(0.1, 0.1, 0.1), 0.1_f64),
        (Mat4::scale(20.0, 20.0, 20.0), 20.0),
    ] {
        let mut topo = topo.clone();
        transform_solid(&mut topo, solid, &frame).unwrap();
        let want = want * scale.powi(3);
        let exact = solid_properties(&topo, solid, &PropertiesOptions::default())
            .unwrap()
            .mass;
        assert_close(exact, want, &format!("{what} x{scale}, exact"));
        let volume = solid_volume(&topo, solid, DEFLECTION * scale).unwrap();
        assert_close(volume, want, &format!("{what} x{scale}"));
    }
}

/// Both sides of the ring at a cutter.
fn assert_parts(ring: Ring, cutter: impl Fn(&mut Topology) -> SolidId, inside: f64, what: &str) {
    let whole = integral(0.0, 8.0, |z| ring.area(z));
    for (op, want) in [
        (BooleanOp::Cut, whole - inside),
        (BooleanOp::Intersect, inside),
    ] {
        let what = format!("{what}, {} degrees, {:?}, {op:?}", ring.degrees, ring.outer);
        let mut topo = Topology::new();
        let body = ring.build(&mut topo);
        let tool = cutter(&mut topo);
        let part = boolean(&mut topo, op, body, tool).unwrap();
        assert_volume(&topo, part, want, &what);
    }
}

fn rings(degrees: &[f64]) -> impl Iterator<Item = Ring> {
    degrees
        .iter()
        .flat_map(|&degrees| [STRAIGHT, TAPERED].map(|outer| Ring { degrees, outer }))
}

#[test]
fn a_ring_segment_cut_along_a_chord() {
    for ring in rings(&[40.0, 90.0, 150.0]) {
        let below = integral(0.0, 8.0, |z| ring.area_below(z, 2.0));
        let cutter = |topo: &mut Topology| block(topo, [0.0, -20.0, -1.0], [20.0, 2.0, 9.0]);
        assert_parts(ring, cutter, below, "chord");
    }
}

#[test]
fn a_ring_segment_with_a_stepped_rim() {
    for ring in rings(&[40.0, 90.0]) {
        let slot = integral(4.0, 8.0, |z| {
            ring.area_below(z, 3.0) - ring.area_below(z, 1.0)
        });
        let cutter = |topo: &mut Topology| block(topo, [0.0, 1.0, 4.0], [20.0, 3.0, 9.0]);
        assert_parts(ring, cutter, slot, "slot");
    }
}

#[test]
fn a_ring_segment_cut_at_an_angle() {
    let lean = 0.3_f64;
    for ring in rings(&[40.0, 90.0]) {
        let beyond = integral(0.0, 8.0, |z| {
            ring.area(z) - ring.area_below(z, z.mul_add(-lean.tan(), 3.0))
        });
        let cutter = |topo: &mut Topology| {
            let tool = block(topo, [-20.0, 0.0, -20.0], [20.0, 30.0, 20.0]);
            let place = Mat4::translation(0.0, 3.0, 0.0) * Mat4::rotation_x(lean);
            transform_solid(topo, tool, &place).unwrap();
            tool
        };
        assert_parts(ring, cutter, beyond, "lean");
    }
}

/// The area of a face's own mesh.
fn mesh_area(topo: &Topology, face: FaceId) -> f64 {
    let mesh = tessellate(topo, face, DEFLECTION).unwrap();
    mesh.indices
        .chunks_exact(3)
        .map(|corners| {
            let [a, b, c] = [0, 1, 2].map(|k: usize| mesh.positions[corners[k] as usize]);
            0.5 * (b - a).cross(c - a).length()
        })
        .sum()
}

/// The flat ends themselves: a rim's trim runs against its curve in some.
#[test]
fn a_trimmed_flat_end_is_meshed_once_over() {
    for degrees in [40.0, 90.0, 150.0] {
        let ring = Ring {
            degrees,
            outer: STRAIGHT,
        };
        let below = ring.area_below(0.0, 2.0);
        for (op, want) in [
            (BooleanOp::Intersect, below),
            (BooleanOp::Cut, ring.area(0.0) - below),
        ] {
            let mut topo = Topology::new();
            let body = ring.build(&mut topo);
            let tool = block(&mut topo, [0.0, -20.0, -1.0], [20.0, 2.0, 9.0]);
            let part = boolean(&mut topo, op, body, tool).unwrap();
            let along_the_axis = |normal: &Vec3| normal.z().abs() > 0.5;
            let covered: f64 = solid_faces(&topo, part)
                .unwrap()
                .into_iter()
                .filter(|&face| {
                    matches!(
                        topo.face(face).unwrap().surface(),
                        FaceSurface::Plane { normal, .. } if along_the_axis(normal)
                    )
                })
                .map(|face| mesh_area(&topo, face))
                .sum();
            assert!(
                (covered / (2.0 * want) - 1.0).abs() < 2e-3,
                "{degrees} degrees, {op:?}: both ends cover {covered:.4} of {:.4}",
                2.0 * want
            );
        }
    }
}

/// The faces of each wall merged into one, whose rim is then a single arc. Past
/// two thirds of a turn it was read as the whole one.
#[test]
fn a_ring_segment_with_its_walls_merged() {
    for ring in rings(&[180.0, 250.0, 270.0, 340.0]) {
        let mut topo = Topology::new();
        let whole = ring.build(&mut topo);
        let tool = block(&mut topo, [0.0, -0.1, -1.0], [20.0, 2.0, 9.0]);
        let mut cut_topo = topo.clone();
        let cut = boolean(&mut cut_topo, BooleanOp::Cut, whole, tool).unwrap();
        let area = integral(0.0, 8.0, |z| ring.area(z));
        let below = integral(0.0, 8.0, |z| ring.area_below(z, 2.0));
        for (topo, solid, want) in [(topo, whole, area), (cut_topo, cut, area - below)] {
            let mut topo = topo;
            assert!(unify_faces(&mut topo, solid).unwrap() > 0);
            let what = format!("merged, {} degrees, {:?}", ring.degrees, ring.outer);
            assert_volume(&topo, solid, want, &what);
        }
    }
}

/// Splits the prism's top along the x axis from corner to corner, straight
/// across the bore, which stays whole in the part on the `side` of `y`.
fn split_top(topo: &mut Topology, prism: SolidId, side: f64) {
    let top = solid_faces(topo, prism)
        .unwrap()
        .into_iter()
        .find(|&face| {
            let outer = topo.wire(topo.face(face).unwrap().outer_wire()).unwrap();
            outer.edges().iter().all(|run| {
                let start = topo.edge(run.edge()).unwrap().start();
                topo.vertex(start).unwrap().point().z() > 8.9
            })
        })
        .unwrap();
    let face = topo.face(top).unwrap().clone();
    let runs = topo.wire(face.outer_wire()).unwrap().edges().to_vec();
    let from = |run: &OrientedEdge| {
        let edge = topo.edge(run.edge()).unwrap();
        run.oriented_start(edge)
    };
    let corners = [10.0, -10.0].map(|x| {
        let at = Point3::new(x, 0.0, 9.0);
        let near = |run: &&OrientedEdge| (topo.vertex(from(run)).unwrap().point() - at).length();
        from(runs.iter().find(|run| near(run) < 1e-6).unwrap())
    });
    // Each half runs from one corner to the other, and back along the line.
    let halves = [corners, [corners[1], corners[0]]].map(|[first, last]| {
        let start = runs.iter().position(|run| from(run) == first).unwrap();
        let around = runs.iter().cycle().skip(start);
        let half = around.enumerate();
        half.take_while(|(at, run)| *at == 0 || from(run) != last)
            .map(|(_, run)| *run)
            .collect::<Vec<_>>()
    });
    let y_of = |half: &[OrientedEdge]| topo.vertex(from(&half[1])).unwrap().point().y();
    let bored = usize::from(y_of(&halves[0]) * side < 0.0);
    let line = topo.add_edge(Edge::new(corners[0], corners[1], EdgeCurve::Line));
    let wires = [0, 1].map(|half| {
        let mut runs = halves[half].clone();
        runs.push(OrientedEdge::new(line, half == 1));
        topo.add_wire(Wire::new(runs, true).unwrap())
    });
    topo.set_face_boundary_wires(top, wires[bored], face.inner_wires().to_vec())
        .unwrap();
    let mut other = Face::new(wires[1 - bored], Vec::new(), face.surface().clone());
    other.set_reversed(face.is_reversed());
    let other = topo.add_face(other);
    let mut faces = solid_faces(topo, prism).unwrap();
    faces.push(other);
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    topo.solid_mut(prism).unwrap().set_outer_shell(shell);
}

/// The tool only touches the top, so the prism keeps its volume. A wide bore is
/// larger than the piece of the top it is left whole in.
#[test]
fn a_bored_prism_split_along_a_tangent_line() {
    let hexagon = [
        (10.0, 0.0),
        (5.0, 9.0),
        (-5.0, 9.0),
        (-10.0, 0.0),
        (-5.0, -9.0),
        (5.0, -9.0),
    ];
    for (radius, off) in [(5.0_f64, 1.0), (7.0, 0.0), (8.5, 0.0)] {
        let mut topo = Topology::new();
        let profile = polygon(&mut topo, &hexagon.map(|(x, y)| Point3::new(x, y, 0.0)));
        let prism = extrude(&mut topo, profile, Vec3::new(0.0, 0.0, 1.0), 9.0).unwrap();
        let bore = make_cylinder(&mut topo, radius, 30.0).unwrap();
        transform_solid(&mut topo, bore, &Mat4::translation(0.0, off, -10.0)).unwrap();
        let bored = boolean(&mut topo, BooleanOp::Cut, prism, bore).unwrap();
        let want = 9.0 * (radius * radius).mul_add(-PI, 270.0);
        assert_volume(&topo, bored, want, &format!("bored {radius}"));
        for side in [-1.0, 1.0] {
            let mut topo = topo.clone();
            split_top(&mut topo, bored, side);
            let what = format!("bored {radius}, split with the bore on side {side}");
            assert_volume(&topo, bored, want, &what);
        }
        for x in [0.0, 1.0, 3.0] {
            let mut topo = topo.clone();
            let tool = make_cylinder(&mut topo, 8.0, 39.0).unwrap();
            let place = Mat4::translation(x, 0.0, 17.0) * Mat4::rotation_y(FRAC_PI_2);
            transform_solid(&mut topo, tool, &place).unwrap();
            // Refused, or a sound body: never one whose top runs across its bore.
            let what = format!("bored {radius}, touched from x = {x}");
            match boolean(&mut topo, BooleanOp::Cut, bored, tool) {
                Err(OperationsError::ExactOnlyUnattainable { .. }) => {
                    assert_volume(&topo, bored, want, &what);
                }
                Err(other) => unreachable!("{what}: {other}"),
                Ok(touched) => {
                    let report = validate_solid(&topo, touched).unwrap();
                    assert!(report.is_valid(), "{what}: {report:?}");
                    assert_volume(&topo, touched, want, &what);
                }
            }
        }
    }
}

/// Splits a full rim into arcs of these angles, each a trim of a longer curve
/// that runs on past its end.
fn split_rim(topo: &mut Topology, solid: SolidId, rim: (EdgeId, &Circle3D), degrees: &[f64]) {
    let (rim, circle) = rim;
    let last = topo.edge(rim).unwrap().end();
    let (mut start, mut at) = (last, 0.0);
    let first = circle.project(topo.vertex(start).unwrap().point());
    let mut pieces = Vec::new();
    for (index, part) in degrees.iter().enumerate() {
        let next = at + part.to_radians();
        let end = if index + 1 == degrees.len() {
            last
        } else {
            topo.add_vertex(Vertex::new(circle.evaluate(first + next), 1e-7))
        };
        let past = (TAU - next + at) * 0.6;
        let curve = circle_to_nurbs(circle, first + at, first + next + past).unwrap();
        // Where the curve has turned that far.
        let (low, high) = curve.domain();
        let (mut before, mut after) = (low, high);
        for _ in 0..100 {
            let middle = f64::midpoint(before, after);
            let turned = circle.project(curve.evaluate(middle)) - first - at;
            if turned.rem_euclid(TAU) < next - at {
                before = middle;
            } else {
                after = middle;
            }
        }
        let mut piece = Edge::new(start, end, EdgeCurve::NurbsCurve(curve));
        piece.set_trim(Some((low, before)));
        pieces.push(topo.add_edge(piece));
        (start, at) = (end, next);
    }
    for face in solid_faces(topo, solid).unwrap() {
        let id = topo.face(face).unwrap().outer_wire();
        let wire = topo.wire(id).unwrap().clone();
        let mut uses = Vec::new();
        for oriented in wire.edges() {
            if oriented.edge() != rim {
                uses.push(*oriented);
            } else if oriented.is_forward() {
                uses.extend(pieces.iter().map(|&piece| OrientedEdge::new(piece, true)));
            } else {
                let back = pieces.iter().rev();
                uses.extend(back.map(|&piece| OrientedEdge::new(piece, false)));
            }
        }
        let wire = Wire::new(uses, wire.is_closed()).unwrap();
        topo.replace_boundary_wire(id, wire).unwrap();
    }
}

/// One rim or both, on a cylinder, a frustum, and cones with their apex up and
/// down.
#[test]
fn a_round_body_with_its_rims_split_unevenly() {
    for (low, high) in [(10.0, 10.0), (12.0, 10.0), (12.0, 0.0), (0.0, 12.0)] {
        let want = PI * 8.0 / 3.0 * f64::mul_add(low, low + high, high * high);
        for degrees in [&[10.0, 350.0][..], &[330.0, 30.0], &[5.0, 5.0, 350.0]] {
            for split in [&[0][..], &[1], &[0, 1]] {
                let mut topo = Topology::new();
                let solid = if f64::abs(low - high) < 1e-9 {
                    make_cylinder(&mut topo, low, 8.0).unwrap()
                } else {
                    make_cone(&mut topo, low, high, 8.0).unwrap()
                };
                let edges = solid_edges(&topo, solid).unwrap().into_iter();
                let rims: Vec<_> = edges
                    .filter_map(|edge| match topo.edge(edge).unwrap().curve() {
                        EdgeCurve::Circle(circle) => Some((edge, circle.clone())),
                        _ => None,
                    })
                    .collect();
                for (rim, circle) in split.iter().filter_map(|&at| rims.get(at)) {
                    split_rim(&mut topo, solid, (*rim, circle), degrees);
                }
                let what = format!("{low} to {high}, rims {split:?} split in {degrees:?}");
                assert_volume(&topo, solid, want, &what);
            }
        }
    }
}
