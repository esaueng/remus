//! A planar face moved until it is flush with the face it reaches, through
//! the public `push_pull::move_faces`.
//!
//! The faces between the two planes disappear, so the topology-preserving
//! rebuild refused these moves ("swept face reaches nonadjacent face …
//! before completing the move") though each result is an ordinary body: a
//! step's lower top raised to the upper one, the upper lowered to the lower,
//! a slot's wall pushed onto the wall facing it, a slot's or pocket's floor
//! raised to the rim, a pad lowered into its plate.
//!
//! Every result is held to its closed-form volume and area, both
//! validators, a closed mesh, its exact face, edge and vertex counts and
//! ray-cast probes, at three scales and three placements. The refusals
//! (something in the way, a move past the closing, a blend beside the face,
//! a route that returns a history) leave the arena as it was.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::type_complexity
)]

mod face_move_support;

use face_move_support::{Part, SCALES, block, placements, post, prism};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::journal_ops::move_faces_journaled;
use remus_operations::multi_move::move_faces_multi;
use remus_operations::prepared_move::PreparedFaceMove;
use remus_operations::push_pull::{move_faces, move_faces_with_evolution};
use remus_topology::Topology;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};

/// A step 8 long and 5 wide, its lower top at `y = 2` over `x` 0 to 4 and
/// its upper top at `y = 6`.
const STEP: [[f64; 2]; 6] = [
    [0.0, 0.0],
    [8.0, 0.0],
    [8.0, 6.0],
    [4.0, 6.0],
    [4.0, 2.0],
    [0.0, 2.0],
];
/// A block 10 long and 6 high with a slot from `x` 3 to 7 down to `y = 2`.
const SLOT: [[f64; 2]; 8] = [
    [0.0, 0.0],
    [10.0, 0.0],
    [10.0, 6.0],
    [7.0, 6.0],
    [7.0, 2.0],
    [3.0, 2.0],
    [3.0, 6.0],
    [0.0, 6.0],
];
/// Extruded along `z` over this.
const WIDTH: [f64; 2] = [0.0, 5.0];
/// On the step's lower and upper tops.
const LOWER: [f64; 3] = [2.0, 2.0, 2.5];
const UPPER: [f64; 3] = [6.0, 6.0, 2.5];
/// On the slot's left wall and floor.
const WALL: [f64; 3] = [3.0, 4.0, 2.5];
const FLOOR: [f64; 3] = [5.0, 2.0, 2.5];

/// A part's fixture without its features.
type Base = fn(&mut Topology, f64) -> SolidId;
/// A tool's corners.
type Tool = ([f64; 3], [f64; 3]);

/// A move and what it has to come to, in the drawing.
struct Case<'a> {
    name: &'a str,
    build: &'a dyn Fn(&mut Topology, f64) -> SolidId,
    on: [f64; 3],
    distance: f64,
    volume: f64,
    area: f64,
    census: (usize, usize, usize),
    inside: &'a [[f64; 3]],
    outside: &'a [[f64; 3]],
}

impl Case<'_> {
    /// The move builds the stated body at every scale and placement, and
    /// the source is still there.
    fn builds(&self) {
        for scale in SCALES {
            for place in placements(scale) {
                let mut part = Part::new(self.name, scale, place, self.build);
                let face = part.face(self.on);
                let before = part.census(part.solid);
                let result = move_faces(&mut part.topo, part.solid, &[face], self.distance * scale)
                    .unwrap_or_else(|error| panic!("{}: {error}", part.label));
                assert_eq!(part.census(result), self.census, "{}", part.label);
                part.assert_body(result, self.volume, self.area, self.inside, self.outside);
                assert_eq!(part.census(part.solid), before, "{}", part.label);
            }
        }
    }
}

/// The move is refused at every placement, the arena unchanged; the
/// refusals' texts.
fn refused(
    name: &str,
    build: &dyn Fn(&mut Topology, f64) -> SolidId,
    on: [f64; 3],
    distance: f64,
) -> Vec<String> {
    placements(1.0)
        .into_iter()
        .map(|place| {
            let mut part = Part::new(name, 1.0, place, build);
            let face = part.face(on);
            part.refuses(|topo, solid| move_faces(topo, solid, &[face], distance))
                .to_string()
        })
        .collect()
}

fn step(topo: &mut Topology, s: f64) -> SolidId {
    prism(topo, s, &STEP, WIDTH)
}

fn slot(topo: &mut Topology, s: f64) -> SolidId {
    prism(topo, s, &SLOT, WIDTH)
}

/// `body` fused with, or cut by, `tool`.
fn with(topo: &mut Topology, op: BooleanOp, body: SolidId, tool: SolidId) -> SolidId {
    boolean(topo, op, body, tool).expect("the fixture's boolean")
}

const A_BOX: (usize, usize, usize) = (6, 12, 8);

#[test]
fn a_step_becomes_a_box_either_way() {
    Case {
        name: "the lower top raised",
        build: &step,
        on: LOWER,
        distance: 4.0,
        volume: 240.0,
        area: 236.0,
        census: A_BOX,
        inside: &[[2.0, 4.0, 2.5], [4.0, 5.9, 2.5], [0.1, 5.9, 0.1]],
        outside: &[[2.0, 6.1, 2.5], [4.0, 6.1, 2.5]],
    }
    .builds();
    Case {
        name: "the upper top lowered",
        build: &step,
        on: UPPER,
        distance: -4.0,
        volume: 80.0,
        area: 132.0,
        census: A_BOX,
        inside: &[[6.0, 1.9, 2.5], [4.0, 1.9, 2.5]],
        outside: &[[6.0, 2.1, 2.5], [4.0, 2.1, 2.5], [7.9, 5.9, 0.1]],
    }
    .builds();
}

#[test]
fn a_slot_closes_from_either_wall_or_its_floor() {
    for (name, on, distance) in [
        ("the left wall pushed across", WALL, 4.0),
        ("the right wall pushed across", [7.0, 4.0, 2.5], 4.0),
        ("the floor raised to the top", FLOOR, 4.0),
    ] {
        Case {
            name,
            build: &slot,
            on,
            distance,
            volume: 300.0,
            area: 280.0,
            census: A_BOX,
            inside: &[[5.0, 4.0, 2.5], [3.0, 5.9, 2.5], [7.0, 2.0, 0.1]],
            outside: &[[5.0, 6.1, 2.5]],
        }
        .builds();
    }
}

/// A pocket's floor is bounded by its own four walls, a pad's top by its
/// own; both leave the face around them without its hole.
#[test]
fn a_pocket_fills_and_a_pad_sinks() {
    let pocketed = |topo: &mut Topology, s: f64| {
        let body = block(topo, s, [0.0; 3], [10.0, 8.0, 5.0]);
        let tool = block(topo, s, [3.0, 2.0, 2.0], [7.0, 6.0, 6.0]);
        with(topo, BooleanOp::Cut, body, tool)
    };
    let padded = |topo: &mut Topology, s: f64| {
        let body = block(topo, s, [0.0; 3], [10.0, 8.0, 5.0]);
        let tool = block(topo, s, [3.0, 2.0, 5.0], [7.0, 6.0, 8.0]);
        with(topo, BooleanOp::Fuse, body, tool)
    };
    let inside: &[[f64; 3]] = &[[5.0, 4.0, 4.9], [3.0, 2.0, 4.9]];
    let outside: &[[f64; 3]] = &[[5.0, 4.0, 5.1]];
    Case {
        name: "a pocket's floor raised to the rim",
        build: &pocketed,
        on: [5.0, 4.0, 2.0],
        distance: 3.0,
        volume: 400.0,
        area: 340.0,
        census: A_BOX,
        inside,
        outside,
    }
    .builds();
    Case {
        name: "a pad's top lowered into the plate",
        build: &padded,
        on: [5.0, 4.0, 8.0],
        distance: -3.0,
        volume: 400.0,
        area: 340.0,
        census: A_BOX,
        inside,
        outside,
    }
    .builds();
}

/// The wall reached is taller or shorter than the one that moves, or itself
/// stepped so that only its nearer part is reached: what the move does not
/// cover stays.
#[test]
fn a_wall_that_reaches_part_of_the_far_one_leaves_the_rest() {
    let taller: [[f64; 2]; 8] = [
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 8.0],
        [7.0, 8.0],
        [7.0, 2.0],
        [3.0, 2.0],
        [3.0, 6.0],
        [0.0, 6.0],
    ];
    Case {
        name: "a taller far wall",
        build: &|topo, s| prism(topo, s, &taller, WIDTH),
        on: WALL,
        distance: 4.0,
        // 10 × 6 and 3 × 2 above it, 5 wide; a perimeter of 36.
        volume: 330.0,
        area: 2.0 * 66.0 + 36.0 * 5.0,
        census: (8, 18, 12),
        inside: &[[5.0, 4.0, 2.5], [8.0, 7.9, 2.5]],
        outside: &[[5.0, 6.1, 2.5], [6.9, 7.0, 2.5]],
    }
    .builds();
    let shorter: [[f64; 2]; 8] = [
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 4.0],
        [7.0, 4.0],
        [7.0, 2.0],
        [3.0, 2.0],
        [3.0, 6.0],
        [0.0, 6.0],
    ];
    Case {
        name: "a shorter far wall",
        build: &|topo, s| prism(topo, s, &shorter, WIDTH),
        on: WALL,
        distance: 4.0,
        volume: 5.0 * (7.0 * 6.0 + 3.0 * 4.0),
        area: 2.0 * 54.0 + 32.0 * 5.0,
        census: (8, 18, 12),
        inside: &[[5.0, 4.0, 2.5], [6.9, 5.9, 2.5]],
        outside: &[[7.1, 5.0, 2.5]],
    }
    .builds();
    let stepped: [[f64; 2]; 10] = [
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 6.0],
        [8.0, 6.0],
        [8.0, 4.0],
        [7.0, 4.0],
        [7.0, 2.0],
        [3.0, 2.0],
        [3.0, 6.0],
        [0.0, 6.0],
    ];
    let far: &dyn Fn(&mut Topology, f64) -> SolidId = &|topo, s| prism(topo, s, &stepped, WIDTH);
    Case {
        name: "a stepped far wall, its nearer part reached",
        build: far,
        on: WALL,
        distance: 4.0,
        // The block less the 1 × 2 notch that is left.
        volume: 5.0 * (60.0 - 2.0),
        area: 2.0 * 58.0 + 36.0 * 5.0,
        census: (10, 24, 16),
        inside: &[[5.0, 4.0, 2.5], [6.9, 5.9, 2.5]],
        outside: &[[7.5, 5.0, 2.5]],
    }
    .builds();
    // Past the nearer part, up to the farther.
    refused("a stepped far wall, its farther part", far, WALL, 5.0);
}

/// Two blocks of one part with a gap between them: closed, they are one
/// block, or one block with a ledge where the facing sides differ.
#[test]
fn a_gap_between_two_blocks_of_one_part_closes() {
    fn apart(upper: [f64; 2]) -> impl Fn(&mut Topology, f64) -> SolidId {
        move |topo, s| {
            let lower = block(topo, s, [0.0; 3], [10.0, 8.0, 5.0]);
            let upper = block(topo, s, [0.0, 0.0, 9.0], [upper[0], upper[1], 12.0]);
            let mut faces = solid_faces(topo, lower).unwrap();
            faces.extend(solid_faces(topo, upper).unwrap());
            let shell = topo.add_shell(Shell::new(faces).unwrap());
            topo.add_solid(Solid::new(shell, Vec::new()))
        }
    }
    let on = [5.0, 4.0, 5.0];
    Case {
        name: "two blocks alike",
        build: &apart([10.0, 8.0]),
        on,
        distance: 4.0,
        volume: 960.0,
        area: 592.0,
        census: A_BOX,
        inside: &[[5.0, 4.0, 7.0], [5.0, 4.0, 9.0], [5.0, 4.0, 5.0]],
        outside: &[[5.0, 4.0, 12.1]],
    }
    .builds();
    Case {
        name: "a shorter upper block",
        build: &apart([6.0, 8.0]),
        on,
        distance: 4.0,
        volume: 720.0 + 144.0,
        area: 2.0 * 80.0 + 36.0 * 9.0 + 28.0 * 3.0,
        census: (8, 18, 12),
        inside: &[[5.0, 4.0, 9.0], [8.0, 4.0, 8.9]],
        outside: &[[8.0, 4.0, 9.1]],
    }
    .builds();
    refused("into the upper block", &apart([10.0, 8.0]), on, 5.0);
}

/// Features the move does not reach stay as they are.
#[test]
fn features_away_from_the_move_survive() {
    let bored = |topo: &mut Topology, s: f64| {
        let body = step(topo, s);
        let tool = post(topo, s, [6.0, 3.0, -1.0], 1.0, 7.0);
        with(topo, BooleanOp::Cut, body, tool)
    };
    let pi = std::f64::consts::PI;
    Case {
        name: "a bore through the upper part",
        build: &bored,
        on: LOWER,
        distance: 4.0,
        volume: 240.0 - 5.0 * pi,
        area: 236.0 - 2.0 * pi + 10.0 * pi,
        census: (7, 15, 10),
        inside: &[[2.0, 4.0, 2.5], [4.0, 5.9, 2.5]],
        outside: &[[6.0, 3.0, 2.5], [2.0, 6.1, 2.5]],
    }
    .builds();
}

/// A split the caller placed in a face is never merged away: one the move
/// does not reach survives it, and one in a face the move would join
/// refuses.
#[test]
fn a_partition_is_kept_or_the_move_refuses() {
    /// The step with a vertex added at `at`, which parts the face it is on.
    fn split(at: usize, point: [f64; 2]) -> impl Fn(&mut Topology, f64) -> SolidId {
        move |topo, s| {
            let mut outline = STEP.to_vec();
            outline.insert(at, point);
            prism(topo, s, &outline, WIDTH)
        }
    }
    Case {
        name: "the bottom in two pieces",
        build: &split(1, [6.0, 0.0]),
        on: LOWER,
        distance: 4.0,
        volume: 240.0,
        area: 236.0,
        census: (7, 15, 10),
        inside: &[[2.0, 4.0, 2.5]],
        outside: &[[2.0, 6.1, 2.5]],
    }
    .builds();
    refused(
        "the upper top in two pieces",
        &split(3, [6.0, 6.0]),
        LOWER,
        4.0,
    );
    refused(
        "half of a split lower top",
        &split(5, [2.0, 2.0]),
        [3.0, 2.0, 2.5],
        4.0,
    );
}

/// Moves that stop short keep every face and still build, also on a part
/// turned off the axes, where the boxes of the sweep reached faces it stays
/// clear of; moves past the closing refuse.
#[test]
fn short_moves_build_and_moves_past_the_closing_refuse() {
    Case {
        name: "the lower top raised part of the way",
        build: &step,
        on: LOWER,
        distance: 3.0,
        volume: 220.0,
        area: 2.0 * 44.0 + 28.0 * 5.0,
        census: (8, 18, 12),
        inside: &[[2.0, 4.9, 2.5]],
        outside: &[[2.0, 5.1, 2.5]],
    }
    .builds();
    Case {
        name: "the wall pushed part of the way",
        build: &slot,
        on: WALL,
        distance: 3.0,
        volume: 280.0,
        area: 2.0 * 56.0 + 40.0 * 5.0,
        census: (10, 24, 16),
        inside: &[[5.9, 4.0, 2.5]],
        outside: &[[6.5, 4.0, 2.5]],
    }
    .builds();
    for (name, build, on, distance) in [
        (
            "the lower top raised past",
            &step as &dyn Fn(&mut Topology, f64) -> SolidId,
            LOWER,
            5.0,
        ),
        ("the wall pushed past", &slot, WALL, 5.0),
        ("the wall pushed out of the part", &slot, WALL, 9.0),
        ("the floor raised past", &slot, FLOOR, 5.0),
    ] {
        refused(name, build, on, distance);
    }
}

/// The shortest straight edge of `body`.
fn shortest_edge(topo: &Topology, body: SolidId) -> f64 {
    solid_edges(topo, body)
        .unwrap()
        .into_iter()
        .map(|edge| {
            let edge = topo.edge(edge).unwrap();
            let at = |vertex| topo.vertex(vertex).unwrap().point();
            (at(edge.start()) - at(edge.end())).length()
        })
        .fold(f64::INFINITY, f64::min)
}

/// The most that two faces lying the same way, joined along an edge, stand
/// apart there. Read from the difference of their stored planes, which has
/// none of the rounding a coordinate has far out.
fn widest_missing_step(topo: &Topology, body: SolidId) -> f64 {
    use remus_topology::face::FaceSurface;
    let mut on: std::collections::BTreeMap<usize, Vec<(remus_math::vec::Vec3, f64)>> =
        std::collections::BTreeMap::new();
    for face in solid_faces(topo, body).unwrap() {
        let data = topo.face(face).unwrap();
        let FaceSurface::Plane { normal, d } = data.surface() else {
            continue;
        };
        for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
            for edge in topo.wire(wire).unwrap().edges() {
                let planes = on.entry(edge.edge().index()).or_default();
                planes.push((*normal, *d));
            }
        }
    }
    let mut widest = 0.0_f64;
    for edge in solid_edges(topo, body).unwrap() {
        let Some(&[(n0, d0), (n1, d1)]) = on.get(&edge.index()).map(Vec::as_slice) else {
            continue;
        };
        if n0.dot(n1).abs() < 1.0 - 1e-12 {
            continue;
        }
        let sign = n0.dot(n1).signum();
        let data = topo.edge(edge).unwrap();
        for end in [data.start(), data.end()] {
            let p = topo.vertex(end).unwrap().point();
            let lean = (n1 * sign - n0).dot(p - remus_math::vec::Point3::new(0.0, 0.0, 0.0));
            widest = widest.max((d1.mul_add(sign, -d0) - lean).abs());
        }
    }
    widest
}

/// The rule for "flush": a move that ends within the linear tolerance
/// (1e-7) of the plane it reaches ends on it exactly, on either side of it;
/// one that ends farther off is never run together with it. It refuses, or
/// leaves the step it was asked for.
#[test]
fn a_move_is_flush_within_the_linear_tolerance_only() {
    let cases: [(&str, Base, [f64; 3], f64, f64, f64); 3] = [
        ("raised", step, LOWER, 4.0, 160.0, 20.0),
        ("lowered", step, UPPER, -4.0, 160.0, 20.0),
        ("closed", slot, WALL, 4.0, 220.0, 20.0),
    ];
    for (name, build, on, flush, volume, section) in cases {
        for place in placements(1.0) {
            for error in [2e-8, 9e-8, -2e-8, -9e-8] {
                let mut part = Part::new(name, 1.0, place, build);
                let face = part.face(on);
                let result = move_faces(&mut part.topo, part.solid, &[face], flush + error)
                    .unwrap_or_else(|refusal| panic!("{} {error:e}: {refusal}", part.label));
                assert_eq!(part.census(result), A_BOX, "{} {error:e}", part.label);
                let got =
                    remus_operations::measure::solid_volume(&part.topo, result, 1e-2).unwrap();
                let want = section.mul_add(flush, volume);
                assert!(
                    (got - want).abs() <= 1e-9 * want,
                    "{} {error:e}: volume {got}, not {want}",
                    part.label
                );
            }
            for error in [1.2e-7, 5e-7, 1e-6, 1e-5, -1.2e-7, -5e-7, -1e-6, -1e-5] {
                let mut part = Part::new(name, 1.0, place, build);
                let face = part.face(on);
                let before = part.state();
                match move_faces(&mut part.topo, part.solid, &[face], flush + error) {
                    Err(_) => assert!(part.state() == before, "{} {error:e}", part.label),
                    Ok(result) => {
                        assert!(
                            part.census(result).0 > 6 && shortest_edge(&part.topo, result) > 1e-7,
                            "{} {error:e}: the step is lost or below the tolerance",
                            part.label
                        );
                        let got = remus_operations::measure::solid_volume(&part.topo, result, 1e-2)
                            .unwrap();
                        let want = section.mul_add(flush + error, volume);
                        // To the tolerance over the moved face.
                        assert!(
                            (got - want).abs() <= 1e-7 * section,
                            "{} {error:e}: volume {got}, not {want}",
                            part.label
                        );
                    }
                }
            }
        }
    }
}

/// The band stays the linear tolerance wherever the part stands. It once
/// grew with the coordinates, to 1e-4 at 1e8, and a move 4e-5 past the upper
/// top came back as the box: the step gone, and the volume of another move.
#[test]
fn a_move_off_flush_is_never_flush_far_out() {
    let cases: [(&str, Base, [f64; 3], f64, f64); 4] = [
        ("raised", step, LOWER, 4.0, 160.0),
        ("lowered", step, UPPER, -4.0, 160.0),
        ("closed", slot, WALL, 4.0, 220.0),
        ("filled", slot, FLOOR, 4.0, 220.0),
    ];
    for (name, build, on, flush, volume) in cases {
        for far in [1e5, 1e6, 5e6, 1e7, 1e8, 2e8] {
            // The first ones are past the tolerance by less than the
            // coordinates' rounding far out: at 2e8 a plane 1.03e-7 past
            // flush is stored 8.9e-8 past it.
            for past in [1.03e-7, 1.2e-7, 2e-7, 2.4e-7, 1e-6, 1e-5, 4e-5, 1e-4] {
                let place = ("far out", face_move_support::moved_out(far));
                let mut part = Part::new(name, 1.0, place, build);
                let face = part.nearest_face(on);
                let (label, state) = (format!("{name} {past:e} past, {far:e} out"), part.state());
                let slots = part.topo.allocated_slot_count();
                // A top lowered past the other leaves a step; the rest run
                // into the face they pass.
                let distance = flush + past * flush.signum();
                match move_faces(&mut part.topo, part.solid, &[face], distance) {
                    Err(_) => {
                        assert!(part.state() == state, "{label}");
                        assert_eq!(part.topo.allocated_slot_count(), slots, "{label}");
                    }
                    Ok(result) => {
                        assert!(flush < 0.0, "{label}: built");
                        // Six faces is the box. Seven can be too: the two tops
                        // joined with no riser between them.
                        assert!(part.census(result).0 > 6, "{label}: the step is lost");
                        let gap = widest_missing_step(&part.topo, result);
                        assert!(gap <= 1e-7, "{label}: joined {gap:e} apart");
                        let got = remus_operations::measure::solid_volume(&part.topo, result, 1e-2)
                            .unwrap();
                        let want = 20.0_f64.mul_add(distance, volume);
                        // To the coordinates' rounding over the moved face.
                        assert!(
                            (got - want).abs() <= 20.0 * (1e-7 + 1e-15 * far),
                            "{label}: volume {got}, not {want}"
                        );
                    }
                }
            }
        }
    }
    // Lowered 4e-5 past the lower top at 1e8, the step is built.
    let place = ("far out", face_move_support::moved_out(1e8));
    let mut part = Part::new("the upper top lowered past", 1.0, place, step);
    let face = part.nearest_face(UPPER);
    let result = move_faces(&mut part.topo, part.solid, &[face], -4.00004).unwrap();
    assert_eq!(part.census(result), (8, 18, 12));
}

/// Where two planes lean against each other, the gap that counts is the one
/// where their faces meet: a tread leaning 5e-10 rad, met by the upper top
/// 9.9e-8 above it, is joined, though the two stand 1.01e-7 apart at the far
/// end of the step. Joined or stepped, no result leaves a riser out.
#[test]
fn a_leaning_tread_is_joined_where_the_tops_meet() {
    let leaning = |topo: &mut Topology, s: f64| {
        let mut outline = STEP;
        outline[5][1] = 1.999_999_998;
        prism(topo, s, &outline, WIDTH)
    };
    for far in [0.0, 1e6, 1e8, 2e8] {
        for past in [-9e-8, 0.0, 5e-8, 9.386_772_9e-8, 1.2e-7, 2e-7, 1e-6, 1e-4] {
            let place = ("far out", face_move_support::moved_out(far));
            let mut part = Part::new("a leaning tread", 1.0, place, leaning);
            let face = part.nearest_face(UPPER);
            let (label, state) = (format!("{past:e} past, {far:e} out"), part.state());
            match move_faces(&mut part.topo, part.solid, &[face], -4.0 - past) {
                Err(error) => {
                    // Within the tolerance by more than the stored planes'
                    // rounding, the tops always join.
                    let certain = 3e-16_f64.mul_add(far, past.abs()) < 9.5e-8;
                    assert!(!certain, "{label}: {error}");
                    assert!(part.state() == state, "{label}");
                }
                Ok(result) => {
                    let gap = widest_missing_step(&part.topo, result);
                    assert!(gap <= 1e-7, "{label}: joined {gap:e} apart");
                    let got =
                        remus_operations::measure::solid_volume(&part.topo, result, 1e-2).unwrap();
                    let want = 20.0_f64.mul_add(-past, 80.0);
                    assert!(
                        (got - want).abs() <= 20.0 * (1e-7 + 1e-15 * far),
                        "{label}: volume {got}, not {want}"
                    );
                }
            }
        }
    }
    // 2e8 out the stored planes meet 9.9e-8 apart, and the tops join.
    let place = ("far out", face_move_support::moved_out(2e8));
    let mut part = Part::new("a leaning tread", 1.0, place, leaning);
    let face = part.nearest_face(UPPER);
    let result = move_faces(&mut part.topo, part.solid, &[face], -4.000_000_093_867_729).unwrap();
    assert_eq!(part.census(result), (7, 15, 10));
}

/// A top lowered between two treads on one plane, one either side of it,
/// joins both or leaves a riser to each: the treads are two faces, though
/// their plane is one. Level treads lie 2e-5 above the top's new place;
/// leaning ones meet it within 5.97e-8 on both sides.
#[test]
fn a_top_lowered_between_two_treads_keeps_both() {
    let tee = |tops: [f64; 4]| {
        move |topo: &mut Topology, s: f64| {
            let [a, b, c, d] = tops;
            let outline = [
                [0.0, 0.0],
                [12.0, 0.0],
                [12.0, d],
                [8.0, c],
                [8.0, 6.0],
                [4.0, 6.0],
                [4.0, b],
                [0.0, a],
            ];
            prism(topo, s, &outline, WIDTH)
        }
    };
    let level = tee([2.0; 4]);
    let lean = 2.0_f64.powi(-25);
    let leaning = tee([0.0, 4.0, 8.0, 12.0].map(|x: f64| lean.mul_add(6.0 - x, 2.0)));
    let cases: [(&str, &dyn Fn(&mut Topology, f64) -> SolidId, f64, _); 4] = [
        ("level, flush", &level, 0.0, (6, 12, 8)),
        ("level, 2e-5 past", &level, 2e-5, (10, 24, 16)),
        ("level, 1e-4 past", &level, 1e-4, (10, 24, 16)),
        ("leaning", &leaning, 0.0, (8, 18, 12)),
    ];
    for (name, build, past, census) in cases {
        for far in [0.0, 1e3, 1e6] {
            let place = ("far out", face_move_support::moved_out(far));
            let mut part = Part::new(name, 1.0, place, build);
            let face = part.nearest_face([6.0, 6.0, 2.5]);
            let result = move_faces(&mut part.topo, part.solid, &[face], -4.0 - past)
                .unwrap_or_else(|error| panic!("{name}, {far:e} out: {error}"));
            assert_eq!(part.census(result), census, "{name}, {far:e} out");
            let got = remus_operations::measure::solid_volume(&part.topo, result, 1e-2).unwrap();
            let want = 20.0_f64.mul_add(-past, 120.0);
            assert!(
                (got - want).abs() <= 1e-9 * want + 1e-14 * far,
                "{name}, {far:e} out: volume {got}, not {want}"
            );
        }
    }
}

/// A block with a boss across its corner, its top lowered to just under the
/// boss's cap: the ring left standing between the two is as thin as the
/// distance says, and the body is built with it or, where the exact boolean
/// runs the two planes together, refused.
#[test]
fn a_top_lowered_just_under_a_boss_keeps_the_step() {
    let build: Base = |topo, s| {
        let body = block(topo, s, [20.0, -5.5, 0.0], [77.5, 58.0, 27.5]);
        let boss = post(topo, s, [20.0, -1.75, 0.0], 9.0, 20.0);
        with(topo, BooleanOp::Fuse, body, boss)
    };
    // The boss outside the block: its half past `x = 20` and the part of the
    // other half past `y = -5.5`, 3.75 from the axis.
    let segment = 81.0_f64.mul_add(
        (3.75_f64 / 9.0).acos(),
        -3.75 * (81.0 - 3.75 * 3.75_f64).sqrt(),
    );
    let outside = 0.5 * (81.0 * std::f64::consts::PI + segment);
    let inside = 81.0_f64.mul_add(std::f64::consts::PI, -outside);
    let top: f64 = 57.5 * 63.5;
    for place in [
        ("as built", remus_math::mat::Mat4::identity()),
        ("far out", face_move_support::moved_out(9e3)),
        ("very far out", face_move_support::moved_out(1e6)),
    ] {
        for (under, must_build) in [
            (1.2e-7, false),
            (2e-7, false),
            (1e-6, false),
            (1e-5, false),
            (4e-5, true),
            (1e-4, true),
            (1e-3, true),
            (0.1, true),
        ] {
            let mut part = Part::new("a top under a boss's cap", 1.0, place, build);
            let face = part.nearest_face([60.0, 30.0, 27.5]);
            let label = format!("{}, {under:e} under", part.label);
            let state = part.state();
            let result = match move_faces(&mut part.topo, part.solid, &[face], -7.5 - under) {
                Ok(result) => result,
                Err(error) => {
                    assert!(!must_build, "{label}: {error}");
                    assert!(part.state() == state, "{label}");
                    continue;
                }
            };
            let volume = remus_operations::measure::solid_volume(&part.topo, result, 1e-2).unwrap();
            let want = top.mul_add(20.0 - under, 20.0 * outside) + inside * under;
            assert!(
                (volume - want).abs() <= 1e-11 * want,
                "{label}: volume {volume}, not {want}"
            );
            // The block's top and the boss's cap, `under` apart.
            let level = |face| {
                let data = part.topo.face(face).unwrap();
                let normal = data.effective_plane_normal()?;
                let point = part.world([0.0, 0.0, 20.0]);
                let remus_topology::face::FaceSurface::Plane { d, normal: stored } = data.surface()
                else {
                    return None;
                };
                (normal.z() > 0.5).then(|| d * stored.z() - point.z())
            };
            let levels: Vec<f64> = solid_faces(&part.topo, result)
                .unwrap()
                .into_iter()
                .filter_map(level)
                .collect();
            for want in [0.0, -under] {
                assert!(
                    levels.iter().any(|level| (level - want).abs() < 1e-8),
                    "{label}: no face at {want:e} in {levels:?}"
                );
            }
        }
    }
}

/// A move the boxes along the axes refuse, that separating planes clear and
/// the rebuild then refuses, retires no handle slots: it used to refuse
/// before it built anything.
#[test]
fn a_cleared_move_that_does_not_build_leaves_no_slots() {
    let (_, turned) = placements(1.0)[1];
    let place = (
        "turned, very far out",
        face_move_support::moved_out(1e9) * turned,
    );
    let cases: [(&str, Base, [f64; 3], f64); 4] = [
        ("raised part of the way", step, LOWER, 399.7),
        ("lowered part of the way", step, UPPER, -399.7),
        ("pushed part of the way", slot, WALL, 399.7),
        ("floor raised part of the way", slot, FLOOR, 399.7),
    ];
    for (name, build, on, distance) in cases {
        let mut part = Part::new(name, 100.0, place, build);
        let face = part.nearest_face(on);
        part.refuses(|topo, solid| move_faces(topo, solid, &[face], distance));
        part.refuses(|topo, solid| move_faces_with_evolution(topo, solid, &[face], distance));
        part.refuses(|topo, solid| move_faces_journaled(topo, solid, &[face], distance));
        let mut prepared = PreparedFaceMove::prepare(&part.topo, part.solid, &[face]).unwrap();
        part.refuses(|topo, _| prepared.move_faces(topo, distance));
    }
}

/// Anything standing in the swept region, or in the faces the move would
/// join, refuses.
#[test]
fn anything_in_the_way_refuses() {
    let fuse = BooleanOp::Fuse;
    let cut = BooleanOp::Cut;
    let boxes: [(&str, Base, BooleanOp, Tool, [f64; 3], f64); 9] = [
        (
            "a pad on the moved face",
            step,
            fuse,
            ([1.0, 2.0, 1.0], [3.0, 3.0, 4.0]),
            [0.5, 2.0, 2.5],
            4.0,
        ),
        (
            "a pocket in the moved face",
            step,
            cut,
            ([1.0, 1.0, 1.0], [3.0, 3.0, 4.0]),
            [0.5, 2.0, 2.5],
            4.0,
        ),
        (
            "a pocket in the riser",
            step,
            cut,
            ([3.0, 3.0, 1.0], [5.0, 5.0, 4.0]),
            LOWER,
            4.0,
        ),
        (
            "a shelf off the riser",
            step,
            fuse,
            ([3.0, 3.0, 1.0], [5.0, 5.0, 4.0]),
            LOWER,
            4.0,
        ),
        (
            "a sealed cavity under the upper top",
            step,
            cut,
            ([5.0, 3.0, 1.0], [7.0, 5.0, 4.0]),
            UPPER,
            -4.0,
        ),
        (
            "a bar across the slot",
            slot,
            fuse,
            ([2.0, 3.0, 2.0], [8.0, 5.0, 3.0]),
            [3.0, 5.5, 2.5],
            4.0,
        ),
        (
            "a pocket in the wall reached",
            slot,
            cut,
            ([6.0, 3.0, 1.0], [8.0, 5.0, 4.0]),
            WALL,
            4.0,
        ),
        (
            "a rib on the slot's floor",
            slot,
            fuse,
            ([5.0, 1.0, 1.0], [6.0, 3.0, 4.0]),
            WALL,
            4.0,
        ),
        (
            "a block hanging over the lower top",
            step,
            fuse,
            ([1.0, 4.0, 1.0], [5.0, 5.0, 4.0]),
            LOWER,
            4.0,
        ),
    ];
    for (name, base, op, (min, max), on, distance) in boxes {
        refused(
            name,
            &|topo, s| {
                let body = base(topo, s);
                let tool = block(topo, s, min, max);
                with(topo, op, body, tool)
            },
            on,
            distance,
        );
    }
    // Round ones, standing across the drawing: along `z`, through the part.
    let round: [(&str, Base, BooleanOp, [f64; 2], f64, [f64; 3], f64); 3] = [
        (
            "a bore through the riser",
            step,
            cut,
            [4.0, 4.0],
            1.0,
            LOWER,
            4.0,
        ),
        (
            "a bore under the upper top",
            step,
            cut,
            [6.0, 4.0],
            1.0,
            UPPER,
            -4.0,
        ),
        (
            "a rod across the slot",
            slot,
            fuse,
            [5.0, 2.0],
            1.0,
            WALL,
            4.0,
        ),
    ];
    for (name, base, op, [x, y], radius, on, distance) in round {
        refused(
            name,
            &|topo, s| {
                let body = base(topo, s);
                let tool = post(topo, s, [x, y, 0.0], radius, 5.0);
                with(topo, op, body, tool)
            },
            on,
            distance,
        );
    }
}

/// A bridge between two blocks lowered onto its own underside would leave
/// two bodies, or a body of no thickness.
#[test]
fn a_wall_moved_through_itself_refuses() {
    let bridge: [[f64; 2]; 12] = [
        [0.0, 0.0],
        [3.0, 0.0],
        [3.0, 4.0],
        [7.0, 4.0],
        [7.0, 0.0],
        [10.0, 0.0],
        [10.0, 8.0],
        [7.0, 8.0],
        [7.0, 6.0],
        [3.0, 6.0],
        [3.0, 8.0],
        [0.0, 8.0],
    ];
    let build: &dyn Fn(&mut Topology, f64) -> SolidId = &|topo, s| prism(topo, s, &bridge, WIDTH);
    refused(
        "a bridge lowered onto its underside",
        build,
        [5.0, 6.0, 2.5],
        -2.0,
    );
    refused(
        "a bridge lowered past its underside",
        build,
        [5.0, 6.0, 2.5],
        -3.0,
    );
    // Raised flush with the blocks, it fills the slot above it.
    Case {
        name: "a bridge raised to the tops",
        build,
        on: [5.0, 6.0, 2.5],
        distance: 2.0,
        volume: 5.0 * (80.0 - 16.0),
        area: 2.0 * 64.0 + 44.0 * 5.0,
        census: (10, 24, 16),
        inside: &[[5.0, 7.9, 2.5]],
        outside: &[[5.0, 3.9, 2.5]],
    }
    .builds();
}

/// A large part a kilometre and more out, where its coordinates round to
/// 1e-10: the exact boolean may refuse there, and never returns another
/// body.
#[test]
fn a_flush_move_very_far_out_is_right_or_refused() {
    for far in [9e4, 3e5, 1e6, 1e7] {
        for (_, turn) in placements(1.0).into_iter().take(2) {
            let place = ("very far out", face_move_support::moved_out(far) * turn);
            let mut part = Part::new("the lower top raised", 100.0, place, step);
            let face = part.face(LOWER);
            let before = part.state();
            match move_faces(&mut part.topo, part.solid, &[face], 400.0) {
                Err(_) => assert!(part.state() == before, "{}, {far}", part.label),
                Ok(result) => {
                    assert_eq!(part.census(result), A_BOX, "{}, {far}", part.label);
                    let volume =
                        remus_operations::measure::solid_volume(&part.topo, result, 1.0).unwrap();
                    assert!((volume / 2.4e8 - 1.0).abs() < 1e-7, "{}, {far}", part.label);
                }
            }
        }
    }
}

/// A blend on an edge the move takes away, or on one of the faces it joins.
#[test]
fn a_blend_beside_the_move_refuses() {
    /// The edge of `solid` along `z` through `(x, y)`.
    fn along_z(topo: &Topology, solid: SolidId, [x, y]: [f64; 2]) -> remus_topology::edge::EdgeId {
        solid_edges(topo, solid)
            .unwrap()
            .into_iter()
            .find(|&edge| {
                let edge = topo.edge(edge).unwrap();
                [edge.start(), edge.end()].iter().all(|&vertex| {
                    let point = topo.vertex(vertex).unwrap().point();
                    (point.x() - x).abs() < 1e-9 && (point.y() - y).abs() < 1e-9
                })
            })
            .expect("the edge")
    }
    let cases: [(&str, Base, [f64; 2], [f64; 3], f64); 4] = [
        ("the step's inner corner", step, [4.0, 2.0], LOWER, 4.0),
        ("the step's outer corner", step, [4.0, 6.0], LOWER, 4.0),
        ("the slot's floor corner", slot, [7.0, 2.0], WALL, 4.0),
        ("the slot's far lip", slot, [7.0, 6.0], WALL, 4.0),
    ];
    for (name, base, corner, on, distance) in cases {
        for round in [true, false] {
            let build = |topo: &mut Topology, s: f64| {
                let body = base(topo, s);
                let edge = along_z(topo, body, corner);
                if round {
                    remus_operations::blend_ops::fillet_v2(topo, body, &[edge], 0.5)
                        .unwrap()
                        .solid
                } else {
                    remus_operations::blend_ops::chamfer_v2(topo, body, &[edge], 0.5, 0.5)
                        .unwrap()
                        .solid
                }
            };
            let name = format!("{name}, {}", if round { "rounded" } else { "chamfered" });
            for place in placements(1.0) {
                let mut part = Part::new(&name, 1.0, place, build);
                let face = part.face(on);
                // The blend routes remove and rebuild the round in the
                // caller's arena before they refuse.
                part.refuses_after_a_rebuild(|topo, solid| {
                    move_faces(topo, solid, &[face], distance)
                });
            }
        }
    }
}

/// The step with every plane written as a spline surface: not a planar face
/// to move, whatever it traces.
#[test]
fn a_face_on_a_spline_surface_refuses() {
    refused(
        "a step on spline surfaces",
        &|topo, s| {
            let body = step(topo, s);
            remus_heal::custom::convert_to_bspline::convert_solid_to_bspline(topo, body).unwrap();
            body
        },
        LOWER,
        4.0,
    );
}

/// The result does not keep the source's faces, so every route that returns
/// a history (or moves several faces) refuses, as it did.
#[test]
fn routes_with_a_history_refuse_a_flush_move() {
    for place in placements(1.0) {
        let mut part = Part::new("history", 1.0, place, step);
        let face = part.face(LOWER);
        part.refuses(|topo, solid| move_faces_with_evolution(topo, solid, &[face], 4.0));
        part.refuses(|topo, solid| move_faces_journaled(topo, solid, &[face], 4.0));
        part.refuses(|topo, solid| move_faces_multi(topo, solid, &[face], &[4.0]));
        let mut prepared = PreparedFaceMove::prepare(&part.topo, part.solid, &[face]).unwrap();
        part.refuses(|topo, _| prepared.move_faces(topo, 4.0));
        part.refuses(|topo, _| prepared.move_faces_journaled(topo, 4.0));
        // Short of it they build, on a turned part too, each face its own.
        let moved =
            move_faces_with_evolution(&mut part.topo, part.solid, &[face], 3.0).expect("short");
        assert!(moved.evolution.unresolved.is_empty(), "{}", part.label);
        assert_eq!(moved.evolution.modified.len(), 8, "{}", part.label);
        assert!(
            moved
                .evolution
                .modified
                .values()
                .all(|images| images.len() == 1),
            "{}",
            part.label
        );
        assert_eq!(solid_faces(&part.topo, moved.solid).unwrap().len(), 8);
    }
}
