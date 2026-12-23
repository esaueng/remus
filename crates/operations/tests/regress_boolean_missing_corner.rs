//! Exact booleans that lost a face, took in too much or left out an edge,
//! though closed and mostly valid: each lacked a corner or an edge that its
//! operands plainly make, or had faces that disagree on an edge. Every result
//! has the volume its shapes say, or is refused.

#![allow(clippy::panic, clippy::unwrap_used, clippy::expect_used)]

use std::f64::consts::{FRAC_PI_2, PI};

use remus_check::properties::{PropertiesOptions, solid_properties};
use remus_math::compact_sort::CompactSort;
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::extrude::extrude;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder, make_sphere, make_torus};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::builder::make_polygon_wire;
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;

/// A piece of a body that a line crosses once.
#[derive(Clone, Copy, Debug)]
enum Part {
    /// Between two corners.
    Block([f64; 3], [f64; 3]),
    /// About a centre.
    Ball([f64; 3], f64),
    /// Up from a point along `z`.
    Rod([f64; 3], f64, f64),
}
use Part::{Ball, Block, Rod};

type Run = Option<(f64, f64)>;

impl Part {
    fn make(self, topo: &mut Topology) -> SolidId {
        let (solid, at) = match self {
            Block(from, to) => {
                let [x, y, z] = [0, 1, 2].map(|i| to[i] - from[i]);
                (make_box(topo, x, y, z).unwrap(), from)
            }
            Ball(at, r) => (make_sphere(topo, r, 32).unwrap(), at),
            Rod(at, r, h) => (make_cylinder(topo, r, h).unwrap(), at),
        };
        transform_solid(topo, solid, &Mat4::translation(at[0], at[1], at[2])).unwrap();
        solid
    }

    /// The run of the line `o + s d` inside.
    fn run(self, o: [f64; 3], d: [f64; 3]) -> Run {
        let all = (f64::NEG_INFINITY, f64::INFINITY);
        let slab = |k: usize, from: f64, to: f64| {
            if d[k].abs() < 1e-12 {
                return (o[k] > from && o[k] < to).then_some(all);
            }
            let (a, b) = ((from - o[k]) / d[k], (to - o[k]) / d[k]);
            Some((a.min(b), a.max(b)))
        };
        // Within `r` of a point, in the first `n` coordinates.
        let round = |n: usize, at: [f64; 3], r: f64| {
            let dot = |x: &dyn Fn(usize) -> f64, y: &dyn Fn(usize) -> f64| -> f64 {
                (0..n).map(|i| x(i) * y(i)).sum()
            };
            let (along, off) = (|i: usize| d[i], |i: usize| o[i] - at[i]);
            let (a, b) = (dot(&along, &along), dot(&along, &off));
            let c = dot(&off, &off) - r * r;
            if a < 1e-12 {
                return (c < 0.0).then_some(all);
            }
            let root = b * b - a * c;
            (root > 0.0).then(|| ((-b - root.sqrt()) / a, (-b + root.sqrt()) / a))
        };
        let both = |x: Run, y: Run| {
            let ((a, b), (c, d)) = (x?, y?);
            (a.max(c) < b.min(d)).then_some((a.max(c), b.min(d)))
        };
        match self {
            Block(from, to) => {
                let [x, y, z] = [0, 1, 2].map(|k| slab(k, from[k], to[k]));
                both(both(x, y), z)
            }
            Ball(at, r) => round(3, at, r),
            Rod(at, r, h) => both(round(2, at, r), slab(2, at[2], at[2] + h)),
        }
    }
}

/// Parts run together, and one more turned about the origin.
struct Scene {
    name: &'static str,
    one: Vec<Part>,
    two: Part,
    turn: [f64; 3],
}

impl Scene {
    fn turned(&self) -> Mat4 {
        let [x, y, z] = self.turn;
        Mat4::rotation_x(x) * Mat4::rotation_y(y) * Mat4::rotation_z(z)
    }

    /// The volumes of the first body, the second and what they share, summed
    /// over columns that slant so that no wall runs along them.
    fn volumes(&self) -> [f64; 3] {
        let back = self.turned().inverse().unwrap();
        let slant = Mat4::rotation_x(0.6) * Mat4::rotation_y(0.7) * Mat4::rotation_z(0.4);
        let line = |by: &Mat4, x: f64, y: f64| {
            let [a, b] = [0.0, 1.0].map(|z| by.mul_point(slant.mul_point(Point3::new(x, y, z))));
            (
                [a.x(), a.y(), a.z()],
                [b.x() - a.x(), b.y() - a.y(), b.z() - a.z()],
            )
        };
        let count = 600;
        let step = 24.0 / f64::from(count);
        let mut sums = [0.0; 3];
        for i in 0..count * count {
            let [x, y] = [i % count, i / count].map(|k| (f64::from(k) + 0.5).mul_add(step, -12.0));
            let (o, d) = line(&Mat4::identity(), x, y);
            let mut runs: Vec<(f64, f64)> =
                self.one.iter().filter_map(|part| part.run(o, d)).collect();
            runs.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
            let (o, d) = line(&back, x, y);
            let other = self.two.run(o, d);
            let mut reached = f64::NEG_INFINITY;
            for (a, b) in runs {
                let a = a.max(reached);
                if a < b {
                    sums[0] += b - a;
                    if let Some((c, d)) = other {
                        sums[2] += (b.min(d) - a.max(c)).max(0.0);
                    }
                    reached = b;
                }
            }
            sums[1] += other.map_or(0.0, |(c, d)| d - c);
        }
        sums.map(|sum| sum * step * step)
    }
}

/// As built, small, and turned far out; with the length of what was one.
fn places() -> [(Mat4, f64); 3] {
    let turn = Mat4::rotation_x(0.4) * Mat4::rotation_y(-1.1) * Mat4::rotation_z(2.0);
    let far = Mat4::translation(900.0, -700.0, 400.0);
    [
        (Mat4::identity(), 1.0),
        (Mat4::scale(0.01, 0.01, 0.01), 0.01),
        (far * turn * Mat4::scale(20.0, 20.0, 20.0), 20.0),
    ]
}

fn exactly() -> OperationContext {
    OperationContext::default().with_fallback(FallbackPolicy::ExactOnly)
}

/// The volume of an exact and valid result; `None` where it is refused.
fn volume(topo: &mut Topology, op: BooleanOp, [a, b]: [SolidId; 2], what: &str) -> Option<f64> {
    let out = match boolean_with_context(topo, op, a, b, &exactly()) {
        Ok(out) => out,
        Err(OperationsError::ExactOnlyUnattainable { .. }) => return None,
        Err(error) => panic!("{what}: {error}"),
    };
    assert_eq!(out.quality, BooleanQuality::Exact, "{what}");
    let report = validate_solid(topo, out.solid).unwrap();
    assert!(report.is_valid(), "{what}: {:?}", report.issues);
    let mass = solid_properties(topo, out.solid, &PropertiesOptions::default());
    Some(mass.unwrap_or_else(|e| panic!("{what}: {e}")).mass)
}

/// Every boolean of a scene, either way round and everywhere it is put: of the
/// volume its shapes say where it is given, and refused with a typed error
/// where not. How many of the eighteen were given.
fn right_or_refused(scene: &Scene) -> usize {
    let [one, two, both] = scene.volumes();
    let mut given = 0;
    for (place, unit) in places() {
        for (op, swap, want) in [
            (BooleanOp::Intersect, false, both),
            (BooleanOp::Intersect, true, both),
            (BooleanOp::Fuse, false, one + two - both),
            (BooleanOp::Fuse, true, one + two - both),
            (BooleanOp::Cut, false, one - both),
            (BooleanOp::Cut, true, two - both),
        ] {
            let what = format!("{}, {op:?}, swapped {swap}, size {unit}", scene.name);
            let mut topo = Topology::new();
            let mut first = Some(scene.one[0].make(&mut topo));
            for part in &scene.one[1..] {
                let next = part.make(&mut topo);
                first = first.and_then(|made| {
                    boolean_with_context(&mut topo, BooleanOp::Fuse, made, next, &exactly())
                        .ok()
                        .map(|out| out.solid)
                });
            }
            let Some(first) = first else { continue };
            let second = scene.two.make(&mut topo);
            transform_solid(&mut topo, first, &place).unwrap();
            transform_solid(&mut topo, second, &(place * scene.turned())).unwrap();
            let pair = if swap {
                [second, first]
            } else {
                [first, second]
            };
            if let Some(got) = volume(&mut topo, op, pair, &what) {
                let got = got / unit.powi(3);
                assert!((got - want).abs() < 0.05, "{what}: {got} for {want}");
                given += 1;
            }
        }
    }
    given
}

/// Scenes in which one boolean or more came back wrong, with how many of the
/// eighteen may be given: any number, where the engine is known to fail.
macro_rules! scenes {
    ($($(#[$doc:meta])* $name:ident($given:expr): [$($one:expr),+], $two:expr, $turn:expr;)+) => {$(
        $(#[$doc])*
        #[test]
        fn $name() {
            let given = right_or_refused(&Scene {
                name: stringify!($name),
                one: vec![$($one),+],
                two: $two,
                turn: $turn,
            });
            assert!($given.contains(&given), "{given} given");
        }
    )+};
}

const AS_BUILT: [f64; 3] = [0.0; 3];

scenes! {
    ball_and_block_with_a_block(0..=18):
        [Ball([0.982, -0.726, 0.851], 2.433), Block([-4.588, 1.21, -0.574], [0.51, 3.594, 4.432])],
        Block([-2.102, -1.028, -3.243], [3.07, 4.49, 3.53]), AS_BUILT;
    ball_and_block_with_a_turned_block(0..=18):
        [Ball([1.5, -1.0, 1.0], 1.0), Block([-1.0, -3.5, -1.0], [4.0, -0.5, 3.0])],
        Block([-2.5, -5.0, -4.0], [2.5, 1.0, 0.0]), [-2.129, 1.286, 2.551];
    ball_and_two_blocks_with_a_turned_block(0..=18):
        [
            Ball([-1.596, -1.961, 1.484], 2.27),
            Block([-2.739, 0.157, -3.557], [1.123, 4.68, 0.134]),
            Block([-3.86, -0.005, -1.717], [2.679, 2.972, 3.628])
        ],
        Block([-2.66, -1.563, 0.238], [0.179, 2.861, 2.89]), [2.538, 0.671, 2.656];
    two_balls_with_a_turned_block(0..=18):
        [Ball([-1.0, -1.0, -2.0], 3.0), Ball([0.5, -0.5, 1.5], 1.5)],
        Block([-5.0, -4.0, -1.0], [1.0, 2.0, 2.0]), [1.104, -1.089, -2.045];
    two_blocks_and_a_rod_with_a_ball(0..=18):
        [
            Block([-3.292, -4.186, -2.747], [3.295, 0.185, 3.095]),
            Rod([0.855, -2.096, -2.666], 0.884, 7.4),
            Block([-4.84, 0.437, -2.652], [0.818, 4.526, 1.185])
        ],
        Ball([-0.118, 1.646, -0.91], 1.779), AS_BUILT;
    two_balls_and_a_block_with_a_ball(0..=18):
        [
            Ball([1.886, 1.711, -1.023], 2.528),
            Block([-3.063, -3.55, 0.512], [2.665, 2.219, 2.833]),
            Ball([-0.793, -1.16, 0.949], 1.553)
        ],
        Ball([-2.179, -0.099, -2.114], 2.909), AS_BUILT;
    ball_and_block_with_a_turned_ball(0..=18):
        [Ball([-0.5, 1.0, 1.0], 2.5), Block([-3.5, 0.0, -2.0], [-0.5, 4.0, 2.0])],
        Ball([-1.0, -2.5, 2.0], 2.5), [1.234, -0.954, 2.128];
    three_balls(0..=18):
        [Ball([2.462, 0.329, 1.282], 2.342), Ball([-1.509, 1.995, 1.206], 1.768)],
        Ball([-0.074, 0.159, -0.116], 1.839), [0.247, 0.845, 1.252];
    three_balls_of_two_sizes(0..=18):
        [Ball([1.149, -1.509, -1.74], 1.258), Ball([-1.924, 2.48, -1.261], 2.814)],
        Ball([1.999, 0.176, -1.281], 1.273), [1.917, -1.348, -0.174];
    ball_and_block_with_a_rod(0..=18):
        [Block([-3.5, -3.5, -3.0], [0.5, -0.5, 0.0]), Ball([1.5, 2.5, 1.5], 1.5)],
        Rod([2.0, -0.5, -1.25], 2.0, 3.5), AS_BUILT;
    ball_with_a_rod_through_its_poles(0..=18):
        [Ball([2.5, -2.0, -1.5], 3.0)],
        Rod([1.0, 1.0, -0.75], 1.5, 6.5), [2.8, 0.339, -0.173];

    /// Ordinary crossings, given as they were without the check.
    a_rod_across_a_block(18..=18):
        [Block([-3.0, -2.0, -1.5], [3.0, 2.0, 1.5])],
        Rod([0.4, 0.3, -5.0], 1.1, 10.0), [0.5, 0.3, 0.0];
    a_ball_in_a_blocks_top(15..=18):
        [Block([-3.0, -2.0, -1.5], [3.0, 2.0, 1.5])],
        Ball([0.3, 0.2, 1.3], 1.2), AS_BUILT;
    a_ball_over_a_blocks_corner(4..=18):
        [Block([-3.0, -2.0, -1.5], [3.0, 2.0, 1.5])],
        Ball([2.7, 1.8, 1.4], 1.3), AS_BUILT;
    two_blocks_at_a_corner(15..=18):
        [Block([-3.0, -2.0, -1.5], [3.0, 2.0, 1.5])],
        Block([1.0, 0.5, 0.2], [5.0, 4.0, 3.0]), [0.2, -0.3, 0.15];
    a_rod_across_a_rod(18..=18):
        [Rod([0.0, 0.0, -4.0], 1.5, 8.0)],
        Rod([0.2, 0.3, -5.0], 1.0, 10.0), [1.3, 0.2, 0.0];
}

/// A ring about `z`, and a block whose corner reaches into its tube. The cut
/// kept a piece of the ring, 1.16 of its 140.47, where only one of two arcs
/// of one closed section was found.
#[test]
fn a_ring_less_a_blocks_corner() {
    let (major, minor, side) = (4.9925, 1.1989, 12.0);
    let turn = Mat4::rotation_x(0.336) * Mat4::rotation_y(-0.038) * Mat4::rotation_z(0.148);
    let ring = 2.0 * PI * PI * major * minor * minor;
    for shift in [[0.0; 3], [-0.15; 3], [0.15, -0.15, 0.15], [0.3, 0.1, -0.2]] {
        let at = [-4.8685 + shift[0], -0.8873 + shift[1], 0.2248 + shift[2]];
        let place = Mat4::translation(at[0], at[1], at[2]) * turn;
        let back = place.inverse().unwrap();
        // What of the ring lies in the block, by the midpoint rule over the
        // angles about the axis and round the tube, and the tube's radius.
        let (n, m) = (480, 120);
        let mut both = 0.0;
        for i in 0..n * m * (m / 2) {
            let [u, v, share] = [
                (f64::from(i % n) + 0.5) / f64::from(n) * 2.0 * PI,
                (f64::from(i / n % m) + 0.5) / f64::from(m) * 2.0 * PI,
                (f64::from(i / (n * m)) + 0.5) / f64::from(m / 2),
            ];
            let r = share * minor;
            let out = r.mul_add(v.cos(), major);
            let x = Point3::new(out * u.cos(), out * u.sin(), r * v.sin());
            let x = back.mul_point(x);
            if [x.x(), x.y(), x.z()]
                .iter()
                .all(|c| (0.0..side).contains(c))
            {
                both += out * r;
            }
        }
        both *= 4.0 * PI * PI * minor / f64::from(n * m * (m / 2));
        for (op, swap, want) in [
            (BooleanOp::Cut, false, ring - both),
            (BooleanOp::Cut, true, side.powi(3) - both),
            (BooleanOp::Intersect, false, both),
            (BooleanOp::Fuse, false, side.powi(3) + ring - both),
        ] {
            let mut topo = Topology::new();
            let mut pair = [
                make_torus(&mut topo, major, minor, 64).unwrap(),
                make_box(&mut topo, side, side, side).unwrap(),
            ];
            transform_solid(&mut topo, pair[1], &place).unwrap();
            if swap {
                pair.reverse();
            }
            let what = format!("{op:?}, swapped {swap}, moved {shift:?}");
            if let Some(got) = volume(&mut topo, op, pair, &what) {
                assert!((got - want).abs() < 0.01, "{what}: {got} for {want}");
            }
        }
    }
}

/// A prism whose profile runs clockwise, or that is extruded against its
/// profile's normal, stores the outlines of its faces clockwise. What it makes
/// with a block is given like any other.
#[test]
fn a_prism_extruded_either_way_from_a_profile_run_either_way() {
    let corners = [[19.0, -1.0], [21.5, -1.3], [21.5, 1.3], [19.0, 1.0]];
    let (block, prism, both) = (20.0 * 30.0 * 5.0, 5.75 * 7.0, 2.12 * 5.0);
    for (from, rise) in [(-6.0, 7.0), (1.0, -7.0)] {
        for clockwise in [false, true] {
            for (place, unit) in places() {
                for (op, swap, want) in [
                    (BooleanOp::Fuse, false, block + prism - both),
                    (BooleanOp::Cut, false, block - both),
                    (BooleanOp::Cut, true, prism - both),
                    (BooleanOp::Intersect, false, both),
                ] {
                    let mut topo = Topology::new();
                    let mut points = corners.map(|[x, y]| Point3::new(x, y, from));
                    if clockwise {
                        points.reverse();
                    }
                    let wire = make_polygon_wire(&mut topo, &points, 1e-7).unwrap();
                    let up = Vec3::new(0.0, 0.0, 1.0);
                    let profile = topo.add_face(Face::new(
                        wire,
                        vec![],
                        FaceSurface::Plane {
                            normal: up,
                            d: from,
                        },
                    ));
                    let prism = extrude(&mut topo, profile, up, rise).unwrap();
                    let slab = Block([0.0, -15.0, -5.0], [20.0, 15.0, 0.0]).make(&mut topo);
                    let mut pair = [slab, prism];
                    for solid in pair {
                        transform_solid(&mut topo, solid, &place).unwrap();
                    }
                    if swap {
                        pair.reverse();
                    }
                    let what = format!(
                        "{op:?}, swapped {swap}, size {unit}, clockwise {clockwise}, up {rise}"
                    );
                    let out = boolean_with_context(&mut topo, op, pair[0], pair[1], &exactly())
                        .unwrap_or_else(|e| panic!("{what}: {e}"));
                    let got = solid_volume(&topo, out.solid, 0.1 * unit).unwrap() / unit.powi(3);
                    assert!((got - want).abs() < 1e-6, "{what}: {got} for {want}");
                }
            }
        }
    }
}

/// A crank whose corner stops a hair short of a rod's wall while its arm runs
/// through the rod. The edge that would meet the wall if it went on makes no
/// corner there, and what the arm makes is given.
#[test]
fn an_edge_that_ends_a_hair_short_of_a_wall_makes_no_corner() {
    let half = |y: f64| 0.5 * y.mul_add((1.0 - y * y).sqrt(), y.asin());
    // The rod's section past x = 0.8 and y = -0.5.
    let both = 1.5 * (half(0.6) - half(-0.5) - 0.8 * 1.1);
    let (rod_alone, crank_height) = (2.0 * PI, 1.5);
    for gap in [2.2e-7, 3e-7, 4e-7, 1e-6, 1e-4] {
        let corner = 1.0 + gap;
        let outline = [
            [-0.2, corner],
            [0.0, corner],
            [0.0, 1.5],
            [0.8, 1.5],
            [0.8, -0.5],
            [1.5, -0.5],
            [1.5, 2.0],
            [-0.2, 2.0],
        ];
        let crank_alone = crank_height * (0.2 * (2.0 - corner) + 0.8 * 0.5 + 0.7 * 2.5);
        for (op, swap, want) in [
            (BooleanOp::Fuse, false, rod_alone + crank_alone - both),
            (BooleanOp::Cut, false, rod_alone - both),
            (BooleanOp::Cut, true, crank_alone - both),
            (BooleanOp::Intersect, false, both),
        ] {
            let mut topo = Topology::new();
            let rod = Rod([0.0; 3], 1.0, 2.0).make(&mut topo);
            let points = outline.map(|[x, y]| Point3::new(x, y, 0.2));
            let wire = make_polygon_wire(&mut topo, &points, 1e-7).unwrap();
            let up = Vec3::new(0.0, 0.0, 1.0);
            let plane = FaceSurface::Plane { normal: up, d: 0.2 };
            let profile = topo.add_face(Face::new(wire, vec![], plane));
            let crank = extrude(&mut topo, profile, up, crank_height).unwrap();
            let pair = if swap { [crank, rod] } else { [rod, crank] };
            let what = format!("{op:?}, swapped {swap}, {gap:e} short");
            let got = volume(&mut topo, op, pair, &what).unwrap_or_else(|| panic!("{what}"));
            assert!((got - want).abs() < 1e-7, "{what}: {got} for {want}");
        }
    }
}

/// A post turned about its axis that dips into a block by less than the
/// tolerance the caller asks for: the two only touch, so no corner is asked
/// for where its edges run into the block's top. Dipped in by far more, they
/// have all eight.
#[test]
fn a_dip_within_the_callers_tolerance_makes_no_corner() {
    for unit in [1.0, 10.0, 100.0] {
        for (dip, deep) in [(1e-5, false), (3e-5, false), (1e-2, true)] {
            for (op, swap) in [
                (BooleanOp::Fuse, false),
                (BooleanOp::Cut, false),
                (BooleanOp::Cut, true),
            ] {
                let mut topo = Topology::new();
                let side = 0.1 * unit;
                let block = make_box(&mut topo, side, side, side).unwrap();
                let post = make_box(&mut topo, 0.5 * side, 0.5 * side, side).unwrap();
                let at = Mat4::translation(0.03 * unit, 0.04 * unit, side - dip * unit);
                transform_solid(&mut topo, post, &(at * Mat4::rotation_z(0.2))).unwrap();
                let mut context = exactly();
                context.tolerance.linear = 1e-4 * unit;
                let pair = if swap { [post, block] } else { [block, post] };
                let what = format!("{op:?}, swapped {swap}, size {unit}, dip {dip}");
                let out = boolean_with_context(&mut topo, op, pair[0], pair[1], &context)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                assert!(
                    validate_solid(&topo, out.solid).unwrap().is_valid(),
                    "{what}"
                );
                let shared = 0.0025 * dip;
                let want = match (op, swap) {
                    (BooleanOp::Fuse, _) => 0.00125 - shared,
                    (_, false) => 0.001 - shared,
                    (_, true) => 0.00025 - shared,
                };
                let got = solid_volume(&topo, out.solid, 0.01 * unit).unwrap() / unit.powi(3);
                let off = if deep { 1e-9 } else { 0.0025 * 2e-4 };
                assert!((got - want).abs() < off, "{what}: {got} for {want}");
            }
        }
    }
}

/// A tool that dips into a block by less than the tolerance the caller asks
/// for, but at a slant or round a bend, so that its edges run into the block's
/// top many times as far from where they end or come out again. No corner is
/// asked for there either: the cut leaves the block, and the union is right
/// or refused.
#[test]
fn a_slanted_dip_within_the_callers_tolerance_makes_no_corner() {
    let slant = |by: f64| Mat4::rotation_z(0.17) * Mat4::rotation_y(by);
    let lying = Mat4::translation(0.0, 0.0, 0.02) * Mat4::rotation_y(FRAC_PI_2);
    for unit in [1.0, 100.0] {
        for (name, turn) in [
            ("slanted post", slant(-0.04)),
            ("steeper post", slant(-0.07)),
            ("lying rod", Mat4::rotation_z(0.3) * lying),
        ] {
            for dip in [1e-5, 3e-5] {
                for op in [BooleanOp::Fuse, BooleanOp::Cut] {
                    let mut topo = Topology::new();
                    let block = make_box(&mut topo, 0.1, 0.1, 0.1).unwrap();
                    let (tool, alone) = if name == "lying rod" {
                        let rod = make_cylinder(&mut topo, 0.02, 0.05).unwrap();
                        (rod, PI * 0.02 * 0.02 * 0.05)
                    } else {
                        let post = make_box(&mut topo, 0.045, 0.04, 0.06).unwrap();
                        (post, 0.045 * 0.04 * 0.06)
                    };
                    let at = Mat4::translation(0.025, 0.025, 0.1 - dip) * turn;
                    transform_solid(&mut topo, tool, &at).unwrap();
                    for solid in [block, tool] {
                        transform_solid(&mut topo, solid, &Mat4::scale(unit, unit, unit)).unwrap();
                    }
                    let mut context = exactly();
                    context.tolerance.linear = 1e-4 * unit;
                    let what = format!("{name}, {op:?}, size {unit}, dip {dip}");
                    let made = boolean_with_context(&mut topo, op, block, tool, &context);
                    let (made, want) = match (made, op) {
                        (Err(_), BooleanOp::Fuse) => continue,
                        (made, BooleanOp::Fuse) => (made, 0.001 + alone),
                        (made, _) => (made, 0.001),
                    };
                    let solid = made.unwrap_or_else(|e| panic!("{what}: {e}")).solid;
                    let got = solid_volume(&topo, solid, 0.001 * unit).unwrap() / unit.powi(3);
                    assert!((got - want).abs() < 1e-7, "{what}: {got} for {want}");
                }
            }
        }
    }
}
