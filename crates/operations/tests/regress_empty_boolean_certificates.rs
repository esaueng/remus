//! Empty exact booleans of operands no plane separates: interleaved rings,
//! tubes and coils, a blank strictly inside its tool, a blank inscribed in a
//! curved tool, a key in its own pocket.
//!
//! The exact engine keeps no face for these, and the boolean used to refuse
//! them because an empty selection proves nothing. They now come back empty
//! where the operands' boundaries are certified apart, or their contact is
//! certified to the rounding that placed them.
//!
//! Every pair here is drawn about the origin from one signed gap known in
//! closed form: positive when the operands are apart (or the blank clear of
//! its tool's skin), zero when they touch, negative when they share that
//! depth of material (or the blank sticks out by it). The sign of the gap is
//! the oracle; nothing of the kernel's is asked. A pair that shares material
//! must never come back empty: it may be built or refused.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::print_stdout
)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use remus_math::context::{CancellationToken, FallbackPolicy, OperationContext};
use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::boolean::{
    BooleanOp, boolean, boolean_compound_regions, boolean_regions, boolean_with_context,
    boolean_with_entity_evolution, boolean_with_evolution,
};
use remus_operations::exact_sweep::{ExactSweepOptions, sweep_exact, sweep_exact_with_options};
use remus_operations::helix::helical_sweep_in_place;
use remus_operations::journal_ops::boolean_journaled;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cone, make_cylinder, make_sphere, make_torus};
use remus_operations::revolve::revolve;
use remus_operations::transform::transform_solid;
use remus_topology::builder::{make_circle_edge, make_line_edge, make_planar_face};
use remus_topology::compound::Compound;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::topology::live_state;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};
use remus_topology::{SolidId, Topology};

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

const fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// A disc of `radius` about `center`, facing along `normal`.
fn disc(topo: &mut Topology, center: Point3, normal: Vec3, radius: f64) -> FaceId {
    let edge = make_circle_edge(topo, center, normal, radius, 1e-7).unwrap();
    let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
    let d = normal.dot(center - p(0.0, 0.0, 0.0));
    topo.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d }))
}

/// The arc about +Z of `radius` about `center`, from angle `a` to `b`.
fn arc(topo: &mut Topology, center: Point3, radius: f64, a: f64, b: f64) -> EdgeId {
    let circle = Circle3D::with_axes(center, Z, radius, X, Y).unwrap();
    let start = topo.add_vertex(Vertex::new(circle.evaluate(a), 1e-7));
    let end = topo.add_vertex(Vertex::new(circle.evaluate(b), 1e-7));
    let mut edge = Edge::new(start, end, EdgeCurve::Circle(circle));
    edge.set_trim(Some((a, b)));
    topo.add_edge(edge)
}

fn moved(topo: &mut Topology, solid: SolidId, by: &Mat4) -> SolidId {
    transform_solid(topo, solid, by).unwrap();
    solid
}

fn shifted(topo: &mut Topology, solid: SolidId, x: f64, y: f64, z: f64) -> SolidId {
    moved(topo, solid, &Mat4::translation(x, y, z))
}

/// A tube of radius `s` hooked half a turn round the z axis: a straight leg,
/// the bend of radius `3 s`, a straight leg back.
fn hook(topo: &mut Topology, s: f64) -> SolidId {
    let profile = disc(topo, p(3.0 * s, -4.0 * s, 0.0), Y, s);
    let path = [
        make_line_edge(topo, p(3.0 * s, -4.0 * s, 0.0), p(3.0 * s, 0.0, 0.0), 1e-7).unwrap(),
        arc(topo, p(0.0, 0.0, 0.0), 3.0 * s, 0.0, PI),
        make_line_edge(
            topo,
            p(-3.0 * s, 0.0, 0.0),
            p(-3.0 * s, -4.0 * s, 0.0),
            1e-7,
        )
        .unwrap(),
    ];
    sweep_exact(topo, profile, &path).unwrap()
}

/// A round wire of radius `0.3 s` coiled about the z axis at radius `3 s`,
/// three turns rising `2 s` each.
fn coil(topo: &mut Topology, s: f64) -> SolidId {
    let profile = disc(topo, p(3.0 * s, 0.0, 0.0), Y, 0.3 * s);
    helical_sweep_in_place(topo, profile, p(0.0, 0.0, 0.0), Z, 2.0 * s, 3.0).unwrap()
}

/// `(a, b)` of size `s` with a signed gap; the operation under test takes
/// them in this order.
type Build = fn(&mut Topology, f64, f64) -> (SolidId, SolidId);

/// A family of pairs whose operation is empty from a zero gap up.
struct Family {
    name: &'static str,
    op: BooleanOp,
    build: Build,
    /// Whether the empty result is proven at a clear gap, and at a contact.
    clear: bool,
    contact: bool,
}

/// Two rings linked like a chain's. Their core circles lie in planes square
/// to one another, centred along x: a point of the second at angle `t` lies
/// `sqrt(k² + 2 k R cos t + R²)` from the first, least `R - k`.
fn linked_rings(topo: &mut Topology, s: f64, gap: f64) -> (SolidId, SolidId) {
    let a = make_torus(topo, 4.0 * s, s, 32).unwrap();
    let b = make_torus(topo, 3.0 * s, 0.8 * s, 32).unwrap();
    moved(topo, b, &Mat4::rotation_x(FRAC_PI_2));
    let k = 3.0 * s - s - 0.8 * s - gap;
    (a, shifted(topo, b, 4.0 * s + k, 0.0, 0.0))
}

/// A rod standing in the bend of a hooked tube.
fn rod_in_a_hook(topo: &mut Topology, s: f64, gap: f64) -> (SolidId, SolidId) {
    let a = hook(topo, s);
    let b = make_cylinder(topo, 2.0 * s - gap, 6.0 * s).unwrap();
    (a, shifted(topo, b, 0.0, 0.0, -3.0 * s))
}

/// A rod along the axis of a coil.
fn rod_in_a_coil(topo: &mut Topology, s: f64, gap: f64) -> (SolidId, SolidId) {
    let a = coil(topo, s);
    let b = make_cylinder(topo, 2.7 * s - gap, 9.0 * s).unwrap();
    (a, shifted(topo, b, 0.0, 0.0, -1.5 * s))
}

/// A ball inside three quarters of a turned square ring.
fn ball_in_an_open_ring(topo: &mut Topology, s: f64, gap: f64) -> (SolidId, SolidId) {
    let corners = [
        p(3.0 * s, 0.0, -s),
        p(4.0 * s, 0.0, -s),
        p(4.0 * s, 0.0, s),
        p(3.0 * s, 0.0, s),
    ];
    let profile = make_planar_face(topo, &corners, 1e-7).unwrap();
    let a = revolve(topo, profile, p(0.0, 0.0, 0.0), Z, 1.5 * PI).unwrap();
    let b = make_sphere(topo, 3.0 * s - gap, 32).unwrap();
    (a, b)
}

/// Two rods crossing askew, their axes square to one another.
fn skew_rods(topo: &mut Topology, s: f64, gap: f64) -> (SolidId, SolidId) {
    let a = make_cylinder(topo, s, 8.0 * s).unwrap();
    let b = make_cylinder(topo, 0.5 * s, 8.0 * s).unwrap();
    moved(topo, b, &Mat4::rotation_y(FRAC_PI_2));
    (a, shifted(topo, b, -4.0 * s, 1.5 * s + gap, 4.0 * s))
}

/// A block with a square pocket in its top.
fn pocketed(topo: &mut Topology, s: f64) -> SolidId {
    let block = make_box(topo, 6.0 * s, 6.0 * s, 4.0 * s).unwrap();
    let tool = make_box(topo, 2.0 * s, 2.0 * s, 4.0 * s).unwrap();
    shifted(topo, tool, 2.0 * s, 2.0 * s, s);
    boolean(topo, BooleanOp::Cut, block, tool).unwrap()
}

/// A key in a pocket of its own shape: clear of it all round, filling it, or
/// moved into one wall.
fn key_in_its_pocket(topo: &mut Topology, s: f64, gap: f64) -> (SolidId, SolidId) {
    let body = pocketed(topo, s);
    let slack = 2.0 * gap.abs();
    let key = make_box(topo, 2.0 * s - slack, 2.0 * s - slack, 3.0 * s).unwrap();
    let at = 2.0 * s + gap;
    let deep = if gap < 0.0 { s } else { s + gap };
    (body, shifted(topo, key, at, 2.0 * s + gap.abs(), deep))
}

/// A box loose in the closed box cavity of a block.
fn block_in_a_void(topo: &mut Topology, s: f64, gap: f64) -> (SolidId, SolidId) {
    let block = make_box(topo, 6.0 * s, 6.0 * s, 6.0 * s).unwrap();
    let tool = make_box(topo, 3.0 * s, 3.0 * s, 3.0 * s).unwrap();
    shifted(topo, tool, 1.5 * s, 1.5 * s, 1.5 * s);
    let hollow = boolean(topo, BooleanOp::Cut, block, tool).unwrap();
    let loose = make_box(topo, s, 1.2 * s, 1.4 * s).unwrap();
    (
        hollow,
        shifted(topo, loose, 1.5 * s + gap, 2.0 * s, 2.0 * s),
    )
}

/// A ball on a pointed cone's axis, inscribed in its wall.
fn ball_in_a_cone(topo: &mut Topology, s: f64, gap: f64) -> (SolidId, SolidId) {
    let tool = make_cone(topo, 4.0 * s, 0.0, 8.0 * s).unwrap();
    // The wall leans by atan(1/2) from the axis.
    let radius = 2.5 * s * 2.0 / 5.0_f64.sqrt() - gap;
    let ball = make_sphere(topo, radius, 32).unwrap();
    (shifted(topo, ball, 0.0, 0.0, 3.0 * s), tool)
}

fn ball_in_a_cylinder(topo: &mut Topology, s: f64, gap: f64) -> (SolidId, SolidId) {
    let tool = make_cylinder(topo, 3.0 * s, 8.0 * s).unwrap();
    let ball = make_sphere(topo, 3.0 * s - gap, 32).unwrap();
    (shifted(topo, ball, 0.0, 0.0, 4.0 * s), tool)
}

fn ball_in_a_box(topo: &mut Topology, s: f64, gap: f64) -> (SolidId, SolidId) {
    let tool = make_box(topo, 6.0 * s, 6.0 * s, 6.0 * s).unwrap();
    let ball = make_sphere(topo, 3.0 * s - gap, 32).unwrap();
    (shifted(topo, ball, 3.0 * s, 3.0 * s, 3.0 * s), tool)
}

/// A ball in a larger one, off its centre.
fn ball_in_a_ball(topo: &mut Topology, s: f64, gap: f64) -> (SolidId, SolidId) {
    let tool = make_sphere(topo, 4.0 * s, 32).unwrap();
    let ball = make_sphere(topo, 2.0 * s, 32).unwrap();
    let d = (2.0 * s - gap) / 3.0;
    (shifted(topo, ball, d, 2.0 * d, 2.0 * d), tool)
}

/// A rod in a cylinder of its own height, on both ends' planes.
fn rod_in_a_cylinder(topo: &mut Topology, s: f64, gap: f64) -> (SolidId, SolidId) {
    let tool = make_cylinder(topo, 3.0 * s, 6.0 * s).unwrap();
    let lift = gap.max(0.0);
    let rod = make_cylinder(topo, s, 6.0 * s - lift - gap).unwrap();
    (shifted(topo, rod, 0.5 * s, 0.0, lift), tool)
}

/// A frustum in a cylinder, standing on its floor's rim.
fn cone_in_a_cylinder(topo: &mut Topology, s: f64, gap: f64) -> (SolidId, SolidId) {
    let tool = make_cylinder(topo, 3.0 * s, 6.0 * s).unwrap();
    let lift = gap.max(0.0);
    let frustum = make_cone(topo, 3.0 * s - gap, s, 5.0 * s).unwrap();
    (shifted(topo, frustum, 0.0, 0.0, lift), tool)
}

/// A hooked tube in a box, under its lid.
fn hook_in_a_box(topo: &mut Topology, s: f64, gap: f64) -> (SolidId, SolidId) {
    let blank = hook(topo, s);
    let tool = make_box(topo, 10.0 * s, 10.0 * s, 4.0 * s).unwrap();
    (
        blank,
        shifted(topo, tool, -5.0 * s, -5.0 * s, s + gap - 4.0 * s),
    )
}

/// A square bar twisted a whole turn, in a round tube's blank: its corners
/// reach `sqrt(2) s` from the axis.
fn twisted_bar(topo: &mut Topology, s: f64, gap: f64) -> (SolidId, SolidId) {
    let corners = [p(-s, -s, 0.0), p(s, -s, 0.0), p(s, s, 0.0), p(-s, s, 0.0)];
    let profile = make_planar_face(topo, &corners, 1e-7).unwrap();
    let path = make_line_edge(topo, p(0.0, 0.0, 0.0), p(0.0, 0.0, 6.0 * s), 1e-7).unwrap();
    let options = ExactSweepOptions {
        twist: TAU,
        ..ExactSweepOptions::default()
    };
    let blank = sweep_exact_with_options(topo, profile, &[path], &options).unwrap();
    let tool = make_cylinder(topo, 2.0_f64.sqrt() * s + gap, 8.0 * s).unwrap();
    (blank, shifted(topo, tool, 0.0, 0.0, -s))
}

const fn family(
    name: &'static str,
    op: BooleanOp,
    build: Build,
    clear: bool,
    contact: bool,
) -> Family {
    Family {
        name,
        op,
        build,
        clear,
        contact,
    }
}

const INTERLEAVED: [Family; 5] = [
    family(
        "linked rings",
        BooleanOp::Intersect,
        linked_rings,
        true,
        false,
    ),
    family(
        "rod in a hook",
        BooleanOp::Intersect,
        rod_in_a_hook,
        true,
        false,
    ),
    family(
        "rod in a coil",
        BooleanOp::Intersect,
        rod_in_a_coil,
        true,
        false,
    ),
    family(
        "ball in an open ring",
        BooleanOp::Intersect,
        ball_in_an_open_ring,
        true,
        false,
    ),
    family("skew rods", BooleanOp::Intersect, skew_rods, true, true),
];

const LOOSE: [Family; 2] = [
    family(
        "key in its pocket",
        BooleanOp::Intersect,
        key_in_its_pocket,
        true,
        true,
    ),
    family(
        "block in a void",
        BooleanOp::Intersect,
        block_in_a_void,
        true,
        false,
    ),
];

const INSCRIBED: [Family; 6] = [
    family("ball in a cone", BooleanOp::Cut, ball_in_a_cone, true, true),
    family(
        "ball in a cylinder",
        BooleanOp::Cut,
        ball_in_a_cylinder,
        true,
        true,
    ),
    family("ball in a box", BooleanOp::Cut, ball_in_a_box, true, true),
    family("ball in a ball", BooleanOp::Cut, ball_in_a_ball, true, true),
    family(
        "rod in a cylinder",
        BooleanOp::Cut,
        rod_in_a_cylinder,
        true,
        true,
    ),
    family(
        "cone in a cylinder",
        BooleanOp::Cut,
        cone_in_a_cylinder,
        true,
        true,
    ),
];

const SWEPT_BLANKS: [Family; 2] = [
    family("hook in a box", BooleanOp::Cut, hook_in_a_box, true, false),
    family("twisted bar", BooleanOp::Cut, twisted_bar, true, false),
];

/// Seeded numbers (SplitMix64).
struct Rng(u64);

impl Rng {
    fn unit(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        #[allow(clippy::cast_precision_loss)]
        let x = ((z ^ (z >> 31)) >> 11) as f64;
        x / 9_007_199_254_740_992.0
    }

    fn pick<T: Copy>(&mut self, of: &[T]) -> T {
        #[allow(
            clippy::cast_precision_loss,
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss
        )]
        of[((self.unit() * of.len() as f64) as usize).min(of.len() - 1)]
    }

    /// A rigid motion: any turn, then `out` along any direction.
    fn motion(&mut self, out: f64) -> Mat4 {
        let turn = Mat4::rotation_z(TAU * self.unit())
            * Mat4::rotation_y(PI * self.unit())
            * Mat4::rotation_x(TAU * self.unit());
        let (u, h) = (TAU * self.unit(), 2.0 * self.unit() - 1.0);
        let r = (1.0 - h * h).sqrt();
        Mat4::translation(out * r * u.cos(), out * r * u.sin(), out * h) * turn
    }
}

/// What a boolean answered.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Answer {
    Empty,
    Built,
    Refused,
}

fn exact() -> OperationContext {
    OperationContext::new().with_fallback(FallbackPolicy::ExactOnly)
}

fn answer(topo: &Topology, result: Result<SolidId, OperationsError>) -> Answer {
    match result {
        Ok(solid) if topo.is_empty_solid(solid) => Answer::Empty,
        Ok(_) => Answer::Built,
        Err(OperationsError::EmptyResult { .. }) => Answer::Empty,
        Err(_) => Answer::Refused,
    }
}

fn plain(topo: &mut Topology, op: BooleanOp, a: SolidId, b: SolidId) -> Answer {
    let result = boolean_with_context(topo, op, a, b, &exact()).map(|out| out.solid);
    answer(topo, result)
}

/// Why the plain route refuses.
fn refusal(topo: &mut Topology, op: BooleanOp, a: SolidId, b: SolidId) -> String {
    match boolean_with_context(topo, op, a, b, &exact()) {
        Err(OperationsError::ExactOnlyUnattainable { cause }) => format!("{cause:?}"),
        other => format!("{:?}", other.map(|out| out.solid)),
    }
}

/// Every route's answer, the plain one first.
fn routes(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
) -> [(&'static str, Answer); 6] {
    let first = plain(topo, op, a, b);
    let faces = boolean_with_evolution(topo, op, a, b).map(|r| r.0);
    let faces = answer(topo, faces);
    let entities = boolean_with_entity_evolution(topo, op, a, b).map(|r| r.0);
    let entities = answer(topo, entities);
    let algo_op = match op {
        BooleanOp::Fuse => remus_algo::bop::BooleanOp::Fuse,
        BooleanOp::Cut => remus_algo::bop::BooleanOp::Cut,
        BooleanOp::Intersect => remus_algo::bop::BooleanOp::Intersect,
    };
    let journaled = boolean_journaled(topo, algo_op, a, b).map(|r| r.solid);
    let journaled = answer(topo, journaled);
    let listed = |result: Result<usize, OperationsError>| match result {
        Ok(0) | Err(OperationsError::EmptyResult { .. }) => Answer::Empty,
        Ok(_) => Answer::Built,
        Err(_) => Answer::Refused,
    };
    let regions = listed(boolean_regions(topo, op, a, b).map(|r| r.regions.len()));
    let compounds = [a, b].map(|solid| topo.add_compound(Compound::new(vec![solid])));
    let compound = listed(
        boolean_compound_regions(topo, op, compounds[0], compounds[1]).map(|r| r.regions.len()),
    );
    [
        ("plain", first),
        ("face history", faces),
        ("entity history", entities),
        ("journaled", journaled),
        ("regions", regions),
        ("compound", compound),
    ]
}

/// The pair at `gap`, moved.
fn placed(family: &Family, s: f64, gap: f64, by: &Mat4) -> (Topology, SolidId, SolidId) {
    let mut topo = Topology::new();
    let (a, b) = (family.build)(&mut topo, s, gap);
    moved(&mut topo, a, by);
    moved(&mut topo, b, by);
    (topo, a, b)
}

/// Clear pairs and contacts come back empty at three scales, as built,
/// turned, and turned a long way out; intersections in either order, a cut
/// the other way round never.
fn assert_empty(families: &[Family]) {
    let mut wrong = Vec::new();
    for family in families {
        let mut rng = Rng(7);
        for s in [0.1, 1.0, 10.0] {
            for out in [0.0, 20.0 * s, 3e4] {
                let by = if out > 0.0 {
                    rng.motion(out)
                } else {
                    Mat4::identity()
                };
                for (gap, proven) in [(0.05 * s, family.clear), (0.0, family.contact)] {
                    let label = format!("{} at {s}, gap {gap}, {out} out", family.name);
                    let (mut topo, a, b) = placed(family, s, gap, &by);
                    let forward = plain(&mut topo, family.op, a, b);
                    let back = plain(&mut topo, family.op, b, a);
                    let proven = proven && (gap > 0.0 || out < 1e4);
                    if forward == Answer::Built || (proven && forward != Answer::Empty) {
                        let why = refusal(&mut topo, family.op, a, b);
                        wrong.push(format!("{label}: {forward:?} {why}"));
                    }
                    if family.op == BooleanOp::Intersect && forward != back {
                        wrong.push(format!("{label}: {forward:?}, swapped {back:?}"));
                    }
                    if family.op == BooleanOp::Cut && back == Answer::Empty {
                        wrong.push(format!("{label}: the tool less the blank reads empty"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

#[test]
fn interleaved_operands_share_nothing() {
    assert_empty(&INTERLEAVED);
}

#[test]
fn loose_and_fitted_keys_share_nothing() {
    assert_empty(&LOOSE);
}

#[test]
fn inscribed_blanks_are_cut_away() {
    assert_empty(&INSCRIBED);
}

#[test]
fn swept_blanks_are_cut_away() {
    assert_empty(&SWEPT_BLANKS);
}

/// Every route reads a clear pair, and a contact it can prove, alike, and
/// leaves nothing behind.
#[test]
fn every_route_reads_the_empty_result() {
    let mut rng = Rng(11);
    let mut wrong = Vec::new();
    let families = INTERLEAVED
        .iter()
        .chain(&LOOSE)
        .chain(&INSCRIBED)
        .chain(&SWEPT_BLANKS);
    for family in families {
        for (gap, proven) in [(0.05, family.clear), (0.0, family.contact)] {
            // The engine keeps a face of two balls that touch, so the
            // history routes refuse those for another reason.
            if !proven || (gap == 0.0 && family.name == "ball in a ball") {
                continue;
            }
            let (mut topo, a, b) = placed(family, 1.0, gap, &rng.motion(20.0));
            for (route, answer) in routes(&mut topo, family.op, a, b) {
                if answer != Answer::Empty {
                    wrong.push(format!("{} gap {gap}: {route} {answer:?}", family.name));
                }
            }
            let volume = solid_volume(&topo, a, 0.01).unwrap();
            assert!(volume > 0.0, "{}: the operand stands", family.name);
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A boolean cancelled before its proof reports the cancellation, not an
/// empty result or a refusal, and leaves nothing behind.
#[test]
fn a_cancelled_boolean_is_not_read_as_empty() {
    let (mut topo, a, b) = placed(&INTERLEAVED[0], 1.0, 0.05, &Mat4::identity());
    let before = live_state(&topo);
    let token = CancellationToken::new();
    token.cancel();
    let context = exact().with_cancellation(token);
    let result = boolean_with_context(&mut topo, BooleanOp::Intersect, a, b, &context);
    assert!(
        matches!(
            result,
            Err(OperationsError::Math(remus_math::MathError::Cancelled)
                | OperationsError::Algo(remus_algo::error::AlgoError::Math(
                    remus_math::MathError::Cancelled
                )))
        ),
        "{result:?}"
    );
    assert_eq!(live_state(&topo), before);
}

/// How a sweep's pairs came out.
#[derive(Debug, Default)]
struct Tally {
    empty: usize,
    built: usize,
    refused: usize,
}

impl Tally {
    fn count(&mut self, answer: Answer) {
        match answer {
            Answer::Empty => self.empty += 1,
            Answer::Built => self.built += 1,
            Answer::Refused => self.refused += 1,
        }
    }
}

const SIZES: [f64; 7] = [1e-3, 1e-2, 0.1, 1.0, 10.0, 100.0, 1e3];

/// Pairs that share between `1e-9` and `1e-3` of material, at any size from
/// a
/// thousandth to a thousand, turned and up to `1e6` out, never read as
/// empty; the same pairs that far apart are never built.
fn sweep(families: &[&Family], seed: u64, count: usize, sizes: &[f64]) {
    let mut rng = Rng(seed);
    let mut wrong = Vec::new();
    for family in families {
        let (mut shared, mut clear) = (Tally::default(), Tally::default());
        let started = std::time::Instant::now();
        for i in 0..count {
            let s = rng.pick(sizes);
            let depth = 10.0_f64.powf(-9.0 + 6.0 * rng.unit()).min(0.02 * s);
            let out = rng.pick(&[0.0, 10.0 * s, 1e3, 1e5, 1e6]);
            // A twisted wall is a fit within a millionth.
            if family.name == "twisted bar" && depth < 1e-5 {
                continue;
            }
            let by = rng.motion(out);
            let (mut topo, a, b) = placed(family, s, -depth, &by);
            let before = live_state(&topo);
            let label = format!("{} at {s}, {depth:.3e} shared, {out} out", family.name);
            let forward = plain(&mut topo, family.op, a, b);
            if forward == Answer::Refused {
                assert!(live_state(&topo) == before, "{label}: leaves a trace");
            }
            shared.count(forward);
            let back = plain(&mut topo, family.op, b, a);
            shared.count(back);
            let mut answers = vec![("plain", forward), ("swapped", back)];
            if i % 4 == 0 {
                answers.extend(routes(&mut topo, family.op, a, b));
            }
            // Before it runs the exact engine, the plain route takes a ball
            // in a ball, and a cylinder in a parallel one, as contained up
            // to the linear tolerance. The certificates have no part in it.
            let shortcut =
                matches!(family.name, "ball in a ball" | "rod in a cylinder") && depth < 1.01e-7;
            for (route, answer) in answers {
                if shortcut && matches!(route, "plain" | "face history") {
                    continue;
                }
                if answer == Answer::Empty {
                    wrong.push(format!("{label}: {route} reads empty"));
                }
            }
            let (mut topo, a, b) = placed(family, s, depth, &by);
            clear.count(plain(&mut topo, family.op, a, b));
        }
        println!(
            "{}: shared {shared:?}, clear {clear:?}, {:.1?}",
            family.name,
            started.elapsed()
        );
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The families the exact engine takes seconds over at a thousandth of the
/// size, to march their fitted walls: the sweeps leave that size to the soak.
fn fitted() -> [&'static Family; 2] {
    [&INTERLEAVED[2], &SWEPT_BLANKS[1]]
}

fn all_but_fitted(families: &'static [Family]) -> Vec<&'static Family> {
    let fitted = fitted().map(|family| family.name);
    families
        .iter()
        .filter(|family| !fitted.contains(&family.name))
        .collect()
}

#[test]
fn shared_slivers_of_interleaved_operands_are_never_empty() {
    sweep(&all_but_fitted(&INTERLEAVED), 101, 24, &SIZES);
}

#[test]
fn shared_slivers_of_keys_are_never_empty() {
    sweep(&all_but_fitted(&LOOSE), 102, 40, &SIZES);
}

#[test]
fn slivers_past_a_tool_are_never_empty() {
    sweep(&all_but_fitted(&INSCRIBED), 103, 40, &SIZES);
}

#[test]
fn slivers_of_swept_blanks_are_never_empty() {
    sweep(&all_but_fitted(&SWEPT_BLANKS), 104, 24, &SIZES);
}

#[test]
fn slivers_of_fitted_walls_are_never_empty() {
    sweep(&fitted(), 105, 4, &SIZES[3..6]);
}

/// The sweeps above from further seeds; `EMPTY_SWEEP_SEED` and
/// `EMPTY_SWEEP_COUNT` choose them.
#[test]
#[ignore = "a soak of minutes; run by hand"]
fn slivers_soak() {
    let read = |name: &str, or: u64| {
        std::env::var(name)
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(or)
    };
    let (seed, count) = (read("EMPTY_SWEEP_SEED", 1), read("EMPTY_SWEEP_COUNT", 200));
    let count = usize::try_from(count).unwrap();
    let mut fewest = all_but_fitted(&LOOSE);
    fewest.extend(all_but_fitted(&SWEPT_BLANKS));
    let groups = [
        all_but_fitted(&INTERLEAVED),
        all_but_fitted(&INSCRIBED),
        fewest,
    ];
    std::thread::scope(|scope| {
        for (seed, families) in (seed * 1_000..).zip(&groups) {
            scope.spawn(move || sweep(families, seed, count, &SIZES));
        }
        scope.spawn(|| sweep(&fitted(), seed * 1_000 + 500, count.div_ceil(20), &SIZES));
    });
}
