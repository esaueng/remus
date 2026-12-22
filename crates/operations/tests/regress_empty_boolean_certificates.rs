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
use remus_math::surfaces::{SphericalSurface, ToroidalSurface};
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::boolean::{
    BooleanOp, boolean, boolean_compound_regions, boolean_regions, boolean_with_context,
    boolean_with_entity_evolution, boolean_with_evolution,
};
use remus_operations::exact_sweep::{ExactSweepOptions, sweep_exact, sweep_exact_with_options};
use remus_operations::heal::convert_to_bspline;
use remus_operations::helix::helical_sweep_in_place;
use remus_operations::journal_ops::boolean_journaled;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cone, make_cylinder, make_sphere, make_torus};
use remus_operations::revolve::revolve;
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::builder::{make_circle_edge, make_line_edge, make_planar_face};
use remus_topology::compound::Compound;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::Solid;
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
        // Nothing certifies the corners of a fitted wall.
        false,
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
    family("twisted bar", BooleanOp::Cut, twisted_bar, false, false),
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

/// Families the exact engine takes seconds over.
const SLOW: [&str; 2] = ["rod in a hook", "hook in a box"];

/// Clear pairs and contacts come back empty at three scales, as built,
/// turned, and turned a long way out; intersections in either order, a cut
/// the other way round never.
fn assert_empty(families: Vec<&'static Family>) {
    let mut wrong = Vec::new();
    for family in families {
        let mut rng = Rng(7);
        // Slow ones meet every size and every placement once, clear of the
        // other operand and one of them the other way round; the rest every
        // size at every placement.
        let slow = SLOW.contains(&family.name);
        for (i, s) in [0.1, 1.0, 10.0].into_iter().enumerate() {
            for (j, out) in [0.0, 20.0 * s, 3e4].into_iter().enumerate() {
                if slow && i + j != 2 {
                    continue;
                }
                let by = if out > 0.0 {
                    rng.motion(out)
                } else {
                    Mat4::identity()
                };
                for (gap, proven) in [(0.05 * s, family.clear), (0.0, family.contact)] {
                    if slow && !proven {
                        continue;
                    }
                    let label = format!("{} at {s}, gap {gap}, {out} out", family.name);
                    let (mut topo, a, b) = placed(family, s, gap, &by);
                    let forward = plain(&mut topo, family.op, a, b);
                    let back = (!slow || i == 1).then(|| plain(&mut topo, family.op, b, a));
                    let proven = proven && (gap > 0.0 || out < 1e4);
                    if forward == Answer::Built || (proven && forward != Answer::Empty) {
                        let why = refusal(&mut topo, family.op, a, b);
                        wrong.push(format!("{label}: {forward:?} {why}"));
                    }
                    if family.op == BooleanOp::Intersect && back.is_some_and(|b| b != forward) {
                        wrong.push(format!("{label}: {forward:?}, swapped {back:?}"));
                    }
                    if family.op == BooleanOp::Cut && back == Some(Answer::Empty) {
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
    assert_empty(all_but_fitted(&INTERLEAVED));
}

#[test]
fn loose_and_fitted_keys_share_nothing() {
    assert_empty(all_but_fitted(&LOOSE));
}

#[test]
fn inscribed_blanks_are_cut_away() {
    assert_empty(all_but_fitted(&INSCRIBED));
}

#[test]
fn swept_blanks_are_cut_away() {
    assert_empty(all_but_fitted(&SWEPT_BLANKS));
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

/// Operands with flat spline faces run on a flattened copy, whose empty
/// result comes back as the empty solid.
#[test]
fn flat_spline_faces_leave_an_empty_result_empty() {
    let key = &LOOSE[0];
    let (mut topo, body, plug) = placed(key, 1.0, 0.05, &Mat4::identity());
    convert_to_bspline(&mut topo, body).unwrap();
    for (a, b) in [(body, plug), (plug, body)] {
        assert_eq!(plain(&mut topo, key.op, a, b), Answer::Empty);
    }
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

/// Pairs that share between `1e-9` and `1e-3` of material, at any size from a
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
            if i % 4 == 3 {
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

/// The families with fitted walls, whose corners nothing certifies: they are
/// refused however clear they are. The exact engine takes seconds over each,
/// so only the soak sweeps them.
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
    sweep(&all_but_fitted(&INTERLEAVED)[..2], 101, 12, &SIZES);
}

#[test]
fn shared_slivers_of_rings_and_rods_are_never_empty() {
    sweep(&all_but_fitted(&INTERLEAVED)[2..], 106, 12, &SIZES);
}

#[test]
fn shared_slivers_of_keys_are_never_empty() {
    sweep(&all_but_fitted(&LOOSE), 102, 40, &SIZES);
}

#[test]
fn slivers_past_a_tool_are_never_empty() {
    sweep(&all_but_fitted(&INSCRIBED)[..3], 103, 20, &SIZES);
}

#[test]
fn slivers_past_a_round_tool_are_never_empty() {
    sweep(&all_but_fitted(&INSCRIBED)[3..5], 107, 40, &SIZES);
}

#[test]
fn slivers_of_small_cones_past_a_cylinder_are_never_empty() {
    sweep(&all_but_fitted(&INSCRIBED)[5..], 108, 20, &SIZES[..3]);
}

#[test]
fn slivers_of_large_cones_past_a_cylinder_are_never_empty() {
    sweep(&all_but_fitted(&INSCRIBED)[5..], 109, 20, &SIZES[3..]);
}

#[test]
fn slivers_of_swept_blanks_are_never_empty() {
    sweep(&all_but_fitted(&SWEPT_BLANKS), 104, 24, &SIZES);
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

/// State a tolerance of `1e-5` for every edge and vertex of `solid`, and move
/// its one planar face facing along `facing` out by `by`: the carriers' own
/// corner leaves the stored edge by `by` over the sine of their angle.
fn displaced(topo: &mut Topology, solid: SolidId, facing: Vec3, by: f64) {
    for vertex in solid_vertices(topo, solid).unwrap() {
        topo.vertex_mut(vertex)
            .unwrap()
            .set_tolerance(1e-5)
            .unwrap();
    }
    for edge in solid_edges(topo, solid).unwrap() {
        topo.edge_mut(edge)
            .unwrap()
            .set_tolerance(Some(1e-5))
            .unwrap();
    }
    offset_plane(topo, solid, facing, by);
}

/// Move the one planar face of `solid` facing along `facing` out by `by`.
fn offset_plane(topo: &mut Topology, solid: SolidId, facing: Vec3, by: f64) {
    let mut moved = 0;
    for face in solid_faces(topo, solid).unwrap() {
        let data = topo.face(face).unwrap();
        let FaceSurface::Plane { normal, d } = *data.surface() else {
            continue;
        };
        let sense = if data.is_reversed() { -1.0 } else { 1.0 };
        if (normal * sense).dot(facing) > 1.0 - 1e-6 {
            let surface = FaceSurface::Plane {
                normal,
                d: d + sense * by,
            };
            topo.face_mut(face).unwrap().set_surface(surface);
            moved += 1;
        }
    }
    assert_eq!(moved, 1, "one face faces along {facing:?}");
}

/// A cone so flat that its base plane, stored `5e-6` off the rim, meets the
/// wall `0.01` farther out: past the tool, which holds every stored edge.
#[test]
fn a_flat_cones_own_corner_is_not_cut_away() {
    let mut topo = Topology::new();
    let blank = make_cone(&mut topo, 2.0, 0.0, 0.001).unwrap();
    displaced(&mut topo, blank, -Z, 5e-6);
    let report = remus_operations::validate::validate_solid(&topo, blank).unwrap();
    assert!(report.is_valid(), "{report:?}");
    let tool = make_cylinder(&mut topo, 2.001, 1.0).unwrap();
    shifted(&mut topo, tool, 0.0, 0.0, -0.5);
    for (route, answer) in routes(&mut topo, BooleanOp::Cut, blank, tool) {
        assert_ne!(answer, Answer::Empty, "{route}");
    }
}

/// Builds the tool, given the corner's angle, that reaches the given length
/// past the stored corner.
type Tool = fn(&mut Topology, f64, f64) -> SolidId;

/// A blank whose planar face, facing along the direction returned, meets a
/// curved face at the angle given, and a tool that holds its stored edges.
struct Corner {
    name: &'static str,
    blank: fn(&mut Topology, f64) -> (SolidId, Vec3),
    /// How far the corner moves out when the plane does.
    gain: fn(f64, f64) -> f64,
    tool: Tool,
}

/// A cylinder about the z axis from well below the origin to well above it.
fn pillar(topo: &mut Topology, radius: f64) -> SolidId {
    let tool = make_cylinder(topo, radius, 4.0).unwrap();
    shifted(topo, tool, 0.0, 0.0, -2.0)
}

/// What a flat cap of a unit radius on a round of radius `r` gains when its
/// plane moves `by` towards the round's centre.
fn cap_gain(angle: f64, by: f64) -> f64 {
    // sqrt(r² - (h - by)²) - 1 with r² - h² = 1, h = r cos.
    let more = by * (2.0 / angle.tan() - by);
    more / ((1.0 + more).sqrt() + 1.0)
}

fn flat_cone(topo: &mut Topology, angle: f64) -> (SolidId, Vec3) {
    (make_cone(topo, 1.0, 0.0, angle.tan()).unwrap(), -Z)
}

/// A cylinder's segment two units wide, a unit long.
fn segment(topo: &mut Topology, angle: f64) -> (SolidId, Vec3) {
    let (radius, back) = (1.0 / angle.sin(), 1.0 / angle.tan());
    let round = arc(topo, p(-back, 0.0, 0.0), radius, -angle, angle);
    let (start, end) = {
        let edge = topo.edge(round).unwrap();
        (edge.start(), edge.end())
    };
    let chord = topo.add_edge(Edge::new(end, start, EdgeCurve::Line));
    let edges = vec![
        OrientedEdge::new(round, true),
        OrientedEdge::new(chord, true),
    ];
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    let face = topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane { normal: Z, d: 0.0 },
    ));
    let solid = remus_operations::extrude::extrude(topo, face, Z, 1.0).unwrap();
    (solid, -X)
}

/// A half space as a box: `out` is the way out of what it leaves.
fn beyond(topo: &mut Topology, at: Point3, out: Vec3, size: f64) -> SolidId {
    let tool = make_box(topo, size, size, size).unwrap();
    shifted(topo, tool, -0.5 * size, -0.5 * size, 0.0);
    let tilt = out.x().atan2(out.z());
    moved(topo, tool, &Mat4::rotation_y(tilt));
    shifted(topo, tool, at.x(), at.y(), at.z())
}

/// A unit cylinder under a cap that meets its wall at `angle` at the top.
fn oblique_rod(topo: &mut Topology, angle: f64) -> (SolidId, Vec3) {
    let length = 2.0 / angle.tan();
    let rod = make_cylinder(topo, 1.0, length + 2.0).unwrap();
    let out = Vec3::new(-angle.cos(), 0.0, angle.sin());
    let tool = beyond(topo, p(-1.0, 0.0, 1.0), out, 4.0 * (length + 2.0));
    let solid = boolean(topo, BooleanOp::Cut, rod, tool).unwrap();
    (solid, out)
}

/// What a round carrier about the z axis and the plane `z = 0` bound above
/// it: the plane's face within circles of the radii given, the largest first.
fn dome(topo: &mut Topology, carrier: FaceSurface, radii: &[f64]) -> (SolidId, Vec3) {
    let mut wires = [Vec::new(), Vec::new()];
    for (i, &radius) in radii.iter().enumerate() {
        let rim = make_circle_edge(topo, p(0.0, 0.0, 0.0), Z, radius, 1e-7).unwrap();
        // Round the dome's outward normal with the material on the left, and
        // the other way round the plane's.
        for (wires, ahead) in wires.iter_mut().zip([i == 0, i != 0]) {
            let wire = Wire::new(vec![OrientedEdge::new(rim, ahead)], true).unwrap();
            wires.push(topo.add_wire(wire));
        }
    }
    let plane = FaceSurface::Plane { normal: -Z, d: 0.0 };
    let faces = wires
        .into_iter()
        .zip([carrier, plane])
        .map(|(wires, surface)| topo.add_face(Face::new(wires[0], wires[1..].to_vec(), surface)))
        .collect();
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    let solid = topo.add_solid(Solid::new(shell, vec![]));
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    (solid, -Z)
}

/// The cap of a ball over a plane.
fn ball_cap(topo: &mut Topology, angle: f64) -> (SolidId, Vec3) {
    let center = p(0.0, 0.0, -1.0 / angle.tan());
    let ball = SphericalSurface::new(center, 1.0 / angle.sin()).unwrap();
    dome(topo, FaceSurface::Sphere(ball), &[1.0])
}

/// How far out the ring's core runs, in tube radii.
const RING: f64 = 3.0;

/// The top of a ring over a plane: two rims, a unit either side of the core.
fn ring_cap(topo: &mut Topology, angle: f64) -> (SolidId, Vec3) {
    let (tube, center) = (1.0 / angle.sin(), p(0.0, 0.0, -1.0 / angle.tan()));
    let ring = ToroidalSurface::new(center, RING * tube, tube).unwrap();
    let radii = [RING * tube + 1.0, RING * tube - 1.0];
    dome(topo, FaceSurface::Torus(ring), &radii)
}

const CORNERS: [Corner; 5] = [
    Corner {
        name: "cone and plane",
        blank: flat_cone,
        gain: |angle, by| by / angle.tan(),
        tool: |topo, _, past| pillar(topo, 1.0 + past),
    },
    Corner {
        name: "cylinder and plane along a ruling",
        blank: segment,
        gain: cap_gain,
        tool: |topo, _, past| {
            let tool = make_box(topo, 4.0, 2.0 + 2.0 * past, 4.0).unwrap();
            shifted(topo, tool, -2.0, -1.0 - past, -2.0)
        },
    },
    Corner {
        name: "cylinder and oblique plane",
        blank: oblique_rod,
        gain: |angle, by| by / angle.sin(),
        tool: |topo, angle, past| {
            // Notched: a box is read by the shortcuts for convex operands,
            // before any proof, on some routes.
            let height = 2.0 + 2.0 / angle.tan() + past;
            let block = make_box(topo, 6.0, 4.0, height).unwrap();
            let notch = make_box(topo, 1.0, 1.0, 1.0).unwrap();
            shifted(topo, notch, 5.0, 1.5, 0.5);
            let tool = boolean(topo, BooleanOp::Cut, block, notch).unwrap();
            shifted(topo, tool, -2.0, -2.0, -1.0)
        },
    },
    Corner {
        name: "sphere and plane",
        blank: ball_cap,
        gain: cap_gain,
        tool: |topo, _, past| pillar(topo, 1.0 + past),
    },
    Corner {
        name: "torus and plane",
        blank: ring_cap,
        gain: cap_gain,
        tool: |topo, angle, past| pillar(topo, RING / angle.sin() + 1.0 + past),
    },
];

/// Curved and planar faces that meet at anything from `1e-4` to half a
/// radian, the plane stored up to the stated tolerance off their edge: the
/// tool holds every stored edge, and never reads as holding the blank while
/// the carriers' own corner stands out of it.
fn never_empty_past_a_tool(corner: &Corner) {
    never_empty(corner, BooleanOp::Cut, corner.tool);
}

fn never_empty(corner: &Corner, op: BooleanOp, tool: Tool) {
    let mut pairs = Vec::new();
    for step in 0..10 {
        let angle = 1e-4 * 5000.0_f64.powf(f64::from(step) / 9.0);
        pairs.extend([1e-7, 1e-6, 1e-5].map(|by| Off { angle, by, at: 0.0 }));
    }
    let asked = never_empty_at(corner, op, tool, &pairs);
    assert!(asked > 100, "{asked}");
}

/// A corner's angle, how far its plane is off, and how far out along the y
/// axis, which lies in every corner's plane, the operands are placed.
struct Off {
    angle: f64,
    by: f64,
    at: f64,
}

/// How many readings the pairs came to, none of them empty.
fn never_empty_at(corner: &Corner, op: BooleanOp, tool: Tool, pairs: &[Off]) -> usize {
    let mut wrong = Vec::new();
    let mut asked = 0;
    for &Off { angle, by, at } in pairs {
        let mut topo = Topology::new();
        let (blank, facing) = (corner.blank)(&mut topo, angle);
        if at == 0.0 {
            displaced(&mut topo, blank, facing, by);
        } else {
            shifted(&mut topo, blank, 0.0, at, 0.0);
            offset_plane(&mut topo, blank, facing, by);
        }
        let gain = (corner.gain)(angle, by);
        for share in [0.9, 0.2] {
            // Past the tool by more than the linear tolerance.
            if share * gain <= 1.5e-7 {
                continue;
            }
            let tool = tool(&mut topo, angle, (1.0 - share) * gain);
            shifted(&mut topo, tool, 0.0, at, 0.0);
            let entities = boolean_with_entity_evolution(&mut topo, op, blank, tool);
            let entities = answer(&topo, entities.map(|r| r.0));
            let plain = plain(&mut topo, op, blank, tool);
            for (route, answer) in [("plain", plain), ("entity history", entities)] {
                asked += 1;
                if answer == Answer::Empty {
                    wrong.push(format!(
                        "{} at {angle:.1e}, {by:.0e} off, {:.1e} out, {at:.0e} away: {route}",
                        corner.name,
                        share * gain
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    asked
}

/// A slab with a hole of the shape of the corner's tool.
fn holed(topo: &mut Topology, tool: SolidId) -> SolidId {
    let slab = make_box(topo, 10.0, 10.0, 3.0).unwrap();
    shifted(topo, slab, -5.0, -5.0, -1.5);
    boolean(topo, BooleanOp::Cut, slab, tool).unwrap()
}

/// The same corners in a hole, whose wall the carriers' own corner enters.
#[test]
fn corners_in_a_hole_are_never_empty() {
    let round: Tool = |topo, angle, past| {
        let tool = (CORNERS[0].tool)(topo, angle, past);
        holed(topo, tool)
    };
    let square: Tool = |topo, angle, past| {
        let tool = (CORNERS[1].tool)(topo, angle, past);
        holed(topo, tool)
    };
    for (corner, hole) in CORNERS.iter().zip([round, square]) {
        never_empty(corner, BooleanOp::Intersect, hole);
        let mut topo = Topology::new();
        let (blank, facing) = (corner.blank)(&mut topo, 0.5);
        displaced(&mut topo, blank, facing, 1e-6);
        let hole = hole(&mut topo, 0.5, 0.05);
        let read = plain(&mut topo, BooleanOp::Intersect, blank, hole);
        assert_eq!(read, Answer::Empty, "{}", corner.name);
    }
}

#[test]
fn corners_of_cones_past_a_tool_are_never_empty() {
    never_empty_past_a_tool(&CORNERS[0]);
}

#[test]
fn corners_of_cylinders_along_a_ruling_past_a_tool_are_never_empty() {
    never_empty_past_a_tool(&CORNERS[1]);
}

#[test]
fn corners_of_cylinders_under_an_oblique_plane_past_a_tool_are_never_empty() {
    never_empty_past_a_tool(&CORNERS[2]);
}

#[test]
fn corners_of_balls_past_a_tool_are_never_empty() {
    never_empty_past_a_tool(&CORNERS[3]);
}

#[test]
fn corners_of_rings_past_a_tool_are_never_empty() {
    never_empty_past_a_tool(&CORNERS[4]);
}

/// The same corners at half a radian, their plane as far off, in a tool well
/// clear of them: still cut away, but for the round carriers, which are read
/// whole.
#[test]
fn certified_corners_are_cut_away() {
    for corner in &CORNERS[..3] {
        for by in [0.0, 1e-6, 1e-5] {
            let mut topo = Topology::new();
            let (blank, facing) = (corner.blank)(&mut topo, 0.5);
            displaced(&mut topo, blank, facing, by);
            let tool = (corner.tool)(&mut topo, 0.5, 0.05);
            let read = plain(&mut topo, BooleanOp::Cut, blank, tool);
            assert_eq!(read, Answer::Empty, "{}, {by} off", corner.name);
        }
    }
}

/// A flat cone against planes, whose certificates read hulls of the stored
/// boundary: a box that ends, or starts, between its stored rim and its
/// carriers' own. Asked of the entity route, which reads no shortcut for
/// convex operands before the proof.
#[test]
fn a_flat_cones_own_corner_is_not_read_past_a_plane() {
    let mut wrong = Vec::new();
    for height in [2e-5, 2e-4, 2e-3, 2e-2, 0.2] {
        for by in [6e-10, 5e-9, 1e-7, 1e-6, 1e-5] {
            for share in [0.9, 0.5] {
                let gain = 2.0 * by / height;
                let past = (1.0 - share) * gain;
                if share * gain <= 1.5e-7 {
                    continue;
                }
                let mut topo = Topology::new();
                let blank = make_cone(&mut topo, 2.0, 0.0, height).unwrap();
                displaced(&mut topo, blank, -Z, by);
                let r = 2.0 + past;
                let around = make_box(&mut topo, 2.0 * r, 2.0 * r, 1.0).unwrap();
                shifted(&mut topo, around, -r, -r, -0.5);
                let beside = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
                shifted(&mut topo, beside, r, -0.5, -0.5);
                for (op, tool) in [(BooleanOp::Cut, around), (BooleanOp::Intersect, beside)] {
                    let read = boolean_with_entity_evolution(&mut topo, op, blank, tool);
                    if answer(&topo, read.map(|r| r.0)) == Answer::Empty {
                        wrong.push(format!(
                            "{op:?} at {height}, {by:.0e} off, {:.1e} shared",
                            share * gain
                        ));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// How far off a plane may be, `at` from the origin, with every reading of it
/// in world coordinates put down to their rounding.
fn within_the_rounding(at: f64) -> f64 {
    80.0 * f64::EPSILON * at
}

/// Corners whose plane is off by no more than the rounding of the world
/// coordinates, far out and as flat as each is built.
fn within_the_rounding_never_empty(corner: &Corner, angles: &[f64]) {
    let mut pairs = Vec::new();
    for at in [1e2, 1e3, 1e4, 1e5, 1e6] {
        for &angle in angles {
            let off = [1.0, 0.5, 0.1].map(|share| share * within_the_rounding(at));
            pairs.extend(off.map(|by| Off { angle, by, at }));
        }
    }
    let asked = never_empty_at(corner, BooleanOp::Cut, corner.tool, &pairs);
    assert!(5 * asked >= 2 * pairs.len(), "{asked}");
}

/// Boxes beside a unit disc and around it, which the shortcuts before the
/// engine read against the blank's stored boundary.
const BESIDE: Tool = |topo, _, past| {
    let tool = make_box(topo, 1.0, 1.0, 1.0).unwrap();
    shifted(topo, tool, 1.0 + past, -0.5, -0.5)
};
const AROUND: Tool = |topo, _, past| {
    let side = 2.0 + 2.0 * past;
    let tool = make_box(topo, side, side, 4.0).unwrap();
    shifted(topo, tool, -1.0 - past, -1.0 - past, -2.0)
};

#[test]
fn flat_cones_off_by_the_rounding_are_never_empty() {
    let angles = [1e-6, 1e-5, 5e-5, 1e-4, 1e-3, 1e-2];
    within_the_rounding_never_empty(&CORNERS[0], &angles);
    let mut pairs = Vec::new();
    for at in [1e2, 1e4, 1e6] {
        for angle in [1e-6, 1e-5, 1e-4] {
            let by = 0.9 * within_the_rounding(at);
            pairs.push(Off { angle, by, at });
        }
    }
    let round: Tool = |topo, angle, past| {
        let tool = (CORNERS[0].tool)(topo, angle, past);
        holed(topo, tool)
    };
    for (op, tool) in [
        (BooleanOp::Intersect, round),
        (BooleanOp::Intersect, BESIDE),
        (BooleanOp::Cut, AROUND),
    ] {
        assert!(never_empty_at(&CORNERS[0], op, tool, &pairs) >= 20);
    }
}

const SHALLOW: [f64; 5] = [1e-4, 5e-4, 2e-3, 1e-2, 0.05];

#[test]
fn segments_off_by_the_rounding_are_never_empty() {
    within_the_rounding_never_empty(&CORNERS[1], &SHALLOW);
}

#[test]
fn oblique_rods_off_by_the_rounding_are_never_empty() {
    within_the_rounding_never_empty(&CORNERS[2], &[1e-4, 5e-4, 2e-3, 0.05]);
}

#[test]
fn steeper_oblique_rods_off_by_the_rounding_are_never_empty() {
    within_the_rounding_never_empty(&CORNERS[2], &[1e-2]);
}

#[test]
fn ball_caps_off_by_the_rounding_are_never_empty() {
    within_the_rounding_never_empty(&CORNERS[3], &SHALLOW);
}

#[test]
fn ring_caps_off_by_the_rounding_are_never_empty() {
    within_the_rounding_never_empty(&CORNERS[4], &SHALLOW);
}

#[test]
fn ball_caps_beside_and_inside_boxes_are_never_empty() {
    let mut pairs = Vec::new();
    for at in [1e3, 1e4, 1e5, 1e6] {
        for angle in [1e-4, 5e-4, 2e-3] {
            let by = 0.9 * within_the_rounding(at);
            pairs.push(Off { angle, by, at });
        }
    }
    for (op, tool) in [(BooleanOp::Intersect, BESIDE), (BooleanOp::Cut, AROUND)] {
        assert!(never_empty_at(&CORNERS[3], op, tool, &pairs) >= 20);
    }
}

/// As flat and as far out, but exact: still cut away by a tool that clears
/// them, and kept out of a box beside them.
#[test]
fn exact_flat_cones_are_still_cut_away() {
    for at in [0.0, 1e2, 1e4] {
        for angle in [1e-4, 1e-3, 1e-2, 0.5] {
            let mut topo = Topology::new();
            let (blank, _) = flat_cone(&mut topo, angle);
            let tool = pillar(&mut topo, 1.001);
            let beside = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
            shifted(&mut topo, beside, 1.001, -0.5, -0.5);
            for solid in [blank, tool, beside] {
                shifted(&mut topo, solid, 0.0, at, 0.0);
            }
            for (op, tool) in [(BooleanOp::Cut, tool), (BooleanOp::Intersect, beside)] {
                let read = plain(&mut topo, op, blank, tool);
                assert_eq!(read, Answer::Empty, "{op:?} at {angle}, {at} out");
            }
        }
    }
}

/// The reviewer's pair: far from the origin, the plane off by less than the
/// rounding of the world coordinates. `1e-10` there still moves the corner by
/// `2e-6`, half of it past the tool.
#[test]
fn a_corner_moved_within_the_rounding_is_not_cut_away() {
    let mut topo = Topology::new();
    let blank = make_cone(&mut topo, 2.0, 0.0, 1e-4).unwrap();
    shifted(&mut topo, blank, 1e4, 0.0, 0.0);
    offset_plane(&mut topo, blank, -Z, 1e-10);
    let half = 2.000_001;
    let tool = make_box(&mut topo, 2.0 * half, 2.0 * half, 1.0).unwrap();
    shifted(&mut topo, tool, -half, -half, -0.5);
    shifted(&mut topo, tool, 1e4, 0.0, 0.0);
    let answers = routes(&mut topo, BooleanOp::Cut, blank, tool);
    let empty: Vec<_> = answers.iter().filter(|r| r.1 == Answer::Empty).collect();
    assert!(empty.is_empty(), "{empty:?}");
}
