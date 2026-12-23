//! Booleans of tapered ruled lofts with a placed cylinder or box, as a
//! construction checker builds them (profile faces from lines and arcs,
//! `loft_tapered`, primitives placed by a rigid frame, exact-only booleans).
//!
//! Two wrong answers:
//!
//! - A star loft crossed by a thin cylinder that pokes out of both caps:
//!   `cylinder − loft` kept one of its two wedges (0.034 mm³ short of
//!   `|b| − |a ∩ b|`) and the union was refused. Each wedge is bounded by a
//!   lens of the cylinder's rim arc, the cap's chord and the wall's plane
//!   section (an ellipse); shell assembly merged the ellipse into the rim
//!   arc, folding the wall piece away (see
//!   `regress_cylinder_rim_section_lens.rs` for the closed form).
//! - A rounded-rectangle loft less a box leaves two lumps 0.03 apart. The
//!   result was right, but validation read it as overlapping lumps: its
//!   parity probe meshed each trimmed ruled wall as its whole carrier, so a
//!   vertex of the small lump read as inside the big one ("shell is
//!   disconnected").
//!
//! Each case is held to the volume identities of the four operations in both
//! operand orders, exact quality, strict validation and its lump count.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::unreadable_literal
)]

use std::f64::consts::{FRAC_PI_2, PI};

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::loft::loft_tapered;
use remus_operations::measure::mass_properties;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::transform::transform_solid;
use remus_operations::validate::{Severity, validate_solid};
use remus_topology::Topology;
use remus_topology::builder::wire_plane;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

const TOL: f64 = 1e-7;

enum Seg {
    Line([f64; 2]),
    Arc {
        c: [f64; 2],
        r: f64,
        start: f64,
        sweep: f64,
    },
}

/// A segment's start, carrier and trim.
type Span = (Point3, EdgeCurve, Option<(f64, f64)>);

/// A planar profile face at height `z`; each segment starts where the
/// previous one ends.
fn profile(topo: &mut Topology, z: f64, segs: &[Seg]) -> FaceId {
    let at = |p: [f64; 2]| Point3::new(p[0], p[1], z);
    let spans: Vec<Span> = segs
        .iter()
        .map(|s| match *s {
            Seg::Line(a) => (at(a), EdgeCurve::Line, None),
            Seg::Arc { c, r, start, sweep } => {
                let circle = Circle3D::with_axes(
                    at(c),
                    Vec3::new(0.0, 0.0, 1.0),
                    r,
                    Vec3::new(1.0, 0.0, 0.0),
                    Vec3::new(0.0, 1.0, 0.0),
                )
                .unwrap();
                (
                    at([c[0] + r * start.cos(), c[1] + r * start.sin()]),
                    EdgeCurve::Circle(circle),
                    Some((start, start + sweep)),
                )
            }
        })
        .collect();
    let n = spans.len();
    let verts: Vec<_> = spans
        .iter()
        .map(|s| topo.add_vertex(Vertex::new(s.0, TOL)))
        .collect();
    let mut edges = Vec::new();
    for (i, (_, curve, trim)) in spans.into_iter().enumerate() {
        let mut e = Edge::with_tolerance(verts[i], verts[(i + 1) % n], curve, trim.map(|_| TOL));
        e.set_trim(trim);
        edges.push(OrientedEdge::new(topo.add_edge(e), true));
    }
    let w = topo.add_wire(Wire::new(edges, true).unwrap());
    let (normal, d) = wire_plane(topo, w).unwrap();
    topo.add_face(Face::new(w, vec![], FaceSurface::Plane { normal, d }))
}

fn loft(topo: &mut Topology, segs: impl Fn(f64) -> Vec<Seg>, scale: f64, h: f64) -> SolidId {
    let bottom = profile(topo, 0.0, &segs(1.0));
    let top = profile(topo, h, &segs(scale));
    loft_tapered(topo, bottom, top, scale, h).unwrap()
}

fn polygon(points: &[[f64; 2]], k: f64) -> Vec<Seg> {
    points
        .iter()
        .map(|p| Seg::Line([p[0] * k, p[1] * k]))
        .collect()
}

fn place(topo: &mut Topology, s: SolidId, frame: [[f64; 3]; 4]) {
    let [o, x, y, z] = frame;
    let m = Mat4([
        [x[0], y[0], z[0], o[0]],
        [x[1], y[1], z[1], o[1]],
        [x[2], y[2], z[2], o[2]],
        [0.0, 0.0, 0.0, 1.0],
    ]);
    transform_solid(topo, s, &m).unwrap();
}

fn volume(topo: &Topology, s: SolidId) -> f64 {
    mass_properties(topo, s).unwrap().mass
}

fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

/// Face components of a solid joined through shared edges.
fn lumps(topo: &Topology, s: SolidId) -> usize {
    let faces = solid_faces(topo, s).unwrap();
    let edges: Vec<Vec<_>> = faces
        .iter()
        .map(|&f| {
            let face = topo.face(f).unwrap();
            std::iter::once(face.outer_wire())
                .chain(face.inner_wires().iter().copied())
                .flat_map(|w| {
                    topo.wire(w)
                        .unwrap()
                        .edges()
                        .iter()
                        .map(OrientedEdge::edge)
                        .collect::<Vec<_>>()
                })
                .collect()
        })
        .collect();
    let mut parent: Vec<usize> = (0..faces.len()).collect();
    for i in 0..faces.len() {
        for j in i + 1..faces.len() {
            if edges[i].iter().any(|e| edges[j].contains(e)) {
                let (a, b) = (root(&mut parent, i), root(&mut parent, j));
                parent[a] = b;
            }
        }
    }
    (0..faces.len())
        .filter(|&i| root(&mut parent, i) == i)
        .count()
}

struct Outcome {
    volume: f64,
    lumps: usize,
}

/// One exact-only boolean on fresh operands: exact, strictly valid.
fn run(build: &dyn Fn(&mut Topology) -> (SolidId, SolidId), op: BooleanOp, swap: bool) -> Outcome {
    let mut topo = Topology::new();
    let (a, b) = build(&mut topo);
    let (x, y) = if swap { (b, a) } else { (a, b) };
    let label = format!("{op:?} swap {swap}");
    let mut context = OperationContext::new();
    context.fallback = FallbackPolicy::ExactOnly;
    let out = boolean_with_context(&mut topo, op, x, y, &context)
        .unwrap_or_else(|e| panic!("{label}: refused: {e}"));
    assert!(
        matches!(out.quality, BooleanQuality::Exact),
        "{label}: not exact: {:?}",
        out.quality
    );
    let errors: Vec<_> = validate_solid(&topo, out.solid)
        .unwrap()
        .issues
        .into_iter()
        .filter(|i| i.severity == Severity::Error)
        .map(|i| i.description)
        .collect();
    assert!(errors.is_empty(), "{label}: invalid: {errors:?}");
    Outcome {
        volume: volume(&topo, out.solid),
        lumps: lumps(&topo, out.solid),
    }
}

/// Every operation in both orders against the operands' volumes; returns
/// the lump counts of `a ∖ b` and `b ∖ a`.
fn identities(build: &dyn Fn(&mut Topology) -> (SolidId, SolidId)) -> (usize, usize) {
    let mut topo = Topology::new();
    let (a, b) = build(&mut topo);
    let (va, vb) = (volume(&topo, a), volume(&topo, b));
    let tol = 1e-9 * (va + vb);
    let common = run(build, BooleanOp::Intersect, false);
    let common_swapped = run(build, BooleanOp::Intersect, true);
    let union = run(build, BooleanOp::Fuse, false);
    let union_swapped = run(build, BooleanOp::Fuse, true);
    let a_less_b = run(build, BooleanOp::Cut, false);
    let b_less_a = run(build, BooleanOp::Cut, true);
    let checks = [
        ("|a ∩ b| = |b ∩ a|", common.volume - common_swapped.volume),
        ("|a ∪ b| = |b ∪ a|", union.volume - union_swapped.volume),
        (
            "|a ∖ b| + |a ∩ b| = |a|",
            a_less_b.volume + common.volume - va,
        ),
        (
            "|b ∖ a| + |a ∩ b| = |b|",
            b_less_a.volume + common.volume - vb,
        ),
        (
            "|a ∪ b| + |a ∩ b| = |a| + |b|",
            union.volume + common.volume - va - vb,
        ),
    ];
    for (name, off) in checks {
        assert!(off.abs() <= tol, "{name}: off by {off:e}");
    }
    assert!(common.volume > tol, "the operands overlap");
    (a_less_b.lumps, b_less_a.lumps)
}

const STAR10: [[f64; 2]; 10] = [
    [5.174781160162389, 2.2173906321114587],
    [1.442626804243993, 2.4195588668826686],
    [-0.5097684891799474, 5.606720731264083],
    [-1.8553410278562659, 2.119704431515638],
    [-5.4898354128692795, 1.24775334523841],
    [-2.589290620181331, -1.1095094821022302],
    [-2.8831363886160823, -4.835566754330362],
    [0.2550714178329074, -2.80541900229511],
    [3.707959130502915, -4.2362979542835895],
    [2.746933425960694, -0.6243348140009684],
];

/// A star loft crossed by a cylinder poking out of its bottom cap by a thin
/// wedge and out of its top by another.
fn star_loft_and_cylinder(topo: &mut Topology) -> (SolidId, SolidId) {
    let a = loft(
        topo,
        |k| polygon(&STAR10, k),
        1.332_307_456_708_864_2,
        11.441_097_541_716_59,
    );
    let b = make_cylinder(topo, 0.651_228_516_127_252, 12.0).unwrap();
    place(
        topo,
        b,
        [
            [
                0.227_962_503_939_319_83,
                -1.946_290_619_937_368,
                11.391_526_280_912_583,
            ],
            [
                0.999_277_976_796_770_8,
                0.012_333_385_076_714_566,
                -0.035_936_231_041_969_594,
            ],
            [0.0, -0.945_845_840_986_251_1, -0.324_616_150_382_280_26],
            [
                -0.037_993_750_656_553_305,
                0.324_381_769_989_561_3,
                -0.945_162_918_342_381_3,
            ],
        ],
    );
    (a, b)
}

#[test]
fn star_loft_keeps_both_cylinder_wedges() {
    let (_, b_less_a) = identities(&star_loft_and_cylinder);
    assert_eq!(b_less_a, 2, "cylinder − loft: one wedge past each cap");
}

const STAR16: [[f64; 2]; 16] = [
    [3.738943512823425, 4.026627871741862],
    [1.1222241752572484, 3.02105806180312],
    [-0.203423561032531, 5.491088185814321],
    [-1.342678317523393, 2.929742966195155],
    [-4.026627871741861, 3.738943512823425],
    [-3.0210580618031195, 1.1222241752572486],
    [-5.491088185814321, -0.20342356103253065],
    [-2.929742966195155, -1.3426783175233927],
    [-3.7389435128234254, -4.026627871741861],
    [-1.1222241752572475, -3.0210580618031204],
    [0.20342356103253031, -5.491088185814321],
    [1.3426783175233914, -2.929742966195156],
    [4.02662787174186, -3.7389435128234254],
    [3.0210580618031204, -1.1222241752572477],
    [5.491088185814321, 0.20342356103252998],
    [2.929742966195156, 1.3426783175233912],
];

/// A sixteen-point star crossed by a wider cylinder through both caps.
fn star16_loft_and_cylinder(topo: &mut Topology) -> (SolidId, SolidId) {
    let a = loft(
        topo,
        |k| polygon(&STAR16, k),
        1.177_381_934_483_543_2,
        10.841_119_257_889_165,
    );
    let b = make_cylinder(topo, 0.885_549_461_793_913_9, 12.0).unwrap();
    place(
        topo,
        b,
        [
            [
                -0.480_630_120_860_639_2,
                -4.642_745_279_384_359,
                9.190_693_705_827_757,
            ],
            [
                0.996_786_429_355_766_9,
                -0.062_184_367_880_140_555,
                0.050_496_719_136_279_05,
            ],
            [0.0, -0.630_381_454_818_402_5, -0.776_285_528_282_625_3],
            [
                0.080_105_020_143_439_87,
                0.773_790_879_897_393_1,
                -0.628_355_679_480_529,
            ],
        ],
    );
    (a, b)
}

#[test]
fn sixteen_point_star_loft_with_cylinder() {
    let (_, b_less_a) = identities(&star16_loft_and_cylinder);
    assert_eq!(b_less_a, 2, "cylinder − loft: one piece past each cap");
}

fn rounded_rectangle(k: f64) -> Vec<Seg> {
    let s = |p: [f64; 2]| [p[0] * k, p[1] * k];
    vec![
        Seg::Arc {
            c: s([-3.828325522150626, -3.9458350913904625]),
            r: 0.6351074332115761 * k,
            start: PI,
            sweep: FRAC_PI_2,
        },
        Seg::Line(s([-3.828325522150626, -4.5809425246020385])),
        Seg::Arc {
            c: s([0.9715085156172405, -1.0890180848570767]),
            r: 3.491924439744962 * k,
            start: -FRAC_PI_2,
            sweep: FRAC_PI_2,
        },
        Seg::Line(s([4.463432955362202, -1.0890180848570772])),
        Seg::Line(s([4.463432955362202, 4.5809425246020385])),
        Seg::Arc {
            c: s([-3.435428900758988, 3.552938469998825]),
            r: 1.0280040546032139 * k,
            start: FRAC_PI_2,
            sweep: FRAC_PI_2,
        },
        Seg::Line(s([-4.463432955362202, 3.552938469998825])),
    ]
}

/// A rounded-rectangle loft (ruled NURBS walls on its arcs) and a tilted box
/// whose corner leaves a chip of the loft apart from the rest.
fn rounded_loft_and_box(topo: &mut Topology) -> (SolidId, SolidId) {
    let a = loft(
        topo,
        rounded_rectangle,
        0.377_312_376_514_571_2,
        5.837_621_886_040_623_5,
    );
    let b = make_box(topo, 12.0, 12.0, 12.0).unwrap();
    place(
        topo,
        b,
        [
            [
                -4.480_850_706_386_268,
                -0.681_086_957_309_115,
                -4.290_649_818_297_145,
            ],
            [
                0.816_139_473_091_415,
                0.507_090_390_915_343_2,
                0.277_084_275_813_041_4,
            ],
            [
                -2.775_557_561_562_891_4e-17,
                -0.479_504_880_365_542_73,
                0.877_539_212_631_336_7,
            ],
            [
                0.577_854_964_902_152,
                -0.716_194_390_613_994_5,
                -0.391_342_860_406_296_07,
            ],
        ],
    );
    (a, b)
}

#[test]
fn rounded_loft_less_box_is_two_valid_lumps() {
    let (a_less_b, _) = identities(&rounded_loft_and_box);
    assert_eq!(a_less_b, 2, "loft − box: the chip and the rest");
}

/// A separate closed component *inside* the material must still fail
/// validation. At z = 1..1.25 the rounded loft surrounds this box. The
/// cutter's local z is negative even at the box's closest corner
/// (0.25, 1, 1), so the cut leaves all of that material in place.
#[test]
fn buried_component_inside_a_trimmed_loft_is_rejected() {
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;

    let mut topo = Topology::new();
    let (a, b) = rounded_loft_and_box(&mut topo);
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let cut = boolean_with_context(&mut topo, BooleanOp::Cut, a, b, &context).unwrap();
    assert!(matches!(cut.quality, BooleanQuality::Exact));
    assert!(validate_solid(&topo, cut.solid).unwrap().is_valid());
    let buried = make_box(&mut topo, 0.25, 0.25, 0.25).unwrap();
    transform_solid(&mut topo, buried, &Mat4::translation(0.0, 1.0, 1.0)).unwrap();

    let mut faces = solid_faces(&topo, cut.solid).unwrap();
    faces.extend(solid_faces(&topo, buried).unwrap());
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    let invalid = topo.add_solid(Solid::new(shell, vec![]));
    let report = validate_solid(&topo, invalid).unwrap();
    assert!(
        report
            .issues
            .iter()
            .any(|issue| issue.severity == Severity::Error
                && issue.description.starts_with("shell is disconnected")),
        "{:?}",
        report.issues
    );
}
