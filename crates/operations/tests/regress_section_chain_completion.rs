//! Section chains that stopped short of the face boundary they cross, so the
//! face's chart arrangement found a dangling chain end and the exact boolean
//! was refused as `ExactOnlyUnattainable`. Two causes in phase FF, each where
//! the section is made, each checked against closed forms here.
//!
//! **A closed window ending at its curve's seam sample.** Phase FF trims a
//! closed section that leaves either face to its windows inside both, and
//! bisects each window's ends onto the boundary between an in-sample and the
//! out-sample beside it. A window starting at sample 0 or ending at the seam
//! duplicate was left at that sample, inside both faces: the wall section of
//! two crossing cylinders (the conformance suite's
//! `crossing-cylinders-f1dddf92bac97e90`) ended `0.36` short of the tilted
//! cylinder's rim, while the rim's cap arc on the upright wall reached it.
//! The sample beside the seam is read periodically, as the curve evaluates,
//! so those ends are now bisected like every other, except where the seam
//! sample lies on a face's boundary edge (a keyway's end-wall section,
//! starting where the wall meets the slot's flat side): bisected there, the
//! window ended a rounding past the edge and wrapped, and the keyway cut was
//! refused. Such an end stays on the sample, as before.
//!
//! **A thin cap lens probed off its partner face.** The eighth pin of a ring
//! fused one at a time (`booleans/patterns/ring-of-pins-in-one-operation`)
//! meets the seventh, whose rim circle enters the eighth pin's bottom cap for
//! a 25° arc, from the eighth pin's wall to the seventh pin's seam, where its
//! wall is split in two. Phase FF sampled that arc twice and dropped the
//! circle as a graze. The thin cap-lens certificate (#1742) probed only the
//! middle of the circle's stretch inside the cap, which lies on the other
//! piece of the split wall. It now also probes the middle of the sampled run
//! inside both faces, held to the same proof, and a chart left incomplete by
//! a dropped lens is retried with the lens kept, as a failed exact path
//! already was. No gate changed: the retry's result meets every gate the
//! first run did.
//!
//! **A lens with no sample inside both faces.** Where a pin's seam lies
//! inside the next pin round the ring, the earlier pin's wall is split along
//! that seam, and the piece below it holds only the few degrees of the rim
//! between the seam and the next pin's wall. No sample of the rim circle
//! fell there, so the sampled run was empty and only the stretch's middle,
//! on the wall's other piece, was probed. The certificate now also probes
//! the middles of the circle's arcs between its crossings with both faces'
//! boundaries (the arcs the split-circle writer keeps or drops whole), each
//! taken only where the wall's exact ruling-and-arc reading puts it on the
//! wall.
//!
//! Each result is held to strict validation, its volume (a closed form, or
//! inclusion–exclusion across the three operations), a closed edge-manifold
//! display mesh and ray-cast material probes, at three scales, at the origin
//! and far from it. Cases these fixes do not reach are kept as ignored
//! ready repros.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{PI, TAU};

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::chord::DEFAULT_ANGULAR_TOL;
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::curves::Circle3D;
use remus_math::mat::Mat4;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean, boolean_with_context};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::extrude::extrude_preserving_curves;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::make_cylinder;
use remus_operations::tessellate::{edge_census, tessellate_solid_grouped_with_tolerance};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::builder::wire_plane;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::Wire;
use remus_topology::{OrientedEdge, Topology};

const FAR: [f64; 3] = [-900.0, 400.0, 1300.0];

/// A similarity: scale `s` about the origin after moving by `off`.
#[derive(Clone, Copy)]
struct Scene {
    s: f64,
    off: [f64; 3],
}

impl Scene {
    fn world(self, p: [f64; 3]) -> Point3 {
        Point3::new(
            (p[0] + self.off[0]) * self.s,
            (p[1] + self.off[1]) * self.s,
            (p[2] + self.off[2]) * self.s,
        )
    }

    /// A cylinder of radius `r` and height `h` placed by the frame
    /// `(o; x, y, z)` given in scene coordinates.
    fn cylinder(self, topo: &mut Topology, r: f64, h: f64, frame: [[f64; 3]; 4]) -> SolidId {
        let [o, x, y, z] = frame;
        let c = make_cylinder(topo, r * self.s, h * self.s).unwrap();
        let o = self.world(o);
        let m = Mat4([
            [x[0], y[0], z[0], o.x()],
            [x[1], y[1], z[1], o.y()],
            [x[2], y[2], z[2], o.z()],
            [0.0, 0.0, 0.0, 1.0],
        ]);
        transform_solid(topo, c, &m).unwrap();
        c
    }
}

fn check_valid_and_closed(topo: &Topology, body: SolidId, scene: Scene, what: &str) {
    let report = validate_solid(topo, body).unwrap();
    assert!(
        report.is_valid(),
        "{what}: invalid B-rep: {:?}",
        report.issues
    );
    let (mesh, _) =
        tessellate_solid_grouped_with_tolerance(topo, body, 0.05 * scene.s, DEFAULT_ANGULAR_TOL)
            .unwrap();
    let census = edge_census(&mesh);
    assert_eq!(
        (census.boundary_edges, census.non_manifold_edges),
        (0, 0),
        "{what}: open or non-manifold display mesh"
    );
}

fn volume(topo: &Topology, body: SolidId, scene: Scene) -> f64 {
    solid_volume(topo, body, 1e-3 * scene.s).unwrap()
}

/// Probe `body` on a grid over `lo..hi` (scene coordinates): a point whose
/// signed gap (negative inside) is farther than `margin` from zero must
/// classify on its side.
fn check_probes(
    topo: &Topology,
    body: SolidId,
    scene: Scene,
    (lo, hi): ([f64; 3], [f64; 3]),
    gap: &dyn Fn([f64; 3]) -> f64,
    least: usize,
    what: &str,
) {
    let margin = 0.1;
    let n = [20u32, 20, 12];
    let mut read = 0;
    for i in 0..=n[0] {
        for j in 0..=n[1] {
            for k in 0..=n[2] {
                let p = [
                    (hi[0] - lo[0]).mul_add(f64::from(i) / f64::from(n[0]), lo[0]),
                    (hi[1] - lo[1]).mul_add(f64::from(j) / f64::from(n[1]), lo[1]),
                    (hi[2] - lo[2]).mul_add(f64::from(k) / f64::from(n[2]), lo[2]),
                ];
                let g = gap(p);
                if g.abs() < margin {
                    continue;
                }
                let want = if g < 0.0 {
                    PointClassification::Inside
                } else {
                    PointClassification::Outside
                };
                let got = classify_point(topo, body, scene.world(p), &ClassifyOptions::default())
                    .unwrap();
                assert_eq!(got, want, "{what}: probe {p:?}");
                read += 1;
            }
        }
    }
    assert!(read >= least, "{what}: only {read} probes read");
}

// ---------------------------------------------------------------------------
// Crossing cylinders: a window ending at the seam sample.
// ---------------------------------------------------------------------------

/// The suite's `crossing-cylinders-f1dddf92bac97e90`: an upright cylinder
/// and a tilted one whose top rim crosses the upright wall just under its
/// top.
const UPRIGHT_R: f64 = 5.270_270_508_493_918;
const TILTED_R: f64 = 3.594_426_644_923_126;
const HEIGHT: f64 = 30.0;
const UPRIGHT: [[f64; 3]; 4] = [
    [0.0, 0.0, -15.0],
    [1.0, 0.0, 0.0],
    [0.0, 1.0, 0.0],
    [0.0, 0.0, 1.0],
];
const TILTED: [[f64; 3]; 4] = [
    [
        6.858_634_675_093_883,
        -10.539_844_134_892_332,
        -9.913_315_322_275_263,
    ],
    [
        0.906_666_014_027_788_8,
        0.191_533_732_610_422_06,
        0.375_861_102_375_972_1,
    ],
    [0.0, 0.890_984_530_462_381_6, -0.454_033_662_272_666_4],
    [
        -0.421_849_189_885_392_1,
        0.411_656_890_807_197_64,
        0.807_825_392_794_748_3,
    ],
];

/// Signed gap of a finite cylinder placed by `frame` (negative inside).
fn cylinder_gap(p: [f64; 3], r: f64, h: f64, frame: [[f64; 3]; 4]) -> f64 {
    let [o, x, y, z] = frame;
    let d = [p[0] - o[0], p[1] - o[1], p[2] - o[2]];
    let dot = |a: [f64; 3]| a[0].mul_add(d[0], a[1].mul_add(d[1], a[2] * d[2]));
    let (u, v, w) = (dot(x), dot(y), dot(z));
    (u.hypot(v) - r).max(-w).max(w - h)
}

fn crossing_gaps(p: [f64; 3]) -> (f64, f64) {
    (
        cylinder_gap(p, UPRIGHT_R, HEIGHT, UPRIGHT),
        cylinder_gap(p, TILTED_R, HEIGHT, TILTED),
    )
}

/// Placed by `NEAR`: at `FAR` the cut is refused for another cause (see
/// [`crossing_cylinders_far_cut`]).
const NEAR: [f64; 3] = [10.0, -20.0, 5.0];

fn crossing_scenes() -> Vec<Scene> {
    [0.01, 1.0, 100.0]
        .into_iter()
        .flat_map(|s| [Scene { s, off: [0.0; 3] }, Scene { s, off: NEAR }])
        .collect()
}

/// Fuse, cut and intersection of the crossing cylinders, each valid and
/// closed, their volumes agreeing by inclusion–exclusion with the operands'
/// closed forms, and their material where the operands say.
#[test]
fn crossing_cylinders_section_reaches_the_tilted_rim() {
    let upright = PI * UPRIGHT_R * UPRIGHT_R * HEIGHT;
    let tilted = PI * TILTED_R * TILTED_R * HEIGHT;
    let probe_box = ([-12.0, -16.0, -16.0], [12.0, 12.0, 20.0]);
    for scene in crossing_scenes() {
        let mut volumes = Vec::new();
        for op in [BooleanOp::Fuse, BooleanOp::Cut, BooleanOp::Intersect] {
            let what = format!("{op:?} at scale {} off {:?}", scene.s, scene.off);
            let mut topo = Topology::new();
            let a = scene.cylinder(&mut topo, UPRIGHT_R, HEIGHT, UPRIGHT);
            let b = scene.cylinder(&mut topo, TILTED_R, HEIGHT, TILTED);
            let body = boolean(&mut topo, op, a, b).unwrap_or_else(|e| panic!("{what}: {e}"));
            check_valid_and_closed(&topo, body, scene, &what);
            volumes.push(volume(&topo, body, scene) / scene.s.powi(3));
            let gap = |p: [f64; 3]| {
                let (ga, gb) = crossing_gaps(p);
                match op {
                    BooleanOp::Fuse => ga.min(gb),
                    BooleanOp::Cut => ga.max(-gb),
                    BooleanOp::Intersect => ga.max(gb),
                }
            };
            check_probes(&topo, body, scene, probe_box, &gap, 1000, &what);
        }
        let [fuse, cut, common] = volumes[..] else {
            unreachable!()
        };
        let what = format!("scale {} off {:?}", scene.s, scene.off);
        for (got, want, name) in [
            (fuse + common, upright + tilted, "fuse + intersection"),
            (cut + common, upright, "cut + intersection"),
        ] {
            assert!(
                (got - want).abs() <= 1e-7 * want,
                "{what}: {name} {got} against {want} (rel {:.2e})",
                (got - want).abs() / want
            );
        }
        assert!(
            common > 0.0 && common < tilted,
            "{what}: intersection {common}"
        );
    }
}

/// Ready repro: `crossing-cylinders-8fe651f3acdd470e`. Every sample of the
/// wall section lies in both walls, so it is kept whole as a closed loop,
/// though it leaves the tilted cylinder's cap for a short stretch between
/// samples; the cap's arcs on the upright wall then end on nothing, and the
/// fuse is refused (the cut builds).
#[test]
#[ignore = "ready repro: a closed wall section kept whole across a short excursion"]
fn crossing_cylinders_section_kept_whole_across_a_cap() {
    let frame = [
        [
            -2.838_153_795_717_065_7,
            10.495_971_657_141_283,
            11.906_059_768_077_657,
        ],
        [
            0.850_376_201_783_083_6,
            0.202_045_564_029_751_07,
            0.485_837_324_108_467_8,
        ],
        [
            -2.775_557_561_562_891_4e-17,
            -0.923_337_600_513_050_1,
            0.383_989_160_626_707_5,
        ],
        [
            0.526_175_175_622_127_3,
            -0.326_535_243_939_613_8,
            -0.785_184_321_687_793_4,
        ],
    ];
    let scene = Scene {
        s: 1.0,
        off: [0.0; 3],
    };
    for op in [BooleanOp::Fuse, BooleanOp::Intersect] {
        let mut topo = Topology::new();
        let a = scene.cylinder(&mut topo, 5.660_586_579_401_595_5, HEIGHT, UPRIGHT);
        let b = scene.cylinder(&mut topo, 5.949_168_582_838_241, HEIGHT, frame);
        let body = boolean(&mut topo, op, a, b).unwrap_or_else(|e| panic!("{op:?}: {e}"));
        check_valid_and_closed(&topo, body, scene, &format!("{op:?}"));
    }
}

/// Ready repro: the same cylinders placed at `FAR` (any scale). The fuse
/// and intersection build; the cut is refused.
#[test]
#[ignore = "ready repro: the crossing cylinders' cut refused far from the origin"]
fn crossing_cylinders_far_cut() {
    let scene = Scene { s: 1.0, off: FAR };
    let mut topo = Topology::new();
    let a = scene.cylinder(&mut topo, UPRIGHT_R, HEIGHT, UPRIGHT);
    let b = scene.cylinder(&mut topo, TILTED_R, HEIGHT, TILTED);
    let body = boolean(&mut topo, BooleanOp::Cut, a, b).unwrap_or_else(|e| panic!("cut: {e}"));
    check_valid_and_closed(&topo, body, scene, "cut");
}

// ---------------------------------------------------------------------------
// A ring of pins fused one at a time: a thin cap lens off its partner face.
// ---------------------------------------------------------------------------

/// The suite's ring: eight pins on a circle of radius 4.
const PINS: usize = 8;
const RING: f64 = 4.0;
const PIN_R: f64 = 2.251_514_279_489_195_6;
const PIN_H: f64 = 3.275_336_122_112_436_4;

#[allow(clippy::cast_precision_loss)]
const PINS_F: f64 = PINS as f64;

/// Neighbouring pins overlap in a lens; pins two apart do not meet.
fn ring_volume() -> f64 {
    let d = 2.0 * RING * (PI / PINS_F).sin();
    assert!(d < 2.0 * PIN_R && 2.0 * RING * (TAU / PINS_F).sin() > 2.0 * PIN_R);
    let lens = (2.0 * PIN_R * PIN_R).mul_add(
        (d / (2.0 * PIN_R)).acos(),
        -(d / 2.0) * 4.0f64.mul_add(PIN_R * PIN_R, -d * d).sqrt(),
    );
    (PINS_F * PI).mul_add(PIN_R * PIN_R, -PINS_F * lens) * PIN_H
}

fn centre(k: usize) -> [f64; 2] {
    #[allow(clippy::cast_precision_loss)]
    let a = TAU * k as f64 / PINS_F;
    [RING * a.cos(), RING * a.sin()]
}

fn pins(topo: &mut Topology, scene: Scene) -> Vec<SolidId> {
    (0..PINS)
        .map(|k| {
            let [x, y] = centre(k);
            scene.cylinder(
                topo,
                PIN_R,
                PIN_H,
                [
                    [x, y, 0.0],
                    [1.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [0.0, 0.0, 1.0],
                ],
            )
        })
        .collect()
}

fn ring_gap(p: [f64; 3]) -> f64 {
    let disc = (0..PINS)
        .map(|n| {
            let [x, y] = centre(n);
            (p[0] - x).hypot(p[1] - y) - PIN_R
        })
        .fold(f64::INFINITY, f64::min);
    disc.max(-p[2]).max(p[2] - PIN_H)
}

fn check_ring(topo: &Topology, body: SolidId, scene: Scene, what: &str) {
    check_valid_and_closed(topo, body, scene, what);
    let want = ring_volume();
    let got = volume(topo, body, scene) / scene.s.powi(3);
    assert!(
        (got - want).abs() <= 1e-8 * want,
        "{what}: volume {got} against {want} (rel {:.2e})",
        (got - want).abs() / want
    );
    let probe_box = ([-7.0, -7.0, -0.6], [7.0, 7.0, PIN_H + 0.6]);
    check_probes(topo, body, scene, probe_box, &ring_gap, 2000, what);
}

/// Fuse the pins one at a time in `order`, as the suite does.
fn fuse_one_at_a_time(scene: Scene, order: &[usize]) -> Result<(Topology, SolidId), String> {
    let mut topo = Topology::new();
    let pins = pins(&mut topo, scene);
    let mut acc = pins[order[0]];
    for &k in &order[1..] {
        acc = boolean(&mut topo, BooleanOp::Fuse, acc, pins[k])
            .map_err(|e| format!("fuse of pin {k}: {e}"))?;
    }
    Ok((topo, acc))
}

/// The pins fused one at a time, as the suite does: the eighth fuse closes
/// the ring onto the first pin. Reversed, the last fuse adds the first pin
/// onto the last and the second.
#[test]
fn ring_of_pins_fused_one_at_a_time() {
    let forward: Vec<usize> = (0..PINS).collect();
    let reverse: Vec<usize> = (0..PINS).rev().collect();
    let cases = [
        (&forward, 1.0, [0.0; 3]),
        (&forward, 1.0, FAR),
        (&forward, 100.0, [0.0; 3]),
        (&forward, 100.0, FAR),
        (&reverse, 0.01, [0.0; 3]),
        (&reverse, 1.0, [0.0; 3]),
        (&reverse, 100.0, [0.0; 3]),
    ];
    for (order, s, off) in cases {
        let scene = Scene { s, off };
        let what = format!("order {:?} at scale {s} off {off:?}", &order[..2]);
        let (topo, body) =
            fuse_one_at_a_time(scene, order).unwrap_or_else(|e| panic!("{what}: {e}"));
        check_ring(&topo, body, scene, &what);
    }
}

/// Ready repros: the same ring at scales and placements these fixes do not
/// reach. At a hundredth of the scale the retried fuse keeps the lens but
/// shares edges among four faces; placed far off, the reversed order meets
/// a wall section that leaves its face's height range.
#[test]
#[ignore = "ready repro: ring scenes refused for other causes"]
fn ring_of_pins_other_scenes() {
    let forward: Vec<usize> = (0..PINS).collect();
    let reverse: Vec<usize> = (0..PINS).rev().collect();
    let cases = [
        (&forward, 0.01, [0.0; 3]),
        (&forward, 0.01, FAR),
        (&reverse, 0.01, FAR),
        (&reverse, 1.0, FAR),
        (&reverse, 100.0, FAR),
    ];
    for (order, s, off) in cases {
        let scene = Scene { s, off };
        let what = format!("order {:?} at scale {s} off {off:?}", &order[..2]);
        let (topo, body) =
            fuse_one_at_a_time(scene, order).unwrap_or_else(|e| panic!("{what}: {e}"));
        check_ring(&topo, body, scene, &what);
    }
}

/// Control: the whole ring in one N-way fuse builds the same body.
#[test]
fn ring_of_pins_in_one_fuse() {
    for s in [0.01, 1.0, 100.0] {
        for off in [[0.0; 3], FAR] {
            let scene = Scene { s, off };
            let what = format!("one fuse at scale {s} off {off:?}");
            let mut topo = Topology::new();
            let pins = pins(&mut topo, scene);
            let body = fuse_solids(&mut topo, &pins).unwrap_or_else(|e| panic!("{what}: {e}"));
            check_ring(&topo, body, scene, &what);
        }
    }
}

// ---------------------------------------------------------------------------
// A ring of pins whose seam lies inside the next pin: the lens on the far
// piece of a split wall.
// ---------------------------------------------------------------------------

/// A ring of `n` pins of radius `r` and height `h`, upright, on a circle of
/// radius `n / 2`, each pin's frame the world's (its seam toward `+x`), as
/// the suite draws `booleans/patterns/ring-of-pins-in-one-operation`.
#[derive(Clone, Copy, Debug)]
struct Ring {
    n: usize,
    r: f64,
    h: f64,
    /// The whole ring (centres and pin frames) turned about `z` by this
    /// angle, so the pins' seams fall elsewhere.
    turn: f64,
    /// Every other pin (odd `k`) this much taller (never shorter: the
    /// volume reads every lens as `h` tall).
    rise: f64,
}

/// A ring as the suite draws it: not turned, every pin `h` tall.
const fn ring(n: usize, r: f64, h: f64) -> Ring {
    Ring {
        n,
        r,
        h,
        turn: 0.0,
        rise: 0.0,
    }
}

impl Ring {
    #[allow(clippy::cast_precision_loss)]
    fn n_f(self) -> f64 {
        self.n as f64
    }

    fn centre(self, k: usize) -> [f64; 2] {
        #[allow(clippy::cast_precision_loss)]
        let a = TAU * k as f64 / self.n_f() + self.turn;
        let big = 0.5 * self.n_f();
        [big * a.cos(), big * a.sin()]
    }

    fn height(self, k: usize) -> f64 {
        if k % 2 == 1 {
            self.h + self.rise
        } else {
            self.h
        }
    }

    /// Neighbours overlap in a lens as tall as the shorter of the two (`h`,
    /// as at most every other pin rises); pins two apart do not meet.
    fn volume(self) -> f64 {
        let big = 0.5 * self.n_f();
        let d = 2.0 * big * (PI / self.n_f()).sin();
        assert!(d < 2.0 * self.r && 2.0 * big * (TAU / self.n_f()).sin() > 2.0 * self.r);
        let r = self.r;
        let lens = (2.0 * r * r).mul_add(
            (d / (2.0 * r)).acos(),
            -(d / 2.0) * 4.0f64.mul_add(r * r, -d * d).sqrt(),
        );
        let pins: f64 = (0..self.n).map(|k| PI * r * r * self.height(k)).sum();
        self.n_f().mul_add(-lens * self.h, pins)
    }

    fn gap(self, p: [f64; 3]) -> f64 {
        (0..self.n)
            .map(|k| {
                let [x, y] = self.centre(k);
                ((p[0] - x).hypot(p[1] - y) - self.r)
                    .max(-p[2])
                    .max(p[2] - self.height(k))
            })
            .fold(f64::INFINITY, f64::min)
    }

    /// The pins fused one at a time under `ExactOnly`, in the suite's
    /// order: the first two, then each next onto the running result.
    fn fuse_one_at_a_time(self, scene: Scene) -> Result<(Topology, SolidId), String> {
        let mut topo = Topology::new();
        let pins: Vec<SolidId> = (0..self.n)
            .map(|k| {
                let [x, y] = self.centre(k);
                let (sin, cos) = self.turn.sin_cos();
                scene.cylinder(
                    &mut topo,
                    self.r,
                    self.height(k),
                    [
                        [x, y, 0.0],
                        [cos, sin, 0.0],
                        [-sin, cos, 0.0],
                        [0.0, 0.0, 1.0],
                    ],
                )
            })
            .collect();
        let mut context = OperationContext::new();
        context.fallback = FallbackPolicy::ExactOnly;
        let mut acc = pins[0];
        for (k, &pin) in pins.iter().enumerate().skip(1) {
            let outcome = boolean_with_context(&mut topo, BooleanOp::Fuse, acc, pin, &context)
                .map_err(|e| format!("fuse of pin {k}: {e}"))?;
            assert_eq!(outcome.quality, BooleanQuality::Exact);
            acc = outcome.solid;
        }
        Ok((topo, acc))
    }

    fn check(self, topo: &Topology, body: SolidId, scene: Scene, what: &str) {
        check_valid_and_closed(topo, body, scene, what);
        let want = self.volume();
        let got = volume(topo, body, scene) / scene.s.powi(3);
        assert!(
            (got - want).abs() <= 1e-8 * want,
            "{what}: volume {got} against {want} (rel {:.2e})",
            (got - want).abs() / want
        );
        let reach = 0.5 * self.n_f() + self.r + 1.0;
        let probe_box = (
            [-reach, -reach, -0.6],
            [reach, reach, self.h + self.rise + 0.6],
        );
        check_probes(topo, body, scene, probe_box, &|p| self.gap(p), 1000, what);
    }
}

/// Rings whose pins meet the previous pin's seam: the first and last are
/// the suite's (seed 1), the middle two rounded from its range.
const SEAM_RINGS: [Ring; 4] = [
    ring(8, 1.810_262_732_565_281_1, 1.171_371_310_270_703),
    ring(8, 1.8488, 1.4936),
    ring(24, 2.0302, 3.9096),
    ring(60, 2.263_415_246_078_677_6, 1.807_637_873_547_627),
];

/// The suite's rings whose last pins meet the previous one's seam: each
/// pin's wall is split along its seam, toward `+x`, by an earlier fuse, and
/// the next pin round the ring covers that seam. The previous pin's rim then
/// enters the next pin's caps across the seam, and the piece of its wall
/// below the seam holds only the few degrees of that stretch between the
/// seam and the next pin's rim (0.17 rad of the first ring). No sample of
/// the rim circle fell there, and the lens certificate probed only the
/// stretch's middle, on the wall's other piece: the circle was dropped for
/// that piece, the cap's section chain stopped at the seam, and the chart
/// was refused. The certificate now also probes the middles of the circle's
/// arcs between its boundary crossings, the arcs the split-circle writer
/// keeps or drops whole.
#[test]
fn ring_of_pins_with_a_seam_inside_the_next_pin() {
    let near = Scene {
        s: 1.0,
        off: [0.0; 3],
    };
    let scenes = [
        near,
        Scene { s: 1.0, off: FAR },
        Scene {
            s: 100.0,
            off: [0.0; 3],
        },
        Scene { s: 100.0, off: FAR },
    ];
    for (ring, scenes) in [
        (SEAM_RINGS[0], &scenes[..]),
        (SEAM_RINGS[1], &scenes[..]),
        (SEAM_RINGS[2], &scenes[..]),
        // Sixty pins: one scene near, one far and large.
        (SEAM_RINGS[3], &[near, scenes[3]][..]),
        // The first ring turned, so its seams fall elsewhere.
        (
            Ring {
                turn: 0.3,
                ..SEAM_RINGS[0]
            },
            &[near][..],
        ),
    ] {
        for &scene in scenes {
            let what = format!("{ring:?} at scale {} off {:?}", scene.s, scene.off);
            let (topo, body) = ring
                .fuse_one_at_a_time(scene)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            ring.check(&topo, body, scene, &what);
        }
    }
}

/// Ready repro: the same rings at a hundredth of the scale, refused for
/// another cause (as `ring_of_pins_other_scenes` is); the second ring near
/// the origin builds.
#[test]
#[ignore = "ready repro: ring scenes refused at a hundredth of the scale"]
fn ring_of_pins_with_a_seam_inside_the_next_pin_small() {
    for ring in SEAM_RINGS {
        for off in [[0.0; 3], FAR] {
            let scene = Scene { s: 0.01, off };
            let what = format!("{ring:?} at scale 0.01 off {off:?}");
            let (topo, body) = ring
                .fuse_one_at_a_time(scene)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            ring.check(&topo, body, scene, &what);
        }
    }
}

/// Ready repro: the first ring with every other pin 0.05 taller builds
/// exactly near the origin (and at a hundred times the scale) but is refused
/// far off, at the fuse of pin 1: a placement dependence the seam lens fix
/// does not reach. The refusal is safe, as on `main`.
#[test]
#[ignore = "ready repro: alternately taller ring refused far off"]
fn ring_of_pins_alternately_taller() {
    let ring = Ring {
        rise: 0.05,
        ..SEAM_RINGS[0]
    };
    for off in [[0.0; 3], FAR] {
        let scene = Scene { s: 1.0, off };
        let what = format!("{ring:?} off {off:?}");
        let (topo, body) = ring
            .fuse_one_at_a_time(scene)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        ring.check(&topo, body, scene, &what);
    }
}

// ---------------------------------------------------------------------------
// A keyway: a window whose seam sample lies on its face's boundary.
// ---------------------------------------------------------------------------

/// The keyway of the suite's `part-shafts-stepped-635458c0cc0bac4b`: a
/// stadium slot extruded into a shaft's side. The section of the shaft wall
/// with each of the slot's half-round end walls starts on the line where
/// that wall meets a flat side, so its seam sample lies on the wall face's
/// boundary. Bisecting that window end as well would trade the sample on
/// the edge for one a step's rounding past it; the end stays on the sample.
const SHAFT_R: f64 = 6.701_194_859_172_574;
const SHAFT_H: f64 = 48.0;
const SLOT_W: f64 = 1.567_628_403_543_339_9;
const SLOT_Z: [f64; 2] = [19.427_135_014_714_23, 28.579_938_338_569_27];
const SLOT_Y: f64 = 5.317_909_226_546_642;
const SLOT_DEPTH: f64 = 7.701_194_859_172_574;

/// The stadium slot's prism, drawn in the plane `y = -SLOT_Y` and extruded
/// along `-y` as the suite builds it.
fn slot(topo: &mut Topology, scene: Scene) -> SolidId {
    let at = |u: f64, v: f64| scene.world([u, -SLOT_Y, v]);
    let normal = Vec3::new(0.0, -1.0, 0.0);
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let (w, [z0, z1]) = (SLOT_W, SLOT_Z);
    let arc = |c: f64, start: f64| {
        let circle = Circle3D::with_axes(at(0.0, c), normal, w * scene.s, x, z).unwrap();
        (EdgeCurve::Circle(circle), Some((start, start + PI)))
    };
    let corners = [at(w, z0), at(w, z1), at(-w, z1), at(-w, z0)];
    let spans = [
        (EdgeCurve::Line, None),
        arc(z1, 0.0),
        (EdgeCurve::Line, None),
        arc(z0, PI),
    ];
    let tol = Tolerance::new().linear;
    let verts: Vec<_> = corners
        .iter()
        .map(|&p| topo.add_vertex(Vertex::new(p, tol)))
        .collect();
    let edges = spans
        .into_iter()
        .enumerate()
        .map(|(i, (curve, trim))| {
            let mut edge =
                Edge::with_tolerance(verts[i], verts[(i + 1) % 4], curve, trim.map(|_| tol));
            edge.set_trim(trim);
            OrientedEdge::new(topo.add_edge(edge), true)
        })
        .collect();
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    let (normal, d) = wire_plane(topo, wire).unwrap();
    let face = topo.add_face(Face::new(
        wire,
        Vec::new(),
        FaceSurface::Plane { normal, d },
    ));
    extrude_preserving_curves(topo, face, Vec3::new(0.0, -1.0, 0.0), SLOT_DEPTH * scene.s).unwrap()
}

/// Area of the shaft's cross-section the slot takes where it is `2h` wide:
/// the part of the disc past `y = -SLOT_Y` with `|x| ≤ h`.
fn slot_section_area(h: f64) -> f64 {
    let r2 = SHAFT_R * SHAFT_R;
    h.mul_add((r2 - h * h).sqrt(), r2 * (h / SHAFT_R).asin()) - 2.0 * SLOT_Y * h
}

/// The volume the slot cuts from the shaft: its straight run, and its two
/// round ends read as one disc at `h = SLOT_W cos θ` (composite Simpson in
/// `θ`, whose integrand is smooth).
fn keyway_volume() -> f64 {
    let n = 4096;
    let step = PI / 2.0 / f64::from(n);
    let ends: f64 = (0..=n)
        .map(|i| {
            let weight = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            let c = (step * f64::from(i)).cos();
            weight * slot_section_area(SLOT_W * c) * SLOT_W * c
        })
        .sum::<f64>()
        * step
        / 3.0;
    (SLOT_Z[1] - SLOT_Z[0]).mul_add(slot_section_area(SLOT_W), 2.0 * ends)
}

/// Signed gap of the keyed shaft (negative inside).
fn keyed_gap(p: [f64; 3]) -> f64 {
    let shaft = cylinder_gap(p, SHAFT_R, SHAFT_H, UPRIGHT_AT_ZERO);
    let along = (p[2] - p[2].clamp(SLOT_Z[0], SLOT_Z[1])).hypot(p[0]) - SLOT_W;
    let slot = along.max(p[1] + SLOT_Y).max(-SLOT_Y - SLOT_DEPTH - p[1]);
    shaft.max(-slot)
}

const UPRIGHT_AT_ZERO: [[f64; 3]; 4] = [
    [0.0, 0.0, 0.0],
    [1.0, 0.0, 0.0],
    [0.0, 1.0, 0.0],
    [0.0, 0.0, 1.0],
];

fn check_keyway(scene: Scene) {
    let want = PI * SHAFT_R * SHAFT_R * SHAFT_H - keyway_volume();
    let probe_box = ([-3.0, -7.5, 16.0], [3.0, -3.5, 32.0]);
    let what = format!("keyway at scale {} off {:?}", scene.s, scene.off);
    let mut topo = Topology::new();
    let shaft = scene.cylinder(&mut topo, SHAFT_R, SHAFT_H, UPRIGHT_AT_ZERO);
    let key = slot(&mut topo, scene);
    let body =
        boolean(&mut topo, BooleanOp::Cut, shaft, key).unwrap_or_else(|e| panic!("{what}: {e}"));
    check_valid_and_closed(&topo, body, scene, &what);
    let got = volume(&topo, body, scene) / scene.s.powi(3);
    assert!(
        (got - want).abs() <= 1e-7 * want,
        "{what}: volume {got} against {want} (rel {:.2e})",
        (got - want).abs() / want
    );
    check_probes(&topo, body, scene, probe_box, &keyed_gap, 1000, &what);
}

/// The keyway cut, valid and closed, of the shaft's volume less the slot's
/// closed form, with its material where the slot and shaft say. A control
/// for the windows' seam ends: these cuts build as before; with the seam
/// sample bisected away, the scale-1 cuts were refused.
#[test]
fn keyway_window_ends_on_the_slot_edge() {
    for s in [0.01, 1.0] {
        for off in [[0.0; 3], NEAR] {
            check_keyway(Scene { s, off });
        }
    }
}

/// Ready repro: the keyway cut at a hundred times the scale, and far from
/// the origin, is refused, as it was before these fixes.
#[test]
#[ignore = "ready repro: keyway cuts refused at scale 100 and far out"]
fn keyway_other_scenes() {
    for (s, off) in [
        (0.01, FAR),
        (1.0, FAR),
        (100.0, [0.0; 3]),
        (100.0, NEAR),
        (100.0, FAR),
    ] {
        check_keyway(Scene { s, off });
    }
}
