//! Cylinder × cylinder and cone × cylinder booleans placed far from the
//! origin or tilted across each other, read against closed forms.
//!
//! Three defects, each found by placing primitives with `transform_solid`
//! and comparing union, intersection and both differences:
//!
//! - A cone and a coaxial cylinder 5e4 from the origin: subtracting two
//!   translated points rounded each placed axis at the translation's
//!   magnitude, so the axis leaned about 1e-12 off its own cap planes. The
//!   cylinder's cap then cut the cone in an oblique ellipse whose vertices
//!   lay 2e-4 off the plane, and the intersection (a frustum) came out
//!   6.3e-4 too large. Directions now move by the map's linear part alone.
//!   A cone inside a coaxial cylinder 1.5e5 out was refused by both fuse
//!   and intersect for the same reason; at the origin both are exact.
//! - Equal cylinders crossing at right angles touch at the two Steinmetz
//!   tangent points, which their difference's two lumps share as vertices.
//!   The validator's overlap veto probed each lump with those vertices and
//!   read the arbitrary ray parity there as one lump inside the other,
//!   reporting "shell is disconnected" in one operand order. Shared vertices
//!   are where the lumps touch, so they are no probe.
//! - A tilted cylinder whose bottom cap dips 0.106 through another
//!   cylinder's bottom plane, inside its radius: the difference's sliver
//!   lump (a cap segment, a lens of the plane and a strip of the wall) is
//!   bounded by the cap's rim (a circle) and the wall's plane section (an
//!   ellipse) sharing both ends. Shell assembly merged them as one edge, so
//!   the strip collapsed to a slit, the lump was dropped and the difference
//!   came out 0.0197 short. The merge now keeps a circle and an ellipse
//!   apart unless the ellipse is that circle.
//! - Equal cylinders crossing at right angles half a million out, placed
//!   with directions that no longer lean: the wall piece of one below the
//!   section (a rim, the seam and a `W` of ellipse arcs) was sampled just
//!   above its rim and then moved to the loop's axial middle, which is the
//!   `W`'s middle vertex, a point of the other wall. Read as inside, the
//!   piece was dropped and union, one intersection order and both
//!   differences were refused. The middle is now kept only where it is
//!   clear inside the loop.
//!
//! Every result passes strict validation; volumes match the closed forms
//! (frustum, Steinmetz) or the union, intersection and difference
//! identities to 1e-9 of the operands.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::measure::mass_properties;
use remus_operations::primitives::{make_cone, make_cylinder};
use remus_operations::transform::transform_solid;
use remus_operations::validate::{Severity, validate_solid};
use remus_topology::Topology;
use remus_topology::solid::SolidId;

#[derive(Clone, Copy)]
struct Frame {
    o: [f64; 3],
    x: [f64; 3],
    y: [f64; 3],
    z: [f64; 3],
}

impl Frame {
    fn at(self, o: [f64; 3]) -> Self {
        Self { o, ..self }
    }

    fn point(self, local: [f64; 3]) -> Point3 {
        let c = |i: usize| {
            self.o[i] + local[0] * self.x[i] + local[1] * self.y[i] + local[2] * self.z[i]
        };
        Point3::new(c(0), c(1), c(2))
    }
}

#[derive(Clone, Copy)]
enum Prim {
    /// Radius and height.
    Cylinder(f64, f64),
    /// Bottom radius, top radius and height.
    Cone(f64, f64, f64),
}

impl Prim {
    fn volume(self) -> f64 {
        match self {
            Self::Cylinder(r, h) => PI * r * r * h,
            Self::Cone(b, t, h) => PI * h / 3.0 * (b * b + b * t + t * t),
        }
    }
}

fn make(topo: &mut Topology, prim: Prim, f: Frame) -> SolidId {
    let solid = match prim {
        Prim::Cylinder(r, h) => make_cylinder(topo, r, h).unwrap(),
        Prim::Cone(b, t, h) => make_cone(topo, b, t, h).unwrap(),
    };
    let m = Mat4([
        [f.x[0], f.y[0], f.z[0], f.o[0]],
        [f.x[1], f.y[1], f.z[1], f.o[1]],
        [f.x[2], f.y[2], f.z[2], f.o[2]],
        [0.0, 0.0, 0.0, 1.0],
    ]);
    transform_solid(topo, solid, &m).unwrap();
    solid
}

/// One operation's outcome: the volume of a result that validates cleanly,
/// or `None` for a refusal.
fn volume_of(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
    label: &str,
) -> Option<f64> {
    let mut ctx = OperationContext::new();
    ctx.fallback = FallbackPolicy::ExactOnly;
    let solid = boolean_with_context(topo, op, a, b, &ctx).ok()?.solid;
    let errors: Vec<String> = validate_solid(topo, solid)
        .unwrap()
        .issues
        .into_iter()
        .filter(|i| i.severity == Severity::Error)
        .map(|i| i.description)
        .collect();
    assert!(errors.is_empty(), "{label}: invalid result: {errors:?}");
    Some(mass_properties(topo, solid).unwrap().mass)
}

struct Results {
    topo: Topology,
    a: SolidId,
    b: SolidId,
    fuse: Option<f64>,
    common: Option<f64>,
    a_less_b: Option<f64>,
    b_less_a: Option<f64>,
}

fn run(name: &str, (pa, fa): (Prim, Frame), (pb, fb): (Prim, Frame)) -> Results {
    let mut topo = Topology::new();
    let a = make(&mut topo, pa, fa);
    let b = make(&mut topo, pb, fb);
    let fuse = volume_of(&mut topo, BooleanOp::Fuse, a, b, &format!("{name} a ∪ b"));
    let common = volume_of(
        &mut topo,
        BooleanOp::Intersect,
        a,
        b,
        &format!("{name} a ∩ b"),
    );
    let a_less_b = volume_of(&mut topo, BooleanOp::Cut, a, b, &format!("{name} a ∖ b"));
    let b_less_a = volume_of(&mut topo, BooleanOp::Cut, b, a, &format!("{name} b ∖ a"));
    Results {
        topo,
        a,
        b,
        fuse,
        common,
        a_less_b,
        b_less_a,
    }
}

fn assert_close(label: &str, got: f64, want: f64, scale: f64) {
    assert!(
        (got - want).abs() <= 1e-9 * scale,
        "{label}: {got} against {want} (off by {:.3e})",
        got - want
    );
}

/// All four results exist and match the closed forms `|a ∩ b| = common`,
/// `|a| = va`, `|b| = vb`.
fn assert_exact(name: &str, r: &Results, va: f64, vb: f64, common: f64) {
    let scale = va.max(vb);
    let got = |v: Option<f64>, what: &str| v.unwrap_or_else(|| panic!("{name}: {what} refused"));
    assert_close(
        &format!("{name} a ∩ b"),
        got(r.common, "a ∩ b"),
        common,
        scale,
    );
    assert_close(
        &format!("{name} a ∪ b"),
        got(r.fuse, "a ∪ b"),
        va + vb - common,
        scale,
    );
    assert_close(
        &format!("{name} a ∖ b"),
        got(r.a_less_b, "a ∖ b"),
        va - common,
        scale,
    );
    assert_close(
        &format!("{name} b ∖ a"),
        got(r.b_less_a, "b ∖ a"),
        vb - common,
        scale,
    );
}

const TILT_X: [f64; 3] = [
    0.167_937_674_699_637_38,
    0.963_364_237_015_073_9,
    0.209_108_307_479_266_31,
];
const TILT_Y: [f64; 3] = [
    0.954_556_726_665_924_5,
    -0.211_893_286_690_612_25,
    0.209_577_409_642_084_02,
];
const TILT_Z: [f64; 3] = [
    0.246_208_027_881_534_7,
    0.164_409_798_661_195_12,
    -0.955_170_678_523_409_8,
];

/// A cone `R6 → R3`, 9 tall, and a coaxial cylinder R6.5 starting 6.69
/// below the cone's base: the intersection is the frustum of the cone above
/// the cylinder's top (7 up the cone's axis). Far out the frustum came out
/// 6.3e-4 too large and the identities drifted by 2.8e-3.
#[test]
fn coaxial_cone_and_cylinder_far_out_match_the_frustum() {
    let frame = Frame {
        o: [0.0; 3],
        x: TILT_X,
        y: TILT_Y,
        z: TILT_Z,
    };
    let cone = Prim::Cone(6.0, 3.0, 9.0);
    let cylinder = Prim::Cylinder(6.5, 12.0);
    // The cylinder's origin relative to the cone's: 5 below it along the
    // shared axis (the two placements' difference).
    let far_cone = [
        13_246.554_629_274_38,
        -3_944.860_024_690_967_7,
        -55_908.839_291_808_545,
    ];
    let far_cylinder = [
        13_248.278_085_469_55,
        -3_943.709_156_100_339_4,
        -55_915.525_486_558_21,
    ];
    let offset: [f64; 3] = std::array::from_fn(|i| far_cylinder[i] - far_cone[i]);
    let r1 = 6.0 - 3.0 * 7.0 / 9.0;
    let frustum = PI * 2.0 / 3.0 * (r1 * r1 + 3.0 * r1 + 9.0);
    for (name, cone_at, cylinder_at) in [
        ("origin", [0.0; 3], offset),
        ("far", far_cone, far_cylinder),
    ] {
        let r = run(
            name,
            (cone, frame.at(cone_at)),
            (cylinder, frame.at(cylinder_at)),
        );
        assert_exact(name, &r, cone.volume(), cylinder.volume(), frustum);
    }
}

/// A cone `R3 → R5`, 6 tall, standing inside a coaxial cylinder R5, 9
/// tall, from the same base: the union is the cylinder and the intersection
/// the cone. 1.5e5 out both were refused; the differences (the cone's top
/// rim touches the wall) are refused at either placement, or exact.
#[test]
fn cone_inside_a_coaxial_cylinder_far_out_is_exact() {
    let frame = Frame {
        o: [0.0; 3],
        x: [
            0.913_601_585_769_652_7,
            -0.406_277_537_405_258_2,
            -0.016_453_117_610_198_676,
        ],
        y: [
            -0.401_929_288_568_807_94,
            -0.908_466_176_432_456_2,
            0.114_638_794_780_672_13,
        ],
        z: [
            -0.061_522_268_080_328_94,
            -0.098_121_194_846_537_75,
            -0.993_270_980_977_567_7,
        ],
    };
    let cone = Prim::Cone(3.0, 5.0, 6.0);
    let cylinder = Prim::Cylinder(5.0, 9.0);
    let (vc, vy) = (cone.volume(), cylinder.volume());
    for (name, at) in [
        ("origin", [0.0; 3]),
        (
            "far",
            [
                -115_966.158_219_143_49,
                -100_515.272_597_190_37,
                19_213.867_869_928_603,
            ],
        ),
    ] {
        let r = run(name, (cone, frame.at(at)), (cylinder, frame.at(at)));
        let fuse = r.fuse.unwrap_or_else(|| panic!("{name}: a ∪ b refused"));
        let common = r.common.unwrap_or_else(|| panic!("{name}: a ∩ b refused"));
        assert_close(&format!("{name} a ∪ b"), fuse, vy, vy);
        assert_close(&format!("{name} a ∩ b"), common, vc, vy);
        // The large rim touches the cylinder wall. Exact-only subtraction
        // can refuse that contact even at the origin. Verify any result.
        if let Some(v) = r.b_less_a {
            assert_close(&format!("{name} b ∖ a"), v, vy - vc, vy);
        }
        assert!(
            r.a_less_b.is_none_or(|v| v.abs() <= 1e-9 * vy),
            "{name}: a ∖ b left material: {:?}",
            r.a_less_b
        );
    }
}

/// Equal cylinders whose axes cross at right angles, each long enough to
/// pass through the other: the intersection is the Steinmetz solid
/// `16 r³ / 3`, each difference two lumps touching at the tangent points.
#[test]
fn equal_crossing_cylinders_validate_in_both_orders() {
    let cases = [
        (
            [
                2_574.967_149_190_846,
                116.353_741_993_487_66,
                -649.895_648_730_260_4,
            ],
            [
                2_574.627_143_931_682_4,
                102.386_415_016_543_35,
                -637.396_819_252_299_5,
            ],
            Frame {
                o: [0.0; 3],
                x: [
                    0.556_771_372_949_366_2,
                    0.820_701_435_810_774_4,
                    -0.128_276_231_322_140_28,
                ],
                y: [
                    -0.638_682_728_479_791_9,
                    0.521_694_147_968_509_3,
                    0.565_614_345_925_754_9,
                ],
                z: [
                    0.531_121_465_020_654_4,
                    -0.232_990_062_521_010_76,
                    0.814_632_199_314_984_9,
                ],
            },
            6.627_806_620_371_103,
            26.511_226_481_484_41,
        ),
        (
            [
                16_593.943_292_601_68,
                176_553.046_415_852_12,
                -531_179.476_288_590_9,
            ],
            [
                16_606.367_398_486_967,
                176_571.844_998_452_03,
                -531_183.546_911_151_4,
            ],
            Frame {
                o: [0.0; 3],
                x: [
                    -0.673_884_598_866_675_7,
                    -0.527_867_779_797_568_7,
                    -0.516_947_922_388_595_4,
                ],
                y: [
                    -0.732_903_072_641_66,
                    0.566_091_482_074_768_7,
                    0.377_350_659_247_874_7,
                ],
                z: [
                    0.093_448_560_838_108_01,
                    0.633_163_518_353_653_6,
                    -0.768_356_249_081_966_6,
                ],
            },
            8.095_639_897_841_119,
            32.382_559_591_364_476,
        ),
    ];
    for (i, (a_at, b_at, a, r, h)) in cases.into_iter().enumerate() {
        let b = Frame {
            o: [0.0; 3],
            x: a.y,
            y: a.z,
            z: a.x,
        };
        let offset: [f64; 3] = std::array::from_fn(|k| b_at[k] - a_at[k]);
        let cylinder = Prim::Cylinder(r, h);
        let steinmetz = 16.0 * r * r * r / 3.0;
        for (name, a_o, b_o) in [("origin", [0.0; 3], offset), ("far", a_at, b_at)] {
            let name = format!("case {i} {name}");
            let res = run(&name, (cylinder, a.at(a_o)), (cylinder, b.at(b_o)));
            assert_exact(&name, &res, cylinder.volume(), cylinder.volume(), steinmetz);
        }
    }
}

/// Equal cylinders R2.19 crossing at right angles 8.4e5 from the origin
/// (seed 37 of the far-from-origin equal cylinders): union, both
/// intersection orders and both differences are exact and match the
/// Steinmetz solid, at the origin and far out.
#[test]
fn equal_crossing_cylinders_far_out_keep_the_wall_below_the_section() {
    let a = Frame {
        o: [0.0; 3],
        x: [
            -0.150_598_611_702_126_74,
            0.233_492_248_491_167_34,
            -0.960_625_539_972_746_8,
        ],
        y: [
            -0.869_611_096_868_740_6,
            0.430_888_738_641_317_5,
            0.241_063_135_121_985_07,
        ],
        z: [
            0.470_209_100_673_453_73,
            0.871_674_402_977_759_6,
            0.138_156_204_483_289_47,
        ],
    };
    let b = Frame {
        o: [0.0; 3],
        x: a.y,
        y: a.z,
        z: a.x,
    };
    let a_at = [
        570_928.614_625_337,
        -238_981.042_722_616_52,
        545_336.671_922_616_2,
    ];
    let b_at = [
        570_931.336_668_518,
        -238_978.244_498_066_05,
        545_341.489_728_992_1,
    ];
    let offset: [f64; 3] = std::array::from_fn(|k| b_at[k] - a_at[k]);
    let r = 2.192_340_016_709_062_8;
    let cylinder = Prim::Cylinder(r, 8.769_360_066_836_251);
    let steinmetz = 16.0 * r * r * r / 3.0;
    let v = cylinder.volume();
    for (name, a_o, b_o) in [("origin", [0.0; 3], offset), ("far", a_at, b_at)] {
        let mut res = run(name, (cylinder, a.at(a_o)), (cylinder, b.at(b_o)));
        assert_exact(name, &res, v, v, steinmetz);
        let (ra, rb) = (res.a, res.b);
        let common = volume_of(
            &mut res.topo,
            BooleanOp::Intersect,
            rb,
            ra,
            &format!("{name} b ∩ a"),
        )
        .unwrap_or_else(|| panic!("{name}: b ∩ a refused"));
        assert_close(&format!("{name} b ∩ a"), common, steinmetz, v);
    }
}

/// Two crossing cylinders, the thinner one tilted so its bottom cap dips
/// 0.106 through the other's bottom plane while inside its radius: the
/// thinner one less the other keeps a sliver below that plane. It was
/// dropped, the difference 0.0197 short.
#[test]
fn a_tilted_cap_dipping_through_a_floor_keeps_its_sliver() {
    let a = Frame {
        o: [0.0, 0.0, -15.0],
        x: [1.0, 0.0, 0.0],
        y: [0.0, 1.0, 0.0],
        z: [0.0, 0.0, 1.0],
    };
    let b = Frame {
        o: [
            3.157_552_430_486_523_7,
            1.528_992_866_109_082,
            -12.815_968_217_583_48,
        ],
        x: [
            0.903_977_682_529_084_8,
            -0.119_127_002_475_389_89,
            0.410_649_615_573_390_6,
        ],
        y: [0.0, 0.960_404_977_444_784_8, 0.278_607_751_685_559_4],
        z: [
            -0.427_579_641_107_180_2,
            -0.251_855_189_703_350_75,
            0.868_184_665_799_934_6,
        ],
    };
    let (ra, rb) = (6.259_709_950_370_335, 4.615_807_780_494_499_5);
    let pa = Prim::Cylinder(ra, 30.0);
    let pb = Prim::Cylinder(rb, 30.0);
    let r = run("tilted cap", (pa, a), (pb, b));
    let (va, vb) = (pa.volume(), pb.volume());
    let common = r.common.expect("a ∩ b refused");
    // Independent slice integral. Perpendicular to the common normal of
    // the axes each cylinder cuts a rectangle of width 2 sqrt(r² - d²),
    // d the slice offset from its axis. Clip one rectangle to the other
    // and integrate its area over the common interval (sine substitution,
    // midpoint sums at 65,536 and 262,144 slices agree to the digits below).
    assert_close("a ∩ b", common, 1_240.149_101_797_962_4, va.max(vb));
    let scale = va.max(vb);
    assert_close(
        "a ∪ b",
        r.fuse.expect("a ∪ b refused"),
        va + vb - common,
        scale,
    );
    assert_close(
        "a ∖ b",
        r.a_less_b.expect("a ∖ b refused"),
        va - common,
        scale,
    );
    assert_close(
        "b ∖ a",
        r.b_less_a.expect("b ∖ a refused"),
        vb - common,
        scale,
    );

    // A point of the sliver: just inside b's cap, beside its lowest rim
    // point, below a's floor and inside a's radius.
    let (sx, sy) = (b.x[2], b.y[2]);
    let s = sx.hypot(sy);
    let sliver = b.point([-0.99 * rb * sx / s, -0.99 * rb * sy / s, 0.01]);
    assert!(
        sliver.z() < -15.05,
        "the probe lies below a's floor: {sliver:?}"
    );
    assert!(
        sliver.x().hypot(sliver.y()) < ra - 0.1,
        "the probe lies within a's radius"
    );
    let mut topo = r.topo;
    let mut ctx = OperationContext::new();
    ctx.fallback = FallbackPolicy::ExactOnly;
    let less = boolean_with_context(&mut topo, BooleanOp::Cut, r.b, r.a, &ctx)
        .unwrap()
        .solid;
    assert_eq!(
        classify_point(&topo, less, sliver, 1e-3, 1e-7).unwrap(),
        PointClassification::Inside,
        "the sliver below a's floor is material of b ∖ a"
    );
    let above = sliver + Vec3::new(0.0, 0.0, 0.1);
    assert_eq!(
        classify_point(&topo, less, above, 1e-3, 1e-7).unwrap(),
        PointClassification::Outside,
        "just above a's floor, inside a, is no material of b ∖ a"
    );
}

/// The same crossing at a tenth of the scale, with a thin cylinder tilted
/// through a thicker one: the identities hold.
#[test]
fn a_small_tilted_crossing_keeps_its_identities() {
    let a = Frame {
        o: [0.0, 0.0, -1.5],
        x: [1.0, 0.0, 0.0],
        y: [0.0, 1.0, 0.0],
        z: [0.0, 0.0, 1.0],
    };
    let b = Frame {
        o: [
            -1.391_886_727_080_612_8,
            1.044_055_447_018_625,
            -0.997_988_567_606_445_3,
        ],
        x: [
            0.862_815_019_263_760_3,
            0.192_821_942_303_106_31,
            -0.467_300_696_660_442_2,
        ],
        y: [0.0, 0.924_396_472_938_727_1, 0.381_433_035_824_692_5],
        z: [
            0.505_519_774_621_010_4,
            -0.329_106_152_152_916_55,
            0.797_583_160_605_979_8,
        ],
    };
    let pa = Prim::Cylinder(0.796_701_044_332_137_6, 3.0);
    let pb = Prim::Cylinder(0.241_138_471_488_500_96, 3.0);
    let r = run("small crossing", (pa, a), (pb, b));
    let (va, vb) = (pa.volume(), pb.volume());
    let common = r.common.expect("a ∩ b refused");
    // Independent rectangle slice integral as in the tilted cap case.
    assert_close("a ∩ b", common, 0.257_786_366_800_592, va);
    assert_close(
        "a ∪ b",
        r.fuse.expect("a ∪ b refused"),
        va + vb - common,
        va,
    );
    assert_close("a ∖ b", r.a_less_b.expect("a ∖ b refused"), va - common, va);
    assert_close("b ∖ a", r.b_less_a.expect("b ∖ a refused"), vb - common, va);
}
