//! Exact-only booleans whose answer is the empty set: operands that touch
//! at a point, along a line or across a face, or a blank inside its tool.
//!
//! The general pipeline's shell assembly selects no faces for these, and the
//! boolean used to refuse them (`ExactOnlyUnattainable`) because an empty
//! selection alone proves nothing. The empty answer is now returned when it
//! is proven: phase FF's section set is complete (no dropped chain, no
//! uncertified chart, no certified crossing left out), and the operands'
//! carriers certify it (for an intersection, a separating plane leaves the
//! interiors meeting by no more than the reading's rounding; for a cut, the
//! blank lies inside a convex polyhedral tool but for that rounding).
//!
//! The operands are the brep-conformance benchmark's own (seed 1), captured
//! from its adapter: each primitive built at the origin and placed on a
//! frame by a rigid motion. Overlapping controls keep their closed-form
//! volumes, and a refusal names the pipeline's own reason.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_operations::OperationsError;
use remus_operations::boolean::{
    BooleanOp, boolean, boolean_regions, boolean_with_context, boolean_with_entity_evolution,
};
use remus_operations::distance::solid_interference;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cone, make_cylinder, make_sphere};
use remus_operations::transform::transform_solid;
use remus_topology::{SolidId, Topology};

/// A frame: origin and the three axes the primitive's own x, y and z map to.
type Frame = ([f64; 3], [f64; 3], [f64; 3], [f64; 3]);

/// The rigid motion taking a primitive built at the origin onto `frame`.
fn placement((o, x, y, z): Frame) -> Mat4 {
    Mat4([
        [x[0], y[0], z[0], o[0]],
        [x[1], y[1], z[1], o[1]],
        [x[2], y[2], z[2], o[2]],
        [0.0, 0.0, 0.0, 1.0],
    ])
}

fn placed(topo: &mut Topology, solid: SolidId, frame: Frame) -> SolidId {
    transform_solid(topo, solid, &placement(frame)).unwrap();
    solid
}

fn sphere(topo: &mut Topology, radius: f64, frame: Frame) -> SolidId {
    let s = make_sphere(topo, radius, 32).unwrap();
    placed(topo, s, frame)
}

fn cylinder(topo: &mut Topology, radius: f64, height: f64, frame: Frame) -> SolidId {
    let s = make_cylinder(topo, radius, height).unwrap();
    placed(topo, s, frame)
}

fn block(topo: &mut Topology, size: [f64; 3], frame: Frame) -> SolidId {
    let s = make_box(topo, size[0], size[1], size[2]).unwrap();
    placed(topo, s, frame)
}

fn cone(topo: &mut Topology, bottom: f64, top: f64, height: f64, frame: Frame) -> SolidId {
    let s = make_cone(topo, bottom, top, height).unwrap();
    placed(topo, s, frame)
}

fn exact() -> OperationContext {
    OperationContext::new().with_fallback(FallbackPolicy::ExactOnly)
}

/// Whether `result` is the explicit empty set: the empty solid, or the
/// `EmptyResult` refusal (a cut's convention) with the arena unchanged.
fn is_empty(topo: &Topology, result: Result<SolidId, OperationsError>) -> bool {
    match result {
        Ok(solid) => topo.is_empty_solid(solid),
        Err(OperationsError::EmptyResult { .. }) => true,
        Err(other) => panic!("not the empty set: {other}"),
    }
}

/// The brep-conformance case `spheres-touching-437db311d49c942c`, both balls
/// moved by one rigid motion: they touch at one point.
fn touching_spheres(topo: &mut Topology) -> (SolidId, SolidId) {
    let (x, y, z) = (
        [
            0.862_646_673_620_023_6,
            -0.356_522_167_886_004_8,
            0.358_793_339_261_157_2,
        ],
        [
            0.154_080_435_461_169_29,
            0.860_859_153_387_974_3,
            0.484_954_366_344_13,
        ],
        [
            -0.481_767_512_292_397,
            -0.363_061_237_030_343_93,
            0.797_550_376_004_921_4,
        ],
    );
    let a = sphere(
        topo,
        4.174_527_501_505_78,
        (
            [
                -44.248_281_168_436_556,
                -15.079_057_702_687_173,
                22.119_755_596_177_384,
            ],
            x,
            y,
            z,
        ),
    );
    let b = sphere(
        topo,
        6.091_710_036_958_262,
        (
            [
                -35.392_145_505_287_53,
                -18.739_198_965_933_056,
                25.803_213_244_251_14,
            ],
            x,
            y,
            z,
        ),
    );
    (a, b)
}

/// The brep-conformance case `coaxial-cylinders-59a2ce50e3bdb965`, moved: a
/// radius-1 rod standing end to end on a radius-8 disc.
fn cylinders_end_to_end(topo: &mut Topology) -> (SolidId, SolidId) {
    let (x, y, z) = (
        [
            0.242_956_977_464_069_86,
            0.738_927_316_281_957_8,
            -0.628_457_101_442_784_8,
        ],
        [
            -0.516_359_663_066_907,
            0.646_969_636_442_670_2,
            0.561_073_068_217_205_8,
        ],
        [
            0.821_184_878_976_076_6,
            0.188_193_280_362_457_25,
            0.538_738_047_447_424_8,
        ],
    );
    let a = cylinder(
        topo,
        1.0,
        3.0,
        (
            [
                36.562_656_686_980_63,
                -1.229_031_283_385_714_2,
                -41.001_913_278_544_44,
            ],
            x,
            y,
            z,
        ),
    );
    let b = cylinder(
        topo,
        8.0,
        3.0,
        (
            [
                34.099_102_050_052_4,
                -1.793_611_124_473_086,
                -42.618_127_420_886_715,
            ],
            x,
            y,
            z,
        ),
    );
    (a, b)
}

/// The brep-conformance case `line-contact-15767a78044ce2fb`, moved: a rod
/// lying on a block's face, touching it along a line.
fn rod_on_block(topo: &mut Topology) -> (SolidId, SolidId) {
    let a = block(
        topo,
        [
            9.724_520_355_295_7,
            10.929_161_531_181_574,
            3.200_047_963_529_032,
        ],
        (
            [
                -40.867_405_429_994_044,
                -21.049_730_225_020_692,
                8.280_255_584_594_507,
            ],
            [
                -0.559_135_482_564_753_9,
                0.807_476_900_249_914_4,
                -0.188_012_147_745_483_25,
            ],
            [
                -0.442_426_810_983_924_33,
                -0.482_387_537_505_179_15,
                -0.756_016_389_096_350_2,
            ],
            [
                -0.701_160_487_377_657_7,
                -0.339_533_973_590_978_03,
                0.626_969_418_486_935_9,
            ],
        ),
    );
    let b = cylinder(
        topo,
        1.251_380_435_406_510_6,
        8.986_715_990_577_338,
        (
            [
                -46.062_395_836_979_18,
                -23.600_070_607_056_463,
                8.189_308_866_956_898,
            ],
            [
                -0.442_426_810_983_924_33,
                -0.482_387_537_505_179_15,
                -0.756_016_389_096_350_2,
            ],
            [
                -0.701_160_487_377_657_7,
                -0.339_533_973_590_978_03,
                0.626_969_418_486_935_9,
            ],
            [
                -0.559_135_482_564_753_9,
                0.807_476_900_249_914_4,
                -0.188_012_147_745_483_25,
            ],
        ),
    );
    (a, b)
}

/// The brep-conformance case `cones-touching-de2d3ffcfe28fec2`, moved: a
/// cone standing on a ball, its apex on the ball's top.
fn cone_apex_on_ball(topo: &mut Topology) -> (SolidId, SolidId) {
    let a = cone(
        topo,
        0.0,
        4.050_326_692_892_468,
        8.057_143_280_487_102,
        (
            [
                -38.629_707_658_235_304,
                -15.379_993_867_364_703,
                8.988_975_669_540_324,
            ],
            [
                0.582_576_792_966_353_7,
                0.639_608_601_354_562_1,
                0.501_502_858_785_769_5,
            ],
            [
                0.220_522_025_026_729_9,
                -0.718_267_781_000_677,
                0.659_895_015_327_797_4,
            ],
            [
                0.782_287_873_340_210_3,
                -0.273_847_095_748_018_8,
                -0.559_493_924_341_656_1,
            ],
        ),
    );
    let b = sphere(
        topo,
        6.758_348_094_934_210_5,
        (
            [
                -42.653_443_646_580_97,
                -19.095_311_391_213_95,
                12.948_929_377_018_677,
            ],
            [
                0.076_458_974_126_988_77,
                0.687_198_175_990_551_7,
                0.722_435_251_209_897_3,
            ],
            [
                0.799_803_330_270_062,
                -0.474_918_230_390_174_2,
                0.367_106_670_236_299_95,
            ],
            [
                0.595_372_705_256_435_7,
                0.549_737_520_420_722_4,
                -0.585_935_150_402_592_9,
            ],
        ),
    );
    (a, b)
}

/// The brep-conformance case `void-touching-skin-ac0728d16929c2e0`: a
/// radius-5 ball inside a 10 mm cube, touching one face from inside.
fn ball_inside_block_touching(topo: &mut Topology) -> (SolidId, SolidId) {
    let (x, y, z) = (
        [
            -0.292_187_364_907_563_9,
            0.573_624_145_223_949_9,
            -0.765_233_221_837_935_2,
        ],
        [
            0.939_200_526_732_366,
            0.021_210_463_627_716_06,
            -0.342_713_417_914_069_3,
        ],
        [
            -0.180_357_739_989_222_83,
            -0.818_843_975_522_071,
            -0.544_945_528_816_586_8,
        ],
    );
    let a = block(
        topo,
        [10.0, 10.0, 10.0],
        (
            [
                0.437_843_036_753_079_7,
                -1.973_133_679_473_691,
                0.212_331_719_140_105_5,
            ],
            x,
            y,
            z,
        ),
    );
    let b = sphere(
        topo,
        5.0,
        (
            [
                2.771_120_145_930_975_6,
                -3.093_180_512_825_716,
                -8.052_129_123_702_851,
            ],
            x,
            y,
            z,
        ),
    );
    (a, b)
}

#[test]
fn touching_and_end_to_end_intersections_are_empty() {
    type Build = fn(&mut Topology) -> (SolidId, SolidId);
    let cases: [(&str, Build); 4] = [
        ("touching spheres", touching_spheres),
        ("cylinders end to end", cylinders_end_to_end),
        ("rod on block", rod_on_block),
        ("cone apex on ball", cone_apex_on_ball),
    ];
    for (name, build) in cases {
        for swap in [false, true] {
            let mut topo = Topology::new();
            let (a, b) = build(&mut topo);
            let (a, b) = if swap { (b, a) } else { (a, b) };
            let out = boolean_with_context(&mut topo, BooleanOp::Intersect, a, b, &exact())
                .unwrap_or_else(|e| panic!("{name} {swap}: {e}"));
            assert!(topo.is_empty_solid(out.solid), "{name} {swap}: not empty");
            let plain = boolean(&mut topo, BooleanOp::Intersect, a, b);
            assert!(
                is_empty(&topo, plain),
                "{name} {swap}: plain route not empty"
            );
        }
    }
}

/// The history routes agree with the plain route: the empty intersection is
/// the explicit `EmptyResult`, with nothing allocated.
#[test]
fn history_routes_report_the_empty_intersection() {
    for build in [touching_spheres, cylinders_end_to_end] {
        let mut topo = Topology::new();
        let (a, b) = build(&mut topo);
        let slots = topo.allocated_slot_count();
        match boolean_regions(&mut topo, BooleanOp::Intersect, a, b) {
            Err(OperationsError::EmptyResult { .. }) => {}
            other => panic!("regions: {:?}", other.map(|r| r.regions.len())),
        }
        assert_eq!(topo.allocated_slot_count(), slots);
        match boolean_with_entity_evolution(&mut topo, BooleanOp::Intersect, a, b) {
            Err(OperationsError::EmptyResult { .. }) => {}
            Ok((solid, _)) => assert!(topo.is_empty_solid(solid)),
            Err(other) => panic!("evolution: {other}"),
        }
    }
}

#[test]
fn moved_disjoint_operands_intersect_empty() {
    // The touching spheres pulled 0.5 apart along their centre line.
    let mut topo = Topology::new();
    let (a, b) = touching_spheres(&mut topo);
    let shift = Mat4::translation(
        0.5 * 0.862_646_673_620_023_6,
        0.5 * -0.356_522_167_886_004_8,
        0.5 * 0.358_793_339_261_157_2,
    );
    transform_solid(&mut topo, b, &shift).unwrap();
    for (x, y) in [(a, b), (b, a)] {
        let out = boolean_with_context(&mut topo, BooleanOp::Intersect, x, y, &exact()).unwrap();
        assert!(topo.is_empty_solid(out.solid));
    }
}

#[test]
fn a_blank_inside_its_tool_cuts_to_empty() {
    let mut topo = Topology::new();
    let (block, ball) = ball_inside_block_touching(&mut topo);
    let before = topo.allocated_slot_count();
    let cut = boolean(&mut topo, BooleanOp::Cut, ball, block);
    assert!(is_empty(&topo, cut));
    assert_eq!(topo.allocated_slot_count(), before);
    // The other way round is the block with a spherical void: material.
    let hollow = boolean(&mut topo, BooleanOp::Cut, block, ball).unwrap();
    let v = solid_volume(&topo, hollow, 1e-3).unwrap();
    let want = 1000.0 - 4.0 / 3.0 * PI * 125.0;
    assert!((v - want).abs() < 1e-6 * want, "{v} vs {want}");
}

#[test]
fn overlapping_controls_keep_their_volumes() {
    // The touching spheres pushed 0.5 into each other: a lens.
    let mut topo = Topology::new();
    let (a, b) = touching_spheres(&mut topo);
    let shift = Mat4::translation(
        -0.5 * 0.862_646_673_620_023_6,
        -0.5 * -0.356_522_167_886_004_8,
        -0.5 * 0.358_793_339_261_157_2,
    );
    transform_solid(&mut topo, b, &shift).unwrap();
    let (r1, r2) = (4.174_527_501_505_78, 6.091_710_036_958_262);
    let d = r1 + r2 - 0.5;
    let h = r1 + r2 - d;
    let lens = PI
        * h
        * h
        * (d * d + 2.0 * d * r2 - 3.0 * r2 * r2 + 2.0 * d * r1 + 6.0 * r1 * r2 - 3.0 * r1 * r1)
        / (12.0 * d);
    let common = boolean(&mut topo, BooleanOp::Intersect, a, b).unwrap();
    let v = solid_volume(&topo, common, 1e-3).unwrap();
    assert!((v - lens).abs() < 1e-4 * lens, "lens {v} vs {lens}");

    // The rod sunk 0.25 into the block: a circular segment prism.
    let mut topo = Topology::new();
    let (block, rod) = rod_on_block(&mut topo);
    // The block's own z axis is its face's outward normal; the rod lies on
    // that face, so moving it down that axis sinks it.
    let n = [
        -0.701_160_487_377_657_7,
        -0.339_533_973_590_978_03,
        0.626_969_418_486_935_9,
    ];
    let depth = 0.25;
    transform_solid(
        &mut topo,
        rod,
        &Mat4::translation(-depth * n[0], -depth * n[1], -depth * n[2]),
    )
    .unwrap();
    let r = 1.251_380_435_406_510_6;
    let segment =
        r * r * ((r - depth) / r).acos() - (r - depth) * (2.0 * r * depth - depth * depth).sqrt();
    // The rod runs 0.125 past the block's far end: the common prism ends
    // with the block.
    let want = segment * (9.724_520_355_295_7 - 0.862_461_609_573_922_4);
    let common = boolean(&mut topo, BooleanOp::Intersect, block, rod).unwrap();
    assert!(!topo.is_empty_solid(common));
    let v = solid_volume(&topo, common, 1e-3).unwrap();
    assert!(
        (v - want).abs() < 1e-4 * want,
        "segment prism {v} vs {want}"
    );
}

/// The clash query reads an empty intersection by its certified gap: moved
/// cylinders 0.5 apart along their axis share nothing and stand 0.5 apart
/// (it used to refuse them). Touching balls are read in closed form; the
/// cylinders standing end to end meet at zero distance, which an empty
/// intersection does not tell from a sliver of shared material, so they are
/// refused, naming why, or read with a gap the rounding left.
#[test]
#[allow(clippy::float_cmp)] // an empty intersection shares exactly zero volume
fn clash_query_reads_an_empty_intersection_by_its_gap() {
    let mut topo = Topology::new();
    let (a, b) = touching_spheres(&mut topo);
    let (volume, gap) = solid_interference(&topo, a, b).unwrap();
    assert_eq!(volume, 0.0);
    assert!(gap.abs() < 1e-9, "gap {gap}");

    let mut topo = Topology::new();
    let (a, b) = cylinders_end_to_end(&mut topo);
    match solid_interference(&topo, a, b) {
        Ok((volume, gap)) => {
            assert_eq!(volume, 0.0);
            assert!((0.0..1e-9).contains(&gap), "gap {gap}");
        }
        Err(OperationsError::ExactOnlyUnattainable { cause: Some(cause) }) => {
            assert!(cause.contains("contact is not certified"), "{cause}");
        }
        Err(other) => panic!("{other}"),
    }

    // Apart by 0.5: no shared volume, the gap between them.
    let z = [
        0.821_184_878_976_076_6,
        0.188_193_280_362_457_25,
        0.538_738_047_447_424_8,
    ];
    transform_solid(
        &mut topo,
        a,
        &Mat4::translation(0.5 * z[0], 0.5 * z[1], 0.5 * z[2]),
    )
    .unwrap();
    let (volume, gap) = solid_interference(&topo, a, b).unwrap();
    assert_eq!(volume, 0.0);
    assert!((gap - 0.5).abs() < 1e-9, "gap {gap}");
}

/// An exact-only refusal names what stopped the exact pipeline. The K10 bar
/// cut by a radius-7 drill internally tangent to it (#2375) is still refused:
/// its result would touch itself along the tangent line.
#[test]
fn an_exact_only_refusal_names_its_cause() {
    use std::f64::consts::FRAC_PI_2;
    let mut topo = Topology::new();
    let bar = make_cylinder(&mut topo, 10.0, 60.0).unwrap();
    for step in [
        Mat4::rotation_y(FRAC_PI_2),
        Mat4::translation(-30.0, 0.0, 0.0),
    ] {
        transform_solid(&mut topo, bar, &step).unwrap();
    }
    let drill = make_cylinder(&mut topo, 7.0, 60.0).unwrap();
    transform_solid(&mut topo, drill, &Mat4::translation(0.0, 3.0, -30.0)).unwrap();
    match boolean_with_context(&mut topo, BooleanOp::Cut, bar, drill, &exact()) {
        Err(error @ OperationsError::ExactOnlyUnattainable { .. }) => {
            let OperationsError::ExactOnlyUnattainable { cause } = &error else {
                unreachable!()
            };
            let cause = cause.as_deref().expect("the refusal names its cause");
            assert!(!cause.is_empty());
            // The message is the contract's, unchanged by the cause.
            assert_eq!(
                error.to_string(),
                "exact-only policy: the exact boolean pipeline could not produce \
                 this result and the approximate fallback was declined"
            );
        }
        other => panic!("the tangent cut must be refused: {other:?}"),
    }
}
