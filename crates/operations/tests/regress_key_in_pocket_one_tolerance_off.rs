//! A key fused back into the pocket it was cut as, one linear tolerance off
//! (the conformance suite's `booleans/tolerance/key-in-its-own-pocket`, seed
//! 1, case `c07da60a10d4f2fd`).
//!
//! The union came back with a zero-area face and two tolerance-long edges on
//! the key's floor, three shared edges each run the same way by both their
//! faces: a shell the check crate rejects as inconsistently oriented. The
//! boolean's acceptance gate counted edge uses but not their directions; it
//! now refuses a result that closes through a planar face thinner than the
//! linear tolerance whose edges a neighbour runs the same way. The union is
//! refused until the engine closes such a sliver; a union that is built must
//! be valid and hold the block's material. Controls the gate must leave
//! alone: the key in the pocket exactly, sunk `1e-7` into its floor, moved
//! `1e-3` along the pocket's `x` either way and sunk `1e-3`, each built
//! valid at its closed-form volume (the block less the gap the key leaves).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::make_box;
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

type Frame = ([f64; 3], [f64; 3], [f64; 3], [f64; 3]);

const BLOCK: Frame = (
    [
        8.137_359_041_224_467,
        4.078_417_584_391_401,
        -5.313_797_928_213_444,
    ],
    [
        0.350_069_801_946_739_53,
        -0.798_313_054_424_909_7,
        0.490_048_365_878_044_7,
    ],
    [
        -0.892_898_826_338_304_9,
        -0.126_239_894_111_255_47,
        0.432_198_073_871_757_6,
    ],
    [
        -0.283_165_710_651_287_5,
        -0.588_863_104_863_558_8,
        -0.757_005_564_075_853_7,
    ],
);
const POCKET: Frame = (
    [
        6.214_063_841_275_493,
        -2.306_189_900_577_669,
        -3.590_863_380_682_071_3,
    ],
    [
        -0.143_280_071_585_488_78,
        -0.754_479_332_360_348_8,
        0.640_493_370_869_316_8,
    ],
    [
        -0.948_307_967_591_651_6,
        0.289_829_571_941_05,
        0.129_270_328_500_623_28,
    ],
    [
        -0.283_165_710_651_287_5,
        -0.588_863_104_863_558_8,
        -0.757_005_564_075_853_7,
    ],
);
/// The pocket's origin as the key was placed: `1e-7` along the pocket's `x`.
const KEY_ORIGIN: [f64; 3] = [
    6.214_063_826_947_486,
    -2.306_189_976_025_602_4,
    -3.590_863_316_632_734_4,
];

fn context() -> OperationContext {
    let mut context = OperationContext::new();
    context.fallback = FallbackPolicy::ExactOnly;
    context.with_touching_results(true)
}

fn placed(topo: &mut Topology, size: [f64; 3], (o, x, y, z): Frame) -> SolidId {
    let solid = make_box(topo, size[0], size[1], size[2]).unwrap();
    let place = Mat4([
        [x[0], y[0], z[0], o[0]],
        [x[1], y[1], z[1], o[1]],
        [x[2], y[2], z[2], o[2]],
        [0.0, 0.0, 0.0, 1.0],
    ]);
    transform_solid(topo, solid, &place).unwrap();
    solid
}

/// The key moved `dx` along the pocket's `x` and `dz` along its `z` (out of
/// the block's top), fused into the pocket: built valid at `want`.
fn control(dx: f64, dz: f64, want: f64) {
    let mut topo = Topology::new();
    let block = placed(&mut topo, [12.0, 12.0, 6.0], BLOCK);
    let pocket = placed(&mut topo, [4.0, 4.0, 3.0], POCKET);
    let pocketed = boolean_with_context(&mut topo, BooleanOp::Cut, block, pocket, &context())
        .unwrap()
        .solid;
    let (o, x, y, z) = POCKET;
    let origin = std::array::from_fn(|k| dz.mul_add(z[k], dx.mul_add(x[k], o[k])));
    let key = placed(&mut topo, [4.0, 4.0, 3.0], (origin, x, y, z));
    let what = format!("key moved {dx} along x and {dz} along z");
    let outcome = boolean_with_context(&mut topo, BooleanOp::Fuse, pocketed, key, &context())
        .unwrap_or_else(|e| panic!("{what}: {e}"));
    assert!(
        matches!(outcome.quality, BooleanQuality::Exact),
        "{what}: not exact"
    );
    let report = validate_solid(&topo, outcome.solid).unwrap();
    assert!(
        report.is_valid(),
        "{what}: invalid union: {:?}",
        report.issues
    );
    let got = solid_volume(&topo, outcome.solid, 1e-3).unwrap();
    assert!(
        (got - want).abs() < 1e-9 * want,
        "{what}: union volume {got} against {want}"
    );
}

/// The key exactly in its pocket: the block again.
#[test]
fn key_fused_into_its_pocket_exactly() {
    control(0.0, 0.0, 864.0);
}

/// Sunk `1e-7` into the floor: the block less a `4 × 4 × 1e-7` gap at the top.
#[test]
fn key_sunk_one_tolerance_into_its_pocket() {
    control(0.0, -1e-7, 16.0f64.mul_add(-1e-7, 864.0));
}

/// Moved `1e-3` along `x` either way: a `1e-3 × 4 × 3` gap down one side.
#[test]
fn key_moved_a_thousandth_along_its_pocket() {
    control(1e-3, 0.0, 12.0f64.mul_add(-1e-3, 864.0));
    control(-1e-3, 0.0, 12.0f64.mul_add(-1e-3, 864.0));
}

/// Sunk `1e-3`: a `4 × 4 × 1e-3` gap at the top.
#[test]
fn key_sunk_a_thousandth_into_its_pocket() {
    control(0.0, -1e-3, 16.0f64.mul_add(-1e-3, 864.0));
}

#[test]
fn key_fused_into_its_pocket_one_tolerance_off() {
    let mut topo = Topology::new();
    let block = placed(&mut topo, [12.0, 12.0, 6.0], BLOCK);
    let pocket = placed(&mut topo, [4.0, 4.0, 3.0], POCKET);
    let pocketed = boolean_with_context(&mut topo, BooleanOp::Cut, block, pocket, &context())
        .unwrap()
        .solid;
    let (_, x, y, z) = POCKET;
    let key = placed(&mut topo, [4.0, 4.0, 3.0], (KEY_ORIGIN, x, y, z));
    match boolean_with_context(&mut topo, BooleanOp::Fuse, pocketed, key, &context()) {
        Ok(outcome) => {
            assert!(matches!(outcome.quality, BooleanQuality::Exact));
            let report = validate_solid(&topo, outcome.solid).unwrap();
            assert!(report.is_valid(), "invalid union: {:?}", report.issues);
            // The block again, less at most a tolerance-thin sliver.
            let got = solid_volume(&topo, outcome.solid, 1e-3).unwrap();
            assert!((got - 864.0).abs() < 1e-5, "union volume {got}");
        }
        Err(OperationsError::ExactOnlyUnattainable { .. }) => {
            // Refused: the operands are as they were.
            for (solid, volume) in [(pocketed, 816.0), (key, 48.0)] {
                let got = solid_volume(&topo, solid, 1e-3).unwrap();
                assert!((got - volume).abs() < 1e-9, "operand volume {got}");
                assert!(validate_solid(&topo, solid).unwrap().is_valid());
            }
        }
        Err(e) => panic!("unexpected error {e}"),
    }
}
