//! A rod fused through the side of a block: its wall has one window, cut by
//! the block's side, which may run through the wall's own seam. For some
//! places of the seam the volume came out up to 3e-4 of the body off, with no
//! warning: a side of the window lay two turns from where it was looked for.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::f64::consts::{PI, TAU};

use remus_check::properties::{PropertiesOptions, solid_properties};
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;

/// The block, from the origin.
const SIZE: [f64; 3] = [4.8, 5.2, 6.7];

/// How far the measured volume of the union is from the closed form, against
/// the body's size, for a rod whose axis lies `inside` the block's side, its
/// seam `turn` round from the side; `None` where the union is refused.
fn off(inside: f64, turn: f64, place: &Mat4, unit: f64) -> Option<[f64; 2]> {
    let (r, below, above) = (1.3, 0.4, 1.4);
    let mut topo = Topology::new();
    let block = make_box(&mut topo, SIZE[0], SIZE[1], SIZE[2]).unwrap();
    let rod = make_cylinder(&mut topo, r, below + SIZE[2] + above).unwrap();
    let stand = Mat4::translation(2.1, inside, -below) * Mat4::rotation_z(turn);
    transform_solid(&mut topo, rod, &(*place * stand)).unwrap();
    transform_solid(&mut topo, block, place).unwrap();
    let context = OperationContext::default().with_fallback(FallbackPolicy::ExactOnly);
    let union = boolean_with_context(&mut topo, BooleanOp::Fuse, block, rod, &context)
        .ok()?
        .solid;
    // The part of the disc outside the block's side.
    let outside = r * r * (inside / r).acos() - inside * (r * r - inside * inside).sqrt();
    let want = SIZE.iter().product::<f64>() + PI * r * r * (below + above) + outside * SIZE[2];
    let mass = solid_properties(&topo, union, &PropertiesOptions::default())
        .unwrap()
        .mass;
    let volume = solid_volume(&topo, union, 0.01 * unit).unwrap();
    Some([mass, volume].map(|got| (got / unit.powi(3) - want).abs() / want))
}

#[test]
fn a_window_may_lie_anywhere_round_the_wall() {
    let mut given = 0;
    for i in 0..9 {
        let inside = f64::from(i).mul_add(0.25, -1.0);
        for k in 0..16 {
            let turn = (f64::from(k) + 0.3) * TAU / 16.0;
            let Some(errors) = off(inside, turn, &Mat4::identity(), 1.0) else {
                continue;
            };
            assert!(
                errors.iter().all(|&e| e < 1e-10),
                "{inside} inside, seam at {turn}: {errors:?}"
            );
            given += 1;
        }
    }
    assert!(given >= 130, "{given} of 144 given");
}

#[test]
fn a_window_across_the_seam_is_measured_at_any_size_and_place() {
    let tilt = Mat4::rotation_x(0.7) * Mat4::rotation_y(-0.4) * Mat4::rotation_z(1.9);
    let mut given = 0;
    for (unit, at) in [(0.01, 0.0), (100.0, 0.0), (1.0, 500.0)] {
        let place = Mat4::translation(at, -at, 0.5 * at) * tilt * Mat4::scale(unit, unit, unit);
        for k in 0..12 {
            let turn = (f64::from(k) + 0.3) * TAU / 12.0;
            let Some(errors) = off(0.45, turn, &place, unit) else {
                continue;
            };
            assert!(
                errors.iter().all(|&e| e < 1e-9),
                "unit {unit}, seam at {turn}: {errors:?}"
            );
            given += 1;
        }
    }
    assert!(given >= 33, "{given} of 36 given");
}
