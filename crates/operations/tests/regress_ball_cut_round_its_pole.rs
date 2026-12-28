//! A plane across a ball, leaning round the ball's pole without reaching its
//! equator, leaves half the ball with a hole that holds the pole. The boolean
//! asked about a point of that half taken off where the hole's rim begins, and
//! where that was the rim's nearer side the point lay in the hole: the half was
//! dropped or kept wrongly and the cut or the union refused.
//!
//! Where the cut leaves only the cap round the pole, the cap has the ball's own
//! bounding box and as many faces, and was refused as a ball nothing was taken
//! from.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::f64::consts::{PI, TAU};

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::measure::mass_properties;
use remus_operations::primitives::{make_box, make_sphere};
use remus_operations::tessellate::{is_watertight, tessellate_solid};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;

const BALL: f64 = 5.0;
/// The slab, whose near side lies `high` from the ball's middle.
const SLAB: [f64; 3] = [12.0, 12.0, 11.0];

#[test]
fn a_slab_leaning_round_the_pole_of_a_ball_cuts_and_joins_it() {
    let whole = 4.0 / 3.0 * PI * BALL.powi(3);
    let slab_volume: f64 = SLAB.iter().product();
    // The slab's near side and its lean; past the middle it leaves a small cap.
    let sides = [
        (3.0, 0.5),
        (3.0, 0.2),
        (4.2, 0.4),
        (1.0, 0.15),
        (-3.0, 0.5),
        (-3.0, 0.2),
        (-4.2, 0.4),
        (-1.0, 0.15),
    ];
    for k in 0..48_u32 {
        let spin = TAU * f64::from(k) / 48.0;
        let (high, lean) = sides[k as usize % sides.len()];
        let lean = if k % 3 == 0 { PI - lean } else { lean };
        let (size, turn) = [(1.0, 0.0), (0.1, 0.7), (40.0, -1.9)][k as usize % 3];
        let place = Mat4::translation(3.0 * size, -size, 2.0 * size)
            * Mat4::rotation_x(turn)
            * Mat4::rotation_z(1.3 * turn)
            * Mat4::scale(size, size, size);
        let deep = BALL - high;
        let common = PI * deep * deep * (BALL - deep / 3.0);
        for (op, want) in [
            (BooleanOp::Cut, whole - common),
            (BooleanOp::Intersect, common),
            (BooleanOp::Fuse, whole + slab_volume - common),
        ] {
            let what = format!("{op:?}, {high} up, leaning {lean}, turned {spin}, size {size}");
            let mut topo = Topology::new();
            let ball = make_sphere(&mut topo, BALL, 32).unwrap();
            let slab = make_box(&mut topo, SLAB[0], SLAB[1], SLAB[2]).unwrap();
            transform_solid(&mut topo, ball, &place).unwrap();
            let at = place
                * Mat4::rotation_z(spin)
                * Mat4::rotation_y(lean)
                * Mat4::translation(-SLAB[0] / 2.0, -SLAB[1] / 2.0, high);
            transform_solid(&mut topo, slab, &at).unwrap();
            let context = OperationContext::default().with_fallback(FallbackPolicy::ExactOnly);
            let made = boolean_with_context(&mut topo, op, ball, slab, &context)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .solid;
            let report = validate_solid(&topo, made).unwrap();
            assert!(report.is_valid(), "{what}: {:?}", report.issues);
            let mesh = tessellate_solid(&topo, made, 0.05 * size).unwrap();
            assert!(is_watertight(&mesh), "{what}: open mesh");
            let got = mass_properties(&topo, made).unwrap().mass / size.powi(3);
            assert!((got - want).abs() < 1e-7 * want, "{what}: {got} for {want}");
        }
    }
}
