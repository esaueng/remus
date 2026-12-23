//! A box with a ball cut from its corner, the B76 body, and the volume of it
//! and of its cavities, for the shell tests.

use std::f64::consts::FRAC_PI_4;

use remus_math::mat::Mat4;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::primitives::{make_box, make_sphere};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

pub fn dimpled_box(topo: &mut Topology) -> SolidId {
    let stock = make_box(topo, 1.0, 1.5, 1.5).unwrap();
    let ball = make_sphere(topo, 1.5, 13).unwrap();
    let place = Mat4::translation(1.5, 2.5, -0.5) * Mat4::rotation_y(FRAC_PI_4);
    transform_solid(topo, ball, &place).unwrap();
    boolean(topo, BooleanOp::Cut, stock, ball).unwrap()
}

/// A corner of a `1 × 1.5 × 1.5` box cut away by a ball: moved in by `k`, the
/// box is `2k` smaller each way, or `k` in height where its top is open, and the
/// ball `k` larger. The volume over the
/// slices across `x`, each a rectangle less the part of a disc in its corner.
pub fn dimpled(k: f64, open_top: bool) -> f64 {
    let (radius, side) = (1.5 + k, 2.0f64.mul_add(-k, 1.5));
    let height = if open_top { 1.5 - k } else { side };
    // In a slice the disc's centre lies `up` below the floor and `out` beyond
    // the far side.
    let (up, out) = (0.5 + k, 1.0 + k);
    let segment = |rr: f64, y: f64| {
        let r = rr.sqrt();
        0.5 * (rr * (y / r).asin() + y * (rr - y * y).sqrt()) - up * y
    };
    let cut = |x: f64| {
        let rr = radius.mul_add(radius, -(1.5 - x).powi(2));
        let far = (rr - up * up).max(0.0).sqrt();
        if far <= out {
            0.0
        } else {
            segment(rr, far) - segment(rr, out)
        }
    };
    let last = 1.0 - k;
    let first = (1.5 - (radius * radius - up * up - out * out).max(0.0).sqrt()).max(k);
    let n = 2000;
    let step = (last - first) / f64::from(n);
    let removed: f64 = (0..=n)
        .map(|i| {
            let weight = if i == 0 || i == n {
                1.0
            } else {
                2.0 + 2.0 * f64::from(i % 2)
            };
            weight * cut(f64::from(i).mul_add(step, first))
        })
        .sum::<f64>()
        * step
        / 3.0;
    (last - k).mul_add(side * height, -removed)
}
