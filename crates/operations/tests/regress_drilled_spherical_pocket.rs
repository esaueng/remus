//! A drill starting inside a ball and below the stock must not add a
//! spherical cap where the drill's base plane cuts the untrimmed ball.
#![allow(clippy::unwrap_used)]

use remus_math::{
    context::{FallbackPolicy, OperationContext},
    mat::Mat4,
    quadrature::gauss_legendre_points,
};
use remus_operations::{
    boolean::{BooleanOp, BooleanQuality, boolean_with_context},
    measure::{mass_properties, solid_volume},
    primitives::{make_box, make_cylinder, make_sphere},
    transform::transform_solid,
    validate::validate_solid,
};
use remus_topology::{Topology, explorer::solid_vertices, solid::SolidId};
use std::f64::consts::PI;

const BALL: f64 = 2.0;
const HEIGHT: f64 = 0.7;
const LENGTH: f64 = 4.5;

// Integrate columns parallel to the drill. Its entire lower disc is inside
// the ball and the other end clears it. Only the lengths beyond the upper
// sphere root remove material in addition to the spherical pocket.
fn drilled_volume(radius: f64, cosine: f64) -> f64 {
    let along = (1.0 + HEIGHT) * cosine;
    let offset = (1.0 + HEIGHT) * (1.0 - cosine * cosine).sqrt();
    assert!(along.hypot(offset + radius) < BALL && along + BALL < LENGTH);
    let mut drill = 0.0;
    for angle in gauss_legendre_points(20) {
        let cos = (PI * (1.0 + angle.x)).cos();
        for radial in gauss_legendre_points(20) {
            let rho = radius * (1.0 + radial.x) / 2.0;
            let d2 = offset * offset + rho * rho - 2.0 * offset * rho * cos;
            let length = LENGTH - along - (BALL * BALL - d2).sqrt();
            drill += angle.w * radial.w * rho * length;
        }
    }
    let pocket = PI * (BALL + HEIGHT).powi(2) * (2.0 * BALL - HEIGHT) / 3.0;
    pocket + drill * PI * radius / 2.0
}

fn cut(topo: &mut Topology, stock: SolidId, tool: SolidId) -> SolidId {
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let result = boolean_with_context(topo, BooleanOp::Cut, stock, tool, &context).unwrap();
    assert!(matches!(result.quality, BooleanQuality::Exact));
    assert!(validate_solid(topo, result.solid).unwrap().is_valid());
    result.solid
}

#[test]
fn blind_drill_exits_through_the_pocket_wall() {
    for (radius, ax, ay) in [(0.9, -0.01, -0.04), (0.95, 0.03, 0.04), (0.85, 0.0, 0.0)] {
        let mut topo = Topology::new();
        let stock = make_box(&mut topo, 12.0, 12.0, 12.0).unwrap();
        let ball = make_sphere(&mut topo, BALL, 32).unwrap();
        transform_solid(&mut topo, ball, &Mat4::translation(6.0, 6.0, HEIGHT)).unwrap();
        let pocket = cut(&mut topo, stock, ball);
        let drill = make_cylinder(&mut topo, radius, LENGTH).unwrap();
        let pose = Mat4::translation(6.0, 6.0, -1.0) * Mat4::rotation_x(ax) * Mat4::rotation_y(ay);
        transform_solid(&mut topo, drill, &pose).unwrap();
        let result = cut(&mut topo, pocket, drill);
        let removed = drilled_volume(radius, ax.cos() * ay.cos());
        for volume in [
            solid_volume(&topo, result, 0.05).unwrap(),
            mass_properties(&topo, result).unwrap().mass,
        ] {
            let got = 12_f64.powi(3) - volume;
            assert!(
                (got - removed).abs() < 1e-7 * removed,
                "{radius} {ax} {ay}: {got} vs {removed}"
            );
        }
        for vertex in solid_vertices(&topo, result).unwrap() {
            assert!(topo.vertex(vertex).unwrap().point().z() >= -1e-7);
        }
    }
}
