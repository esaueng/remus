//! A slab whose curved roof has an interior knot, cut along `y = 10` and
//! rounded along the cut's top edge (conformance case
//! `fillet-cut-across-a-knot-then-blended`).
//!
//! The open walk's band uses the march's sections as control points, so
//! between them it left the rolling ball by about `1e-2` of the radius
//! where the roof's curvature jumps at the knot, and the round shipped
//! `0.08` light. Until open walks are fitted the way closed ones are, such a
//! band is refused, the input untouched.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, missing_docs)]

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::blend_ops::fillet_cascade_mitered;
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::distance::point_to_edge;
use remus_operations::measure::mass_properties;
use remus_operations::primitives::{make_box, make_height_field};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::solid::SolidId;

/// The edge nearest `p`.
fn edge_at(topo: &Topology, solid: SolidId, p: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for edge in solid_edges(topo, solid).unwrap() {
        let distance = point_to_edge(topo, p, edge).unwrap().distance;
        if distance < best.0 {
            best = (distance, Some(edge));
        }
    }
    best.1.unwrap()
}

/// Exact booleans that keep touching results, as the suite runs them.
fn cut(topo: &mut Topology, blank: SolidId, tool: SolidId) -> SolidId {
    let mut context = OperationContext::new();
    context.fallback = FallbackPolicy::ExactOnly;
    let context = context.with_touching_results(true);
    boolean_with_context(topo, BooleanOp::Cut, blank, tool, &context)
        .unwrap()
        .solid
}

/// The roof height of the knotted slab: a cubic rise from 3 to 5 and on to
/// 7, its two halves meeting at the knot `x = 10`.
fn knot_roof(x: f64) -> f64 {
    if x <= 10.0 {
        let s = x / 10.0;
        2.0f64.mul_add(s * s * s, 3.0)
    } else {
        let s = 1.0 - (x - 10.0) / 10.0;
        2.0f64.mul_add(-s * s * s, 7.0)
    }
}

#[test]
fn round_across_a_roof_knot_refuses_rather_than_strays() {
    for radius in [0.5, 1.0, 1.939_236_964_569_508_7] {
        let mut topo = Topology::new();
        let rows: Vec<Vec<f64>> = [3.0, 3.0, 3.0, 7.0, 7.0, 7.0]
            .iter()
            .map(|&h| vec![h; 4])
            .collect();
        let slab = make_height_field(
            &mut topo,
            [20.0, 20.0],
            &[0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0],
            &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            &rows,
        )
        .unwrap();
        let tool = make_box(&mut topo, 22.0, 11.0, 11.0).unwrap();
        transform_solid(&mut topo, tool, &Mat4::translation(-1.0, 10.0, -1.0)).unwrap();
        let halved = cut(&mut topo, slab, tool);
        let edge = edge_at(&topo, halved, Point3::new(5.0, 10.0, knot_roof(5.0)));
        let faces = solid_faces(&topo, halved).unwrap();
        let volume = mass_properties(&topo, halved).unwrap().mass;

        let result = fillet_cascade_mitered(&mut topo, halved, &[edge], radius);
        assert!(
            result.is_err(),
            "radius {radius}: a walked band was shipped"
        );
        assert_eq!(
            solid_faces(&topo, halved).unwrap(),
            faces,
            "radius {radius}"
        );
        assert_eq!(
            mass_properties(&topo, halved).unwrap().mass.to_bits(),
            volume.to_bits(),
            "radius {radius}"
        );
    }
}
