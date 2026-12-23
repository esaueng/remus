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

use remus_blend::fillet_builder::FilletBuilder;
use remus_blend::radius_law::RadiusLaw;
use remus_blend::{BlendEngine, BlendError};
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::blend_ops::fillet_cascade_mitered;
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::distance::point_to_edge;
use remus_operations::measure::mass_properties;
use remus_operations::primitives::{make_box, make_height_field};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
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

/// A 20 × 20 slab whose roof rises along `x` through the heights `rows`
/// (one per pole column, over the knots `knots_u`), cut away beyond
/// `y = 10`, and the cut's top edge at `x = 5`.
fn halved_slab(topo: &mut Topology, rows: &[f64], knots_u: &[f64], roof: f64) -> (SolidId, EdgeId) {
    let rows: Vec<Vec<f64>> = rows.iter().map(|&h| vec![h; 4]).collect();
    let slab = make_height_field(
        topo,
        [20.0, 20.0],
        knots_u,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        &rows,
    )
    .unwrap();
    let tool = make_box(topo, 22.0, 11.0, 11.0).unwrap();
    transform_solid(topo, tool, &Mat4::translation(-1.0, 10.0, -1.0)).unwrap();
    let halved = cut(topo, slab, tool);
    let edge = edge_at(topo, halved, Point3::new(5.0, 10.0, roof));
    (halved, edge)
}

/// The knotted slab of the conformance case.
fn knotted_slab(topo: &mut Topology) -> (SolidId, EdgeId) {
    halved_slab(
        topo,
        &[3.0, 3.0, 3.0, 7.0, 7.0, 7.0],
        &[0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0],
        knot_roof(5.0),
    )
}

/// The reach [`round_across_a_roof_knot_refuses_rather_than_strays`]
/// expects the walk's band to be refused past: the blend builder's
/// `OPEN_BAND_REACH`, a fraction of the radius.
const OPEN_BAND_REACH: f64 = 5e-3;

#[test]
fn round_across_a_roof_knot_refuses_rather_than_strays() {
    for radius in [0.5, 1.0, 1.939_236_964_569_508_7] {
        let mut topo = Topology::new();
        let (halved, edge) = knotted_slab(&mut topo);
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

        // The cause, read from the blend builder itself (the operations
        // entry points fold it into a partial result): the band strays past
        // the reach between its sections, at the knot.
        let mut topo = Topology::new();
        let (halved, edge) = knotted_slab(&mut topo);
        let mut builder = FilletBuilder::new(&mut topo, halved);
        builder.add_edges(&[edge], radius);
        let failed = match builder.build() {
            Ok(result) => result.failed,
            Err(error) => vec![(edge, error)],
        };
        assert!(
            failed.iter().any(|(_, error)| matches!(
                error,
                BlendError::WalkingFailure { residual, .. } if *residual > OPEN_BAND_REACH
            )),
            "radius {radius}: {failed:?}"
        );
    }
}

/// The control: an open walked band on supports with no knot, a box's top
/// edge rounded on a radius rising linearly from `a` to `b` through the
/// blend builder's walk (so its band is measured by the same reach). Its
/// sections are circles in planes square to the edge, tangent to both
/// faces, so by Cavalieri it takes off `(1 − π/4) ∫ r² = (1 − π/4) L (a² +
/// ab + b²) / 3`.
#[test]
fn open_walked_band_on_planes_builds_to_its_closed_form() {
    let (lx, ly, lz) = (20.0, 12.0, 10.0);
    for (a, b) in [(1.0, 2.0), (0.5, 1.5), (1.0, 1.0)] {
        let mut topo = Topology::new();
        let block = make_box(&mut topo, lx, ly, lz).unwrap();
        let edge = edge_at(&topo, block, Point3::new(5.0, 0.0, lz));
        let before = mass_properties(&topo, block).unwrap().mass;
        let mut builder = FilletBuilder::new(&mut topo, block);
        builder.add_edges_with_law(&[edge], RadiusLaw::Linear { start: a, end: b });
        let result = builder.build().unwrap();
        assert!(result.failed.is_empty(), "{a} to {b}: {:?}", result.failed);
        assert_eq!(result.engine, BlendEngine::Walking);
        assert!(validate_solid(&topo, result.solid).unwrap().is_valid());
        let removed = before - mass_properties(&topo, result.solid).unwrap().mass;
        let want = (1.0 - std::f64::consts::FRAC_PI_4) * lx * (a * a + a * b + b * b) / 3.0;
        assert!(
            (removed - want).abs() <= 1e-9 * want,
            "{a} to {b}: removed {removed}, closed form {want}"
        );
    }
}
