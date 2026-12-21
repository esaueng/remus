//! The exact boolean fallback contract (Issue 11).

#![allow(clippy::unwrap_used, clippy::expect_used)]

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean, boolean_with_context};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::make_box;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;

fn overlapping_boxes(topo: &mut Topology) -> (remus_topology::SolidId, remus_topology::SolidId) {
    let a = make_box(topo, 2.0, 2.0, 2.0).unwrap();
    let b = make_box(topo, 2.0, 2.0, 2.0).unwrap();
    transform_solid(topo, b, &Mat4::translation(1.0, 1.0, 1.0)).unwrap();
    (a, b)
}

#[test]
fn default_context_matches_legacy_and_reports_exact_on_clean_input() {
    let mut topo_a = Topology::new();
    let (a1, a2) = overlapping_boxes(&mut topo_a);
    let legacy = boolean(&mut topo_a, BooleanOp::Fuse, a1, a2).unwrap();
    let v_legacy = solid_volume(&topo_a, legacy, 0.05).unwrap();

    let mut topo_b = Topology::new();
    let (b1, b2) = overlapping_boxes(&mut topo_b);
    let out = boolean_with_context(
        &mut topo_b,
        BooleanOp::Fuse,
        b1,
        b2,
        &OperationContext::new(),
    )
    .unwrap();
    assert_eq!(out.quality, BooleanQuality::Exact);
    let v_ctx = solid_volume(&topo_b, out.solid, 0.05).unwrap();
    assert!((v_legacy - v_ctx).abs() < 1e-9);
    assert!((v_ctx - 15.0).abs() < 1e-6);
}

#[test]
fn exact_only_succeeds_where_the_exact_pipeline_does() {
    let mut topo = Topology::new();
    let (a, b) = overlapping_boxes(&mut topo);
    let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let out = boolean_with_context(&mut topo, BooleanOp::Fuse, a, b, &ctx).unwrap();
    assert_eq!(out.quality, BooleanQuality::Exact);
}

#[test]
fn approximate_only_skips_the_exact_pipeline_and_discloses_quality() {
    let mut topo = Topology::new();
    let (a, b) = overlapping_boxes(&mut topo);
    let ctx =
        OperationContext::new().with_fallback(FallbackPolicy::ApproximateOnly { budget: 0.05 });
    let out = boolean_with_context(&mut topo, BooleanOp::Fuse, a, b, &ctx).unwrap();
    assert_eq!(
        out.quality,
        BooleanQuality::Approximate { deflection: 0.05 },
        "the approximate path must disclose itself"
    );
    // Planar co-refinement is geometrically faithful on boxes.
    let v = solid_volume(&topo, out.solid, 0.05).unwrap();
    assert!((v - 15.0).abs() < 1e-3, "mesh fuse volume {v}");
}

/// Two r 5 cylinders whose walls overlap by 1e-6 (centres 9.999999 apart),
/// the second raised 3 mm: the exact pipeline, `fuse_solids`'
/// parallel-cylinder cluster included, cannot assemble their fuse, so they
/// exercise the mesh fallback without corrupting an operand. The B21 boss a
/// hair past a block side served until the exact pipeline learned it, and the
/// same pair overlapping by 1e-3 until it learned thin cap lenses (#1742).
fn near_tangent_cylinders(
    topo: &mut Topology,
) -> (remus_topology::SolidId, remus_topology::SolidId) {
    use remus_operations::primitives::make_cylinder;
    let a = make_cylinder(topo, 5.0, 10.0).unwrap();
    let b = make_cylinder(topo, 5.0, 10.0).unwrap();
    transform_solid(topo, b, &Mat4::translation(9.999_999, 0.0, 3.0)).unwrap();
    (a, b)
}

fn live_counts(topo: &Topology) -> (usize, usize, usize, usize, usize, usize) {
    (
        topo.num_vertices(),
        topo.num_edges(),
        topo.num_wires(),
        topo.num_faces(),
        topo.num_shells(),
        topo.num_solids(),
    )
}

#[test]
fn near_tangent_fixture_needs_the_fallback() {
    // Guard the fixture itself: if the exact pipeline learns this case, the
    // refusal tests below stop proving anything and must move fixtures.
    let mut topo = Topology::new();
    let (a, b) = near_tangent_cylinders(&mut topo);
    let out =
        boolean_with_context(&mut topo, BooleanOp::Fuse, a, b, &OperationContext::new()).unwrap();
    assert_eq!(
        out.quality,
        BooleanQuality::Approximate { deflection: 0.1 },
        "fixture must still require the mesh fallback"
    );
}

#[test]
fn plain_boolean_refuses_instead_of_silently_approximating() {
    use remus_operations::OperationsError;
    let mut topo = Topology::new();
    let (a, b) = near_tangent_cylinders(&mut topo);
    let before = live_counts(&topo);
    let err = boolean(&mut topo, BooleanOp::Fuse, a, b).unwrap_err();
    assert!(
        matches!(err, OperationsError::ExactOnlyUnattainable { .. }),
        "a bare handle cannot disclose a mesh result; expected the typed refusal, got {err}"
    );
    assert_eq!(
        live_counts(&topo),
        before,
        "a refusal must not mutate the arena"
    );
    let v = solid_volume(&topo, a, 0.05).unwrap();
    assert!(
        (v - std::f64::consts::PI * 250.0).abs() < 1e-6,
        "operand must be untouched: {v}"
    );
}

#[test]
fn plain_options_boolean_refuses_like_the_handle_entry_point() {
    use remus_operations::OperationsError;
    use remus_operations::boolean::{BooleanOptions, boolean_with_options};
    let mut topo = Topology::new();
    let (a, b) = near_tangent_cylinders(&mut topo);
    let before = live_counts(&topo);
    let err = boolean_with_options(
        &mut topo,
        BooleanOp::Fuse,
        a,
        b,
        BooleanOptions {
            deflection: 0.02,
            ..BooleanOptions::default()
        },
    )
    .unwrap_err();
    assert!(
        matches!(err, OperationsError::ExactOnlyUnattainable { .. }),
        "deflection is not consent to approximate; got {err}"
    );
    assert_eq!(live_counts(&topo), before);
}

#[test]
fn plain_evolution_boolean_refuses_like_the_handle_entry_point() {
    use remus_operations::OperationsError;
    use remus_operations::boolean::boolean_with_evolution;
    let mut topo = Topology::new();
    let (a, b) = near_tangent_cylinders(&mut topo);
    let before = live_counts(&topo);
    let err = boolean_with_evolution(&mut topo, BooleanOp::Fuse, a, b).unwrap_err();
    assert!(
        matches!(err, OperationsError::ExactOnlyUnattainable { .. }),
        "got {err}"
    );
    assert_eq!(live_counts(&topo), before);
}

#[test]
fn optioned_outcome_discloses_the_fallback_it_was_allowed_to_take() {
    use remus_operations::boolean::{BooleanOptions, boolean_outcome_with_options};
    let mut topo = Topology::new();
    let (a, b) = near_tangent_cylinders(&mut topo);
    let opts = BooleanOptions {
        unify_faces: true,
        ..BooleanOptions::default()
    };
    let ctx =
        OperationContext::new().with_fallback(FallbackPolicy::AllowApproximate { budget: 0.05 });
    let out = boolean_outcome_with_options(&mut topo, BooleanOp::Fuse, a, b, &opts, &ctx).unwrap();
    assert_eq!(
        out.quality,
        BooleanQuality::Approximate { deflection: 0.05 },
        "the permissive path must disclose the fallback and its budget"
    );
    // Both cylinders less their 1e-6-wide lens (under 1e-6 mm³ over the
    // height), within mesh accuracy.
    let v = solid_volume(&topo, out.solid, 0.05).unwrap();
    let expected = 2.0 * std::f64::consts::PI * 250.0;
    assert!(
        (v - expected).abs() / expected < 0.02,
        "fused volume {v} vs {expected}"
    );

    // The same options under exact-only are refused, with nothing retained.
    let mut topo = Topology::new();
    let (a, b) = near_tangent_cylinders(&mut topo);
    let before = live_counts(&topo);
    let exact = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let err =
        boolean_outcome_with_options(&mut topo, BooleanOp::Fuse, a, b, &opts, &exact).unwrap_err();
    assert!(
        matches!(
            err,
            remus_operations::OperationsError::ExactOnlyUnattainable { .. }
        ),
        "got {err}"
    );
    assert_eq!(live_counts(&topo), before);
}

#[test]
fn fuse_solids_refuses_like_the_handle_entry_point() {
    use remus_operations::OperationsError;
    use remus_operations::compound_ops::fuse_solids;
    let mut topo = Topology::new();
    let (a, b) = near_tangent_cylinders(&mut topo);
    let before = live_counts(&topo);
    let err = fuse_solids(&mut topo, &[a, b]).unwrap_err();
    assert!(
        matches!(err, OperationsError::ExactOnlyUnattainable { .. }),
        "fuseAll returns a bare handle too; got {err}"
    );
    assert_eq!(live_counts(&topo), before);
}

#[test]
fn compound_cut_refuses_like_the_handle_entry_point() {
    use remus_operations::OperationsError;
    use remus_operations::boolean::{BooleanOptions, compound_cut};
    use remus_operations::primitives::make_cylinder;
    // Two cylinders near-tangent (centers 9.999999 apart, radii 5+5): both Fuse
    // and Cut require the mesh fallback (verified via `boolean` refusing and
    // `boolean_with_context` reporting Approximate), so the bare-handle
    // `compound_cut` must refuse rather than hand back the fallback silently.
    let mut topo = Topology::new();
    let target = make_cylinder(&mut topo, 5.0, 10.0).unwrap();
    let tool = make_cylinder(&mut topo, 5.0, 10.0).unwrap();
    transform_solid(&mut topo, tool, &Mat4::translation(9.999_999, 0.0, 0.0)).unwrap();
    // Guard the fixture: exact Cut must still need the fallback.
    {
        let mut guard = topo.clone();
        let err = boolean(&mut guard, BooleanOp::Cut, target, tool).unwrap_err();
        assert!(
            matches!(err, OperationsError::ExactOnlyUnattainable { .. }),
            "fixture must still require fallback for Cut; got {err}"
        );
    }
    let before = live_counts(&topo);
    let err = compound_cut(&mut topo, target, &[tool], BooleanOptions::default()).unwrap_err();
    assert!(
        matches!(err, OperationsError::ExactOnlyUnattainable { .. }),
        "compoundCut returns a bare handle too; got {err}"
    );
    assert_eq!(
        live_counts(&topo),
        before,
        "a refusal must not mutate the arena"
    );
    assert!(topo.solid(target).is_ok());
    assert!(topo.solid(tool).is_ok());

    // Exact-path control: overlapping boxes still cut exactly.
    let mut topo = Topology::new();
    let a = make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();
    let b = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    let result = compound_cut(&mut topo, a, &[b], BooleanOptions::default()).unwrap();
    let v = solid_volume(&topo, result, 0.05).unwrap();
    assert!((v - 7.0).abs() < 1e-6, "notched box volume {v}");
}
