//! #2375: a radius-7 drill at `y = 3` through a radius-10 bar along `x`
//! touches the bar's wall from inside at `(0, 10, 0)`.
//!
//! There the two walls are tangent and their section crosses itself in an
//! X, so the cut keeps two wedges of bar meeting only at that point. The
//! sampled section rounds the X into two loops passing either side of it,
//! and the cut came back validator-clean with a sliver of tool material
//! along the gap: an acceptance refusal downstream before #2341's denser
//! sections, a display mesh with non-manifold edges after. Such a cut is
//! now refused by name (`remus_algo`'s pinched-cut gate), in both operand
//! orders, through the single-result and the region entry points alike.
//!
//! The intersect of the same pair keeps the region inside both walls, which
//! is a manifold solid with a vertex at the touch point: it still builds,
//! and is checked here against a slice integral. A drill of radius 6 at the
//! same place does not touch the wall and is the control, and so is a tool
//! whose bar wall stops short of the touch point: only faces that reach the
//! touch within their trims can pinch the cut.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, PI};

use remus_check::validate::{Severity, ValidateOptions};
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_operations::OperationsError;
use remus_operations::boolean::{
    BooleanOp, BooleanQuality, boolean_compound_regions, boolean_regions, boolean_with_context,
};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::{boundary_edge_count, tessellate_solid, welded_mesh_quality};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::compound::Compound;
use remus_topology::solid::SolidId;

const BAR_RADIUS: f64 = 10.0;
const BAR_LENGTH: f64 = 60.0;
const DRILL_OFFSET: f64 = 3.0;

/// The bar along `x` over `[-30, 30]`, and a drill of `radius` along `z`
/// through `(0, 3)`, over `[-30, 30]`.
fn bar_and_drill(topo: &mut Topology, radius: f64) -> (SolidId, SolidId) {
    let bar = make_cylinder(topo, BAR_RADIUS, BAR_LENGTH).unwrap();
    transform_solid(
        topo,
        bar,
        &(Mat4::translation(-30.0, 0.0, 0.0) * Mat4::rotation_y(FRAC_PI_2)),
    )
    .unwrap();
    let drill = make_cylinder(topo, radius, 60.0).unwrap();
    transform_solid(topo, drill, &Mat4::translation(0.0, DRILL_OFFSET, -30.0)).unwrap();
    (bar, drill)
}

fn exact(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
) -> Result<SolidId, OperationsError> {
    let outcome = boolean_with_context(
        topo,
        op,
        a,
        b,
        &OperationContext::new().with_fallback(FallbackPolicy::ExactOnly),
    )?;
    assert!(
        matches!(outcome.quality, BooleanQuality::Exact),
        "ExactOnly disclosed {:?}",
        outcome.quality
    );
    Ok(outcome.solid)
}

/// Volume of the drill inside the bar, `∫∫ 2√(100 − y²) dx dy` over the
/// drill's disc (the bar spans the drill's whole length), with
/// `y = 3 + r sin θ`: composite Simpson in `θ`, whose integrand
/// `4 r² cos²θ √(100 − y²)` stays smooth up to the touch at `θ = π/2`.
fn drill_in_bar(radius: f64) -> f64 {
    let n = 20_000;
    let f = |theta: f64| {
        let y = radius.mul_add(theta.sin(), DRILL_OFFSET);
        let c = theta.cos();
        4.0 * radius * radius * c * c * y.mul_add(-y, BAR_RADIUS * BAR_RADIUS).max(0.0).sqrt()
    };
    let h = PI / f64::from(n);
    let mut sum = f(-FRAC_PI_2) + f(FRAC_PI_2);
    for i in 1..n {
        let theta = h.mul_add(f64::from(i), -FRAC_PI_2);
        sum += if i % 2 == 1 { 4.0 } else { 2.0 } * f(theta);
    }
    sum * h / 3.0
}

/// Valid on both validators, closed and manifold at three deflections, and
/// of the given volume.
fn assert_clean(topo: &Topology, solid: SolidId, volume: f64, what: &str) {
    let ops = remus_operations::validate::validate_solid(topo, solid).unwrap();
    assert!(
        ops.is_valid(),
        "{what}: operations validator: {:?}",
        ops.issues
            .iter()
            .map(|i| &i.description)
            .collect::<Vec<_>>()
    );
    let report =
        remus_check::validate::validate_solid(topo, solid, &ValidateOptions::default()).unwrap();
    let errors: Vec<_> = report
        .issues
        .iter()
        .filter(|i| i.severity == Severity::Error)
        .map(|i| format!("{:?}: {}", i.check, i.description))
        .collect();
    assert!(errors.is_empty(), "{what}: check-crate errors {errors:?}");
    assert_closed_mesh_and_volume(topo, solid, volume, what);
}

/// Closed and manifold at three deflections, and of the given volume.
fn assert_closed_mesh_and_volume(topo: &Topology, solid: SolidId, volume: f64, what: &str) {
    for deflection in [0.5, 0.1, 0.02] {
        let mesh = tessellate_solid(topo, solid, deflection).unwrap();
        let welded = welded_mesh_quality(&mesh);
        assert!(
            boundary_edge_count(&mesh) == 0
                && welded.boundary_edges == 0
                && welded.non_manifold_edges == 0,
            "{what}: mesh at {deflection}: {welded:?}"
        );
    }
    let measured = solid_volume(topo, solid, 1e-3).unwrap();
    assert!(
        (measured - volume).abs() <= 1e-6 * volume,
        "{what}: volume {measured} against {volume}"
    );
}

/// The pinched cut is refused, in both operand orders, and the refusal
/// names the touch.
#[test]
fn a_cut_pinched_at_the_internal_tangency_is_refused() {
    for drill_first in [false, true] {
        let mut topo = Topology::new();
        let (bar, drill) = bar_and_drill(&mut topo, 7.0);
        let (a, b) = if drill_first {
            (drill, bar)
        } else {
            (bar, drill)
        };
        match exact(&mut topo, BooleanOp::Cut, a, b) {
            Err(OperationsError::ExactOnlyUnattainable) => {}
            other => panic!("drill first {drill_first}: expected a refusal, got {other:?}"),
        }
        let mut topo = Topology::new();
        let (bar, drill) = bar_and_drill(&mut topo, 7.0);
        let (a, b) = if drill_first {
            (drill, bar)
        } else {
            (bar, drill)
        };
        let raw = remus_algo::gfa::boolean(&mut topo, remus_algo::bop::BooleanOp::Cut, a, b);
        let message = format!("{raw:?}");
        assert!(
            message.contains("touch at (0.000000, 10.000000, 0.000000)")
                && message.contains("two wedges"),
            "drill first {drill_first}: {message}"
        );
    }
}

/// The intersect of the touching pair is manifold at the touch and still
/// builds, to the slice integral.
#[test]
fn the_intersect_of_the_touching_pair_still_builds() {
    let mut topo = Topology::new();
    let (bar, drill) = bar_and_drill(&mut topo, 7.0);
    let solid = exact(&mut topo, BooleanOp::Intersect, bar, drill).unwrap();
    assert_clean(&topo, solid, drill_in_bar(7.0), "bar ∩ r7 drill");
}

/// A drill clear of the bar's wall is untouched by the gate.
#[test]
fn a_drill_clear_of_the_wall_still_cuts() {
    let mut topo = Topology::new();
    let (bar, drill) = bar_and_drill(&mut topo, 6.0);
    let solid = exact(&mut topo, BooleanOp::Cut, bar, drill).unwrap();
    let bar_volume = PI * BAR_RADIUS * BAR_RADIUS * BAR_LENGTH;
    assert_clean(
        &topo,
        solid,
        bar_volume - drill_in_bar(6.0),
        "bar − r6 drill",
    );
}

/// The region entry points refuse the pinched cut too: `boolean_regions` in
/// both operand orders, and the single-tool compound cut.
#[test]
fn region_cuts_pinched_at_the_internal_tangency_are_refused() {
    for drill_first in [false, true] {
        let mut topo = Topology::new();
        let (bar, drill) = bar_and_drill(&mut topo, 7.0);
        let (a, b) = if drill_first {
            (drill, bar)
        } else {
            (bar, drill)
        };
        let result = boolean_regions(&mut topo, BooleanOp::Cut, a, b);
        let message = format!("{:?}", result.as_ref().err());
        assert!(
            message.contains("two wedges"),
            "drill first {drill_first}: expected the pinch refusal, got {message} ({:?})",
            result.map(|r| r.regions.len())
        );
    }
    let mut topo = Topology::new();
    let (bar, drill) = bar_and_drill(&mut topo, 7.0);
    let targets = topo.add_compound(Compound::new(vec![bar]));
    let tools = topo.add_compound(Compound::new(vec![drill]));
    let result = boolean_compound_regions(&mut topo, BooleanOp::Cut, targets, tools);
    let message = format!("{:?}", result.as_ref().err());
    assert!(
        message.contains("two wedges"),
        "compound cut: expected the pinch refusal, got {message} ({:?})",
        result.map(|r| r.regions.len())
    );
}

/// A tool whose bar wall would touch the drill at `(0, 10, 0)` if it went
/// on, but stops at `x = -20` inside a box over `z` in `[-12, z_hi]` that
/// covers the touch point: the r 7 drill meets the box there, not the wall.
fn short_bar_and_box_tool(topo: &mut Topology, z_hi: f64) -> (SolidId, SolidId) {
    let bar = make_cylinder(topo, BAR_RADIUS, 18.0).unwrap();
    transform_solid(
        topo,
        bar,
        &(Mat4::translation(-30.0, 0.0, 0.0) * Mat4::rotation_y(FRAC_PI_2)),
    )
    .unwrap();
    let block = make_box(topo, 40.0, 22.005, z_hi + 12.0).unwrap();
    transform_solid(topo, block, &Mat4::translation(-20.0, -12.0, -12.0)).unwrap();
    let tool = exact(topo, BooleanOp::Fuse, bar, block).unwrap();
    let drill = make_cylinder(topo, 7.0, 60.0).unwrap();
    transform_solid(topo, drill, &Mat4::translation(0.0, DRILL_OFFSET, -30.0)).unwrap();
    (drill, tool)
}

/// The short-walled tool over the drill's far end: the cut keeps the drill
/// below `z = -12`, one whole segment.
#[test]
fn a_tool_wall_that_stops_short_of_the_touch_still_cuts() {
    let mut topo = Topology::new();
    let (drill, tool) = short_bar_and_box_tool(&mut topo, 40.0);
    let solid = exact(&mut topo, BooleanOp::Cut, drill, tool).unwrap();
    assert_clean(
        &topo,
        solid,
        PI * 49.0 * 18.0,
        "r7 drill − (short bar ∪ box)",
    );
}

/// The same tool with the box over `z` in `[-12, 12]` only: the cut keeps
/// two whole segments of the drill. They come back as one shell of
/// separate components, which the check crate's shell connectivity check
/// reports (a matter of how a split result is packaged, not of the gate), so
/// this checks the build, the operations validator, the mesh and the
/// volume.
#[test]
fn a_tool_wall_that_stops_short_of_the_touch_still_cuts_through() {
    let mut topo = Topology::new();
    let (drill, tool) = short_bar_and_box_tool(&mut topo, 12.0);
    let solid = exact(&mut topo, BooleanOp::Cut, drill, tool).unwrap();
    let ops = remus_operations::validate::validate_solid(&topo, solid).unwrap();
    assert!(ops.is_valid(), "operations validator: {:?}", ops.issues);
    assert_closed_mesh_and_volume(&topo, solid, PI * 49.0 * 36.0, "two segments");
}
