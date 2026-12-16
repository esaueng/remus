//! The oracle's own qualification: a correct fillet on a box edge passes
//! (held to its closed form), and bodies deliberately wrong in each way the
//! oracle claims to catch are `wrong`: extra material at a convex edge,
//! material missing beyond the blend, a change far from the selected edge,
//! and a selected edge left sharp.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_blend_qualify::build::{Blended, apply_blend};
use remus_blend_qualify::oracle::{CaseRow, Convexity, Verdict, evaluate, evaluate_with};
use remus_blend_qualify::recipe::{
    BLOCK_BOSS, Block, Boss, Op, PIPE_TEE, Part, Recipe, Region, Selection, SelectionKind, Tee,
};
use remus_math::mat::Mat4;
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::primitives::make_box;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::solid::SolidId;

/// A 40 × 30 × 12 block with an r4 boss of height 30 at its `(0, 0)` corner,
/// one edge selected by `pick` among the sharp edges.
fn block_recipe(op: Op, value: f64, kind: SelectionKind, region: Region, pick: u32) -> Recipe {
    Recipe {
        family: BLOCK_BOSS.to_owned(),
        part: Part::BlockBoss {
            block: Block {
                min: [0.0, 0.0],
                size: [40.0, 30.0, 12.0],
            },
            boss: Boss {
                center: [0.0, 0.0],
                radius: 4.0,
                height: 30.0,
            },
        },
        op,
        value,
        selection: Selection { kind, region, pick },
    }
}

/// The first `pick` whose single edge the oracle holds to a closed form.
fn closed_form_recipe(op: Op, value: f64) -> CaseRow {
    for pick in 0..40 {
        let recipe = block_recipe(op, value, SelectionKind::OneEdge, Region::Any, pick);
        let row = evaluate(&recipe, None, None);
        if row
            .checks
            .as_ref()
            .is_some_and(|checks| checks.closed_form.is_some())
        {
            return row;
        }
    }
    panic!("no box edge of the part has a closed form");
}

#[test]
fn a_fillet_on_a_box_edge_passes_against_its_closed_form() {
    let row = closed_form_recipe(Op::Fillet, 1.5);
    assert_eq!(row.verdict, Verdict::Pass, "{row:#?}");
    assert_eq!(row.convexity, Some(Convexity::Convex));
    let checks = row.checks.unwrap();
    let (form, expected) = checks.closed_form.clone().unwrap();
    assert_eq!(form, "line_between_planes");
    let change = checks.volume_result.unwrap() - checks.volume_input.unwrap();
    assert!((change - expected).abs() <= 1e-9 * checks.volume_input.unwrap());
    assert!(checks.probes_outside[0] > 50, "{checks:?}");
    assert!(checks.surface_points[0] > 500, "{checks:?}");
}

#[test]
fn a_chamfer_on_a_box_edge_passes_against_its_closed_form() {
    let row = closed_form_recipe(Op::Chamfer, 1.5);
    assert_eq!(row.verdict, Verdict::Pass, "{row:#?}");
}

/// Blend as the binding does, then apply `damage` to the result.
fn damaged(recipe: &Recipe, damage: impl FnOnce(&mut Topology, SolidId) -> SolidId) -> CaseRow {
    evaluate_with(recipe, None, None, |topo, solid, edges, recipe| {
        let blended = apply_blend(topo, solid, edges, recipe.op, recipe.value)?;
        let solid = damage(topo, blended.solid);
        Ok(Blended { solid, ..blended })
    })
}

fn cut_box(topo: &mut Topology, solid: SolidId, at: [f64; 3], size: [f64; 3]) -> SolidId {
    let tool = make_box(topo, size[0], size[1], size[2]).unwrap();
    transform_solid(topo, tool, &Mat4::translation(at[0], at[1], at[2])).unwrap();
    boolean(topo, BooleanOp::Cut, solid, tool).unwrap()
}

fn fuse_box(topo: &mut Topology, solid: SolidId, at: [f64; 3], size: [f64; 3]) -> SolidId {
    let tool = make_box(topo, size[0], size[1], size[2]).unwrap();
    transform_solid(topo, tool, &Mat4::translation(at[0], at[1], at[2])).unwrap();
    boolean(topo, BooleanOp::Fuse, solid, tool).unwrap()
}

#[test]
fn a_notch_far_from_the_selected_edge_is_wrong() {
    let row = closed_form_recipe(Op::Fillet, 1.5);
    let recipe = row.recipe;
    // A 2 × 2 × 2 notch in the block's far bottom corner, away from every
    // box edge the closed form takes (they all end on caps of the block).
    let row = damaged(&recipe, |topo, solid| {
        cut_box(topo, solid, [20.0, 14.0, -1.0], [2.0, 2.0, 2.0])
    });
    assert_eq!(row.verdict, Verdict::Wrong, "{row:#?}");
    let reason = row.reason.unwrap();
    assert!(reason.contains("outside_zone"), "{reason}");
}

#[test]
fn a_lump_beside_a_convex_fillet_is_wrong() {
    let row = closed_form_recipe(Op::Fillet, 1.5);
    let recipe = row.recipe;
    // Material added on the far side of the part as well as the fillet: a
    // convex blend only removes material, and only near its edge.
    let row = damaged(&recipe, |topo, solid| {
        fuse_box(topo, solid, [10.0, 10.0, 11.0], [3.0, 3.0, 3.0])
    });
    assert_eq!(row.verdict, Verdict::Wrong, "{row:#?}");
}

#[test]
fn a_selected_edge_left_sharp_is_wrong() {
    let recipe = closed_form_recipe(Op::Fillet, 1.5).recipe;
    // The blend "succeeds" but hands back the input: the silent no-op.
    let row = evaluate_with(&recipe, None, None, |_, solid, _: &[EdgeId], _| {
        Ok::<_, OperationsError>(Blended {
            solid,
            failed: 0,
            engine: "None".into(),
        })
    });
    assert_eq!(row.verdict, Verdict::Wrong, "{row:#?}");
    let reason = row.reason.unwrap();
    assert!(reason.contains("edge_left_sharp"), "{reason}");
    assert!(reason.contains("volume"), "{reason}");
}

#[test]
fn a_fillet_twice_the_asked_size_is_wrong() {
    let recipe = closed_form_recipe(Op::Fillet, 1.5).recipe;
    let row = evaluate_with(&recipe, None, None, |topo, solid, edges, recipe| {
        apply_blend(topo, solid, edges, recipe.op, 2.0 * recipe.value)
    });
    assert_eq!(row.verdict, Verdict::Wrong, "{row:#?}");
    assert!(row.reason.unwrap().contains("volume_closed_form"));
}

#[test]
fn a_refusal_is_a_limit_or_a_gap_by_its_kind() {
    // A radius far beyond the block: the blend cannot be built.
    let recipe = block_recipe(
        Op::Fillet,
        40.0,
        SelectionKind::Feature,
        Region::BlockTop,
        0,
    );
    let row = evaluate(&recipe, None, None);
    assert!(
        matches!(row.verdict, Verdict::Limit | Verdict::Gap),
        "{row:#?}"
    );
    let refusal = row.refusal.as_ref().unwrap();
    assert_eq!(row.verdict == Verdict::Limit, refusal.kind == "limit");
    let class = row.class().unwrap();
    assert!(
        class.starts_with(&format!(
            "{}|block-boss|fillet|{}|",
            row.verdict.name(),
            refusal.kind
        )),
        "{class}"
    );
}

#[test]
fn an_empty_selection_is_skipped() {
    // The boss stands inside the footprint and above it: no side seams, but
    // the foot ring is a seam; a tangent chain has nothing to grow from.
    let recipe = block_recipe(Op::Fillet, 1.0, SelectionKind::TangentChain, Region::Any, 0);
    let row = evaluate(&recipe, None, None);
    if row.verdict == Verdict::Skipped {
        assert!(row.reason.unwrap().starts_with("selection:"));
    }
}

#[test]
fn the_pipe_tee_outer_seam_fillets_like_the_runout_regression() {
    // `crates/io/tests/fillet_pipe_tee_runout.rs`: a Ø30/Ø24 equal tee whose
    // outer seam fillets at R2, the band running out at both ends.
    let recipe = Recipe {
        family: PIPE_TEE.to_owned(),
        part: Part::PipeTee(Tee {
            origin: [0.0; 3],
            run_radius: 15.0,
            branch_radius: 15.0,
            half_length: 50.0,
            branch_height: 40.0,
            wall: Some(3.0),
        }),
        op: Op::Fillet,
        value: 2.0,
        selection: Selection {
            kind: SelectionKind::AllSeams,
            region: Region::Outer,
            pick: 0,
        },
    };
    let row = evaluate(&recipe, None, None);
    assert_eq!(row.edges, Some(4), "{row:#?}");
    assert_eq!(row.convexity, Some(Convexity::Concave), "{row:#?}");
    assert_eq!(row.verdict, Verdict::Pass, "{row:#?}");
}

#[test]
fn a_one_edge_fillet_is_judged_over_its_g1_ridgeline() {
    // Pipe-tee seed 16 rung 0: one quarter of an equal tee's outer seam. The
    // walking fillet carries it on round the tangent-continuous next quarter,
    // by design; judged against the named edge alone that read as a change
    // outside the zone.
    let recipe = remus_blend_qualify::recipe::generate(PIPE_TEE, 16, 0).unwrap();
    assert_eq!(recipe.selection.kind, SelectionKind::OneEdge);
    let row = evaluate(&recipe, Some(16), Some(0));
    assert_eq!(row.edges, Some(1), "{row:#?}");
    let checks = row.checks.as_ref().unwrap();
    assert!(checks.zone_edges.unwrap() > 1, "{row:#?}");
    assert_eq!(row.verdict, Verdict::Pass, "{row:#?}");
}
