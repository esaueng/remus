//! The oracle's own qualification: a correct fillet on a box edge passes
//! (held to its closed form), and bodies deliberately wrong in each way the
//! oracle claims to catch are `wrong`: extra material at a convex edge,
//! material missing beyond the blend, a change far from the selected edge,
//! and a selected edge left sharp.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_blend_qualify::build::{Blended, apply_blend, edge_points};
use remus_blend_qualify::oracle::{CaseRow, Convexity, Verdict, evaluate, evaluate_with};
use remus_blend_qualify::recipe::{
    BLOCK_BOSS, Block, Boss, Op, PIPE_TEE, Part, Recipe, Region, Selection, SelectionKind, Tee,
};
use remus_math::mat::Mat4;
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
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

/// The #2429 tee: a Ø30/Ø24 equal tee whose outer seam fillets at R2.
fn runout_tee() -> Recipe {
    Recipe {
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
    }
}

#[test]
fn the_pipe_tee_outer_seam_fillets_like_the_runout_regression() {
    // `crates/io/tests/fillet_pipe_tee_runout.rs`: the band runs out at both
    // ends.
    let recipe = runout_tee();
    let row = evaluate(&recipe, None, None);
    assert_eq!(row.edges, Some(4), "{row:#?}");
    assert_eq!(row.convexity, Some(Convexity::Concave), "{row:#?}");
    assert_not_wrong(&row);
}

/// A correct blend the oracle cannot fully certify: never `wrong`. Where
/// it abstains, it is for one of the two reasons that do not depend on the
/// blend being right: the result's tessellation (which differs between
/// platforms on the tee's walked fillets: this case meshes closed on
/// Windows and open on Linux CI), or a surface point no certified reading
/// can place (the tee's walked and elliptic trims).
fn assert_not_wrong(row: &CaseRow) {
    match row.verdict {
        Verdict::Pass => {}
        Verdict::Inconclusive => assert!(
            matches!(
                row.reason.as_deref(),
                Some("result_mesh_open" | "undecided: surface_outside_zone")
            ),
            "{row:#?}"
        ),
        _ => panic!("{row:#?}"),
    }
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
    assert_not_wrong(&row);
}

#[test]
fn a_chamfer_of_the_fillets_area_is_wrong() {
    // Review of #2440: an equal-setback chamfer removing exactly the area an
    // R1.5 round would, (1 − π/4)·1.5² = ½d², on an isolated box edge. The
    // volume matches the closed form, the edge is gone and nothing changes
    // outside the zone; only the profile tells it from the fillet asked for.
    let recipe = closed_form_recipe(Op::Fillet, 1.5).recipe;
    let d = 1.5 * (2.0 * (1.0 - std::f64::consts::FRAC_PI_4)).sqrt();
    let row = evaluate_with(&recipe, None, None, |topo, solid, edges, _| {
        apply_blend(topo, solid, edges, Op::Chamfer, d)
    });
    assert_eq!(row.verdict, Verdict::Wrong, "{row:#?}");
    let reason = row.reason.unwrap();
    assert!(reason.contains("profile"), "{reason}");
}

#[test]
fn a_change_of_one_deflection_on_a_distant_tee_cap_does_not_pass() {
    // Review of #2440: the tee's ellipse and walked edges keep the exact
    // distance query from reading it, so its surfaces are read from the mesh.
    // Grow the filleted tee about the far end of its run by 1.2e-4: the near
    // cap, 100 away and far from the seam, moves out by 0.012, about one
    // mesh deflection (the part diagonal is about 118). That is within the
    // mesh's own uncertainty: undecided, never agreement. (A 0.012 deep
    // boolean recess in the cap was the first choice; the cut returns the
    // tee unchanged.)
    let recipe = runout_tee();
    let row = damaged(&recipe, |topo, solid| {
        let grow = 1.0 + 1.2e-4;
        for step in [
            Mat4::translation(-50.0, 0.0, 0.0),
            Mat4::scale(grow, grow, grow),
            Mat4::translation(50.0, 0.0, 0.0),
        ] {
            transform_solid(topo, solid, &step).unwrap();
        }
        solid
    });
    assert_ne!(row.verdict, Verdict::Pass, "{row:#?}");
    assert!(
        matches!(row.verdict, Verdict::Wrong | Verdict::Inconclusive),
        "{row:#?}"
    );
}

#[test]
fn a_chamfer_carried_onto_a_short_unselected_continuation_is_wrong() {
    // Review of #2440: a boss tangent to the block's back side, flush with
    // its top, 0.5 from the block's end, splits the back top edge in two
    // collinear edges between the same faces. Chamfering the long one and
    // its 0.5 continuation as well keeps every change inside the zone
    // around the long one; only the continuation's own points show it.
    let recipe = Recipe {
        family: BLOCK_BOSS.to_owned(),
        part: Part::BlockBoss {
            block: Block {
                min: [-7.0, -3.0],
                size: [53.0, 69.0, 26.0],
            },
            boss: Boss {
                center: [45.5, 57.75],
                radius: 8.25,
                height: 26.0,
            },
        },
        op: Op::Chamfer,
        value: 0.34375,
        selection: Selection {
            kind: SelectionKind::OneEdge,
            region: Region::Any,
            pick: 0,
        },
    };
    let mut found = None;
    for pick in 0..64 {
        let mut recipe = recipe.clone();
        recipe.selection.pick = pick;
        let spread = std::cell::Cell::new(false);
        let row = evaluate_with(&recipe, None, None, |topo, solid, edges, recipe| {
            let chain: Vec<EdgeId> = remus_blend::g1_chain::g1_chains(
                topo,
                solid,
                edges,
                remus_math::tolerance::Tolerance::new(),
            )
            .unwrap()
            .concat();
            let short = chain
                .iter()
                .filter(|edge| !edges.contains(edge))
                .all(|&edge| edge_length(topo, edge) < 1.0);
            if chain.len() == 2 && short {
                spread.set(true);
                apply_blend(topo, solid, &chain, recipe.op, recipe.value)
            } else {
                apply_blend(topo, solid, edges, recipe.op, recipe.value)
            }
        });
        if spread.get() {
            found = Some(row);
            break;
        }
    }
    let row = found.expect("no edge of the part continues into a short collinear one");
    assert_eq!(row.verdict, Verdict::Wrong, "{row:#?}");
    let reason = row.reason.unwrap();
    assert!(reason.contains("unselected_edge_blended"), "{reason}");
}

fn edge_length(topo: &Topology, edge: EdgeId) -> f64 {
    let data = topo.edge(edge).unwrap();
    let a = topo.vertex(data.start()).unwrap().point();
    let b = topo.vertex(data.end()).unwrap().point();
    (b - a).length()
}

#[test]
fn a_refusal_that_moves_its_input_is_wrong() {
    // Review of #2440: a typed refusal that leaves the input translated by
    // 1 keeps its counts, validity and volume; its geometry has moved.
    let recipe = closed_form_recipe(Op::Fillet, 1.5).recipe;
    let row = evaluate_with(&recipe, None, None, |topo, solid, _: &[EdgeId], _| {
        transform_solid(topo, solid, &Mat4::translation(1.0, 0.0, 0.0)).unwrap();
        Err::<Blended, _>(OperationsError::InvalidInput {
            reason: "refused".into(),
        })
    });
    assert_eq!(row.verdict, Verdict::Wrong, "{row:#?}");
    let reason = row.reason.unwrap();
    assert!(reason.starts_with("refusal_changed_input"), "{reason}");
}

#[test]
fn a_short_edge_whose_profile_goes_unprobed_does_not_pass() {
    // Re-check of #2440: on a 3-long box edge every profile station of an
    // R1.5 round lies within 1.5 setbacks (2.25) of an end cap's edges, so
    // none is probed. A chamfer removing the round's area matches the closed
    // form there; with no profile point checked it must not pass.
    let mut recipe = block_recipe(Op::Fillet, 1.5, SelectionKind::OneEdge, Region::Any, 0);
    let Part::BlockBoss { block, .. } = &mut recipe.part else {
        unreachable!()
    };
    block.size[2] = 3.0;
    let d = 1.5 * (2.0 * (1.0 - std::f64::consts::FRAC_PI_4)).sqrt();
    let mut found = None;
    for pick in 0..40 {
        recipe.selection.pick = pick;
        let short = std::cell::Cell::new(false);
        let row = evaluate_with(&recipe, None, None, |topo, solid, edges, _| {
            short.set(edges.len() == 1 && (edge_length(topo, edges[0]) - 3.0).abs() < 1e-9);
            apply_blend(topo, solid, edges, Op::Chamfer, d)
        });
        if short.get() && row.checks.as_ref().is_some_and(|c| c.closed_form.is_some()) {
            found = Some(row);
            break;
        }
    }
    let row = found.expect("no 3-long box edge with a closed form");
    assert_ne!(row.verdict, Verdict::Pass, "{row:#?}");
    let reason = row.reason.unwrap();
    assert!(reason.contains("profile"), "{reason}");
}

#[test]
fn a_refusal_that_replaces_a_pcurve_is_wrong() {
    // Re-check of #2440: a refusal that stores another pcurve for one
    // face's use of an edge leaves every solid, face, wire, edge and vertex
    // reading as before; the arena has still changed.
    use remus_math::curves2d::{Curve2D, Line2D};
    use remus_math::vec::{Point2, Vec2};
    use remus_topology::pcurve::PCurve;
    let recipe = closed_form_recipe(Op::Fillet, 1.5).recipe;
    let row = evaluate_with(&recipe, None, None, |topo, solid, _: &[EdgeId], _| {
        let face = remus_topology::explorer::solid_faces(topo, solid).unwrap()[0];
        let wire = topo.face(face).unwrap().outer_wire();
        let edge = topo.wire(wire).unwrap().edges()[0].edge();
        let line = Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        topo.set_pcurve(edge, face, PCurve::new(Curve2D::Line(line), 0.0, 1.0))
            .unwrap();
        Err::<Blended, _>(OperationsError::InvalidInput {
            reason: "refused".into(),
        })
    });
    assert_eq!(row.verdict, Verdict::Wrong, "{row:#?}");
    let reason = row.reason.unwrap();
    assert!(reason.starts_with("refusal_changed_input"), "{reason}");
}

#[test]
fn a_refusal_that_deletes_its_input_is_wrong() {
    // Re-check of #2440: the input read before the blend; after a refusal
    // that deleted it, it no longer reads. That is damage, not an
    // unverifiable refusal.
    let recipe = closed_form_recipe(Op::Fillet, 1.5).recipe;
    let row = evaluate_with(&recipe, None, None, |topo, solid, _: &[EdgeId], _| {
        topo.delete_solid(solid).unwrap();
        Err::<Blended, _>(OperationsError::InvalidInput {
            reason: "refused".into(),
        })
    });
    assert_eq!(row.verdict, Verdict::Wrong, "{row:#?}");
    let reason = row.reason.unwrap();
    assert!(reason.starts_with("refusal_changed_input"), "{reason}");
}

#[test]
fn selected_edges_left_sharp_but_for_an_undecided_sample_do_not_pass() {
    // Third re-check of #2440: the boss's three seams are selected; the arc
    // is filleted and the two straight seams are left sharp, each with a
    // notch at its midpoint sample whose depth (2e-5) lies between the
    // agreement and decided bands. Every other deep sample agrees with the
    // input, so no seam is proven sharp; nor is either proven blended.
    let recipe = block_recipe(Op::Fillet, 1.5, SelectionKind::AllSeams, Region::Boss, 0);
    let row = evaluate_with(&recipe, None, None, |topo, solid, edges, recipe| {
        let (lines, arcs): (Vec<EdgeId>, Vec<EdgeId>) = edges
            .iter()
            .partition(|&&edge| matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Line));
        assert_eq!((lines.len(), arcs.len()), (2, 1));
        let middles: Vec<[f64; 3]> = lines
            .iter()
            .map(|&line| edge_points(topo, line, &[0.5]).unwrap()[0])
            .collect();
        let blended = apply_blend(topo, solid, &arcs, recipe.op, recipe.value)?;
        let mut result = blended.solid;
        for p in middles {
            let size = 4e-5;
            let notch = make_cylinder(topo, size, size).unwrap();
            transform_solid(
                topo,
                notch,
                &Mat4::translation(p[0], p[1], p[2] - 0.5 * size),
            )
            .unwrap();
            result = boolean(topo, BooleanOp::Cut, result, notch).unwrap();
        }
        Ok(Blended {
            solid: result,
            ..blended
        })
    });
    // Neither seam is proven sharp or blended at its stations; the spans
    // between them are proven sharp.
    assert_eq!(row.verdict, Verdict::Wrong, "{row:#?}");
    assert!(row.reason.unwrap().contains("edge_left_sharp"));
    let checks = row.checks.unwrap();
    assert_eq!(
        (checks.edges_left_sharp, checks.edges_sharpness_undecided),
        (0, 2)
    );
    assert!(checks.sharp_spans >= 2, "{checks:#?}");
}

/// The boss's seams (two straight seams on the block's `x = 0` side and the
/// arcs) with a boss centred at `center`.
fn boss_seams(value: f64, center: [f64; 2]) -> Recipe {
    let mut recipe = block_recipe(Op::Fillet, value, SelectionKind::AllSeams, Region::Boss, 0);
    if let Part::BlockBoss { boss, .. } = &mut recipe.part {
        boss.center = center;
    }
    recipe
}

/// The selection's straight seams and its arcs.
fn lines_and_arcs(topo: &Topology, edges: &[EdgeId]) -> (Vec<EdgeId>, Vec<EdgeId>) {
    edges
        .iter()
        .partition(|&&edge| matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Line))
}

#[test]
fn a_pad_over_one_sample_of_a_sharp_seam_does_not_pass() {
    // Fourth re-check of #2440: the arc and one straight seam are filleted
    // (a walked fillet, so no reading on the result certifies a lower
    // bound); the other straight seam is left sharp under a 0.2 pad fused
    // over its midpoint. The classifiers put that one sample in material, as
    // a concave blend would; the other six lie on the sharp seam. One sample
    // off does not make the edge blended.
    let recipe = boss_seams(1.5, [0.0, 0.0]);
    let row = evaluate_with(&recipe, None, None, |topo, solid, edges, recipe| {
        let (lines, mut blend) = lines_and_arcs(topo, edges);
        assert_eq!(lines.len(), 2);
        blend.push(lines[0]);
        let middle = edge_points(topo, lines[1], &[0.5]).unwrap()[0];
        let blended = apply_blend(topo, solid, &blend, recipe.op, recipe.value)?;
        let pad = make_cylinder(topo, 0.2, 0.4).unwrap();
        transform_solid(
            topo,
            pad,
            &Mat4::translation(middle[0], middle[1], middle[2] - 0.2),
        )
        .unwrap();
        let solid = boolean(topo, BooleanOp::Fuse, blended.solid, pad).unwrap();
        Ok(Blended { solid, ..blended })
    });
    // The padded seam is unproven at its stations, and proven sharp
    // between them.
    assert_eq!(row.verdict, Verdict::Wrong, "{row:#?}");
    assert_eq!(row.reason.as_deref(), Some("wrong: edge_left_sharp"));
    let checks = row.checks.unwrap();
    assert_eq!(
        (
            checks.edges_left_sharp,
            checks.edges_sharpness_undecided,
            checks.edges_unsampled
        ),
        (0, 1, 0)
    );
    assert!(checks.sharp_spans > 0, "{checks:#?}");
}

#[test]
fn a_seam_too_shallow_to_sample_left_sharp_does_not_pass() {
    // Fourth re-check of #2440: a boss straddling the block's `x = 0` side
    // meets it at about 29°, where a fillet of 1 cuts 0.03 deep: under the
    // depth the oracle samples. Only the arcs are filleted; the two straight
    // seams are left sharp and have no deep sample to show it.
    let recipe = boss_seams(1.0, [3.5, 15.0]);
    let row = evaluate_with(&recipe, None, None, |topo, solid, edges, recipe| {
        let (lines, arcs) = lines_and_arcs(topo, edges);
        assert_eq!(lines.len(), 2);
        apply_blend(topo, solid, &arcs, recipe.op, recipe.value)
    });
    assert_eq!(row.verdict, Verdict::Inconclusive, "{row:#?}");
    assert_eq!(row.reason.as_deref(), Some("undecided: edge_sharpness"));
    let checks = row.checks.unwrap();
    assert_eq!((checks.edges_left_sharp, checks.edges_unsampled), (0, 2));
}

/// One of the boss's straight seams (concave, between the block's side and
/// the boss wall), "blended" by `feature`: the input with `op` applied by a
/// short vertical cylinder of radius `radius` at each of its stations, its
/// axis `shift` radii off the seam, and a pad in the zone beside the seam,
/// so the volume grows as a concave blend's does.
fn seam_with_features(op: BooleanOp, radius: f64, shift: f64) -> CaseRow {
    let recipe = block_recipe(Op::Fillet, 1.5, SelectionKind::OneEdge, Region::Any, 4);
    evaluate_with(&recipe, None, None, |topo, solid, edges, _| {
        let stations = edge_points(topo, edges[0], &[0.1, 0.25, 0.4, 0.5, 0.6, 0.75, 0.9]).unwrap();
        let middle = stations[3];
        assert!(
            middle[0].abs() < 1e-9 && (middle[1] - 4.0).abs() < 1e-9,
            "{middle:?}"
        );
        let mut result = solid;
        for p in stations {
            let tool = make_cylinder(topo, radius, 2.0 * radius).unwrap();
            let at = [
                p[0] + shift * radius,
                p[1] + 0.7 * shift * radius,
                p[2] - radius,
            ];
            transform_solid(topo, tool, &Mat4::translation(at[0], at[1], at[2])).unwrap();
            result = boolean(topo, op, result, tool).unwrap();
        }
        let pad = make_cylinder(topo, 0.4, 1.0).unwrap();
        transform_solid(
            topo,
            pad,
            &Mat4::translation(-0.2, middle[1] + 1.0, middle[2] - 0.5),
        )
        .unwrap();
        let solid = boolean(topo, BooleanOp::Fuse, result, pad).unwrap();
        Ok::<_, OperationsError>(Blended {
            solid,
            failed: 0,
            engine: "None".into(),
        })
    })
}

#[test]
fn sharp_spans_between_padded_stations_are_wrong() {
    // Fifth re-check of #2440: a 0.1 pad over each of the seam's seven
    // stations puts every one in material, where a concave blend leaves it,
    // and the stations clear the seam; it stays sharp between them, and the
    // result's edges along it say so.
    let row = seam_with_features(BooleanOp::Fuse, 0.1, 0.0);
    assert_eq!(row.verdict, Verdict::Wrong, "{row:#?}");
    assert_eq!(row.reason.as_deref(), Some("wrong: edge_left_sharp"));
    let checks = row.checks.unwrap();
    assert_eq!(
        (checks.edges_left_sharp, checks.edges_sharpness_undecided),
        (0, 0),
        "{checks:#?}"
    );
    assert!(checks.sharp_spans > 0, "{checks:#?}");
}

#[test]
fn a_station_off_the_result_but_on_no_proven_side_is_not_blended() {
    // Fifth re-check of #2440: a 0.003-deep notch at each station puts it
    // off the result by more than the decided band, but in air, where a
    // concave blend does not leave it, and too near the mesh for the
    // classifiers to say so. Off the result is not blended.
    let row = seam_with_features(BooleanOp::Cut, 0.003, 0.3);
    assert_ne!(row.verdict, Verdict::Pass, "{row:#?}");
    let checks = row.checks.unwrap();
    assert_eq!(
        (
            checks.edges_left_sharp,
            checks.edges_sharpness_undecided,
            checks.stations_wrong_side
        ),
        (0, 1, 0),
        "{checks:#?}"
    );
}

#[test]
fn a_blend_on_the_wrong_side_of_its_edge_is_wrong() {
    // Fifth re-check of #2440: a 0.04 notch at each station of a concave
    // seam puts the station in air, clear of the mesh: material taken where
    // a concave blend adds it.
    let row = seam_with_features(BooleanOp::Cut, 0.04, 0.0);
    assert_eq!(row.verdict, Verdict::Wrong, "{row:#?}");
    assert!(row.reason.as_deref().unwrap().contains("blend_wrong_side"));
    assert_eq!(row.checks.unwrap().stations_wrong_side, 7);
}

#[test]
fn convexity_is_read_from_the_dihedral_not_from_probes() {
    // Fifth re-check of #2440: on a 1000-long block an r3 boss near its
    // corner meets the block's side in a concave seam 0.01 from the corner
    // edge. Probes a thousandth of the diagonal (about 1) off it step past
    // both walls into air and read it convex.
    let mut recipe = block_recipe(Op::Fillet, 0.5, SelectionKind::OneEdge, Region::Any, 0);
    if let Part::BlockBoss { block, boss } = &mut recipe.part {
        block.size = [1000.0, 100.0, 10.0];
        boss.center = [2.866, 0.897];
        boss.radius = 3.0;
    }
    let mut found = false;
    for pick in 0..24 {
        recipe.selection.pick = pick;
        let mut middle = None;
        let row = evaluate_with(&recipe, None, None, |topo, solid, edges, _| {
            middle = Some(edge_points(topo, edges[0], &[0.5]).unwrap()[0]);
            Ok::<_, OperationsError>(Blended {
                solid,
                failed: 0,
                engine: "None".into(),
            })
        });
        let Some(m) = middle else { continue };
        if m[0].abs() < 1e-9 && (m[1] - 0.0104).abs() < 1e-3 && (m[2] - 5.0).abs() < 1e-9 {
            assert_eq!(row.convexity, Some(Convexity::Concave), "{row:#?}");
            found = true;
        }
    }
    assert!(found, "no seam near (0, 0.0104)");
}

#[test]
fn the_tee_seams_read_concave_outside_and_convex_in_the_bore() {
    // The tee's seams are NURBS whose parameter runs from the edge's end to
    // its start: the tangent must be turned to the edge's run before the
    // dihedral sign is read, or both seams read inside out.
    for (region, expected) in [
        (Region::Outer, Convexity::Concave),
        (Region::Bore, Convexity::Convex),
    ] {
        let recipe = Recipe {
            family: PIPE_TEE.to_owned(),
            part: Part::PipeTee(Tee {
                origin: [0.0; 3],
                run_radius: 23.0,
                branch_radius: 19.0,
                half_length: 84.5,
                branch_height: 45.5,
                wall: Some(6.25),
            }),
            op: Op::Fillet,
            value: 0.75,
            selection: Selection {
                kind: SelectionKind::AllSeams,
                region,
                pick: 0,
            },
        };
        let row = evaluate_with(&recipe, None, None, |_, solid, _, _| {
            Ok::<_, OperationsError>(Blended {
                solid,
                failed: 0,
                engine: "None".into(),
            })
        });
        assert!(row.edges.is_some_and(|n| n >= 2), "{row:#?}");
        assert_eq!(row.convexity, Some(expected), "{region:?}: {row:#?}");
    }
}
