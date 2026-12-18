//! The oracle's own qualification: it passes identical bodies, flags bodies
//! that differ by a small blend or a small resize, and a handful of
//! generated cases run end to end in-process (the PR-time smoke).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::time::Instant;

use remus_edit_qualify::build::{Body, apply_blend, build_twin, construct, step_round_trip};
use remus_edit_qualify::ledger::{Baseline, SeedRange, aggregate, gate};
use remus_edit_qualify::oracle::{
    Allowances, CaseRow, MESH_DEFLECTION_REL, Verdict, adjacency_signature, compare_solids,
    evaluate,
};
use remus_edit_qualify::recipe::{
    BLOCK_BOSS, BLOCK_BOSS_STEP, Block, BlockFace, Boss, Edit, Feature, Params, Recipe, Target,
    generate, generate_in,
};
use remus_topology::Topology;

fn recipe(edit: Edit, features: Vec<Feature>) -> Recipe {
    Recipe {
        family: BLOCK_BOSS.to_owned(),
        block: Block {
            min: [0.0, 0.0],
            size: [40.0, 30.0, 12.0],
        },
        boss: Boss {
            center: [0.0, 0.0],
            radius: 8.0,
            height: 20.0,
        },
        history: false,
        features,
        edit,
    }
}

fn params() -> Params {
    Params::from_recipe(&recipe(Edit::BossRadius { value: 7.0 }, Vec::new()))
}

#[test]
fn identical_constructions_pass() {
    let p = params();
    let mut a = Topology::new();
    let mut b = Topology::new();
    let sa = construct(&mut a, &p).unwrap();
    let sb = construct(&mut b, &p).unwrap();
    let (verdict, reason, comparison) = compare_solids(
        &a,
        sa,
        &b,
        sb,
        p.diagonal() * MESH_DEFLECTION_REL,
        1,
        &Allowances::default(),
    );
    assert_eq!(verdict, Verdict::Pass, "{reason:?} {comparison:?}");
    assert!(comparison.probes > 100, "{comparison:?}");
    assert_eq!(comparison.probe_mismatch, 0);
}

#[test]
fn a_slightly_larger_boss_is_wrong() {
    let p = params();
    let mut grown = p;
    grown.r += 0.25;
    let mut a = Topology::new();
    let mut b = Topology::new();
    let sa = construct(&mut a, &grown).unwrap();
    let sb = construct(&mut b, &p).unwrap();
    let (verdict, reason, _) = compare_solids(
        &a,
        sa,
        &b,
        sb,
        p.diagonal() * MESH_DEFLECTION_REL,
        2,
        &Allowances::default(),
    );
    assert_eq!(verdict, Verdict::Wrong, "{reason:?}");
}

/// A missing R1 round on one top edge changes the volume by about 1e-4 of
/// the part: the oracle must see it.
#[test]
fn a_missing_small_round_is_wrong() {
    let p = params();
    let mut a = Topology::new();
    let mut b = Topology::new();
    let sharp = construct(&mut a, &p).unwrap();
    let rounded = build_twin(&mut b, &p, &[(Target::TopEdgeXMax, 1.0, true)]).unwrap();
    let (verdict, reason, comparison) = compare_solids(
        &a,
        sharp,
        &b,
        rounded,
        p.diagonal() * MESH_DEFLECTION_REL,
        3,
        &Allowances::default(),
    );
    assert_eq!(verdict, Verdict::Wrong, "{reason:?} {comparison:?}");
    // And the round itself compares equal to its own twin.
    let mut c = Topology::new();
    let base = construct(&mut c, &p).unwrap();
    let again = apply_blend(&mut c, base, &p, Target::TopEdgeXMax, 1.0, true).unwrap();
    let (verdict, reason, _) = compare_solids(
        &c,
        again,
        &b,
        rounded,
        p.diagonal() * MESH_DEFLECTION_REL,
        4,
        &Allowances::default(),
    );
    assert_eq!(verdict, Verdict::Pass, "{reason:?}");
}

/// The reported layout behind the program: the block's front face offset
/// off the boss axis, then the boss resized. Kernel main builds it.
#[test]
fn the_off_axis_side_resize_passes() {
    let mut case = recipe(
        Edit::BossRadius { value: 6.0 },
        vec![Feature::Offset {
            face: BlockFace::YMin,
            distance: 3.0,
        }],
    );
    case.history = true;
    let row = evaluate(&case, None, None);
    assert_eq!(row.verdict, Verdict::Pass, "{row:?}");
    assert!(row.edit_ms.is_some());
}

/// A detached boss is impossible: the edit's refusal is a limit, never a gap.
#[test]
fn a_boss_shrunk_off_the_block_is_impossible() {
    let mut case = recipe(Edit::BossRadius { value: 7.0 }, Vec::new());
    // Axis 6 outside the block's x_min face: r7 crosses it, r5 does not.
    case.boss.center = [-6.0, 10.0];
    case.edit = Edit::BossRadius { value: 5.0 };
    let row = evaluate(&case, None, None);
    assert_eq!(row.verdict, Verdict::Limit, "{row:?}");
    assert_eq!(row.twin_reason.as_deref(), Some("boss_detached"));
}

/// PR-time smoke: a few generated cases end to end, rows serialize, the
/// ledger and gate accept them.
#[test]
fn generated_cases_run_end_to_end() {
    let started = Instant::now();
    let mut rows: Vec<CaseRow> = Vec::new();
    for (seed, case) in [(0, 0), (1, 2), (4, 5)] {
        let row = evaluate(&generate(seed, case), Some(seed), Some(case));
        let json = serde_json::to_string(&row).unwrap();
        let back: CaseRow = serde_json::from_str(&json).unwrap();
        assert_eq!(back.verdict, row.verdict);
        assert_ne!(row.verdict, Verdict::Wrong, "{row:?}");
        rows.push(row);
    }
    let ledger = aggregate(&rows, BLOCK_BOSS, SeedRange { start: 0, end: 3 }, 1, 0.0);
    assert_eq!(ledger.cases, 3);
    let baseline = Baseline::from_ledger(&ledger);
    assert!(gate(&ledger, &baseline).failures.is_empty());
    assert!(started.elapsed().as_secs() < 60, "{:?}", started.elapsed());
}

/// The STEP round trip alone is no difference the oracle reports: the part
/// read back from STEP passes against the part as built, so a
/// `block-boss-step` verdict speaks of the edit on an imported body. A few
/// generated cases of the family run end to end.
#[test]
fn the_step_round_trip_alone_passes_and_its_cases_run() {
    let p = params();
    let mut native = Topology::new();
    let solid = construct(&mut native, &p).unwrap();
    let mut imported = Topology::new();
    let built = construct(&mut imported, &p).unwrap();
    let mut body = Body {
        solid: built,
        params: p,
    };
    step_round_trip(&mut imported, &mut body).unwrap();
    let (verdict, reason, comparison) = compare_solids(
        &imported,
        body.solid,
        &native,
        solid,
        p.diagonal() * MESH_DEFLECTION_REL,
        1,
        &Allowances::default(),
    );
    assert_eq!(verdict, Verdict::Pass, "{reason:?} {comparison:?}");

    for (seed, case) in [(0, 0), (1, 2), (4, 5)] {
        let recipe = generate_in(BLOCK_BOSS_STEP, seed, case).unwrap();
        let row = evaluate(&recipe, Some(seed), Some(case));
        assert_eq!(row.family, BLOCK_BOSS_STEP);
        assert_ne!(row.verdict, Verdict::Wrong, "{row:?}");
        assert_ne!(
            row.step_op.as_deref(),
            Some("step-round-trip"),
            "the part did not go through STEP: {row:?}"
        );
    }
}

/// The narrowest sliver the generator can open: a block corner just
/// outside a boss circle on the 1/4 grid is at least about 1/(8r) ≈ 1.1e-3
/// beyond it (r ≤ 28). Review finding: such a sliver, missing from a body,
/// changes the volume by about 1e-9 and is missed by sparse probes, so it
/// used to pass. The exact surface-distance check sees it either way round.
#[test]
fn a_missing_corner_sliver_at_the_generator_floor_is_wrong() {
    use remus_math::mat::Mat4;
    use remus_operations::boolean::{BooleanOp, boolean};
    use remus_operations::primitives::make_box;
    use remus_operations::transform::transform_solid;

    const SLIVER: f64 = 1.1e-3;
    let build = |topo: &mut Topology, notch: bool| {
        let block = make_box(topo, 30.0, 30.0, 10.0).unwrap();
        if !notch {
            return block;
        }
        let tool = make_box(topo, 1.0 + SLIVER, 1.0 + SLIVER, 12.0).unwrap();
        transform_solid(
            topo,
            tool,
            &Mat4::translation(30.0 - SLIVER, 30.0 - SLIVER, -1.0),
        )
        .unwrap();
        boolean(topo, BooleanOp::Cut, block, tool).unwrap()
    };
    let mut whole = Topology::new();
    let mut notched = Topology::new();
    let a = build(&mut whole, false);
    let b = build(&mut notched, true);
    let deflection = 30.0_f64.hypot(30.0).hypot(10.0) * MESH_DEFLECTION_REL;
    for (edit_topo, edit, twin_topo, twin) in [(&notched, b, &whole, a), (&whole, a, &notched, b)] {
        let (verdict, reason, comparison) = compare_solids(
            edit_topo,
            edit,
            twin_topo,
            twin,
            deflection,
            5,
            &Allowances::default(),
        );
        assert_eq!(verdict, Verdict::Wrong, "{reason:?} {comparison:?}");
        assert!(
            reason.as_deref().is_some_and(|r| r.contains("surface")),
            "{reason:?}"
        );
        // The volume alone is within the old 1e-7 agreement band.
        assert!(comparison.volume_rel_diff.unwrap() < 1e-7, "{comparison:?}");
    }
}

/// Review finding: a block moved down to 0.2 thick is a valid box, not an
/// impossible one; the twin builds it and the edit passes.
#[test]
fn a_thin_but_valid_block_is_not_impossible() {
    let case = Recipe {
        family: BLOCK_BOSS.to_owned(),
        block: Block {
            min: [0.0, 0.0],
            size: [30.0, 30.0, 10.0],
        },
        boss: Boss {
            center: [12.0, 12.0],
            radius: 6.0,
            height: 10.0,
        },
        history: false,
        features: Vec::new(),
        edit: Edit::MoveFace {
            face: BlockFace::ZMax,
            distance: -9.8,
        },
    };
    let row = evaluate(&case, None, None);
    assert_ne!(row.verdict, Verdict::Wrong, "{row:?}");
    assert_eq!(row.verdict, Verdict::Pass, "{row:?}");
}

/// Review round 2: one loose entity tolerance must not widen the surface
/// band for the whole body. The 1.1e-3 corner notch with a single vertex
/// loosened to 0.01 used to read as agreeing surfaces, and the volume
/// allowance then passed it.
#[test]
fn a_loose_vertex_tolerance_cannot_hide_a_sliver() {
    use remus_math::mat::Mat4;
    use remus_operations::boolean::{BooleanOp, boolean};
    use remus_operations::primitives::make_box;
    use remus_operations::transform::transform_solid;
    use remus_topology::explorer::solid_vertices;

    const SLIVER: f64 = 1.1e-3;
    let mut whole = Topology::new();
    let a = make_box(&mut whole, 30.0, 30.0, 10.0).unwrap();
    let mut notched = Topology::new();
    let block = make_box(&mut notched, 30.0, 30.0, 10.0).unwrap();
    let tool = make_box(&mut notched, 1.0 + SLIVER, 1.0 + SLIVER, 12.0).unwrap();
    transform_solid(
        &mut notched,
        tool,
        &Mat4::translation(30.0 - SLIVER, 30.0 - SLIVER, -1.0),
    )
    .unwrap();
    let b = boolean(&mut notched, BooleanOp::Cut, block, tool).unwrap();
    // A vertex far from the notch.
    let far = solid_vertices(&notched, b)
        .unwrap()
        .into_iter()
        .find(|&v| {
            let p = notched.vertex(v).unwrap().point().0;
            p[0] < 1.0 && p[1] < 1.0
        })
        .unwrap();
    notched
        .vertex_mut(far)
        .unwrap()
        .set_tolerance(0.01)
        .unwrap();
    let deflection = 30.0_f64.hypot(30.0).hypot(10.0) * MESH_DEFLECTION_REL;
    for (edit_topo, edit, twin_topo, twin) in [(&notched, b, &whole, a), (&whole, a, &notched, b)] {
        let (verdict, reason, comparison) = compare_solids(
            edit_topo,
            edit,
            twin_topo,
            twin,
            deflection,
            6,
            &Allowances::default(),
        );
        assert_ne!(verdict, Verdict::Pass, "{reason:?} {comparison:?}");
        assert!(
            matches!(verdict, Verdict::Inconclusive | Verdict::Wrong),
            "{verdict:?} {reason:?}"
        );
    }
}

/// Review round 2 (from the kernel-fix branch): seed 549, rung 1 moves
/// `y_min` inward until the block corner sits 0.004 outside the boss circle.
/// The twin gains a 0.008-wide piece of `y_min` face whose corners all lie
/// on the edited body, so vertex and mesh samples read zero; only points
/// inside its edges are off. The edit must not pass: on kernel main it is
/// `wrong`, and with the kernel fix it refuses as a limit.
#[test]
fn a_sliver_face_with_every_corner_on_the_other_body_is_not_passed() {
    let row = evaluate(&generate(549, 1), Some(549), Some(1));
    assert_ne!(row.verdict, Verdict::Pass, "{row:?}");
    if row.verdict == Verdict::Wrong {
        let comparison = row.comparison.as_ref().unwrap();
        assert!(
            comparison.surface_gap_twin.unwrap() > 1e-3,
            "{comparison:?}"
        );
    }
}

/// A block corner hidden in the boss wall that comes out of it rearranges
/// the faces with unchanged counts: moving the block's `x_min` face in by
/// 4.5 trades the wall's seam on `y_max` for a second seam on `x_min`, and
/// the corner edge it covered for one it uncovers (seed 797, rung 1). The
/// kernel's typed limit is correct; counts alone read it as mislabelled.
#[test]
fn a_hidden_corner_coming_out_of_the_wall_changes_the_twin_topology() {
    let recipe = generate(797, 1);
    assert_eq!(
        recipe.edit,
        Edit::MoveFace {
            face: BlockFace::XMin,
            distance: -4.5
        }
    );
    let row = evaluate(&recipe, Some(797), Some(1));
    assert_eq!(row.verdict, Verdict::Limit, "{row:?}");
    assert_eq!(
        row.reason.as_deref(),
        Some("twin_topology_changes"),
        "{row:?}"
    );
    assert_eq!(row.topology_change, Some(true), "{row:?}");

    // The counts are equal across the step; only the adjacency differs.
    let counts = |upto: usize| {
        let mut topo = Topology::new();
        let (params, blends) = recipe.twin_state(upto);
        let solid = build_twin(&mut topo, &params, &blends).unwrap();
        (
            remus_topology::explorer::solid_entity_counts(&topo, solid).unwrap(),
            adjacency_signature(&topo, solid).unwrap(),
        )
    };
    let (before, after) = (counts(0), counts(1));
    assert_eq!(before.0, after.0);
    assert_ne!(before.1, after.1);
}

/// The signature does not see placement: the same part moved off the
/// origin, or built with other dimensions of the same topology, reads the
/// same.
#[test]
fn the_adjacency_signature_ignores_dimensions() {
    let signature = |recipe: &Recipe| {
        let mut topo = Topology::new();
        let (params, blends) = recipe.twin_state(0);
        let solid = build_twin(&mut topo, &params, &blends).unwrap();
        adjacency_signature(&topo, solid).unwrap()
    };
    let base = recipe(Edit::BossRadius { value: 7.0 }, Vec::new());
    let mut moved = base.clone();
    moved.block.min = [5.0, -3.0];
    moved.boss.center = [5.0, -3.0];
    let mut wider = base.clone();
    wider.block.size = [44.0, 31.0, 12.0];
    wider.boss.radius = 8.5;
    assert_eq!(signature(&base), signature(&moved));
    assert_eq!(signature(&base), signature(&wider));
}

/// A rectangular plate extruded with a triangular and a pentagonal hole
/// against one with two square holes (review of #2069): both are 14 faces,
/// 36 edges and 24 vertices, every side face a four-sided plane, and the
/// caps differ only in their loops (4, 3, 5 against 4, 4, 4). The signature
/// tells them apart.
#[test]
fn the_adjacency_signature_reads_loop_sizes() {
    use remus_math::vec::{Point3, Vec3};
    use remus_operations::extrude::extrude;
    use remus_topology::builder::{make_planar_face, make_polygon_wire};

    fn plate(holes: &[Vec<[f64; 2]>]) -> (Topology, remus_topology::solid::SolidId) {
        let mut topo = Topology::new();
        let corners = [[0.0, 0.0], [20.0, 0.0], [20.0, 10.0], [0.0, 10.0]];
        let points = |loop_: &[[f64; 2]]| -> Vec<Point3> {
            loop_.iter().map(|&[x, y]| Point3::new(x, y, 0.0)).collect()
        };
        let face = make_planar_face(&mut topo, &points(&corners), 1e-7).unwrap();
        let mut inner = Vec::new();
        for hole in holes {
            // Holes run clockwise.
            let reversed: Vec<_> = hole.iter().rev().copied().collect();
            inner.push(make_polygon_wire(&mut topo, &points(&reversed), 1e-7).unwrap());
        }
        let outer = topo.face(face).unwrap().outer_wire();
        topo.set_face_boundary_wires(face, outer, inner).unwrap();
        let solid = extrude(&mut topo, face, Vec3::new(0.0, 0.0, 1.0), 3.0).unwrap();
        (topo, solid)
    }
    let odd = plate(&[
        vec![[2.0, 2.0], [6.0, 2.0], [4.0, 6.0]],
        vec![
            [12.0, 2.0],
            [15.0, 2.0],
            [16.0, 5.0],
            [13.5, 7.0],
            [11.0, 5.0],
        ],
    ]);
    let even = plate(&[
        vec![[2.0, 2.0], [6.0, 2.0], [6.0, 6.0], [2.0, 6.0]],
        vec![[12.0, 2.0], [16.0, 2.0], [16.0, 6.0], [12.0, 6.0]],
    ]);
    let counts = |(topo, solid): &(Topology, remus_topology::solid::SolidId)| {
        remus_topology::explorer::solid_entity_counts(topo, *solid).unwrap()
    };
    assert_eq!(counts(&odd), (14, 36, 24));
    assert_eq!(counts(&even), (14, 36, 24));
    assert_ne!(
        adjacency_signature(&odd.0, odd.1).unwrap(),
        adjacency_signature(&even.0, even.1).unwrap()
    );
}
