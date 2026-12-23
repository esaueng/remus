//! The pointed-cone topology check of strict boolean validation, and its one
//! exception: the multi-region acceptance may hold several lumps in the
//! outer shell once they are proven disjoint pieces. A result's lumps that
//! overlap, or a cavity shell in two pieces, still refuse, and the default
//! validation refuses every disconnected outer shell.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use super::*;
use crate::primitives::{make_box, make_cone};
use crate::transform::transform_solid;
use remus_check::validate::{CheckId, EntityRef};
use remus_math::mat::Mat4;
use remus_topology::explorer::solid_faces;

fn translate(topo: &mut Topology, solid: SolidId, d: [f64; 3]) {
    let m = Mat4([
        [1.0, 0.0, 0.0, d[0]],
        [0.0, 1.0, 0.0, d[1]],
        [0.0, 0.0, 1.0, d[2]],
        [0.0, 0.0, 0.0, 1.0],
    ]);
    transform_solid(topo, solid, &m).unwrap();
}

/// A pointed cone (radius `r`, height `h`) placed at `at`.
fn pointed(topo: &mut Topology, r: f64, h: f64, at: [f64; 3]) -> SolidId {
    let cone = make_cone(topo, r, 0.0, h).unwrap();
    translate(topo, cone, at);
    cone
}

/// A solid whose outer shell is the faces of `outer` and whose one cavity
/// shell is the faces of `inner`.
fn assemble(topo: &mut Topology, outer: &[SolidId], inner: &[SolidId]) -> SolidId {
    let faces = |topo: &Topology, solids: &[SolidId]| -> Vec<FaceId> {
        solids
            .iter()
            .flat_map(|&s| solid_faces(topo, s).unwrap())
            .collect()
    };
    let outer_faces = faces(topo, outer);
    let outer = topo.add_shell(Shell::new(outer_faces).unwrap());
    let inner = if inner.is_empty() {
        Vec::new()
    } else {
        let inner_faces = faces(topo, inner);
        vec![topo.add_shell(Shell::new(inner_faces).unwrap())]
    };
    topo.add_solid(Solid::new(outer, inner))
}

/// The issues the pointed-cone check refuses `solid` with.
fn refusing(
    topo: &Topology,
    solid: SolidId,
    lumps: Lumps,
) -> Vec<remus_check::validate::ValidationIssue> {
    let report = remus_check::validate::validate_solid(
        topo,
        solid,
        &remus_check::validate::ValidateOptions::default(),
    )
    .unwrap();
    refusing_issues(topo, solid, report.issues, lumps).unwrap()
}

fn disconnects(
    issue: &remus_check::validate::ValidationIssue,
    shell: remus_topology::shell::ShellId,
) -> bool {
    issue.check == CheckId::ShellConnected
        && matches!(issue.entity, EntityRef::Shell(s) if s == shell)
}

#[test]
fn disjoint_pointed_lumps_pass_only_the_multi_region_check() {
    let mut topo = Topology::new();
    let a = pointed(&mut topo, 2.0, 6.0, [0.0, 0.0, 0.0]);
    let b = pointed(&mut topo, 2.0, 6.0, [20.0, 0.0, 0.0]);
    let solid = assemble(&mut topo, &[a, b], &[]);
    let outer = topo.solid(solid).unwrap().outer_shell();
    // The default check refuses for the disconnected outer shell alone.
    let issues = refusing(&topo, solid, Lumps::One);
    assert!(
        !issues.is_empty() && issues.iter().all(|i| disconnects(i, outer)),
        "{issues:?}"
    );
    let tol = Tolerance::new();
    assert!(validate_boolean_result_with_tolerance(&topo, solid, tol).is_err());
    // Proven disjoint, the multi-region check excuses it and nothing else.
    assert!(refusing(&topo, solid, Lumps::ProvenDisjoint).is_empty());
    validate_disjoint_lumps_result(&topo, solid, tol)
        .unwrap_or_else(|e| panic!("two disjoint pointed cones refused: {e}"));
}

#[test]
fn overlapping_pointed_lumps_refuse_even_as_multi_region() {
    let mut topo = Topology::new();
    let a = pointed(&mut topo, 2.0, 6.0, [0.0, 0.0, 0.0]);
    let b = pointed(&mut topo, 2.0, 6.0, [1.0, 0.0, 0.0]);
    let solid = assemble(&mut topo, &[a, b], &[]);
    let outer = topo.solid(solid).unwrap().outer_shell();
    let issues = refusing(&topo, solid, Lumps::ProvenDisjoint);
    assert!(issues.iter().any(|i| disconnects(i, outer)), "{issues:?}");
    assert!(validate_disjoint_lumps_result(&topo, solid, Tolerance::new()).is_err());
}

#[test]
fn a_disconnected_cavity_is_never_excused() {
    // The outer shell is two disjoint lumps (a box and a far pointed cone),
    // which the multi-region check excuses; the cavity shell inside the box
    // is two pointed cones, which it must not.
    let mut topo = Topology::new();
    let bx = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let far = pointed(&mut topo, 2.0, 6.0, [40.0, 0.0, 0.0]);
    let c1 = pointed(&mut topo, 1.0, 2.0, [3.0, 3.0, 1.0]);
    let c2 = pointed(&mut topo, 1.0, 2.0, [7.0, 7.0, 1.0]);
    let solid = assemble(&mut topo, &[bx, far], &[c1, c2]);
    let data = topo.solid(solid).unwrap();
    let (outer, cavity) = (data.outer_shell(), data.inner_shells()[0]);
    let issues = refusing(&topo, solid, Lumps::ProvenDisjoint);
    assert!(!issues.iter().any(|i| disconnects(i, outer)), "{issues:?}");
    assert!(issues.iter().any(|i| disconnects(i, cavity)), "{issues:?}");
    assert!(validate_disjoint_lumps_result(&topo, solid, Tolerance::new()).is_err());
}

#[test]
fn a_cut_through_a_pointed_cone_reaches_the_lump_exception() {
    use remus_math::context::{FallbackPolicy, OperationContext};
    // As in the oblique cone integration test, the box's corner cuts
    // through the cone's point, leaving two pieces of the cone outside it,
    // one of them ending in the apex.
    let mut topo = Topology::new();
    let bx = make_box(
        &mut topo,
        3.240_340_554_230_984_4,
        4.638_066_531_016_49,
        7.944_766_350_542_426,
    )
    .unwrap();
    translate(
        &mut topo,
        bx,
        [
            -1.620_170_277_115_492_2,
            -2.319_033_265_508_245,
            -3.972_383_175_271_213,
        ],
    );
    let cone = make_cone(&mut topo, 3.418_672_542_343_812, 0.0, 18.869_970_308_156_69).unwrap();
    let (o, x, y, z) = (
        [
            -3.189_798_484_117_758_5,
            4.179_645_085_257_748,
            -5.795_732_956_064_270_5,
        ],
        [
            0.922_261_237_323_326_3,
            0.212_588_056_109_233_34,
            -0.322_863_018_214_450_4,
        ],
        [0.0, 0.835_205_385_752_826_5, 0.549_938_145_257_693_5],
        [
            0.386_567_212_953_772_3,
            -0.507_186_634_296_655_6,
            0.770_277_552_483_507_9,
        ],
    );
    let placement = Mat4([
        [x[0], y[0], z[0], o[0]],
        [x[1], y[1], z[1], o[1]],
        [x[2], y[2], z[2], o[2]],
        [0.0, 0.0, 0.0, 1.0],
    ]);
    transform_solid(&mut topo, cone, &placement).unwrap();
    let ctx = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let out = crate::boolean::boolean_with_context(
        &mut topo,
        crate::boolean::BooleanOp::Cut,
        cone,
        bx,
        &ctx,
    )
    .unwrap_or_else(|e| panic!("the exact cut is refused: {e}"));
    let solid = out.solid;
    // Two lumps in one outer shell, one reaching the apex: only the
    // multi-region acceptance can have let this result through.
    assert_eq!(face_components(&topo, solid).len(), 2);
    let outer = topo.solid(solid).unwrap().outer_shell();
    let issues = refusing(&topo, solid, Lumps::One);
    assert!(
        !issues.is_empty() && issues.iter().all(|i| disconnects(i, outer)),
        "{issues:?}"
    );
    assert!(validate_boolean_result_with_tolerance(&topo, solid, Tolerance::new()).is_err());
    assert!(refusing(&topo, solid, Lumps::ProvenDisjoint).is_empty());
    validate_disjoint_lumps_result(&topo, solid, Tolerance::new()).unwrap();
}
