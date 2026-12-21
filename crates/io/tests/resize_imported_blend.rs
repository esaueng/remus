//! Blend and chamfer resizes on solids read back from STEP with no history
//! (imported feature editing, phase 5).
//!
//! - Equal-distance chamfers (a block's straight edge, a hole's rim) resize
//!   through their blend group: removed to sharp and chamfered again at the
//!   new distance, exactly.
//! - The run-out bands of a pipe tee's outer seam, which only a bound reads
//!   (`blend_face`), resize by delete plus rebuild: both bands deleted to
//!   the sharp seam and the seam filleted again. The existing R10 fixture
//!   (`data/pipe-tee-10-mm-fillet.step`, approximate tier) goes to R8 and
//!   R12, and a tee filleted fresh at R4 and round-tripped (recognized
//!   tier) to R3 and R6, each against the tee filleted fresh at that radius.
//! - Wrong witnesses, malformed and oversized radii, and a NURBS round the
//!   reader refuses (the hammer holder's R8 rounds, not tangent) refuse,
//!   with the arena unchanged.

#![allow(
    clippy::expect_used,
    clippy::panic,
    clippy::print_stdout,
    clippy::unwrap_used
)]

use remus_check::validate::{ValidateOptions, validate_solid};
use remus_io::step::reader::read_step;
use remus_io::step::writer::write_step;
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::blend_face::{BlendFaceRefusalReason, BlendFaceTier, recognize_blend_faces};
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::query::filter_filletable_edges;
use remus_operations::resize_blend::{
    ResizeBlendError, ResizeBlendQuality, resize_blend, resize_blend_with_quality,
};
use remus_operations::tessellate::{tessellate_solid_with_tolerance, welded_mesh_quality};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_entity_counts, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

const DEFLECTION: f64 = 0.01;
/// Relative volume difference a resize may have from its fresh twin.
const VOLUME_TOLERANCE: f64 = 1e-6;
/// The tee's outer radius.
const OUTER: f64 = 15.0;

fn volume(topo: &Topology, solid: SolidId) -> f64 {
    solid_volume(topo, solid, DEFLECTION).unwrap()
}

/// Strict validation and a closed manifold mesh.
fn assert_sound(topo: &Topology, solid: SolidId, what: &str) {
    let report = validate_solid(topo, solid, &ValidateOptions::default()).unwrap();
    assert!(report.is_valid(), "{what}: {:?}", report.issues);
    let mesh = tessellate_solid_with_tolerance(topo, solid, 0.05, 0.1).unwrap();
    let quality = welded_mesh_quality(&mesh);
    assert!(
        quality.is_watertight(),
        "{what}: {} boundary and {} non-manifold edges",
        quality.boundary_edges,
        quality.non_manifold_edges
    );
}

fn assert_matches_twin(topo: &Topology, solid: SolidId, twin: f64, what: &str) {
    assert_sound(topo, solid, what);
    let got = volume(topo, solid);
    let rel = (got - twin).abs() / twin.abs();
    println!("{what}: volume {got:.6}, twin {twin:.6}, rel {rel:.1e}");
    assert!(
        rel < VOLUME_TOLERANCE,
        "{what}: volume {got} against {twin} (rel {rel:.1e})"
    );
}

/// `solid` written to STEP and read back with no history.
fn round_trip(topo: &Topology, solid: SolidId) -> (Topology, SolidId) {
    let text = write_step(topo, &[solid]).unwrap();
    let mut reread = Topology::new();
    let solids = read_step(&text, &mut reread).unwrap();
    assert_eq!(solids.len(), 1);
    (reread, solids[0])
}

/// Everything a refusal must leave as it was.
fn arena_state(topo: &Topology, solid: SolidId) -> (usize, (usize, usize, usize), u64) {
    (
        topo.allocated_slot_count(),
        solid_entity_counts(topo, solid).unwrap(),
        volume(topo, solid).to_bits(),
    )
}

// ── Chamfers ────────────────────────────────────────────────────────────

fn block(topo: &mut Topology) -> SolidId {
    make_box(topo, 100.0, 60.0, 20.0).unwrap()
}

fn holed_block(topo: &mut Topology) -> SolidId {
    let b = block(topo);
    let c = make_cylinder(topo, 5.0, 22.0).unwrap();
    transform_solid(topo, c, &Mat4::translation(30.0, 30.0, -1.0)).unwrap();
    boolean(topo, BooleanOp::Cut, b, c).unwrap()
}

fn edges_where(
    topo: &Topology,
    solid: SolidId,
    keep: impl Fn(Point3, Point3) -> bool,
) -> Vec<EdgeId> {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&e| {
            let edge = topo.edge(e).unwrap();
            let a = topo.vertex(edge.start()).unwrap().point();
            let b = topo.vertex(edge.end()).unwrap().point();
            keep(a, b)
        })
        .collect()
}

/// The block's top front edge chamfered at `d`.
fn chamfered_edge(topo: &mut Topology, d: f64) -> SolidId {
    let b = block(topo);
    let edges = edges_where(topo, b, |a, c| {
        [a, c]
            .iter()
            .all(|p| p.y().abs() < 1e-9 && (p.z() - 20.0).abs() < 1e-9)
    });
    assert_eq!(edges.len(), 1);
    remus_operations::chamfer::chamfer(topo, b, &edges, d).unwrap()
}

/// The hole's top rim chamfered at `d`.
fn chamfered_rim(topo: &mut Topology, d: f64) -> SolidId {
    let b = holed_block(topo);
    let edges: Vec<EdgeId> = solid_edges(topo, b)
        .unwrap()
        .into_iter()
        .filter(|&e| {
            matches!(topo.edge(e).unwrap().curve(),
                EdgeCurve::Circle(c) if (c.center().z() - 20.0).abs() < 1e-9)
        })
        .collect();
    assert!(!edges.is_empty());
    remus_operations::blend_ops::chamfer_v2(topo, b, &edges, d, d)
        .unwrap()
        .solid
}

/// The chamfer stripe: the one planar face leaning at 45° (a straight
/// chamfer) or the one cone (a rim chamfer).
fn chamfer_face(topo: &Topology, solid: SolidId) -> FaceId {
    let faces: Vec<FaceId> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&f| match topo.face(f).unwrap().surface() {
            FaceSurface::Cone(_) => true,
            FaceSurface::Plane { normal, .. } => normal.y().abs() > 0.5 && normal.z().abs() > 0.5,
            _ => false,
        })
        .collect();
    assert_eq!(faces.len(), 1, "one chamfer stripe");
    faces[0]
}

fn chamfer_resize(build: fn(&mut Topology, f64) -> SolidId, d: f64, d_new: f64, what: &str) {
    let mut native = Topology::new();
    let part = build(&mut native, d);
    let (mut topo, solid) = round_trip(&native, part);
    let face = chamfer_face(&topo, solid);
    let qualified = resize_blend_with_quality(&mut topo, solid, face, d, d_new)
        .unwrap_or_else(|e| panic!("{what}: {e}"));
    assert_eq!(qualified.quality, ResizeBlendQuality::Exact, "{what}");
    let mut fresh = Topology::new();
    let twin_solid = build(&mut fresh, d_new);
    let twin = volume(&fresh, twin_solid);
    assert_matches_twin(&topo, qualified.result.solid, twin, what);
}

#[test]
fn a_straight_edge_chamfer_resizes_to_its_fresh_twin() {
    chamfer_resize(chamfered_edge, 2.0, 3.0, "straight chamfer 2 -> 3");
    chamfer_resize(chamfered_edge, 3.0, 1.5, "straight chamfer 3 -> 1.5");
}

#[test]
fn a_hole_rim_chamfer_resizes_to_its_fresh_twin() {
    chamfer_resize(chamfered_rim, 1.0, 1.5, "rim chamfer 1 -> 1.5");
}

#[test]
fn a_chamfer_with_a_wrong_witness_refuses_unchanged() {
    let mut native = Topology::new();
    let part = chamfered_edge(&mut native, 2.0);
    let (mut topo, solid) = round_trip(&native, part);
    let face = chamfer_face(&topo, solid);
    let before = arena_state(&topo, solid);
    let error = resize_blend(&mut topo, solid, face, 2.5, 3.0).unwrap_err();
    assert!(
        matches!(
            error,
            OperationsError::ResizeBlend(ResizeBlendError::RadiusMismatch { .. })
        ),
        "{error}"
    );
    assert_eq!(arena_state(&topo, solid), before);
}

// ── Pipe-tee run-out bands ──────────────────────────────────────────────

/// The sharp tee filleted along its outer seam at `r`.
fn fresh_tee(topo: &mut Topology, r: f64) -> SolidId {
    let solid = read_step(include_str!("data/pipe-tee.step"), topo).unwrap()[0];
    let edges: Vec<EdgeId> = solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            matches!(topo.edge(edge).unwrap().curve(),
                EdgeCurve::Ellipse(ellipse) if (ellipse.semi_minor() - OUTER).abs() < 1e-9)
        })
        .collect();
    let edges = filter_filletable_edges(topo, solid, &edges).unwrap();
    fillet_cascade(topo, solid, &edges, r).unwrap().solid
}

fn tee_twin_volume(r: f64) -> f64 {
    let mut topo = Topology::new();
    let solid = fresh_tee(&mut topo, r);
    volume(&topo, solid)
}

fn r10_fixture() -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let solids = read_step(include_str!("data/pipe-tee-10-mm-fillet.step"), &mut topo).unwrap();
    (topo, solids[0])
}

fn round_tripped_tee(r: f64) -> (Topology, SolidId) {
    let mut native = Topology::new();
    let solid = fresh_tee(&mut native, r);
    round_trip(&native, solid)
}

/// The tee's NURBS faces: its two run-out bands.
fn bands(topo: &Topology, solid: SolidId) -> Vec<FaceId> {
    let bands: Vec<FaceId> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Nurbs(_)))
        .collect();
    assert_eq!(bands.len(), 2, "the two run-out bands");
    bands
}

fn tee_resize(
    (mut topo, solid): (Topology, SolidId),
    r: f64,
    r_new: f64,
    tier: BlendFaceTier,
    what: &str,
) {
    let seams = bands(&topo, solid);
    let qualified = resize_blend_with_quality(&mut topo, solid, seams[0], r, r_new)
        .unwrap_or_else(|e| panic!("{what}: {e}"));
    let ResizeBlendQuality::Approximate {
        measured_radius,
        max_deviation,
        tier: got_tier,
        sources,
    } = &qualified.quality
    else {
        panic!("{what}: {:?}", qualified.quality);
    };
    println!("{what}: measured R{measured_radius:.6}, bound {max_deviation:.4}, {got_tier:?}");
    assert_eq!(*got_tier, tier, "{what}");
    assert!((measured_radius - r).abs() <= *max_deviation, "{what}");
    let mut replaced = sources.clone();
    replaced.sort_by_key(|f| f.index());
    assert_eq!(replaced, seams, "{what}: both bands replaced");
    // Every replaced band is recorded deleted, every new face accounted for.
    let evolution = &qualified.result.evolution;
    for band in &seams {
        assert!(
            evolution.deleted.contains(&band.index()),
            "{what}: {evolution:?}"
        );
    }
    assert!(evolution.is_complete(), "{what}: {evolution:?}");
    assert_matches_twin(&topo, qualified.result.solid, tee_twin_volume(r_new), what);
}

#[test]
fn the_r10_fixture_resizes_to_r8_by_delete_and_rebuild() {
    tee_resize(
        r10_fixture(),
        10.0,
        8.0,
        BlendFaceTier::Approximate,
        "R10 fixture -> R8",
    );
}

#[test]
fn the_r10_fixture_resizes_to_r12_by_delete_and_rebuild() {
    tee_resize(
        r10_fixture(),
        10.0,
        12.0,
        BlendFaceTier::Approximate,
        "R10 fixture -> R12",
    );
}

#[test]
fn a_round_tripped_r4_tee_resizes_to_r3_and_r6() {
    tee_resize(
        round_tripped_tee(4.0),
        4.0,
        3.0,
        BlendFaceTier::Recognized,
        "R4 tee -> R3",
    );
    tee_resize(
        round_tripped_tee(4.0),
        4.0,
        6.0,
        BlendFaceTier::Recognized,
        "R4 tee -> R6",
    );
}

#[test]
fn a_round_tripped_r4_tee_deletes_to_sharp_at_radius_zero() {
    let (mut topo, solid) = round_tripped_tee(4.0);
    let seams = bands(&topo, solid);
    let result = resize_blend(&mut topo, solid, seams[1], 4.0, 0.0).unwrap();
    assert_matches_twin(
        &topo,
        result.solid,
        tee_twin_volume_sharp(),
        "R4 tee -> sharp",
    );
}

fn tee_twin_volume_sharp() -> f64 {
    let mut topo = Topology::new();
    let solid = read_step(include_str!("data/pipe-tee.step"), &mut topo).unwrap()[0];
    volume(&topo, solid)
}

#[test]
fn bounded_band_refusals_leave_the_arena_unchanged() {
    let (mut topo, solid) = round_tripped_tee(4.0);
    let seam = bands(&topo, solid)[0];
    let before = arena_state(&topo, solid);
    // A witness off the measured radius by more than the bound.
    let error = resize_blend(&mut topo, solid, seam, 3.0, 6.0).unwrap_err();
    assert!(
        matches!(
            error,
            OperationsError::ResizeBlend(ResizeBlendError::RadiusMismatch { .. })
        ),
        "{error}"
    );
    assert_eq!(arena_state(&topo, solid), before);
    // Malformed radii.
    for bad in [-1.0, f64::NAN, f64::INFINITY] {
        assert!(
            resize_blend(&mut topo, solid, seam, 4.0, bad).is_err(),
            "R{bad}"
        );
        assert_eq!(arena_state(&topo, solid), before, "R{bad}");
    }
    // A radius whose band runs past the run's end.
    let error = resize_blend(&mut topo, solid, seam, 4.0, 40.0).unwrap_err();
    println!("R40: {error}");
    assert_eq!(arena_state(&topo, solid), before);
}

#[test]
fn the_r10_fixture_refuses_a_wrong_witness_unchanged() {
    let (mut topo, solid) = r10_fixture();
    let seam = bands(&topo, solid)[0];
    let before = arena_state(&topo, solid);
    let error = resize_blend(&mut topo, solid, seam, 9.0, 8.0).unwrap_err();
    assert!(
        matches!(
            error,
            OperationsError::ResizeBlend(ResizeBlendError::RadiusMismatch { .. })
        ),
        "{error}"
    );
    assert_eq!(arena_state(&topo, solid), before);
}

/// The hammer holder's R8 rounds turn off their cylinders near their tips;
/// the reader refuses them, so no resize trusts them.
#[test]
fn an_unproven_nurbs_round_refuses_unchanged() {
    let mut topo = Topology::new();
    let solids = read_step(include_str!("data/shapr3d_hammer_holder.step"), &mut topo).unwrap();
    let (solid, round) = solids
        .iter()
        .find_map(|&solid| {
            recognize_blend_faces(&topo, solid)
                .unwrap()
                .into_iter()
                .find_map(|result| match result {
                    Err(refusal)
                        if matches!(refusal.reason, BlendFaceRefusalReason::NotTangent { .. }) =>
                    {
                        Some((solid, refusal.face))
                    }
                    _ => None,
                })
        })
        .expect("an R8 round refused as not tangent");
    let before = arena_state(&topo, solid);
    let error = resize_blend(&mut topo, solid, round, 8.0, 6.0).unwrap_err();
    println!("hammer holder R8 round: {error}");
    assert_eq!(arena_state(&topo, solid), before);
}

/// A chamfered top loop: one stripe resized alone splits off its chamfer
/// stage, so the other three keep their distance.
#[test]
fn one_stripe_of_a_chamfered_loop_resizes_alone() {
    let mut native = Topology::new();
    let b = block(&mut native);
    let top = edges_where(&native, b, |a, c| {
        (a.z() - 20.0).abs() < 1e-9 && (c.z() - 20.0).abs() < 1e-9
    });
    assert_eq!(top.len(), 4);
    let part = remus_operations::blend_ops::chamfer_v2(&mut native, b, &top, 2.0, 2.0)
        .unwrap()
        .solid;
    let (mut topo, solid) = round_trip(&native, part);
    // The front stripe: its plane leans toward -y.
    let front = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&f| {
            matches!(topo.face(f).unwrap().surface(),
                FaceSurface::Plane { normal, .. } if normal.y() < -0.5 && normal.z() > 0.5)
        })
        .unwrap();
    let cluster =
        remus_operations::blend_cluster::recognize_blend_cluster(&topo, solid, front).unwrap();
    let member = cluster.member_of(front).unwrap();
    let all: Vec<usize> = (0..cluster.members.len()).collect();
    let plan = remus_operations::blend_cluster::plan_reblend(
        &cluster,
        &all,
        &std::collections::BTreeMap::from([(member, 3.0)]),
    )
    .unwrap();
    let distances: Vec<Vec<f64>> = plan
        .iter()
        .map(|stages| stages.iter().map(|stage| stage.radius).collect())
        .collect();
    println!("plans: {distances:?}");
    assert!(
        distances
            .iter()
            .all(|stages| stages.contains(&2.0) && stages.contains(&3.0)),
        "{distances:?}"
    );
    let result = resize_blend(&mut topo, solid, front, 2.0, 3.0).unwrap();
    assert_sound(&topo, result.solid, "loop stripe 2 -> 3");
    let after = volume(&topo, result.solid);
    // Fresh twin: chamfer the front edge at 3.0 and the other three top
    // edges at 2.0.
    let mut twin_topo = Topology::new();
    let tb = block(&mut twin_topo);
    let front_edge = edges_where(&twin_topo, tb, |a, c| {
        (a.z() - 20.0).abs() < 1e-9
            && (c.z() - 20.0).abs() < 1e-9
            && a.y().abs() < 1e-9
            && c.y().abs() < 1e-9
    });
    assert_eq!(front_edge.len(), 1);
    let step1 = remus_operations::blend_ops::chamfer_v2(&mut twin_topo, tb, &front_edge, 3.0, 3.0)
        .unwrap()
        .solid;
    let rest_edges = edges_where(&twin_topo, step1, |a, c| {
        (a.z() - 20.0).abs() < 1e-9 && (c.z() - 20.0).abs() < 1e-9 && !(a.y() < 3.1 && c.y() < 3.1)
    });
    assert_eq!(rest_edges.len(), 3);
    let twin =
        remus_operations::blend_ops::chamfer_v2(&mut twin_topo, step1, &rest_edges, 2.0, 2.0)
            .unwrap()
            .solid;
    let expected = volume(&twin_topo, twin);
    let rel = (after - expected).abs() / expected.abs();
    println!("loop stripe 2 -> 3: got {after:.6}, twin {expected:.6}, rel {rel:.3e}");
    assert!(rel < 1e-6, "got {after}, twin {expected}, rel {rel}");
}

/// Prepared group edit supports straight-edge chamfer stripes end-to-end
/// (prepare, preview, and commit) and matches the fresh twin volume.
#[test]
fn prepared_group_edit_resizes_a_chamfer_stripe() {
    let mut native = Topology::new();
    let b = block(&mut native);
    let edge = edges_where(&native, b, |a, c| {
        (a.z() - 20.0).abs() < 1e-9
            && (c.z() - 20.0).abs() < 1e-9
            && a.y().abs() < 1e-9
            && c.y().abs() < 1e-9
    });
    let part = remus_operations::chamfer::chamfer(&mut native, b, &edge, 2.0).unwrap();
    let (mut topo, solid) = round_trip(&native, part);
    let stripe = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&f| {
            matches!(topo.face(f).unwrap().surface(),
                FaceSurface::Plane { normal, .. } if normal.y() < -0.5 && normal.z() > 0.5)
        })
        .unwrap();
    let prepared =
        remus_operations::blend_cluster::PreparedGroupEdit::prepare_band(&topo, solid, stripe, 2.0)
            .unwrap();
    let committed = prepared.commit(&mut topo, 3.0).unwrap();
    assert_sound(&topo, committed, "prepared chamfer 2 -> 3");
    let got = volume(&topo, committed);
    let mut twin_topo = Topology::new();
    let tb = block(&mut twin_topo);
    let te = edges_where(&twin_topo, tb, |a, c| {
        (a.z() - 20.0).abs() < 1e-9
            && (c.z() - 20.0).abs() < 1e-9
            && a.y().abs() < 1e-9
            && c.y().abs() < 1e-9
    });
    let twin = remus_operations::chamfer::chamfer(&mut twin_topo, tb, &te, 3.0).unwrap();
    let expected = volume(&twin_topo, twin);
    let rel = (got - expected).abs() / expected.abs();
    assert!(rel < 1e-6, "got {got}, twin {expected}, rel {rel}");
}

/// Negative and NaN target radii on an imported bounded band refuse without
/// modifying the arena (never falling into the zero-radius sharp branch).
#[test]
fn bounded_band_rejects_negative_and_nan_radii() {
    let mut topo = Topology::new();
    let solid = read_step(include_str!("data/pipe-tee-10-mm-fillet.step"), &mut topo).unwrap()[0];
    let band = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Nurbs(_)))
        .unwrap();
    let before = arena_state(&topo, solid);
    for bad in [-5.0, f64::NAN, f64::INFINITY] {
        assert!(
            resize_blend(&mut topo, solid, band, 10.0, bad).is_err(),
            "bad radius {bad} must refuse"
        );
        assert_eq!(arena_state(&topo, solid), before);
    }
}
