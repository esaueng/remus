//! A verify-after rung that declines at its last moment leaves the live
//! arena as the certificate's refusal left it: no handle slot allocated, the
//! source unchanged, the refusal unchanged. A test-only hook forces the
//! decline at each rung's last decline point, after every check and before
//! anything is written to the live arena (the plain route's boolean rung
//! included): on the plain and journaled routes
//! of the generator's seed-2 part, and on the blend-group route of a rounded
//! corner boss, whose certificate a second hook reads as refusing (review of
//! #2053).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::cell::Cell;

use remus_math::mat::Mat4;
use remus_math::surfaces::CylindricalSurface;
use remus_topology::Topology;
use remus_topology::explorer::{solid_edges, solid_entity_counts, solid_faces, solid_vertices};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use crate::OperationsError;
use crate::verify_after::Disagreement;

thread_local! {
    static FORCE: Cell<bool> = const { Cell::new(false) };
    static REACHED: Cell<usize> = const { Cell::new(0) };
    static UNCERTIFIED: Cell<bool> = const { Cell::new(false) };
}

/// Whether the partial-wall certificate is read as refusing `unproven`
/// (so a fixture the certificate passes reaches the fallback).
pub(super) fn uncertified() -> bool {
    UNCERTIFIED.with(Cell::get)
}

/// Whether the rung skips its witness to reach its last decline point on a
/// fixture whose witness the boolean engine cannot build. Only with both
/// hooks forced, so the late decline always refuses the unverified trial.
pub(super) fn skip_witness() -> bool {
    UNCERTIFIED.with(Cell::get) && FORCE.with(Cell::get)
}

/// The hook at the rung's last decline point: counts the visit and, when
/// forced, declines.
pub(super) fn late_decline() -> Result<(), Disagreement> {
    REACHED.with(|reached| reached.set(reached.get() + 1));
    if FORCE.with(Cell::get) {
        return Err(Disagreement("forced late decline".into()));
    }
    Ok(())
}

/// Run `f` with the late decline forced (and, with `uncertified`, the
/// certificate read as refusing), returning its value and how often the
/// hook was reached.
fn forced<T>(uncertified: bool, f: impl FnOnce() -> T) -> (T, usize) {
    struct Reset;
    impl Drop for Reset {
        fn drop(&mut self) {
            FORCE.with(|force| force.set(false));
            UNCERTIFIED.with(|force| force.set(false));
        }
    }
    REACHED.with(|reached| reached.set(0));
    FORCE.with(|force| force.set(true));
    UNCERTIFIED.with(|force| force.set(uncertified));
    let reset = Reset;
    let value = f();
    drop(reset);
    (value, REACHED.with(Cell::get))
}

/// The generator's seed 2: block corner `(22, −6.5)` inside an r11.25 boss
/// shorter than the block.
fn seed_2(topo: &mut Topology) -> SolidId {
    let block = crate::primitives::make_box(topo, 55.5, 33.0, 30.0).unwrap();
    crate::transform::transform_solid(topo, block, &Mat4::translation(-33.5, -39.5, 0.0)).unwrap();
    let boss = crate::primitives::make_cylinder(topo, 11.25, 20.5).unwrap();
    crate::transform::transform_solid(topo, boss, &Mat4::translation(28.25, 0.25, 0.0)).unwrap();
    let fused = crate::compound_ops::fuse_solids(topo, &[block, boss]).unwrap();
    crate::heal::unify_faces_checked(topo, fused).unwrap();
    fused
}

/// The rounded corner boss of `tests/resize_boss_off_axis_side.rs`: a
/// block whose front face stands 10 off the axis of an r31 boss taller than
/// it, R2 on the boss's seams, its arc with the block top and the top edges
/// running into it, R1 on every other edge. Its boss resizes only through
/// its blend group, whose sharp edit is the journaled partial-wall resize.
fn rounded_part(topo: &mut Topology) -> SolidId {
    let (bottom, top, boss_top, right, back, front, radius) =
        (-12.0, 22.5, 44.0, 62.0, 46.0, -10.0_f64, 31.0_f64);
    let boss = crate::primitives::make_cylinder(topo, radius, boss_top - bottom).unwrap();
    crate::transform::transform_solid(topo, boss, &Mat4::translation(0.0, 0.0, bottom)).unwrap();
    let block = crate::primitives::make_box(topo, right, back - front, top - bottom).unwrap();
    crate::transform::transform_solid(topo, block, &Mat4::translation(0.0, front, bottom)).unwrap();
    let sharp = crate::compound_ops::fuse_solids(topo, &[boss, block]).unwrap();
    crate::heal::unify_faces_checked(topo, sharp).unwrap();
    let near = |a: f64, b: f64| (a - b).abs() < 1e-6;
    let edges_where =
        |topo: &Topology, solid: SolidId, keep: &dyn Fn([f64; 3], [f64; 3]) -> bool| {
            solid_edges(topo, solid)
                .unwrap()
                .into_iter()
                .filter(|&edge| {
                    let edge = topo.edge(edge).unwrap();
                    let a = topo.vertex(edge.start()).unwrap().point().0;
                    let b = topo.vertex(edge.end()).unwrap().point().0;
                    keep(a, b)
                })
                .collect::<Vec<_>>()
        };
    let seam_x = radius.mul_add(radius, -front * front).sqrt();
    let r2 = edges_where(topo, sharp, &|a, b| {
        let both = |f: &dyn Fn([f64; 3]) -> bool| f(a) && f(b);
        let up_to_top = a[2].max(b[2]) <= top + 1e-6;
        (up_to_top
            && (both(&|p| near(p[0], seam_x) && near(p[1], front))
                || both(&|p| near(p[0], 0.0) && near(p[1], radius))))
            || both(&|p| near(p[2], top) && near(p[0].hypot(p[1]), radius))
            || both(&|p| near(p[2], top) && near(p[1], front))
            || both(&|p| near(p[2], top) && near(p[0], 0.0))
    });
    let rounded = crate::blend_ops::fillet_cascade(topo, sharp, &r2, 2.0)
        .unwrap()
        .solid;
    let r1 = edges_where(topo, rounded, &|a, b| {
        let both = |f: &dyn Fn([f64; 3]) -> bool| f(a) && f(b);
        both(&|p| near(p[2], bottom))
            || both(&|p| near(p[2], boss_top))
            || both(&|p| near(p[0], right) && (near(p[1], front) || near(p[1], back)))
            || both(&|p| near(p[0], 0.0) && near(p[1], back))
            || both(&|p| near(p[0], right) && near(p[2], top))
            || both(&|p| near(p[1], back) && near(p[2], top))
    });
    crate::blend_ops::fillet_cascade(topo, rounded, &r1, 1.0)
        .unwrap()
        .solid
}

fn rounded_wall(topo: &Topology, solid: SolidId) -> FaceId {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| {
            matches!(topo.face(face).unwrap().surface(),
                FaceSurface::Cylinder(c) if (c.radius() - 31.0).abs() < 1e-9)
        })
        .expect("the rounded part's boss wall")
}

fn wall(topo: &Topology, solid: SolidId) -> FaceId {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| {
            matches!(topo.face(face).unwrap().surface(),
                FaceSurface::Cylinder(c) if (c.radius() - 11.25).abs() < 1e-9)
        })
        .expect("the boss wall")
}

/// Face digests, vertex position bits, F/E/V counts and handle slots.
type SourceState = (Vec<String>, Vec<[u64; 3]>, (usize, usize, usize), usize);

/// Everything a refusal must leave as it was: the source's face contents,
/// vertex positions, entity counts and the arena's handle slots.
fn state(topo: &Topology, solid: SolidId) -> SourceState {
    let faces = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .map(|face| {
            format!(
                "{:?}",
                crate::measure::face_content_digest(topo, face).unwrap()
            )
        })
        .collect();
    let vertices = solid_vertices(topo, solid)
        .unwrap()
        .into_iter()
        .map(|vertex| topo.vertex(vertex).unwrap().point().0.map(f64::to_bits))
        .collect();
    (
        faces,
        vertices,
        solid_entity_counts(topo, solid).unwrap(),
        topo.allocated_slot_count(),
    )
}

/// The partial-wall certificate's refusal for resizing seed 2's wall to
/// `radius`, read on a copy.
fn clearance_refusal(topo: &Topology, solid: SolidId, radius: f64) -> String {
    let mut copy = topo.clone();
    let face = wall(&copy, solid);
    let FaceSurface::Cylinder(cylinder) = copy.face(face).unwrap().surface().clone() else {
        unreachable!()
    };
    let replacement = CylindricalSurface::with_ref_dir(
        cylinder.origin(),
        cylinder.axis(),
        radius,
        cylinder.x_axis(),
    )
    .unwrap();
    let error = remus_offset::replace_surface_with_entity_map(
        &mut copy,
        solid,
        face,
        FaceSurface::Cylinder(replacement),
    )
    .unwrap_err();
    format!("offset: {error}")
}

fn assert_declines_cleanly(
    build: fn(&mut Topology) -> SolidId,
    find_wall: fn(&Topology, SolidId) -> FaceId,
    uncertified: bool,
    resize: impl FnOnce(&mut Topology, SolidId, FaceId) -> Result<SolidId, OperationsError>,
    expected: Option<String>,
) -> usize {
    let mut topo = Topology::new();
    let solid = build(&mut topo);
    let face = find_wall(&topo, solid);
    let before = state(&topo, solid);
    let (result, reached) = forced(uncertified, || resize(&mut topo, solid, face));
    let error = result.expect_err("the forced late decline refuses");
    assert!(reached > 0, "the rung reached its last decline point");
    assert_eq!(
        error.refusal_kind(),
        crate::RefusalKind::Unproven,
        "{error}"
    );
    if let Some(expected) = expected {
        assert_eq!(error.to_string(), expected);
    }
    assert_eq!(
        state(&topo, solid),
        before,
        "a late decline leaves the source and the handle slots as they were"
    );
    reached
}

#[test]
fn a_late_decline_on_the_plain_route_allocates_nothing() {
    let mut topo = Topology::new();
    let solid = seed_2(&mut topo);
    let expected = clearance_refusal(&topo, solid, 9.5);
    let reached = assert_declines_cleanly(
        seed_2,
        wall,
        false,
        |topo, solid, face| super::resize_cylindrical_face(topo, solid, face, 9.5),
        Some(expected),
    );
    assert_eq!(
        reached, 2,
        "both the rebuild and the boolean rung declined late"
    );
}

#[test]
fn a_late_decline_on_the_journaled_route_allocates_nothing() {
    let mut topo = Topology::new();
    let solid = seed_2(&mut topo);
    let expected = clearance_refusal(&topo, solid, 9.5);
    assert_declines_cleanly(
        seed_2,
        wall,
        false,
        |topo, solid, face| {
            crate::journal_ops::resize_cylindrical_face_journaled(topo, solid, face, 9.5)
                .map(|op| op.solid)
        },
        Some(expected),
    );
}

/// The rounded part's boss resizes through its blend group, whose sharp
/// edit is the journaled partial-wall resize on a private arena. Its
/// certificate passes there, so it is read as refusing to send the edit
/// down the fallback, and the boolean engine cannot build this tall boss's
/// witness, so the rung skips it (only under both hooks); the forced decline
/// then refuses at the rung's last moment.
#[test]
fn a_late_decline_on_the_blend_group_route_allocates_nothing() {
    for radius in [27.0, 33.0] {
        assert_declines_cleanly(
            rounded_part,
            rounded_wall,
            true,
            |topo, solid, face| super::resize_cylindrical_face(topo, solid, face, radius),
            // The certificate's own (forced) refusal comes back through the
            // group route, never the rung's late decline.
            Some("invalid input: forced uncertified (test)".to_owned()),
        );
    }
}

/// Without the forced decline every route builds, so the hook sits on a
/// path the rung really takes.
#[test]
fn every_route_builds_without_the_forced_decline() {
    let mut topo = Topology::new();
    let solid = seed_2(&mut topo);
    let face = wall(&topo, solid);
    assert!(super::resize_cylindrical_face(&mut topo, solid, face, 9.5).is_ok());
    let mut topo = Topology::new();
    let solid = seed_2(&mut topo);
    let face = wall(&topo, solid);
    assert!(
        crate::journal_ops::resize_cylindrical_face_journaled(&mut topo, solid, face, 9.5).is_ok()
    );
}
