//! Boss resizes the partial-wall clearance certificate refuses `unproven`,
//! built by the verify-after fallback (direct-edit program, Phase 2).
//!
//! Each part is a block on `z = 0` fused with a vertical boss near one of its
//! corners, built as the direct-edit generator (`tools/edit-qualify`) builds
//! it: box and cylinder, fused and unified. The certificate refused the
//! generator's resizes here because a wall vertex slides along an edge
//! running inward (the boss top's boundary on a block face); it now proves
//! them (the edge only shortens or lengthens while its ends keep their
//! order), and they are kept as twin comparisons of the certified path. The
//! fallback is reached by a block whose vertical edge beside the boss is
//! rounded R10: the band's arc edges are bounded by their whole circles,
//! which meet the sweep though the band does not. The fallback rebuilds the
//! wall without the certificate and keeps the result only when a boolean
//! construction of the same resize agrees with it exactly.
//!
//! The oracle for a built case is the part built from scratch at the new
//! radius (the generator's twin): same face census, volume to `1e-9`, every
//! B-rep vertex and mesh vertex of each body on the other's boundary, and
//! material probes beside the moved wall. The refusals pin cases the
//! rebuild must not build: a rebuild the witness contradicts (a boss tangent
//! to a block face grown through it), rebuilds the corner guards stop (an
//! exposed corner swept, an absorbed corner uncovered), a proven limit, and a
//! drag-preview frame, which skips the fallback. Where the fresh part's
//! topology changes, the plain resize's second rung (the boolean
//! construction, `push_pull/wall_boolean.rs`) builds it; the journaled
//! resize, which has no such rung, keeps the refusal.
//!
//! The cases are shrunk generator findings (seeds 2, 8, 11, 27, 57 and 470)
//! and the R10-rounded block.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_check::distance::{DistanceScratch, PreparedDistanceSolid};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::blend_ops::{fillet_cascade, set_display_only_blends};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::heal::unify_faces_checked;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::{move_faces, resize_cylindrical_face};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{solid_edges, solid_entity_counts, solid_faces, solid_vertices};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

/// A block `[x0, x1] × [y0, y1] × [0, top]` and a boss of radius `r` and
/// height `h` about `(cx, cy)`.
#[derive(Clone, Copy, Debug)]
struct Part {
    block: [f64; 5],
    boss: [f64; 4],
}

impl Part {
    fn build(self, topo: &mut Topology) -> SolidId {
        self.with_radius(topo, self.boss[2])
    }

    fn with_radius(self, topo: &mut Topology, radius: f64) -> SolidId {
        let [x0, y0, x1, y1, top] = self.block;
        let [cx, cy, _, h] = self.boss;
        let block = make_box(topo, x1 - x0, y1 - y0, top).unwrap();
        transform_solid(topo, block, &Mat4::translation(x0, y0, 0.0)).unwrap();
        let boss = make_cylinder(topo, radius, h).unwrap();
        transform_solid(topo, boss, &Mat4::translation(cx, cy, 0.0)).unwrap();
        let fused = fuse_solids(topo, &[block, boss]).unwrap();
        unify_faces_checked(topo, fused).unwrap();
        fused
    }
}

/// Seed 2: the block's corner `(22, −6.5)` lies inside the boss, whose top
/// stands below the block's; the boss top's edges on the two block faces run
/// from the wall's top vertices in to that corner.
const SEED_2: Part = Part {
    block: [-33.5, -39.5, 22.0, -6.5, 30.0],
    boss: [28.25, 0.25, 11.25, 20.5],
};

/// Seed 470: the boss axis on the block's front face and its wall tangent to
/// the block's right face.
const SEED_470: Part = Part {
    block: [-16.5, -36.5, 47.0, 0.0, 32.5],
    boss: [39.75, -36.5, 7.25, 32.5],
};

/// Seed 11: the block's corner `(46, 76)` lies 9.80 from the boss axis,
/// inside the r15.75 boss.
const SEED_11: Part = Part {
    block: [-0.5, 21.0, 46.0, 76.0, 18.0],
    boss: [36.75, 79.25, 15.75, 12.5],
};

/// Seed 57: a boss taller than its block, whose corner `(61.5, −38)` lies
/// outside the boss.
const SEED_57: Part = Part {
    block: [16.5, -38.0, 61.5, 19.0, 22.0],
    boss: [65.75, -30.75, 7.25, 44.0],
};

/// A block `[0, 60] × [0, 40] × [0, 20]` whose vertical edge at `(60, 0)` is
/// rounded R10, and an r4 boss of height 15 about `(45, −2)` across its
/// `y_min` face, 5.39 from the band's nearest line. The certificate bounds
/// the band's arc edges by their whole circles, which reach the sweep, so it
/// refuses `unproven`; the band itself is clear of it.
const ROUNDED_CORNER: Part = Part {
    block: [0.0, 0.0, 60.0, 40.0, 20.0],
    boss: [45.0, -2.0, 4.0, 15.0],
};

/// [`ROUNDED_CORNER`] with its boss at `radius`.
fn rounded_corner(topo: &mut Topology, radius: f64) -> SolidId {
    let solid = ROUNDED_CORNER.with_radius(topo, radius);
    let edges: Vec<_> = solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let data = topo.edge(edge).unwrap();
            let (a, b) = (
                topo.vertex(data.start()).unwrap().point(),
                topo.vertex(data.end()).unwrap().point(),
            );
            matches!(data.curve(), EdgeCurve::Line)
                && [a, b]
                    .iter()
                    .all(|p| (p.x() - 60.0).abs() < 1e-9 && p.y().abs() < 1e-9)
        })
        .collect();
    assert_eq!(edges.len(), 1);
    fillet_cascade(topo, solid, &edges, 10.0).unwrap().solid
}

fn wall(topo: &Topology, solid: SolidId, radius: f64) -> FaceId {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| {
            matches!(topo.face(face).unwrap().surface(),
                FaceSurface::Cylinder(c) if (c.radius() - radius).abs() < 1e-9)
        })
        .expect("the boss wall")
}

fn census(topo: &Topology, solid: SolidId) -> Vec<(&'static str, usize)> {
    let mut census = std::collections::BTreeMap::new();
    for face in solid_faces(topo, solid).unwrap() {
        *census
            .entry(topo.face(face).unwrap().surface().type_tag())
            .or_insert(0) += 1;
    }
    census.into_iter().collect()
}

fn diagonal(topo: &Topology, solid: SolidId) -> f64 {
    let bounds = remus_operations::measure::solid_bounding_box(topo, solid).unwrap();
    (bounds.max - bounds.min).length()
}

/// The farthest any B-rep vertex, edge midpoint or mesh vertex of `from`
/// lies from `to`'s boundary.
fn surface_gap(from_topo: &Topology, from: SolidId, to_topo: &Topology, to: SolidId) -> f64 {
    let mut points: Vec<Point3> = Vec::new();
    for vertex in solid_vertices(from_topo, from).unwrap() {
        points.push(from_topo.vertex(vertex).unwrap().point());
    }
    for edge in solid_edges(from_topo, from).unwrap() {
        let data = from_topo.edge(edge).unwrap();
        let start = from_topo.vertex(data.start()).unwrap().point();
        let end = from_topo.vertex(data.end()).unwrap().point();
        let (t0, t1) = data.strict_domain().expect("an authoritative edge domain");
        points.push(
            data.curve()
                .evaluate_with_endpoints(0.5 * (t0 + t1), start, end),
        );
    }
    let mesh = tessellate_solid(from_topo, from, 1e-3 * diagonal(from_topo, from)).unwrap();
    points.extend(mesh.positions.iter().step_by(7).copied());
    let prepared = PreparedDistanceSolid::prepare(to_topo, to).unwrap();
    let mut scratch = DistanceScratch::new();
    let nudge = 1e-8;
    points
        .into_iter()
        .map(|p| {
            [0.0, 1.0, -1.0, 2.0]
                .into_iter()
                .find_map(|k: f64| {
                    let q = Point3::new(
                        p.x() + k * nudge,
                        p.y() + 0.7 * k * nudge,
                        p.z() + 0.3 * k * nudge,
                    );
                    prepared
                        .query(q, &mut scratch)
                        .ok()
                        .map(|r| r.distance + 2.0 * k.abs() * nudge)
                })
                .expect("a readable surface point")
        })
        .fold(0.0, f64::max)
}

fn assert_sound(topo: &Topology, solid: SolidId) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    let mesh = tessellate_solid(topo, solid, 1e-3 * diagonal(topo, solid)).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "open mesh");
    assert_eq!(non_manifold_edge_count(&mesh), 0, "non-manifold mesh");
}

/// `edited` is the part built from scratch at its new radius: same census,
/// volume, boundary and material.
fn assert_matches_twin(topo: &Topology, edited: SolidId, twin_topo: &Topology, twin: SolidId) {
    assert_sound(topo, edited);
    assert_sound(twin_topo, twin);
    assert_eq!(census(topo, edited), census(twin_topo, twin), "face census");
    let (v_edit, v_twin) = (
        solid_volume(topo, edited, 1e-3).unwrap(),
        solid_volume(twin_topo, twin, 1e-3).unwrap(),
    );
    assert!(
        (v_edit - v_twin).abs() <= 1e-9 * v_twin,
        "volume {v_edit} against the fresh part's {v_twin}"
    );
    let band = 1e-7 * diagonal(twin_topo, twin) + 1e-7;
    let forward = surface_gap(topo, edited, twin_topo, twin);
    let backward = surface_gap(twin_topo, twin, topo, edited);
    assert!(
        forward <= band && backward <= band,
        "surfaces {forward:e} / {backward:e}"
    );
}

/// Material just inside and just outside the new wall, away from the block.
fn assert_wall_material(topo: &Topology, solid: SolidId, part: Part, radius: f64, angle: f64) {
    use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
    let [cx, cy, _, h] = part.boss;
    let (sin, cos) = angle.sin_cos();
    for (offset, expected) in [
        (-0.05, PointClassification::Inside),
        (0.05, PointClassification::Outside),
    ] {
        let p = Point3::new(
            (radius + offset).mul_add(cos, cx),
            (radius + offset).mul_add(sin, cy),
            0.5 * h,
        );
        assert_eq!(
            classify_point(topo, solid, p, &ClassifyOptions::default()).unwrap(),
            expected,
            "at {p:?}"
        );
    }
}

/// The certificate's own refusal for resizing `face` to `radius`, read on
/// a copy: the fast path the fallback stands behind.
fn clearance_refusal(topo: &Topology, solid: SolidId, face: FaceId, radius: f64) -> String {
    let mut copy = topo.clone();
    let FaceSurface::Cylinder(cylinder) = copy.face(face).unwrap().surface().clone() else {
        unreachable!()
    };
    let replacement = remus_math::surfaces::CylindricalSurface::with_ref_dir(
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
    .expect_err("the clearance certificate refuses");
    assert_eq!(
        error.refusal_kind(),
        remus_offset::RefusalKind::Unproven,
        "{error}"
    );
    error.to_string()
}

/// The certificate passes resizing `face` to `radius`, read on a copy.
fn assert_certified(topo: &Topology, solid: SolidId, face: FaceId, radius: f64) {
    let mut copy = topo.clone();
    let FaceSurface::Cylinder(cylinder) = copy.face(face).unwrap().surface().clone() else {
        unreachable!()
    };
    let replacement = remus_math::surfaces::CylindricalSurface::with_ref_dir(
        cylinder.origin(),
        cylinder.axis(),
        radius,
        cylinder.x_axis(),
    )
    .unwrap();
    if let Err(error) = remus_offset::replace_surface_with_entity_map(
        &mut copy,
        solid,
        face,
        FaceSurface::Cylinder(replacement),
    ) {
        panic!("the clearance certificate refuses: {error}");
    }
}

/// Resize the boss of `source_body` to `radius` and compare it with
/// `twin_body`. With `refusal`, the certificate must refuse with it (the
/// fallback builds); without, the certificate must pass.
fn resize_and_compare(
    part: Part,
    source_body: impl Fn(&mut Topology) -> SolidId,
    twin_body: impl Fn(&mut Topology) -> SolidId,
    radius: f64,
    refusal: Option<&str>,
) {
    let mut topo = Topology::new();
    let solid = source_body(&mut topo);
    let face = wall(&topo, solid, part.boss[2]);
    if let Some(expected) = refusal {
        let refused = clearance_refusal(&topo, solid, face, radius);
        assert!(refused.contains(expected), "{refused}");
    } else {
        assert_certified(&topo, solid, face, radius);
    }
    let edited = resize_cylindrical_face(&mut topo, solid, face, radius).unwrap();
    let mut twin_topo = Topology::new();
    let twin = twin_body(&mut twin_topo);
    assert_matches_twin(&topo, edited, &twin_topo, twin);
}

/// The certificate proves seed 2 (its boss top's edges shorten toward the
/// block corner as the boss shrinks).
#[test]
fn shrinking_a_boss_past_its_inward_top_edges_builds_the_fresh_part() {
    for radius in [9.5, 10.75] {
        resize_and_compare(
            SEED_2,
            |t| SEED_2.build(t),
            |t| SEED_2.with_radius(t, radius),
            radius,
            None,
        );
    }
    let mut topo = Topology::new();
    let solid = SEED_2.build(&mut topo);
    let face = wall(&topo, solid, 11.25);
    let edited = resize_cylindrical_face(&mut topo, solid, face, 9.5).unwrap();
    assert_wall_material(&topo, edited, SEED_2, 9.5, 1.0);
}

#[test]
fn growing_a_boss_past_its_inward_top_edges_builds_the_fresh_part() {
    resize_and_compare(
        SEED_2,
        |t| SEED_2.build(t),
        |t| SEED_2.with_radius(t, 11.75),
        11.75,
        None,
    );
    let mut topo = Topology::new();
    let solid = SEED_2.build(&mut topo);
    let face = wall(&topo, solid, 11.25);
    let edited = resize_cylindrical_face(&mut topo, solid, face, 11.75).unwrap();
    assert_wall_material(&topo, edited, SEED_2, 11.75, 1.0);
}

/// Seed 27: a boss on the block's corner whose `x_min` face was first moved
/// out by 5 (a direct edit, so the wall's side on it lies off the axis).
#[test]
fn a_boss_beside_a_moved_face_shrinks_to_the_fresh_part() {
    let part = Part {
        block: [24.5, 30.5, 81.5, 104.0, 22.5],
        boss: [24.5, 30.5, 16.25, 19.0],
    };
    let moved = |topo: &mut Topology, radius: f64| {
        let solid = part.with_radius(topo, radius);
        let x_min = solid_faces(topo, solid)
            .unwrap()
            .into_iter()
            .find(|&face| {
                topo.face(face)
                    .unwrap()
                    .effective_plane_normal()
                    .is_some_and(|n| n.x() < -0.999)
            })
            .unwrap();
        move_faces(topo, solid, &[x_min], 5.0).unwrap()
    };
    let folded = Part {
        block: [19.5, 30.5, 81.5, 104.0, 22.5],
        ..part
    };
    resize_and_compare(
        part,
        |t| moved(t, 16.25),
        |t| folded.with_radius(t, 9.75),
        9.75,
        None,
    );
}

/// Seed 8: a block whose top edge far from the boss was first rounded R1.
#[test]
fn a_boss_on_a_rounded_block_shrinks_to_the_fresh_part() {
    let part = Part {
        block: [-18.0, 32.0, 25.5, 105.0, 21.0],
        boss: [24.0, 30.0, 4.25, 10.0],
    };
    let rounded = |topo: &mut Topology, radius: f64| {
        let solid = part.with_radius(topo, radius);
        let edges: Vec<_> = solid_edges(topo, solid)
            .unwrap()
            .into_iter()
            .filter(|&edge| {
                let data = topo.edge(edge).unwrap();
                let (a, b) = (
                    topo.vertex(data.start()).unwrap().point(),
                    topo.vertex(data.end()).unwrap().point(),
                );
                matches!(data.curve(), EdgeCurve::Line)
                    && [a, b]
                        .iter()
                        .all(|p| (p.x() + 18.0).abs() < 1e-9 && (p.z() - 21.0).abs() < 1e-9)
            })
            .collect();
        assert_eq!(edges.len(), 1);
        fillet_cascade(topo, solid, &edges, 1.0).unwrap().solid
    };
    resize_and_compare(part, |t| rounded(t, 4.25), |t| rounded(t, 3.5), 3.5, None);
}

/// The R10-rounded block: the certificate refuses, and the fallback builds
/// the part built fresh at the new radius, shrunk and grown.
#[test]
fn a_boss_beside_a_large_round_builds_the_fresh_part_by_the_fallback() {
    for radius in [3.5, 4.75] {
        resize_and_compare(
            ROUNDED_CORNER,
            |t| rounded_corner(t, 4.0),
            |t| rounded_corner(t, radius),
            radius,
            Some("partial-wall sweep may contact a source edge"),
        );
        let mut topo = Topology::new();
        let solid = rounded_corner(&mut topo, 4.0);
        let face = wall(&topo, solid, 4.0);
        let edited = resize_cylindrical_face(&mut topo, solid, face, radius).unwrap();
        assert_wall_material(&topo, edited, ROUNDED_CORNER, radius, -1.0);
    }
}

/// The journaled resize takes the same fallback and records the rebuild's
/// history: every face of the result is accounted for.
#[test]
fn the_journaled_resize_builds_the_same_part() {
    let mut topo = Topology::new();
    let solid = rounded_corner(&mut topo, 4.0);
    let face = wall(&topo, solid, 4.0);
    assert!(
        clearance_refusal(&topo, solid, face, 4.75)
            .contains("partial-wall sweep may contact a source edge")
    );
    let journaled = remus_operations::journal_ops::resize_cylindrical_face_journaled(
        &mut topo, solid, face, 4.75,
    )
    .unwrap();
    let mut twin_topo = Topology::new();
    let twin = rounded_corner(&mut twin_topo, 4.75);
    assert_matches_twin(&topo, journaled.solid, &twin_topo, twin);
    assert_eq!(
        solid_entity_counts(&topo, journaled.solid).unwrap(),
        solid_entity_counts(&topo, solid).unwrap(),
        "the rebuild keeps the source topology"
    );
}

/// Assert `resize` refuses with exactly the certificate's refusal and leaves
/// the source, and the arena's handle slots, as they were.
fn assert_refuses_unchanged(
    part: Part,
    radius: f64,
    resize: impl FnOnce(&mut Topology, SolidId, FaceId) -> Result<SolidId, OperationsError>,
) {
    assert_refuses_unchanged_on(|t| part.build(t), part.boss[2], radius, resize);
}

/// [`assert_refuses_unchanged`] on the body `build` makes, whose boss has
/// radius `old`.
fn assert_refuses_unchanged_on(
    build: impl Fn(&mut Topology) -> SolidId,
    old: f64,
    radius: f64,
    resize: impl FnOnce(&mut Topology, SolidId, FaceId) -> Result<SolidId, OperationsError>,
) {
    let mut topo = Topology::new();
    let solid = build(&mut topo);
    let face = wall(&topo, solid, old);
    let expected = clearance_refusal(&topo, solid, face, radius);
    let (counts, volume) = (
        solid_entity_counts(&topo, solid).unwrap(),
        solid_volume(&topo, solid, 1e-3).unwrap(),
    );
    let slots = topo.allocated_slot_count();
    let error = resize(&mut topo, solid, face).expect_err("refused");
    assert_eq!(
        topo.allocated_slot_count(),
        slots,
        "a declined fallback allocates nothing on the live arena"
    );
    assert_eq!(
        error.refusal_kind(),
        remus_operations::RefusalKind::Unproven
    );
    assert_eq!(error.to_string(), format!("offset: {expected}"));
    assert_eq!(solid_entity_counts(&topo, solid).unwrap(), counts);
    assert!((solid_volume(&topo, solid, 1e-3).unwrap() - volume).abs() <= 1e-9 * volume);
    assert!(validate_solid(&topo, solid).unwrap().is_valid());
}

/// The plain resize of `part` to `radius` builds the part built fresh at
/// that radius, though its topology differs from the source's: the boolean
/// rung (`push_pull/wall_boolean.rs`), not the rebuild.
fn builds_the_fresh_part_with_another_topology(part: Part, radius: f64) {
    let mut topo = Topology::new();
    let solid = part.build(&mut topo);
    let face = wall(&topo, solid, part.boss[2]);
    let resized = resize_cylindrical_face(&mut topo, solid, face, radius).unwrap();
    let mut twin_topo = Topology::new();
    let twin = part.with_radius(&mut twin_topo, radius);
    assert_matches_twin(&topo, resized, &twin_topo, twin);
    assert_ne!(
        solid_entity_counts(&topo, resized).unwrap(),
        solid_entity_counts(&topo, solid).unwrap(),
        "the fresh part's topology changes"
    );
}

/// The journaled resize, which reports a one-to-one face map and so has no
/// boolean rung.
fn journaled(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    radius: f64,
) -> Result<SolidId, OperationsError> {
    remus_operations::journal_ops::resize_cylindrical_face_journaled(topo, solid, face, radius)
        .map(|result| result.solid)
}

/// Grown through the block face its wall is tangent to, the boss's
/// topology-preserving rebuild would keep sliding a side the fresh part no
/// longer has: the witness disagrees, so the rebuild is never accepted. The
/// journaled resize keeps the tangency refusal; the plain one builds the
/// fresh part with the boolean rung.
#[test]
fn a_rebuild_the_witness_contradicts_keeps_the_refusal() {
    assert_refuses_unchanged(SEED_470, 11.0, |topo, solid, face| {
        journaled(topo, solid, face, 11.0)
    });
    builds_the_fresh_part_with_another_topology(SEED_470, 11.0);

    // Without its certificate the rebuild does build, and that body is not
    // the part: only the witness stands between it and the caller.
    let mut topo = Topology::new();
    let solid = SEED_470.build(&mut topo);
    let face = wall(&topo, solid, 7.25);
    let FaceSurface::Cylinder(cylinder) = topo.face(face).unwrap().surface().clone() else {
        unreachable!()
    };
    let replacement = remus_math::surfaces::CylindricalSurface::with_ref_dir(
        cylinder.origin(),
        cylinder.axis(),
        11.0,
        cylinder.x_axis(),
    )
    .unwrap();
    let deferred = remus_offset::replace_surface_deferring_clearance(
        &mut topo,
        solid,
        face,
        FaceSurface::Cylinder(replacement),
    )
    .unwrap();
    assert!(deferred.unverified.is_some());
    let mut twin_topo = Topology::new();
    let twin = SEED_470.with_radius(&mut twin_topo, 11.0);
    let rebuilt = solid_volume(&topo, deferred.result.solid, 1e-3).unwrap();
    let fresh = solid_volume(&twin_topo, twin, 1e-3).unwrap();
    assert!(
        (rebuilt - fresh).abs() > 1e-3 * fresh,
        "the uncertified rebuild {rebuilt} should differ from the part {fresh}"
    );
}

/// One plain resize builds the witness once though both rungs read it: the
/// rebuild rung builds it to check its trial and declines (seed 470 at
/// r11, where the witness contradicts the rebuild), and the boolean rung
/// takes that witness and builds the part from it.
#[test]
fn both_rungs_share_one_witness() {
    let mut topo = Topology::new();
    let solid = SEED_470.build(&mut topo);
    let face = wall(&topo, solid, 7.25);
    remus_operations::performance::configure(Some(|| 0.0));
    let resized = resize_cylindrical_face(&mut topo, solid, face, 11.0);
    let phases = remus_operations::performance::drain();
    remus_operations::performance::configure(None);
    let resized = resized.unwrap();
    let count = |name: &str| phases.iter().filter(|phase| phase.name == name).count();
    assert_eq!(count("resize_cylinder.partial_wall.rebuild_rung"), 1);
    assert_eq!(count("resize_cylinder.partial_wall.boolean_rung"), 1);
    assert_eq!(count("resize_cylinder.partial_wall.witness"), 1);
    let mut twin_topo = Topology::new();
    let twin = SEED_470.with_radius(&mut twin_topo, 11.0);
    assert_matches_twin(&topo, resized, &twin_topo, twin);
}

/// Grown over the block corner beside it, the rebuild meets the corner
/// guard (a real edge reaching into the wall, which a fresh construction
/// solves again): the rebuild rung never bypasses it, so the journaled
/// resize keeps the certificate's refusal unchanged on the wire. The plain
/// one builds the fresh part with the boolean rung, whose witness builds
/// since the coplanar arc sections and the unified wall's ruling trim
/// (`tests/regress_boss_resize_wall_contact.rs`).
#[test]
fn a_rebuild_the_corner_guard_stops_keeps_the_refusal() {
    assert_refuses_unchanged(SEED_57, 8.75, |topo, solid, face| {
        journaled(topo, solid, face, 8.75)
    });
    builds_the_fresh_part_with_another_topology(SEED_57, 8.75);
}

/// Shrunk below the radius of the block corner it absorbs, the boss must
/// uncover that corner, which needs an edge the source does not have: the
/// part built fresh has another topology and the rebuild meets the
/// hidden-corner limit. The journaled resize keeps the certificate's
/// refusal unchanged; the plain one builds the fresh part with the boolean
/// rung.
#[test]
fn a_rebuild_the_hidden_corner_limit_stops_keeps_the_refusal() {
    assert_refuses_unchanged(SEED_11, 9.5, |topo, solid, face| {
        journaled(topo, solid, face, 9.5)
    });
    builds_the_fresh_part_with_another_topology(SEED_11, 9.5);
}

/// A proven limit never reaches the fallback: shrunk below the planes its
/// sides slide on, the wall no longer cuts them, and the resize refuses
/// `limit` with nothing allocated.
#[test]
fn a_proven_limit_is_returned_as_is() {
    let mut topo = Topology::new();
    let solid = SEED_2.build(&mut topo);
    let face = wall(&topo, solid, 11.25);
    let slots = topo.allocated_slot_count();
    let error = resize_cylindrical_face(&mut topo, solid, face, 5.0).expect_err("refused");
    assert_eq!(
        error.refusal_kind(),
        remus_operations::RefusalKind::Limit,
        "{error}"
    );
    assert_eq!(topo.allocated_slot_count(), slots);
}

/// A drag-preview frame (display-only blends) skips the fallback and keeps
/// the certificate's refusal; the commit builds.
#[test]
fn a_preview_frame_skips_the_fallback() {
    struct Reset;
    impl Drop for Reset {
        fn drop(&mut self) {
            set_display_only_blends(false);
        }
    }
    set_display_only_blends(true);
    let reset = Reset;
    assert_refuses_unchanged_on(
        |t| rounded_corner(t, 4.0),
        4.0,
        4.75,
        |topo, solid, face| resize_cylindrical_face(topo, solid, face, 4.75),
    );
    drop(reset);
    let mut topo = Topology::new();
    let solid = rounded_corner(&mut topo, 4.0);
    let face = wall(&topo, solid, 4.0);
    assert!(resize_cylindrical_face(&mut topo, solid, face, 4.75).is_ok());
}

/// The deferred entry point returns the certificate's refusal with the
/// unverified rebuild, and never defers a refusal that is not `unproven`.
#[test]
fn the_offset_layer_defers_only_unproven_clearance() {
    let mut topo = Topology::new();
    let solid = rounded_corner(&mut topo, 4.0);
    let face = wall(&topo, solid, 4.0);
    let expected = clearance_refusal(&topo, solid, face, 4.75);
    let FaceSurface::Cylinder(cylinder) = topo.face(face).unwrap().surface().clone() else {
        unreachable!()
    };
    let at = |cylinder: &remus_math::surfaces::CylindricalSurface, radius| {
        FaceSurface::Cylinder(
            remus_math::surfaces::CylindricalSurface::with_ref_dir(
                cylinder.origin(),
                cylinder.axis(),
                radius,
                cylinder.x_axis(),
            )
            .unwrap(),
        )
    };
    let deferred = remus_offset::replace_surface_deferring_clearance(
        &mut topo,
        solid,
        face,
        at(&cylinder, 4.75),
    )
    .unwrap();
    assert_eq!(
        deferred.unverified.as_ref().map(ToString::to_string),
        Some(expected)
    );

    // Shrunk below the plane its sides slide on (2 from the axis), the wall
    // no longer cuts it: the certificate's `limit` is returned as is, with
    // nothing built.
    let mut topo = Topology::new();
    let solid = rounded_corner(&mut topo, 4.0);
    let face = wall(&topo, solid, 4.0);
    let before = solid_entity_counts(&topo, solid).unwrap();
    let narrow = at(&cylinder, 1.5);
    let error = remus_offset::replace_surface_deferring_clearance(&mut topo, solid, face, narrow)
        .expect_err("refused");
    assert_eq!(
        error.refusal_kind(),
        remus_offset::RefusalKind::Limit,
        "{error}"
    );
    assert_eq!(solid_entity_counts(&topo, solid).unwrap(), before);
}
