//! Direct edits refused because a blend cannot stay on its carrier report
//! `unproven`, not `limit`.
//!
//! The direct-edit qualifier (`tools/edit-qualify`, seeds `0..1000`) found
//! 39 edits typed `limit` whose twin, rebuilt from scratch with its blends
//! re-solved, builds with the same topology. In each the failing support is
//! a chamfer: a planar face move folds a seam chamfer's edge, or a resized
//! boss wall leaves a seam chamfer's plane or a top-edge chamfer's end cap.
//! The bodies here are the qualifier's shrunk repros (`body.arena`). Each
//! refusal keeps its code and reason and now says `unproven`; the same edits
//! on sharp bodies are still limits.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_algo::bop::BooleanOp;
use remus_io::arena_io::deserialize_solid;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_cluster::BlendClusterError;
use remus_operations::blend_ops::chamfer_with_evolution;
use remus_operations::compound_ops::fuse_solids;
use remus_operations::extrude::extrude;
use remus_operations::heal::unify_faces_checked;
use remus_operations::journal_ops::{
    begin_scoped, boolean_journaled, chamfer_journaled, extrude_journaled, move_faces_journaled,
    record_face_evolution,
};
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::{
    AmbiguousRimResolution, MoveFacesOptions, move_faces, move_faces_with_options,
    resize_cylindrical_face,
};
use remus_operations::transform::transform_solid;
use remus_operations::{OffsetError, OperationsError};
use remus_topology::Topology;
use remus_topology::builder::make_planar_face;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::journal::{EntityKey, EventDraft, EvolutionDraft};
use remus_topology::solid::SolidId;

const SIDE_PLANE_LOST: &str = "resized partial wall no longer cuts its side plane";
const EDGE_INVERTED: &str = "move inverts source edge";

fn load(bytes: &[u8]) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let solid = deserialize_solid(bytes, &mut topo).unwrap();
    (topo, solid)
}

/// A block on `z = 0` from `min` of `size`, fused with a boss of `radius`
/// and `height` standing at `center`, as the qualifier builds it.
fn block_boss(
    min: [f64; 2],
    size: [f64; 3],
    center: [f64; 2],
    radius: f64,
    height: f64,
) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, size[0], size[1], size[2]).unwrap();
    transform_solid(&mut topo, block, &Mat4::translation(min[0], min[1], 0.0)).unwrap();
    let boss = make_cylinder(&mut topo, radius, height).unwrap();
    transform_solid(
        &mut topo,
        boss,
        &Mat4::translation(center[0], center[1], 0.0),
    )
    .unwrap();
    let solid = fuse_solids(&mut topo, &[block, boss]).unwrap();
    unify_faces_checked(&mut topo, solid).unwrap();
    (topo, solid)
}

/// Every planar face of `solid` on the plane `outward · p = offset`, with
/// `outward` its outward normal.
fn plane_faces(topo: &Topology, solid: SolidId, outward: Vec3, offset: f64) -> Vec<FaceId> {
    let faces: Vec<_> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            let data = topo.face(face).unwrap();
            let FaceSurface::Plane { normal, d } = data.surface() else {
                return false;
            };
            let sign = if data.is_reversed() { -1.0 } else { 1.0 };
            let length = normal.length();
            (*normal * (sign / length)).dot(outward) > 1.0 - 1e-9
                && (sign * d / length - offset).abs() < 1e-6
        })
        .collect();
    assert!(!faces.is_empty(), "no face on the plane");
    faces
}

/// The cylindrical face of `solid` of `radius`.
fn wall(topo: &Topology, solid: SolidId, radius: f64) -> FaceId {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| {
            matches!(topo.face(face).unwrap().surface(),
                FaceSurface::Cylinder(c) if (c.radius() - radius).abs() < 1e-6)
        })
        .expect("boss wall")
}

/// The topology-change reason, asserting `kind` and that it starts `reason`.
fn assert_topology_change(error: &OperationsError, kind: &str, reason: &str) {
    assert_eq!(error.refusal_kind().code(), kind, "{error}");
    assert!(
        matches!(error, OperationsError::Offset(OffsetError::TopologyChange { reason: text, .. })
            if text.starts_with(reason)),
        "{error}"
    );
}

/// Qualifier seed 12, rung 3, shrunk: a 43 × 34 × 18 block (its `y_min` face
/// moved in by 2) with an r10 boss at (−4, 10) and 1 mm seam chamfers. Moving
/// `x_min` out by 1 turns the chamfer's bottom edge around; the twin
/// re-chamfers the moved seam with the same topology.
///
/// The chamfer joins `x_min` to a boss wall lying across the move, and the
/// body has no history: the move first refuses on the band as ambiguous
/// (esaueng/remus#2119), also `unproven`. Read as a draft, the band is
/// re-limited and the fold refuses as before.
#[test]
fn a_move_folding_a_seam_chamfer_is_unproven() {
    let (mut topo, solid) = load(include_bytes!("data/edit_qualify_seam_chamfer_move.arena"));
    let faces = plane_faces(&topo, solid, Vec3::new(-1.0, 0.0, 0.0), 0.0);
    let error = move_faces(&mut topo, solid, &faces, 1.0).expect_err("refuses");
    assert_eq!(error.refusal_kind().code(), "unproven", "{error}");
    assert!(
        matches!(&error, OperationsError::AmbiguousRimChamfer(band) if faces.contains(&band.cap)),
        "{error}"
    );
    let as_draft = MoveFacesOptions::new().with_ambiguous_rim(AmbiguousRimResolution::TreatAsDraft);
    let error =
        move_faces_with_options(&mut topo, solid, &faces, 1.0, as_draft).expect_err("refuses");
    assert_topology_change(&error, "unproven", EDGE_INVERTED);
}

/// Qualifier seed 860, rung 1, shrunk: a 64 × 62 × 23 block with an r8 boss
/// at (3, 60), 32 tall, and 2 mm seam chamfers. At r7 the wall no longer
/// cuts the plane of the chamfer on its side; the twin re-chamfers.
#[test]
fn a_resize_leaving_a_seam_chamfer_plane_is_unproven() {
    let (mut topo, solid) = load(include_bytes!(
        "data/edit_qualify_seam_chamfer_resize.arena"
    ));
    let face = wall(&topo, solid, 8.0);
    let error = resize_cylindrical_face(&mut topo, solid, face, 7.0).expect_err("refuses");
    assert_topology_change(&error, "unproven", SIDE_PLANE_LOST);
}

/// Qualifier seed 13, rung 1, shrunk: a 47.5 × 55.5 × 19.5 block with an
/// r15.5 boss level with its top at (41.5, 55.5), its `x_max` top edge
/// chamfered 1 mm. The chamfer is closed against the wall by a small planar
/// cap, which is one of the wall's side planes; at r14 the wall leaves it.
/// The twin re-chamfers, ending the chamfer where the smaller wall meets it.
#[test]
fn a_resize_leaving_a_chamfer_end_cap_is_unproven() {
    let (mut topo, solid) = load(include_bytes!(
        "data/edit_qualify_chamfer_end_cap_resize.arena"
    ));
    let face = wall(&topo, solid, 15.5);
    let error = resize_cylindrical_face(&mut topo, solid, face, 14.0).expect_err("refuses");
    assert_topology_change(&error, "unproven", SIDE_PLANE_LOST);
}

/// Qualifier seed 99, rung 1, shrunk: a 31 × 46 × 14 block with an r7 boss
/// at (3, 4), 24 tall, its top rim rounded R2 and its seams chamfered 2 mm.
/// The resize runs through the rim round's blend group; the sharp wall's
/// resize there leaves a seam chamfer's plane at r6.75. The diameter refusal
/// takes its kind from that refusal.
#[test]
fn a_group_resize_leaving_a_seam_chamfer_plane_is_unproven() {
    let (mut topo, solid) = load(include_bytes!(
        "data/edit_qualify_seam_chamfer_group_resize.arena"
    ));
    let face = wall(&topo, solid, 7.0);
    let error = resize_cylindrical_face(&mut topo, solid, face, 6.75).expect_err("refuses");
    assert_eq!(error.refusal_kind().code(), "unproven", "{error}");
    assert!(
        matches!(&error, OperationsError::BlendCluster(BlendClusterError::DiameterUnbuildable { cause, reason, .. })
            if cause.code() == "wall_meets_face" && reason.contains(SIDE_PLANE_LOST)),
        "{error}"
    );
}

/// The same refusal on a sharp body is still a limit. Qualifier seed 797,
/// rung 1: moving the block's `x_min` face in by 4.5 brings the block corner
/// hidden in the boss wall out of it (the twin's faces meet differently).
#[test]
fn a_move_folding_a_sharp_edge_is_still_a_limit() {
    let (mut topo, solid) = block_boss([3.5, 30.0], [45.5, 69.5, 20.0], [2.25, 97.5], 6.0, 7.5);
    let faces = plane_faces(&topo, solid, Vec3::new(-1.0, 0.0, 0.0), -3.5);
    let error = move_faces(&mut topo, solid, &faces, -4.5).expect_err("refuses");
    assert_topology_change(&error, "limit", EDGE_INVERTED);
}

/// Qualifier seed 793, rung 0: a boss shrunk from r7.25 to r4.25 no longer
/// reaches the block side it crossed, and the hidden corner comes out.
#[test]
fn a_resize_leaving_a_sharp_side_plane_is_still_a_limit() {
    let (mut topo, solid) = block_boss([0.0, 23.5], [41.5, 49.5, 32.0], [5.25, 77.0], 7.25, 12.5);
    let face = wall(&topo, solid, 7.25);
    let error = resize_cylindrical_face(&mut topo, solid, face, 4.25).expect_err("refuses");
    assert_topology_change(&error, "limit", SIDE_PLANE_LOST);
}

/// A boss over a block corner whose wall crosses both block sides near the
/// corner leaves a narrow strip of the sharp side between the corner and
/// the seam (review of #2069: a 40 × 30 × 12 block, an r4.9 boss 11 tall at
/// (4, 3), resized to r3.75). The strip meets the other side square and its
/// setbacks differ, so it is no seam chamfer: the lost side plane is a
/// limit.
fn narrow_sharp_side_strip(center: [f64; 2], radius: f64, new_radius: f64, axis: usize) {
    let (mut topo, solid) = block_boss([0.0, 0.0], [40.0, 30.0, 12.0], center, radius, 11.0);
    let face = wall_on_plane(&topo, solid, radius, axis);
    let error = resize_cylindrical_face(&mut topo, solid, face, new_radius).expect_err("refuses");
    assert_topology_change(&error, "limit", SIDE_PLANE_LOST);
}

#[test]
fn a_resize_leaving_a_narrow_sharp_side_strip_is_still_a_limit() {
    narrow_sharp_side_strip([4.0, 3.0], 4.9, 3.75, 0);
}

/// The review case mirrored: the strip on `y = 0`.
#[test]
fn a_resize_leaving_a_mirrored_narrow_sharp_side_strip_is_still_a_limit() {
    narrow_sharp_side_strip([3.0, 4.0], 4.9, 3.75, 1);
}

/// Another axis offset and radius: the strip 0.57 wide.
#[test]
fn a_resize_leaving_a_wider_narrow_sharp_side_strip_is_still_a_limit() {
    narrow_sharp_side_strip([5.0, 2.0], 5.2, 4.5, 0);
}

/// The cylindrical face of `solid` of `radius` whose seams (its line edges)
/// lie on the plane where coordinate `axis` is zero: the wall past that
/// block side.
fn wall_on_plane(topo: &Topology, solid: SolidId, radius: f64, axis: usize) -> FaceId {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| {
            let data = topo.face(face).unwrap();
            matches!(data.surface(), FaceSurface::Cylinder(c) if (c.radius() - radius).abs() < 1e-6)
                && topo
                    .wire(data.outer_wire())
                    .unwrap()
                    .edges()
                    .iter()
                    .all(|oriented| {
                        let edge = topo.edge(oriented.edge()).unwrap();
                        !matches!(edge.curve(), EdgeCurve::Line)
                            || [edge.start(), edge.end()].into_iter().all(|vertex| {
                                let point = topo.vertex(vertex).unwrap().point();
                                [point.x(), point.y()][axis].abs() < 1e-6
                            })
                    })
        })
        .expect("wall past the block side")
}

/// A sharp oblique side that stands where a seam chamfer would, with
/// unequal setbacks: an r3 boss 11 tall at (4, −2) out of the block's
/// `y = 0` side, its seam there at x = 4 − √5 filled by a triangular prism
/// that leaves the side 0.5 short of the seam and meets the wall at a chord
/// of 0.8. Shrunk to r2.3, the wall leaves the fill's plane (2.57 from the
/// axis) and still cuts `y = 0` (2 from it). The fill is no blend, so that
/// is a limit.
#[test]
fn a_resize_leaving_an_oblique_sharp_side_is_still_a_limit() {
    let (cx, cy, radius) = (4.0_f64, -2.0_f64, 3.0_f64);
    let (mut topo, solid) = block_boss([0.0, 0.0], [40.0, 30.0, 12.0], [cx, cy], radius, 11.0);
    let seam = Point3::new(cx - radius.mul_add(radius, -(cy * cy)).sqrt(), 0.0, 0.0);
    let short = Point3::new(seam.x() - 0.5, 0.0, 0.0);
    let start = (seam.y() - cy).atan2(seam.x() - cx);
    let turn = 2.0 * (0.4 / radius).asin();
    let on_wall = Point3::new(
        radius.mul_add((start + turn).cos(), cx),
        radius.mul_add((start + turn).sin(), cy),
        0.0,
    );
    // A point inside both the block and the boss closes the fill.
    let inside = Point3::new(2.2, 0.2, 0.0);
    let profile = make_planar_face(&mut topo, &[short, on_wall, inside], 1e-7).unwrap();
    let fill = extrude(&mut topo, profile, Vec3::new(0.0, 0.0, 1.0), 11.0).unwrap();
    let solid = fuse_solids(&mut topo, &[solid, fill]).unwrap();
    unify_faces_checked(&mut topo, solid).unwrap();
    let face = wall(&topo, solid, radius);
    let error = resize_cylindrical_face(&mut topo, solid, face, 2.3).expect_err("refuses");
    assert_topology_change(&error, "limit", SIDE_PLANE_LOST);
}

/// A block sketched with a side shaped exactly like a seam chamfer (review
/// of #2069): its outline runs along `y = 0` to P, 0.5 short of where an r3
/// boss at (4, −2) leaves that side, then out to T, just past the point Q
/// 0.5 of arc round the wall, and back to the axis. The side P–T has the
/// chamfer's two equal setbacks. All of it is scaled by `scale`.
///
/// Built through the journal (`journaled`), the side's record says an
/// extrusion made it; built without (as an imported body is), there is no
/// record. The boss is made first, so no unjournaled edit falls between the
/// journaled ones.
fn sketched_chamfer_side(
    scale: f64,
    arc_setback: f64,
    journaled: bool,
) -> (Topology, SolidId, FaceId, f64) {
    let (cx, cy, radius) = (4.0_f64, -2.0_f64, 3.0_f64);
    let at = |x: f64, y: f64| Point3::new(x * scale, y * scale, 0.0);
    let left = cx - radius.mul_add(radius, -(cy * cy)).sqrt();
    let short = left - 0.5;
    // Clockwise round the wall from (left, 0), into the block.
    let angle = (0.0 - cy).atan2(left - cx) - arc_setback / radius;
    let q = (
        radius.mul_add(angle.cos(), cx),
        radius.mul_add(angle.sin(), cy),
    );
    let t = (0.01f64.mul_add(q.0 - short, q.0), 1.01 * q.1);
    let outline = [
        at(0.0, 0.0),
        at(short, 0.0),
        at(t.0, t.1),
        at(cx, t.1),
        at(cx, 0.0),
        at(40.0, 0.0),
        at(40.0, 30.0),
        at(0.0, 30.0),
    ];
    let mut topo = Topology::new();
    let boss = make_cylinder(&mut topo, radius * scale, 11.0 * scale).unwrap();
    transform_solid(
        &mut topo,
        boss,
        &Mat4::translation(cx * scale, cy * scale, 0.0),
    )
    .unwrap();
    let profile = make_planar_face(&mut topo, &outline, 1e-7 * scale.min(1.0)).unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let solid = if journaled {
        let block = extrude_journaled(&mut topo, profile, up, 11.0 * scale)
            .unwrap()
            .solid;
        boolean_journaled(&mut topo, BooleanOp::Fuse, block, boss)
            .unwrap()
            .solid
    } else {
        let block = extrude(&mut topo, profile, up, 11.0 * scale).unwrap();
        fuse_solids(&mut topo, &[block, boss]).unwrap()
    };
    // Join the wall the fuse split, as the qualifier builds its parts; the
    // sketched side is not merged and keeps its record.
    unify_faces_checked(&mut topo, solid).unwrap();
    let face = wall(&topo, solid, radius * scale);
    (topo, solid, face, radius * scale)
}

/// The sketched side on record as an extrusion's is no blend: the wall
/// leaving its plane (2.87 from the axis) at r2.3 is a limit. Fails while
/// a side shaped like a chamfer is read as one whatever its history.
#[test]
fn a_resize_leaving_a_sketched_chamfer_shaped_side_is_a_limit() {
    let (mut topo, solid, face, radius) = sketched_chamfer_side(1.0, 0.5, true);
    let error =
        resize_cylindrical_face(&mut topo, solid, face, radius * 2.3 / 3.0).expect_err("refuses");
    assert_topology_change(&error, "limit", SIDE_PLANE_LOST);
}

/// The same geometry with no history: a chamfer and a sketched side of
/// that shape cannot be told apart, so impossibility is not proven.
#[test]
fn a_resize_leaving_a_chamfer_shaped_side_without_history_is_unproven() {
    let (mut topo, solid, face, radius) = sketched_chamfer_side(1.0, 0.5, false);
    let error =
        resize_cylindrical_face(&mut topo, solid, face, radius * 2.3 / 3.0).expect_err("refuses");
    assert_topology_change(&error, "unproven", SIDE_PLANE_LOST);
}

/// Setbacks 1e-8 of the radius apart are unequal at any scale: the side,
/// without history, is no chamfer at full size and at a hundredth of it.
#[test]
fn unequal_setbacks_read_the_same_at_every_scale() {
    for scale in [1.0, 0.01] {
        let (mut topo, solid, face, radius) = sketched_chamfer_side(scale, 0.500_000_05, false);
        let error = resize_cylindrical_face(&mut topo, solid, face, radius * 2.3 / 3.0)
            .expect_err("refuses");
        assert_topology_change(&error, "limit", SIDE_PLANE_LOST);
    }
}

/// Equal setbacks read as a chamfer at full size and at a hundredth of it.
#[test]
fn equal_setbacks_read_the_same_at_every_scale() {
    for scale in [1.0, 0.01] {
        let (mut topo, solid, face, radius) = sketched_chamfer_side(scale, 0.5, false);
        let error = resize_cylindrical_face(&mut topo, solid, face, radius * 2.3 / 3.0)
            .expect_err("refuses");
        assert_topology_change(&error, "unproven", SIDE_PLANE_LOST);
    }
}

/// The generator's seed 860 part (a 64 × 62 × 23 block, an r8 boss 32 tall
/// at (3, 60)) built without the journal, its seams chamfered 2 through
/// it, the wall shrunk to r7. The chamfer records the plane the wall leaves
/// as modified from the block side it replaced, whose own origin is not on
/// record, so the record does not decide and the plane's shape does: a
/// seam chamfer, `unproven`.
#[test]
fn a_resize_leaving_a_seam_chamfer_on_an_unrecorded_body_is_unproven() {
    let (mut topo, solid) = block_boss([0.0, 0.0], [64.0, 62.0, 23.0], [3.0, 60.0], 8.0, 32.0);
    let seams = boss_seams_at_block_top(&topo, solid);
    let solid = chamfer_journaled(&mut topo, solid, &seams, 2.0, 2.0)
        .unwrap()
        .result
        .solid;
    let face = wall(&topo, solid, 8.0);
    let error = resize_cylindrical_face(&mut topo, solid, face, 7.0).expect_err("refuses");
    assert_topology_change(&error, "unproven", SIDE_PLANE_LOST);
}

/// The seed 860 chamfer recorded by an application under a custom kind.
/// Its plane traces back to an extruded block side through that entry, so
/// the extrusion alone cannot decide whether the plane is a blend.
#[test]
fn a_resize_leaving_a_custom_journaled_seam_chamfer_is_unproven() {
    let mut topo = Topology::new();
    let boss = make_cylinder(&mut topo, 8.0, 32.0).unwrap();
    transform_solid(&mut topo, boss, &Mat4::translation(3.0, 60.0, 0.0)).unwrap();
    let outline = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(64.0, 0.0, 0.0),
        Point3::new(64.0, 62.0, 0.0),
        Point3::new(0.0, 62.0, 0.0),
    ];
    let profile = make_planar_face(&mut topo, &outline, 1e-7).unwrap();
    let block = extrude_journaled(&mut topo, profile, Vec3::new(0.0, 0.0, 1.0), 23.0)
        .unwrap()
        .solid;
    let solid = boolean_journaled(&mut topo, BooleanOp::Fuse, block, boss)
        .unwrap()
        .solid;
    // Join the wall's split pieces within the app operation so the record
    // has no unjournaled gap before the chamfer.
    let pending = begin_scoped(&mut topo, "edge_break", &[solid]).unwrap();
    unify_faces_checked(&mut topo, solid).unwrap();
    let seams = boss_seams_at_block_top(&topo, solid);
    let (chamfer, map) = chamfer_with_evolution(&mut topo, solid, &seams, 2.0, 2.0).unwrap();
    record_face_evolution(&mut topo, pending, &map, &[chamfer.solid]).unwrap();
    let face = wall(&topo, chamfer.solid, 8.0);
    let error = resize_cylindrical_face(&mut topo, chamfer.solid, face, 7.0).expect_err("refuses");
    assert_topology_change(&error, "unproven", SIDE_PLANE_LOST);
}

/// The unequal-setback seam is built directly as a planar strip. Record its
/// generation by a chamfer, then move the block bottom through the journal.
/// The later move must leave the chamfer's origin decisive.
#[test]
fn a_resize_leaving_an_unequal_journaled_chamfer_after_a_move_is_unproven() {
    let (mut topo, solid, _, radius) = sketched_chamfer_side(1.0, 0.6, false);
    let chamfer = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| {
            matches!(topo.face(face).unwrap().surface(), FaceSurface::Plane { normal, .. }
                if normal.x().abs() > 1e-6 && normal.y().abs() > 1e-6)
        })
        .expect("the oblique chamfer plane");
    let pending = topo.journal_begin("chamfer");
    let mut draft = EvolutionDraft::construction();
    draft.push(
        EntityKey::face(chamfer.index()),
        EventDraft::Generated { sources: vec![] },
    );
    topo.journal_record_evolution(pending, draft).unwrap();
    let bottom = plane_faces(&topo, solid, Vec3::new(0.0, 0.0, -1.0), 0.0);
    let solid = move_faces_journaled(&mut topo, solid, &bottom, 1.0)
        .unwrap()
        .solid;
    let face = wall(&topo, solid, radius);
    let error = resize_cylindrical_face(&mut topo, solid, face, 2.3).expect_err("refuses");
    assert_topology_change(&error, "unproven", SIDE_PLANE_LOST);
}

/// The axial edges where the seed 860 boss meets the block sides.
fn boss_seams_at_block_top(topo: &Topology, solid: SolidId) -> Vec<EdgeId> {
    let mut seams = Vec::new();
    for face in solid_faces(topo, solid).unwrap() {
        let data = topo.face(face).unwrap();
        if !matches!(data.surface(), FaceSurface::Cylinder(_)) {
            continue;
        }
        for oriented in topo.wire(data.outer_wire()).unwrap().edges() {
            let edge = topo.edge(oriented.edge()).unwrap();
            let (start, end) = (
                topo.vertex(edge.start()).unwrap().point(),
                topo.vertex(edge.end()).unwrap().point(),
            );
            // The seams with the block's sides end on the block's top.
            if matches!(edge.curve(), EdgeCurve::Line)
                && (start.z().max(end.z()) - 23.0).abs() < 1e-9
            {
                seams.push(oriented.edge());
            }
        }
    }
    assert!(!seams.is_empty(), "boss seams");
    seams
}
