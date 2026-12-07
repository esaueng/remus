//! A blend-aware planar move keeps the limit of a carried blend reaching a
//! fixed rim of its wall.
//!
//! The move tries three routes (remove and rebuild, rigid translation, the
//! blend group) and, when none builds, names each one's refusal. It used to
//! type that refusal `unproven` whatever the routes said, so a move the
//! translation had proven impossible for every route (the wall has no strip
//! left for the blend past its rim) read as a capability gap behind the
//! remove/rebuild route's own words.
//!
//! The body is the blended union: a `30 x 18 x 26` block at the origin and
//! an r6 boss 35 tall on the z axis, with the five junction edges (the two
//! seams, the boss's arc on the block top and the two top edges that meet
//! it) rounded at r5. Raising the block top carries the junction's toroidal
//! band up the wall; it reaches the boss's top rim after 4.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_io::arena_io::serialize_solid;
use remus_operations::RefusalKind;
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::compound_ops::fuse_solids;
use remus_operations::heal::unify_faces_checked;
use remus_operations::measure::solid_volume;
use remus_operations::prepared_move::PreparedFaceMove;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::move_faces;
use remus_operations::resize_blend::resize_blend_failure_code;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::{face_vertices, solid_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-6
}

fn blended_union(topo: &mut Topology) -> SolidId {
    let boss = make_cylinder(topo, 6.0, 35.0).unwrap();
    let block = make_box(topo, 30.0, 18.0, 26.0).unwrap();
    let fused = fuse_solids(topo, &[boss, block]).unwrap();
    unify_faces_checked(topo, fused).unwrap();
    let junction: Vec<EdgeId> = solid_edges(topo, fused)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let data = topo.edge(edge).unwrap();
            let a = topo.vertex(data.start()).unwrap().point();
            let b = topo.vertex(data.end()).unwrap().point();
            let on_wall = near(a.x().hypot(a.y()), 6.0) && near(b.x().hypot(b.y()), 6.0);
            let on_top = near(a.z(), 26.0) && near(b.z(), 26.0);
            let seam = on_wall
                && near(a.x(), b.x())
                && near(a.y(), b.y())
                && a.z().max(b.z()) <= 26.0 + 1e-6
                && a.z().min(b.z()) < 1.0;
            let top_edge = on_top
                && ((near(a.x(), 0.0) && near(b.x(), 0.0))
                    || (near(a.y(), 0.0) && near(b.y(), 0.0)));
            seam || (on_wall && on_top) || top_edge
        })
        .collect();
    assert_eq!(junction.len(), 5);
    fillet_cascade(topo, fused, &junction, 5.0).unwrap().solid
}

/// The block's top: the one upward plane below the boss's cap.
fn block_top(topo: &Topology, solid: SolidId) -> FaceId {
    let tops: Vec<FaceId> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            topo.face(face)
                .unwrap()
                .effective_plane_normal()
                .is_some_and(|normal| normal.z() > 0.999)
                && face_vertices(topo, face)
                    .unwrap()
                    .iter()
                    .all(|&vertex| topo.vertex(vertex).unwrap().point().z() < 30.0)
        })
        .collect();
    assert_eq!(tops.len(), 1);
    tops[0]
}

#[test]
fn the_top_raised_into_the_boss_rim_refuses_as_a_limit() {
    for distance in [4.0, 6.0] {
        let mut topo = Topology::new();
        let solid = blended_union(&mut topo);
        let top = block_top(&topo, solid);
        let before = serialize_solid(&topo, solid).unwrap();

        let error = move_faces(&mut topo, solid, &[top], distance).unwrap_err();
        assert_eq!(
            error.refusal_kind(),
            RefusalKind::Limit,
            "{distance}: {error}"
        );
        assert_eq!(resize_blend_failure_code(&error), "resize-blend-failed");
        let text = error.to_string();
        // Each route still names its own refusal.
        assert!(text.contains("remove/rebuild failed ("), "{text}");
        assert!(
            text.contains("moving blend reaches fixed rim face"),
            "{text}"
        );
        assert_eq!(serialize_solid(&topo, solid).unwrap(), before);

        // The prepared move answers the same, word for word and in kind.
        let mut prepared_topo = Topology::new();
        let prepared_solid = blended_union(&mut prepared_topo);
        let prepared_top = block_top(&prepared_topo, prepared_solid);
        let mut prepared =
            PreparedFaceMove::prepare(&prepared_topo, prepared_solid, &[prepared_top]).unwrap();
        let prepared_error = prepared
            .move_faces(&mut prepared_topo, distance)
            .unwrap_err();
        assert_eq!(prepared_error.refusal_kind(), RefusalKind::Limit);
        assert_eq!(prepared_error.to_string(), text);
    }
}

#[test]
fn the_top_raised_short_of_the_boss_rim_builds() {
    let mut topo = Topology::new();
    let solid = blended_union(&mut topo);
    let top = block_top(&topo, solid);
    let before = solid_volume(&topo, solid, 1e-3).unwrap();

    let moved = move_faces(&mut topo, solid, &[top], 3.9).unwrap();
    assert!(validate_solid(&topo, moved).unwrap().is_valid());
    let after = solid_volume(&topo, moved, 1e-3).unwrap();
    assert!(after > before, "{before} -> {after}");
    // The junction's toroidal band rode up the wall with the top.
    let band_top = solid_faces(&topo, moved)
        .unwrap()
        .into_iter()
        .filter(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Torus(_)))
        .flat_map(|face| face_vertices(&topo, face).unwrap())
        .map(|vertex| topo.vertex(vertex).unwrap().point().z())
        .fold(f64::NEG_INFINITY, f64::max);
    assert!(near(band_top, 34.9), "{band_top}");
}
