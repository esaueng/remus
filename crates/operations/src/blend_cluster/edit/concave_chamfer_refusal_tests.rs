//! Review of #2159: a boss resize through a group read only through a
//! concave chamfer band (a chamfered boss foot) keeps the refusal the resize
//! had before such bevels were read, unless the group's own refusal is a
//! typed limit.
//!
//! Before this change, the filling cone was no blend and the group route
//! declined, so the partial-wall path's refusal was the answer. "Main's
//! refusal" is therefore the same resize with a group route that declines
//! (`resize_cylindrical_face_with(.., |_| Ok(None))`), on its own arena.
//!
//! The part is a 40 × 40 × 10 block with an r6 boss standing on its `x_min`
//! side (axis at `(0, 20)`), the foot bevelled 3. Grown to r18.25 or more,
//! the wall comes within 3 of the `y` sides and the bevel no longer fits on
//! the block top: the group's re-chamfer fails without proving the diameter
//! impossible, and the plain resize returns main's refusal byte for byte,
//! with the arena as main leaves it. The corner part, shrunk to r1.75,
//! meets the proven wall limit, which still replaces main's refusal.
//!
//! A prepared cylinder edit (`PreparedGroupEdit::prepare_cylinder`) answers
//! its commits, plain and journaled, and its frames as the unprepared calls
//! do: main's refusal, the arena unchanged.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::mat::Mat4;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use super::{Gate, build_cylinder, holds_concave_chamfer, support_group_merging};
use crate::blend_cluster::PreparedGroupEdit;
use crate::journal_ops::{
    commit_prepared_group_edit_journaled, resize_cylindrical_face_journaled,
    resize_cylindrical_face_journaled_with,
};
use crate::push_pull::{resize_cylindrical_face, resize_cylindrical_face_with};
use crate::{OperationsError, RefusalKind};

/// A 40 × 40 × 10 block with a boss of `radius` standing at `centre`, 25
/// high, fused and unified, its foot ring bevelled `chamfer`.
fn part(topo: &mut Topology, centre: (f64, f64), radius: f64, chamfer: f64) -> SolidId {
    let block = crate::primitives::make_box(topo, 40.0, 40.0, 10.0).unwrap();
    let boss = crate::primitives::make_cylinder(topo, radius, 25.0).unwrap();
    crate::transform::transform_solid(topo, boss, &Mat4::translation(centre.0, centre.1, 0.0))
        .unwrap();
    let body = crate::compound_ops::fuse_solids(topo, &[block, boss]).unwrap();
    crate::heal::unify_faces_checked(topo, body).unwrap();
    let ring: Vec<EdgeId> = solid_edges(topo, body)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(circle)
                if (circle.center().z() - 10.0).abs() < 1e-9
                    && (circle.radius() - radius).abs() < 1e-9)
        })
        .collect();
    assert!(!ring.is_empty(), "the foot ring");
    crate::blend_ops::chamfer_v2(topo, body, &ring, chamfer, chamfer)
        .unwrap()
        .solid
}

fn wall(topo: &Topology, solid: SolidId) -> FaceId {
    let walls: Vec<FaceId> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)))
        .collect();
    let [wall] = walls.as_slice() else {
        panic!("one boss wall, got {}", walls.len());
    };
    *wall
}

const EDGE: (f64, f64) = (0.0, 20.0);
const CORNER: (f64, f64) = (2.0, 3.0);

/// The refusal of the group route itself at `radius`, built on a private
/// copy: the group must hold a concave chamfer band.
fn group_refusal(centre: (f64, f64), chamfer: f64, radius: f64) -> OperationsError {
    let mut topo = Topology::new();
    let body = part(&mut topo, centre, 6.0, chamfer);
    let seed = wall(&topo, body);
    let (mut group, on_copy) = support_group_merging(&topo, body, seed)
        .unwrap()
        .expect("a group on the boss wall");
    assert!(
        holds_concave_chamfer(&group.cluster),
        "a concave chamfer band"
    );
    assert!(!group.merged);
    let work = std::mem::take(&mut group.work);
    match build_cylinder(&group, work, on_copy, radius, Gate::current()) {
        Ok(_) => panic!("the group builds at r{radius}"),
        Err(error) => error,
    }
}

#[test]
fn an_unproven_group_failure_keeps_mains_refusal() {
    for radius in [18.25, 21.25] {
        let group = group_refusal(EDGE, 3.0, radius);
        assert_ne!(
            group.refusal_kind(),
            RefusalKind::Limit,
            "r{radius}: {group}"
        );

        // Plain resize.
        let mut topo = Topology::new();
        let body = part(&mut topo, EDGE, 6.0, 3.0);
        let face = wall(&topo, body);
        let before = format!("{:?}", topo.to_image());
        let mut main = topo.clone();
        let got = resize_cylindrical_face(&mut topo, body, face, radius).unwrap_err();
        let want =
            resize_cylindrical_face_with(&mut main, body, face, radius, |_| Ok(None)).unwrap_err();
        assert_eq!(format!("{got:?}"), format!("{want:?}"), "r{radius}");
        assert_eq!(format!("{:?}", topo.to_image()), before, "r{radius}: arena");
        assert_eq!(
            format!("{:?}", main.to_image()),
            before,
            "r{radius}: main's arena"
        );

        // Journaled resize.
        let mut topo = Topology::new();
        let body = part(&mut topo, EDGE, 6.0, 3.0);
        let face = wall(&topo, body);
        let before = format!("{:?}", topo.to_image());
        let mut main = topo.clone();
        let got = resize_cylindrical_face_journaled(&mut topo, body, face, radius).unwrap_err();
        let want =
            resize_cylindrical_face_journaled_with(&mut main, body, face, radius, |_| Ok(None))
                .unwrap_err();
        assert_eq!(
            format!("{got:?}"),
            format!("{want:?}"),
            "r{radius} journaled"
        );
        assert_eq!(
            format!("{:?}", topo.to_image()),
            before,
            "r{radius} journaled: arena"
        );
    }
}

#[test]
fn prepared_commits_and_frames_keep_mains_refusal() {
    for radius in [18.25, 21.25] {
        let mut topo = Topology::new();
        let body = part(&mut topo, EDGE, 6.0, 3.0);
        let face = wall(&topo, body);
        let before = format!("{:?}", topo.to_image());
        let mut main = topo.clone();
        let want =
            resize_cylindrical_face_with(&mut main, body, face, radius, |_| Ok(None)).unwrap_err();
        let mut main = topo.clone();
        let want_journaled =
            resize_cylindrical_face_journaled_with(&mut main, body, face, radius, |_| Ok(None))
                .unwrap_err();

        let prepared = PreparedGroupEdit::prepare_cylinder(&topo, body, face).unwrap();
        let frame = prepared.preview(&mut topo, radius).unwrap_err();
        assert_eq!(format!("{frame:?}"), format!("{want:?}"), "r{radius} frame");
        assert_eq!(
            format!("{:?}", topo.to_image()),
            before,
            "r{radius} frame: arena"
        );
        let got = prepared.commit(&mut topo, radius).unwrap_err();
        assert_eq!(format!("{got:?}"), format!("{want:?}"), "r{radius} commit");
        assert_eq!(
            format!("{:?}", topo.to_image()),
            before,
            "r{radius} commit: arena"
        );
        let got = commit_prepared_group_edit_journaled(&mut topo, &prepared, radius).unwrap_err();
        assert_eq!(
            format!("{got:?}"),
            format!("{want_journaled:?}"),
            "r{radius} journaled commit"
        );
        assert_eq!(
            format!("{:?}", topo.to_image()),
            before,
            "r{radius} journaled commit: arena"
        );
    }
}

#[test]
fn a_proven_wall_limit_still_answers() {
    let radius = 1.75;
    let group = group_refusal(CORNER, 2.0, radius);
    assert_eq!(group.refusal_kind(), RefusalKind::Limit, "{group}");
    let mut topo = Topology::new();
    let body = part(&mut topo, CORNER, 6.0, 2.0);
    let face = wall(&topo, body);
    let got = resize_cylindrical_face(&mut topo, body, face, radius).unwrap_err();
    assert_eq!(format!("{got:?}"), format!("{group:?}"));
    assert_eq!(got.refusal_kind(), RefusalKind::Limit);
    let prepared = PreparedGroupEdit::prepare_cylinder(&topo, body, face).unwrap();
    let got = prepared.commit(&mut topo, radius).unwrap_err();
    assert_eq!(format!("{got:?}"), format!("{group:?}"), "prepared commit");
}
