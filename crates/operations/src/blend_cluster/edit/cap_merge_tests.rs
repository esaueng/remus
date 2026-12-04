//! Oracles for the end-cap merge filter ([`super::caps_and_continued_face`])
//! behind the merged-copy retry (review of #2132): only a group made of the
//! named caps and the one face they continue, every cap on that face's exact
//! plane up to rounding, is merged; no other face of the body changes.
//!
//! The body is two boxes fused side by side, so the top is several coplanar
//! faces (all but one read as caps), with a pyramid over the far side whose apex
//! stands 5e-5 off it: its four faces lie within the general face merge's
//! tolerance of one plane, but not on one.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeSet;

use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::explorer::{solid_faces, solid_vertices};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use super::caps_and_continued_face;
use crate::boolean::{BooleanOp, boolean};
use crate::heal::{unify_faces_with_history, unify_faces_with_history_selecting};
use crate::primitives::make_convex_hull;

const APEX: f64 = 20.0 + 5e-5;

/// The box `[x, x + 10] × [0, 20] × [0, 5]` as the hull of its corners and
/// `extra`.
fn block(topo: &mut Topology, x: f64, extra: &[Point3]) -> SolidId {
    let mut corners: Vec<Point3> = (0..8)
        .map(|k| {
            Point3::new(
                x + 10.0 * f64::from(k & 1),
                20.0 * f64::from((k >> 1) & 1),
                5.0 * f64::from((k >> 2) & 1),
            )
        })
        .collect();
    corners.extend_from_slice(extra);
    make_convex_hull(topo, &corners).unwrap()
}

/// Boxes `[0, 10] × [0, 20] × [0, 5]` and `[10, 20] × [0, 20] × [0, 5]`
/// fused, the second with a pyramid over its whole `x = 20` side.
fn body(topo: &mut Topology) -> SolidId {
    let left = block(topo, 0.0, &[]);
    let right = block(topo, 10.0, &[Point3::new(APEX, 10.0, 2.5)]);
    boolean(topo, BooleanOp::Fuse, left, right).unwrap()
}

fn max_x(topo: &Topology, solid: SolidId) -> f64 {
    solid_vertices(topo, solid)
        .unwrap()
        .into_iter()
        .map(|vertex| topo.vertex(vertex).unwrap().point().x())
        .fold(f64::NEG_INFINITY, f64::max)
}

/// The planar faces whose plane is `normal · p = d` within `1e-9`.
fn faces_on(topo: &Topology, solid: SolidId, axis: usize, d: f64) -> Vec<FaceId> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            if let FaceSurface::Plane { normal, d: at } = topo.face(face).unwrap().surface() {
                let n = [normal.x(), normal.y(), normal.z()];
                (n[axis] - 1.0).abs() < 1e-12 && (at - d).abs() < 1e-9
            } else {
                false
            }
        })
        .collect()
}

/// Every face of the pyramid: the planar faces not on a box side.
fn pyramid_faces(topo: &Topology, solid: SolidId) -> Vec<FaceId> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            let FaceSurface::Plane { normal, .. } = topo.face(face).unwrap().surface() else {
                return false;
            };
            [normal.x(), normal.y(), normal.z()]
                .iter()
                .all(|c| c.abs() < 1.0 - 1e-12)
        })
        .collect()
}

#[test]
fn a_whole_solid_merge_flattens_the_pyramid() {
    // The control: without the filter the general merge folds the pyramid
    // into the side it stands on.
    let mut topo = Topology::new();
    let solid = body(&mut topo);
    assert!((max_x(&topo, solid) - APEX).abs() < 1e-12);
    assert_eq!(pyramid_faces(&topo, solid).len(), 4);
    unify_faces_with_history(&mut topo, solid).unwrap();
    assert!(
        max_x(&topo, solid) < APEX - 1e-6,
        "the fixture no longer shows the flattening: max x {}",
        max_x(&topo, solid)
    );
}

#[test]
fn the_cap_merge_merges_the_cap_and_leaves_the_pyramid() {
    let mut topo = Topology::new();
    let solid = body(&mut topo);
    let top = faces_on(&topo, solid, 2, 5.0);
    assert!(top.len() >= 2, "the fused top is several coplanar faces");
    // Every top face but one read as a cap of that one.
    let caps: BTreeSet<usize> = top[1..].iter().map(|face| face.index()).collect();
    let history = unify_faces_with_history_selecting(&mut topo, solid, |topo, faces| {
        caps_and_continued_face(topo, faces, &caps, &BTreeSet::new())
    })
    .unwrap();
    assert!(history.faces_merged >= 1);
    assert_eq!(faces_on(&topo, solid, 2, 5.0).len(), 1, "the cap merged");
    assert_eq!(pyramid_faces(&topo, solid).len(), 4);
    assert!((max_x(&topo, solid) - APEX).abs() < 1e-12);
}

#[test]
fn faces_off_the_continued_plane_are_never_caps() {
    // Three of the pyramid's faces named as caps of the fourth: none lies
    // on its plane, so the filter declines their group and nothing merges.
    let mut topo = Topology::new();
    let solid = body(&mut topo);
    let caps: BTreeSet<usize> = pyramid_faces(&topo, solid)[1..]
        .iter()
        .map(|face| face.index())
        .collect();
    let history = unify_faces_with_history_selecting(&mut topo, solid, |topo, faces| {
        caps_and_continued_face(topo, faces, &caps, &BTreeSet::new())
    })
    .unwrap();
    assert_eq!(history.faces_merged, 0);
    assert_eq!(pyramid_faces(&topo, solid).len(), 4);
    assert!((max_x(&topo, solid) - APEX).abs() < 1e-12);
}

#[test]
fn a_group_without_a_named_cap_is_not_merged() {
    // The top's faces with none named: several continued faces, no cap.
    let mut topo = Topology::new();
    let solid = body(&mut topo);
    let top = faces_on(&topo, solid, 2, 5.0).len();
    assert!(top >= 2);
    let caps = BTreeSet::new();
    let history = unify_faces_with_history_selecting(&mut topo, solid, |topo, faces| {
        caps_and_continued_face(topo, faces, &caps, &BTreeSet::new())
    })
    .unwrap();
    assert_eq!(history.faces_merged, 0);
    assert_eq!(faces_on(&topo, solid, 2, 5.0).len(), top);
}

#[test]
fn the_merged_face_keeps_the_continued_face_s_plane() {
    // The caps' carriers are written a few roundings off the face they
    // continue, and come before it in shell order: the merge must still
    // keep the continued face's plane, not the first cap's.
    let mut topo = Topology::new();
    let solid = body(&mut topo);
    let top = faces_on(&topo, solid, 2, 5.0);
    assert!(top.len() >= 2);
    let (continued, caps) = top.split_last().unwrap();
    let FaceSurface::Plane { normal, d } = *topo.face(*continued).unwrap().surface() else {
        panic!("the top is a plane");
    };
    for &cap in caps {
        let tilted = remus_math::vec::Vec3::new(3e-16, normal.y(), normal.z());
        topo.face_mut(cap).unwrap().set_surface(FaceSurface::Plane {
            normal: tilted,
            d: d + 4.0 * f64::EPSILON * d.abs(),
        });
    }
    let caps: BTreeSet<usize> = caps.iter().map(|face| face.index()).collect();
    let history = unify_faces_with_history_selecting(&mut topo, solid, |topo, faces| {
        caps_and_continued_face(topo, faces, &caps, &BTreeSet::new())
    })
    .unwrap();
    assert!(history.faces_merged >= 1);
    let merged = faces_on(&topo, solid, 2, 5.0);
    assert_eq!(merged.len(), 1, "the caps merged");
    let FaceSurface::Plane {
        normal: merged_normal,
        d: merged_d,
    } = *topo.face(merged[0]).unwrap().surface()
    else {
        panic!("the merged top is a plane");
    };
    assert_eq!(
        (
            merged_normal.x(),
            merged_normal.y(),
            merged_normal.z(),
            merged_d
        ),
        (normal.x(), normal.y(), normal.z(), d),
        "the merged top took a cap's carrier"
    );
}
