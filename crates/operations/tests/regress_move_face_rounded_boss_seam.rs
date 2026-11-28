//! Moving a planar face whose rim is rounded into a separate boss
//! (esaueng/remus#2018).
//!
//! A 30 × 18 × 24 block fused with an r6, 28 tall boss on the origin; the
//! boss's vertical seam with the block's front face (y = 0) and its arc seam
//! with the block's top (z = 24) are rounded r1. The two rounds meet, so the
//! front face, the vertical round, the torus round and the boss wall are one
//! tangent chain. Before the fix, moving the front face came back `ok` with
//! the boss, its rounds and the face translated rigidly together: the boss
//! wall had been read as one more blend of the chain, because it is tangent
//! to both rounds.
//!
//! The move must leave the boss on its axis, extend or shorten the face to
//! where its new plane cuts the boss wall, and roll the rounds again there.
//! The oracle is independent of the move: the same model built from scratch
//! with the block already reaching the new plane, fused, and rounded on the
//! same two seams.
//!
//! The block's corner stands on the boss's axis, so the front face meets the
//! boss on the ruling where a primitive cylinder keeps its periodic seam;
//! the sharp move slides that corner off the seam, which the move first
//! relocates.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::mat::Mat4;
use remus_operations::blend_cluster::{recognize_blend_cluster, remove_blend_cluster};
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::compound_ops::fuse_solids;
use remus_operations::heal::unify_faces_checked;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::move_faces;
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

const RADIUS: f64 = 6.0;
const ROUND: f64 = 1.0;
const TOP: f64 = 24.0;

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-6
}

fn edges_where(
    topo: &Topology,
    solid: SolidId,
    keep: impl Fn([f64; 3], [f64; 3]) -> bool,
) -> Vec<EdgeId> {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let edge = topo.edge(edge).unwrap();
            let a = topo.vertex(edge.start()).unwrap().point();
            let b = topo.vertex(edge.end()).unwrap().point();
            keep([a.x(), a.y(), a.z()], [b.x(), b.y(), b.z()])
        })
        .collect()
}

/// The boss fused with a block whose front face lies on `y = front`, its
/// faces merged as the app does after a boolean.
fn sharp_model(topo: &mut Topology, front: f64) -> SolidId {
    let boss = make_cylinder(topo, RADIUS, 28.0).unwrap();
    let block = make_box(topo, 30.0, 18.0 - front, TOP).unwrap();
    if front != 0.0 {
        transform_solid(topo, block, &Mat4::translation(0.0, front, 0.0)).unwrap();
    }
    let fused = fuse_solids(topo, &[boss, block]).unwrap();
    unify_faces_checked(topo, fused).unwrap();
    fused
}

/// [`sharp_model`] with the boss's seams with the front face and the block
/// top rounded r1.
fn rounded_model(topo: &mut Topology, front: f64) -> SolidId {
    let sharp = sharp_model(topo, front);
    let seam_x = RADIUS.mul_add(RADIUS, -front * front).sqrt();
    let seams = edges_where(topo, sharp, |a, b| {
        // Not the boss's own periodic seam above the block.
        let vertical = near(a[0], seam_x)
            && near(b[0], seam_x)
            && near(a[1], front)
            && near(b[1], front)
            && a[2].max(b[2]) <= TOP + 1e-6;
        let arc = near(a[2], TOP)
            && near(b[2], TOP)
            && near(a[0].hypot(a[1]), RADIUS)
            && near(b[0].hypot(b[1]), RADIUS);
        vertical || arc
    });
    assert!(seams.len() >= 2, "both seams found, got {}", seams.len());
    fillet_cascade(topo, sharp, &seams, ROUND).unwrap().solid
}

/// The planar face with outward normal −y on the plane y = `y`.
fn front_face(topo: &Topology, solid: SolidId, y: f64) -> Option<FaceId> {
    solid_faces(topo, solid).unwrap().into_iter().find(|&face| {
        let face = topo.face(face).unwrap();
        let FaceSurface::Plane { normal, d } = face.surface() else {
            return false;
        };
        face.effective_plane_normal().unwrap().y() < -0.999 && near(d / normal.y(), y)
    })
}

/// Axis origins of every r6 cylinder face (the boss wall).
fn boss_axes(topo: &Topology, solid: SolidId) -> Vec<(f64, f64)> {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter_map(|face| match topo.face(face).unwrap().surface() {
            FaceSurface::Cylinder(cylinder) if near(cylinder.radius(), RADIUS) => {
                let origin = cylinder.origin();
                Some((origin.x(), origin.y()))
            }
            _ => None,
        })
        .collect()
}

fn assert_boss_in_place(topo: &Topology, solid: SolidId, context: &str) {
    let axes = boss_axes(topo, solid);
    assert!(!axes.is_empty(), "{context}: boss wall gone");
    for (x, y) in axes {
        assert!(
            near(x, 0.0) && near(y, 0.0),
            "{context}: boss axis moved to ({x}, {y})"
        );
    }
}

fn volume(topo: &Topology, solid: SolidId) -> f64 {
    solid_volume(topo, solid, 0.01).unwrap()
}

/// The front face moves; the boss stays; the rounds are re-solved where the
/// face now meets it: the result is the model built at the new plane.
#[test]
fn moving_the_front_face_re_solves_the_rounds_and_leaves_the_boss() {
    for distance in [5.0, 2.0, -3.0] {
        let context = format!("move by {distance}");
        let mut topo = Topology::new();
        let solid = rounded_model(&mut topo, 0.0);
        let front = front_face(&topo, solid, 0.0).expect("front face");
        let moved = move_faces(&mut topo, solid, &[front], distance)
            .unwrap_or_else(|error| panic!("{context} refused: {error}"));
        assert_eq!(
            validate_solid(&topo, moved).unwrap().error_count(),
            0,
            "{context}"
        );
        assert_boss_in_place(&topo, moved, &context);
        assert!(
            front_face(&topo, moved, -distance).is_some(),
            "{context}: no front face on y = {}",
            -distance
        );

        let mut reference_topo = Topology::new();
        let reference = rounded_model(&mut reference_topo, -distance);
        let expected = volume(&reference_topo, reference);
        let actual = volume(&topo, moved);
        assert!(
            (actual - expected).abs() <= 1e-6 * expected,
            "{context}: volume {actual}, the model built there has {expected}"
        );
    }
}

/// The rounds come off to the sharp parent exactly. The torus round lifts
/// the block's side face one ball radius above the block top along the
/// boss seam; that short seam piece has no image in the sharp body and is
/// dropped.
#[test]
fn the_rounds_come_off_to_the_sharp_parent() {
    let mut topo = Topology::new();
    let solid = rounded_model(&mut topo, 0.0);
    let front = front_face(&topo, solid, 0.0).unwrap();
    let cluster = recognize_blend_cluster(&topo, solid, front).unwrap();
    assert_eq!(cluster.members.len(), 2);
    let restoration = remove_blend_cluster(&mut topo, solid, &cluster).unwrap();
    assert_eq!(
        validate_solid(&topo, restoration.solid)
            .unwrap()
            .error_count(),
        0
    );

    let mut sharp_topo = Topology::new();
    let sharp = sharp_model(&mut sharp_topo, 0.0);
    let expected = volume(&sharp_topo, sharp);
    let actual = volume(&topo, restoration.solid);
    assert!(
        (actual - expected).abs() <= 1e-9 * expected,
        "sharp parent volume {actual}, the fused model has {expected}"
    );
    assert_eq!(
        solid_faces(&topo, restoration.solid).unwrap().len(),
        solid_faces(&sharp_topo, sharp).unwrap().len()
    );
}

/// The sharp model's front face meets the boss on its periodic seam. The
/// move slides that corner round the wall, so the seam is moved clear first
/// and the face is re-limited exactly: the volume gained or lost is the
/// block's cross-section between the two planes outside the boss.
#[test]
fn the_sharp_front_face_moves_off_the_boss_seam() {
    for distance in [5.0, 2.0, -3.0_f64] {
        let context = format!("sharp move by {distance}");
        let mut topo = Topology::new();
        let solid = sharp_model(&mut topo, 0.0);
        let front = front_face(&topo, solid, 0.0).unwrap();
        let before = volume(&topo, solid);
        let moved = move_faces(&mut topo, solid, &[front], distance)
            .unwrap_or_else(|error| panic!("{context} refused: {error}"));
        assert_eq!(
            validate_solid(&topo, moved).unwrap().error_count(),
            0,
            "{context}"
        );
        assert_boss_in_place(&topo, moved, &context);
        // The boss's cross-section between the planes: ∫ sqrt(r² − y²) dy.
        let primitive = |y: f64| {
            0.5 * y.mul_add(
                RADIUS.mul_add(RADIUS, -y * y).sqrt(),
                RADIUS * RADIUS * (y / RADIUS).asin(),
            )
        };
        let (low, high) = if distance > 0.0 {
            (-distance, 0.0)
        } else {
            (0.0, -distance)
        };
        let inside_boss = primitive(high) - primitive(low);
        let slab = 30.0f64.mul_add(distance.abs(), -inside_boss) * TOP;
        let expected = distance.signum().mul_add(slab, before);
        let actual = volume(&topo, moved);
        assert!(
            (actual - expected).abs() <= 1e-6 * expected,
            "{context}: volume {actual}, expected {expected}"
        );
    }
}
