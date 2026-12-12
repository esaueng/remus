//! A boss whose foot is rounded right round, past half a turn, and a block
//! face rounded into it moved along its normal.
//!
//! A 62 × 46 × 34.5 block stands with a corner on the axis of an r22.5 boss
//! that shares its bottom plane, so three quarters of the boss stand clear
//! of the block. The boss's seams with the block's front and left faces, its
//! arc seam with the block top and the two top edges running into it are
//! rounded R2; every other edge, the boss's foot ring included, is rounded
//! R1, as a block-and-boss part is rounded in two fillet features.
//!
//! The foot ring's round spans about 270°. The rolling-ball engine built its
//! torus between the two short arcs the seam circles' end points pick, a
//! quarter turn the wrong way round, and the shell came out with that face
//! inside out; every rebuild of the foot refused. Moving the front face goes
//! through the whole blend group (remove to sharp, move, re-fillet), so it
//! refused too, at every distance.
//!
//! The oracle is independent of the move: the same part built from scratch
//! with the block reaching the new plane.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::mat::Mat4;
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

const BOSS: f64 = 22.5;
const BOTTOM: f64 = -12.0;
const TOP: f64 = 22.5;
const BOSS_TOP: f64 = 61.0;
const RIGHT: f64 = 62.0;
const BACK: f64 = 46.0;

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

/// The part with its front face on `y = front`.
fn part(topo: &mut Topology, front: f64) -> SolidId {
    let boss = make_cylinder(topo, BOSS, BOSS_TOP - BOTTOM).unwrap();
    transform_solid(topo, boss, &Mat4::translation(0.0, 0.0, BOTTOM)).unwrap();
    let block = make_box(topo, RIGHT, BACK - front, TOP - BOTTOM).unwrap();
    transform_solid(topo, block, &Mat4::translation(0.0, front, BOTTOM)).unwrap();
    let sharp = fuse_solids(topo, &[boss, block]).unwrap();
    unify_faces_checked(topo, sharp).unwrap();

    // R2: the boss's seams with the front and left faces, its arc with the
    // block top, and the top edges that run into it.
    let seam_x = BOSS.mul_add(BOSS, -front * front).sqrt();
    let r2 = edges_where(topo, sharp, |a, b| {
        let both = |f: &dyn Fn([f64; 3]) -> bool| f(a) && f(b);
        let up_to_top = a[2].max(b[2]) <= TOP + 1e-6;
        (up_to_top
            && (both(&|p| near(p[0], seam_x) && near(p[1], front))
                || both(&|p| near(p[0], 0.0) && near(p[1], BOSS))))
            || both(&|p| near(p[2], TOP) && near(p[0].hypot(p[1]), BOSS))
            || both(&|p| near(p[2], TOP) && near(p[1], front))
            || both(&|p| near(p[2], TOP) && near(p[0], 0.0))
    });
    // The boss's periodic seam may cut its top arc in two.
    assert!(r2.len() >= 5, "R2 edges: {}", r2.len());
    let rounded = fillet_cascade(topo, sharp, &r2, 2.0).unwrap().solid;

    // R1: every other block edge and the boss's foot ring.
    let r1 = edges_where(topo, rounded, |a, b| {
        let both = |f: &dyn Fn([f64; 3]) -> bool| f(a) && f(b);
        both(&|p| near(p[2], BOTTOM))
            || both(&|p| near(p[0], RIGHT) && (near(p[1], front) || near(p[1], BACK)))
            || both(&|p| near(p[0], 0.0) && near(p[1], BACK))
            || both(&|p| near(p[0], RIGHT) && near(p[2], TOP))
            || both(&|p| near(p[1], BACK) && near(p[2], TOP))
    });
    fillet_cascade(topo, rounded, &r1, 1.0).unwrap().solid
}

fn front_face(topo: &Topology, solid: SolidId, y: f64) -> Option<FaceId> {
    solid_faces(topo, solid).unwrap().into_iter().find(|&face| {
        let face = topo.face(face).unwrap();
        let FaceSurface::Plane { normal, d } = face.surface() else {
            return false;
        };
        face.effective_plane_normal().unwrap().y() < -0.999 && near(d / normal.y(), y)
    })
}

fn assert_boss_in_place(topo: &Topology, solid: SolidId, context: &str) {
    let axes: Vec<_> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter_map(|face| match topo.face(face).unwrap().surface() {
            FaceSurface::Cylinder(cylinder) if near(cylinder.radius(), BOSS) => {
                Some(cylinder.origin())
            }
            _ => None,
        })
        .collect();
    assert!(!axes.is_empty(), "{context}: boss wall gone");
    for origin in axes {
        assert!(
            near(origin.x(), 0.0) && near(origin.y(), 0.0),
            "{context}: boss axis moved to {origin:?}"
        );
    }
}

/// The foot ring's round is the torus the ball sweeps round the boss's
/// three quarters outside the block, and the part closes around it.
#[test]
fn the_foot_ring_rounds_past_half_a_turn() {
    let mut topo = Topology::new();
    let solid = part(&mut topo, 0.0);
    assert_eq!(validate_solid(&topo, solid).unwrap().error_count(), 0);
    let foot_ring = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            matches!(topo.face(face).unwrap().surface(),
                FaceSurface::Torus(torus)
                    if near(torus.major_radius(), BOSS - 1.0) && near(torus.minor_radius(), 1.0))
        })
        .count();
    assert_eq!(foot_ring, 1, "one foot-ring round");
    assert_boss_in_place(&topo, solid, "built");
}

/// The front face moves out past the boss's seam by up to 20 mm and in by
/// 10 mm. The boss keeps its axis, every round is re-solved, and the part is
/// the one built at the new plane.
#[test]
fn the_front_face_moves_with_the_boss_in_place() {
    for distance in [20.0, 6.0, -10.0] {
        let context = format!("move by {distance}");
        let mut topo = Topology::new();
        let solid = part(&mut topo, 0.0);
        let front = front_face(&topo, solid, 0.0).expect("front face");
        let moved = move_faces(&mut topo, solid, &[front], distance)
            .unwrap_or_else(|error| panic!("{context} refused: {error}"));
        assert_eq!(
            validate_solid(&topo, moved).unwrap().error_count(),
            0,
            "{context}"
        );
        assert_boss_in_place(&topo, moved, &context);
        assert!(front_face(&topo, moved, -distance).is_some(), "{context}");

        let mut reference_topo = Topology::new();
        let reference = part(&mut reference_topo, -distance);
        // As many faces as the part built there: with the front face 10 in,
        // the top edge's R2 band touches the block top and the front seam's
        // round together and keeps that run as an exact torus (#2298), a
        // face the part at the original plane does not have.
        assert_eq!(
            solid_faces(&topo, moved).unwrap().len(),
            solid_faces(&reference_topo, reference).unwrap().len(),
            "{context}"
        );
        let expected = solid_volume(&reference_topo, reference, 0.01).unwrap();
        let actual = solid_volume(&topo, moved, 0.01).unwrap();
        assert!(
            (actual - expected).abs() <= 1e-6 * expected,
            "{context}: volume {actual}, the part built there has {expected}"
        );
    }
}
