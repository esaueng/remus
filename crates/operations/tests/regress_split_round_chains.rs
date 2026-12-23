//! Editing a corner boss after the side round has turned the front and
//! back top edges into separate chains. Rounding both chains at once
//! during reconstruction used to refuse at their two-stripe corner.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::mat::Mat4;
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::compound_ops::fuse_solids;
use remus_operations::heal::unify_faces_checked;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::{move_faces, resize_cylindrical_face};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

const BOSS: f64 = 22.5;
const BOTTOM: f64 = 0.0;
const TOP: f64 = 24.0;
const BOSS_TOP: f64 = 83.5;
const RIGHT: f64 = 47.0;
const BACK: f64 = 65.0;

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
fn part(topo: &mut Topology, front: f64, radius: f64) -> SolidId {
    let boss = make_cylinder(topo, radius, BOSS_TOP - BOTTOM).unwrap();
    transform_solid(topo, boss, &Mat4::translation(0.0, 0.0, BOTTOM)).unwrap();
    let block = make_box(topo, RIGHT, BACK - front, TOP - BOTTOM).unwrap();
    transform_solid(topo, block, &Mat4::translation(0.0, front, BOTTOM)).unwrap();
    let sharp = fuse_solids(topo, &[boss, block]).unwrap();
    unify_faces_checked(topo, sharp).unwrap();

    // R2: the boss's seams with the front and left faces, its arc with the
    // block top, and the top edges that run into it.
    let seam_x = radius.mul_add(radius, -front * front).sqrt();
    let r2 = edges_where(topo, sharp, |a, b| {
        let both = |f: &dyn Fn([f64; 3]) -> bool| f(a) && f(b);
        let up_to_top = a[2].max(b[2]) <= TOP + 1e-6;
        (up_to_top
            && (both(&|p| near(p[0], seam_x) && near(p[1], front))
                || both(&|p| near(p[0], 0.0) && near(p[1], radius))))
            || both(&|p| near(p[2], TOP) && near(p[0].hypot(p[1]), radius))
            || both(&|p| near(p[2], TOP) && near(p[1], front))
            || both(&|p| near(p[2], TOP) && near(p[0], 0.0))
    });
    // The boss's periodic seam may cut its top arc in two.
    assert!(r2.len() >= 5, "R2 edges: {}", r2.len());

    let (seam, sides): (Vec<_>, Vec<_>) = r2.into_iter().partition(|&e| {
        let edge = topo.edge(e).unwrap();
        let a = topo.vertex(edge.start()).unwrap().point();
        let b = topo.vertex(edge.end()).unwrap().point();
        near(a.x().hypot(a.y()), radius) && near(b.x().hypot(b.y()), radius)
    });
    assert_eq!(sides.len(), 2);
    let mut solid = fillet_cascade(topo, sharp, &seam, 2.0).unwrap().solid;
    for (r, axis, value) in [
        (5., 2, BOSS_TOP),
        (4., 0, RIGHT),
        (2., 3, 0.),
        (2., 1, BACK),
    ] {
        let selection = edges_where(topo, solid, |a, b| {
            if axis == 2 {
                return near(a[2], value) && near(b[2], value);
            }
            if !near(a[2], TOP) || !near(b[2], TOP) {
                return false;
            }
            if axis == 3 {
                return (near(a[0], 0.) && near(b[0], 0.))
                    || (near(a[1], front) && near(b[1], front));
            }
            near(a[axis], value) && near(b[axis], value)
        });
        let built = fillet_cascade(topo, solid, &selection, r).unwrap();
        assert!(!built.is_partial);
        solid = built.solid;
    }
    solid
}

#[test]
fn offsets_and_resizes_keep_both_chains() {
    let mut topo = Topology::new();
    let solid = part(&mut topo, -5., BOSS);
    let faces = solid_faces(&topo, solid).unwrap();
    let front=*faces.iter().find(|&&f|matches!(topo.face(f).unwrap().surface(),FaceSurface::Plane{normal,d} if normal.y().abs()>0.999&&near(d.abs(),5.))).unwrap();
    let boss=*faces.iter().find(|&&f|matches!(topo.face(f).unwrap().surface(),FaceSurface::Cylinder(c) if near(c.radius(),BOSS))).unwrap();
    for (distance, radius) in [(1., BOSS), (12., BOSS), (0., 23.), (0., 25.), (0., 40.)] {
        let changed = if near(distance, 0.) {
            resize_cylindrical_face(&mut topo, solid, boss, radius)
        } else {
            move_faces(&mut topo, solid, &[front], distance)
        }
        .unwrap();
        assert_eq!(validate_solid(&topo, changed).unwrap().error_count(), 0);
        let reference = part(&mut topo, -5. - distance, radius);
        let expected = solid_volume(&topo, reference, 0.01).unwrap();
        let actual = solid_volume(&topo, changed, 0.01).unwrap();
        assert!(
            (expected - actual).abs() < expected * 1e-6,
            "{distance} {radius}: {expected} {actual}"
        );
        assert_eq!(
            solid_faces(&topo, changed).unwrap().len(),
            solid_faces(&topo, reference).unwrap().len()
        );
    }
}
