//! The rigid blend translation never carries a boss wall (esaueng/remus#2018).
//!
//! A block face rounded into an r6 boss, with the boss's arc seam on the
//! block top rounded too: the boss wall is tangent to both rounds along
//! rulings and arcs, so it used to read as one more blend of the face's
//! tangent chain, and the translation moved it with the face. A wall that
//! subtends a half turn or more is a support, never a blend: the translation
//! must now stop at it and refuse.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use super::*;
use crate::primitives::{make_box, make_cylinder};

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-6
}

fn rounded_boss(topo: &mut Topology) -> SolidId {
    let boss = make_cylinder(topo, 6.0, 28.0).unwrap();
    let block = make_box(topo, 30.0, 18.0, 24.0).unwrap();
    let fused = crate::compound_ops::fuse_solids(topo, &[boss, block]).unwrap();
    crate::heal::unify_faces_checked(topo, fused).unwrap();
    let seams: Vec<EdgeId> = remus_topology::explorer::solid_edges(topo, fused)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let data = topo.edge(edge).unwrap();
            let a = topo.vertex(data.start()).unwrap().point();
            let b = topo.vertex(data.end()).unwrap().point();
            let vertical = near(a.x(), 6.0)
                && near(b.x(), 6.0)
                && near(a.y(), 0.0)
                && near(b.y(), 0.0)
                && a.z().max(b.z()) <= 24.0 + 1e-6;
            let arc = near(a.z(), 24.0)
                && near(b.z(), 24.0)
                && near(a.x().hypot(a.y()), 6.0)
                && near(b.x().hypot(b.y()), 6.0);
            vertical || arc
        })
        .collect();
    assert_eq!(seams.len(), 2);
    crate::blend_ops::fillet_cascade(topo, fused, &seams, 1.0)
        .unwrap()
        .solid
}

#[test]
fn the_translation_refuses_rather_than_carry_the_boss() {
    let mut topo = Topology::new();
    let solid = rounded_boss(&mut topo);
    let front = remus_topology::explorer::solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| {
            topo.face(face)
                .unwrap()
                .effective_plane_normal()
                .is_some_and(|normal| normal.y() < -0.999)
        })
        .unwrap();
    let boss = remus_topology::explorer::solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| {
            matches!(topo.face(face).unwrap().surface(),
                FaceSurface::Cylinder(cylinder) if near(cylinder.radius(), 6.0))
        })
        .unwrap();
    let adjacency = solid_adjacency(&topo, solid).unwrap();
    assert!(!is_local_blend_face(&topo, &adjacency, boss).unwrap());

    let error = move_translation_invariant_blend_region(&mut topo, solid, &[front], 5.0)
        .err()
        .expect("the translation must not carry the boss");
    assert!(
        error.to_string().contains("non-invariant"),
        "unexpected refusal: {error}"
    );
}
