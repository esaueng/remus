//! The fold detector read sound faces as folded (#2280).
//!
//! `remove_folded_uniform_l_prism_region` calls a planar face folded when its
//! boundary encloses no area along its normal. It measured that area on one
//! vertex per edge, so a disc bounded by one closed circle (a cylinder's cap)
//! enclosed nothing, and a closed cylinder refused as an unqualified fold.
//! Its area threshold also became an absolute 1e-7 below one unit, so every
//! face of a 1e-4 cube read as folded. Neither body folds: the remover must
//! hand each back unchanged.

#![allow(clippy::unwrap_used, clippy::expect_used, missing_docs)]

use remus_offset::remove_folded_uniform_l_prism_region;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_topology::Topology;
use remus_topology::solid::SolidId;

fn assert_unchanged(topo: &mut Topology, solid: SolidId, what: &str) {
    let removal = remove_folded_uniform_l_prism_region(topo, solid, 1e-7, &[]).expect(what);
    assert_eq!(removal.solid, solid, "{what}");
    assert!(removal.removed_faces.is_empty(), "{what}");
}

#[test]
fn a_cylinder_with_circle_caps_is_not_folded() {
    for s in [1e-3, 1.0, 1e3] {
        let mut topo = Topology::new();
        let c = make_cylinder(&mut topo, 5.0 * s, 10.0 * s).unwrap();
        assert_unchanged(&mut topo, c, &format!("cylinder at {s}"));
    }
}

#[test]
fn a_small_cube_is_not_folded() {
    for s in [1e-4, 1e-3, 1.0] {
        let mut topo = Topology::new();
        let b = make_box(&mut topo, s, s, s).unwrap();
        assert_unchanged(&mut topo, b, &format!("cube at {s}"));
    }
}
