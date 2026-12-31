//! [`close_faces`] on faces of its caller: what it reports of those it
//! cannot use, and that it leaves the arena alone where it refuses.
#![cfg(not(target_arch = "wasm32"))]
#![allow(clippy::unwrap_used, clippy::expect_used)]

use remus_math::vec::{Point3, Vec3};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::make_box;
use remus_operations::solidify::{CloseOptions, CloseRefusal, close_faces};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::builder::make_planar_face;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceId;

/// The faces of a block of 960, each with its own edges, moved by `by`.
/// Bottom, top and the four sides.
fn block(topo: &mut Topology, by: Vec3) -> Vec<FaceId> {
    let p = |i: usize| {
        let pick = |bit: usize, size: f64| if i & bit == 0 { 0.0 } else { size };
        Point3::new(pick(1, 12.0), pick(2, 10.0), pick(4, 8.0)) + by
    };
    [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [1, 3, 7, 5],
        [3, 2, 6, 7],
        [2, 0, 4, 6],
    ]
    .iter()
    .map(|corners| make_planar_face(topo, &corners.map(p), 1e-7).unwrap())
    .collect()
}

fn origin() -> Vec3 {
    Vec3::new(0.0, 0.0, 0.0)
}

#[test]
fn faces_become_a_solid_and_stay_as_they_are() {
    let mut topo = Topology::new();
    let faces = block(&mut topo, origin());
    let closed = close_faces(&mut topo, &faces, CloseOptions::new(0.01)).unwrap();
    assert_eq!((closed.solids.len(), closed.loose.len()), (1, 0));
    assert_eq!(
        [closed.open_edges, closed.openings, closed.new_faces],
        [0; 3]
    );
    let solid = closed.solids[0];
    assert!(validate_solid(&topo, solid).unwrap().is_valid());
    assert!((solid_volume(&topo, solid, 0.1).unwrap() - 960.0).abs() < 1e-9);
    let made = solid_faces(&topo, solid).unwrap();
    assert!(faces.iter().all(|face| !made.contains(face)));
    // Read again they give the same.
    let again = close_faces(&mut topo, &faces, CloseOptions::new(0.01)).unwrap();
    assert_eq!(again.solids.len(), 1);
}

#[test]
fn faces_no_solid_uses_are_handed_back() {
    let mut topo = Topology::new();
    let mut faces = block(&mut topo, origin());
    let beside = block(&mut topo, Vec3::new(30.0, 0.0, 0.0));
    faces.extend(&beside[..2]);
    // One solid is there, so nothing is covered.
    let options = CloseOptions::new(0.01).with_max_openings(16);
    let closed = close_faces(&mut topo, &faces, options).unwrap();
    assert_eq!(closed.solids.len(), 1);
    assert_eq!(closed.loose, beside[..2]);
    assert_eq!(
        [closed.open_edges, closed.openings, closed.new_faces],
        [8, 0, 0]
    );
}

/// A sheet is no opening: covering it would only lay a second one on it.
#[test]
fn flat_sheets_are_not_covered() {
    let mut topo = Topology::new();
    let faces = block(&mut topo, origin());
    let options = CloseOptions::new(0.01).with_max_openings(16);
    let closed = close_faces(&mut topo, &faces[..1], options).unwrap();
    assert_eq!((closed.solids.len(), closed.loose.len()), (0, 1));
    assert_eq!(
        [closed.open_edges, closed.openings, closed.new_faces],
        [4, 0, 0]
    );
    let none = close_faces(&mut topo, &[], options).unwrap();
    assert_eq!((none.solids.len(), none.loose.len()), (0, 0));
}

#[test]
fn a_refusal_leaves_the_arena_as_it_was() {
    let mut topo = Topology::new();
    let mut faces = block(&mut topo, origin());
    faces.remove(1);
    let mut other = block(&mut topo, Vec3::new(30.0, 0.0, 0.0));
    other.remove(1);
    faces.extend(other);
    let solids = topo.solids().iter().count();
    let live = topo.faces().iter().count();
    let options = CloseOptions::new(0.01).with_max_openings(1);
    let refused = close_faces(&mut topo, &faces, options).unwrap_err();
    assert!(matches!(
        refused,
        CloseRefusal::TooManyOpenings { found: 2, limit: 1 }
    ));
    for tolerance in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let refused = close_faces(&mut topo, &faces, CloseOptions::new(tolerance));
        assert!(matches!(
            refused,
            Err(CloseRefusal::InvalidTolerance { .. })
        ));
    }
    assert_eq!(topo.solids().iter().count(), solids);
    assert_eq!(topo.faces().iter().count(), live);
}

/// The faces of a whole solid share their edges already.
#[test]
fn faces_that_share_their_edges_keep_them_apart_from_another_copy() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 12.0, 10.0, 8.0).unwrap();
    let faces = solid_faces(&topo, solid).unwrap();
    let closed = close_faces(&mut topo, &faces, CloseOptions::new(0.01)).unwrap();
    assert_eq!(closed.solids.len(), 1);
    assert_ne!(closed.solids[0], solid);
    assert_eq!(solid_faces(&topo, solid).unwrap(), faces);
}
