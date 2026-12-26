//! Face normals against the loops that bound them and against the material.
//!
//! Bodies the kernel builds agree with themselves on every surface kind.
//! Turning a stored reversal flag makes one face contradict nothing but the
//! shape: its normal and its loops turn together, so only its neighbours and
//! the material can tell.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::mat::Mat4;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::face_sense::{InwardFaces, LoopSense, face_loop_sense, inward_faces};
use remus_operations::fillet::fillet_rolling_ball;
use remus_operations::primitives::{make_box, make_cone, make_cylinder, make_sphere, make_torus};
use remus_operations::shell_op::shell;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

fn bored_block(topo: &mut Topology) -> SolidId {
    let block = make_box(topo, 60.0, 40.0, 20.0).unwrap();
    let drill = make_cylinder(topo, 6.0, 30.0).unwrap();
    transform_solid(topo, drill, &Mat4::translation(30.0, 20.0, -5.0)).unwrap();
    boolean(topo, BooleanOp::Cut, block, drill).unwrap()
}

fn assert_outward(topo: &Topology, solid: SolidId, name: &str) {
    for face in solid_faces(topo, solid).unwrap() {
        assert_ne!(
            face_loop_sense(topo, face).unwrap(),
            LoopSense::Contradicts,
            "{name}: {face:?}"
        );
    }
    assert_eq!(inward_faces(topo, solid).unwrap().inward, [], "{name}");
}

#[test]
fn kernel_bodies_agree_with_themselves() {
    let mut topo = Topology::new();
    let bored = bored_block(&mut topo);
    let cone = make_cone(&mut topo, 5.0, 2.0, 8.0).unwrap();
    let ball = make_sphere(&mut topo, 4.0, 16).unwrap();
    let ring = make_torus(&mut topo, 10.0, 3.0, 16).unwrap();
    let cube = make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();
    let hollow = shell(&mut topo, cube, 3.0, &[]).unwrap();
    let cube = make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();
    let edges: Vec<_> = solid_edges(&topo, cube)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let edge = topo.edge(edge).unwrap();
            let [a, b] = [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap().point());
            (a.z() - b.z()).abs() > 1.0
        })
        .collect();
    let rounded = fillet_rolling_ball(&mut topo, cube, &edges, 2.0).unwrap();
    for (name, solid) in [
        ("bored block", bored),
        ("cone", cone),
        ("ball", ball),
        ("ring", ring),
        ("hollow cube", hollow),
        ("rounded cube", rounded),
    ] {
        assert_outward(&topo, solid, name);
        // The shapes that decide every face leave none undecided.
        if name != "ring" {
            assert_eq!(
                inward_faces(&topo, solid).unwrap(),
                InwardFaces::default(),
                "{name}"
            );
        }
    }
}

#[test]
fn a_turned_face_is_found_on_every_surface() {
    let mut topo = Topology::new();
    let bored = bored_block(&mut topo);
    let cone = make_cone(&mut topo, 5.0, 2.0, 8.0).unwrap();
    for solid in [bored, cone] {
        for face in solid_faces(&topo, solid).unwrap() {
            let reversed = topo.face(face).unwrap().is_reversed();
            topo.face_mut(face).unwrap().set_reversed(!reversed);
            let found = inward_faces(&topo, solid).unwrap();
            assert_eq!((found.inward, found.undecided), (vec![face], vec![]));
            topo.face_mut(face).unwrap().set_reversed(reversed);
        }
    }
}

/// A plane's normal alone turned: the loops no longer run about it.
#[test]
fn a_contradicted_loop_is_told_from_an_agreeing_one() {
    let mut topo = Topology::new();
    let solid = bored_block(&mut topo);
    let faces = solid_faces(&topo, solid).unwrap();
    let face = *faces
        .iter()
        .find(|&&face| topo.face(face).unwrap().surface().is_planar())
        .unwrap();
    let FaceSurface::Plane { normal, d } = *topo.face(face).unwrap().surface() else {
        panic!("planar face expected");
    };
    assert_eq!(face_loop_sense(&topo, face).unwrap(), LoopSense::Agrees);
    topo.face_mut(face)
        .unwrap()
        .set_surface(FaceSurface::Plane {
            normal: -normal,
            d: -d,
        });
    assert_eq!(
        face_loop_sense(&topo, face).unwrap(),
        LoopSense::Contradicts
    );
    assert_eq!(inward_faces(&topo, solid).unwrap().inward, [face]);
}

#[test]
fn a_body_turned_inside_out_and_a_void_wound_outward_are_found() {
    let mut topo = Topology::new();
    let cube = make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();
    let hollow = shell(&mut topo, cube, 3.0, &[]).unwrap();
    let void = topo.solid(hollow).unwrap().inner_shells()[0];
    let void = topo.shell(void).unwrap().faces().to_vec();
    let turn = |topo: &mut Topology, faces: &[remus_topology::face::FaceId]| {
        for &face in faces {
            let reversed = topo.face(face).unwrap().is_reversed();
            topo.face_mut(face).unwrap().set_reversed(!reversed);
        }
    };
    turn(&mut topo, &void);
    assert_eq!(inward_faces(&topo, hollow).unwrap().inward, void);
    turn(&mut topo, &void);
    let all = solid_faces(&topo, hollow).unwrap();
    turn(&mut topo, &all);
    assert_eq!(inward_faces(&topo, hollow).unwrap().inward, all);
}
