//! Face normals against the loops that bound them and against the material.
//!
//! Bodies the kernel builds agree with themselves on every surface kind.
//! Turning a stored reversal flag makes one face contradict nothing but the
//! shape: its normal and its loops turn together, so only its neighbours and
//! the material can tell.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::mat::Mat4;
use remus_operations::blend_ops::fillet_v2;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::face_sense::{
    InwardFaces, JoinedEdges, LoopSense, face_loop_sense, inward_faces, inward_faces_joined,
};
use remus_operations::primitives::{make_box, make_cone, make_cylinder, make_sphere, make_torus};
use remus_operations::shell_op::shell;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::builder::{make_face_from_wire, make_polygon_wire};
use remus_topology::edge::EdgeId;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};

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
    let rounded = fillet_v2(&mut topo, cube, &edges, 2.0).unwrap().solid;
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
    let turn = |topo: &mut Topology, faces: &[FaceId]| {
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

/// Fins 1 thick and 1 apart, 1000 long: a step sized by an edge's length
/// passes the next fin, whose two sides then stand for the face's own.
#[test]
fn thin_walls_and_gaps_do_not_mislead_whichever_face_comes_first() {
    let mut topo = Topology::new();
    let mut fins = make_box(&mut topo, 1000.0, 7.0, 25.0).unwrap();
    for y in [1.0, 3.0, 5.0] {
        let slot = make_box(&mut topo, 1020.0, 1.0, 30.0).unwrap();
        transform_solid(&mut topo, slot, &Mat4::translation(-10.0, y, 5.0)).unwrap();
        fins = boolean(&mut topo, BooleanOp::Cut, fins, slot).unwrap();
    }
    let mut faces = solid_faces(&topo, fins).unwrap();
    for _ in 0..faces.len() {
        faces.rotate_left(1);
        let shell = topo.add_shell(Shell::new(faces.clone()).unwrap());
        let solid = topo.add_solid(Solid::new(shell, vec![]));
        assert_eq!(inward_faces(&topo, solid).unwrap(), InwardFaces::default());
    }
}

/// Six squares that share no edge. The pairs of edges that lie on each other
/// relate the faces as a shared edge would, whichever way each runs.
#[test]
fn faces_joined_by_edges_of_their_own_are_related() {
    let mut topo = Topology::new();
    let cube = make_box(&mut topo, 4.0, 4.0, 4.0).unwrap();
    let mut squares = Vec::new();
    for face in solid_faces(&topo, cube).unwrap() {
        let corners = remus_check::util::face_trim_outer_polygon(&topo, face).unwrap();
        let wire = make_polygon_wire(&mut topo, &corners, 1e-7).unwrap();
        squares.push(make_face_from_wire(&mut topo, wire).unwrap());
    }
    let shell = topo.add_shell(Shell::new(squares.clone()).unwrap());
    let solid = topo.add_solid(Solid::new(shell, vec![]));

    let ends = |topo: &Topology, edge: EdgeId| {
        let edge = topo.edge(edge).unwrap();
        [edge.start(), edge.end()].map(|v| topo.vertex(v).unwrap().point())
    };
    let edges = solid_edges(&topo, solid).unwrap();
    assert_eq!(edges.len(), 24);
    let near = |a: [_; 2], b: [_; 2]| {
        let [p, q]: [remus_math::vec::Point3; 2] = a;
        let [r, s]: [remus_math::vec::Point3; 2] = b;
        (p - r).length() < 1e-9 && (q - s).length() < 1e-9
    };
    let mut joined = Vec::new();
    for (i, &a) in edges.iter().enumerate() {
        for &b in &edges[i + 1..] {
            let (at, [from, to]) = (ends(&topo, a), ends(&topo, b));
            for (same_way, other) in [(true, [from, to]), (false, [to, from])] {
                if near(at, other) {
                    joined.push(JoinedEdges {
                        edges: [a, b],
                        same_way,
                    });
                }
            }
        }
    }
    assert_eq!(joined.len(), 12);

    let turned = |topo: &mut Topology, face: FaceId| {
        let reversed = topo.face(face).unwrap().is_reversed();
        topo.face_mut(face).unwrap().set_reversed(!reversed);
    };
    let found = inward_faces_joined(&topo, solid, &joined).unwrap();
    assert_eq!(found, InwardFaces::default());
    for &face in &squares {
        turned(&mut topo, face);
        for pairs in [&joined[..], &[]] {
            let found = inward_faces_joined(&topo, solid, pairs).unwrap();
            assert_eq!((found.inward, found.undecided), (vec![face], vec![]));
        }
        turned(&mut topo, face);
    }
    // A pair stated the wrong way round contradicts the others, and each face
    // is then placed by itself.
    joined[0].same_way = !joined[0].same_way;
    let found = inward_faces_joined(&topo, solid, &joined).unwrap();
    assert_eq!(found, InwardFaces::default());
}
