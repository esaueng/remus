//! Face normals against the loops that bound them and against the material.
//!
//! Bodies the kernel builds agree with themselves on every surface kind.
//! Turning a stored reversal flag makes one face contradict nothing but the
//! shape: its normal and its loops turn together, so only its neighbours and
//! the material can tell.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::TAU;

use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::blend_ops::fillet_v2;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::face_sense::{
    FaceTriangles, InwardFaces, JoinedEdges, LoopSense, TriangleSides, face_loop_sense,
    faces_folding_back, inward_by_few_faces, inward_faces, inward_faces_joined,
    look_out_of_their_own, run_through_others, separate_parts, sides_by_triangles,
};
use remus_operations::primitives::{make_box, make_cone, make_cylinder, make_sphere, make_torus};
use remus_operations::shell_op::shell;
use remus_operations::tessellate::{TriangleMesh, tessellate_solid_grouped_with_tolerance};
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

/// What the triangles tell with nobody else to ask.
fn tell(faces: &[FaceTriangles<'_>]) -> TriangleSides {
    sides_by_triangles(faces, &mut |_, points| vec![None; points.len()])
}

/// The triangles of each face of a solid, meshed together.
fn face_meshes(topo: &Topology, solid: SolidId, deflection: f64) -> Vec<TriangleMesh> {
    let (mesh, offsets) =
        tessellate_solid_grouped_with_tolerance(topo, solid, deflection, 0.5).unwrap();
    offsets
        .windows(2)
        .map(|range| TriangleMesh {
            positions: mesh.positions.clone(),
            normals: mesh.normals.clone(),
            indices: mesh.indices[range[0] as usize..range[1] as usize].to_vec(),
        })
        .collect()
}

fn asked<'a>(
    topo: &Topology,
    solid: SolidId,
    meshes: &'a [TriangleMesh],
    deflection: f64,
    known: impl Fn(usize) -> Option<bool>,
) -> Vec<FaceTriangles<'a>> {
    let faces = solid_faces(topo, solid).unwrap();
    assert_eq!(faces.len(), meshes.len());
    let one = |(place, (&face, mesh)): (usize, (&FaceId, &'a TriangleMesh))| {
        let is_planar = topo.face(face).unwrap().surface().is_planar();
        FaceTriangles {
            mesh,
            off: if is_planar { 0.0 } else { deflection },
            outward: known(place),
        }
    };
    faces.iter().zip(meshes).enumerate().map(one).collect()
}

/// A bored block, a ring, a hollow cube and a ball, at several sizes and far
/// out, as they are and turned, with nothing known and with one face known.
#[test]
fn triangles_tell_which_way_faces_look() {
    for scale in [1e-3, 1.0, 1e3] {
        for away in [0.0, 1e4] {
            let mut topo = Topology::new();
            let cube = make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();
            let bodies = [
                bored_block(&mut topo),
                make_torus(&mut topo, 10.0, 3.0, 16).unwrap(),
                shell(&mut topo, cube, 3.0, &[]).unwrap(),
                make_sphere(&mut topo, 4.0, 16).unwrap(),
            ];
            for solid in bodies {
                let place = Mat4::translation(away * scale, 0.0, -away * scale)
                    * Mat4::scale(scale, scale, scale);
                transform_solid(&mut topo, solid, &place).unwrap();
                let deflection = 0.05 * scale;
                let count = solid_faces(&topo, solid).unwrap().len();
                for outward in [true, false] {
                    let meshes = face_meshes(&topo, solid, deflection);
                    let told = |known: &dyn Fn(usize) -> Option<bool>| {
                        tell(&asked(&topo, solid, &meshes, deflection, known))
                    };
                    let all = TriangleSides {
                        outward: vec![Some(outward); count],
                        contradicted: false,
                    };
                    assert_eq!(told(&|_| None), all, "{scale} {away} {solid:?}");
                    assert_eq!(told(&|at| (at == 0).then_some(outward)), all);
                    if count > 1 && count != 12 {
                        let wrong = told(&|at| (at < 2).then_some(at == 0));
                        assert!(wrong.contradicted, "{solid:?}");
                    }
                    for face in solid_faces(&topo, solid).unwrap() {
                        topo.face_mut(face).unwrap().compose_orientation(true);
                    }
                }
            }
        }
    }
}

/// Triangles farther off than a ring is thick tell which way it looks, by
/// itself and as a void in a block, however thin it is.
#[test]
fn a_thin_ring_is_told_by_coarse_triangles() {
    for tube in [0.1, 1e-3, 1e-5] {
        let mut topo = Topology::new();
        let ring = make_torus(&mut topo, 10.0, tube, 16).unwrap();
        let void = make_torus(&mut topo, 10.0, tube, 16).unwrap();
        let block = make_box(&mut topo, 40.0, 40.0, 40.0).unwrap();
        transform_solid(&mut topo, block, &Mat4::translation(-20.0, -20.0, -20.0)).unwrap();
        let void = solid_faces(&topo, void).unwrap();
        for &face in &void {
            topo.face_mut(face).unwrap().compose_orientation(true);
        }
        let mut faces = solid_faces(&topo, block).unwrap();
        faces.extend(void);
        let shell = topo.add_shell(Shell::new(faces).unwrap());
        let hollow = topo.add_solid(Solid::new(shell, Vec::new()));
        for solid in [ring, hollow] {
            let count = solid_faces(&topo, solid).unwrap().len();
            for outward in [true, false] {
                for deflection in [0.5, 0.02] {
                    let meshes = face_meshes(&topo, solid, deflection);
                    let told = tell(&asked(&topo, solid, &meshes, deflection, |_| None));
                    assert_eq!(
                        told,
                        TriangleSides {
                            outward: vec![Some(outward); count],
                            contradicted: false,
                        },
                        "{tube} {deflection}"
                    );
                }
                for face in solid_faces(&topo, solid).unwrap() {
                    topo.face_mut(face).unwrap().compose_orientation(true);
                }
            }
        }
    }
}

/// A tube of `outer` flat walls outside and `inner` ones inside, as one mesh.
fn prism_tube((outer, radius): (u32, f64), (inner, bore): (u32, f64)) -> TriangleMesh {
    let mut mesh = TriangleMesh::default();
    for z in [0.0, 30.0] {
        for (count, radius) in [(outer, radius), (inner, bore)] {
            for step in 0..count {
                let (y, x) = (TAU * f64::from(step) / f64::from(count)).sin_cos();
                mesh.positions.push(Point3::new(radius * x, radius * y, z));
            }
        }
    }
    let level = outer + inner;
    let out = |step: u32| step % outer;
    let of_bore = |step: u32| outer + step % inner;
    for step in 0..outer {
        let (a, b) = (out(step), out(step + 1));
        mesh.indices
            .extend([a, b, b + level, a, b + level, a + level]);
    }
    for step in 0..inner {
        let (a, b) = (of_bore(step), of_bore(step + 1));
        mesh.indices
            .extend([a, b + level, b, a, a + level, b + level]);
    }
    // The ends, from one rim to the other by turns.
    let (mut i, mut j) = (0, 0);
    while i < outer || j < inner {
        let corners = if (i + 1) * inner <= (j + 1) * outer && i < outer || j == inner {
            i += 1;
            [out(i - 1), out(i), of_bore(j)]
        } else {
            j += 1;
            [of_bore(j), of_bore(j - 1), out(i)]
        };
        let [a, b, c] = corners;
        mesh.indices
            .extend([a, c, b, a + level, b + level, c + level]);
    }
    mesh
}

/// A void in a block whose faces do not start from equal points, so that no
/// one of them is known to go with another: only together they hold it.
#[test]
fn a_void_in_faces_that_are_not_related_is_told() {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();
    let void = make_box(&mut topo, 4.0, 5.0, 6.0).unwrap();
    transform_solid(&mut topo, void, &Mat4::translation(7.0, 6.0, 5.0)).unwrap();
    let mut meshes = face_meshes(&topo, block, 0.1);
    let of_block = meshes.len();
    meshes.extend(face_meshes(&topo, void, 0.1));
    let mut moved = 0.0;
    for (face, mesh) in meshes.iter_mut().enumerate() {
        // Only points of its own, those of the block moved by a hair.
        if face < of_block {
            moved += 1e-13;
        }
        let by = if face < of_block { moved } else { 0.0 };
        mesh.positions = mesh
            .indices
            .iter()
            .map(|&at| mesh.positions[at as usize])
            .map(|at| Point3::new(at.x(), at.y(), at.z() + by))
            .collect();
        mesh.indices = (0..).take(mesh.indices.len()).collect();
    }
    for void_outward in [false, true] {
        let one = |mesh| FaceTriangles {
            mesh,
            off: 0.0,
            outward: None,
        };
        let told = tell(&meshes.iter().map(one).collect::<Vec<_>>());
        let wanted: Vec<_> = (0..meshes.len())
            .map(|face| Some(face < of_block || void_outward))
            .collect();
        assert_eq!(told.outward, wanted);
        for mesh in &mut meshes[of_block..] {
            for corners in mesh.indices.chunks_exact_mut(3) {
                corners.swap(1, 2);
            }
        }
    }
}

/// The rims of a tube in unlike numbers of pieces: the walls inside come out
/// through those outside, and the volume may have the wrong sign.
#[test]
fn triangles_that_run_through_each_other_do_not_tell() {
    for (outer, inner, tells) in [(24, 24, true), (12, 48, false), (48, 12, true)] {
        let mesh = prism_tube((outer, 10.0), (inner, 9.99));
        for outward in [true, false] {
            let mut mesh = mesh.clone();
            if !outward {
                for corners in mesh.indices.chunks_exact_mut(3) {
                    corners.swap(1, 2);
                }
            }
            let face = FaceTriangles {
                mesh: &mesh,
                off: 0.4,
                outward: None,
            };
            let expected = tells.then_some(outward);
            assert_eq!(look_out_of_their_own(&[face]), expected, "{outer} {inner}");
            assert_eq!(tell(&[face]).outward, [expected]);
        }
    }
}

/// The void of a hollow block is a part, and so is a ring beside it; two
/// bodies joined along an edge of each are one.
#[test]
fn parts_share_a_vertex_or_a_joined_edge() {
    let mut topo = Topology::new();
    let cube = make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();
    let hollow = shell(&mut topo, cube, 3.0, &[]).unwrap();
    let ring = make_torus(&mut topo, 10.0, 3.0, 16).unwrap();
    let other = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    let mut faces = solid_faces(&topo, hollow).unwrap();
    faces.extend(solid_faces(&topo, ring).unwrap());
    faces.extend(solid_faces(&topo, other).unwrap());
    let parts = separate_parts(&topo, &faces, &[]).unwrap();
    let expected: Vec<usize> = [(0, 6), (1, 6), (2, 1), (3, 6)]
        .into_iter()
        .flat_map(|(part, count)| std::iter::repeat_n(part, count))
        .collect();
    assert_eq!(parts, expected);

    let edges = [hollow, other].map(|solid| solid_edges(&topo, solid).unwrap()[0]);
    let joined = JoinedEdges {
        edges,
        same_way: true,
    };
    let parts = separate_parts(&topo, &faces, &[joined]).unwrap();
    assert_eq!(parts[..12], expected[..12]);
    assert_eq!(parts[12], 2);
    assert!(
        parts[13..].iter().all(|&part| part == parts[0]),
        "{parts:?}"
    );
}

#[test]
fn one_face_turned_contradicts_its_neighbours_triangles() {
    let mut topo = Topology::new();
    let solid = bored_block(&mut topo);
    for face in solid_faces(&topo, solid).unwrap() {
        topo.face_mut(face).unwrap().compose_orientation(true);
        let meshes = face_meshes(&topo, solid, 0.05);
        let told = tell(&asked(&topo, solid, &meshes, 0.05, |_| None));
        assert!(!told.contradicted);
        let inward = told.outward.iter().filter(|&&side| side == Some(false));
        assert_eq!(inward.count(), 1, "{face:?}");
        topo.face_mut(face).unwrap().compose_orientation(true);
    }
}

/// No corner of a sound body folds back or runs through another face, and
/// whether others lie in its balls is told.
#[test]
fn regions_of_balls_are_held_against_the_rest() {
    let mut topo = Topology::new();
    let cube = make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();
    let edges = solid_edges(&topo, cube).unwrap();
    let rounded = fillet_v2(&mut topo, cube, &edges, 2.0).unwrap().solid;
    let ball = make_sphere(&mut topo, 4.0, 16).unwrap();
    let block = make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();
    transform_solid(&mut topo, block, &Mat4::translation(-10.0, -10.0, -3.0)).unwrap();
    let cap = boolean(&mut topo, BooleanOp::Intersect, ball, block).unwrap();
    for (solid, few) in [
        (rounded, false),
        (cap, true),
        (bored_block(&mut topo), false),
    ] {
        assert_eq!(faces_folding_back(&topo, solid, &[]).unwrap(), []);
        assert_eq!(
            inward_by_few_faces(&topo, &solid_faces(&topo, solid).unwrap()).unwrap(),
            few,
            "{solid:?}"
        );
        let meshes = face_meshes(&topo, solid, 0.05);
        let faces = asked(&topo, solid, &meshes, 0.05, |_| None);
        let all: Vec<usize> = (0..faces.len()).collect();
        assert!(!run_through_others(&faces, &all), "{solid:?}");
    }
    // Two blocks through each other, as if they were one body.
    let (one, other) = (
        make_box(&mut topo, 4.0, 4.0, 4.0).unwrap(),
        make_box(&mut topo, 2.0, 2.0, 9.0).unwrap(),
    );
    transform_solid(&mut topo, other, &Mat4::translation(1.0, 1.0, 1.0)).unwrap();
    let meshes = [face_meshes(&topo, one, 0.1), face_meshes(&topo, other, 0.1)].concat();
    let faces: Vec<FaceTriangles<'_>> = meshes
        .iter()
        .map(|mesh| FaceTriangles {
            mesh,
            off: 0.0,
            outward: None,
        })
        .collect();
    assert!(run_through_others(&faces, &[6, 7, 8, 9, 10, 11]));
}
