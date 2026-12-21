//! A piece floating in a cavity, read by the multi-region gate
//! (`components_are_disjoint_pieces_around`) and by strict validation on a
//! hand-assembled solid: a separate lump only when it stands in air, apart
//! from every other closed surface of the solid (review of #2827).

#![allow(clippy::unwrap_used, clippy::expect_used)]

use remus_math::mat::Mat4;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceId;
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};

use super::{BooleanOp, boolean, components_are_disjoint_pieces_around};

/// A cavity cut from the block.
#[derive(Clone, Copy)]
enum Cavity {
    /// A ball: centre and radius.
    Ball([f64; 3], f64),
    /// A box: least and greatest corners.
    Box([f64; 3], [f64; 3]),
}

/// A further piece of the outer shell.
#[derive(Clone, Copy)]
enum Piece {
    /// A ball: centre and radius.
    Ball([f64; 3], f64),
    /// A box: least and greatest corners.
    Box([f64; 3], [f64; 3]),
    /// A ball with a concentric ball cavity: centre, radius, cavity radius.
    HollowBall([f64; 3], f64, f64),
}

fn ball(topo: &mut Topology, c: [f64; 3], r: f64) -> SolidId {
    let s = crate::primitives::make_sphere(topo, r, 16).unwrap();
    crate::transform::transform_solid(topo, s, &Mat4::translation(c[0], c[1], c[2])).unwrap();
    s
}

fn block(topo: &mut Topology, lo: [f64; 3], hi: [f64; 3]) -> SolidId {
    let s = crate::primitives::make_box(topo, hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]).unwrap();
    crate::transform::transform_solid(topo, s, &Mat4::translation(lo[0], lo[1], lo[2])).unwrap();
    s
}

/// The block `[0, side]³` less `cavities` (cut one at a time, each a sealed
/// inner shell), with `pieces` added to its outer shell: the solid so
/// assembled, the outer shell's components (the block first) and the
/// cavities' faces.
fn assemble(
    topo: &mut Topology,
    side: f64,
    cavities: &[Cavity],
    pieces: &[Piece],
) -> (SolidId, Vec<Vec<FaceId>>, Vec<Vec<FaceId>>) {
    let mut hollow = block(topo, [0.0; 3], [side; 3]);
    for &cavity in cavities {
        let tool = match cavity {
            Cavity::Ball(c, r) => ball(topo, c, r),
            Cavity::Box(lo, hi) => block(topo, lo, hi),
        };
        hollow = boolean(topo, BooleanOp::Cut, hollow, tool).unwrap();
    }
    let data = topo.solid(hollow).unwrap().clone();
    assert_eq!(
        data.inner_shells().len(),
        cavities.len(),
        "one shell per cavity"
    );
    let mut components = vec![topo.shell(data.outer_shell()).unwrap().faces().to_vec()];
    let mut inner_shells = data.inner_shells().to_vec();
    for &piece in pieces {
        let s = match piece {
            Piece::Ball(c, r) => ball(topo, c, r),
            Piece::Box(lo, hi) => block(topo, lo, hi),
            Piece::HollowBall(c, r, r_in) => {
                let outer = ball(topo, c, r);
                let void = ball(topo, c, r_in);
                let s = boolean(topo, BooleanOp::Cut, outer, void).unwrap();
                let piece = topo.solid(s).unwrap().clone();
                assert_eq!(piece.inner_shells().len(), 1, "a hollow ball");
                inner_shells.extend_from_slice(piece.inner_shells());
                components.push(topo.shell(piece.outer_shell()).unwrap().faces().to_vec());
                continue;
            }
        };
        components.push(solid_faces(topo, s).unwrap());
    }
    let voids: Vec<Vec<FaceId>> = inner_shells
        .iter()
        .map(|&sh| topo.shell(sh).unwrap().faces().to_vec())
        .collect();
    let outer = topo.add_shell(Shell::new(components.concat()).unwrap());
    let solid = topo.add_solid(Solid::new(outer, inner_shells));
    (solid, components, voids)
}

/// Whether strict validation reads the outer shell's components as one
/// disconnected or overlapping shell.
fn validation_refuses(topo: &Topology, solid: SolidId) -> bool {
    let report = crate::validate::validate_solid(topo, solid).unwrap();
    report
        .issues
        .iter()
        .any(|issue| issue.description.contains("disconnected"))
}

fn assert_refused(what: &str, cavities: &[Cavity], pieces: &[Piece], side: f64) {
    let mut topo = Topology::new();
    let (solid, components, voids) = assemble(&mut topo, side, cavities, pieces);
    assert!(
        !components_are_disjoint_pieces_around(&topo, &components, &voids),
        "{what}: the gate took the pieces as separate lumps"
    );
    assert!(
        validation_refuses(&topo, solid),
        "{what}: strict validation passed the pieces as separate lumps"
    );
}

/// The accepted control: a ball floating in a ball cavity, clear of its wall.
#[test]
fn ball_floating_in_a_cavity_is_a_lump() {
    let mut topo = Topology::new();
    let (solid, components, voids) = assemble(
        &mut topo,
        20.0,
        &[Cavity::Ball([10.0; 3], 6.0)],
        &[Piece::Ball([11.0, 10.5, 10.0], 3.0)],
    );
    assert!(components_are_disjoint_pieces_around(
        &topo,
        &components,
        &voids
    ));
    assert!(
        !validation_refuses(&topo, solid),
        "a ball in a cavity is a lump of its own"
    );
}

/// Accepted: a hollow ball floating in the cavity, and a ball floating in
/// the hollow ball's own cavity (each piece enclosed an even number of times:
/// the block and its cavity, then also the hollow ball and its cavity).
#[test]
fn nested_hollow_pieces_are_lumps() {
    let mut topo = Topology::new();
    let (solid, components, voids) = assemble(
        &mut topo,
        20.0,
        &[Cavity::Ball([10.0; 3], 8.0)],
        &[
            Piece::HollowBall([10.0; 3], 5.0, 3.0),
            Piece::Ball([10.5, 10.0, 10.0], 1.5),
        ],
    );
    assert!(components_are_disjoint_pieces_around(
        &topo,
        &components,
        &voids
    ));
    assert!(!validation_refuses(&topo, solid));
}

/// Review scenario A: a ball buried in a ball that floats in the cavity lies
/// in that ball's material, not in air (enclosed by the block, the cavity
/// and the floating ball).
#[test]
fn ball_buried_in_a_floating_ball_is_refused() {
    assert_refused(
        "ball in a floating ball",
        &[Cavity::Ball([10.0; 3], 6.0)],
        &[Piece::Ball([10.0; 3], 3.0), Piece::Ball([10.0; 3], 1.0)],
        20.0,
    );
}

/// Review scenario B: a box crossing a ball that floats in the cavity.
#[test]
fn box_crossing_a_floating_ball_is_refused() {
    assert_refused(
        "box across a floating ball",
        &[Cavity::Ball([10.0; 3], 8.0)],
        &[Piece::Ball([10.0; 3], 4.0), Piece::Box([8.0; 3], [13.5; 3])],
        20.0,
    );
}

/// Review: a ball reaching 0.001 past the cavity's wall into the material.
#[test]
fn ball_poking_into_the_cavity_wall_is_refused() {
    assert_refused(
        "ball 0.001 into the wall",
        &[Cavity::Ball([5.0; 3], 3.0)],
        &[Piece::Ball([5.501, 5.0, 5.0], 2.5)],
        10.0,
    );
}

/// Review: a ball touching the cavity's wall from inside.
#[test]
fn ball_tangent_to_the_cavity_wall_is_refused() {
    assert_refused(
        "ball tangent to the wall",
        &[Cavity::Ball([5.0; 3], 3.0)],
        &[Piece::Ball([5.5, 5.0, 5.0], 2.5)],
        10.0,
    );
}

/// Review: a ball 0.0005 wider than the box cavity it sits in, reaching
/// through each of its six walls.
#[test]
fn ball_wider_than_a_box_cavity_is_refused() {
    assert_refused(
        "ball through a box cavity's walls",
        &[Cavity::Box([2.0; 3], [8.0; 3])],
        &[Piece::Ball([5.0; 3], 3.0005)],
        10.0,
    );
}
