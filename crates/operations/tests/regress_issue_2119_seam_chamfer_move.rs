//! A planar face move over a chamfer joining the moved face to a boss wall
//! that lies across the move (esaueng/remus#2119).
//!
//! The part is a 64 × 62 × 23 block at the origin fused with an r8 boss at
//! (3, 60), 32 tall, standing over the block's `(0, 62)` corner. Both seams
//! are chamfered 2 (the qualifier's seed 860 part; the seed 199 and 225
//! repros are `remus-io`'s `regress_issue_2119_seam_chamfer_move`).
//!
//! Moving `y_max` in by 4 used to keep the seam chamfer's plane and re-limit
//! it. The band's ruling on the wall stayed put while the seam slid round
//! the wall, so the chamfer came back as a facet several units wide. The
//! move now refuses:
//! - A chamfer the journal records refuses as unsupported, whatever the
//!   caller's ambiguous-rim reading: history decides.
//! - A band without history refuses with `AmbiguousRimChamfer` (the arena
//!   repros cover the caller's readings).
//!
//! Moves that meet no such band still build: `y_min`, and the block top,
//! whose move runs along the boss axis, so the seam bands stand on walls it
//! slides along. So does a block side parallel to the move between the
//! moved face and a boss wall (seed 334, unchamfered).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::mat::Mat4;
use remus_math::vec::Vec3;
use remus_operations::OperationsError;
use remus_operations::blend_ops::{chamfer_v2, planar_chamfer_with_origins};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::heal::unify_faces_checked;
use remus_operations::journal_ops::{chamfer_journaled, move_faces_journaled};
use remus_operations::measure::{face_area, solid_volume};
use remus_operations::prepared_move::PreparedFaceMove;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::{
    AmbiguousRimResolution, MoveFacesOptions, move_faces, move_faces_with_options,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_entity_counts, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

const BLOCK: [f64; 3] = [64.0, 62.0, 23.0];
const CENTER: [f64; 2] = [3.0, 60.0];
const RADIUS: f64 = 8.0;
const HEIGHT: f64 = 32.0;
const CHAMFER: f64 = 2.0;
const DEFLECTION: f64 = 0.01;

const AS_DRAFT: MoveFacesOptions =
    MoveFacesOptions::new().with_ambiguous_rim(AmbiguousRimResolution::TreatAsDraft);

/// The fused block and boss.
fn block_boss(topo: &mut Topology) -> SolidId {
    let block = make_box(topo, BLOCK[0], BLOCK[1], BLOCK[2]).unwrap();
    let boss = make_cylinder(topo, RADIUS, HEIGHT).unwrap();
    transform_solid(topo, boss, &Mat4::translation(CENTER[0], CENTER[1], 0.0)).unwrap();
    let solid = fuse_solids(topo, &[block, boss]).unwrap();
    unify_faces_checked(topo, solid).unwrap();
    solid
}

/// The two vertical seam lines where the block's side faces meet the boss.
fn seams(topo: &Topology, solid: SolidId) -> Vec<EdgeId> {
    let edges: Vec<_> = solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let data = topo.edge(edge).unwrap();
            let a = topo.vertex(data.start()).unwrap().point();
            let b = topo.vertex(data.end()).unwrap().point();
            let radial = |x: f64, y: f64| (x - CENTER[0]).hypot(y - CENTER[1]);
            matches!(data.curve(), EdgeCurve::Line)
                && (a.x() - b.x()).abs() < 1e-9
                && (a.y() - b.y()).abs() < 1e-9
                && (radial(a.x(), a.y()) - RADIUS).abs() < 1e-9
                // On a block side, not the boss's own periodic seam.
                && (a.x().abs() < 1e-9 || (a.y() - BLOCK[1]).abs() < 1e-9)
        })
        .collect();
    assert_eq!(edges.len(), 2, "seam edges");
    edges
}

/// The part with its seams chamfered without the journal, as the editor's
/// symmetric chamfer builds it.
fn unrecorded(topo: &mut Topology) -> SolidId {
    let solid = block_boss(topo);
    let edges = seams(topo, solid);
    match planar_chamfer_with_origins(topo, solid, &edges, CHAMFER) {
        Ok((chamfered, _)) => chamfered,
        Err(_) => {
            chamfer_v2(topo, solid, &edges, CHAMFER, CHAMFER)
                .unwrap()
                .solid
        }
    }
}

/// The part with its seams chamfered through the journal.
fn recorded(topo: &mut Topology) -> SolidId {
    let solid = block_boss(topo);
    let edges = seams(topo, solid);
    chamfer_journaled(topo, solid, &edges, CHAMFER, CHAMFER)
        .unwrap()
        .result
        .solid
}

/// The planar face facing `outward` through `offset` (`outward · p`).
fn face_on(topo: &Topology, solid: SolidId, outward: Vec3, offset: f64) -> FaceId {
    let faces: Vec<_> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            let data = topo.face(face).unwrap();
            let FaceSurface::Plane { normal, d } = data.surface() else {
                return false;
            };
            let sign = if data.is_reversed() { -1.0 } else { 1.0 };
            let length = normal.length();
            (*normal * (sign / length)).dot(outward) > 1.0 - 1e-9
                && (sign * d / length - offset).abs() < 1e-6
        })
        .collect();
    assert_eq!(faces.len(), 1, "one face facing {outward:?} at {offset}");
    faces[0]
}

fn y_max(topo: &Topology, solid: SolidId) -> FaceId {
    face_on(topo, solid, Vec3::new(0.0, 1.0, 0.0), BLOCK[1])
}

/// A summary of the source the refusals must leave as it was.
fn fingerprint(topo: &Topology, solid: SolidId) -> ((usize, usize, usize), f64) {
    (
        solid_entity_counts(topo, solid).unwrap(),
        solid_volume(topo, solid, DEFLECTION).unwrap(),
    )
}

fn assert_cannot_carry(error: &OperationsError) {
    assert!(
        matches!(error, OperationsError::Unsupported { operation: "move_faces", reason }
            if reason.contains("slide round the cylinder")),
        "{error}"
    );
    assert_eq!(error.refusal_kind().code(), "unsupported", "{error}");
}

#[test]
fn a_recorded_seam_chamfer_refuses_whatever_the_reading() {
    let mut topo = Topology::new();
    let solid = recorded(&mut topo);
    let face = y_max(&topo, solid);
    let before = fingerprint(&topo, solid);

    for options in [MoveFacesOptions::new(), AS_DRAFT] {
        let error =
            move_faces_with_options(&mut topo, solid, &[face], -4.0, options).expect_err("refuses");
        assert_cannot_carry(&error);
        assert_eq!(fingerprint(&topo, solid), before, "source changed");
    }
    let error = move_faces_journaled(&mut topo, solid, &[face], -4.0).expect_err("refuses");
    assert_cannot_carry(&error);
    let mut prepared = PreparedFaceMove::prepare(&topo, solid, &[face]).unwrap();
    let error = prepared.move_faces(&mut topo, -4.0).expect_err("refuses");
    assert_cannot_carry(&error);
    assert_eq!(fingerprint(&topo, solid), before, "source changed");
}

#[test]
fn an_unrecorded_seam_chamfer_is_ambiguous() {
    let mut topo = Topology::new();
    let solid = unrecorded(&mut topo);
    let face = y_max(&topo, solid);
    let before = fingerprint(&topo, solid);
    let error = move_faces(&mut topo, solid, &[face], -4.0).expect_err("refuses");
    let OperationsError::AmbiguousRimChamfer(band) = &error else {
        panic!("expected an ambiguous band, got {error}");
    };
    assert_eq!(band.cap, face);
    assert!((band.cap_setback - CHAMFER).abs() < 1e-9, "{error}");
    assert_eq!(fingerprint(&topo, solid), before, "source changed");
}

/// `y_min` meets no seam: it moves out by 1 and the volume grows by its
/// area.
#[test]
fn a_face_clear_of_the_seams_still_moves() {
    for build in [unrecorded as fn(&mut Topology) -> SolidId, recorded] {
        let mut topo = Topology::new();
        let solid = build(&mut topo);
        let face = face_on(&topo, solid, Vec3::new(0.0, -1.0, 0.0), 0.0);
        let (_, volume) = fingerprint(&topo, solid);
        let moved = move_faces(&mut topo, solid, &[face], 1.0).unwrap();
        assert!(validate_solid(&topo, moved).unwrap().is_valid());
        let grown = solid_volume(&topo, moved, DEFLECTION).unwrap() - volume;
        let expected = BLOCK[0] * BLOCK[2];
        assert!(
            (grown - expected).abs() <= 1e-9 * expected,
            "grew {grown}, expected {expected}"
        );
    }
}

/// The block top moves along the boss axis: the seam bands stand on walls
/// the move slides along, and it builds with the volume grown by its area.
#[test]
fn a_move_along_the_boss_axis_still_moves() {
    for build in [unrecorded as fn(&mut Topology) -> SolidId, recorded] {
        let mut topo = Topology::new();
        let solid = build(&mut topo);
        let face = face_on(&topo, solid, Vec3::new(0.0, 0.0, 1.0), BLOCK[2]);
        let (_, volume) = fingerprint(&topo, solid);
        let area = face_area(&topo, face, DEFLECTION).unwrap();
        let moved = move_faces(&mut topo, solid, &[face], 1.0).unwrap();
        assert!(validate_solid(&topo, moved).unwrap().is_valid());
        let grown = solid_volume(&topo, moved, DEFLECTION).unwrap() - volume;
        assert!(
            (grown - area).abs() <= 1e-6 * area,
            "grew {grown}, expected {area}"
        );
    }
}

/// A block `[x0, 115.5] × [−1, 45.5] × [0, 31]` fused with an r18 boss at
/// (48.75, 30), 44.5 tall: the qualifier's seed 334 part, with no chamfer.
/// The block's `y_max` side between `x_min` and the boss wall is a plane
/// joining the two, but square to `x_min` and parallel to its move: a wall
/// the move lengthens or shortens, not a band.
fn seed_334(topo: &mut Topology, x0: f64) -> SolidId {
    let block = make_box(topo, 115.5 - x0, 46.5, 31.0).unwrap();
    transform_solid(topo, block, &Mat4::translation(x0, -1.0, 0.0)).unwrap();
    let boss = make_cylinder(topo, 18.0, 44.5).unwrap();
    transform_solid(topo, boss, &Mat4::translation(48.75, 30.0, 0.0)).unwrap();
    let solid = fuse_solids(topo, &[block, boss]).unwrap();
    unify_faces_checked(topo, solid).unwrap();
    solid
}

#[test]
fn a_block_side_parallel_to_the_move_is_no_band() {
    for distance in [-1.5, 1.5] {
        let mut topo = Topology::new();
        let solid = seed_334(&mut topo, 45.5);
        let face = face_on(&topo, solid, Vec3::new(-1.0, 0.0, 0.0), -45.5);
        let moved = move_faces(&mut topo, solid, &[face], distance)
            .unwrap_or_else(|error| panic!("x_min by {distance}: {error}"));
        assert!(validate_solid(&topo, moved).unwrap().is_valid());
        let volume = solid_volume(&topo, moved, DEFLECTION).unwrap();
        let mut twin_topo = Topology::new();
        let twin = seed_334(&mut twin_topo, 45.5 - distance);
        let expected = solid_volume(&twin_topo, twin, DEFLECTION).unwrap();
        assert!(
            (volume - expected).abs() <= 1e-9 * expected,
            "x_min by {distance}: volume {volume}, twin {expected}"
        );
    }
}
