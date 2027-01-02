//! Solids whose faces point into their material, all of them or some: the
//! check and the repair give the right volume, or say that they cannot.
#![cfg(not(target_arch = "wasm32"))]
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

mod step_shape_support;

use std::f64::consts::PI;

use remus_io::step::{
    StepCheckOptions, StepImportDiagnostic, StepRepair, StepRepairDoubt, StepRepairOptions,
    StepRepairRefusal, StepSolidCheck, StepSolidOutcome, check_step_solids, read_step_with_report,
    repair_step_solids, write_step,
};
use remus_math::diagnostic::ToDiagnostic;
use remus_math::mat::Mat4;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder, make_sphere, make_torus};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::solid::SolidId;
use step_shape_support::{WAYS, Way, block, faces, open_solid, refs, statement, turned};

/// The faces of `text` on a surface of this kind.
fn faces_on(text: &str, kind: &str) -> Vec<u64> {
    let mut faces = faces(text);
    faces.retain(|&face| statement(text, *refs(text, face).last().unwrap()).contains(kind));
    faces
}

fn check(text: &str) -> StepSolidCheck {
    let options = StepCheckOptions::default().with_exact_volumes();
    check_step_solids(text.as_bytes(), &options)
}

fn repair(text: &str) -> Result<StepRepair, StepRepairRefusal> {
    repair_step_solids(text.as_bytes(), &StepRepairOptions::default()).map_err(|e| e.refusal)
}

fn near(value: f64, expected: f64, share: f64) -> bool {
    (value - expected).abs() <= share * expected
}

fn code_count(diagnostics: &[StepImportDiagnostic], code: &str) -> usize {
    let is = |found: &&StepImportDiagnostic| found.diagnostic().code() == code;
    diagnostics.iter().filter(is).count()
}

/// Closed, turned round as a whole, and of this volume, as what the repair
/// writes of it is to every reader.
fn assert_turned(text: &str, volume: f64, what: &str) {
    let found = check(text);
    assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids, "{what}");
    assert!(
        near(found.volume_mm3, volume, 1e-5),
        "{what}: {}",
        found.volume_mm3
    );
    assert_eq!(
        (found.turned_solids, found.inverted_faces),
        (1, found.faces),
        "{what}"
    );
    assert!(found.solids.iter().all(|solid| solid.sides_known), "{what}");
    assert_eq!(
        code_count(&found.diagnostics, "step_solid_turned_round"),
        1,
        "{what}"
    );

    let result = repair(text).unwrap_or_else(|refusal| panic!("{what}: {refusal:?}"));
    assert_eq!(result.report.turned_solids, 1, "{what}");
    assert_eq!(
        result.report.doubts(),
        [StepRepairDoubt::TurnedSolids],
        "{what}"
    );
    assert_eq!(
        code_count(&result.diagnostics, "step_solid_turned_round"),
        1,
        "{what}"
    );
    let again = check(&result.step);
    assert_eq!(again.outcome, StepSolidOutcome::ClosedSolids, "{what}");
    assert_eq!(again.turned_solids, 0, "{what}");
    assert!(
        near(again.volume_mm3, volume, 1e-5),
        "{what}: {}",
        again.volume_mm3
    );
    let mut topo = Topology::new();
    let read = read_step_with_report(&result.step, &mut topo).unwrap();
    let volumes = read
        .solids()
        .iter()
        .map(|&solid| solid_volume(&topo, solid, 0.01).unwrap());
    assert!(near(volumes.sum(), volume, 1e-5), "{what}");
    assert_eq!(
        code_count(read.diagnostics(), "step_face_normals_inward"),
        0,
        "{what}"
    );
}

/// Closed edge by edge, and no more than that is said or done.
fn assert_undecided(text: &str, what: &str) {
    let found = check(text);
    assert_eq!(
        found.outcome,
        StepSolidOutcome::FaceSidesUndecided,
        "{what}"
    );
    assert_eq!(
        (found.turned_solids, found.inverted_faces),
        (0, 0),
        "{what}"
    );
    assert!(
        found.solids.iter().any(|solid| !solid.sides_known),
        "{what}"
    );
    assert_eq!(
        code_count(&found.diagnostics, "step_solid_sides_undecided"),
        1,
        "{what}"
    );
    let refused = repair(text).map(|result| result.report);
    assert_eq!(
        refused,
        Err(StepRepairRefusal::FaceSidesUndecided { solids: 1 }),
        "{what}"
    );
}

fn written(build: impl Fn(&mut Topology) -> SolidId) -> String {
    let mut topo = Topology::new();
    let solid = build(&mut topo);
    write_step(&topo, &[solid]).unwrap()
}

fn moved(topo: &mut Topology, solid: SolidId, x: f64, y: f64, z: f64) -> SolidId {
    transform_solid(topo, solid, &Mat4::translation(x, y, z)).unwrap();
    solid
}

const PIPE_TEE: &str = include_str!("data/pipe-tee-10-mm-fillet.step");

const LEMON: &str = include_str!("data/lemon-torus-band.step");
const LIP: &str = include_str!("data/lipfuse_2x1_lip.step");
const GECKO: &str = include_str!("../../operations/tests/data/gentle_gecko_filleted.step");

/// Rays place most faces of the files below from the faces themselves, and
/// none of some: those used to be left as they were while the others were
/// turned.
fn assert_turned_as_a_whole(name: &str, text: &str, way: Way) {
    let sound = check(text);
    assert_eq!(sound.outcome, StepSolidOutcome::ClosedSolids, "{name}");
    assert_eq!(
        (sound.turned_solids, sound.inverted_faces),
        (0, 0),
        "{name}"
    );
    let inside_out = turned(text, &faces(text), way);
    assert_turned(&inside_out, sound.volume_mm3, &format!("{name} {way:?}"));
}

#[test]
fn a_pipe_tee_written_inside_out_by_its_normals_is_turned_as_a_whole() {
    assert_turned_as_a_whole("pipe tee", PIPE_TEE, Way::Normal);
}

#[test]
fn a_pipe_tee_written_inside_out_with_its_loops_is_turned_as_a_whole() {
    assert_turned_as_a_whole("pipe tee", PIPE_TEE, Way::Both);
}

#[test]
fn a_ring_band_written_inside_out_by_its_normals_is_turned_as_a_whole() {
    assert_turned_as_a_whole("lemon", LEMON, Way::Normal);
}

#[test]
fn a_ring_band_written_inside_out_with_its_loops_is_turned_as_a_whole() {
    assert_turned_as_a_whole("lemon", LEMON, Way::Both);
}

#[test]
fn a_lip_written_inside_out_by_its_normals_is_turned_as_a_whole() {
    assert_turned_as_a_whole("lip", LIP, Way::Normal);
}

#[test]
fn a_lip_written_inside_out_with_its_loops_is_turned_as_a_whole() {
    assert_turned_as_a_whole("lip", LIP, Way::Both);
}

#[test]
fn a_part_with_balls_written_inside_out_with_its_loops_is_turned_as_a_whole() {
    assert_turned_as_a_whole("gecko", GECKO, Way::Both);
}

/// The rest of its balls is meant then.
#[test]
fn a_part_with_balls_and_its_normals_alone_turned_is_undecided() {
    assert_undecided(&turned(GECKO, &faces(GECKO), Way::Normal), "gecko normals");
}

/// A whole ring has no edge that bounds it, so its faces say nothing; its
/// triangles do.
#[test]
fn a_ring_of_one_face_is_told_by_its_triangles() {
    for away in [0.0, 1e4] {
        let text = written(|topo| {
            let ring = make_torus(topo, 10.0, 3.0, 16).unwrap();
            moved(topo, ring, away, 0.0, -away)
        });
        let volume = 2.0 * PI * PI * 10.0 * 9.0;
        let sound = check(&text);
        assert_eq!(sound.outcome, StepSolidOutcome::ClosedSolids);
        assert_eq!((sound.faces, sound.turned_solids), (1, 0));
        assert!(near(sound.volume_mm3, volume, 1e-5));
        assert_eq!(repair(&text).unwrap().report.doubts(), []);
        for way in WAYS {
            assert_turned(
                &turned(&text, &faces(&text), way),
                volume,
                &format!("{way:?}"),
            );
        }
    }
}

/// One face, and all but it: of some nothing is known from the faces
/// themselves.
fn assert_undecided_in_part(name: &str, text: &str, one: u64, way: Way) {
    let mut some = vec![one];
    if way == Way::Both {
        some = faces(text);
        some.retain(|&face| face != one);
    }
    let what = format!("{name} #{one} {way:?}");
    assert_undecided(&turned(text, &some, way), &what);
}

#[test]
fn a_block_turned_in_part_is_never_called_closed() {
    let block = block();
    for one in faces(&block) {
        for way in WAYS {
            assert_undecided_in_part("block", &block, one, way);
        }
    }
}

fn assert_tee_undecided_in_part(kind: &str, way: Way) {
    let one = *faces_on(PIPE_TEE, kind).first().unwrap();
    assert_undecided_in_part(kind, PIPE_TEE, one, way);
}

#[test]
fn a_pipe_tee_with_a_plane_turned_is_never_called_closed() {
    assert_tee_undecided_in_part("PLANE", Way::Normal);
}

#[test]
fn a_pipe_tee_with_all_but_a_plane_turned_is_never_called_closed() {
    assert_tee_undecided_in_part("PLANE", Way::Both);
}

#[test]
fn a_pipe_tee_with_a_cylinder_turned_is_never_called_closed() {
    assert_tee_undecided_in_part("CYLINDRICAL_SURFACE", Way::Normal);
}

#[test]
fn a_pipe_tee_with_all_but_a_cylinder_turned_is_never_called_closed() {
    assert_tee_undecided_in_part("CYLINDRICAL_SURFACE", Way::Both);
}

#[test]
fn a_pipe_tee_with_a_spline_turned_is_never_called_closed() {
    assert_tee_undecided_in_part("B_SPLINE_SURFACE", Way::Normal);
}

#[test]
fn a_pipe_tee_with_all_but_a_spline_turned_is_never_called_closed() {
    assert_tee_undecided_in_part("B_SPLINE_SURFACE", Way::Both);
}

/// A void that is wound outward, and one of two lumps inside out.
#[test]
fn a_shell_that_contradicts_the_others_is_not_turned() {
    let hollow = written(|topo| {
        let cube = make_box(topo, 20.0, 20.0, 20.0).unwrap();
        let void = make_box(topo, 6.0, 6.0, 6.0).unwrap();
        let void = moved(topo, void, 7.0, 7.0, 7.0);
        boolean(topo, BooleanOp::Cut, cube, void).unwrap()
    });
    let all = faces(&hollow);
    assert_eq!(all.len(), 12);
    for way in WAYS {
        for shell in all.chunks(6) {
            assert_undecided(&turned(&hollow, shell, way), &format!("{way:?}"));
        }
        assert_turned(
            &turned(&hollow, &all, way),
            8000.0 - 216.0,
            &format!("{way:?}"),
        );
    }
}

fn rounded_corner() -> String {
    include_str!("../../operations/tests/data/box_corner_rounded_cylinder_boss.step").to_string()
}

/// The normal of a face on a ball turned alone makes it the rest of the ball,
/// and every edge is still used once each way.
#[test]
fn the_rest_of_a_ball_is_told_by_how_it_meets_the_body() {
    // It turns back along the rounds beside it.
    let text = rounded_corner();
    for face in faces_on(&text, "SPHERICAL_SURFACE") {
        assert_undecided(&turned(&text, &[face], Way::Normal), "a rounded corner");
    }
    // A thin lens-shaped end: the rest of its ball runs through the rod.
    let (radius, rod, length) = (20.0_f64, 5.0_f64, 60.0);
    let height = (radius * radius - rod * rod).sqrt();
    let text = written(|topo| {
        let bar = make_cylinder(topo, rod, length).unwrap();
        let bar = moved(topo, bar, 0.0, 0.0, -length);
        let ball = make_sphere(topo, radius, 16).unwrap();
        let ball = moved(topo, ball, 0.0, 0.0, -height);
        let stub = make_cylinder(topo, rod, 2.0 * radius).unwrap();
        let stub = moved(topo, stub, 0.0, 0.0, -1.0);
        let end = boolean(topo, BooleanOp::Intersect, ball, stub).unwrap();
        boolean(topo, BooleanOp::Fuse, bar, end).unwrap()
    });
    let sound = check(&text);
    assert_eq!(sound.outcome, StepSolidOutcome::ClosedSolids);
    for face in faces_on(&text, "SPHERICAL_SURFACE") {
        assert_undecided(&turned(&text, &[face], Way::Normal), "a domed rod");
    }
}

/// A cap of a ball written inside out is the rest of the ball with one normal
/// wrong, and the other way about.
#[test]
fn a_cap_inside_out_may_be_the_rest_of_its_ball() {
    let text = include_str!("data/wide_sphere_cap.step");
    assert_eq!(check(text).outcome, StepSolidOutcome::ClosedSolids);
    for way in WAYS {
        assert_undecided(&turned(text, &faces(text), way), &format!("{way:?}"));
    }
    for face in faces(text) {
        assert_undecided(&turned(text, &[face], Way::Normal), &format!("#{face}"));
    }
}

/// Half a ball on a block, and the same half ball out of it: one normal is
/// all that tells one file from the other, and both are sound.
#[test]
fn a_bump_with_its_normal_turned_is_a_dimple() {
    let radius = 5.0;
    let half = 2.0 / 3.0 * PI * radius * radius * radius;
    let bump = written(|topo| {
        let block = make_box(topo, 20.0, 20.0, 20.0).unwrap();
        let ball = make_sphere(topo, radius, 16).unwrap();
        let ball = moved(topo, ball, 10.0, 10.0, 20.0);
        boolean(topo, BooleanOp::Fuse, block, ball).unwrap()
    });
    let round = faces_on(&bump, "SPHERICAL_SURFACE");
    assert!(near(check(&bump).volume_mm3, 8000.0 + half, 1e-6));
    let dimple = turned(&bump, &round, Way::Normal);
    let found = check(&dimple);
    assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids);
    assert!(
        near(found.volume_mm3, 8000.0 - half, 1e-6),
        "{}",
        found.volume_mm3
    );
    let mut topo = Topology::new();
    let read = read_step_with_report(&dimple, &mut topo).unwrap();
    assert_eq!(read.diagnostics(), []);
    assert!(validate_solid(&topo, read.solids()[0]).unwrap().is_valid());
}

/// What is stated as a solid and lacks a face is joined and covered, and a
/// face that lay the other way is turned: that is said.
#[test]
fn faces_turned_to_close_a_stated_solid_raise_a_doubt() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 12.0, 10.0, 8.0).unwrap();
    let missing = solid_faces(&topo, solid).unwrap()[0];
    let open = open_solid(&mut topo, solid, |face| face == missing);
    let all = faces(&open);
    let covered = repair(&open).unwrap();
    assert_eq!(
        (covered.report.turned_faces, covered.report.doubts().len()),
        (0, 0)
    );
    for way in WAYS {
        let result = repair(&turned(&open, &all[2..3], way)).unwrap();
        assert!(near(result.report.after.volume_mm3, 960.0, 1e-9), "{way:?}");
        assert_eq!(result.report.turned_faces, 1, "{way:?}");
        assert_eq!(
            result.report.doubts(),
            [StepRepairDoubt::TurnedFaces],
            "{way:?}"
        );
    }
}
