//! Moving a block face whose seam with a corner boss is chamfered
//! (esaueng/remus#2119).
//!
//! The bodies are the direct-edit qualifier's `body.arena` repros:
//!
//! - **Seed 199, rung 1, shrunk.** A 56 × 40 × 21 block at the origin and an
//!   r10 boss at (62, 43), 39 tall, standing over the block's `(56, 40)`
//!   corner, with both boss seams chamfered 0.5. The edit moves `y_max`
//!   (y = 40) in by 4.
//! - **Seed 225, rung 2.** A 37 × 70 × 22.5 block from (−13, 24.5), its
//!   `x_min` face then moved in by 2.5, with an r5.25 boss at (−15, 94.5),
//!   35.5 tall, and 0.5 seam chamfers. The edit moves `y_max` (y = 94.5,
//!   through the boss axis) in by 1.5.
//!
//! The chamfer on the `y_max` seam is a plane through two lines parallel to
//! the boss axis: one in the block face and one a ruling of the boss wall.
//! Before the fix, the move kept that plane and re-limited it against the
//! moved face. The ruling on the wall stayed put while the seam slid along
//! the wall, so the 0.5 chamfer came back as a facet several units wide. The
//! result was a valid solid, but not the part rebuilt with its chamfer
//! re-cut. Seed 199 came back 54831.45 against the rebuilt part's 54579.63,
//! and seed 225 came back 56415.26 against 56243.26. No move route slides a
//! chamfer round a wall lying across the move. So the band is read like a rim
//! band with no exact carry:
//! - with no history, the move refuses with `AmbiguousRimChamfer`;
//! - read as a chamfer, it refuses as unsupported;
//! - read as a draft, it is re-limited as before.
//!
//! The source is unchanged after every refusal.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_algo::bop::BooleanOp;
use remus_io::arena_io::{deserialize_solid, serialize_solid};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::blend_ops::chamfer_with_evolution;
use remus_operations::heal::unify_faces_checked;
use remus_operations::journal_ops::{
    begin_scoped, boolean_journaled, extrude_journaled, move_faces_journaled, record_face_evolution,
};
use remus_operations::measure::solid_volume;
use remus_operations::multi_move::{move_faces_multi, move_faces_multi_journaled};
use remus_operations::prepared_move::PreparedFaceMove;
use remus_operations::primitives::make_cylinder;
use remus_operations::push_pull::{
    AmbiguousRimResolution, MoveFacesOptions, move_faces, move_faces_with_options,
    with_move_options,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::builder::make_planar_face;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_entity_counts, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

const AS_CHAMFER: MoveFacesOptions =
    MoveFacesOptions::new().with_ambiguous_rim(AmbiguousRimResolution::TreatAsChamfer);
const AS_DRAFT: MoveFacesOptions =
    MoveFacesOptions::new().with_ambiguous_rim(AmbiguousRimResolution::TreatAsDraft);

/// One repro: its body, the plane of the moved face and the move.
struct Repro {
    bytes: &'static [u8],
    /// `y` of the moved `y_max` face.
    y_max: f64,
    distance: f64,
    /// `x` of the `x_min` face, the multi-face move's second face.
    x_min: f64,
    /// Volume of the body the move built before the fix: the band read as a
    /// draft, re-limited against the moved face.
    draft_volume: f64,
}

const SEED_199: Repro = Repro {
    bytes: include_bytes!("data/edit_qualify_corner_boss_seam_chamfer_199.arena"),
    y_max: 40.0,
    distance: -4.0,
    x_min: 0.0,
    draft_volume: 54_831.453_267_236_2,
};

const SEED_225: Repro = Repro {
    bytes: include_bytes!("data/edit_qualify_corner_boss_seam_chamfer_225.arena"),
    y_max: 94.5,
    distance: -1.5,
    x_min: -10.5,
    draft_volume: 56_415.259_609_210_57,
};

fn load(repro: &Repro) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let solid = deserialize_solid(repro.bytes, &mut topo).unwrap();
    (topo, solid)
}

/// Every planar face of `solid` on the plane `outward · p = offset`.
fn plane_faces(topo: &Topology, solid: SolidId, outward: Vec3, offset: f64) -> Vec<FaceId> {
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
    assert!(!faces.is_empty(), "no face on the plane");
    faces
}

fn y_max(topo: &Topology, solid: SolidId, repro: &Repro) -> Vec<FaceId> {
    plane_faces(topo, solid, Vec3::new(0.0, 1.0, 0.0), repro.y_max)
}

/// Asserts `solid` is still the repro body, byte for byte.
fn assert_unchanged(topo: &Topology, solid: SolidId, repro: &Repro, label: &str) {
    let (fresh, fresh_solid) = load(repro);
    assert_eq!(
        serialize_solid(topo, solid).unwrap(),
        serialize_solid(&fresh, fresh_solid).unwrap(),
        "{label}: source changed"
    );
}

/// Asserts `error` is the ambiguous-band refusal on a seam of a moved face
/// in `faces`: the band a plane joining it to the boss wall at 0.5 setbacks.
fn assert_ambiguous_seam(topo: &Topology, faces: &[FaceId], error: &OperationsError) {
    let OperationsError::AmbiguousRimChamfer(band) = error else {
        panic!("expected an ambiguous rim band, got {error}");
    };
    assert_eq!(error.refusal_kind().code(), "unproven", "{error}");
    assert!(faces.contains(&band.cap), "{error}");
    assert!(
        matches!(
            topo.face(band.face).unwrap().surface(),
            FaceSurface::Plane { .. }
        ),
        "{error}"
    );
    assert!(
        matches!(
            topo.face(band.wall).unwrap().surface(),
            FaceSurface::Cylinder(_)
        ),
        "{error}"
    );
    // The setback in the block face is exact; the one on the wall is the
    // chord from the seam to the band's ruling, within the arc's sagitta.
    assert!((band.cap_setback - 0.5).abs() < 1e-9, "{error}");
    assert!((band.wall_setback - 0.5).abs() < 1e-3, "{error}");
}

fn assert_unsupported_seam(error: &OperationsError) {
    assert!(
        matches!(error, OperationsError::Unsupported { operation: "move_faces", reason }
            if reason.contains("slide round the cylinder")),
        "{error}"
    );
}

fn refuses_by_default(repro: &Repro) {
    let (mut topo, solid) = load(repro);
    let faces = y_max(&topo, solid, repro);
    let error = move_faces(&mut topo, solid, &faces, repro.distance).expect_err("refuses");
    assert_ambiguous_seam(&topo, &faces, &error);
    assert_unchanged(&topo, solid, repro, "default");

    // The prepared (drag) move refuses alike, at every distance.
    let mut prepared = PreparedFaceMove::prepare(&topo, solid, &faces).unwrap();
    for distance in [repro.distance, 0.5 * repro.distance, 1.0] {
        let error = prepared
            .move_faces(&mut topo, distance)
            .expect_err("refuses");
        assert_ambiguous_seam(&topo, &faces, &error);
    }
    assert_unchanged(&topo, solid, repro, "prepared");

    // A multi-face move re-limits every face it does not move, so it
    // refuses on the band too.
    let x_min = plane_faces(&topo, solid, Vec3::new(-1.0, 0.0, 0.0), -repro.x_min);
    let mut selection = faces.clone();
    selection.extend(&x_min);
    let mut distances = vec![repro.distance; faces.len()];
    distances.extend(vec![-0.5; x_min.len()]);
    let error = move_faces_multi(&mut topo, solid, &selection, &distances).expect_err("refuses");
    assert_ambiguous_seam(&topo, &selection, &error);
    assert_unchanged(&topo, solid, repro, "multi");
}

fn refuses_as_a_chamfer(repro: &Repro) {
    let (mut topo, solid) = load(repro);
    let faces = y_max(&topo, solid, repro);
    let error = move_faces_with_options(&mut topo, solid, &faces, repro.distance, AS_CHAMFER)
        .expect_err("refuses");
    assert_unsupported_seam(&error);
    assert_unchanged(&topo, solid, repro, "as chamfer");

    let mut prepared =
        PreparedFaceMove::prepare_with_options(&topo, solid, &faces, AS_CHAMFER).unwrap();
    let error = prepared
        .move_faces(&mut topo, repro.distance)
        .expect_err("refuses");
    assert_unsupported_seam(&error);
    assert_unchanged(&topo, solid, repro, "prepared as chamfer");
}

/// The unit normal and offset of a planar face's carrier.
fn plane_of(topo: &Topology, face: FaceId) -> Option<[f64; 4]> {
    let FaceSurface::Plane { normal, d } = topo.face(face).unwrap().surface() else {
        return None;
    };
    let length = normal.length();
    Some([
        normal.x() / length,
        normal.y() / length,
        normal.z() / length,
        d / length,
    ])
}

/// Read as a draft, the band keeps its plane: the move builds the body it
/// built before the fix.
fn re_limits_as_a_draft(repro: &Repro) {
    let (mut topo, solid) = load(repro);
    let faces = y_max(&topo, solid, repro);
    let band_planes: Vec<_> = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .filter_map(|face| {
            let plane = plane_of(&topo, face)?;
            (plane[1].abs() > 1e-6 && plane[1].abs() < 1.0 - 1e-6).then_some(plane)
        })
        .collect();
    assert!(!band_planes.is_empty());
    let counts = solid_entity_counts(&topo, solid).unwrap();

    let moved = move_faces_with_options(&mut topo, solid, &faces, repro.distance, AS_DRAFT)
        .unwrap()
        .solid;
    assert!(validate_solid(&topo, moved).unwrap().is_valid());
    assert_eq!(solid_entity_counts(&topo, moved).unwrap(), counts);
    let volume = solid_volume(&topo, moved, 0.01).unwrap();
    assert!(
        (volume - repro.draft_volume).abs() <= 1e-9 * repro.draft_volume,
        "volume {volume}, re-limited {}",
        repro.draft_volume
    );
    // Every band keeps its plane.
    for plane in band_planes {
        assert!(
            solid_faces(&topo, moved)
                .unwrap()
                .into_iter()
                .any(|face| plane_of(&topo, face).is_some_and(|other| other
                    .iter()
                    .zip(&plane)
                    .all(|(a, b)| (a - b).abs() < 1e-12))),
            "a band lost its plane"
        );
    }
}

#[test]
fn seed_199_move_over_a_seam_chamfer_refuses() {
    refuses_by_default(&SEED_199);
}

#[test]
fn seed_225_move_over_a_seam_chamfer_refuses() {
    refuses_by_default(&SEED_225);
}

#[test]
fn seed_199_seam_chamfer_read_as_a_chamfer_refuses() {
    refuses_as_a_chamfer(&SEED_199);
}

#[test]
fn seed_225_seam_chamfer_read_as_a_chamfer_refuses() {
    refuses_as_a_chamfer(&SEED_225);
}

#[test]
fn seed_199_seam_chamfer_read_as_a_draft_is_re_limited() {
    re_limits_as_a_draft(&SEED_199);
}

#[test]
fn seed_225_seam_chamfer_read_as_a_draft_is_re_limited() {
    re_limits_as_a_draft(&SEED_225);
}

/// The band's `y_max` cap with the block face on `z = level` facing
/// `outward_z` (the band's end), and per-face distances.
fn cap_and_end(
    topo: &Topology,
    solid: SolidId,
    repro: &Repro,
    outward_z: f64,
    level: f64,
    end_distance: f64,
) -> (Vec<FaceId>, Vec<f64>) {
    let mut faces = y_max(topo, solid, repro);
    let mut distances = vec![repro.distance; faces.len()];
    let ends = plane_faces(topo, solid, Vec3::new(0.0, 0.0, outward_z), level);
    distances.extend(vec![end_distance; ends.len()]);
    faces.extend(ends);
    (faces, distances)
}

/// Review finding 1: a selection holding the band's end faces (the block
/// top or bottom, which the band stands on) still meets the band. Before the
/// fix the end face, moving too, hid the band, and every multi-face entry
/// point built the band re-limited: the 0.5 wall setback came back 5.15.
#[test]
fn seed_199_selection_with_a_band_end_refuses() {
    let repro = &SEED_199;
    for (outward_z, level, end_distance) in [(1.0, 21.0, 0.1), (-1.0, 0.0, 0.1), (1.0, 21.0, -0.1)]
    {
        let (mut topo, solid) = load(repro);
        let (faces, distances) = cap_and_end(&topo, solid, repro, outward_z, level, end_distance);
        let label = format!("end z = {level} by {end_distance}");

        let error = move_faces_multi(&mut topo, solid, &faces, &distances)
            .map(|_| ())
            .expect_err(&label);
        assert_ambiguous_seam(&topo, &faces, &error);
        assert_unchanged(&topo, solid, repro, &label);

        let error = move_faces_multi_journaled(&mut topo, solid, &faces, &distances)
            .map(|_| ())
            .expect_err(&label);
        assert_ambiguous_seam(&topo, &faces, &error);
        assert_unchanged(&topo, solid, repro, &label);

        let error = with_move_options(AS_CHAMFER, || {
            move_faces_multi(&mut topo, solid, &faces, &distances).map(|_| ())
        })
        .expect_err(&label);
        assert!(
            matches!(&error, OperationsError::Unsupported { reason, .. }
                if reason.contains("slide round the cylinder")),
            "{label}: {error}"
        );
        assert_unchanged(&topo, solid, repro, &label);

        // A drag whose weights are the distances.
        let mut prepared =
            PreparedFaceMove::prepare_multi(&topo, solid, &faces, &distances).unwrap();
        for scale in [1.0, 0.5] {
            let error = prepared
                .move_faces(&mut topo, scale)
                .map(|_| ())
                .expect_err(&label);
            assert_ambiguous_seam(&topo, &faces, &error);
        }
        assert_unchanged(&topo, solid, repro, &label);

        // The single-distance entry points take the same selection, every
        // face moved by one distance.
        let error = move_faces(&mut topo, solid, &faces, repro.distance)
            .map(|_| ())
            .expect_err(&label);
        assert_ambiguous_seam(&topo, &faces, &error);
        let error = move_faces_journaled(&mut topo, solid, &faces, repro.distance)
            .map(|_| ())
            .expect_err(&label);
        assert_ambiguous_seam(&topo, &faces, &error);
        let mut prepared = PreparedFaceMove::prepare(&topo, solid, &faces).unwrap();
        let error = prepared
            .move_faces(&mut topo, repro.distance)
            .map(|_| ())
            .expect_err(&label);
        assert_ambiguous_seam(&topo, &faces, &error);
        assert_unchanged(&topo, solid, repro, &label);

        // Read as a draft, the band is re-limited as the caller asked.
        let moved = with_move_options(AS_DRAFT, || {
            move_faces_multi(&mut topo, solid, &faces, &distances)
        })
        .unwrap_or_else(|error| panic!("{label} as a draft: {error}"));
        assert!(validate_solid(&topo, moved).unwrap().is_valid());
    }
}

/// The seed 860 part with its seams chamfered by an application under its
/// own journal kind (`edge_break`), as `edit_blend_support_refusals` builds
/// it: a 64 × 62 × 23 extruded block fused with an r8 boss at (3, 60).
fn custom_kind_seam_chamfer() -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let boss = make_cylinder(&mut topo, 8.0, 32.0).unwrap();
    transform_solid(&mut topo, boss, &Mat4::translation(3.0, 60.0, 0.0)).unwrap();
    let outline = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(64.0, 0.0, 0.0),
        Point3::new(64.0, 62.0, 0.0),
        Point3::new(0.0, 62.0, 0.0),
    ];
    let profile = make_planar_face(&mut topo, &outline, 1e-7).unwrap();
    let block = extrude_journaled(&mut topo, profile, Vec3::new(0.0, 0.0, 1.0), 23.0)
        .unwrap()
        .solid;
    let solid = boolean_journaled(&mut topo, BooleanOp::Fuse, block, boss)
        .unwrap()
        .solid;
    let pending = begin_scoped(&mut topo, "edge_break", &[solid]).unwrap();
    unify_faces_checked(&mut topo, solid).unwrap();
    let seams: Vec<EdgeId> = solid_edges(&topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let data = topo.edge(edge).unwrap();
            let a = topo.vertex(data.start()).unwrap().point();
            let b = topo.vertex(data.end()).unwrap().point();
            let radial = |x: f64, y: f64| (x - 3.0).hypot(y - 60.0);
            matches!(data.curve(), EdgeCurve::Line)
                && (a.x() - b.x()).abs() < 1e-9
                && (a.y() - b.y()).abs() < 1e-9
                && (radial(a.x(), a.y()) - 8.0).abs() < 1e-9
                && (a.x().abs() < 1e-9 || (a.y() - 62.0).abs() < 1e-9)
        })
        .collect();
    assert_eq!(seams.len(), 2, "seam edges");
    let (chamfer, map) = chamfer_with_evolution(&mut topo, solid, &seams, 2.0, 2.0).unwrap();
    record_face_evolution(&mut topo, pending, &map, &[chamfer.solid]).unwrap();
    (topo, chamfer.solid)
}

/// Review finding 2: a chamfer recorded under a kind the kernel does not
/// know is no evidence of a draft. Before the fix any recorded kind other
/// than `chamfer` re-limited the band, and moving `y_max` in by 4 turned
/// the 2.0 block-face setback into 7.90.
#[test]
fn a_seam_chamfer_under_a_custom_kind_is_ambiguous() {
    let (mut topo, solid) = custom_kind_seam_chamfer();
    let faces = plane_faces(&topo, solid, Vec3::new(0.0, 1.0, 0.0), 62.0);
    let before = serialize_solid(&topo, solid).unwrap();

    let error = move_faces_journaled(&mut topo, solid, &faces, -4.0)
        .map(|_| ())
        .expect_err("refuses");
    let OperationsError::AmbiguousRimChamfer(band) = &error else {
        panic!("expected an ambiguous band, got {error}");
    };
    assert!(faces.contains(&band.cap), "{error}");
    assert!((band.cap_setback - 2.0).abs() < 1e-9, "{error}");
    let error = move_faces(&mut topo, solid, &faces, -4.0)
        .map(|_| ())
        .expect_err("refuses");
    assert!(
        matches!(error, OperationsError::AmbiguousRimChamfer(_)),
        "{error}"
    );
    let mut prepared = PreparedFaceMove::prepare(&topo, solid, &faces).unwrap();
    let error = prepared
        .move_faces(&mut topo, -4.0)
        .map(|_| ())
        .expect_err("refuses");
    assert!(
        matches!(error, OperationsError::AmbiguousRimChamfer(_)),
        "{error}"
    );
    assert_eq!(serialize_solid(&topo, solid).unwrap(), before);

    // The caller's reading decides, as for a band with no history.
    let error = move_faces_with_options(&mut topo, solid, &faces, -4.0, AS_CHAMFER)
        .map(|_| ())
        .expect_err("refuses");
    assert_unsupported_seam(&error);
    let moved = move_faces_with_options(&mut topo, solid, &faces, -4.0, AS_DRAFT)
        .unwrap()
        .solid;
    assert!(validate_solid(&topo, moved).unwrap().is_valid());
}

/// Review finding 3: a refusal allocates nothing in the caller's arena.
/// Before the fix every refusal ran a probe move in the source arena, and
/// each one left 42 vertex, 42 edge and 10 face slots retired behind it,
/// which whole-session snapshots keep.
#[test]
fn seed_199_refusals_leave_the_arena_slots_alone() {
    let repro = &SEED_199;
    let (mut topo, solid) = load(repro);
    let faces = y_max(&topo, solid, repro);
    let slots = topo.allocated_slot_count();

    for _ in 0..3 {
        move_faces(&mut topo, solid, &faces, repro.distance)
            .map(|_| ())
            .expect_err("refuses");
        move_faces_journaled(&mut topo, solid, &faces, repro.distance)
            .map(|_| ())
            .expect_err("refuses");
    }
    assert_eq!(topo.allocated_slot_count(), slots, "direct refusals");

    let mut prepared = PreparedFaceMove::prepare(&topo, solid, &faces).unwrap();
    for distance in [repro.distance, 0.5 * repro.distance, repro.distance] {
        prepared
            .move_faces(&mut topo, distance)
            .map(|_| ())
            .expect_err("refuses");
    }
    assert_eq!(topo.allocated_slot_count(), slots, "prepared refusals");

    let x_min = plane_faces(&topo, solid, Vec3::new(-1.0, 0.0, 0.0), -repro.x_min);
    let mut selection = faces.clone();
    selection.extend(&x_min);
    let mut distances = vec![repro.distance; faces.len()];
    distances.extend(vec![-0.5; x_min.len()]);
    move_faces_multi(&mut topo, solid, &selection, &distances)
        .map(|_| ())
        .expect_err("refuses");
    let mut prepared =
        PreparedFaceMove::prepare_multi(&topo, solid, &selection, &distances).unwrap();
    prepared
        .move_faces(&mut topo, 1.0)
        .map(|_| ())
        .expect_err("refuses");
    assert_eq!(topo.allocated_slot_count(), slots, "multi refusals");
    assert_unchanged(&topo, solid, repro, "slots");
}

/// Review finding 4: a limit the move proves with the band re-limited holds
/// however the band is read, so it wins over the band's refusal on the
/// multi-face path as on the single-face one. `y_max` moved in by 10
/// crosses the hidden block corner under the boss.
#[test]
fn seed_199_a_proven_limit_wins_on_every_path() {
    let repro = &SEED_199;
    let (mut topo, solid) = load(repro);
    let faces = y_max(&topo, solid, repro);
    let assert_limit = |error: &OperationsError, label: &str| {
        assert_eq!(error.refusal_kind().code(), "limit", "{label}: {error}");
    };
    let error = move_faces(&mut topo, solid, &faces, -10.0)
        .map(|_| ())
        .expect_err("refuses");
    assert_limit(&error, "single");

    let x_min = plane_faces(&topo, solid, Vec3::new(-1.0, 0.0, 0.0), -repro.x_min);
    let mut selection = faces.clone();
    selection.extend(&x_min);
    let mut distances = vec![-10.0; faces.len()];
    distances.extend(vec![0.1; x_min.len()]);
    // Read as a draft, the band is no refusal: the move runs as it always
    // did and refuses as a limit in the caller's arena. Read otherwise, the
    // limit comes from the probe on a private copy, so the caller's arena
    // keeps its slots.
    for options in [MoveFacesOptions::new(), AS_CHAMFER, AS_DRAFT] {
        let slots = topo.allocated_slot_count();
        let error = with_move_options(options, || {
            move_faces_multi(&mut topo, solid, &selection, &distances).map(|_| ())
        })
        .expect_err("refuses");
        assert_limit(&error, &format!("multi {options:?}"));
        let error = with_move_options(options, || {
            move_faces_multi_journaled(&mut topo, solid, &selection, &distances).map(|_| ())
        })
        .expect_err("refuses");
        assert_limit(&error, &format!("multi journaled {options:?}"));
        let mut prepared = PreparedFaceMove::prepare_multi_with_options(
            &topo, solid, &selection, &distances, options,
        )
        .unwrap();
        let error = prepared
            .move_faces(&mut topo, 1.0)
            .map(|_| ())
            .expect_err("refuses");
        assert_limit(&error, &format!("prepared multi {options:?}"));
        if options != AS_DRAFT {
            assert_eq!(topo.allocated_slot_count(), slots, "{options:?}: slots");
        }
    }
    assert_unchanged(&topo, solid, repro, "limit");
}

/// Review round 2, finding 1: a seam-chamfer plane whose end edges a move
/// turns around is a blend, so the fold is `unproven` (a chamfer re-cut at
/// the new seam may keep its setback), not a `limit`, on the multi-face
/// path as on the single-face one. `y_max` out by 0.55 (past 40.4805) and
/// `x_min` by 0.1: holding the band's plane fixed reverses its end edges.
#[test]
fn seed_199_a_folded_seam_chamfer_is_unproven_on_the_multi_path() {
    let repro = &SEED_199;
    let (mut topo, solid) = load(repro);
    let faces = y_max(&topo, solid, repro);
    let x_min = plane_faces(&topo, solid, Vec3::new(-1.0, 0.0, 0.0), -repro.x_min);
    let mut selection = faces.clone();
    selection.extend(&x_min);
    let mut distances = vec![0.55; faces.len()];
    distances.extend(vec![0.1; x_min.len()]);
    // Each reading's refusal: the band's own by default and read as a
    // chamfer (the probe's fold no longer outranks it), the fold itself,
    // `unproven`, read as a draft.
    let expected = |options: MoveFacesOptions, error: &OperationsError, label: &str| {
        if options == AS_CHAMFER {
            assert!(
                matches!(error, OperationsError::Unsupported { reason, .. }
                    if reason.contains("slide round the cylinder")),
                "{label}: {error}"
            );
        } else if options == AS_DRAFT {
            assert!(
                matches!(error, OperationsError::Offset(_))
                    && error.to_string().contains("faces it bounds fold over")
                    && error.refusal_kind().code() == "unproven",
                "{label}: {error}"
            );
        } else {
            assert!(
                matches!(error, OperationsError::AmbiguousRimChamfer(_)),
                "{label}: {error}"
            );
        }
    };
    for options in [MoveFacesOptions::new(), AS_CHAMFER, AS_DRAFT] {
        let label = format!("{options:?}");
        let error = with_move_options(options, || {
            move_faces_multi(&mut topo, solid, &selection, &distances).map(|_| ())
        })
        .expect_err(&label);
        expected(options, &error, &format!("direct {label}"));
        let error = with_move_options(options, || {
            move_faces_multi_journaled(&mut topo, solid, &selection, &distances).map(|_| ())
        })
        .expect_err(&label);
        expected(options, &error, &format!("journaled {label}"));
        let mut prepared = PreparedFaceMove::prepare_multi_with_options(
            &topo, solid, &selection, &distances, options,
        )
        .unwrap();
        let error = prepared
            .move_faces(&mut topo, 1.0)
            .map(|_| ())
            .expect_err(&label);
        expected(options, &error, &format!("prepared {label}"));
    }
    assert_unchanged(&topo, solid, repro, "fold");
}
