//! Moving a block face beside a corner boss whose seams are chamfered, on
//! the direct-edit qualifier's seed 69 (esaueng/remus#2448).
//!
//! Seed 69 stopped in construction until #2425 built its boss-foot round, so
//! its moves were first read on `4e72640ed`. The bodies are the qualifier's
//! `body.arena` repros, shrunk: a 32 × 44 × 25 block at the origin fused
//! with an r9 boss at (3, −1), 45 tall, standing over the block's `(0, 0)`
//! corner, with both boss seams chamfered 2. The second body also has the
//! boss's foot ring on the block top rounded R1. The edits move `y_min`
//! (y = 0).
//!
//! Two defects:
//!
//! - **A crossing past the hidden corner read as a corner.** The block
//!   corner `(0, 0)` lies inside the boss. The plane of the chamfer on the
//!   `x_min` seam, on the block's far side, crosses the `y_min` plane at
//!   x = −5.94, 0.007 inside the wall and past that corner. Moving `y_min`
//!   out carries the crossing out of the wall, and the hidden-corner
//!   certificate refused as a proven limit ("a block corner hidden in a
//!   cylinder wall would cross it"), though the part built fresh at the new
//!   face keeps every face, edge and vertex. The `y_min` plane bounds no
//!   material past the block corner, so that crossing is no corner.
//! - **A seam band ending on the foot round was not read.** The chamfer on
//!   the `y_min` seam joins the moved face to the boss wall (#2119), but its
//!   top end meets the foot ring's round, a face the band reader took for a
//!   second wall. The move re-limited the band silently: moved in, its 2
//!   chamfer came back a facet 8.7 wide; moved out, the re-limited band
//!   folded over ("move inverts source edge"). The band runs between the
//!   moved face and the wall from end to end however its end is finished,
//!   so it refuses as #2119's bands do.
//!
//! The source is unchanged after every refusal.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_io::arena_io::{deserialize_solid, serialize_solid};
use remus_operations::OperationsError;
use remus_operations::measure::solid_volume;
use remus_operations::prepared_move::PreparedFaceMove;
use remus_operations::push_pull::{
    AmbiguousRimResolution, MoveFacesOptions, move_faces, move_faces_with_options,
};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::{solid_entity_counts, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

const AS_CHAMFER: MoveFacesOptions =
    MoveFacesOptions::new().with_ambiguous_rim(AmbiguousRimResolution::TreatAsChamfer);
const AS_DRAFT: MoveFacesOptions =
    MoveFacesOptions::new().with_ambiguous_rim(AmbiguousRimResolution::TreatAsDraft);

/// Seam chamfers only (seed 69 rung 3, shrunk).
const CHAMFERED: &[u8] = include_bytes!("data/edit_qualify_block_boss_seam_chamfer_69.arena");
/// Seam chamfers and an R1 foot round (seed 69 rung 4, shrunk).
const FOOT_ROUND: &[u8] =
    include_bytes!("data/edit_qualify_block_boss_seam_chamfer_foot_ring_69.arena");

/// Block length along x and height.
const BLOCK_X: f64 = 32.0;
const BLOCK_Z: f64 = 25.0;

fn load(bytes: &[u8]) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let solid = deserialize_solid(bytes, &mut topo).unwrap();
    (topo, solid)
}

fn assert_unchanged(topo: &Topology, solid: SolidId, bytes: &[u8], label: &str) {
    let (fresh, fresh_solid) = load(bytes);
    assert_eq!(
        serialize_solid(topo, solid).unwrap(),
        serialize_solid(&fresh, fresh_solid).unwrap(),
        "{label}: source changed"
    );
}

/// The unit normal and offset of a planar face's carrier, facing out.
fn plane_of(topo: &Topology, face: FaceId) -> Option<[f64; 4]> {
    let data = topo.face(face).unwrap();
    let FaceSurface::Plane { normal, d } = data.surface() else {
        return None;
    };
    let scale = if data.is_reversed() { -1.0 } else { 1.0 } / normal.length();
    Some([
        normal.x() * scale,
        normal.y() * scale,
        normal.z() * scale,
        d * scale,
    ])
}

/// The `y_min` face (`y = 0`, facing −y).
fn y_min(topo: &Topology, solid: SolidId) -> Vec<FaceId> {
    let faces: Vec<_> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| {
            plane_of(topo, face).is_some_and(|[x, y, z, d]| {
                x.abs() < 1e-12 && (y + 1.0).abs() < 1e-12 && z.abs() < 1e-12 && d.abs() < 1e-9
            })
        })
        .collect();
    assert_eq!(faces.len(), 1);
    faces
}

/// The plane of the chamfer on the `y_min` seam: the planar face tilted to
/// the move that reaches past `x = 0` (the `x_min` seam's chamfer lies at
/// `x < 0`).
fn y_seam_chamfer(topo: &Topology, solid: SolidId) -> [f64; 4] {
    let chamfers: Vec<_> = solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter_map(|face| {
            let plane = plane_of(topo, face)?;
            let tilted = plane[1].abs() > 1e-6 && plane[1].abs() < 1.0 - 1e-6;
            let reach = remus_topology::explorer::face_vertices(topo, face)
                .unwrap()
                .iter()
                .map(|&vertex| topo.vertex(vertex).unwrap().point().x())
                .fold(f64::NEG_INFINITY, f64::max);
            (tilted && reach > 1.0).then_some(plane)
        })
        .collect();
    assert_eq!(chamfers.len(), 1);
    chamfers[0]
}

/// The ambiguous-band refusal on the `y_min` seam: a plane joining the face
/// to the boss wall at setbacks of 2.
fn assert_ambiguous_seam(topo: &Topology, faces: &[FaceId], error: &OperationsError) {
    let OperationsError::AmbiguousRimChamfer(band) = error else {
        panic!("expected an ambiguous seam band, got {error}");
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
    assert!((band.cap_setback - 2.0).abs() < 1e-9, "{error}");
    assert!((band.wall_setback - 2.0).abs() < 0.1, "{error}");
}

fn assert_unsupported_seam(error: &OperationsError) {
    assert!(
        matches!(error, OperationsError::Unsupported { operation: "move_faces", reason }
            if reason.contains("slide round the cylinder")),
        "{error}"
    );
}

/// Every move of `y_min` by `distance` over the band refuses on it: by
/// default as ambiguous, read as a chamfer as unsupported; the prepared move
/// refuses alike. Never a limit: the part keeps its topology.
fn refuses_on_the_band(bytes: &[u8], distance: f64) {
    let (mut topo, solid) = load(bytes);
    let faces = y_min(&topo, solid);
    let error = move_faces(&mut topo, solid, &faces, distance).expect_err("refuses");
    assert_ambiguous_seam(&topo, &faces, &error);
    assert_unchanged(&topo, solid, bytes, "default");

    let mut prepared = PreparedFaceMove::prepare(&topo, solid, &faces).unwrap();
    let error = prepared
        .move_faces(&mut topo, distance)
        .expect_err("refuses");
    assert_ambiguous_seam(&topo, &faces, &error);
    assert_unchanged(&topo, solid, bytes, "prepared");

    let error = move_faces_with_options(&mut topo, solid, &faces, distance, AS_CHAMFER)
        .expect_err("refuses");
    assert_unsupported_seam(&error);
    assert_unchanged(&topo, solid, bytes, "as chamfer");
}

/// Read as a draft, the band keeps its plane and the move builds: the block
/// grows (or shrinks) by the slab between the band's plane and `x = 32`
/// over the move, the whole block height.
fn re_limits_as_a_draft(bytes: &[u8], distance: f64) {
    let (mut topo, solid) = load(bytes);
    let faces = y_min(&topo, solid);
    let [nx, ny, _, d] = y_seam_chamfer(&topo, solid);
    let counts = solid_entity_counts(&topo, solid).unwrap();
    let before = solid_volume(&topo, solid, 0.01).unwrap();

    let moved = move_faces_with_options(&mut topo, solid, &faces, distance, AS_DRAFT)
        .unwrap()
        .solid;
    assert!(validate_solid(&topo, moved).unwrap().is_valid());
    assert_eq!(solid_entity_counts(&topo, moved).unwrap(), counts);
    // The band's plane `nx x + ny y = d` meets the slab's rows at
    // `x(y) = (d − ny y) / nx`, linear in y: its mean is at the middle row.
    let middle = -0.5 * distance;
    let band_x = (d - ny * middle) / nx;
    let slab = BLOCK_Z * distance * (BLOCK_X - band_x);
    let after = solid_volume(&topo, moved, 0.01).unwrap();
    assert!(
        (after - before - slab).abs() <= 1e-9 * before,
        "volume {after}, expected {}",
        before + slab
    );
    assert!(
        solid_faces(&topo, moved).unwrap().into_iter().any(|face| {
            plane_of(&topo, face).is_some_and(|plane| {
                plane
                    .iter()
                    .zip([nx, ny, 0.0, d])
                    .all(|(a, b)| (a - b).abs() < 1e-12)
            })
        }),
        "the band lost its plane"
    );
}

/// Seed 69 rung 3, shrunk: `y_min` out by 0.25 and by 0.75 (the unshrunk
/// distance). Before the fix the probe with the band re-limited refused as
/// a proven limit, past the hidden corner, and the move returned it.
#[test]
fn seed_69_move_out_beside_a_hidden_corner_refuses_on_the_band() {
    for distance in [0.25, 0.75] {
        refuses_on_the_band(CHAMFERED, distance);
    }
}

/// The band read as a draft builds, where before the fix it refused as a
/// limit.
#[test]
fn seed_69_move_out_beside_a_hidden_corner_re_limits_as_a_draft() {
    for distance in [0.25, 0.75] {
        re_limits_as_a_draft(CHAMFERED, distance);
    }
}

/// A proven limit still wins over the band, however it is read: `y_min` in
/// by 9 leaves the boss (its far side at y = 8) standing apart from the
/// block (seed 69 rung 0).
#[test]
fn seed_69_boss_left_behind_is_still_a_limit() {
    for bytes in [CHAMFERED, FOOT_ROUND] {
        let (mut topo, solid) = load(bytes);
        let faces = y_min(&topo, solid);
        let error = move_faces(&mut topo, solid, &faces, -9.0).expect_err("refuses");
        assert_eq!(error.refusal_kind().code(), "limit", "{error}");
        assert_unchanged(&topo, solid, bytes, "limit");
    }
}

/// Seed 69 rung 4, shrunk, with the foot round: `y_min` out by 1 folded the
/// re-limited band before the fix, and in by 2 or 4.25 built it as a wide
/// facet. Each refuses on the band now.
#[test]
fn seed_69_seam_band_ending_on_a_foot_round_refuses() {
    for distance in [1.0, -2.0, -4.25] {
        refuses_on_the_band(FOOT_ROUND, distance);
    }
}

/// Read as a draft, the band ending on the foot round is re-limited as
/// before: moved in it builds; moved out it still folds over.
#[test]
fn seed_69_seam_band_ending_on_a_foot_round_as_a_draft() {
    re_limits_as_a_draft(FOOT_ROUND, -2.0);
    let (mut topo, solid) = load(FOOT_ROUND);
    let faces = y_min(&topo, solid);
    let error =
        move_faces_with_options(&mut topo, solid, &faces, 1.0, AS_DRAFT).expect_err("refuses");
    assert!(
        error.to_string().contains("move inverts source edge"),
        "{error}"
    );
    assert_unchanged(&topo, solid, FOOT_ROUND, "folded");
}
