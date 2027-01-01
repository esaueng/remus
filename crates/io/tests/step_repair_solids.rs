//! What [`repair_step_solids`] makes of files whose faces do not close.
//!
//! Every result goes through a STEP file and is read back by the check and
//! by the ordinary reader.
#![cfg(not(target_arch = "wasm32"))]
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

mod step_shape_support;

use std::f64::consts::PI;

use remus_io::step::{
    StepCheckOptions, StepRepair, StepRepairDoubt, StepRepairError, StepRepairMethod,
    StepRepairOptions, StepRepairRefusal, StepSolidOutcome, StepUnreadable, check_step_solids,
    read_step, repair_step_solids, write_step,
};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cone, make_cylinder, make_sphere};
use remus_operations::tessellate::{boundary_edge_count, tessellate_solid};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use step_shape_support::{
    BOX, block, block_faces, edit, entities, faceted_ball, loose_faces, loose_polygons, open_solid,
    poly_faces, shift, without, wrapped,
};

use StepRepairDoubt::{
    CurvedFace, SeparatePieces, SeveralNewFaces, SeveralSolids, UnplacedBodies, UnreadFaces,
};
use StepRepairMethod::{Healed, HealedAndCapped};

/// The repair as programs for this machine get it, once it has done the same
/// as the one for a browser, which reads volumes from triangles.
fn repair(text: &str) -> Result<StepRepair, StepRepairError> {
    let options = StepRepairOptions::default();
    let exact = repair_step_solids(text.as_bytes(), &options);
    let read = repair_step_solids(text.as_bytes(), &options.with_triangle_volumes());
    match (&exact, &read) {
        (Ok(exact), Ok(read)) => {
            assert_eq!(exact.step, read.step);
            assert_eq!(exact.report.doubts(), read.report.doubts());
            let off = (exact.report.after.volume_mm3 - read.report.after.volume_mm3).abs();
            let within = read.check.volume_error_mm3 + 1e-12 * exact.report.after.volume_mm3;
            assert!(off <= within, "{off} {within}");
            if let (Some(exact), Some(read)) =
                (exact.report.volume_change, read.report.volume_change)
            {
                assert!((exact - read).abs() < 1e-3, "{exact} {read}");
            }
        }
        (Err(exact), Err(read)) => assert_eq!(
            std::mem::discriminant(&exact.refusal),
            std::mem::discriminant(&read.refusal)
        ),
        _ => panic!("{exact:?} {read:?}"),
    }
    exact
}

fn refusal(text: &str) -> StepRepairRefusal {
    repair(text).unwrap_err().refusal
}

/// Repairs `text` and holds the result, its report and its file to each
/// other: closed solids, exact faces, the volume in the report to `within`.
fn repaired(text: &str, method: StepRepairMethod, volume: f64, within: f64) -> StepRepair {
    let result = repair(text).unwrap();
    assert_sound(&result, method, volume, within);
    result
}

fn assert_sound(result: &StepRepair, method: StepRepairMethod, volume: f64, within: f64) {
    let report = &result.report;
    assert_eq!(report.method, method);
    assert_eq!(report.new_faces == 0, method == Healed);
    assert_eq!(report.open_pieces == 0, method == Healed);
    assert_eq!(report.is_guess(), !report.doubts().is_empty());
    assert_eq!(result.check.outcome, StepSolidOutcome::ClosedSolids);
    assert_eq!([report.after.loose_faces, report.after.open_edges], [0, 0]);
    assert!(
        (report.after.volume_mm3 - volume).abs() <= volume * within,
        "{} is not {volume}",
        report.after.volume_mm3
    );
    for facets in ["TESSELLATED", "FACETED", "POLY_LOOP", "TRIANGULATED"] {
        assert!(!result.step.contains(facets), "{facets}");
    }
    let mut topo = Topology::new();
    let solids = read_step(&result.step, &mut topo).unwrap();
    assert_eq!(solids.len(), report.after.solids);
    let mut sum = 0.0;
    for solid in solids {
        assert!(validate_solid(&topo, solid).unwrap().is_valid());
        let deflection = report.after.diagonal_mm / 200.0;
        let mesh = tessellate_solid(&topo, solid, deflection).unwrap();
        assert_eq!(boundary_edge_count(&mesh), 0);
        sum += solid_volume(&topo, solid, deflection).unwrap();
    }
    assert!((sum - report.after.volume_mm3).abs() <= volume * 1e-6);
}

/// The kinds of the surfaces of a result, sorted.
fn surfaces(result: &StepRepair) -> Vec<&'static str> {
    let mut kinds: Vec<_> = result
        .solids
        .iter()
        .flat_map(|&solid| solid_faces(&result.topology, solid).unwrap())
        .map(|face| result.topology.face(face).unwrap().surface().type_tag())
        .collect();
    kinds.sort_unstable();
    kinds
}

/// Every face of the solid `text` states that `keep` picks as a body of its own, no two of
/// them with an edge or a vertex in common.
fn apart(text: &str, keep: impl Fn(&Topology, FaceId) -> bool) -> String {
    let mut all = Topology::new();
    let mut faces = Vec::new();
    for index in 0.. {
        let copy = read_step(text, &mut all).unwrap()[0];
        let Some(&face) = solid_faces(&all, copy).unwrap().get(index) else {
            break;
        };
        if keep(&all, face) {
            faces.push(face);
        }
    }
    loose_faces(&mut all, &[], &faces)
}

fn is_plane(topo: &Topology, face: FaceId) -> bool {
    topo.face(face).unwrap().surface().is_planar()
}

/// Whether a face is flat and lies `height` up.
fn is_level(topo: &Topology, face: FaceId, height: f64) -> bool {
    let FaceSurface::Plane { normal, d } = topo.face(face).unwrap().surface() else {
        return false;
    };
    normal.z().abs() > 0.999 && (d * normal.z() - height).abs() < 1e-6
}

/// A block with a bore of radius 3 down its middle, and its volume.
fn bored(topo: &mut Topology) -> (SolidId, f64) {
    let block = make_box(topo, 20.0, 15.0, 10.0).unwrap();
    let tool = make_cylinder(topo, 3.0, 30.0).unwrap();
    transform_solid(topo, tool, &Mat4::translation(10.0, 7.5, -10.0)).unwrap();
    let solid = boolean(topo, BooleanOp::Cut, block, tool).unwrap();
    (solid, 3000.0 - 90.0 * PI)
}

fn cylinder(topo: &mut Topology, radius: f64, height: f64) -> SolidId {
    make_cylinder(topo, radius, height).unwrap()
}

fn walls() -> Vec<Vec<Point3>> {
    let mut faces = block_faces(BOX);
    faces.remove(1);
    faces
}

// Gaps.

#[test]
fn a_block_of_six_loose_faces_with_its_top_a_hair_too_high_is_joined() {
    let mut faces = block_faces(BOX);
    shift(&mut faces[1], Vec3::new(0.0, 0.0, 0.000_05));
    let text = loose_polygons(&faces);
    // Faces keep their planes, so the block is as high as its top lies.
    let result = repaired(&text, Healed, 960.0, 1e-5);
    let exact = 120.0 * 8.000_05;
    assert!((result.report.after.volume_mm3 - exact).abs() < 1e-6);
    let report = &result.report;
    assert!((report.tolerance_mm - 308f64.sqrt() * 1e-3).abs() < 1e-6);
    assert_eq!([report.before.solids, report.before.faces], [0, 6]);
    assert_eq!(
        [report.before.loose_faces, report.before.open_edges],
        [6, 24]
    );
    assert_eq!([report.after.solids, report.after.faces], [1, 6]);
    assert_eq!([report.capped_openings, report.new_faces], [0, 0]);
    assert_eq!(report.volume_change, None);
    assert!(report.size_change < 1e-5);
    assert_eq!(surfaces(&result), ["plane"; 6]);
}

/// A gap just within the tolerance is closed, one just past it is not, and
/// nothing is stretched over it: the top stays a face of its own.
#[test]
fn a_gap_wider_than_the_tolerance_is_refused() {
    let gap = |gap: f64| {
        let mut faces = block_faces(BOX);
        shift(&mut faces[1], Vec3::new(0.0, 0.0, gap));
        loose_polygons(&faces)
    };
    repaired(&gap(0.017), Healed, 120.0 * 8.017, 1e-9);
    for wide in [0.018, 0.05, 0.5] {
        let error = repair(&gap(wide)).unwrap_err();
        assert_eq!(
            error.refusal,
            StepRepairRefusal::LooseFaces {
                faces: 1,
                open_edges: 4
            },
            "{wide}"
        );
        assert_eq!(error.before.unwrap().open_edges, 24);
        // Without covers the walls stay open too.
        let options = StepRepairOptions::default().with_max_openings(0);
        let error = repair_step_solids(gap(wide).as_bytes(), &options).unwrap_err();
        assert_eq!(
            error.refusal,
            StepRepairRefusal::NoSolid { open_edges: 8 },
            "{wide}"
        );
    }
    let options = StepRepairOptions::default().with_tolerance(0.1);
    let result = repair_step_solids(gap(0.05).as_bytes(), &options).unwrap();
    assert_sound(&result, Healed, 120.0 * 8.05, 1e-9);
}

#[test]
fn curved_faces_that_share_nothing_are_joined() {
    let mut topo = Topology::new();
    let (solid, volume) = bored(&mut topo);
    let text = apart(&write_step(&topo, &[solid]).unwrap(), |_, _| true);
    let result = repaired(&text, Healed, volume, 1e-9);
    assert_eq!(result.report.before.loose_faces, 7);
    assert_eq!(surfaces(&result)[0], "cylinder");
}

/// Real parts taken to pieces, no two faces with an edge in common: planes,
/// cylinders, cones, a horn torus, fillets and splines.
#[test]
fn real_parts_in_pieces_are_put_together_again() {
    for text in [
        include_str!("data/pipe-tee.step"),
        include_str!("data/Gentle-Gecko-W-Fillet.step"),
        include_str!("data/shapr3d_walking_stick_foot.step"),
        include_str!("data/lemon-torus-band.step"),
    ] {
        let options = StepCheckOptions::default().with_exact_volumes();
        let whole = check_step_solids(text.as_bytes(), &options);
        assert_eq!(whole.solids.len(), 1);
        let result = repair(&apart(text, |_, _| true)).unwrap();
        let report = &result.report;
        assert_eq!(report.method, Healed);
        assert_eq!(report.before.loose_faces, whole.faces);
        assert_eq!([report.after.solids, report.after.faces], [1, whole.faces]);
        let change = report.after.volume_mm3 / whole.volume_mm3 - 1.0;
        assert!(change.abs() < 1e-9, "{change}");
    }
}

/// The ends of a cylinder turned about its axis: their rims start elsewhere
/// than the wall's.
#[test]
fn rims_that_start_at_different_points_are_joined() {
    let mut topo = Topology::new();
    let wall = cylinder(&mut topo, 6.0, 20.0);
    let ends = cylinder(&mut topo, 6.0, 20.0);
    transform_solid(&mut topo, ends, &Mat4::rotation_z(0.7)).unwrap();
    let mut faces: Vec<_> = solid_faces(&topo, wall).unwrap();
    faces.retain(|&face| !is_plane(&topo, face));
    faces.extend(
        solid_faces(&topo, ends)
            .unwrap()
            .into_iter()
            .filter(|&face| is_plane(&topo, face)),
    );
    let text = loose_faces(&mut topo, &[], &faces);
    let result = repaired(&text, Healed, 720.0 * PI, 1e-9);
    assert_eq!(result.report.after.faces, 3);
}

/// A top of several strips: the sides run past the seams between them.
#[test]
fn an_edge_along_several_others_is_cut_where_they_meet() {
    for seams in [&[0.0, 5.0, 12.0][..], &[0.0, 1.0, 2.0, 7.0, 11.5, 12.0]] {
        let mut faces = walls();
        for seam in seams.windows(2) {
            let at = |x: f64, y: f64| Point3::new(x, y, BOX[2]);
            let [from, to] = [seam[0], seam[1]];
            faces.push(vec![
                at(from, 0.0),
                at(to, 0.0),
                at(to, 10.0),
                at(from, 10.0),
            ]);
        }
        let result = repaired(&loose_polygons(&faces), Healed, 960.0, 1e-9);
        assert_eq!(result.report.after.faces, 4 + seams.len());
    }
}

/// Each face in turn, and every other one, the wrong way round.
#[test]
fn faces_that_face_different_ways_are_turned() {
    let flips = (0..6).map(|index| 1 << index).chain([0b10_1010, 0b11_1111]);
    for flipped in flips {
        let mut faces = block_faces(BOX);
        for (index, face) in faces.iter_mut().enumerate() {
            if flipped >> index & 1 == 1 {
                face.reverse();
            }
        }
        repaired(&loose_polygons(&faces), Healed, 960.0, 1e-9);
    }
}

#[test]
fn a_cavity_of_loose_faces_belongs_to_the_solid_round_it() {
    let mut faces = block_faces([20.0; 3]);
    let mut inner = block_faces([10.0; 3]);
    for face in &mut inner {
        shift(face, Vec3::new(5.0, 5.0, 5.0));
    }
    faces.extend(inner);
    let result = repaired(&loose_polygons(&faces), Healed, 7000.0, 1e-9);
    assert_eq!(result.report.after.solids, 1);
}

#[test]
fn two_blocks_of_loose_faces_are_two_solids() {
    let mut faces = block_faces(BOX);
    let mut other = block_faces([4.0, 5.0, 6.0]);
    for face in &mut other {
        shift(face, Vec3::new(30.0, 0.0, 0.0));
    }
    faces.extend(other);
    let result = repaired(&loose_polygons(&faces), Healed, 1080.0, 1e-9);
    assert_eq!(result.report.after.solids, 2);
}

/// Far from the origin, a tenth of a millimetre across, and ten metres.
#[test]
fn gaps_close_at_any_size_and_place() {
    for (scale, gap, away) in [
        (1.0, 0.000_05, 1e5),
        (0.01, 0.000_05, 0.0),
        (1000.0, 0.04, 0.0),
    ] {
        let size = BOX.map(|side| side * scale);
        let mut faces = block_faces(size);
        shift(&mut faces[1], Vec3::new(0.0, 0.0, gap));
        for face in &mut faces {
            shift(face, Vec3::new(away, -away, away));
        }
        let volume = size[0] * size[1] * (size[2] + gap);
        repaired(&loose_polygons(&faces), Healed, volume, 1e-7);
        faces.remove(1);
        let volume = size.iter().product();
        let result = repaired(&loose_polygons(&faces), HealedAndCapped, volume, 1e-7);
        assert_eq!(result.report.new_faces, 1);
    }
}

// Openings.

#[test]
fn a_block_without_its_top_gets_one_flat_face() {
    let result = repaired(&loose_polygons(&walls()), HealedAndCapped, 960.0, 1e-12);
    let report = &result.report;
    assert_eq!([report.capped_openings, report.new_faces], [1, 1]);
    assert_eq!([report.before.faces, report.after.faces], [5, 6]);
    assert_eq!(surfaces(&result), ["plane"; 6]);
    assert!(!report.is_guess());

    // The same, written as the solid it is not.
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, BOX[0], BOX[1], BOX[2]).unwrap();
    let top = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| is_level(&topo, face, BOX[2]));
    let text = open_solid(&mut topo, solid, |face| Some(face) == top);
    repaired(&text, HealedAndCapped, 960.0, 1e-12);
}

#[test]
fn a_cylinder_without_its_ends_gets_two_flat_faces() {
    let mut topo = Topology::new();
    let solid = cylinder(&mut topo, 6.0, 20.0);
    let text = apart(&write_step(&topo, &[solid]).unwrap(), |topo, face| {
        !is_plane(topo, face)
    });
    let result = repaired(&text, HealedAndCapped, 720.0 * PI, 1e-9);
    assert_eq!(result.report.capped_openings, 2);
    assert_eq!(result.report.doubts(), [SeveralNewFaces]);
    assert_eq!(surfaces(&result), ["cylinder", "plane", "plane"]);
}

#[test]
fn a_cone_and_a_dome_without_their_floors_get_them_back() {
    let mut topo = Topology::new();
    let cone = make_cone(&mut topo, 6.0, 0.0, 10.0).unwrap();
    let ball = make_sphere(&mut topo, 6.0, 16).unwrap();
    let above = make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();
    transform_solid(&mut topo, above, &Mat4::translation(-10.0, -10.0, 2.0)).unwrap();
    let dome = boolean(&mut topo, BooleanOp::Intersect, ball, above).unwrap();
    for (solid, volume) in [(cone, 120.0 * PI), (dome, 224.0 / 3.0 * PI)] {
        let source = topo.clone();
        let text = open_solid(&mut topo, solid, |face| is_plane(&source, face));
        let result = repaired(&text, HealedAndCapped, volume, 1e-9);
        assert_eq!(result.report.new_faces, 1);
    }
}

/// The two rims at each end of a pipe are one face.
#[test]
fn an_opening_within_another_is_its_hole() {
    for (inner, thick) in [(4.0, "a thick pipe"), (5.95, "a thin one")] {
        let mut topo = Topology::new();
        let outer = cylinder(&mut topo, 6.0, 20.0);
        let tool = cylinder(&mut topo, inner, 40.0);
        transform_solid(&mut topo, tool, &Mat4::translation(0.0, 0.0, -10.0)).unwrap();
        transform_solid(&mut topo, tool, &Mat4::rotation_z(0.4)).unwrap();
        let pipe = boolean(&mut topo, BooleanOp::Cut, outer, tool).unwrap();
        let text = open_solid(&mut topo.clone(), pipe, |face| is_plane(&topo, face));
        let volume = PI * (36.0 - inner * inner) * 20.0;
        let result = repaired(&text, HealedAndCapped, volume, 1e-8);
        let report = &result.report;
        assert_eq!(
            [report.capped_openings, report.new_faces],
            [4, 2],
            "{thick}"
        );
        assert_eq!(report.doubts(), [SeveralNewFaces, SeparatePieces]);
        // With one end there, the other is certain.
        let text = open_solid(&mut topo.clone(), pipe, |face| is_level(&topo, face, 20.0));
        let report = repaired(&text, HealedAndCapped, volume, 1e-8).report;
        assert_eq!([report.capped_openings, report.new_faces], [2, 1]);
        assert!(!report.is_guess(), "{thick}");
    }
}

/// Two rooms with a wall between them, and without it: the faces round the
/// opening are the same as those of two boxes that never were one part.
#[test]
fn a_result_that_is_a_guess_says_so() {
    let mut faces = block_faces(BOX);
    let mut beside = block_faces(BOX);
    for face in &mut beside {
        shift(face, Vec3::new(BOX[0] + 3.0, 0.0, 0.0));
    }
    let faces_at = |faces: &[Vec<Point3>], x: f64| {
        faces
            .iter()
            .position(|face| face.iter().all(|corner| (corner.x() - x).abs() < 1e-9))
            .unwrap()
    };
    faces.remove(faces_at(&faces, BOX[0]));
    beside.remove(faces_at(&beside, BOX[0] + 3.0));
    faces.extend(beside);
    let report = repaired(&loose_polygons(&faces), HealedAndCapped, 1920.0, 1e-9).report;
    assert_eq!(report.after.solids, 2);
    assert_eq!(
        report.doubts(),
        [SeveralNewFaces, SeparatePieces, SeveralSolids]
    );
}

/// What the file does not state in full is an opening like any other, but
/// never a certain one.
#[test]
fn a_face_missing_from_the_file_is_covered_and_doubted() {
    let text = block();
    let gone = |kind: &str| without(&text, entities(&text, kind)[0]);
    let report = repaired(&gone("PLANE"), HealedAndCapped, 960.0, 1e-9).report;
    assert_eq!([report.before.faces, report.before.unread_faces], [5, 1]);
    assert_eq!([report.after.faces, report.after.unread_faces], [6, 0]);
    assert_eq!(report.doubts(), [UnreadFaces]);
    // The two faces along an edge without its line.
    let report = repaired(&gone("LINE"), HealedAndCapped, 960.0, 1e-9).report;
    assert_eq!(report.before.unread_faces, 2);
    assert_eq!(report.doubts(), [SeveralNewFaces, UnreadFaces]);

    // A cavity that is gone without a trace is not left out quietly.
    let mut topo = Topology::new();
    let outer = make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();
    let inner = make_box(&mut topo, 6.0, 6.0, 6.0).unwrap();
    transform_solid(&mut topo, inner, &Mat4::translation(7.0, 7.0, 7.0)).unwrap();
    let hollow = boolean(&mut topo, BooleanOp::Cut, outer, inner).unwrap();
    let text = write_step(&topo, &[hollow]).unwrap();
    let shells = entities(&text, "CLOSED_SHELL");
    let cavity = text
        .split(';')
        .find(|line| line.trim().starts_with(&format!("#{}", shells[1])))
        .unwrap();
    let mut gutted = text.clone();
    for id in cavity.split('#').skip(2) {
        let digits: String = id.chars().take_while(char::is_ascii_digit).collect();
        gutted = without(&gutted, digits.parse().unwrap());
    }
    assert_eq!(
        refusal(&gutted),
        StepRepairRefusal::FacesNotRead { faces: 6 }
    );
}

/// Two missing sides leave one opening round an edge that is gone: two flat
/// faces along it.
#[test]
fn an_opening_round_a_corner_is_covered_flat() {
    let mut faces = block_faces(BOX);
    faces.remove(2);
    faces.remove(1);
    let result = repaired(&loose_polygons(&faces), HealedAndCapped, 960.0, 1e-12);
    let report = &result.report;
    assert_eq!([report.capped_openings, report.new_faces], [1, 2]);
    assert_eq!(report.doubts(), [SeveralNewFaces]);
    assert_eq!(surfaces(&result), ["plane"; 6]);
}

/// Upper corners 8, 9, 8 and 9 high: the surface through four straight
/// edges is the twisted plane between them, half way up in the mean.
#[test]
fn an_opening_with_a_twisted_edge_gets_the_surface_through_it() {
    let mut faces = walls();
    for corner in faces.iter_mut().flatten() {
        let is_high = (corner.x() > 6.0) == (corner.y() > 5.0);
        if corner.z() > 4.0 && !is_high {
            *corner = *corner + Vec3::new(0.0, 0.0, 1.0);
        }
    }
    let result = repaired(&loose_polygons(&faces), HealedAndCapped, 1020.0, 1e-9);
    assert_eq!(
        [result.report.new_faces, result.report.curved_faces],
        [1, 1]
    );
    assert_eq!(result.report.doubts(), [CurvedFace]);
    assert_eq!(surfaces(&result)[0], "nurbs");
}

/// A round bar milled off by a cylinder across it, without the milled face.
/// Its rim rises from 15 to `25 - sqrt(75)`. The surface through the rim
/// stays between its lowest and highest point, which bounds the volume.
#[test]
fn an_opening_with_a_saddle_for_a_rim_is_covered() {
    let mut topo = Topology::new();
    let bar = cylinder(&mut topo, 5.0, 20.0);
    let tool = cylinder(&mut topo, 10.0, 40.0);
    let across = Mat4::translation(0.0, 0.0, 25.0)
        * Mat4::rotation_y(PI / 2.0)
        * Mat4::translation(0.0, 0.0, -20.0);
    transform_solid(&mut topo, tool, &across).unwrap();
    let milled = boolean(&mut topo, BooleanOp::Cut, bar, tool).unwrap();
    let is_milled = |topo: &Topology, face: FaceId| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(wall) if wall.radius() > 7.0);
    let source = topo.clone();
    let text = open_solid(&mut topo, milled, |face| is_milled(&source, face));
    let result = repair(&text).unwrap();
    let base = 25.0 * PI;
    let [low, high] = [base * 15.0, base * (25.0 - 75f64.sqrt())];
    assert_sound(
        &result,
        HealedAndCapped,
        f64::midpoint(low, high),
        (high - low) / (high + low),
    );
    assert_eq!(result.report.new_faces, 1);
    // Its size is read off the surface's control points, which stand off it.
    let options = StepRepairOptions::default().with_max_changes(0.0, 0.05);
    let error = repair_step_solids(text.as_bytes(), &options).unwrap_err();
    assert!(matches!(
        error.refusal,
        StepRepairRefusal::SizeChanged { .. }
    ));
}

/// Without one of its round edges a block gets that back, up to the shape
/// of the section.
#[test]
fn a_missing_rounding_is_covered_from_edge_to_edge() {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 12.0, 10.0, 8.0).unwrap();
    let edge = solid_edges(&topo, block).unwrap()[0];
    let round = fillet_cascade(&mut topo, block, &[edge], 2.0).unwrap();
    let volume = solid_volume(&topo, round.solid, 0.01).unwrap();
    let source = topo.clone();
    let text = open_solid(&mut topo, round.solid, |face| !is_plane(&source, face));
    let result = repaired(&text, HealedAndCapped, volume, 1e-9);
    assert_eq!(result.report.new_faces, 1);
}

/// `count` blocks beside each other, each without its top.
fn open_blocks(count: u32) -> String {
    let mut faces = Vec::new();
    for index in 0..count {
        for mut face in walls() {
            shift(&mut face, Vec3::new(20.0 * f64::from(index), 0.0, 0.0));
            faces.push(face);
        }
    }
    loose_polygons(&faces)
}

#[test]
fn as_many_openings_as_allowed_are_covered_and_none_of_one_more() {
    let result = repaired(&open_blocks(16), HealedAndCapped, 15_360.0, 1e-9);
    assert_eq!(result.report.capped_openings, 16);
    assert_eq!(result.report.after.solids, 16);
    let text = open_blocks(17);
    assert_eq!(
        refusal(&text),
        StepRepairRefusal::TooManyOpenings {
            found: 17,
            limit: 16
        }
    );
    let options = StepRepairOptions::default().with_max_openings(17);
    let result = repair_step_solids(text.as_bytes(), &options).unwrap();
    assert_sound(&result, HealedAndCapped, 16_320.0, 1e-9);
}

/// A pocket up from the floor of a block without its top. Where it reaches
/// the opening, a flat cover would run through it.
#[test]
fn a_cover_that_would_run_through_another_face_is_refused() {
    let open = |depth: f64| {
        let mut faces = walls();
        faces.remove(0);
        let [x, y, _] = BOX;
        let outer = [(0.0, 0.0), (x, 0.0), (x, y), (0.0, y)];
        let inner = [(3.0, 3.0), (9.0, 3.0), (9.0, 7.0), (3.0, 7.0)];
        let at = |(x, y): (f64, f64), z| Point3::new(x, y, z);
        for side in 0..4 {
            let next = (side + 1) % 4;
            faces.push(vec![
                at(outer[side], 0.0),
                at(inner[side], 0.0),
                at(inner[next], 0.0),
                at(outer[next], 0.0),
            ]);
            faces.push(vec![
                at(inner[side], 0.0),
                at(inner[side], depth),
                at(inner[next], depth),
                at(inner[next], 0.0),
            ]);
        }
        faces.push(
            inner
                .iter()
                .rev()
                .map(|&corner| at(corner, depth))
                .collect(),
        );
        loose_polygons(&faces)
    };
    repaired(&open(5.0), HealedAndCapped, 960.0 - 120.0, 1e-9);
    for depth in [8.0, 9.0] {
        assert!(
            matches!(
                refusal(&open(depth)),
                StepRepairRefusal::OpeningNotCovered { .. }
            ),
            "{depth}: {:?}",
            refusal(&open(depth))
        );
    }
}

// What there is nothing to close in.

#[test]
fn a_single_sheet_is_no_solid() {
    let sheet = vec![block_faces(BOX).remove(1)];
    assert_eq!(
        refusal(&loose_polygons(&sheet)),
        StepRepairRefusal::NoSolid { open_edges: 4 }
    );
    let mut topo = Topology::new();
    let solid = cylinder(&mut topo, 6.0, 20.0);
    let ends = apart(&write_step(&topo, &[solid]).unwrap(), is_plane);
    assert_eq!(refusal(&ends), StepRepairRefusal::NoSolid { open_edges: 2 });
}

/// Two copies of one face back to back enclose nothing.
#[test]
fn a_body_without_volume_is_refused() {
    let top = block_faces(BOX).remove(1);
    let mut back = top.clone();
    back.reverse();
    let text = loose_polygons(&[top, back]);
    assert_eq!(refusal(&text), StepRepairRefusal::NoVolume);
}

#[test]
fn faces_beside_a_solid_are_refused_and_not_covered() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, BOX[0], BOX[1], BOX[2]).unwrap();
    let mut beside = walls();
    for face in &mut beside {
        shift(face, Vec3::new(30.0, 0.0, 0.0));
    }
    let faces: Vec<_> = beside
        .iter()
        .map(|corners| remus_topology::builder::make_planar_face(&mut topo, corners, 1e-7).unwrap())
        .collect();
    let sheet = loose_faces(&mut topo.clone(), &[solid], &faces[..1]);
    assert_eq!(
        refusal(&sheet),
        StepRepairRefusal::LooseFaces {
            faces: 1,
            open_edges: 4
        }
    );
    let open = loose_faces(&mut topo, &[solid], &faces);
    let error = repair(&open).unwrap_err();
    assert_eq!(
        error.refusal,
        StepRepairRefusal::LooseFaces {
            faces: 5,
            open_edges: 4
        }
    );
    let before = error.before.unwrap();
    assert_eq!([before.solids, before.loose_faces], [1, 5]);
}

/// A solid that closes beside one that was there doubles the volume.
#[test]
fn a_volume_that_changes_too_much_is_refused() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, BOX[0], BOX[1], BOX[2]).unwrap();
    let other = make_box(&mut topo, BOX[0], BOX[1], BOX[2]).unwrap();
    transform_solid(&mut topo, other, &Mat4::translation(20.0, 0.0, 0.0)).unwrap();
    let faces = solid_faces(&topo, other).unwrap();
    let text = loose_faces(&mut topo, &[solid], &faces);
    let StepRepairRefusal::VolumeChanged { change, limit } = refusal(&text) else {
        panic!("{:?}", refusal(&text));
    };
    assert!((change - 1.0).abs() < 1e-9 && (limit - 0.05).abs() < 1e-12);
    let options = StepRepairOptions::default().with_max_changes(0.02, 1.5);
    let result = repair_step_solids(text.as_bytes(), &options).unwrap();
    assert_sound(&result, Healed, 1920.0, 1e-9);
}

/// Whole files come back as they were: a block, one with a bore, one with a
/// cavity, two at once and a ball.
#[test]
fn closed_solids_are_left_as_they_are() {
    let mut topo = Topology::new();
    let (bored, bored_volume) = bored(&mut topo);
    let outer = make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();
    let inner = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    transform_solid(&mut topo, inner, &Mat4::translation(5.0, 5.0, 5.0)).unwrap();
    let hollow = boolean(&mut topo, BooleanOp::Cut, outer, inner).unwrap();
    let ball = make_sphere(&mut topo, 10.0, 16).unwrap();
    let apart = make_box(&mut topo, 5.0, 5.0, 5.0).unwrap();
    transform_solid(&mut topo, apart, &Mat4::translation(50.0, 0.0, 0.0)).unwrap();
    let write = |solids: &[SolidId]| write_step(&topo, solids).unwrap();
    for (text, volume) in [
        (block(), 960.0),
        (write(&[bored]), bored_volume),
        (write(&[hollow]), 7000.0),
        (write(&[ball]), 4000.0 * PI / 3.0),
        (write(&[hollow, apart]), 7125.0),
    ] {
        let result = repaired(&text, Healed, volume, 1e-9);
        let report = &result.report;
        assert_eq!(report.before.solids, report.after.solids);
        assert_eq!(report.before.faces, report.after.faces);
        assert!(report.volume_change.unwrap() < 1e-9);
        assert!(report.size_change < 1e-12);
        assert!(!report.is_guess());
    }
}

/// More than 20,000 triangles that share no edge, one of them missing.
#[test]
fn many_loose_facets_are_joined() {
    let (mut triangles, volume) = faceted_ball(72, 25.0);
    let count = triangles.len();
    assert!(count > 20_000);
    triangles.swap_remove(count / 2);
    let (geometry, faces) = poly_faces(&triangles, 20);
    let geometry = format!(
        "{geometry}#11=OPEN_SHELL('',({}));\n#10=SHELL_BASED_SURFACE_MODEL('',(#11));\n",
        step_shape_support::list(&faces)
    );
    let text = wrapped("MANIFOLD_SURFACE_SHAPE_REPRESENTATION", "#10", &geometry);
    let result = repair(&text).unwrap();
    let report = &result.report;
    assert_eq!([report.capped_openings, report.new_faces], [1, 1]);
    assert_eq!([report.after.solids, report.after.faces], [1, count]);
    assert_eq!(report.after.open_edges, 0);
    assert!((report.after.volume_mm3 - volume).abs() < volume * 1e-9);
}

/// So many faces on one another that telling their edges apart would take
/// the square of them.
#[test]
fn faces_stacked_on_each_other_are_refused_by_name() {
    let corner = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let sheet = vec![corner(0.0, 0.0), corner(10.0, 0.0), corner(0.0, 10.0)];
    let refused = refusal(&loose_polygons(&vec![sheet; 2000]));
    assert!(
        matches!(refused, StepRepairRefusal::LimitExceeded { .. }),
        "{refused:?}"
    );
}

#[test]
fn damaged_files_and_wrong_options_are_refused_by_name() {
    let whole = block();
    for text in ["", "   ", &whole[..whole.len() / 2]] {
        let error = repair(text).unwrap_err();
        assert!(matches!(
            error.refusal,
            StepRepairRefusal::Unreadable(StepUnreadable::Damaged { .. })
        ));
        assert_eq!((error.before, error.tolerance_mm), (None, None));
    }
    for options in [
        StepRepairOptions::default().with_tolerance(0.0),
        StepRepairOptions::default().with_tolerance(f64::NAN),
        StepRepairOptions::default().with_max_changes(-1.0, 0.05),
        StepRepairOptions::default().with_max_changes(0.02, f64::INFINITY),
    ] {
        let error = repair_step_solids(whole.as_bytes(), &options).unwrap_err();
        assert!(matches!(
            error.refusal,
            StepRepairRefusal::InvalidOption { .. }
        ));
    }
}

/// One tetrahedron of 10 cubic millimetres, mapped twice into the shape of a
/// product.
fn mapped_twice() -> String {
    let at = |x, y, z| Point3::new(x, y, z);
    let [a, b, c, d] = [
        at(0.0, 0.0, 0.0),
        at(3.0, 0.0, 0.0),
        at(0.0, 4.0, 0.0),
        at(0.0, 0.0, 5.0),
    ];
    let polygons = [[a, c, b], [a, b, d], [b, c, d], [a, d, c]].map(|corners| corners.to_vec());
    let (faces, ids) = poly_faces(&polygons, 100);
    let ids: Vec<String> = ids.iter().map(|id| format!("#{id}")).collect();
    let geometry = format!(
        "{faces}#10=CLOSED_SHELL('',({}));\n\
         #11=MANIFOLD_SOLID_BREP('',#10);\n\
         #12=SHAPE_REPRESENTATION('',(#11,#13),#4);\n\
         #13=AXIS2_PLACEMENT_3D('',#14,$,$);\n\
         #14=CARTESIAN_POINT('',(0.,0.,0.));\n\
         #15=REPRESENTATION_MAP(#13,#12);\n\
         #16=MAPPED_ITEM('',#15,#17);\n\
         #17=AXIS2_PLACEMENT_3D('',#18,$,$);\n\
         #18=CARTESIAN_POINT('',(10.,0.,0.));\n\
         #19=MAPPED_ITEM('',#15,#20);\n\
         #20=AXIS2_PLACEMENT_3D('',#21,$,$);\n\
         #21=CARTESIAN_POINT('',(20.,0.,0.));\n\
         #30=APPLICATION_CONTEXT('');\n\
         #31=PRODUCT_CONTEXT('',#30,'');\n\
         #32=PRODUCT('part','part','',(#31));\n\
         #33=PRODUCT_DEFINITION_FORMATION('','',#32);\n\
         #34=PRODUCT_DEFINITION_CONTEXT('',#30,'');\n\
         #35=PRODUCT_DEFINITION('','',#33,#34);\n\
         #36=PRODUCT_DEFINITION_SHAPE('','',#35);\n\
         #37=SHAPE_DEFINITION_REPRESENTATION(#36,#5);\n",
        ids.join(",")
    );
    wrapped("SHAPE_REPRESENTATION", "#16,#19", &geometry)
}

/// An occurrence that names a product the file does not hold was read as no
/// assembly at all: one plate and one pin, where five parts belong.
#[test]
fn an_assembly_that_lacks_a_product_is_damaged() {
    let text = include_str!("data/step_structure/nested_assembly_ap214.step");
    let lacking = text.replacen("#5,#384,$);", "#5,#99999,$);", 1);
    assert_ne!(lacking, text);
    let damaged = |reason: &StepUnreadable| matches!(reason, StepUnreadable::Damaged { reason } if reason.contains("#99999"));
    let found = check_step_solids(lacking.as_bytes(), &StepCheckOptions::default());
    assert!(
        matches!(&found.outcome, StepSolidOutcome::Unreadable(reason) if damaged(reason)),
        "{found:?}"
    );
    let refused = refusal(&lacking);
    assert!(
        matches!(&refused, StepRepairRefusal::Unreadable(reason) if damaged(reason)),
        "{refused:?}"
    );
}

/// A number just past the last one a file states is missing like any other.
/// What the reader adds to restate a polygon once took such numbers, and a
/// reference to one was read as a reference to that.
#[test]
fn a_missing_number_just_past_the_last_is_missing() {
    let text = mapped_twice();
    let faces = entities(&text, "FACE_SURFACE");
    let last = *faces.last().unwrap();
    assert!(!text.contains(&format!("#{}", last + 1)));
    for missing in (last + 1..=last + 5).chain([99999, u64::MAX]) {
        // What is missing, and what refers to it.
        for (gone, user) in [(19, 5), (10, 11), (1, 4), (faces[0], 10)] {
            let lacking = without(&text, gone);
            let lacking = edit(&lacking, user, &format!("#{gone}"), &format!("#{missing}"));
            let found = check_step_solids(lacking.as_bytes(), &StepCheckOptions::default());
            let what = format!("#{gone} as #{missing}: {found:?}");
            let repaired = repair_step_solids(lacking.as_bytes(), &StepRepairOptions::default());
            if gone == faces[0] {
                let unread: Vec<_> = found
                    .unread_faces
                    .iter()
                    .map(|face| (face.face, face.referring, face.missing))
                    .collect();
                assert_eq!(unread, [(missing, user, missing)], "{what}");
                assert_eq!((found.solids.len(), found.faces), (0, 6), "{what}");
                let doubts = repaired.unwrap().report.doubts();
                assert!(doubts.contains(&UnreadFaces), "{what} {doubts:?}");
                continue;
            }
            let named = |reason: &StepUnreadable| {
                matches!(reason, StepUnreadable::Damaged { reason }
                    if reason.contains(&format!("#{user} refers to #{missing},")))
            };
            assert!(
                matches!(&found.outcome, StepSolidOutcome::Unreadable(reason) if named(reason)),
                "{what}"
            );
            assert!(
                matches!(&repaired.unwrap_err().refusal, StepRepairRefusal::Unreadable(reason) if named(reason)),
                "{what}"
            );
        }
    }
}

/// Whatever statement a file lacks, either the same solids are found in the
/// same places, or the check says that something is missing and the repair
/// refuses or doubts.
#[test]
fn no_missing_statement_loses_a_body_or_its_place_silently() {
    let assembly = include_str!("data/step_structure/nested_assembly_ap214.step");
    let colours = include_str!("data/step_structure/part_solid_and_face_colours_inch.step");
    let options = StepCheckOptions::default().with_triangles(false);
    for (name, text, solids) in [
        ("assembly", assembly.to_string(), 5),
        ("colours", colours.to_string(), 2),
        ("mapped", mapped_twice(), 2),
    ] {
        let whole = check_step_solids(text.as_bytes(), &options);
        assert_eq!(whole.outcome, StepSolidOutcome::ClosedSolids, "{whole:?}");
        assert_eq!((whole.solids.len(), whole.unplaced_bodies), (solids, 0));
        let ids: Vec<u64> = text
            .split(';')
            .filter_map(|statement| {
                let (id, _) = statement.trim().split_once('=')?;
                id.trim().strip_prefix('#')?.parse().ok()
            })
            .collect();
        assert!(ids.len() > 50);
        let (mut harmless, mut placeless) = (0, 0);
        for id in ids {
            let lacking = without(&text, id);
            let found = check_step_solids(lacking.as_bytes(), &options);
            let what = format!("{name} #{id}: {:?}", found.outcome);
            if matches!(found.outcome, StepSolidOutcome::Unreadable(_)) {
                continue;
            }
            if !found.unread_faces.is_empty() {
                assert_ne!(found.outcome, StepSolidOutcome::ClosedSolids, "{what}");
                continue;
            }
            let repaired = repair_step_solids(lacking.as_bytes(), &StepRepairOptions::default());
            if found.unplaced_bodies > 0 {
                placeless += 1;
                let repaired = repaired.unwrap_or_else(|error| panic!("{what}: {error}"));
                assert_eq!(repaired.report.doubts(), [UnplacedBodies], "{what}");
                assert_eq!(repaired.diagnostics, found.diagnostics, "{what}");
                continue;
            }
            harmless += 1;
            for found in [&found, &repaired.unwrap().check] {
                assert_eq!(found.solids.len(), solids, "{what}");
                let same = |a: f64, b: f64| (a - b).abs() <= 1e-9 * b;
                assert!(same(found.diagonal_mm, whole.diagonal_mm), "{what}");
                let off = (found.volume_mm3 - whole.volume_mm3).abs();
                assert!(off <= 2.0 * whole.volume_error_mm3, "{what}");
            }
        }
        // Names, colours and contexts; and links that nothing refers to.
        assert!(harmless > 2, "{name}: {harmless}");
        assert_eq!(placeless > 0, name != "colours", "{name}");
    }
}
