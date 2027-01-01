//! What [`check_step_solids`] says of whole, open, mixed and damaged files.
#![cfg(not(target_arch = "wasm32"))]
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

mod step_shape_support;

use std::f64::consts::PI;
use std::fmt::Write as _;

use remus_io::step::{
    StepCheckOptions, StepSolidCheck, StepSolidOutcome, StepUnreadable, check_step_solids,
    read_step_bodies, read_step_with_report, write_step, write_step_bodies,
};
use remus_math::diagnostic::ToDiagnostic;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::primitives::{make_box, make_cylinder, make_sphere};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::Solid;
use step_shape_support::{
    BOX, block, block_faces, edit, entities, facet_solid, faceted_ball, list, loose_faces,
    loose_polygons, open_solid, poly_faces, without, wrapped,
};

/// The check with volumes integrated over the faces, once it has said the
/// same as the one that reads them from triangles.
fn check(text: &str) -> StepSolidCheck {
    let options = StepCheckOptions::default();
    let read = check_step_solids(text.as_bytes(), &options);
    let exact = check_step_solids(text.as_bytes(), &options.with_exact_volumes());
    assert_eq!(read.outcome, exact.outcome);
    assert_eq!(counts(&read), counts(&exact));
    assert_eq!(read.unread_faces, exact.unread_faces);
    for (read, exact) in read.solids.iter().zip(&exact.solids) {
        assert_eq!(read.has_volume, exact.has_volume);
        assert!(
            (read.volume_mm3 - exact.volume_mm3).abs()
                <= read.volume_error_mm3 + 1e-12 * exact.volume_mm3,
            "{read:?} {exact:?}"
        );
        assert!(exact.volume_error_mm3 <= read.volume_error_mm3);
        assert!(exact.has_volume != Some(true) || read.volume_error_mm3 < exact.volume_mm3);
    }
    exact
}

/// `[solids, faces, loose faces, open edges]`.
fn counts(check: &StepSolidCheck) -> [usize; 4] {
    [
        check.solids.len(),
        check.faces,
        check.loose_faces,
        check.open_edges,
    ]
}

fn close(value: f64, expected: f64) -> bool {
    (value - expected).abs() <= expected.abs() * 1e-9
}

fn codes(check: &StepSolidCheck) -> Vec<String> {
    let code = |found: &remus_io::step::StepImportDiagnostic| found.diagnostic().code().to_string();
    check.diagnostics.iter().map(code).collect()
}

#[test]
fn a_closed_block_is_one_solid_with_the_triangles_of_its_faces_in_file_order() {
    let text = block();
    let found = check(&text);
    assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids);
    assert_eq!(counts(&found), [1, 6, 0, 0]);
    assert!(close(found.volume_mm3, 960.0));
    assert!(close(found.diagonal_mm, 308f64.sqrt()));
    let faces: Vec<u64> = found
        .triangles
        .iter()
        .map(|face| face.face_entity)
        .collect();
    assert_eq!(faces, entities(&text, "ADVANCED_FACE"));
    let mut volume = 0.0;
    for face in &found.triangles {
        assert!(face.in_solid);
        assert_eq!(face.body, 0);
        assert_eq!(face.mesh.indices.len(), 6);
        assert_eq!(face.mesh.positions.len(), 4);
        for triangle in face.mesh.indices.chunks_exact(3) {
            let [a, b, c] = std::array::from_fn(|k| {
                face.mesh.positions[triangle[k] as usize] - Point3::new(0.0, 0.0, 0.0)
            });
            volume += a.dot(b.cross(c)) / 6.0;
        }
    }
    assert!(close(volume, 960.0), "the triangles face outward: {volume}");
    let bare = StepCheckOptions::default().with_triangles(false);
    let bare = check_step_solids(text.as_bytes(), &bare);
    assert!(bare.triangles.is_empty());
    assert_eq!(counts(&bare), counts(&found));
}

/// Most systems list surface bodies in a representation of their own kind,
/// which no reader here used to accept.
#[test]
fn surface_bodies_are_read_from_any_kind_of_shape_representation() {
    let plain = loose_polygons(&block_faces(BOX));
    let representation = entities(&plain, "SHAPE_REPRESENTATION")[0];
    let named = edit(
        &plain,
        representation,
        "SHAPE_REPRESENTATION",
        "MANIFOLD_SURFACE_SHAPE_REPRESENTATION",
    );
    assert_ne!(plain, named);
    for text in [&plain, &named] {
        let mut topo = Topology::new();
        assert_eq!(read_step_bodies(text, &mut topo).unwrap().sheets().len(), 6);
        let found = check(text);
        assert_eq!(found.outcome, StepSolidOutcome::NoSolid);
        assert_eq!(counts(&found), [0, 6, 6, 24]);
        assert_eq!(found.triangles.len(), 6);
        assert!(found.triangles.iter().all(|face| !face.in_solid));
        assert!(close(found.volume_mm3 + 1.0, 1.0));
    }
}

#[test]
fn an_open_shell_is_no_solid_whatever_the_file_calls_it() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, BOX[0], BOX[1], BOX[2]).unwrap();
    let top = |topo: &Topology, face| {
        topo.face(face)
            .unwrap()
            .effective_plane_normal()
            .is_some_and(|normal| normal.z() > 0.5)
    };
    let faces = solid_faces(&topo, solid).unwrap();
    let lid = *faces.iter().find(|&&face| top(&topo, face)).unwrap();
    let text = open_solid(&mut topo, solid, |face| face == lid);
    let found = check(&text);
    assert_eq!(found.outcome, StepSolidOutcome::NoSolid);
    assert_eq!(counts(&found), [0, 5, 5, 4]);
    assert_eq!(codes(&found), ["step_shell_not_closed"]);

    let mut topo = Topology::new();
    let solid = make_cylinder(&mut topo, 3.0, 7.0).unwrap();
    let planar: Vec<_> = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| topo.face(face).unwrap().surface().is_planar())
        .collect();
    let text = open_solid(&mut topo, solid, |face| planar.contains(&face));
    let found = check(&text);
    assert_eq!(found.outcome, StepSolidOutcome::NoSolid);
    assert_eq!(counts(&found), [0, 1, 1, 2]);
}

#[test]
fn a_sheet_alone_and_a_sheet_beside_a_solid() {
    let square = vec![block_faces([20.0, 20.0, 1.0])[0].clone()];
    let found = check(&loose_polygons(&square));
    assert_eq!(found.outcome, StepSolidOutcome::NoSolid);
    assert_eq!(counts(&found), [0, 1, 1, 4]);

    let mut topo = Topology::new();
    let solid = make_box(&mut topo, BOX[0], BOX[1], BOX[2]).unwrap();
    let far: Vec<Point3> = square[0]
        .iter()
        .map(|&corner| corner + Vec3::new(50.0, 0.0, 0.0))
        .collect();
    let face = remus_topology::builder::make_planar_face(&mut topo, &far, 1e-7).unwrap();
    let text = loose_faces(&mut topo, &[solid], &[face]);
    // The solid reader sees nothing but the solid, and says so.
    let mut plain = Topology::new();
    let read = read_step_with_report(&text, &mut plain).unwrap();
    assert_eq!(read.solids().len(), 1);
    let found = check(&text);
    assert_eq!(found.outcome, StepSolidOutcome::LooseFaces);
    assert_eq!(counts(&found), [1, 7, 1, 4]);
    assert!(close(found.volume_mm3, 960.0));
}

#[test]
fn several_solids_cavities_and_bores_are_measured() {
    let mut topo = Topology::new();
    let one = make_box(&mut topo, BOX[0], BOX[1], BOX[2]).unwrap();
    let two = make_cylinder(&mut topo, 2.0, 5.0).unwrap();
    transform_solid(&mut topo, two, &Mat4::translation(40.0, 0.0, 0.0)).unwrap();
    let found = check(&write_step(&topo, &[one, two]).unwrap());
    assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids);
    assert_eq!(counts(&found), [2, 9, 0, 0]);
    assert!(close(found.solids[0].volume_mm3, 960.0));
    assert!(close(found.solids[1].volume_mm3, 20.0 * PI));

    let mut topo = Topology::new();
    let outer = make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();
    let inner = make_box(&mut topo, 6.0, 6.0, 6.0).unwrap();
    transform_solid(&mut topo, inner, &Mat4::translation(7.0, 7.0, 7.0)).unwrap();
    let hollow = boolean(&mut topo, BooleanOp::Cut, outer, inner).unwrap();
    let found = check(&write_step(&topo, &[hollow]).unwrap());
    assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids);
    assert_eq!(counts(&found), [1, 12, 0, 0]);
    assert!(close(found.volume_mm3, 8000.0 - 216.0));

    let mut topo = Topology::new();
    let plate = make_box(&mut topo, 20.0, 20.0, 5.0).unwrap();
    let drill = make_cylinder(&mut topo, 3.0, 9.0).unwrap();
    transform_solid(&mut topo, drill, &Mat4::translation(10.0, 10.0, -2.0)).unwrap();
    let bored = boolean(&mut topo, BooleanOp::Cut, plate, drill).unwrap();
    let found = check(&write_step(&topo, &[bored]).unwrap());
    assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids);
    assert_eq!(counts(&found), [1, 7, 0, 0]);
    assert!(close(found.volume_mm3, 2000.0 - 45.0 * PI));
}

/// A whole sphere is one face of a file, and two of ours.
#[test]
fn a_face_built_in_parts_counts_once() {
    let text = include_str!("data/reference_vertex_loop_sphere.step");
    let found = check(text);
    assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids);
    assert_eq!(counts(&found), [1, 1, 0, 0]);
    assert!(close(found.volume_mm3, 4000.0 * PI / 3.0));
    assert_eq!(found.triangles.len(), 1);
}

/// Two faces on each other close, and hold nothing.
#[test]
fn a_solid_without_volume_is_named() {
    let mut topo = Topology::new();
    let corners = &block_faces([10.0, 10.0, 1.0])[1];
    let one = remus_topology::builder::make_planar_face(&mut topo, corners, 1e-7).unwrap();
    let front = topo.face(one).unwrap();
    let (wire, surface) = (front.outer_wire(), front.surface().clone());
    let back = topo.wire(wire).unwrap().clone();
    let back = topo.add_wire(back);
    let two = topo.add_face(Face::new_reversed(back, Vec::new(), surface));
    let shell = topo.add_shell(Shell::new(vec![one, two]).unwrap());
    let flat = topo.add_solid(Solid::new(shell, Vec::new()));
    let good = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    for solids in [vec![flat], vec![good, flat]] {
        let found = check(&write_step(&topo, &solids).unwrap());
        assert_eq!(found.outcome, StepSolidOutcome::SolidWithoutVolume);
        assert_eq!(found.solids.len(), solids.len());
        let last = found.solids.last().unwrap();
        assert!(last.has_volume == Some(false) && last.volume_mm3 < 1e-9);
    }
}

#[test]
fn a_file_cut_short_anywhere_is_damaged() {
    let text = block();
    let end = text.rfind("ENDSEC").unwrap();
    let mut lengths: Vec<usize> = (0..end).step_by(97).collect();
    lengths.push(end);
    for length in lengths {
        let found = check(&text[..length]);
        assert!(
            matches!(
                found.outcome,
                StepSolidOutcome::Unreadable(StepUnreadable::Damaged { .. })
            ),
            "{length}: {:?}",
            found.outcome
        );
        assert_eq!(counts(&found), [0; 4]);
    }
    for junk in ["", "  \n", "solid cube\nendsolid", "\u{0}\u{1}\u{2}"] {
        assert!(matches!(
            check(junk).outcome,
            StepSolidOutcome::Unreadable(StepUnreadable::Damaged { .. })
        ));
    }
    // Whole statements, one of them gone that no face can do without, or
    // that says what the faces are of.
    for kind in ["CLOSED_SHELL", "UNCERTAINTY_MEASURE_WITH_UNIT"] {
        let id = entities(&text, kind)[0];
        let outcome = check(&without(&text, id)).outcome;
        let StepSolidOutcome::Unreadable(StepUnreadable::Damaged { reason }) = outcome else {
            panic!("{kind}: {outcome:?}");
        };
        assert!(reason.contains(&format!("#{id}")), "{reason}");
    }
    let mut none = text.clone();
    for id in entities(&text, "PLANE") {
        none = without(&none, id);
    }
    assert!(matches!(
        check(&none).outcome,
        StepSolidOutcome::Unreadable(StepUnreadable::Damaged { .. })
    ));
}

/// `[faces, loose faces, open edges, unread faces]` of a file that lacks
/// `gone`, which every unread face must name.
fn lacking(text: &str, gone: u64) -> (StepSolidCheck, [usize; 4]) {
    let found = check(&without(text, gone));
    assert!(found.unread_faces.iter().all(|face| face.missing == gone));
    let counts = [
        found.faces,
        found.loose_faces,
        found.open_edges,
        found.unread_faces.len(),
    ];
    (found, counts)
}

#[test]
fn a_face_the_file_does_not_state_in_full_is_left_out_and_named() {
    let text = block();
    let faces = entities(&text, "ADVANCED_FACE");
    let first = |kind: &str| entities(&text, kind)[0];

    let (found, counts) = lacking(&text, first("PLANE"));
    assert_eq!(found.outcome, StepSolidOutcome::NoSolid);
    assert_eq!(counts, [5, 5, 4, 1]);
    assert_eq!(found.triangles.len(), 5);
    let unread = found.unread_faces[0];
    assert!(faces.contains(&unread.face));
    assert_eq!(unread.referring, unread.face);
    assert!(found.solids.is_empty());

    // An edge is a part of two faces, a corner of three.
    let (found, counts) = lacking(&text, first("LINE"));
    assert_eq!(found.outcome, StepSolidOutcome::NoSolid);
    assert_eq!(counts, [4, 4, 6, 2]);
    let edge = found.unread_faces[0].referring;
    assert!(entities(&text, "EDGE_CURVE").contains(&edge));
    let (_, counts) = lacking(&text, first("VERTEX_POINT"));
    assert_eq!(counts, [3, 3, 6, 3]);

    // The face itself.
    let (found, counts) = lacking(&text, faces[2]);
    assert_eq!(counts, [5, 5, 4, 1]);
    assert_eq!(found.unread_faces[0].face, faces[2]);
}

/// A body that lost a face is no solid, whatever else the file holds, and
/// the others stay what they are.
#[test]
fn a_face_that_is_missing_opens_only_the_body_it_is_of() {
    let mut topo = Topology::new();
    let one = make_box(&mut topo, BOX[0], BOX[1], BOX[2]).unwrap();
    let two = make_cylinder(&mut topo, 2.0, 5.0).unwrap();
    transform_solid(&mut topo, two, &Mat4::translation(40.0, 0.0, 0.0)).unwrap();
    let text = write_step(&topo, &[one, two]).unwrap();
    let wall = entities(&text, "CYLINDRICAL_SURFACE")[0];
    let (found, counts) = lacking(&text, wall);
    assert_eq!(found.outcome, StepSolidOutcome::LooseFaces);
    assert_eq!(counts, [8, 2, 2, 1]);
    assert_eq!(found.solids.len(), 1);
    assert!(close(found.volume_mm3, 960.0));

    // A cavity of which nothing can be read: the rest closes, and is not
    // the solid the file states.
    let mut topo = Topology::new();
    let outer = make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();
    let ball = make_sphere(&mut topo, 5.0, 16).unwrap();
    transform_solid(&mut topo, ball, &Mat4::translation(10.0, 10.0, 10.0)).unwrap();
    let hollow = boolean(&mut topo, BooleanOp::Cut, outer, ball).unwrap();
    let text = write_step(&topo, &[hollow]).unwrap();
    let mut gone = text.clone();
    for id in entities(&text, "SPHERICAL_SURFACE") {
        gone = without(&gone, id);
    }
    let found = check(&gone);
    assert_eq!(found.outcome, StepSolidOutcome::NoSolid);
    assert_eq!([found.faces, found.loose_faces], [6, 6]);
    assert!(!found.unread_faces.is_empty());

    // A sheet beside a solid, gone altogether.
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, BOX[0], BOX[1], BOX[2]).unwrap();
    let mut corners = block_faces(BOX).remove(1);
    step_shape_support::shift(&mut corners, Vec3::new(0.0, 0.0, 5.0));
    let sheet = remus_topology::builder::make_planar_face(&mut topo, &corners, 1e-7).unwrap();
    let text = loose_faces(&mut topo, &[solid], &[sheet]);
    let plane = *entities(&text, "PLANE").last().unwrap();
    let (found, counts) = lacking(&text, plane);
    assert_eq!(found.outcome, StepSolidOutcome::LooseFaces);
    assert_eq!((found.solids.len(), counts), (1, [6, 0, 0, 1]));
}

/// A thin shell of round walls encloses less than its triangles may be off,
/// and a lens thinner than they are lies between two flat ones.
#[test]
fn thin_round_solids_have_a_volume() {
    let mut topo = Topology::new();
    let outer = make_cylinder(&mut topo, 50.0, 80.0).unwrap();
    let tool = make_cylinder(&mut topo, 50.0 - 1e-3, 100.0).unwrap();
    transform_solid(&mut topo, tool, &Mat4::translation(0.0, 0.0, -10.0)).unwrap();
    let film = boolean(&mut topo, BooleanOp::Cut, outer, tool).unwrap();
    let ball = make_sphere(&mut topo, 100.0, 16).unwrap();
    let other = make_sphere(&mut topo, 100.0, 16).unwrap();
    transform_solid(&mut topo, other, &Mat4::translation(0.0, 0.0, 199.998)).unwrap();
    let lens = boolean(&mut topo, BooleanOp::Intersect, ball, other).unwrap();
    for solid in [film, lens] {
        let text = write_step(&topo, &[solid]).unwrap();
        let found = check_step_solids(text.as_bytes(), &StepCheckOptions::default());
        assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids);
        assert_eq!(found.solids[0].has_volume, Some(true));
        assert!(found.solids[0].volume_error_mm3 > 0.0);
    }
}

#[test]
fn what_is_not_supported_is_not_called_damaged() {
    let unsupported =
        |bytes: &[u8]| match check_step_solids(bytes, &StepCheckOptions::default()).outcome {
            StepSolidOutcome::Unreadable(StepUnreadable::Unsupported { reason }) => reason,
            other => panic!("{other:?}"),
        };
    assert!(unsupported(b"PK\x03\x04rest").contains("compressed"));
    let ball =
        "#10=CSG_SOLID('',#11);\n#11=SPHERE('',2.,#12);\n#12=CARTESIAN_POINT('',(0.,0.,0.));\n";
    let csg = wrapped("SHAPE_REPRESENTATION", "#10", ball);
    assert!(unsupported(csg.as_bytes()).contains("CSG_SOLID #10"));
    // Beside a whole solid too: the answer would leave it out.
    let more = ball.replace("#1", "#91");
    let both = block().replacen("ENDSEC;\nEND-ISO", &format!("{more}ENDSEC;\nEND-ISO"), 1);
    let listing = entities(&both, "ADVANCED_BREP_SHAPE_REPRESENTATION")
        .first()
        .copied()
        .unwrap_or_else(|| entities(&both, "SHAPE_REPRESENTATION")[0]);
    let both = edit(&both, listing, "(#", "(#910,#");
    assert!(unsupported(both.as_bytes()).contains("CSG_SOLID #910"));
    let limits = remus_io::ImportLimits {
        max_model_entities: 20,
        ..Default::default()
    };
    let small = StepCheckOptions::default().with_limits(limits);
    assert!(matches!(
        check_step_solids(block().as_bytes(), &small).outcome,
        StepSolidOutcome::Unreadable(StepUnreadable::LimitExceeded { .. })
    ));
    let none = wrapped(
        "SHAPE_REPRESENTATION",
        "#10",
        "#10=CARTESIAN_POINT('',(0.,0.,0.));\n",
    );
    assert_eq!(
        check(&none).outcome,
        StepSolidOutcome::Unreadable(StepUnreadable::NoFaces)
    );
    // Whole, and at odds with itself: an edge misses its own end.
    let text = include_str!("data/mambo_b1_untrimmed_nurbs.step");
    assert!(matches!(
        check(text).outcome,
        StepSolidOutcome::Unreadable(StepUnreadable::Contradictory { .. })
    ));
}

/// One face written inside out leaves every edge used once each way. Only a
/// solid that is so as a whole is turned.
#[test]
fn a_block_stated_inside_out_is_measured_the_right_way_round() {
    let text = block();
    let faces = entities(&text, "ADVANCED_FACE");
    for wrong in [&faces[..1], &faces[2..4], &faces[..]] {
        let mut text = text.clone();
        for &face in wrong {
            let statement = text
                .split(';')
                .find(|part| part.trim().starts_with(&format!("#{face}")))
                .unwrap()
                .to_string();
            let (from, to) = if statement.contains(".T.") {
                (".T.", ".F.")
            } else {
                (".F.", ".T.")
            };
            text = edit(&text, face, from, to);
        }
        let found = check(&text);
        if wrong.len() < faces.len() {
            assert_eq!(found.outcome, StepSolidOutcome::FaceSidesUndecided);
            assert_eq!((found.turned_solids, found.inverted_faces), (0, 0));
            continue;
        }
        assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids);
        assert_eq!((found.turned_solids, found.inverted_faces), (1, 6));
        assert!(close(found.volume_mm3, 960.0), "{}", found.volume_mm3);
    }
}

#[test]
fn faceted_bodies_and_faces_no_body_owns_are_read() {
    let polygons = block_faces(BOX);
    let (geometry, faces) = poly_faces(&polygons, 20);
    let shell = |kind: &str| format!("{geometry}#11={kind}('',({}));\n", list(&faces));
    let faceted = format!("{}#10=FACETED_BREP('',#11);\n", shell("CLOSED_SHELL"));
    let faceted = wrapped("FACETED_BREP_SHAPE_REPRESENTATION", "#10", &faceted);
    let found = check(&faceted);
    assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids, "{found:?}");
    assert_eq!(counts(&found), [1, 6, 0, 0]);
    assert!(close(found.volume_mm3, 960.0));

    let model = format!(
        "{}#10=FACE_BASED_SURFACE_MODEL('',(#11));\n",
        shell("CONNECTED_FACE_SET")
    );
    // A model, a shell of it alone, its faces alone, and faces listed nowhere.
    for (items, geometry) in [
        ("#10".to_string(), model),
        ("#11".to_string(), shell("OPEN_SHELL")),
        (list(&faces), geometry.clone()),
        (String::new(), geometry.clone()),
    ] {
        let found = check(&wrapped("SHAPE_REPRESENTATION", &items, &geometry));
        assert_eq!(
            found.outcome,
            StepSolidOutcome::NoSolid,
            "{items}: {found:?}"
        );
        assert_eq!(counts(&found), [0, 6, 6, 0], "{items}");
        let entities: Vec<u64> = found
            .triangles
            .iter()
            .map(|face| face.face_entity)
            .collect();
        assert_eq!(entities, faces);
    }

    // Beside a body, faces nothing lists are left out, and that is said.
    let (stray, more) = poly_faces(&block_faces([1.0, 1.0, 1.0])[..2], 500);
    let beside = format!(
        "{}#10=FACETED_BREP('',#11);\n{stray}",
        shell("CLOSED_SHELL")
    );
    let found = check(&wrapped("SHAPE_REPRESENTATION", "#10", &beside));
    assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids);
    assert_eq!(counts(&found), [1, 6, 0, 0]);
    assert_eq!(codes(&found), ["step_faces_not_listed"]);
    // Listed beside it they are loose.
    let items = format!("#10,{}", list(&more));
    let found = check(&wrapped("SHAPE_REPRESENTATION", &items, &beside));
    assert_eq!(found.outcome, StepSolidOutcome::LooseFaces);
    assert_eq!(counts(&found), [1, 8, 2, 8]);
}

#[test]
fn a_tessellated_file_is_judged_by_its_triangles() {
    let file = |triangles: &str| {
        let geometry = format!(
            "#10=COORDINATES_LIST('',4,((0.,0.,0.),(3.,0.,0.),(0.,4.,0.),(0.,0.,5.)));\n\
             #11=TRIANGULATED_FACE('',#10,0,(),$,(),({triangles}));\n\
             #12=TESSELLATED_SOLID('',(#11),$);\n"
        );
        wrapped("TESSELLATED_SHAPE_REPRESENTATION", "#12", &geometry)
    };
    let found = check(&file("(1,3,2),(1,2,4),(2,3,4),(1,4,3)"));
    assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids, "{found:?}");
    assert_eq!(counts(&found), [1, 1, 0, 0]);
    assert!(close(found.volume_mm3, 10.0));
    let found = check(&file("(1,3,2),(1,2,4),(2,3,4)"));
    assert_eq!(found.outcome, StepSolidOutcome::NoSolid, "{found:?}");
    assert_eq!(counts(&found), [0, 1, 1, 3]);
}

#[test]
fn every_placed_part_of_an_assembly_counts() {
    for text in [
        include_str!("data/step_structure/nested_assembly_ap214.step"),
        include_str!("data/step_structure/nested_assembly_ap242.step"),
        include_str!("data/step_structure/nested_assembly_inch.step"),
    ] {
        let found = check(text);
        assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids);
        assert_eq!(found.solids.len(), 5);
        assert!(found.diagnostics.is_empty(), "{:?}", found.diagnostics);
        // A plate and four pins of 108 pi.
        let expected = 6000.0 + 4.0 * 108.0 * PI;
        assert!(
            (found.volume_mm3 - expected).abs() < 1e-3,
            "{}",
            found.volume_mm3
        );
    }
}

#[test]
fn size_and_place_change_nothing() {
    for (scale, away) in [(1.0, 1e5), (0.1 / 12.0, 0.0), (10_000.0 / 12.0, 0.0)] {
        let mut topo = Topology::new();
        let [x, y, z] = BOX.map(|side| side * scale);
        let solid = make_box(&mut topo, x, y, z).unwrap();
        let bore = make_cylinder(&mut topo, 2.0 * scale, 20.0 * scale).unwrap();
        let place = Mat4::translation(6.0 * scale, 5.0 * scale, -4.0 * scale);
        transform_solid(&mut topo, bore, &place).unwrap();
        let part = boolean(&mut topo, BooleanOp::Cut, solid, bore).unwrap();
        transform_solid(&mut topo, part, &Mat4::translation(away, -away, away)).unwrap();
        let found = check(&write_step(&topo, &[part]).unwrap());
        assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids, "{scale}");
        assert_eq!(counts(&found), [1, 7, 0, 0]);
        let expected = (960.0 - 32.0 * PI) * scale.powi(3);
        assert!(
            (found.volume_mm3 - expected).abs() < expected * 1e-6,
            "{scale}"
        );
    }
}

/// Two bodies in one shell: one solid as the file has it, in two pieces.
#[test]
fn separate_bodies_stated_as_one_solid_are_two_pieces() {
    let text = include_str!("data/scoop_scoop_0.step");
    let found = check(text);
    assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids);
    assert_eq!((found.solids.len(), found.solids[0].pieces), (1, 2));
    let whole = check(&block());
    assert_eq!(whole.solids[0].pieces, 1);
    let mut topo = Topology::new();
    let outer = make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();
    let inner = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    transform_solid(&mut topo, inner, &Mat4::translation(5.0, 5.0, 5.0)).unwrap();
    let hollow = boolean(&mut topo, BooleanOp::Cut, outer, inner).unwrap();
    let found = check(&write_step(&topo, &[hollow]).unwrap());
    assert_eq!(found.solids[0].pieces, 1);
}

/// More than 20,000 triangles, each a planar face, in either way of writing
/// them.
#[test]
fn a_part_of_many_flat_facets_is_checked() {
    let (triangles, volume) = faceted_ball(72, 25.0);
    assert!(triangles.len() > 20_000);
    let (geometry, faces) = poly_faces(&triangles, 20);
    let geometry = format!(
        "{geometry}#11=CLOSED_SHELL('',({}));\n#10=FACETED_BREP('',#11);\n",
        list(&faces)
    );
    let poly = wrapped("FACETED_BREP_SHAPE_REPRESENTATION", "#10", &geometry);
    let mut topo = Topology::new();
    let solid = facet_solid(&mut topo, &triangles);
    let exact = write_step(&topo, &[solid]).unwrap();
    for text in [&poly, &exact] {
        let found = check(text);
        assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids);
        assert_eq!(counts(&found), [1, triangles.len(), 0, 0]);
        assert_eq!(found.triangles.len(), triangles.len());
        assert!((found.volume_mm3 - volume).abs() < volume * 1e-9);
    }
}

/// A ball written as a surface model: no solid, though it closes.
#[test]
fn a_surface_model_that_closes_is_still_no_solid() {
    let mut topo = Topology::new();
    let ball = make_sphere(&mut topo, 2.0, 16).unwrap();
    let faces = solid_faces(&topo, ball).unwrap();
    assert!(
        faces
            .iter()
            .all(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Sphere(_)))
    );
    let sheet = remus_operations::sew::make_sheet_body(&mut topo, &faces).unwrap();
    let found = check(&write_step_bodies(&topo, &[], &[sheet]).unwrap());
    assert_eq!(found.outcome, StepSolidOutcome::NoSolid);
    assert_eq!(counts(&found), [0, 2, 2, 0]);
}

/// A tetrahedron of a few millimetres, whole or as flat as paper, anywhere:
/// what the coordinates can no longer tell is said to be so.
#[test]
fn small_parts_far_out_keep_their_volume() {
    let solid = |size: f64, height: f64, away: f64| {
        let at = |x: f64, y: f64, z: f64| {
            format!(
                "({:?},{:?},{:?})",
                x * size + away,
                y * size + away,
                z * size + away
            )
        };
        let geometry = format!(
            "#10=COORDINATES_LIST('',4,({},{},{},{}));\n\
             #11=TRIANGULATED_FACE('',#10,0,(),$,(),((1,3,2),(1,2,4),(2,3,4),(1,4,3)));\n\
             #12=TESSELLATED_SOLID('',(#11),$);\n",
            at(0.0, 0.0, 0.0),
            at(3.0, 0.0, 0.0),
            at(0.0, 4.0, 0.0),
            at(1.0, 1.0, height)
        );
        check(&wrapped(
            "TESSELLATED_SHAPE_REPRESENTATION",
            "#12",
            &geometry,
        ))
    };
    for away in [0.0, 1e6, 1e9] {
        for size in [1.0, 0.3] {
            let found = solid(size, 5.0, away);
            assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids, "{away}");
            let off = (found.volume_mm3 - 10.0 * size.powi(3)).abs();
            assert!(off <= found.volume_error_mm3 + 1e-12, "{away}: {off:e}");
            assert!(found.volume_error_mm3 < 1e-13 + 2e-14 * away, "{found:?}");
        }
    }
    let one = solid(1.0, 5.0, 1e15);
    assert_ne!(one.outcome, StepSolidOutcome::SolidWithoutVolume);
    let smaller = solid(0.5, 5.0, 1e15);
    assert_eq!(smaller.outcome, StepSolidOutcome::SolidVolumeUndecided);
    assert_eq!(smaller.solids[0].has_volume, None);
    for (away, expected) in [
        (0.0, StepSolidOutcome::SolidWithoutVolume),
        (1e9, StepSolidOutcome::SolidVolumeUndecided),
    ] {
        assert_eq!(solid(1.0, 0.0, away).outcome, expected, "{away}");
    }
}

/// The triangles of a tetrahedron of 10 cubic millimetres, outward.
const TETRAHEDRON: [[usize; 3]; 4] = [[1, 3, 2], [1, 2, 4], [2, 3, 4], [1, 4, 3]];

/// A tetrahedron out of these triangles, a face each, in every way a file can
/// state it: tessellated, of polygons, and of polygons as shells of a solid
/// of exact faces.
fn of_triangles(triangles: &[[usize; 3]]) -> [String; 3] {
    let corners = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(3.0, 0.0, 0.0),
        Point3::new(0.0, 4.0, 0.0),
        Point3::new(0.0, 0.0, 5.0),
    ];
    let mut geometry =
        "#10=COORDINATES_LIST('',4,((0.,0.,0.),(3.,0.,0.),(0.,4.,0.),(0.,0.,5.)));\n".to_string();
    let mut faces = Vec::new();
    for (face, [a, b, c]) in (20_u64..).zip(triangles) {
        writeln!(
            geometry,
            "#{face}=TRIANGULATED_FACE('',#10,0,(),$,(),(({a},{b},{c})));"
        )
        .unwrap();
        faces.push(face);
    }
    writeln!(geometry, "#11=TESSELLATED_SOLID('',({}),$);", list(&faces)).unwrap();
    let tessellated = wrapped("TESSELLATED_SHAPE_REPRESENTATION", "#11", &geometry);
    let polygons: Vec<Vec<Point3>> = triangles
        .iter()
        .map(|at| at.map(|at| corners[at - 1]).to_vec())
        .collect();
    let (geometry, faces) = poly_faces(&polygons, 20);
    let solid = |kind: &str| {
        let geometry = format!(
            "{geometry}#10=CLOSED_SHELL('',({}));\n#11={kind}('',#10);\n",
            list(&faces)
        );
        wrapped("SHAPE_REPRESENTATION", "#11", &geometry)
    };
    [
        tessellated,
        solid("FACETED_BREP"),
        solid("MANIFOLD_SOLID_BREP"),
    ]
}

#[test]
fn faces_inside_out_are_counted_however_they_are_stated() {
    let turned = |which: &[usize]| {
        let mut triangles = TETRAHEDRON;
        for &at in which {
            triangles[at].swap(1, 2);
        }
        triangles
    };
    for which in [&[][..], &[0], &[2], &[0, 1], &[1, 2, 3], &[0, 1, 2, 3]] {
        for text in of_triangles(&turned(which)) {
            let found = check(&text);
            if !which.is_empty() && which.len() < TETRAHEDRON.len() {
                assert_eq!(
                    found.outcome,
                    StepSolidOutcome::FaceSidesUndecided,
                    "{which:?}"
                );
                assert_eq!(found.inverted_faces, 0, "{which:?}");
                continue;
            }
            assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids, "{found:?}");
            assert_eq!(found.inverted_faces, which.len(), "{which:?}");
            assert!(close(found.volume_mm3, 10.0), "{which:?}");
            // The triangles handed out look outward.
            let middle = Point3::new(0.5, 0.5, 0.5);
            for face in &found.triangles {
                let [a, b, c] =
                    [0, 1, 2].map(|at| face.mesh.positions[face.mesh.indices[at] as usize]);
                assert!((b - a).cross(c - a).dot(a - middle) > 0.0, "{which:?}");
            }
        }
    }
}

/// A shell that lacks a face and has every other twice uses each edge an even
/// number of times.
#[test]
fn faces_stated_twice_close_nothing() {
    for text in of_triangles(&TETRAHEDRON) {
        assert_eq!(check(&text).outcome, StepSolidOutcome::ClosedSolids);
    }
    let twice = |faces: &[[usize; 3]]| [faces, faces].concat();
    let mut back = TETRAHEDRON;
    for triangle in &mut back {
        triangle.swap(1, 2);
    }
    for triangles in [
        twice(&TETRAHEDRON[..3]),
        twice(&TETRAHEDRON[1..]),
        twice(&TETRAHEDRON),
        twice(&back[..3]),
        [&TETRAHEDRON[..3], &back[..3], &TETRAHEDRON[..3]].concat(),
    ] {
        let [tessellated, exact @ ..] = of_triangles(&triangles);
        let found = check(&tessellated);
        assert_eq!(found.outcome, StepSolidOutcome::NoSolid, "{found:?}");
        assert_eq!(counts(&found)[..3], [0, triangles.len(), triangles.len()]);
        // Exact faces may not even be built with more than two to an edge.
        for text in exact {
            let found = check(&text);
            assert!(
                matches!(
                    found.outcome,
                    StepSolidOutcome::Unreadable(StepUnreadable::Contradictory { .. })
                ),
                "{found:?}"
            );
        }
    }
}

/// Two tetrahedra that meet along an edge use it four times, and are solid.
#[test]
fn bodies_that_meet_along_an_edge_stay_solid() {
    let mut triangles = TETRAHEDRON.to_vec();
    // The other one half a turn about the edge from the first corner to the
    // last, which are its own too.
    for triangle in TETRAHEDRON {
        triangles.push(triangle.map(|at| if at == 2 || at == 3 { at + 3 } else { at }));
    }
    for inward in [0, 4, 8] {
        let mut triangles = triangles.clone();
        for triangle in &mut triangles[..inward] {
            triangle.swap(1, 2);
        }
        let corners = "(0.,0.,0.),(3.,0.,0.),(0.,4.,0.),(0.,0.,5.),(-3.,0.,0.),(0.,-4.,0.)";
        let list: Vec<String> = triangles
            .iter()
            .map(|[a, b, c]| format!("({a},{b},{c})"))
            .collect();
        let geometry = format!(
            "#10=COORDINATES_LIST('',6,({corners}));\n\
             #11=TRIANGULATED_FACE('',#10,0,(),$,(),({}));\n\
             #12=TESSELLATED_SOLID('',(#11),$);\n",
            list.join(",")
        );
        let found = check(&wrapped(
            "TESSELLATED_SHAPE_REPRESENTATION",
            "#12",
            &geometry,
        ));
        if inward == 4 {
            assert_eq!(
                found.outcome,
                StepSolidOutcome::FaceSidesUndecided,
                "{found:?}"
            );
            continue;
        }
        assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids, "{found:?}");
        assert_eq!(found.inverted_faces, usize::from(inward > 0));
        assert!(close(found.volume_mm3, 20.0));
    }
}

/// A hole wound as its outline is says nothing of the faces round it.
#[test]
fn a_hole_wound_the_wrong_way_opens_nothing() {
    let found = check(include_str!("data/lipfuse_3x3_lip.step"));
    assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids);
    assert_eq!((found.solids.len(), found.inverted_faces), (1, 0));
}

/// Solids `count` times over one tetrahedron of a sixth of a cubic
/// millimetre, after one cube of each of `cubes`.
fn tetrahedra(count: u64, cubes: &[f64]) -> String {
    let at = |x, y, z| Point3::new(x, y, z);
    let [a, b, c, d] = [
        at(0.0, 0.0, 0.0),
        at(1.0, 0.0, 0.0),
        at(0.0, 1.0, 0.0),
        at(0.0, 0.0, 1.0),
    ];
    let small = [[a, c, b], [a, b, d], [b, c, d], [a, d, c]].map(|face| face.to_vec());
    let mut text = String::new();
    let mut roots = Vec::new();
    for (index, side) in (0..).zip(cubes) {
        let (faces, ids) = poly_faces(&block_faces([*side; 3]), 1000 * (index + 2));
        let id = 10 + 2 * index;
        writeln!(
            text,
            "{faces}#{id}=CLOSED_SHELL('',({}));\n#{}=FACETED_BREP('',#{id});",
            list(&ids),
            id + 1
        )
        .unwrap();
        roots.push(id + 1);
    }
    let (faces, ids) = poly_faces(&small, 1000);
    writeln!(text, "{faces}#9=CLOSED_SHELL('',({}));", list(&ids)).unwrap();
    for id in 100_000..100_000 + count {
        writeln!(text, "#{id}=FACETED_BREP('',#9);").unwrap();
        roots.push(id);
    }
    wrapped("FACETED_BREP_SHAPE_REPRESENTATION", &list(&roots), &text)
}

/// The sum over the solids of a file loses something with every one of them,
/// most where small ones follow a large one.
#[test]
fn the_error_holds_a_sum_over_many_solids() {
    let options = StepCheckOptions::default().with_triangles(false);
    for (cubes, volume, within) in [
        (&[][..], 500.0, 1e-11),
        (&[1e5][..], 1e15 + 500.0, 40.0),
        (&[1e-2, 1e5, 10.0][..], 1e15 + 1500.0 + 1e-6, 40.0),
    ] {
        let found = check_step_solids(tetrahedra(3000, cubes).as_bytes(), &options);
        assert_eq!(found.outcome, StepSolidOutcome::ClosedSolids);
        assert_eq!(found.solids.len(), 3000 + cubes.len());
        let (sum, error) = (found.volume_mm3, found.volume_error_mm3);
        assert!((sum - volume).abs() <= error, "{sum} {error} {volume}");
        assert!((sum - volume).abs() <= 2.0 * f64::EPSILON * volume, "{sum}");
        assert!(error <= within, "{error}");
    }
    let one = check_step_solids(tetrahedra(1, &[]).as_bytes(), &options);
    let same = |a: f64, b: f64| assert_eq!(a.to_bits(), b.to_bits());
    same(one.volume_mm3, one.solids[0].volume_mm3);
    same(one.volume_error_mm3, one.solids[0].volume_error_mm3);
}
