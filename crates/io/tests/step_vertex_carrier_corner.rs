//! #2027: a vertex point written a few micrometres off the corner where its
//! edges' carriers meet (NIST FTC 11 and STC 07 write vertices 2.5e-3 mm
//! and 8e-4 mm off curves that meet exactly, in contexts declaring
//! 5e-3 mm) is placed on that corner and the move disclosed, when the move
//! lies within the declared uncertainty; otherwise the edge still refuses.
//!
//! The NIST files are not committed. The fixture is the committed reference
//! cylinder (radius 8, height 16) with its top vertex moved off both its rim
//! circle and its seam line, and its context's uncertainty raised.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::fmt::Write;

use remus_io::step::{self, StepImportDiagnostic, read_step_with_report};
use remus_math::diagnostic::ToDiagnostic;
use remus_operations::measure::solid_volume;
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::{solid_faces, solid_vertices};
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

const CYLINDER: &str = include_str!("data/reference_cylinder_r8_h16.step");
const STORED: &str = "#23 = CARTESIAN_POINT('',(8.,-1.959434878636E-15,8.));";
const UNCERTAINTY: &str = "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07)";

/// The cylinder with its top vertex at `(8.0015, 0.001, 8.002)`, 2.69e-3 mm
/// off the rim circle and the seam line, in a context declaring
/// `uncertainty` millimetres.
fn displaced(uncertainty: &str) -> String {
    assert!(CYLINDER.contains(STORED) && CYLINDER.contains(UNCERTAINTY));
    CYLINDER
        .replace(STORED, "#23 = CARTESIAN_POINT('',(8.0015,0.001,8.002));")
        .replace(
            UNCERTAINTY,
            &format!("UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({uncertainty})"),
        )
}

const MOVED: f64 = 2.692_582_403_567_252e-3;

fn assert_exact_cylinder(topo: &Topology, solid: SolidId) {
    let volume = solid_volume(topo, solid, 0.01).unwrap();
    let expected = std::f64::consts::PI * 64.0 * 16.0;
    assert!(
        (volume - expected).abs() < 1e-9 * expected,
        "{volume} vs {expected}"
    );
    assert!(validate_solid(topo, solid).unwrap().is_valid());
    let mesh = tessellate_solid(topo, solid, 0.01).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0);
    assert_eq!(non_manifold_edge_count(&mesh), 0);
    let mut planes = 0;
    let mut cylinders = 0;
    for face in solid_faces(topo, solid).unwrap() {
        match topo.face(face).unwrap().surface() {
            FaceSurface::Plane { .. } => planes += 1,
            FaceSurface::Cylinder(_) => cylinders += 1,
            other => panic!("unexpected carrier {other:?}"),
        }
    }
    assert_eq!((planes, cylinders), (2, 1));
    // The moved vertex lands on the corner of its rim and seam.
    let on_corner = solid_vertices(topo, solid)
        .unwrap()
        .into_iter()
        .any(|vertex| {
            let point = topo.vertex(vertex).unwrap().point();
            (point.x() - 8.0).abs() < 1e-9
                && point.y().abs() < 1e-9
                && (point.z() - 8.0).abs() < 1e-9
        });
    assert!(on_corner, "no vertex at the rim and seam corner");
    // B302: a placed vertex raises no stored tolerance, so the exact arena
    // document and STL still export.
    remus_io::arena_io::serialize_solid(topo, solid).unwrap();
    remus_io::stl::writer::write_stl(
        topo,
        &[solid],
        0.1,
        remus_io::stl::writer::StlFormat::Binary,
    )
    .unwrap();
}

#[test]
fn a_vertex_off_its_carriers_within_the_declared_uncertainty_moves_onto_their_corner() {
    let text = displaced("5.E-03");
    let mut topo = Topology::new();
    let result = read_step_with_report(&text, &mut topo).unwrap();
    assert_eq!(result.solids().len(), 1);
    assert_exact_cylinder(&topo, result.solids()[0]);

    let [diagnostic] = result.diagnostics() else {
        panic!("expected one diagnostic, got {:?}", result.diagnostics());
    };
    let StepImportDiagnostic::VertexMovedToCarrierCorner {
        vertex_point_entity,
        moved_mm,
        stored_residual_mm,
        carrier_residual_mm,
        declared_uncertainty_mm,
        ..
    } = diagnostic
    else {
        panic!("unexpected diagnostic {diagnostic:?}");
    };
    assert_eq!(*vertex_point_entity, 22);
    assert!((moved_mm - MOVED).abs() < 1e-9, "{moved_mm}");
    assert!(*stored_residual_mm > 1e-4 && *stored_residual_mm <= *moved_mm + 1e-12);
    assert!(*carrier_residual_mm < 1e-9, "{carrier_residual_mm}");
    assert!((declared_uncertainty_mm - 5e-3).abs() < 1e-15);
    assert_eq!(
        diagnostic.diagnostic().code(),
        "step_vertex_moved_to_carrier_corner"
    );

    // The structure reader builds through the same path.
    let mut topo = Topology::new();
    let structure = step::read_step_structure(&text, &mut topo).unwrap();
    assert_eq!(structure.solids.len(), 1);
    assert_exact_cylinder(&topo, structure.solids[0]);
}

/// The same vertex missing its corner by `scale` of the offset above. A miss
/// under the 1e-4 mm an edge on a B-spline may absorb was left alone by the
/// placement and refused by the seam's `PCURVE`, which absorbs 1e-7 mm: the
/// file was read when it was wrong by 1e-3 mm and refused when by 1e-5 mm.
#[test]
fn a_vertex_off_its_carriers_by_less_than_an_edge_may_absorb_moves_too() {
    for scale in [1e-1, 1e-2, 1e-3, 1e-4] {
        let stored = format!(
            "#23 = CARTESIAN_POINT('',({:.12},{:.12},{:.12}));",
            0.0015_f64.mul_add(scale, 8.0),
            0.001 * scale,
            0.002_f64.mul_add(scale, 8.0)
        );
        let text = CYLINDER.replace(STORED, &stored).replace(
            UNCERTAINTY,
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(5.E-03)",
        );
        let mut topo = Topology::new();
        let result = read_step_with_report(&text, &mut topo)
            .unwrap_or_else(|error| panic!("off by {:e}: {error}", MOVED * scale));
        assert_exact_cylinder(&topo, result.solids()[0]);
        let [StepImportDiagnostic::VertexMovedToCarrierCorner { moved_mm, .. }] =
            result.diagnostics()
        else {
            panic!("expected one move, got {:?}", result.diagnostics());
        };
        assert!((moved_mm - MOVED * scale).abs() < 1e-9, "{moved_mm}");

        // Past what the file declares, the seam still refuses.
        let mut topo = Topology::new();
        let strict = CYLINDER.replace(STORED, &stored);
        assert!(read_step_with_report(&strict, &mut topo).is_err());
    }
}

/// `count` `EDGE_CURVE`s no face uses, from the moved vertex `#22` to the
/// bottom vertex `#56`, each on its own line along y.
fn with_unreferenced_edges(text: &str, count: u64) -> String {
    let mut extra = String::from(
        "#9000 = CARTESIAN_POINT('',(0.,0.,0.));\n\
         #9001 = DIRECTION('',(0.,1.,0.));\n\
         #9002 = VECTOR('',#9001,1.);\n",
    );
    for index in 0..count {
        let line = 10_000 + 2 * index;
        let edge = line + 1;
        writeln!(
            extra,
            "#{line} = LINE('',#9000,#9002);\n#{edge} = EDGE_CURVE('',#22,#56,#{line},.T.);"
        )
        .unwrap();
    }
    let with = text.replacen("ENDSEC;\nEND-ISO", &format!("{extra}ENDSEC;\nEND-ISO"), 1);
    assert_ne!(with, text);
    with
}

/// Review of #2231: only the solid's own edges vote on its corners. An
/// `EDGE_CURVE` no face uses that names the moved vertex (on a line the
/// corner is nowhere near) neither blocks the placement nor costs work per
/// edge at that vertex, however many there are.
#[test]
fn edges_outside_the_solid_do_not_vote_on_its_corners() {
    for count in [1, 20_000] {
        let text = with_unreferenced_edges(&displaced("5.E-03"), count);
        let start = std::time::Instant::now();
        let mut topo = Topology::new();
        let result = read_step_with_report(&text, &mut topo).unwrap();
        let elapsed = start.elapsed();
        assert_eq!(result.solids().len(), 1);
        assert_exact_cylinder(&topo, result.solids()[0]);
        let [
            StepImportDiagnostic::VertexMovedToCarrierCorner {
                vertex_point_entity: 22,
                moved_mm,
                ..
            },
        ] = result.diagnostics()
        else {
            panic!("{count}: {:?}", result.diagnostics());
        };
        assert!((moved_mm - MOVED).abs() < 1e-9, "{moved_mm}");
        assert!(
            elapsed < std::time::Duration::from_secs(10),
            "{count} unreferenced edges took {elapsed:?}"
        );
    }
}

/// Review of #2231: a reference inside a string is no reference. The shell
/// is named `'#9003'`, and `#9003` is an `EDGE_CURVE` no face uses, from the
/// moved vertex along a line the corner is nowhere near: it does not vote.
#[test]
fn a_name_that_looks_like_a_reference_does_not_vote() {
    let text = displaced("5.E-03").replacen(
        "#16 = CLOSED_SHELL('',",
        "#16 = CLOSED_SHELL('it''s #9003',",
        1,
    );
    assert!(text.contains("CLOSED_SHELL('it''s #9003'"));
    let text = text.replacen(
        "ENDSEC;\nEND-ISO",
        "#9000 = CARTESIAN_POINT('',(0.,0.,0.));\n\
         #9001 = DIRECTION('',(0.,1.,0.));\n\
         #9002 = VECTOR('',#9001,1.);\n\
         #9004 = LINE('',#9000,#9002);\n\
         #9003 = EDGE_CURVE('',#22,#56,#9004,.T.);\n\
         ENDSEC;\nEND-ISO",
        1,
    );
    let mut topo = Topology::new();
    let result = read_step_with_report(&text, &mut topo).unwrap();
    assert_eq!(result.solids().len(), 1);
    assert_exact_cylinder(&topo, result.solids()[0]);
    let [
        StepImportDiagnostic::VertexMovedToCarrierCorner {
            vertex_point_entity: 22,
            moved_mm,
            ..
        },
    ] = result.diagnostics()
    else {
        panic!("{:?}", result.diagnostics());
    };
    assert!((moved_mm - MOVED).abs() < 1e-9, "{moved_mm}");
}

/// Review of #2231: the builder reads a `FACE_SURFACE` as it reads an
/// `ADVANCED_FACE`, so its edges vote on the corner too.
#[test]
fn a_face_surface_face_votes_like_an_advanced_face() {
    let text = displaced("5.E-03").replacen("#17 = ADVANCED_FACE(", "#17 = FACE_SURFACE(", 1);
    assert!(text.contains("#17 = FACE_SURFACE("));
    let mut topo = Topology::new();
    let result = read_step_with_report(&text, &mut topo).unwrap();
    assert_eq!(result.solids().len(), 1);
    assert_exact_cylinder(&topo, result.solids()[0]);
    let [
        StepImportDiagnostic::VertexMovedToCarrierCorner {
            vertex_point_entity: 22,
            moved_mm,
            ..
        },
    ] = result.diagnostics()
    else {
        panic!("{:?}", result.diagnostics());
    };
    assert!((moved_mm - MOVED).abs() < 1e-9, "{moved_mm}");
}

#[test]
fn a_vertex_off_its_carriers_beyond_the_declared_uncertainty_still_refuses() {
    // A 1e-3 mm uncertainty does not cover a 2.69e-3 mm move.
    let text = displaced("1.E-03");
    let mut topo = Topology::new();
    let existing = remus_operations::primitives::make_box(&mut topo, 1.0, 2.0, 3.0).unwrap();
    let solids_before = topo.num_solids();
    let error = step::read_step(&text, &mut topo).unwrap_err().to_string();
    assert!(error.contains("misses its carrier"), "{error}");
    assert_eq!(topo.num_solids(), solids_before);
    assert!(topo.solid(existing).is_ok());
}

#[test]
fn a_clean_file_reports_no_vertex_moves() {
    let mut topo = Topology::new();
    let result = read_step_with_report(CYLINDER, &mut topo).unwrap();
    assert!(
        result.diagnostics().is_empty(),
        "{:?}",
        result.diagnostics()
    );
    assert_exact_cylinder(&topo, result.solids()[0]);
}
