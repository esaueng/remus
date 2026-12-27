//! What a STEP import leaves out, it says.
//!
//! The flat readers build every solid once, where it is defined, so an
//! assembly comes back with its parts on top of each other and a repeated
//! part once. And no solid reader builds a `FACETED_BREP` or, unless asked
//! for sheets, a `SHELL_BASED_SURFACE_MODEL`, so a file mixing them with
//! exact solids came back short of bodies. Both used to import without a
//! word.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_io::step::{
    StepImportDiagnostic, read_step_bodies, read_step_structure, read_step_with_report, write_step,
    write_step_assembly, write_step_bodies,
};
use remus_math::diagnostic::ToDiagnostic;
use remus_math::mat::Mat4;
use remus_operations::assembly::Assembly;
use remus_operations::primitives::make_box;
use remus_operations::sew::make_sheet_body;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;

const NESTED: [&str; 3] = [
    include_str!("data/step_structure/nested_assembly_ap214.step"),
    include_str!("data/step_structure/nested_assembly_ap242.step"),
    include_str!("data/step_structure/nested_assembly_inch.step"),
];

fn flat(text: &str) -> (usize, Vec<StepImportDiagnostic>) {
    let mut topo = Topology::new();
    let read = read_step_with_report(text, &mut topo).unwrap();
    (read.solids().len(), read.diagnostics().to_vec())
}

fn structured(text: &str) -> (usize, Vec<StepImportDiagnostic>) {
    let mut topo = Topology::new();
    let read = read_step_structure(text, &mut topo).unwrap();
    (read.solids.len(), read.diagnostics)
}

fn not_placed(
    solid_count: usize,
    occurrence_count: usize,
    moved_occurrence_count: usize,
    repeated_solid_count: usize,
) -> StepImportDiagnostic {
    StepImportDiagnostic::OccurrencesNotPlaced {
        solid_count,
        occurrence_count,
        moved_occurrence_count,
        repeated_solid_count,
    }
}

/// A plate, and a pair of pins placed twice: five solids from two
/// definitions, every one but the plate moved.
#[test]
fn a_flat_import_of_an_assembly_says_what_it_did_not_place() {
    for text in NESTED {
        let (solids, diagnostics) = flat(text);
        assert_eq!(solids, 2);
        assert_eq!(diagnostics, [not_placed(2, 5, 4, 1)]);
        assert_eq!(
            diagnostics[0].diagnostic().code(),
            "step_occurrences_not_placed"
        );
        assert_eq!(diagnostics[0].edge_curve_entity(), 0);
        let mut topo = Topology::new();
        let bodies = read_step_bodies(text, &mut topo).unwrap();
        assert_eq!(bodies.diagnostics(), diagnostics);

        assert_eq!(structured(text), (5, vec![]));
    }
}

#[test]
fn an_assembly_that_moves_and_repeats_nothing_is_whole_when_read_flat() {
    let assemble = |second: Option<Mat4>, shared: bool| {
        let mut topo = Topology::new();
        let a = make_box(&mut topo, 1.0, 2.0, 3.0).unwrap();
        let b = if shared {
            a
        } else {
            make_box(&mut topo, 4.0, 5.0, 6.0).unwrap()
        };
        let mut assembly = Assembly::new("pair");
        assembly.add_root_component("a", a, Mat4::identity());
        if let Some(transform) = second {
            assembly.add_root_component("b", b, transform);
        }
        write_step_assembly(&topo, &assembly).unwrap()
    };
    assert_eq!(flat(&assemble(None, false)), (1, vec![]));
    assert_eq!(flat(&assemble(Some(Mat4::identity()), false)), (2, vec![]));
    // Moved, repeated, and both.
    let aside = Mat4::translation(10.0, 0.0, 0.0);
    assert_eq!(
        flat(&assemble(Some(aside), false)),
        (2, vec![not_placed(2, 2, 1, 0)])
    );
    assert_eq!(
        flat(&assemble(Some(Mat4::identity()), true)),
        (1, vec![not_placed(1, 2, 0, 1)])
    );
    assert_eq!(
        flat(&assemble(Some(aside), true)),
        (1, vec![not_placed(1, 2, 1, 1)])
    );
}

fn not_read(body_type: &'static str, body_count: usize, text: &str) -> StepImportDiagnostic {
    let body_entity = text
        .lines()
        .filter(|line| line.contains(&format!("{body_type}(")))
        .map(|line| {
            let id = line.split('=').next().unwrap().trim();
            id.strip_prefix('#').unwrap().parse().unwrap()
        })
        .min()
        .unwrap();
    StepImportDiagnostic::BodiesNotRead {
        body_type,
        body_entity,
        body_count,
    }
}

#[test]
fn a_solid_import_names_the_surface_models_beside_its_solids() {
    const KIND: &str = "SHELL_BASED_SURFACE_MODEL";

    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 1.0, 2.0, 3.0).unwrap();
    let other = make_box(&mut topo, 4.0, 5.0, 6.0).unwrap();
    let faces = solid_faces(&topo, other).unwrap();
    let sheets: Vec<_> = [faces[0], faces[1]]
        .into_iter()
        .map(|face| make_sheet_body(&mut topo, &[face]).unwrap())
        .collect();
    let mixed = write_step_bodies(&topo, &[solid], &sheets).unwrap();
    let count = mixed.matches(&format!("{KIND}(")).count();
    let expected = not_read(KIND, count, &mixed);
    assert_eq!(expected.diagnostic().code(), "step_bodies_not_read");
    assert_eq!(flat(&mixed), (1, vec![expected.clone()]));
    assert_eq!(structured(&mixed), (1, vec![expected]));

    // Sheets alone: no solid, and a word about why.
    let alone = write_step_bodies(&topo, &[], &sheets).unwrap();
    let count = alone.matches(&format!("{KIND}(")).count();
    let expected = not_read(KIND, count, &alone);
    assert_eq!(flat(&alone), (0, vec![expected.clone()]));
    assert_eq!(structured(&alone), (0, vec![expected]));

    // An import that reads sheets leaves nothing out.
    let mut read = Topology::new();
    let bodies = read_step_bodies(&mixed, &mut read).unwrap();
    assert_eq!((bodies.solids().len(), bodies.sheets().len()), (1, 2));
    assert_eq!(bodies.diagnostics(), []);
}

#[test]
fn a_faceted_body_beside_an_exact_one_is_named() {
    let mut topo = Topology::new();
    let solids = [
        make_box(&mut topo, 1.0, 2.0, 3.0).unwrap(),
        make_box(&mut topo, 4.0, 5.0, 6.0).unwrap(),
    ];
    let exact = write_step(&topo, &solids).unwrap();
    assert_eq!(flat(&exact), (2, vec![]));

    let mixed = exact.replacen("MANIFOLD_SOLID_BREP(", "FACETED_BREP(", 1);
    let expected = not_read("FACETED_BREP", 1, &mixed);
    assert_eq!(flat(&mixed), (1, vec![expected.clone()]));
    assert_eq!(structured(&mixed), (1, vec![expected.clone()]));
    let mut read = Topology::new();
    let bodies = read_step_bodies(&mixed, &mut read).unwrap();
    assert_eq!(bodies.diagnostics(), [expected]);

    let faceted = exact.replace("MANIFOLD_SOLID_BREP(", "FACETED_BREP(");
    let expected = not_read("FACETED_BREP", 2, &faceted);
    assert_eq!(flat(&faceted), (0, vec![expected.clone()]));
    assert_eq!(structured(&faceted), (0, vec![expected]));
}
