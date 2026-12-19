//! Editable STEP imports normalize NURBS faces and edges that are
//! elementary carriers (imported feature editing, Layer 1): the cavity
//! fixtures' fourteen degree-(1, 3) NURBS planes and the SolidWorks rational
//! half cylinder come back as planes and a cylinder, with their volume and
//! validation; files with only exact carriers come back exactly as a plain
//! import reads them; a viewing import (`normalize: false`) is the plain
//! structure import.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::fmt::Write as _;

use remus_io::ImportLimits;
use remus_io::step::{
    StepEditOptions, StepImportDiagnostic, read_step_structure_for_editing,
    read_step_structure_with_limits,
};
use remus_operations::measure::solid_volume;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::solid::SolidId;

fn fixture(name: &str) -> String {
    let path = format!("{}/tests/data/{name}", env!("CARGO_MANIFEST_DIR"));
    std::fs::read_to_string(path).unwrap()
}

struct Import {
    topo: Topology,
    solids: Vec<SolidId>,
    diagnostics: Vec<StepImportDiagnostic>,
}

fn import(name: &str, normalize: bool) -> Import {
    let mut topo = Topology::new();
    let result = read_step_structure_for_editing(
        &fixture(name),
        &mut topo,
        ImportLimits::default(),
        StepEditOptions { normalize },
    )
    .unwrap();
    Import {
        topo,
        solids: result.solids,
        diagnostics: result.diagnostics,
    }
}

fn surface_kinds(topo: &Topology, solid: SolidId) -> Vec<&'static str> {
    solid_faces(topo, solid)
        .unwrap()
        .iter()
        .map(|&face| topo.face(face).unwrap().surface().type_tag())
        .collect()
}

/// Every face's surface and orientation and every edge's curve and trim.
fn geometry(topo: &Topology, solid: SolidId) -> String {
    let mut out = String::new();
    for face in solid_faces(topo, solid).unwrap() {
        let data = topo.face(face).unwrap();
        writeln!(out, "{:?} {}", data.surface(), data.is_reversed()).unwrap();
    }
    for edge in solid_edges(topo, solid).unwrap() {
        let data = topo.edge(edge).unwrap();
        writeln!(out, "{:?} {:?}", data.curve(), data.trim()).unwrap();
    }
    out
}

fn normalized(diagnostics: &[StepImportDiagnostic]) -> Vec<(usize, usize, usize, f64, f64)> {
    diagnostics
        .iter()
        .filter_map(|diagnostic| match diagnostic {
            StepImportDiagnostic::ElementaryNormalized {
                solid_index,
                faces,
                sampled_faces,
                max_deviation_mm,
                tolerance_mm,
                ..
            } => Some((
                *solid_index,
                *faces,
                *sampled_faces,
                *max_deviation_mm,
                *tolerance_mm,
            )),
            _ => None,
        })
        .collect()
}

fn refusals(diagnostics: &[StepImportDiagnostic]) -> Vec<String> {
    diagnostics
        .iter()
        .filter_map(|diagnostic| match diagnostic {
            StepImportDiagnostic::ElementaryNormalizationRefused { reason, .. } => {
                Some(reason.clone())
            }
            _ => None,
        })
        .collect()
}

/// The editable import against the viewing one: same solids, the same
/// volume to `relative`, no more validation issues, and every face listed
/// in `expect` rewritten as that carrier.
fn assert_normalizes(name: &str, expect_faces: usize, carrier: &str, relative: f64) {
    let plain = import(name, false);
    let edit = import(name, true);
    assert_eq!(plain.solids.len(), edit.solids.len(), "{name}");
    assert!(
        refusals(&edit.diagnostics).is_empty(),
        "{name}: {:?}",
        refusals(&edit.diagnostics)
    );

    let mut faces = 0;
    for (index, (&before, &after)) in plain.solids.iter().zip(&edit.solids).enumerate() {
        let kinds_before = surface_kinds(&plain.topo, before);
        let kinds_after = surface_kinds(&edit.topo, after);
        let nurbs = |kinds: &[&str]| kinds.iter().filter(|kind| **kind == "nurbs").count();
        faces += nurbs(&kinds_before) - nurbs(&kinds_after);
        assert!(
            kinds_after.iter().filter(|kind| **kind == carrier).count()
                >= nurbs(&kinds_before) - nurbs(&kinds_after),
            "{name}/{index}: {kinds_after:?}"
        );

        let v0 = solid_volume(&plain.topo, before, 0.01).unwrap();
        let v1 = solid_volume(&edit.topo, after, 0.01).unwrap();
        assert!(
            (v1 - v0).abs() <= relative * v0.abs(),
            "{name}/{index}: {v0} -> {v1}"
        );

        let r0 = validate_solid(&plain.topo, before).unwrap();
        let r1 = validate_solid(&edit.topo, after).unwrap();
        assert!(
            r1.issues.len() <= r0.issues.len() && (r1.is_valid() || !r0.is_valid()),
            "{name}/{index}: {:?} -> {:?}",
            r0.issues,
            r1.issues
        );
    }
    assert_eq!(faces, expect_faces, "{name}");
    let reported: usize = normalized(&edit.diagnostics).iter().map(|d| d.1).sum();
    assert_eq!(reported, expect_faces, "{name}: {:?}", edit.diagnostics);
    for (_, _, sampled, deviation, tolerance) in normalized(&edit.diagnostics) {
        assert!(deviation <= tolerance, "{name}: {deviation} > {tolerance}");
        if carrier == "plane" {
            assert_eq!(
                sampled, 0,
                "{name}: planes are bounded by their control net"
            );
        }
    }
}

#[test]
fn the_cavity_fixtures_fourteen_nurbs_planes_read_as_planes() {
    for (name, planes) in [
        ("multicavity_cavity_0.step", 4),
        ("multicavity_cavity_1.step", 3),
        ("scoop_cavity_0.step", 4),
        ("scoop_cavity_1.step", 3),
    ] {
        // Planes with linear edges: the volume is read the same way either
        // side of the conversion, to rounding.
        assert_normalizes(name, planes, "plane", 1e-12);
    }
}

#[test]
fn the_rational_half_cylinder_reads_as_a_cylinder() {
    assert_normalizes("complex_rational_half_cylinder.step", 1, "cylinder", 1e-9);
    let edit = import("complex_rational_half_cylinder.step", true);
    let solid = edit.solids[0];
    assert!(validate_solid(&edit.topo, solid).unwrap().is_valid());
    let volume = solid_volume(&edit.topo, solid, 0.01).unwrap();
    assert!(
        (volume - 6.0 * std::f64::consts::PI).abs() < 1e-9,
        "{volume}"
    );
}

#[test]
fn files_with_only_exact_carriers_import_unchanged() {
    for name in [
        "Gentle-Gecko.step",
        "pipe-tee.step",
        "openzcad_a_export_bored_plate.step",
        "periodic-shaft.step",
    ] {
        let plain = import(name, false);
        let edit = import(name, true);
        assert!(normalized(&edit.diagnostics).is_empty(), "{name}");
        assert!(refusals(&edit.diagnostics).is_empty(), "{name}");
        assert_eq!(plain.diagnostics.len(), edit.diagnostics.len(), "{name}");
        assert_eq!(plain.solids.len(), edit.solids.len(), "{name}");
        for (&before, &after) in plain.solids.iter().zip(&edit.solids) {
            assert_eq!(
                geometry(&plain.topo, before),
                geometry(&edit.topo, after),
                "{name}"
            );
        }
    }
}

#[test]
fn a_viewing_import_is_the_plain_structure_import() {
    let name = "complex_rational_half_cylinder.step";
    let mut topo = Topology::new();
    let plain = read_step_structure_with_limits(&fixture(name), &mut topo, ImportLimits::default())
        .unwrap();
    let viewing = import(name, false);
    assert_eq!(plain.diagnostics.len(), viewing.diagnostics.len());
    assert_eq!(
        geometry(&topo, plain.solids[0]),
        geometry(&viewing.topo, viewing.solids[0])
    );
    assert!(surface_kinds(&viewing.topo, viewing.solids[0]).contains(&"nurbs"));
    assert!(StepEditOptions::default().normalize);
}

#[test]
fn edit_options_read_from_json() {
    let options: StepEditOptions = serde_json::from_str("{}").unwrap();
    assert!(options.normalize);
    let options: StepEditOptions = serde_json::from_str(r#"{"normalize":false}"#).unwrap();
    assert!(!options.normalize);
    assert!(serde_json::from_str::<StepEditOptions>(r#"{"normalise":false}"#).is_err());
    assert!(serde_json::from_str::<StepEditOptions>(r#"{"normalize":1}"#).is_err());
}

/// Shapr3D's hammer holder carries four extruded arcs as B-spline
/// approximations up to 9.6e-4 mm off a cylinder. They read as cylinders
/// within the part's tolerance; two of them face the other way from the
/// cylinder's natural normal, so their wires turn with them, and the edges
/// left off the moved carriers state the gap in their tolerance. The solid
/// stays valid and keeps its volume to the faces' deviation.
#[test]
fn approximate_cylinders_keep_the_solid_valid() {
    let name = "shapr3d_hammer_holder.step";
    let plain = import(name, false);
    let edit = import(name, true);
    assert!(
        refusals(&edit.diagnostics).is_empty(),
        "{:?}",
        edit.diagnostics
    );
    let report = edit
        .diagnostics
        .iter()
        .find_map(|diagnostic| match diagnostic {
            StepImportDiagnostic::ElementaryNormalized {
                faces,
                sampled_faces,
                edge_tolerances_raised,
                max_deviation_mm,
                tolerance_mm,
                ..
            } => Some((
                *faces,
                *sampled_faces,
                *edge_tolerances_raised,
                *max_deviation_mm,
                *tolerance_mm,
            )),
            _ => None,
        })
        .expect("the holder normalizes");
    let (faces, sampled, raised, deviation, tolerance) = report;
    assert_eq!((faces, sampled), (4, 4));
    assert!(raised > 0);
    assert!(deviation <= tolerance);
    let (before, after) = (plain.solids[0], edit.solids[0]);
    let cylinders = |topo: &Topology, solid| {
        surface_kinds(topo, solid)
            .iter()
            .filter(|kind| **kind == "cylinder")
            .count()
    };
    assert_eq!(
        cylinders(&edit.topo, after),
        cylinders(&plain.topo, before) + 4
    );
    assert!(validate_solid(&plain.topo, before).unwrap().is_valid());
    let validation = validate_solid(&edit.topo, after).unwrap();
    assert!(validation.is_valid(), "{:?}", validation.issues);
    let v0 = solid_volume(&plain.topo, before, 0.01).unwrap();
    let v1 = solid_volume(&edit.topo, after, 0.01).unwrap();
    assert!((v1 - v0).abs() < 1e-6 * v0, "{v0} -> {v1}");
}
