//! #2027: an AP242 file whose only body is tessellated (NIST FTC 08's `-tg`
//! export writes its part as one `TESSELLATED_SOLID` of
//! `COMPLEX_TRIANGULATED_FACE`s and no B-rep) imported as no bodies and
//! said nothing. It still imports as no bodies, now with a
//! `TessellatedBodiesOnly` diagnostic naming the first tessellated body,
//! through the flat, body-aware and structure readers.
//!
//! The NIST file is not committed. The fixture is a hand-written AP242
//! tessellated tetrahedron in the same entity pattern.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::fmt::Write as _;

use remus_io::step::{
    StepImportDiagnostic, read_step, read_step_bodies, read_step_structure, read_step_with_report,
    write_step,
};
use remus_math::diagnostic::{FailureCategory, ToDiagnostic};
use remus_operations::primitives::make_box;
use remus_topology::Topology;

const HEADER: &str = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
FILE_NAME('tet.stp','2026-12-06T00:00:00',(''),(''),'','','');\n\
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));\nENDSEC;\nDATA;\n";
const FOOTER: &str = "ENDSEC;\nEND-ISO-10303-21;\n";

const UNITS: &str = "\
#90 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );
#91 = ( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) );
#92 = ( NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT() );
#93 = UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#90,'distance_accuracy_value','');
#94 = ( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#93)) \
GLOBAL_UNIT_ASSIGNED_CONTEXT((#90,#91,#92)) REPRESENTATION_CONTEXT('','') );
";

/// A tetrahedron as one `TESSELLATED_SOLID` of one triangulated face, plus
/// a `TESSELLATED_SHELL` of the same face, in a tessellated shape
/// representation: two tessellated bodies, the first `#13`.
fn tessellated(solid: &str, shell: &str) -> String {
    format!(
        "#11 = COORDINATES_LIST('',4,((0.,0.,0.),(10.,0.,0.),(0.,10.,0.),(0.,0.,10.)));
#12 = TRIANGULATED_FACE('',#11,0,(),$,(),((1,3,2),(1,2,4),(2,3,4),(1,4,3)));
#13 = {solid}('tet',(#12),$);
#14 = {shell}('tet shell',(#12),$);
#15 = TESSELLATED_SHAPE_REPRESENTATION('tet',(#13,#14),#94);
"
    )
}

fn file(data: &str) -> String {
    format!("{HEADER}{data}{FOOTER}")
}

fn assert_tessellated_only(diagnostics: &[StepImportDiagnostic]) {
    let [diagnostic] = diagnostics else {
        panic!("one diagnostic: {diagnostics:?}")
    };
    assert_eq!(
        diagnostic,
        &StepImportDiagnostic::TessellatedBodiesOnly {
            tessellated_entity: 13,
            tessellated_body_count: 2,
        }
    );
    assert_eq!(diagnostic.edge_curve_entity(), 0);
    let report = diagnostic.diagnostic();
    assert_eq!(report.code(), "step_tessellated_bodies_only");
    assert_eq!(report.category(), FailureCategory::Unsupported);
    assert!(
        report.message().contains("#13") && report.message().contains("2 tessellated"),
        "{}",
        report.message()
    );
}

/// Every reader imports the tessellated-only file as no bodies and names
/// its first tessellated body, with units declared or not, in any case of
/// the type names; `read_step` keeps its empty result.
#[test]
fn a_tessellated_only_file_imports_nothing_and_says_so() {
    let plain = tessellated("TESSELLATED_SOLID", "TESSELLATED_SHELL");
    let lower = tessellated("tessellated_solid", "Tessellated_Shell");
    for data in [
        format!("{UNITS}{plain}"),
        format!("{UNITS}{lower}"),
        // No unit declaration: the reader's no-geometry path.
        plain.replace("#94);", "$);"),
    ] {
        let step = file(&data);
        let mut topo = Topology::new();
        let flat = read_step_with_report(&step, &mut topo).unwrap();
        assert!(flat.solids().is_empty() && flat.sheets().is_empty());
        assert_tessellated_only(flat.diagnostics());

        let bodies = read_step_bodies(&step, &mut topo).unwrap();
        assert!(bodies.solids().is_empty() && bodies.sheets().is_empty());
        assert_tessellated_only(bodies.diagnostics());

        let structure = read_step_structure(&step, &mut topo).unwrap();
        assert!(structure.solids.is_empty());
        assert_tessellated_only(&structure.diagnostics);

        assert!(read_step(&step, &mut topo).unwrap().is_empty());
        assert_eq!(topo.num_faces(), 0);
    }
}

/// A file with an exact B-rep beside its tessellated copy (AP242's dual
/// representation) imports the B-rep and says nothing about the
/// tessellation; annotation tessellation alone (a PMI curve set, and a
/// filled annotation whose triangulated surface set a tessellated geometric
/// set holds) is no body and adds no diagnostic.
#[test]
fn tessellation_beside_a_brep_or_as_annotation_adds_no_diagnostic() {
    let mut source = Topology::new();
    let cube = make_box(&mut source, 1.0, 2.0, 3.0).unwrap();
    let written = write_step(&source, &[cube]).unwrap();
    let extra = tessellated("TESSELLATED_SOLID", "TESSELLATED_SHELL")
        .replace("#1", "#9001")
        .replace("#94", "#5");
    let dual = written.replacen("ENDSEC;\nEND-ISO", &format!("{extra}ENDSEC;\nEND-ISO"), 1);
    assert!(dual.contains("#90013 = TESSELLATED_SOLID"));
    let mut topo = Topology::new();
    let result = read_step_with_report(&dual, &mut topo).unwrap();
    assert_eq!(result.solids().len(), 1);
    assert!(
        result.diagnostics().is_empty(),
        "{:?}",
        result.diagnostics()
    );
    let structure = read_step_structure(&dual, &mut topo).unwrap();
    assert_eq!(structure.solids.len(), 1);
    assert!(structure.diagnostics.is_empty());

    for annotation in [
        "#11 = COORDINATES_LIST('',2,((0.,0.,0.),(10.,0.,0.)));
#12 = TESSELLATED_CURVE_SET('',#11,((1,2)));
#13 = TESSELLATED_GEOMETRIC_SET('',(#12));
",
        // A filled annotation: CAx-IF PMI practice writes the fill as a
        // triangulated surface set held by the annotation's geometric set.
        "#11 = COORDINATES_LIST('',3,((0.,0.,0.),(10.,0.,0.),(0.,10.,0.)));
#12 = COMPLEX_TRIANGULATED_SURFACE_SET('',#11,0,(),$,(),((1,2,3)),());
#13 = TESSELLATED_GEOMETRIC_SET('',(#12));
#14 = TESSELLATED_ANNOTATION_OCCURRENCE('',(),#13);
",
    ] {
        let step = file(&format!("{UNITS}{annotation}"));
        let mut topo = Topology::new();
        let result = read_step_with_report(&step, &mut topo).unwrap();
        assert!(result.solids().is_empty());
        assert!(
            result.diagnostics().is_empty(),
            "{:?}",
            result.diagnostics()
        );
        let structure = read_step_structure(&step, &mut topo).unwrap();
        assert!(structure.diagnostics.is_empty());
    }
}

/// A tessellated shell written as a complex instance (AP242's
/// `REPOSITIONED_TESSELLATED_ITEM`, which places it) is a tessellated body.
#[test]
fn a_repositioned_tessellated_shell_is_a_tessellated_body() {
    let step = file(&format!(
        "{UNITS}#11 = COORDINATES_LIST('',4,((0.,0.,0.),(10.,0.,0.),(0.,10.,0.),(0.,0.,10.)));
#12 = TRIANGULATED_FACE('',#11,0,(),$,(),((1,3,2),(1,2,4),(2,3,4),(1,4,3)));
#20 = CARTESIAN_POINT('',(5.,0.,0.));
#21 = AXIS2_PLACEMENT_3D('',#20,$,$);
#13 = ( GEOMETRIC_REPRESENTATION_ITEM() REPOSITIONED_TESSELLATED_ITEM(#21) \
REPRESENTATION_ITEM('tet') TESSELLATED_ITEM() TESSELLATED_SHELL((#12),$) );
#15 = TESSELLATED_SHAPE_REPRESENTATION('tet',(#13),#94);
"
    ));
    let expected = StepImportDiagnostic::TessellatedBodiesOnly {
        tessellated_entity: 13,
        tessellated_body_count: 1,
    };
    let mut topo = Topology::new();
    let flat = read_step_with_report(&step, &mut topo).unwrap();
    assert!(flat.solids().is_empty());
    assert_eq!(flat.diagnostics(), std::slice::from_ref(&expected));
    let bodies = read_step_bodies(&step, &mut topo).unwrap();
    assert_eq!(bodies.diagnostics(), std::slice::from_ref(&expected));
    let structure = read_step_structure(&step, &mut topo).unwrap();
    assert_eq!(structure.diagnostics, [expected]);
}

fn assert_one_body(step: &str, entity: u64) {
    let expected = StepImportDiagnostic::TessellatedBodiesOnly {
        tessellated_entity: entity,
        tessellated_body_count: 1,
    };
    let mut topo = Topology::new();
    let flat = read_step_with_report(step, &mut topo).unwrap();
    assert!(flat.solids().is_empty());
    assert_eq!(flat.diagnostics(), std::slice::from_ref(&expected));
    let structure = read_step_structure(step, &mut topo).unwrap();
    assert_eq!(structure.diagnostics, [expected]);
}

const TET: &str = "#11 = COORDINATES_LIST('',4,((0.,0.,0.),(10.,0.,0.),(0.,10.,0.),(0.,0.,10.)));
#12 = TRIANGULATED_FACE('',#11,0,(),$,(),((1,3,2),(1,2,4),(2,3,4),(1,4,3)));
#20 = CARTESIAN_POINT('',(5.,0.,0.));
#21 = AXIS2_PLACEMENT_3D('',#20,$,$);
";

/// Only geometric sets that annotation presents hold annotation: CAx-IF's
/// tessellated assemblies place their solids in a (repositioned)
/// `TESSELLATED_GEOMETRIC_SET`, and those solids are bodies; a `#n` inside
/// a set's name refers to nothing.
#[test]
fn a_solid_in_a_geometric_set_no_annotation_presents_is_a_body() {
    for set in [
        // An assembly's repositioned set holding its part.
        "#16 = ( GEOMETRIC_REPRESENTATION_ITEM() REPOSITIONED_TESSELLATED_ITEM(#21) \
REPRESENTATION_ITEM('part 1') TESSELLATED_GEOMETRIC_SET((#13)) TESSELLATED_ITEM() );
#15 = TESSELLATED_SHAPE_REPRESENTATION('asm',(#16),#94);
",
        // A plain set holding it.
        "#16 = TESSELLATED_GEOMETRIC_SET('part 1',(#13));
#15 = TESSELLATED_SHAPE_REPRESENTATION('asm',(#16),#94);
",
        // An annotation's set naming the solid only in its name.
        "#15 = TESSELLATED_SHAPE_REPRESENTATION('tet',(#13),#94);
#16 = COORDINATES_LIST('',2,((0.,0.,0.),(10.,0.,0.)));
#17 = TESSELLATED_CURVE_SET('',#16,((1,2)));
#18 = TESSELLATED_GEOMETRIC_SET('view #13',(#17));
#19 = TESSELLATED_ANNOTATION_OCCURRENCE('note #13',(),#18);
",
    ] {
        let step = file(&format!(
            "{UNITS}{TET}#13 = TESSELLATED_SOLID('tet',(#12),$);\n{set}"
        ));
        assert_one_body(&step, 13);
    }
}

/// Type names in a complex instance are read without regard to case, as in
/// a simple one: a repositioned `Tessellated_Shell` is a body, and a fill
/// under a complex `Tessellated_Geometric_Set` that annotation presents is
/// not.
#[test]
fn complex_instance_components_match_in_any_case() {
    let shell = file(&format!(
        "{UNITS}{TET}#13 = ( Geometric_Representation_Item() Repositioned_Tessellated_Item(#21) \
Representation_Item('tet') Tessellated_Item() Tessellated_Shell((#12),$) );
#15 = TESSELLATED_SHAPE_REPRESENTATION('tet',(#13),#94);
"
    ));
    assert_one_body(&shell, 13);

    let fill = file(&format!(
        "{UNITS}#11 = COORDINATES_LIST('',3,((0.,0.,0.),(10.,0.,0.),(0.,10.,0.)));
#12 = COMPLEX_TRIANGULATED_SURFACE_SET('',#11,0,(),$,(),((1,2,3)),());
#20 = CARTESIAN_POINT('',(5.,0.,0.));
#21 = AXIS2_PLACEMENT_3D('',#20,$,$);
#13 = ( Geometric_Representation_Item() Repositioned_Tessellated_Item(#21) \
Representation_Item('fill') Tessellated_Geometric_Set((#12)) Tessellated_Item() );
#14 = Tessellated_Annotation_Occurrence('',(),#13);
"
    ));
    let mut topo = Topology::new();
    let result = read_step_with_report(&fill, &mut topo).unwrap();
    assert!(result.solids().is_empty());
    assert!(
        result.diagnostics().is_empty(),
        "{:?}",
        result.diagnostics()
    );
}

/// One large mixed-case complex geometric set that many annotation
/// occurrences present is read once, not once per occurrence: the scan
/// stays linear in the file.
#[test]
fn scaling_a_shared_annotation_set_is_read_once() {
    const HELD: usize = 200_000;
    const OCCURRENCES: usize = 4_000;
    let mut data = format!(
        "{UNITS}{TET}#13 = TESSELLATED_SOLID('tet',(#12),$);
#15 = TESSELLATED_SHAPE_REPRESENTATION('tet',(#13),#94);
#16 = ( Geometric_Representation_Item() Repositioned_Tessellated_Item(#21) \
Representation_Item('view') Tessellated_Geometric_Set(({})) Tessellated_Item() );
",
        vec!["#20"; HELD].join(",")
    );
    for id in 0..OCCURRENCES {
        writeln!(
            data,
            "#{} = TESSELLATED_ANNOTATION_OCCURRENCE('',(),#16);",
            100_000 + id
        )
        .unwrap();
    }
    let step = file(&data);
    let started = std::time::Instant::now();
    assert_one_body(&step, 13);
    assert!(
        started.elapsed() < std::time::Duration::from_secs(3),
        "{:?}",
        started.elapsed()
    );
}
