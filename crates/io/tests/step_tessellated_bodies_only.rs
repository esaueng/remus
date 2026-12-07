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
/// tessellation; annotation tessellation alone (PMI curve sets) is no body
/// and adds no diagnostic.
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

    let annotation = file(&format!(
        "{UNITS}#11 = COORDINATES_LIST('',2,((0.,0.,0.),(10.,0.,0.)));
#12 = TESSELLATED_CURVE_SET('',#11,((1,2)));
#13 = TESSELLATED_GEOMETRIC_SET('',(#12));
"
    ));
    let mut topo = Topology::new();
    let result = read_step_with_report(&annotation, &mut topo).unwrap();
    assert!(result.solids().is_empty());
    assert!(
        result.diagnostics().is_empty(),
        "{:?}",
        result.diagnostics()
    );
}
