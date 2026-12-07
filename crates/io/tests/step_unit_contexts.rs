//! #2027 (`nist_ftc_07_asme1_rd.stp`): a file whose geometry context declares
//! one length unit and whose other, unreferenced context declares another
//! reads in the geometry's unit; a disagreement between contexts that are
//! both in use is still refused, atomically.
//!
//! The fixture is the committed reference box (20 × 16 × 12 mm, millimetre
//! context `#345`) with a second context appended; the NIST file itself is
//! not committed.
#![allow(clippy::unwrap_used, clippy::expect_used)]

use remus_io::step;
use remus_operations::measure::solid_volume;
use remus_topology::{Topology, solid::SolidId};

const BOX: &str = include_str!("data/reference_box_20x16x12.step");

/// An inch context, and a representation that uses it when `used` is set.
fn with_inch_context(used: bool) -> String {
    with_inch_context_in(
        BOX,
        if used {
            "#9005 = SHAPE_REPRESENTATION('',(),#9004);\n"
        } else {
            ""
        },
    )
}

/// `source` with the inch context `#9004` and `extra` appended to its data.
fn with_inch_context_in(source: &str, extra: &str) -> String {
    let mut lines = String::from(
        "#9001 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.CENTI.,.METRE.) );\n\
         #9002 = LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.54),#9001);\n\
         #9003 = ( CONVERSION_BASED_UNIT('INCH',#9002) LENGTH_UNIT() NAMED_UNIT(*) );\n\
         #9004 = ( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#9003)) \
         REPRESENTATION_CONTEXT('','') );\n",
    );
    lines.push_str(extra);
    let at = source.rfind("ENDSEC;").unwrap();
    format!("{}{}{}", &source[..at], lines, &source[at..])
}

fn flat(text: &str, topo: &mut Topology) -> Vec<SolidId> {
    step::read_step(text, topo).unwrap()
}

fn structured(text: &str, topo: &mut Topology) -> Vec<SolidId> {
    step::read_step_structure(text, topo).unwrap().solids
}

#[test]
fn an_unreferenced_unit_context_does_not_rescale_the_geometry() {
    let text = with_inch_context(false);
    for read in [flat, structured] {
        let mut topo = Topology::new();
        let solids = read(&text, &mut topo);
        assert_eq!(solids.len(), 1);
        let volume = solid_volume(&topo, solids[0], 0.01).unwrap();
        assert!((volume - 20.0 * 16.0 * 12.0).abs() < 1e-6, "{volume}");
    }
}

#[test]
fn contexts_in_use_that_disagree_are_still_refused() {
    let text = with_inch_context(true);
    let mut topo = Topology::new();
    let error = step::read_step(&text, &mut topo).unwrap_err().to_string();
    assert!(error.contains("conflicting length units"), "{error}");
    assert_eq!(topo.num_solids(), 0);
    let error = step::read_step_structure(&text, &mut topo)
        .unwrap_err()
        .to_string();
    assert!(error.contains("conflicting length units"), "{error}");
    assert_eq!(topo.num_solids(), 0);
}

/// Review of #2225: the box's own context written so this reader cannot see
/// its unit assignment, beside an inch context in use and an unused
/// millimetre one. Dropping the unused context would read the box in inches,
/// 25.4 times too large, so the conflict stays refused in every spelling.
#[test]
fn an_unread_geometry_context_keeps_the_conflict_in_any_spelling() {
    const CONTEXT: &str = "#345 = ( GEOMETRIC_REPRESENTATION_CONTEXT(3)";
    const UNITS: &str = "GLOBAL_UNIT_ASSIGNED_CONTEXT\n((#346";
    assert!(BOX.contains(CONTEXT) && BOX.contains(UNITS));
    let unread = BOX.replace(UNITS, "GLOBAL_UNIT_ASSIGNED_\nCONTEXT\n((#346");
    let extra = "#9005 = SHAPE_REPRESENTATION('',(),#9004);\n\
                 #9006 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
                 #9007 = ( GEOMETRIC_REPRESENTATION_CONTEXT(3) \
                 GLOBAL_UNIT_ASSIGNED_CONTEXT((#9006)) REPRESENTATION_CONTEXT('','') );\n";
    for context in [
        "#345 = ( GEOMETRIC_REPRESENTATION_CONTEXT(3)",
        "#345 = ( GEOMETRIC_REPRESENTATION_CONTEXT(+3)",
        "#345 = ( GEOMETRIC_REPRESENTATION_CONTEXT(03)",
        "#345 = ( GEOMETRIC_REPRESENTATION_\nCONTEXT(3)",
        "#345 = ( GEOMETRIC_REPRESENTATION_\x0BCONTEXT(3)",
        "#345 = ( GEOMETRIC_REPRESENTATION_CONTEXT\\N\\(3)",
        "#345 = ( GEOMETRIC_REPRESENTATION_CONTEXT\\N\r\n\\(3)",
    ] {
        let source = unread.replace(CONTEXT, context);
        let text = with_inch_context_in(&source, extra);
        let mut topo = Topology::new();
        let error = step::read_step(&text, &mut topo).unwrap_err().to_string();
        assert!(
            error.contains("conflicting length units"),
            "{context:?}: {error}"
        );
        let error = step::read_step_structure(&text, &mut topo)
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("conflicting length units"),
            "{context:?}: {error}"
        );
        assert_eq!(topo.num_solids(), 0);
    }
}
