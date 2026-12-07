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
    let mut lines = String::from(
        "#9001 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.CENTI.,.METRE.) );\n\
         #9002 = LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.54),#9001);\n\
         #9003 = ( CONVERSION_BASED_UNIT('INCH',#9002) LENGTH_UNIT() NAMED_UNIT(*) );\n\
         #9004 = ( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#9003)) \
         REPRESENTATION_CONTEXT('','') );\n",
    );
    if used {
        lines.push_str("#9005 = SHAPE_REPRESENTATION('',(),#9004);\n");
    }
    let at = BOX.rfind("ENDSEC;").unwrap();
    format!("{}{}{}", &BOX[..at], lines, &BOX[at..])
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
