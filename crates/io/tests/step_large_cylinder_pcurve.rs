//! The trim of a full rim's `PCURVE`, derived where the file declares none,
//! on cylinders metres in size.
//!
//! The end of a rim's trace is the lift of its vertex one turn from the
//! start. The reader told it from the start by comparing the turn, divided
//! by the radius, with 1e-6 of the height, both in millimetres: past a
//! radius times a height of about 6.3 m^2 no lift was left and the file was
//! refused with "derives an empty parameter range" or "has no derived trim
//! certified on its 3D edge".
//!
//! The file is the reference kernel's cylinder of radius 8 and height 16 in
//! larger units. Its numbers do not change, only what one of them measures.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_io::step::read_step_with_report;
use remus_operations::measure::mass_properties;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;

const CYLINDER: &str = include_str!("data/reference_cylinder_r8_h16.step");
const MILLIMETRE: &str = "SI_UNIT(.MILLI.,.METRE.)";

#[test]
fn a_full_rim_trace_is_derived_at_every_size() {
    assert_eq!(CYLINDER.matches(MILLIMETRE).count(), 1);
    // Radius times height: 128 mm^2, 0.0128, 1.28, and past the old limit
    // 128 m^2 (a tank 16 m across).
    for (unit, millimetres) in [
        ("SI_UNIT(.MILLI.,.METRE.)", 1.0),
        ("SI_UNIT(.CENTI.,.METRE.)", 10.0),
        ("SI_UNIT(.DECI.,.METRE.)", 100.0),
        ("SI_UNIT($,.METRE.)", 1000.0),
    ] {
        let text = CYLINDER.replace(MILLIMETRE, unit);
        let mut topo = Topology::new();
        let read =
            read_step_with_report(&text, &mut topo).unwrap_or_else(|e| panic!("{unit}: {e}"));
        let [solid] = read.solids() else {
            panic!("{unit}: one solid expected");
        };
        assert_eq!(read.diagnostics(), [], "{unit}");
        let volume = mass_properties(&topo, *solid).unwrap().mass;
        let expected = PI * 64.0 * 16.0 * f64::powi(millimetres, 3);
        assert!(
            (volume - expected).abs() <= 1e-12 * expected,
            "{unit}: {volume} against {expected}"
        );
        assert!(validate_solid(&topo, *solid).unwrap().is_valid(), "{unit}");
    }
}
