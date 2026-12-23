//! `grow_solid` on bodies read back from STEP: an L prism with a hole the
//! growth closes and one it narrows, and a counterbored drum, each grown to
//! the volume its closed form gives, or the native body's where it has none.
#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::f64::consts::PI;

use remus_io::step::{read_step, write_step};
use remus_math::mat::Mat4;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::{measure, offset_v2, primitives, transform};
use remus_topology::Topology;
use remus_topology::solid::SolidId;

fn cut(topo: &mut Topology, blank: SolidId, tool: SolidId, at: [f64; 3]) -> SolidId {
    transform::transform_solid(topo, tool, &Mat4::translation(at[0], at[1], at[2])).unwrap();
    boolean(topo, BooleanOp::Cut, blank, tool).unwrap()
}

/// The growth of `solid` as it is and after a round trip: both volumes.
fn grown_both(topo: &mut Topology, solid: SolidId, d: f64) -> (f64, f64) {
    let placement = Mat4::translation(400.0, -90.0, 25.0) * Mat4::rotation_x(0.6);
    transform::transform_solid(topo, solid, &placement).unwrap();
    let text = write_step(topo, &[solid]).unwrap();
    let native = offset_v2::grow_solid(topo, solid, d).unwrap();
    let mut read = Topology::new();
    let solids = read_step(&text, &mut read).unwrap();
    assert_eq!(solids.len(), 1);
    let grown = offset_v2::grow_solid(&mut read, solids[0], d).unwrap();
    let report = remus_operations::validate::validate_solid(&read, grown).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    // The grown body itself survives the trip.
    let text = write_step(&read, &[grown]).unwrap();
    let mut again = Topology::new();
    let back = read_step(&text, &mut again).unwrap();
    let volume = |topo: &Topology, s| measure::mass_properties(topo, s).unwrap().mass;
    let (native, grown) = (volume(topo, native), volume(&read, grown));
    assert!((volume(&again, back[0]) - grown).abs() < 1e-8 * grown);
    (native, grown)
}

#[test]
fn a_drilled_l_prism_through_step_grows_exactly() {
    let (h, d) = (3.0, 0.7);
    let (closed, open) = (0.4_f64, 1.1_f64);
    let mut topo = Topology::new();
    let block = primitives::make_box(&mut topo, 9.0, 7.0, h).unwrap();
    let corner = primitives::make_box(&mut topo, 6.0, 4.0, h + 2.0).unwrap();
    let l = cut(&mut topo, block, corner, [4.0, 3.5, -1.0]);
    let tool = primitives::make_cylinder(&mut topo, closed, h + 2.0).unwrap();
    let l = cut(&mut topo, l, tool, [2.0, 5.0, -1.0]);
    let tool = primitives::make_cylinder(&mut topo, open, h + 2.0).unwrap();
    let l = cut(&mut topo, l, tool, [6.5, 1.7, -1.0]);
    let (native, read) = grown_both(&mut topo, l, d);

    // A slice grown by r has area A + L r + K r²; the closed hole is full.
    let a = 9.0 * 7.0 - 5.0 * 3.5 - PI * open * open;
    let l = 2.0 * (9.0 + 7.0) + 2.0 * PI * open;
    let k = 5.0 * PI / 4.0 - 1.0 - PI;
    let c = (d * d - closed * closed).sqrt();
    let over =
        closed / 2.0 * (closed * c + d * d * (closed / d).asin()) - (d.powi(3) - c.powi(3)) / 3.0;
    let expected = (a + l * d + k * d * d) * h
        + 2.0 * d * (a + l * PI * d / 4.0 + k * 2.0 / 3.0 * d * d)
        - 2.0 * (PI * closed * closed * d - 2.0 * PI * over);
    assert!((native - expected).abs() < 1e-9 * expected);
    assert!((read - expected).abs() < 1e-8 * expected);
}

#[test]
fn a_counterbored_drum_through_step_grows_as_the_native_one() {
    let mut topo = Topology::new();
    let drum = primitives::make_cylinder(&mut topo, 5.0, 4.0).unwrap();
    let bore = primitives::make_cylinder(&mut topo, 0.8, 6.0).unwrap();
    let drum = cut(&mut topo, drum, bore, [0.0, 0.0, -1.0]);
    let wide = primitives::make_cylinder(&mut topo, 2.0, 3.0).unwrap();
    let drum = cut(&mut topo, drum, wide, [0.0, 0.0, 2.5]);
    for d in [0.5, 1.05] {
        let mut scratch = topo.clone();
        let (native, read) = grown_both(&mut scratch, drum, d);
        assert!((native - read).abs() < 1e-8 * native, "{native} vs {read}");
    }
}
