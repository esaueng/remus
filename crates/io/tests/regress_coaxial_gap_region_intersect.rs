//! A region intersect whose shells are all full-turn walls, annuli and a
//! cone between two whole circles (#2376).
//!
//! The operands are the arena document a consumer captured while widening a
//! countersunk Ø10.9 bore to Ø14.5: a Ø14.5 cylinder spanning the body
//! (`z = -7.25 … 15.2505`, the tool) and two Ø26 plates, the lower one
//! `z = 0 … 4` with the countersunk bore, the upper one `0.5 µm` above it
//! with a Ø7.5 bore (the body). Their `booleanRegions('intersect', …)` is two
//! rings: the lower plate's, less the bore and the countersink, and the upper
//! plate's.
//!
//! Every face of both rings has fewer than three distinct corners: the walls
//! run from a circle up a seam to a circle and back down it. The corner fan
//! that files shells as lumps or cavities fanned those repeated corners, and
//! the fused cross product of a vector with itself left a rounding residue,
//! so the lower ring read `-4e-17` instead of zero. Its annulus wires make
//! the edge-use consistency check fail, so the surface flux was not asked,
//! and the ring was filed as a cavity: assembly refused with "closed hole
//! shell is not contained by any growth region", and the consumer widened
//! the upper plate's bore as well.
//!
//! Those annuli also came out of the region path with their hole wound like
//! the outer wire, which the single-solid boolean rewinds at its result
//! boundary; the regions are now rewound the same way and validate.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;
use std::path::Path;

use remus_io::arena_io::deserialize_solids;
use remus_math::mat::Mat4;
use remus_operations::boolean::{BooleanOp, boolean_regions};
use remus_operations::measure::solid_volume;
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::validation::validate_shell_closed;

/// The cutter's radius, the lower bore's and the upper bore's.
const TOOL: f64 = 7.25;
const BORE: f64 = 5.45;
const UPPER_BORE: f64 = 3.75;
/// The countersink's mouth radius at `z = 0` and its depth.
const SINK: f64 = 7.0;
const SINK_DEPTH: f64 = 1.55;
/// Both plates are 4 thick.
const PLATE: f64 = 4.0;

/// The lower ring: the cutter over the plate, less the bore above the
/// countersink and the countersink's frustum.
fn lower_ring() -> f64 {
    let frustum = SINK_DEPTH / 3.0 * BORE.mul_add(BORE, SINK.mul_add(SINK, SINK * BORE));
    PI * (TOOL * TOOL * PLATE - BORE * BORE * (PLATE - SINK_DEPTH) - frustum)
}

/// The upper ring: the cutter over the plate, less its bore.
fn upper_ring() -> f64 {
    PI * TOOL.mul_add(TOOL, -UPPER_BORE * UPPER_BORE) * PLATE
}

/// Intersect the captured tool and body moved by `offset` and check both
/// rings: closed, valid, and of their closed-form volumes.
fn intersect_at(offset: [f64; 3]) {
    let bytes = std::fs::read(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/coaxial_gap_bore_tool_body.bin"),
    )
    .unwrap();
    let mut topo = Topology::new();
    let solids = deserialize_solids(&bytes, &mut topo).unwrap();
    let [tool, body] = solids[..] else {
        panic!(
            "expected the tool and the body, got {} solids",
            solids.len()
        );
    };
    let shift = Mat4::translation(offset[0], offset[1], offset[2]);
    transform_solid(&mut topo, tool, &shift).unwrap();
    transform_solid(&mut topo, body, &shift).unwrap();

    let result = boolean_regions(&mut topo, BooleanOp::Intersect, tool, body)
        .unwrap_or_else(|e| panic!("at {offset:?}: the region intersect refused: {e}"));
    let regions = topo.compound(result.compound).unwrap().solids().to_vec();
    assert_eq!(regions.len(), 2, "at {offset:?}: one ring per plate");

    let mut volumes = Vec::new();
    for &region in &regions {
        let report = validate_solid(&topo, region).unwrap();
        assert!(report.is_valid(), "at {offset:?}: {report:?}");
        let shell = topo
            .shell(topo.solid(region).unwrap().outer_shell())
            .unwrap();
        assert!(
            validate_shell_closed(shell, &topo).is_ok(),
            "at {offset:?}: an open ring"
        );
        assert!(
            topo.solid(region).unwrap().inner_shells().is_empty(),
            "at {offset:?}: a ring with a cavity"
        );
        volumes.push(solid_volume(&topo, region, 1e-6).unwrap());
    }
    // The regions come in the assembler's order, lower ring first, which
    // must not move with the body.
    for (got, want) in volumes.into_iter().zip([lower_ring(), upper_ring()]) {
        assert!(
            (got - want).abs() <= 1e-6 * want,
            "at {offset:?}: a ring of {got}, expected {want}"
        );
    }
}

#[test]
fn coaxial_gap_rings_intersect_as_captured() {
    intersect_at([0.0, 0.0, 0.0]);
}

/// The same pair moved near and far from the origin: the repeated corners
/// stay out of the fan wherever the body lies.
#[test]
fn coaxial_gap_rings_intersect_anywhere() {
    for offset in [
        [1e3, -250.0, 75.0],
        [-3.7, 1e4, 0.3],
        [0.125, 0.0, -1e5],
        [2.5e5, 2.5e5, 2.5e5],
    ] {
        intersect_at(offset);
    }
}
