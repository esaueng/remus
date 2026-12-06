//! A notched block's chamfer refusal stays fast (latency regression from
//! #2173).
//!
//! Box 20×10×10 notched by a 10×10×30 box at (15, 5, 0), then pocketed by a
//! 4×4×30 box at (3, 3, 5) or given a 4×4×3 lug at (3, 3, 10). The symmetric
//! chamfer of the notch's top edge (`x = 15`, `z = 10`, `y` from 5 to 10) is
//! refused: its shell fails validation. Each of its trial booleans hands the
//! block's top the same straight section twice, and once #2173 admitted
//! straight sections to the planar chart rescue, the rescue's certificate
//! bisected the two copies to its whole pair budget before declining: 2.4 s
//! per refusal instead of 12 ms. The rescue now declines coincident straight
//! pieces before certifying, with the outcome the certificate reached.
//!
//! These tests pin the refusal (the planar bevel declines, `chamfer_v2`
//! refuses with the same typed record and message) and, with
//! `perf-counters`, the certificate work.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::blend_ops::{blend_failure_code, chamfer_v2, planar_chamfer_with_origins};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::primitives::make_box;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::solid_edges;
use remus_topology::solid::SolidId;

fn placed_box(t: &mut Topology, d: [f64; 3], at: [f64; 3]) -> SolidId {
    let b = make_box(t, d[0], d[1], d[2]).unwrap();
    transform_solid(t, b, &Mat4::translation(at[0], at[1], at[2])).unwrap();
    b
}

/// The notched block, pocketed or with a lug fused on.
fn notched_block(t: &mut Topology, lug: bool) -> SolidId {
    let block = placed_box(t, [20.0, 10.0, 10.0], [0.0; 3]);
    let notch = placed_box(t, [10.0, 10.0, 30.0], [15.0, 5.0, 0.0]);
    let block = boolean(t, BooleanOp::Cut, block, notch).unwrap();
    if lug {
        let lug = placed_box(t, [4.0, 4.0, 3.0], [3.0, 3.0, 10.0]);
        boolean(t, BooleanOp::Fuse, block, lug).unwrap()
    } else {
        let pocket = placed_box(t, [4.0, 4.0, 30.0], [3.0, 3.0, 5.0]);
        boolean(t, BooleanOp::Cut, block, pocket).unwrap()
    }
}

/// The notch's top edge: the line at `x = 15`, `z = 10`, `y` from 5 to 10.
fn notch_edge(t: &Topology, s: SolidId) -> EdgeId {
    let on = |p: Point3| (p.x() - 15.0).abs() < 1e-9 && (p.z() - 10.0).abs() < 1e-9;
    solid_edges(t, s)
        .unwrap()
        .into_iter()
        .find(|&e| {
            let edge = t.edge(e).unwrap();
            let p = t.vertex(edge.start()).unwrap().point();
            let q = t.vertex(edge.end()).unwrap().point();
            on(p) && on(q) && ((p.y() - q.y()).abs() - 5.0).abs() < 1e-9
        })
        .expect("the notch's top edge")
}

/// The refusal the chamfer gave before and after #2173.
const REFUSAL: &str = "chamfer: unsupported configuration: chamfered shell failed validation \
                       (4 shared edges have inconsistent face orientations)";

/// Chamfer the notch edge as the WASM kernel's `chamferDetailed` does (the
/// planar bevel, then `chamfer_v2` from the same body) and return
/// `chamfer_v2`'s refusal.
fn refused_chamfer(lug: bool, distance: f64) -> OperationsError {
    let mut t = Topology::new();
    let s = notched_block(&mut t, lug);
    let e = notch_edge(&t, s);
    let snapshot = t.clone();
    assert!(
        planar_chamfer_with_origins(&mut t, s, &[e], distance).is_err(),
        "the planar bevel declines the notch edge (lug: {lug}, distance {distance})"
    );
    t.restore_preserving_handle_slots(&snapshot);
    match chamfer_v2(&mut t, s, &[e], distance, distance) {
        Ok(_) => panic!("the notch chamfer is refused (lug: {lug}, distance {distance})"),
        Err(error) => error,
    }
}

#[test]
fn notch_chamfer_refusal_is_unchanged() {
    for lug in [false, true] {
        for distance in [1.0, 0.5, 0.25] {
            let error = refused_chamfer(lug, distance);
            assert!(
                matches!(error, OperationsError::Unsupported { .. }),
                "typed refusal (lug: {lug}, distance {distance}): {error:?}"
            );
            assert_eq!(error.to_string(), REFUSAL);
            assert_eq!(blend_failure_code(&error), "fillet-failed");
        }
    }
}

/// The refused chamfer's trial booleans run the planar chart rescue on the
/// block's top, which holds one section twice. The certificate is never run
/// on those two copies: before the fix every refusal spent 2 000 000 pair
/// checks per rescue, eight rescues per refusal.
#[cfg(feature = "perf-counters")]
#[test]
fn scaling_notch_chamfer_refusal_skips_the_coincident_certificate() {
    for lug in [false, true] {
        remus_algo::perf::reset();
        let error = refused_chamfer(lug, 1.0);
        assert_eq!(error.to_string(), REFUSAL);
        let pairs = remus_algo::perf::snapshot().chart_certificate_pair_checks;
        assert!(
            pairs < 100_000,
            "the refused chamfer examined {pairs} certificate pairs (lug: {lug})"
        );
    }
}
