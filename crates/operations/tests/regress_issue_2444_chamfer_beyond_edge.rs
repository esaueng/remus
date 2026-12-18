//! A block edge's chamfer must not bevel a boss rim past the edge's end
//! (#2444, blend qualification block-boss seed 376).
//!
//! The part is a 41 × 44 × 16.5 block at `(-2, 9, 0)` fused with an R14
//! boss of the same height centred at `(12, 60.75)`. The boss wall is tangent
//! to the block's side plane `x = -2` at `(-2, 60.75)`, 7.75 past the end of
//! the block's top edge on that side (`x = -2`, `z = 16.5`, `y` from 9 to
//! 53). The fused top carries the boss outline, so the planar bevel declines
//! and the chamfer falls to the analytic cutters, whose prism along a straight
//! ridge was extended over the whole body: its bevel plane cut the boss rim
//! around the tangency too, a second bevel face 4 mm³ too much at size
//! 1.125, and at sizes past the 2.34 wide end face it ran on round the rim.
//!
//! The cutter now keeps the extension only when the bevel plane carries one
//! face, inside the edge's end half-spaces; otherwise it cuts over exactly
//! the edge, under the same test and with none of its own other faces left
//! in the body, or refuses. Sizes that fit build the box-edge closed form
//! `½ d² L`; sizes past the end face keep the walking route's typed
//! `setback does not fit` refusal with the input unchanged. Controls: the
//! opposite top edge, whose extended line meets nothing, builds the closed
//! form through the extended cutter, and all of it holds with the part
//! moved far from the origin.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_blend::BlendEngine;
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::blend_ops::chamfer_v2;
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::heal::unify_faces_checked;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::solid::SolidId;

/// The qualification ladder's chamfer sizes for seed 376.
const FITTING: [f64; 3] = [0.5625, 1.125, 2.09375];
/// Sizes wider than the 2.34 end face at `y = 53`.
const OVERSIZED: [f64; 3] = [4.1875, 7.0, 11.1875];
/// Length of the selected edge.
const LENGTH: f64 = 44.0;
/// Placements: as generated, and moved far from the origin.
const SHIFTS: [[f64; 3]; 2] = [[0.0; 3], [1000.0, -500.0, 250.0]];

/// The seed 376 part, translated by `shift`.
fn part(t: &mut Topology, shift: [f64; 3]) -> SolidId {
    let body = make_box(t, 41.0, 44.0, 16.5).unwrap();
    transform_solid(t, body, &Mat4::translation(-2.0, 9.0, 0.0)).unwrap();
    let post = make_cylinder(t, 14.0, 16.5).unwrap();
    transform_solid(t, post, &Mat4::translation(12.0, 60.75, 0.0)).unwrap();
    let fused = fuse_solids(t, &[body, post]).unwrap();
    unify_faces_checked(t, fused).unwrap();
    transform_solid(t, fused, &Mat4::translation(shift[0], shift[1], shift[2])).unwrap();
    fused
}

fn at(shift: [f64; 3], x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x + shift[0], y + shift[1], z + shift[2])
}

/// The block's top edge on the plane `x = x0` (`z = 16.5`).
fn top_edge(t: &Topology, s: SolidId, shift: [f64; 3], x0: f64) -> EdgeId {
    let edges: Vec<_> = solid_edges(t, s)
        .unwrap()
        .into_iter()
        .filter(|&e| {
            let d = t.edge(e).unwrap();
            [d.start(), d.end()].iter().all(|&v| {
                let p = t.vertex(v).unwrap().point();
                (p.x() - shift[0] - x0).abs() < 1e-6 && (p.z() - shift[2] - 16.5).abs() < 1e-6
            })
        })
        .collect();
    assert_eq!(edges.len(), 1, "one top edge on x = {x0}");
    let d = t.edge(edges[0]).unwrap();
    let a = t.vertex(d.start()).unwrap().point();
    let b = t.vertex(d.end()).unwrap().point();
    assert!(((a - b).length() - LENGTH).abs() < 1e-9);
    edges[0]
}

fn class(t: &Topology, s: SolidId, p: Point3) -> PointClassification {
    classify_point(t, s, p, 0.01, 1e-7).unwrap()
}

/// Chamfer the block's top edge on `x = x0` and check the closed form,
/// validity and material on both sides of the bevel.
fn assert_exact_chamfer(shift: [f64; 3], x0: f64, inward: f64, d: f64) {
    let mut t = Topology::new();
    let s = part(&mut t, shift);
    let e = top_edge(&t, s, shift, x0);
    let before = solid_volume(&t, s, 0.01).unwrap();
    let result = chamfer_v2(&mut t, s, &[e], d, d)
        .unwrap_or_else(|err| panic!("chamfer {d} of x = {x0} at {shift:?}: {err}"));
    assert_eq!(result.engine, BlendEngine::AnalyticCut);
    assert!(validate_solid(&t, result.solid).unwrap().is_valid());
    let removed = before - solid_volume(&t, result.solid, 0.01).unwrap();
    let expected = 0.5 * d * d * LENGTH;
    assert!(
        (removed - expected).abs() <= 1e-6 * expected.max(1.0),
        "chamfer {d} of x = {x0} at {shift:?} removed {removed}, the box edge's \
         closed form is {expected}"
    );
    // The chip is gone in the middle of the edge; material just inside the
    // bevel stays.
    let x = |depth: f64| x0 + inward * depth;
    let chip = at(shift, x(0.2 * d), 31.0, 16.5 - 0.2 * d);
    let kept = at(shift, x(0.6 * d), 31.0, 16.5 - 0.6 * d);
    assert_eq!(class(&t, result.solid, chip), PointClassification::Outside);
    assert_eq!(class(&t, result.solid, kept), PointClassification::Inside);
    // The boss rim beside the tangency, 7.75 past the edge's end, is untouched.
    for (dx, dy) in [(0.1, 0.0), (0.2, 1.5), (0.2, -1.5), (0.6, 4.0), (0.6, -4.0)] {
        let rim = at(shift, -2.0 + dx, 60.75 + dy, 16.45);
        assert_eq!(
            class(&t, result.solid, rim),
            PointClassification::Inside,
            "chamfer {d} at {shift:?} took the boss rim at {rim:?}"
        );
    }
}

#[test]
fn fitting_chamfer_stays_on_the_selected_edge() {
    for shift in SHIFTS {
        for d in FITTING {
            assert_exact_chamfer(shift, -2.0, 1.0, d);
        }
    }
}

#[test]
fn oversized_chamfer_is_refused_with_the_input_unchanged() {
    for shift in SHIFTS {
        for d in OVERSIZED {
            let mut t = Topology::new();
            let s = part(&mut t, shift);
            let e = top_edge(&t, s, shift, -2.0);
            let before = solid_volume(&t, s, 0.01).unwrap();
            let faces = solid_faces(&t, s).unwrap();
            let edges = solid_edges(&t, s).unwrap();
            let error = chamfer_v2(&mut t, s, &[e], d, d)
                .map(|r| r.engine)
                .expect_err("an oversized chamfer past the end face must be refused");
            assert!(
                matches!(&error, OperationsError::InvalidInput { reason }
                    if reason.contains("chamfer setback does not fit")),
                "chamfer {d} at {shift:?}: {error}"
            );
            assert_eq!(solid_faces(&t, s).unwrap(), faces);
            assert_eq!(solid_edges(&t, s).unwrap(), edges);
            assert!(validate_solid(&t, s).unwrap().is_valid());
            assert_eq!(
                solid_volume(&t, s, 0.01).unwrap().to_bits(),
                before.to_bits()
            );
            assert_eq!(
                class(&t, s, at(shift, -1.9, 60.75, 16.45)),
                PointClassification::Inside
            );
        }
    }
}

/// Control: the opposite top edge's extended line passes clear of the boss,
/// so the extended cutter is kept, at every rung of the ladder.
#[test]
fn edge_clear_of_the_boss_keeps_its_closed_form() {
    for shift in SHIFTS {
        for d in FITTING.into_iter().chain(OVERSIZED) {
            assert_exact_chamfer(shift, 39.0, -1.0, d);
        }
    }
}
