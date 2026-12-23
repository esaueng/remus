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
//!
//! Review of #2487: an end the cutter reads as unbounded lets one continuous
//! bevel run on past it. The end face split into two coplanar faces, both
//! at the edge's end, read as no end face, and the oversized chamfers came
//! back with the rim taken (482.3 removed at 4.1875 against the box edge's
//! 385.8); now every planar end face facing away bounds the chip. A ridge
//! split by a tangent boss (block-boss seeds 89 and 882) ended its pieces
//! at a vertex with no end face: one piece selected came back with the
//! other bevelled and, past rung 2, the boss cut; now the chip stops where
//! the selection does, and the whole chain still chamfers.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_blend::BlendEngine;
use remus_math::compact_sort::CompactSort;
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
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::face::Face;
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::wire::{OrientedEdge, Wire};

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
    seed_376(t, shift)
}

fn seed_376(t: &mut Topology, shift: [f64; 3]) -> SolidId {
    let body = make_box(t, 41.0, 44.0, 16.5).unwrap();
    transform_solid(t, body, &Mat4::translation(-2.0, 9.0, 0.0)).unwrap();
    let post = make_cylinder(t, 14.0, 16.5).unwrap();
    transform_solid(t, post, &Mat4::translation(12.0, 60.75, 0.0)).unwrap();
    let fused = fuse_solids(t, &[body, post]).unwrap();
    unify_faces_checked(t, fused).unwrap();
    transform_solid(t, fused, &Mat4::translation(shift[0], shift[1], shift[2])).unwrap();
    fused
}

/// The seed 376 part with the end face at `y = 53` that holds the top
/// edge's end `(x0, 53, 16.5)` split along its diagonal from that end, so
/// two coplanar faces meet the edge's end besides its supports.
fn split_part(t: &mut Topology, shift: [f64; 3], x0: f64) -> SolidId {
    let body = seed_376(t, shift);
    let corner = at(shift, x0, 53.0, 16.5);
    let start = |t: &Topology, oriented: &OrientedEdge| {
        let edge = t.edge(oriented.edge()).unwrap();
        if oriented.is_forward() {
            edge.start()
        } else {
            edge.end()
        }
    };
    let strips: Vec<_> = solid_faces(t, body)
        .unwrap()
        .into_iter()
        .filter(|&f| {
            let data = t.face(f).unwrap();
            data.effective_plane_normal()
                .is_some_and(|n| (n.y() - 1.0).abs() < 1e-12)
                && t.wire(data.outer_wire())
                    .unwrap()
                    .edges()
                    .iter()
                    .any(|o| (t.vertex(start(t, o)).unwrap().point() - corner).length() < 1e-9)
        })
        .collect();
    let [strip] = strips.as_slice() else {
        panic!("one end face at {corner:?}: {strips:?}");
    };
    let data = t.face(*strip).unwrap().clone();
    assert!(data.inner_wires().is_empty());
    let edges = t.wire(data.outer_wire()).unwrap().edges().to_vec();
    let n = edges.len();
    let point = |t: &Topology, i: usize| t.vertex(start(t, &edges[i])).unwrap().point();
    let from = (0..n)
        .find(|&i| (point(t, i) - corner).length() < 1e-9)
        .unwrap();
    let to = (0..n)
        .max_by(|&i, &j| {
            (point(t, i) - corner)
                .length()
                .total_cmp(&(point(t, j) - corner).length())
        })
        .unwrap();
    assert_eq!(n, 4, "a rectangular strip");
    assert_eq!((to + n - from) % n, 2, "the far corner is diagonal");
    let diagonal = t.add_edge(Edge::new(
        start(t, &edges[from]),
        start(t, &edges[to]),
        EdgeCurve::Line,
    ));
    let half = |a: usize, b: usize, forward: bool| {
        let mut wire: Vec<_> = (0..n)
            .map(|k| edges[(a + k) % n])
            .take((b + n - a) % n)
            .collect();
        wire.push(OrientedEdge::new(diagonal, forward));
        wire
    };
    let mut halves = Vec::new();
    for wire in [half(from, to, false), half(to, from, true)] {
        let wire = t.add_wire(Wire::new(wire, true).unwrap());
        let mut face = Face::new(wire, Vec::new(), data.surface().clone());
        face.set_reversed(data.is_reversed());
        halves.push(t.add_face(face));
    }
    let shell = t.solid(body).unwrap().outer_shell();
    let mut faces: Vec<_> = t
        .shell(shell)
        .unwrap()
        .faces()
        .iter()
        .copied()
        .filter(|f| f != strip)
        .collect();
    faces.extend(halves);
    let inner = t.solid(body).unwrap().inner_shells().to_vec();
    let shell = t.add_shell(Shell::new(faces).unwrap());
    let split = t.add_solid(Solid::new(shell, inner));
    assert!(validate_solid(t, split).unwrap().is_valid());
    let at_corner = solid_faces(t, split)
        .unwrap()
        .into_iter()
        .filter(|&f| {
            let data = t.face(f).unwrap();
            data.effective_plane_normal()
                .is_some_and(|n| (n.y() - 1.0).abs() < 1e-12)
                && t.wire(data.outer_wire())
                    .unwrap()
                    .edges()
                    .iter()
                    .any(|o| (t.vertex(start(t, o)).unwrap().point() - corner).length() < 1e-9)
        })
        .count();
    assert_eq!(at_corner, 2, "two coplanar end faces at the edge's end");
    split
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
    assert_exact_chamfer_of(part, shift, x0, inward, d);
}

fn assert_exact_chamfer_of(
    build: impl Fn(&mut Topology, [f64; 3]) -> SolidId,
    shift: [f64; 3],
    x0: f64,
    inward: f64,
    d: f64,
) {
    let mut t = Topology::new();
    let s = build(&mut t, shift);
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
    assert_oversized_refused(part);
}

fn assert_oversized_refused(build: impl Fn(&mut Topology, [f64; 3]) -> SolidId) {
    for shift in SHIFTS {
        for d in OVERSIZED {
            let mut t = Topology::new();
            let s = build(&mut t, shift);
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

/// The end face at `y = 53` split into two coplanar faces at the selected
/// edge's end bounds the chip as the whole face does: fitting chamfers keep
/// their closed form, oversized ones the typed refusal with the input
/// unchanged (before the review fix they removed 482.3, 1403.9 and 3714.2
/// with the rim taken).
#[test]
fn split_end_face_bounds_the_chip_as_the_whole_face_does() {
    let split = |t: &mut Topology, shift| split_part(t, shift, -2.0);
    for shift in SHIFTS {
        for d in FITTING {
            assert_exact_chamfer_of(split, shift, -2.0, 1.0, d);
        }
    }
    assert_oversized_refused(split);
}

/// Control: the clear edge's end face split the same way still lets the
/// extended cutter build every rung.
#[test]
fn split_end_face_on_the_clear_edge_still_builds() {
    let split = |t: &mut Topology, shift| split_part(t, shift, 39.0);
    for shift in SHIFTS {
        for d in FITTING.into_iter().chain(OVERSIZED) {
            assert_exact_chamfer_of(split, shift, 39.0, -1.0, d);
        }
    }
}

/// A block with a boss tangent to one side, which splits that side's ridge
/// at the tangent point (block-boss seeds 89 and 882).
struct SplitRidge {
    block_min: [f64; 2],
    size: [f64; 3],
    center: [f64; 2],
    radius: f64,
    height: f64,
    /// `(y, z)` of the split ridge, which runs along `x`.
    ridge: [f64; 2],
    rungs: [f64; 6],
    /// A boss point just past the ridge's `x_max` end, which the bevel plane
    /// extended over the larger rungs takes.
    boss: [f64; 3],
}

const SEED_89: SplitRidge = SplitRidge {
    block_min: [-7.0, -3.0],
    size: [53.0, 69.0, 26.0],
    center: [42.0, 57.75],
    radius: 8.25,
    height: 26.0,
    ridge: [66.0, 26.0],
    rungs: [0.34375, 0.65625, 1.25, 2.46875, 4.125, 6.59375],
    boss: [46.3, 64.0, 25.9],
};

const SEED_882: SplitRidge = SplitRidge {
    block_min: [-7.0, 7.5],
    size: [33.0, 37.5, 33.5],
    center: [23.0, 15.0],
    radius: 7.5,
    height: 19.5,
    ridge: [7.5, 0.0],
    rungs: [0.3125, 0.59375, 1.125, 2.25, 3.75, 6.0],
    boss: [26.3, 8.4, 0.1],
};

fn split_ridge_part(t: &mut Topology, p: &SplitRidge) -> (SolidId, EdgeId, EdgeId) {
    let body = make_box(t, p.size[0], p.size[1], p.size[2]).unwrap();
    transform_solid(
        t,
        body,
        &Mat4::translation(p.block_min[0], p.block_min[1], 0.0),
    )
    .unwrap();
    let post = make_cylinder(t, p.radius, p.height).unwrap();
    transform_solid(t, post, &Mat4::translation(p.center[0], p.center[1], 0.0)).unwrap();
    let fused = fuse_solids(t, &[body, post]).unwrap();
    unify_faces_checked(t, fused).unwrap();
    let mut pieces: Vec<(f64, EdgeId)> = solid_edges(t, fused)
        .unwrap()
        .into_iter()
        .filter_map(|id| {
            let e = t.edge(id).unwrap();
            let a = t.vertex(e.start()).unwrap().point();
            let b = t.vertex(e.end()).unwrap().point();
            let on = |q: Point3| (q.y() - p.ridge[0]).abs() + (q.z() - p.ridge[1]).abs() < 1e-9;
            (matches!(e.curve(), EdgeCurve::Line) && on(a) && on(b)).then(|| (a.x().min(b.x()), id))
        })
        .collect();
    pieces.compact_sort_by(|a, b| a.0.total_cmp(&b.0));
    let [(_, long), (_, short)] = pieces.as_slice() else {
        panic!("the ridge is split once: {pieces:?}");
    };
    (fused, *short, *long)
}

/// One piece of the split ridge is refused at every rung, with equal and
/// unequal setbacks, the input unchanged; before the review fix the long
/// piece came back with the short one bevelled at every rung and, from rung
/// 2 on, the boss cut past the ridge's end. The whole chain removes its
/// closed form `½ d₁ d₂ L` at every rung, the boss untouched.
#[test]
fn one_piece_of_a_split_ridge_stays_on_the_selection() {
    for p in [&SEED_89, &SEED_882] {
        for d in p.rungs {
            for d2 in [d, 0.75 * d] {
                for piece in 0..2 {
                    let mut t = Topology::new();
                    let (s, short, long) = split_ridge_part(&mut t, p);
                    let edge = [short, long][piece];
                    let faces = solid_faces(&t, s).unwrap();
                    let edges = solid_edges(&t, s).unwrap();
                    let volume = solid_volume(&t, s, 0.001).unwrap();
                    match chamfer_v2(&mut t, s, &[edge], d, d2) {
                        Ok(result) => panic!(
                            "piece {piece} at {d}/{d2} built through {:?}",
                            result.engine
                        ),
                        Err(
                            OperationsError::ChamferTangentChainRequired { .. }
                            | OperationsError::InvalidInput { .. },
                        ) => {}
                        Err(other) => panic!("piece {piece} at {d}/{d2}: {other}"),
                    }
                    assert_eq!(solid_faces(&t, s).unwrap(), faces);
                    assert_eq!(solid_edges(&t, s).unwrap(), edges);
                    assert_eq!(
                        solid_volume(&t, s, 0.001).unwrap().to_bits(),
                        volume.to_bits()
                    );
                }
                let mut t = Topology::new();
                let (s, short, long) = split_ridge_part(&mut t, p);
                let volume = solid_volume(&t, s, 0.001).unwrap();
                let result = chamfer_v2(&mut t, s, &[short, long], d, d2)
                    .unwrap_or_else(|e| panic!("the whole chain at {d}/{d2}: {e}"));
                assert!(validate_solid(&t, result.solid).unwrap().is_valid());
                let removed = volume - solid_volume(&t, result.solid, 0.001).unwrap();
                let expected = 0.5 * d * d2 * p.size[0];
                assert!(
                    (removed - expected).abs() <= 1e-6 * expected.max(1.0),
                    "the whole chain at {d}/{d2} removed {removed}, expected {expected}"
                );
                let boss = Point3::new(p.boss[0], p.boss[1], p.boss[2]);
                assert_eq!(class(&t, result.solid, boss), PointClassification::Inside);
            }
        }
    }
}
