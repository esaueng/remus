//! The rim band check of the fillet setback guard (#2129) on a rim split
//! into many arcs: a cylinder whose top rim is cut into `n` equal arcs, every
//! arc selected. The band depends on the rim, its wall and the radius alone,
//! so it is read once however many arcs are named, and the read answers to
//! the blend governor's cancellation. The counters are deterministic; no
//! assertion depends on time.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::TAU;

use remus_math::MathError;
use remus_math::context::CancellationToken;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::{solid_edges, solid_faces};
use remus_topology::solid::SolidId;
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

use super::{RIM_BAND_READS, reject_blend_into_hole};
use crate::OperationsError;
use crate::primitives::make_cylinder;

/// An r8 cylinder 45 tall whose top rim is `n` equal arcs.
fn cylinder_with_split_rim(topo: &mut Topology, n: usize) -> (SolidId, Vec<EdgeId>) {
    let solid = make_cylinder(topo, 8.0, 45.0).unwrap();
    let rim = solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&e| {
            matches!(topo.edge(e).unwrap().curve(), EdgeCurve::Circle(c)
                if (c.center().z() - 45.0).abs() < 1e-9)
        })
        .unwrap();
    let edge = topo.edge(rim).unwrap();
    let EdgeCurve::Circle(circle) = edge.curve() else {
        unreachable!()
    };
    let circle = circle.clone();
    let start = edge.start();
    let t0 = circle.project(topo.vertex(start).unwrap().point());
    let mut vertices: Vec<VertexId> = vec![start];
    #[allow(clippy::cast_precision_loss)]
    let at = |k: usize| t0 + TAU * k as f64 / n as f64;
    for k in 1..n {
        vertices.push(topo.add_vertex(Vertex::new(circle.evaluate(at(k)), 1e-7)));
    }
    vertices.push(start);
    let chain: Vec<OrientedEdge> = (0..n)
        .map(|k| {
            let mut arc = Edge::new(
                vertices[k],
                vertices[k + 1],
                EdgeCurve::Circle(circle.clone()),
            );
            arc.set_trim(Some((at(k), at(k + 1))));
            OrientedEdge::new(topo.add_edge(arc), true)
        })
        .collect();
    for face_id in solid_faces(topo, solid).unwrap() {
        let wire_id = topo.face(face_id).unwrap().outer_wire();
        let wire = topo.wire(wire_id).unwrap();
        if !wire.edges().iter().any(|use_| use_.edge() == rim) {
            continue;
        }
        let mut uses = Vec::new();
        for use_ in wire.edges() {
            if use_.edge() != rim {
                uses.push(*use_);
            } else if use_.is_forward() {
                uses.extend_from_slice(&chain);
            } else {
                uses.extend(
                    chain
                        .iter()
                        .rev()
                        .map(|arc| OrientedEdge::new(arc.edge(), false)),
                );
            }
        }
        let rewritten = topo.add_wire(Wire::new(uses, wire.is_closed()).unwrap());
        let inner = topo.face(face_id).unwrap().inner_wires().to_vec();
        topo.set_face_boundary_wires(face_id, rewritten, inner)
            .unwrap();
    }
    (solid, chain.iter().map(OrientedEdge::edge).collect())
}

/// Live arena content, as the governed fillet tests read it: a rolled-back
/// engine attempt keeps the slots it allocated retired (so no stale handle
/// aliases a later entity), which a whole-arena image counts as a change.
fn live_state(topo: &Topology) -> String {
    let loops: Vec<_> = topo
        .faces()
        .iter()
        .flat_map(|(_, face)| face.boundary_loops())
        .map(|id| topo.face_loop(*id).unwrap())
        .collect();
    let uses: Vec<_> = loops
        .iter()
        .flat_map(|loop_| loop_.coedges())
        .map(|id| topo.coedge(*id).unwrap())
        .collect();
    format!(
        "{:?}{:?}{:?}{:?}{:?}{:?}{:?}{:?}{:?}{:?}",
        topo.vertices().iter().collect::<Vec<_>>(),
        topo.edges().iter().collect::<Vec<_>>(),
        topo.wires().iter().collect::<Vec<_>>(),
        topo.faces().iter().collect::<Vec<_>>(),
        topo.shells().iter().collect::<Vec<_>>(),
        topo.solids().iter().collect::<Vec<_>>(),
        loops,
        uses,
        topo.attributes(),
        topo.journal().entries()
    )
}

fn reads() -> usize {
    RIM_BAND_READS.with(std::cell::Cell::get)
}

/// One band read per rim, whether the rim is four arcs or 512, and it is
/// clear: a plain cylinder has no boundary in the band.
#[test]
fn a_rim_of_many_arcs_is_read_once() {
    for n in [4, 64, 512] {
        let mut topo = Topology::new();
        let (solid, arcs) = cylinder_with_split_rim(&mut topo, n);
        assert_eq!(arcs.len(), n);
        let before = reads();
        reject_blend_into_hole(&topo, solid, &arcs, 0.5).unwrap();
        assert_eq!(reads() - before, 1, "{n} arcs read once");
        // Any one arc reads the whole rim, once.
        let before = reads();
        reject_blend_into_hole(&topo, solid, &arcs[n / 2..=n / 2], 0.5).unwrap();
        assert_eq!(reads() - before, 1, "{n} arcs, one selected");
    }
}

/// A cancelled run stops at the guard before reading the band, with the
/// typed refusal.
#[test]
fn a_cancelled_run_stops_before_the_band_read() {
    let mut topo = Topology::new();
    let (solid, arcs) = cylinder_with_split_rim(&mut topo, 512);
    let token = CancellationToken::new();
    token.cancel();
    let before = reads();
    let run = remus_blend::governor::governed(Some(token), usize::MAX, || {
        reject_blend_into_hole(&topo, solid, &arcs, 0.5)
    });
    assert!(
        matches!(
            run.result,
            Err(OperationsError::Blend(remus_blend::BlendError::Math(
                MathError::Cancelled
            )))
        ),
        "{:?}",
        run.result.err()
    );
    assert_eq!(reads(), before, "no band read after cancellation");
}

/// A governed fillet of every arc with no walker steps allowed (the
/// reported live-edit setting) is refused with the topology restored, and
/// not by the band check: the plain cylinder's band is clear. Every guard
/// the cascade runs reads the rim's band once, so the reads stay a small
/// constant however many arcs the rim has.
#[test]
fn a_spent_budget_on_a_rim_of_many_arcs_refuses_and_restores() {
    use remus_math::context::{OperationContext, WorkBudgets};

    let mut counts = Vec::new();
    for n in [64, 512] {
        let mut topo = Topology::new();
        let (solid, arcs) = cylinder_with_split_rim(&mut topo, n);
        let before = live_state(&topo);
        let context =
            OperationContext::new().with_budgets(WorkBudgets::new().with_blend_walk_steps(0));
        let reads_before = reads();
        let error = super::fillet_cascade_with_context(&mut topo, solid, &arcs, 0.5, &context)
            .err()
            .expect("refused");
        counts.push(reads() - reads_before);
        assert!(
            !matches!(
                error,
                OperationsError::Blend(remus_blend::BlendError::CliffEncountered { .. })
            ),
            "{n} arcs: {error:?}"
        );
        assert_eq!(live_state(&topo), before, "{n} arcs restored");
    }
    // The walking attempt's guard and the rolling-ball fallback's guard.
    assert_eq!(counts, [2, 2], "reads independent of the arc count");
}
