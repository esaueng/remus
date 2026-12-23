//! Rounds along the edges of a flat cap, joined at its corners in closed form.
//!
//! Where walls stand square on a flat face, the rounds along its edges are
//! read in that face's plan: at every depth each round is its edge moved into
//! the cap, so where two of them meet, or where the wall at the end of a run
//! cuts one, is where two lines or circles cross ([`corner`]). The rolling
//! engines build the turns that run on smoothly and the square ones; between
//! those, a turn of a hair to nearly a half turn, or one between arcs, has the
//! same answer and is built here.
//!
//! Rounds of one convexity whose corner keeps its upright edge are trimmed
//! against each other (a mitre), whichever way the cap turns there. Nothing
//! is built unless the plan is proven simple at every depth and the rest of
//! the body clear of the rounds ([`clear`]).
//!
//! This is the last attempt of the mitred cascade, tried only once every
//! engine has refused.

mod apply;
mod clear;
mod corner;
mod gap;
mod read;
#[cfg(test)]
mod tests;

use remus_blend::{BlendEngine, BlendFaceOrigins, BlendResult};
use remus_math::det_hash::DetHashSet;
use remus_math::tolerance::Tolerance;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::explorer::edge_to_face_map;
use remus_topology::solid::SolidId;

use read::Cap;

/// Round `edges`, each on a flat cap of the body with walls square to it.
/// `None` when some edge has no such cap or its round is not proven; the
/// caller owns the transaction and every check of the result.
pub fn cap_rims(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
) -> Option<BlendResult> {
    let tolerance = Tolerance::new();
    let linear = tolerance.linear;
    (radius > 10.0 * linear).then_some(())?;
    // A round runs the whole of its edge's chain, as every engine's does.
    let run = remus_blend::g1_chain::expand_g1_chain(topo, solid, edges, tolerance).ok()?;
    // The chain leaves out an edge that is not on the body's outer shell; one
    // the caller named is not rounded then, whatever becomes of the others.
    (!edges.is_empty() && edges.iter().all(|edge| run.contains(edge))).then_some(())?;
    let edges = &run;
    let mut left: DetHashSet<EdgeId> = edges.iter().copied().collect();
    let mut body = solid;
    let mut origins: Option<BlendFaceOrigins> = None;
    // One cap at a time, each read from the body the last one left.
    while let Some(&first) = edges.iter().find(|edge| left.contains(edge)) {
        remus_blend::governor::checkpoint().ok()?;
        let beside = edge_to_face_map(topo, body).ok()?;
        let faces = beside.get(&first.index())?.clone();
        let cap = faces.into_iter().find_map(|face| {
            let cap = Cap::read(topo, body, face, &left, radius, linear)?;
            let proven = clear::proven(topo, body, &cap, radius, linear);
            if proven.is_none() {
                log::debug!("cap rim: the rounds on {face:?} are not proven clear");
            }
            proven.map(|()| cap)
        })?;
        let (next, made) = apply::built(topo, body, &cap, radius, linear)?;
        for side in cap.sides.iter().filter(|side| side.named) {
            left.remove(&side.edge);
        }
        origins = Some(match origins {
            Some(before) => before.then(&made)?,
            None => made,
        });
        body = next;
    }
    Some(BlendResult {
        solid: body,
        succeeded: edges.clone(),
        failed: Vec::new(),
        is_partial: false,
        skipped: Vec::new(),
        engine: BlendEngine::RollingBall,
        face_origins: Some(origins?),
    })
}
