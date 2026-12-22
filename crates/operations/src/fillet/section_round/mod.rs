//! Rounds of a constant section, planned as plane geometry.
//!
//! Along a straight edge between planes and cylinders that run with it, and
//! round a whole circle between surfaces about its axis, a rolling ball never
//! turns: the round is one circle in the section, swept or turned. The
//! engines that march or match pairs of surfaces stop where that circle
//! leaves a face it started on, because an earlier round, a narrow face or
//! the end of a ledge comes first. Read in the section, each of those has a
//! closed-form answer ([`plan`]).
//!
//! This is the last attempt of the fillet cascade, tried only once every
//! engine has refused, so it changes no fillet that is built without it. It
//! declines, and the engines' own refusal stands, unless every edge named
//! has such a section, a ball fits each, every face the rounds touch is
//! known exactly, and nothing else of the body is within reach.

mod apply;
mod body;
mod clear;
mod outline;
mod plan;

use remus_blend::{BlendEngine, BlendResult};
use remus_math::tolerance::Tolerance;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::solid::SolidId;

use body::Body;
use plan::Planner;

/// Round `edges`, each a straight edge or a whole circle of one section.
/// `None` when the section cannot be read or the ball does not fit it; the
/// caller owns the transaction and every check of the result.
pub fn section_round(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
) -> Option<BlendResult> {
    let linear = Tolerance::new().linear;
    (radius > 10.0 * linear).then_some(())?;
    let planned = {
        let body = Body::about(topo, solid, *edges.first()?, linear)?;
        let rounds = Planner {
            section: &body,
            named: edges,
            radius,
            linear,
        }
        .rounds()?;
        for round in &rounds {
            clear::proven(&body, solid, round)?;
        }
        apply::Planned::new(&body, rounds)?
    };
    let built = apply::built(topo, solid, planned)?;
    Some(BlendResult {
        solid: built.solid,
        succeeded: edges.to_vec(),
        failed: Vec::new(),
        is_partial: false,
        skipped: Vec::new(),
        engine: BlendEngine::RollingBall,
        face_origins: Some(built.origins),
    })
}
