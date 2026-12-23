//! Rounds and chamfers of a constant section, planned as plane geometry.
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
//!
//! A chamfer's section is simpler still, one straight cut ([`cut`]), and is
//! proved clear and built the same way ([`section_chamfer`]). It too comes
//! last, after every chamfer engine.

mod apply;
mod body;
mod clear;
mod cut;
mod outline;
mod plan;

use remus_blend::{BlendEngine, BlendResult};
use remus_math::tolerance::Tolerance;
use remus_topology::Topology;
use remus_topology::edge::EdgeId;
use remus_topology::face::FaceSurface;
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

/// Chamfer `edges`, each a straight edge or a whole circle of one section,
/// at the straight distances `spans` from the edge along its two faces, in
/// the order the body lists them ([`cut`]).
///
/// A circle between a plane and a cylinder is left to the engines that own
/// such rims, whose refusals say why it does not fit. `None` when the section
/// cannot be read or the cut does not fit it; the caller owns the transaction
/// and every check of the result.
pub fn section_chamfer(
    topo: &mut Topology,
    solid: SolidId,
    edges: &[EdgeId],
    spans: (f64, f64),
) -> Option<BlendResult> {
    let linear = Tolerance::new().linear;
    let spans = [spans.0, spans.1];
    spans
        .iter()
        .all(|&span| span > 10.0 * linear)
        .then_some(())?;
    let planned = {
        let body = Body::about(topo, solid, *edges.first()?, linear)?;
        let cuts = Planner {
            section: &body,
            named: edges,
            radius: spans[0].max(spans[1]),
            linear,
        }
        .cuts(spans)?;
        for cut in &cuts {
            if matches!(body.stand, body::Stand::Turned { .. }) {
                let plain = cut.supports.map(|face| {
                    topo.face(face).map(|face| match face.surface() {
                        FaceSurface::Plane { .. } => 1,
                        FaceSurface::Cylinder(_) => 2,
                        FaceSurface::Nurbs(_)
                        | FaceSurface::Cone(_)
                        | FaceSurface::Sphere(_)
                        | FaceSurface::Torus(_) => 0,
                    })
                });
                (!matches!(plain, [Ok(1), Ok(2)] | [Ok(2), Ok(1)])).then_some(())?;
            }
            clear::proven(&body, solid, cut)?;
        }
        apply::Planned::new(&body, cuts)?
    };
    let built = apply::built(topo, solid, planned)?;
    Some(BlendResult {
        solid: built.solid,
        succeeded: edges.to_vec(),
        failed: Vec::new(),
        is_partial: false,
        skipped: Vec::new(),
        engine: BlendEngine::AnalyticCut,
        face_origins: Some(built.origins),
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use remus_math::curves::Circle3D;
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::explorer::solid_edges;
    use remus_topology::face::{Face, FaceSurface};
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire, WireId};

    use super::{body, section_round};
    use crate::extrude::extrude;
    use remus_topology::Topology;

    fn circle(topo: &mut Topology, x: f64, y: f64, radius: f64) -> WireId {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let circle = Circle3D::new(Point3::new(x, y, 0.0), up, radius).unwrap();
        let start = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        let edge = topo.add_edge(Edge::new(start, start, EdgeCurve::Circle(circle)));
        topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap())
    }

    /// The boundary uses read to round the top rim of a disc of radius 100
    /// with `holes` through it, the nearest `0.8` from the rim, and whether
    /// the round was built.
    fn visits(holes: u32, radius: f64) -> (usize, bool) {
        let mut topo = Topology::new();
        let outer = circle(&mut topo, 0.0, 0.0, 100.0);
        let mut inner = vec![circle(&mut topo, 98.7, 0.0, 0.5)];
        for i in 1..holes {
            let (row, column) = (i / 40, i % 40);
            let (x, y) = (3.0 * f64::from(column), 3.0 * f64::from(row));
            inner.push(circle(&mut topo, x - 58.5, y - 45.0, 0.5));
        }
        let up = Vec3::new(0.0, 0.0, 1.0);
        let plane = FaceSurface::Plane { normal: up, d: 0.0 };
        let face = topo.add_face(Face::new(outer, inner, plane));
        let solid = extrude(&mut topo, face, up, 5.0).unwrap();
        let rim = solid_edges(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|&id| {
                let edge = topo.edge(id).unwrap();
                matches!(edge.curve(), EdgeCurve::Circle(circle)
                    if circle.radius() > 99.0 && circle.center().z() > 4.0)
            })
            .unwrap();
        body::work::taken();
        let built = section_round(&mut topo, solid, &[rim], radius).is_some();
        (body::work::taken(), built)
    }

    /// A cap is read a set number of times, however many holes it has,
    /// whether its rim's round reaches one of them or not.
    #[test]
    fn scaling_a_rim_round_reads_its_cap_a_set_number_of_times() {
        for (radius, builds) in [(2.0, false), (0.5, true)] {
            let (few, built) = visits(100, radius);
            assert_eq!(built, builds);
            let (many, built) = visits(400, radius);
            assert_eq!(built, builds);
            assert!(few >= 100, "{few} uses read");
            assert!(many <= 5 * few, "{many} uses read against {few}");
            assert!(many <= 40 * 400, "{many} uses read");
        }
    }
}
