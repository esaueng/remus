//! A chamfer must leave the rest of its ridge alone (#2443).
//!
//! A ridge between two faces can be split into several edges by vertices
//! where nothing turns: a boss tangent to a block side leaves a vertex on the
//! block's top edge, and the edges either side of it run on in one straight
//! line between the same two faces. A chamfer of one of those edges ends
//! inside the ridge, and an engine that cuts with an unbounded tool (the
//! analytic prism cutter extended across the body) bevels the whole ridge,
//! edges nobody selected among them, and still returns a valid solid.
//!
//! [`RidgeContinuations`] names, before the chamfer runs, the unselected
//! edges of the selection's tangent chains that lie between the same two
//! faces as a selected edge, and samples points along each, densely near its
//! ends, where a bevel that runs past the selection's end shows first. A
//! chamfer that leaves those edges sharp leaves every sample on its result's
//! boundary; [`RidgeContinuations::require_kept`] refuses a result that moved
//! any of them, so the caller restores its input and the request is answered
//! with a refusal instead of a bevel along edges it did not name.
//!
//! A tangent continuation onto other faces, such as a straight edge running
//! into an earlier round's arc, is where the ridge ends; how a bevel runs out
//! there is its engine's own construction and is not judged here.

use std::collections::BTreeSet;

use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;

use crate::OperationsError;

/// Fractions of an edge's length sampled away from its ends.
const INTERIOR: [f64; 3] = [0.25, 0.5, 0.75];

/// Multiples of the chamfer distance, measured from each end of an edge,
/// sampled where they fall inside its first half.
const NEAR_END: [f64; 4] = [0.25, 0.5, 1.0, 2.0];

/// Points on the unselected continuations of a chamfer selection's ridges.
#[derive(Debug, Default)]
pub struct RidgeContinuations {
    /// Each sample with the input edge it lies on.
    samples: Vec<(EdgeId, Point3)>,
}

impl RidgeContinuations {
    /// Sample the unselected edges of `edges`' tangent chains that lie
    /// between the same two faces as a selected edge of that chain.
    ///
    /// Empty (and so never refusing) when there is no such edge, when the
    /// chain expansion is refused, or when `distance` is not a positive
    /// number.
    ///
    /// # Errors
    ///
    /// Topology lookups on the input.
    pub fn sample(
        topo: &Topology,
        solid: SolidId,
        edges: &[EdgeId],
        distance: f64,
    ) -> Result<Self, OperationsError> {
        let mut out = Self::default();
        if edges.is_empty() || !distance.is_finite() || distance <= 0.0 {
            return Ok(out);
        }
        let tolerance = Tolerance::new();
        let chains = match remus_blend::g1_chain::g1_chains(topo, solid, edges, tolerance) {
            Ok(chains) => chains,
            Err(error) => {
                log::debug!("ridge continuation check skipped, no tangent chains: {error}");
                return Ok(out);
            }
        };
        let adjacency = topo.build_adjacency(solid)?;
        let pair = |edge: EdgeId| -> Option<[FaceId; 2]> {
            match adjacency.faces_for_edge(edge) {
                &[a, b] if a != b => Some(if a.index() <= b.index() {
                    [a, b]
                } else {
                    [b, a]
                }),
                _ => None,
            }
        };
        let selected: BTreeSet<EdgeId> = edges.iter().copied().collect();
        let mut seen = BTreeSet::new();
        for chain in chains {
            let ridges: BTreeSet<[FaceId; 2]> = chain
                .iter()
                .filter(|edge| selected.contains(edge))
                .filter_map(|&edge| pair(edge))
                .collect();
            for &edge in &chain {
                if selected.contains(&edge) || !seen.insert(edge) {
                    continue;
                }
                if pair(edge).is_some_and(|faces| ridges.contains(&faces)) {
                    out.sample_edge(topo, edge, distance)?;
                }
            }
        }
        Ok(out)
    }

    /// Whether there is nothing to check.
    pub const fn is_empty(&self) -> bool {
        self.samples.is_empty()
    }

    fn sample_edge(
        &mut self,
        topo: &Topology,
        edge_id: EdgeId,
        distance: f64,
    ) -> Result<(), OperationsError> {
        let edge = topo.edge(edge_id)?;
        let start = topo.vertex(edge.start())?.point();
        let end = topo.vertex(edge.end())?.point();
        let (lo, hi) = edge.curve().domain_with_endpoints(start, end);
        // Lines and circles run at constant speed, so a fraction of the
        // domain is that fraction of the length. Other curves are sampled at
        // the interior fractions only.
        let uniform = matches!(edge.curve(), EdgeCurve::Line | EdgeCurve::Circle(_));
        let length = crate::measure::edge_length(topo, edge_id)?;
        let mut fractions: Vec<f64> = INTERIOR.to_vec();
        if uniform && length.is_finite() && length > 0.0 {
            for multiple in NEAR_END {
                let fraction = multiple * distance / length;
                if fraction < 0.5 {
                    fractions.push(fraction);
                    fractions.push(1.0 - fraction);
                }
            }
        }
        for fraction in fractions {
            let point = edge
                .curve()
                .evaluate_with_endpoints(lo + (hi - lo) * fraction, start, end);
            self.samples.push((edge_id, point));
        }
        Ok(())
    }

    /// Refuse `result` unless every sample still lies on its boundary.
    ///
    /// A sharp continuation keeps its points on the faces either side of it;
    /// a bevelled one leaves them in the air (a convex ridge) or buried in
    /// added material (a concave one), a chamfer's setback-scale distance
    /// from the result's boundary. A sample whose distance no face of the
    /// result can certify counts as moved.
    ///
    /// # Errors
    ///
    /// [`OperationsError::Unsupported`] naming the selection and the first
    /// continuation the result moved, or a topology lookup on the result.
    pub fn require_kept(
        &self,
        topo: &Topology,
        result: SolidId,
        selected: &[EdgeId],
    ) -> Result<(), OperationsError> {
        if self.samples.is_empty() {
            return Ok(());
        }
        let faces = solid_faces(topo, result)?;
        let linear = Tolerance::new().linear;
        for &(edge, point) in &self.samples {
            // A kept point lies on its faces up to the rounding of its own
            // coordinates, which far from the origin passes the tolerance.
            let magnitude = point.x().abs().max(point.y().abs()).max(point.z().abs());
            let on = linear.max(64.0 * f64::EPSILON * magnitude);
            let kept = faces.iter().any(|&face| {
                matches!(
                    remus_check::distance::point_to_face(topo, point, face),
                    Ok(Some((distance, _))) if distance <= on
                )
            });
            if !kept {
                return Err(OperationsError::Unsupported {
                    operation: "chamfer",
                    reason: format!(
                        "the chamfer of edges {:?} also bevelled edge {}, which continues \
                         their ridge between the same faces past the selection's end; \
                         select the whole tangent chain",
                        selected.iter().map(|e| e.index()).collect::<Vec<_>>(),
                        edge.index()
                    ),
                });
            }
        }
        Ok(())
    }
}
