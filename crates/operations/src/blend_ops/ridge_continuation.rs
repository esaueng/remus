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
//! Capture entire unselected edges before construction. Probes can miss
//! a short overrun, and world-coordinate distance allowances can hide an
//! entire bevel. Require endpoints, carrier and trim to survive together
//! on a result edge. A continuation onto other faces (a previous round,
//! #1517) is left to its engine.

use remus_math::compact_sort::CollectBTreeSet;
use std::collections::BTreeSet;

use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::solid_edges;
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;

use crate::OperationsError;

#[derive(Debug)]
struct Ridge {
    id: EdgeId,
    edge: Edge,
    start: Point3,
    end: Point3,
}

impl Ridge {
    fn preserved_by(&self, edge: &Edge, start: Point3, end: Point3) -> bool {
        let (Ok((a, b)), Ok((c, d))) = (self.edge.strict_domain(), edge.strict_domain()) else {
            return false;
        };
        let forward = self.start == start && self.end == end;
        let reverse = self.start == end && self.end == start;
        if !forward && !reverse {
            return false;
        }
        // The corner rebuild only handles bounded conics. Compare open
        // conics here without changing what the rebuild itself accepts.
        let same = match (self.edge.curve(), edge.curve()) {
            (EdgeCurve::Line, EdgeCurve::Line) => return true,
            (EdgeCurve::Parabola(x), EdgeCurve::Parabola(y)) => {
                x.vertex() == y.vertex()
                    && x.axis_dir() == y.axis_dir()
                    && x.u_axis() == y.u_axis()
                    && x.focal_length().to_bits() == y.focal_length().to_bits()
            }
            (EdgeCurve::Hyperbola(x), EdgeCurve::Hyperbola(y)) => {
                x.center() == y.center()
                    && x.normal() == y.normal()
                    && x.u_axis() == y.u_axis()
                    && x.v_axis() == y.v_axis()
                    && x.semi_major().to_bits() == y.semi_major().to_bits()
                    && x.semi_minor().to_bits() == y.semi_minor().to_bits()
            }
            (x, y) => crate::chamfer::same_curve(x, y),
        };
        if !same {
            return false;
        }
        (forward && a.to_bits() == c.to_bits() && b.to_bits() == d.to_bits())
            || (reverse && a.to_bits() == d.to_bits() && b.to_bits() == c.to_bits())
    }
}

/// Unselected continuations of the selected ridges.
#[derive(Debug, Default)]
pub struct RidgeContinuations(Vec<Ridge>);

impl RidgeContinuations {
    /// Capture continuations between the same two faces as a selected edge.
    ///
    /// # Errors
    ///
    /// Topology and chain lookups on the input.
    pub fn capture(
        topo: &Topology,
        solid: SolidId,
        edges: &[EdgeId],
    ) -> Result<Self, OperationsError> {
        let mut out = Self::default();
        if edges.is_empty() {
            return Ok(out);
        }
        let chains = remus_blend::g1_chain::g1_chains(topo, solid, edges, Tolerance::new())?;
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
        let selected: BTreeSet<EdgeId> = edges.iter().copied().collect_btree_set();
        let mut seen = BTreeSet::new();
        for chain in chains {
            // Extend in place to avoid a separate bulk sort for pairs of handles.
            let mut ridges = BTreeSet::new();
            ridges.extend(
                chain
                    .iter()
                    .filter(|edge| selected.contains(edge))
                    .filter_map(|&edge| pair(edge)),
            );
            for &edge in &chain {
                if selected.contains(&edge) || !seen.insert(edge) {
                    continue;
                }
                if pair(edge).is_some_and(|faces| ridges.contains(&faces)) {
                    let original = topo.edge(edge)?;
                    out.0.push(Ridge {
                        id: edge,
                        edge: original.clone(),
                        start: topo.vertex(original.start())?.point(),
                        end: topo.vertex(original.end())?.point(),
                    });
                }
            }
        }
        Ok(out)
    }

    /// Whether there is nothing to check.
    pub const fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Refuse any continuation whose whole span cannot be accounted for.
    ///
    /// # Errors
    ///
    /// Unsupported when a continuation is missing, or a topology error.
    pub fn require_kept(
        &self,
        topo: &Topology,
        result: SolidId,
        selected: &[EdgeId],
    ) -> Result<(), OperationsError> {
        let edges = solid_edges(topo, result)?;
        for ridge in &self.0 {
            let mut kept = false;
            for &id in &edges {
                let edge = topo.edge(id)?;
                if ridge.preserved_by(
                    edge,
                    topo.vertex(edge.start())?.point(),
                    topo.vertex(edge.end())?.point(),
                ) {
                    kept = true;
                    break;
                }
            }
            if !kept {
                return Err(OperationsError::Unsupported {
                    operation: "chamfer",
                    reason: format!(
                        "the chamfer of edges {:?} did not preserve edge {}, which continues \
                         their ridge between the same faces past the selection's end; \
                         select the whole tangent chain",
                        selected.iter().map(|e| e.index()).collect::<Vec<_>>(),
                        ridge.id.index()
                    ),
                });
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use remus_math::curves::{Hyperbola3D, Parabola3D};
    use remus_math::vec::Vec3;
    use remus_topology::vertex::Vertex;

    #[test]
    fn an_overrun_before_the_first_probe_does_not_preserve_a_ridge() {
        let mut topo = Topology::new();
        let start = Point3::new(0.0, 0.0, 0.0);
        let end = Point3::new(100.0, 0.0, 0.0);
        let a = topo.add_vertex(Vertex::new(start, 1e-7));
        let b = topo.add_vertex(Vertex::new(end, 1e-7));
        let edge = Edge::new(a, b, EdgeCurve::Line);
        let id = topo.add_edge(edge.clone());
        let ridge = Ridge {
            id,
            edge: edge.clone(),
            start,
            end,
        };
        assert!(ridge.preserved_by(&edge, end, start));
        // A 1-unit chamfer used to probe first at 0.25, missing a 0.1 overrun.
        assert!(!ridge.preserved_by(&edge, Point3::new(0.1, 0.0, 0.0), end));
        let mut malformed = edge;
        malformed.set_trim(Some((0.1, 1.0)));
        assert!(!ridge.preserved_by(&malformed, start, end));
    }

    #[test]
    fn an_unchanged_open_conic_keeps_its_authoritative_trim() {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        for curve in [
            EdgeCurve::Parabola(Parabola3D::new(origin, z, 2.0).unwrap()),
            EdgeCurve::Hyperbola(Hyperbola3D::new(origin, z, 2.0, 1.0).unwrap()),
        ] {
            let mut topo = Topology::new();
            let start = curve.evaluate_with_endpoints(0.0, origin, origin);
            let end = curve.evaluate_with_endpoints(1.0, origin, origin);
            let a = topo.add_vertex(Vertex::new(start, 1e-7));
            let b = topo.add_vertex(Vertex::new(end, 1e-7));
            let mut edge = Edge::new(a, b, curve);
            edge.set_trim(Some((0.0, 1.0)));
            let id = topo.add_edge(edge.clone());
            let ridge = Ridge {
                id,
                edge: edge.clone(),
                start,
                end,
            };
            assert!(ridge.preserved_by(&edge, start, end));
            edge.set_trim(Some((0.1, 1.0)));
            assert!(!ridge.preserved_by(&edge, start, end));
        }
    }

    #[test]
    fn a_translated_box_bevel_is_not_the_original_ridge() {
        use crate::{primitives::make_box, transform::transform_solid};
        use remus_math::mat::Mat4;
        let mut topo = Topology::new();
        let body = make_box(&mut topo, 100.0, 10.0, 10.0).unwrap();
        let id = solid_edges(&topo, body)
            .unwrap()
            .into_iter()
            .find(|&id| {
                let edge = topo.edge(id).unwrap();
                let x = topo.vertex(edge.start()).unwrap().point().x();
                let y = topo.vertex(edge.end()).unwrap().point().x();
                (x - y).abs() > 99.0
            })
            .unwrap();
        let edge = topo.edge(id).unwrap().clone();
        let result = crate::chamfer::chamfer(&mut topo, body, &[id], 0.01).unwrap();
        // Build at the origin so unrelated cutter refusals at large
        // translations cannot satisfy this test.
        let shift = Mat4::translation(1.0e12, 0.0, 0.0);
        let mut original = topo.clone();
        transform_solid(&mut original, body, &shift).unwrap();
        transform_solid(&mut topo, result, &shift).unwrap();
        let start = original.vertex(edge.start()).unwrap().point();
        let end = original.vertex(edge.end()).unwrap().point();
        let protected = RidgeContinuations(vec![Ridge {
            id,
            edge,
            start,
            end,
        }]);
        protected.require_kept(&original, body, &[]).unwrap();
        assert!(matches!(
            protected.require_kept(&topo, result, &[]),
            Err(OperationsError::Unsupported { .. })
        ));
    }
}
