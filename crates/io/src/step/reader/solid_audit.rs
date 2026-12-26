//! What a solid just built says against itself.
//!
//! The reader builds each face as the file states it. Two contradictions
//! between faces survive that and change what the body measures, though
//! every face on its own is well formed:
//!
//! - the shell of a solid is not closed: a face is missing, or two faces
//!   that should meet do not. The body encloses nothing, and its volume
//!   depends on where it stands;
//! - a face's normal points into the material. ISO 10303-42 asks for the
//!   opposite of every face of a `CLOSED_SHELL`, and a writer that sets one
//!   `ADVANCED_FACE.same_sense` wrong leaves every edge used once each way,
//!   so nothing else in the import can see it, while the volume counts the
//!   face with the wrong sign. The same check finds a shell written inside
//!   out as a whole and a void wound outward.
//!
//! Both are reported ([`StepImportDiagnostic::ShellNotClosed`],
//! [`StepImportDiagnostic::FaceNormalsInward`]) and neither is repaired: the
//! solid imports exactly as before.

use std::collections::{HashMap, HashSet};

use remus_math::vec::Point3;
use remus_operations::face_sense::inward_faces;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use super::{IoError, StepBuilder, StepImportDiagnostic};

/// Boundary uses and control points one body may cost the audit. Each is
/// sampled or projected a bounded number of times, so this caps the time a
/// hostile file can spend there; a larger body is imported unaudited.
const MAX_AUDIT_WORK: usize = 1 << 21;

impl StepBuilder<'_> {
    /// Report an open shell or inward face normals of the solid just built
    /// from `brep_id`.
    pub(super) fn audit_solid(&mut self, brep_id: u64, solid_id: SolidId) -> Result<(), IoError> {
        let faces = solid_faces(self.topo, solid_id)?;
        let mut uses: HashMap<EdgeId, usize> = HashMap::new();
        let mut work = 0usize;
        for &face_id in &faces {
            let face = self.topo.face(face_id)?;
            if let FaceSurface::Nurbs(surface) = face.surface() {
                work = work.saturating_add(surface.control_points().iter().map(Vec::len).sum());
            }
            for &loop_id in face.boundary_loops() {
                for &coedge_id in self.topo.face_loop(loop_id)?.coedges() {
                    let edge = self.topo.coedge(coedge_id)?.edge();
                    *uses.entry(edge).or_default() += 1;
                    work = work.saturating_add(match self.topo.edge(edge)?.curve() {
                        EdgeCurve::NurbsCurve(curve) => curve.control_points().len(),
                        _ => 1,
                    });
                }
            }
        }
        if work > MAX_AUDIT_WORK {
            return Ok(());
        }
        let free: Vec<EdgeId> = uses
            .iter()
            .filter(|&(_, &count)| count == 1)
            .map(|(&edge, _)| edge)
            .collect();
        if !free.is_empty() {
            let unmatched = self.edges_without_a_twin(&free)?;
            if !unmatched.is_empty() {
                self.diagnostics.push(StepImportDiagnostic::ShellNotClosed {
                    solid_entity: brep_id,
                    edge_curve_entity: self.lowest_edge_curve(&unmatched),
                    open_edge_count: unmatched.len(),
                });
                // Rays leave an open body through the gap, so their parity
                // says nothing about its normals.
                return Ok(());
            }
        }
        let found = inward_faces(self.topo, solid_id)?;
        let inward: HashSet<FaceId> = found.inward.iter().copied().collect();
        if let Some(&(face_entity, face)) = self
            .built_faces
            .iter()
            .filter(|(_, face)| inward.contains(face))
            .min_by_key(|(entity, _)| *entity)
        {
            self.diagnostics
                .push(StepImportDiagnostic::FaceNormalsInward {
                    solid_entity: brep_id,
                    face_entity,
                    edge_curve_entity: self.lowest_edge_curve(&self.face_edges(face)?),
                    inward_face_count: found.inward.len(),
                    face_count: faces.len(),
                });
        }
        Ok(())
    }

    /// The edges of `free` that no other edge of `free` lies on: same ends
    /// in either order and same middle, within the edges' own tolerances.
    /// A shell whose faces were written without shared edges is closed all
    /// the same where every such edge has its twin.
    fn edges_without_a_twin(&self, free: &[EdgeId]) -> Result<Vec<EdgeId>, IoError> {
        struct Span {
            edge: EdgeId,
            ends: [Point3; 2],
            middle: Point3,
            tolerance: f64,
        }
        let mut spans = Vec::with_capacity(free.len());
        for &edge_id in free {
            let edge = self.topo.edge(edge_id)?;
            let start = self.topo.vertex(edge.start())?;
            let end = self.topo.vertex(edge.end())?;
            let (first, last) = edge.domain_with_endpoints(start.point(), end.point());
            spans.push(Span {
                edge: edge_id,
                ends: [start.point(), end.point()],
                middle: edge.curve().evaluate_with_endpoints(
                    f64::midpoint(first, last),
                    start.point(),
                    end.point(),
                ),
                tolerance: edge
                    .effective_tolerance(start.tolerance().max(end.tolerance()))
                    .max(self.model_tolerance_cap),
            });
        }
        spans.sort_by(|a, b| {
            a.middle
                .x()
                .total_cmp(&b.middle.x())
                .then_with(|| a.edge.index().cmp(&b.edge.index()))
        });
        let widest = spans.iter().map(|span| span.tolerance).fold(0.0, f64::max);
        let twins = |a: &Span, b: &Span| {
            let within = |p: Point3, q: Point3| (p - q).length() <= a.tolerance.max(b.tolerance);
            within(a.middle, b.middle)
                && ((within(a.ends[0], b.ends[0]) && within(a.ends[1], b.ends[1]))
                    || (within(a.ends[0], b.ends[1]) && within(a.ends[1], b.ends[0])))
        };
        let mut matched = vec![false; spans.len()];
        for index in 0..spans.len() {
            if matched[index] {
                continue;
            }
            let reach = spans[index].middle.x() + widest;
            let twin = (index + 1..spans.len())
                .take_while(|&other| spans[other].middle.x() <= reach)
                .find(|&other| !matched[other] && twins(&spans[index], &spans[other]));
            if let Some(other) = twin {
                matched[index] = true;
                matched[other] = true;
            }
        }
        Ok(spans
            .iter()
            .zip(matched)
            .filter(|(_, matched)| !matched)
            .map(|(span, _)| span.edge)
            .collect())
    }

    /// The lowest `EDGE_CURVE` entity among `edges`; `0` when the reader
    /// synthesized them all.
    fn lowest_edge_curve(&self, edges: &[EdgeId]) -> u64 {
        let edges: HashSet<EdgeId> = edges.iter().copied().collect();
        self.edge_cache
            .iter()
            .filter(|(_, edge)| edges.contains(edge))
            .map(|(&entity, _)| entity)
            .min()
            .unwrap_or(0)
    }

    /// Every edge that bounds `face`.
    fn face_edges(&self, face: FaceId) -> Result<Vec<EdgeId>, IoError> {
        let mut edges = Vec::new();
        for &loop_id in self.topo.face(face)?.boundary_loops() {
            for &coedge in self.topo.face_loop(loop_id)?.coedges() {
                edges.push(self.topo.coedge(coedge)?.edge());
            }
        }
        Ok(edges)
    }
}
