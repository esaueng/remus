// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Built-in pipeline operators.
//!
//! These wrap the analysis/fix/upgrade functions as [`super::operator::HealOperator`]
//! implementations for use in [`super::process::HealProcess`] pipelines.

use remus_topology::Topology;
use remus_topology::solid::SolidId;

use super::operator::HealOperator;
use super::registry::OperatorRegistry;
use crate::HealError;
use crate::context::HealContext;
use crate::fix::FixResult;
use crate::fix::config::FixConfig;

/// The outer shell followed by every cavity shell, in solid order.
fn solid_shells(
    topo: &Topology,
    solid_id: SolidId,
) -> Result<Vec<remus_topology::shell::ShellId>, HealError> {
    let solid = topo.solid(solid_id)?;
    Ok(std::iter::once(solid.outer_shell())
        .chain(solid.inner_shells().iter().copied())
        .collect())
}

/// Register all built-in operators into a registry.
pub fn register_builtins(registry: &mut OperatorRegistry) {
    registry.register("fix_shape", Box::new(FixShapeOp));
    registry.register("unify_same_domain", Box::new(UnifySameDomainOp));
    registry.register("direct_faces", Box::new(DirectFacesOp));
    registry.register("same_parameter", Box::new(SameParameterOp));
    registry.register("merge_vertices", Box::new(MergeVerticesOp));
    registry.register("drop_small_edges", Box::new(DropSmallEdgesOp));
    registry.register("drop_small_faces", Box::new(DropSmallFacesOp));
    registry.register("remove_internal_wires", Box::new(RemoveInternalWiresOp));
    registry.register("sew_shells", Box::new(SewShellsOp));
    registry.register("split_common_vertex", Box::new(SplitCommonVertexOp));
    registry.register("convert_to_bspline", Box::new(ConvertToBSplineOp));
    registry.register("convert_to_elementary", Box::new(ConvertToElementaryOp));
    registry.register("fix_wireframe", Box::new(FixWireframeOp));
}

/// Full recursive shape fix (solid → shell → face → wire → edge).
#[derive(Debug)]
struct FixShapeOp;

impl HealOperator for FixShapeOp {
    fn name(&self) -> &'static str {
        "fix_shape"
    }

    fn execute(
        &self,
        topo: &mut Topology,
        solid_id: SolidId,
        _ctx: &mut HealContext,
    ) -> Result<(SolidId, FixResult), HealError> {
        let config = FixConfig::default();
        let (new_solid, result) = crate::fix::fix_shape(topo, solid_id, &config)?;
        Ok((new_solid, result))
    }

    fn execute_with_history(
        &self,
        topo: &mut Topology,
        solid_id: SolidId,
        _ctx: &mut HealContext,
    ) -> Result<(SolidId, FixResult, crate::reshape::ReShape), HealError> {
        crate::fix::fix_shape_with_history(topo, solid_id, &FixConfig::default(), None)
    }
}

/// Merge adjacent faces sharing the same surface.
#[derive(Debug)]
struct UnifySameDomainOp;

impl HealOperator for UnifySameDomainOp {
    fn name(&self) -> &'static str {
        "unify_same_domain"
    }

    fn execute(
        &self,
        topo: &mut Topology,
        solid_id: SolidId,
        _ctx: &mut HealContext,
    ) -> Result<(SolidId, FixResult), HealError> {
        let options = crate::upgrade::unify_same_domain::UnifyOptions::default();
        let (new_solid, unify) =
            crate::upgrade::unify_same_domain::unify_same_domain(topo, solid_id, &options)?;
        let mut result = FixResult::changed(
            crate::status::Status::DONE1,
            crate::fix::RepairActionKind::SameDomainFaceUnified,
            unify.faces_merged,
        );
        result.merge(&FixResult::changed(
            crate::status::Status::DONE1,
            crate::fix::RepairActionKind::SameDomainEdgeUnified,
            unify.edges_merged,
        ));
        Ok((new_solid, result))
    }

    fn execute_with_history(
        &self,
        topo: &mut Topology,
        solid_id: SolidId,
        _ctx: &mut HealContext,
    ) -> Result<(SolidId, FixResult, crate::reshape::ReShape), HealError> {
        let (solid, unify, history) =
            crate::upgrade::unify_same_domain::unify_same_domain_with_history(
                topo,
                solid_id,
                &crate::upgrade::unify_same_domain::UnifyOptions::default(),
            )?;
        let mut replacements = crate::reshape::ReShape::new();
        for (sources, targets) in history.face_groups {
            // A disconnected group needs per-region contributors before it can
            // assert which output inherited each source face.
            if let [target] = targets.as_slice() {
                for source in sources {
                    replacements.replace_face(source, *target);
                }
            }
        }
        for (source, targets) in history.face_regions {
            replacements.split_face(source, targets);
        }
        for (sources, target) in history.edge_runs {
            for source in sources {
                replacements.replace_edge(source, target);
            }
        }
        for edge in history.removed_edges {
            replacements.remove_edge(edge);
        }
        for vertex in history.removed_vertices {
            replacements.remove_vertex(vertex);
        }
        let mut report = FixResult::changed(
            crate::status::Status::DONE1,
            crate::fix::RepairActionKind::SameDomainFaceUnified,
            unify.faces_merged,
        );
        report.merge(&FixResult::changed(
            crate::status::Status::DONE1,
            crate::fix::RepairActionKind::SameDomainEdgeUnified,
            unify.edges_merged,
        ));
        Ok((solid, report, replacements))
    }
}

/// Orient all faces so normals point outward.
#[derive(Debug)]
struct DirectFacesOp;

impl HealOperator for DirectFacesOp {
    fn name(&self) -> &'static str {
        "direct_faces"
    }

    fn execute(
        &self,
        topo: &mut Topology,
        solid_id: SolidId,
        ctx: &mut HealContext,
    ) -> Result<(SolidId, FixResult), HealError> {
        let config = FixConfig {
            fix_orientation: crate::fix::FixMode::On,
            ..Default::default()
        };
        // Orientation consistency is per shell: a cavity is propagated from
        // its own seed face, never from the outer shell's.
        let mut result = FixResult::ok();
        for shell_id in solid_shells(topo, solid_id)? {
            result.merge(&crate::fix::shell::fix_shell(topo, shell_id, ctx, &config)?);
        }
        Ok((solid_id, result))
    }
}

/// Fix PCurve/3D curve consistency for all edges.
#[derive(Debug)]
struct SameParameterOp;

impl HealOperator for SameParameterOp {
    fn name(&self) -> &'static str {
        "same_parameter"
    }

    fn execute(
        &self,
        topo: &mut Topology,
        solid_id: SolidId,
        ctx: &mut HealContext,
    ) -> Result<(SolidId, FixResult), HealError> {
        let config = FixConfig {
            fix_same_parameter: crate::fix::FixMode::On,
            ..Default::default()
        };
        let face_ids = remus_topology::explorer::solid_faces(topo, solid_id)?;

        // Call the FACE-AWARE PCurve fixer for each (edge, face) pair
        // rather than `fix_edge`. The latter dispatches to
        // `fix_same_parameter_stub` (no face context), which reports
        // DONE3 with actions_taken=0 — misleading status flags would
        // otherwise propagate up despite no actual repair occurring.
        let mut aggregate = FixResult::ok();
        for &fid in &face_ids {
            let face = topo.face(fid)?;
            let mut edge_ids = Vec::new();
            for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                edge_ids.extend(
                    topo.wire(wid)?
                        .edges()
                        .iter()
                        .map(remus_topology::wire::OrientedEdge::edge),
                );
            }
            for eid in edge_ids {
                let r = crate::fix::edge::fix_same_parameter_on_face(topo, eid, fid, ctx, &config)?;
                aggregate.merge(&r);
            }
        }

        Ok((solid_id, aggregate))
    }
}

/// Merge coincident vertices across the solid.
#[derive(Debug)]
struct MergeVerticesOp;

impl HealOperator for MergeVerticesOp {
    fn name(&self) -> &'static str {
        "merge_vertices"
    }

    fn execute(
        &self,
        topo: &mut Topology,
        solid_id: SolidId,
        ctx: &mut HealContext,
    ) -> Result<(SolidId, FixResult), HealError> {
        let config = FixConfig {
            fix_coincident_vertices: crate::fix::FixMode::On,
            ..Default::default()
        };
        let result = crate::fix::solid::fix_solid(topo, solid_id, ctx, &config)?;
        let new_solid = ctx.reshape.apply(topo, solid_id)?;
        Ok((new_solid, result))
    }
}

/// Remove edges shorter than tolerance.
#[derive(Debug)]
struct DropSmallEdgesOp;

impl HealOperator for DropSmallEdgesOp {
    fn name(&self) -> &'static str {
        "drop_small_edges"
    }

    fn execute(
        &self,
        topo: &mut Topology,
        solid_id: SolidId,
        ctx: &mut HealContext,
    ) -> Result<(SolidId, FixResult), HealError> {
        let config = FixConfig {
            fix_small_edges: crate::fix::FixMode::On,
            ..Default::default()
        };
        let result = crate::fix::solid::fix_solid(topo, solid_id, ctx, &config)?;
        let new_solid = ctx.reshape.apply(topo, solid_id)?;
        Ok((new_solid, result))
    }
}

/// Remove faces with area below tolerance.
#[derive(Debug)]
struct DropSmallFacesOp;

impl HealOperator for DropSmallFacesOp {
    fn name(&self) -> &'static str {
        "drop_small_faces"
    }

    fn execute(
        &self,
        topo: &mut Topology,
        solid_id: SolidId,
        ctx: &mut HealContext,
    ) -> Result<(SolidId, FixResult), HealError> {
        let config = FixConfig {
            fix_small_faces: crate::fix::FixMode::On,
            ..Default::default()
        };
        let result = crate::fix::small_face::fix_small_faces(topo, solid_id, ctx, &config)?;
        let new_solid = ctx.reshape.apply(topo, solid_id)?;
        Ok((new_solid, result))
    }
}

/// Drop internal (hole) wires from all faces.
#[derive(Debug)]
struct RemoveInternalWiresOp;

impl HealOperator for RemoveInternalWiresOp {
    fn name(&self) -> &'static str {
        "remove_internal_wires"
    }

    fn execute(
        &self,
        topo: &mut Topology,
        solid_id: SolidId,
        _ctx: &mut HealContext,
    ) -> Result<(SolidId, FixResult), HealError> {
        let removed = crate::upgrade::remove_internal_wires::remove_internal_wires(topo, solid_id)?;
        Ok((
            solid_id,
            FixResult::changed(
                crate::status::Status::DONE1,
                crate::fix::RepairActionKind::InternalWireRemoved,
                removed,
            ),
        ))
    }
    fn execute_with_history(
        &self,
        topo: &mut Topology,
        solid_id: SolidId,
        _ctx: &mut HealContext,
    ) -> Result<(SolidId, FixResult, crate::reshape::ReShape), HealError> {
        let (removed, history) =
            crate::upgrade::remove_internal_wires::remove_internal_wires_with_history(
                topo, solid_id,
            )?;
        let mut replacements = crate::reshape::ReShape::new();
        for edge in history.edges {
            replacements.remove_edge(edge);
        }
        for vertex in history.vertices {
            replacements.remove_vertex(vertex);
        }
        Ok((
            solid_id,
            FixResult::changed(
                crate::status::Status::DONE1,
                crate::fix::RepairActionKind::InternalWireRemoved,
                removed,
            ),
            replacements,
        ))
    }
}

/// Sew free boundaries in shells.
#[derive(Debug)]
struct SewShellsOp;

impl HealOperator for SewShellsOp {
    fn name(&self) -> &'static str {
        "sew_shells"
    }

    fn execute(
        &self,
        topo: &mut Topology,
        solid_id: SolidId,
        ctx: &mut HealContext,
    ) -> Result<(SolidId, FixResult), HealError> {
        let mut report = crate::upgrade::shell_sewing::SewReport::default();
        for shell_id in solid_shells(topo, solid_id)? {
            crate::shared::ensure_exclusive_shell(topo, solid_id, shell_id)?;
            let shell_report = crate::upgrade::shell_sewing::sew_shell_report(
                topo,
                shell_id,
                ctx.tolerance.linear,
            )?;
            report.sewn += shell_report.sewn;
            report.declined += shell_report.declined;
        }

        Ok((solid_id, Self::report_result(report, ctx)))
    }

    fn execute_with_history(
        &self,
        topo: &mut Topology,
        solid_id: SolidId,
        ctx: &mut HealContext,
    ) -> Result<(SolidId, FixResult, crate::reshape::ReShape), HealError> {
        use remus_topology::explorer::{solid_edges, solid_vertices};
        let mut report = crate::upgrade::shell_sewing::SewReport::default();
        let mut histories = Vec::new();
        for shell in solid_shells(topo, solid_id)? {
            crate::shared::ensure_exclusive_shell(topo, solid_id, shell)?;
            let (shell_report, history) = crate::upgrade::shell_sewing::sew_shell_with_history(
                topo,
                shell,
                ctx.tolerance.linear,
            )?;
            report.sewn += shell_report.sewn;
            report.declined += shell_report.declined;
            histories.push(history);
        }
        let mut replacements = crate::reshape::ReShape::new();
        if histories
            .iter()
            .any(|history| !history.edges.is_empty() || !history.vertices.is_empty())
        {
            let (live_edges, live_vertices) = crate::shared::live_boundary_entities(topo)?;
            let mut target_edges = std::collections::BTreeSet::new();
            target_edges.extend(solid_edges(topo, solid_id)?);
            let mut target_vertices = std::collections::BTreeSet::new();
            target_vertices.extend(solid_vertices(topo, solid_id)?);
            for history in histories {
                for (source, target) in history.edges {
                    if !live_edges.contains(&source) && target_edges.contains(&target) {
                        replacements.replace_edge(source, target);
                    }
                }
                for (source, target) in history.vertices {
                    if !live_vertices.contains(&source) && target_vertices.contains(&target) {
                        replacements.replace_vertex(source, target);
                    }
                }
            }
        }
        Ok((solid_id, Self::report_result(report, ctx), replacements))
    }
}

impl SewShellsOp {
    fn report_result(
        report: crate::upgrade::shell_sewing::SewReport,
        ctx: &mut HealContext,
    ) -> FixResult {
        let mut result = FixResult::changed(
            crate::status::Status::DONE1,
            crate::fix::RepairActionKind::FreeEdgePairSewn,
            report.sewn,
        );
        if report.declined > 0 {
            // Coincident free edges the pass refused to merge: the shell is
            // still open there, and saying so beats reporting success.
            ctx.send_message(
                crate::context::MessageSeverity::Warning,
                format!(
                    "sew_shells: declined {} coincident free-edge pair(s) whose curves disagree \
                     or whose partner was ambiguous",
                    report.declined
                ),
                crate::status::Status::FAIL1,
            );
            result.merge(&FixResult::refused(
                crate::status::Status::FAIL1,
                crate::fix::RepairRefusalKind::FreeEdgesRemain,
                report.declined,
            ));
        }
        result
    }
}

/// Split vertices shared by too many non-adjacent edges.
#[derive(Debug)]
struct SplitCommonVertexOp;

impl HealOperator for SplitCommonVertexOp {
    fn name(&self) -> &'static str {
        "split_common_vertex"
    }

    fn execute(
        &self,
        topo: &mut Topology,
        solid_id: SolidId,
        ctx: &mut HealContext,
    ) -> Result<(SolidId, FixResult), HealError> {
        let config = FixConfig {
            fix_split_common_vertex: crate::fix::FixMode::On,
            ..Default::default()
        };
        let result =
            crate::fix::split_vertex::fix_split_common_vertex(topo, solid_id, ctx, &config)?;
        Ok((solid_id, result))
    }

    fn execute_with_history(
        &self,
        topo: &mut Topology,
        solid_id: SolidId,
        ctx: &mut HealContext,
    ) -> Result<(SolidId, FixResult, crate::reshape::ReShape), HealError> {
        let config = FixConfig {
            fix_split_common_vertex: crate::fix::FixMode::On,
            ..Default::default()
        };
        let (result, history) = crate::fix::split_vertex::fix_split_common_vertex_with_history(
            topo, solid_id, ctx, &config,
        )?;
        let mut replacements = crate::reshape::ReShape::new();
        for (source, targets) in history.vertices {
            replacements.record_applied_vertex_split(source, targets)?;
        }
        Ok((solid_id, result, replacements))
    }
}

/// Convert all geometry to B-Spline representation.
#[derive(Debug)]
struct ConvertToBSplineOp;

impl HealOperator for ConvertToBSplineOp {
    fn name(&self) -> &'static str {
        "convert_to_bspline"
    }

    fn execute(
        &self,
        topo: &mut Topology,
        solid_id: SolidId,
        _ctx: &mut HealContext,
    ) -> Result<(SolidId, FixResult), HealError> {
        let converted =
            crate::custom::convert_to_bspline::convert_solid_to_bspline(topo, solid_id)?;
        Ok((
            solid_id,
            FixResult::changed(
                crate::status::Status::DONE1,
                crate::fix::RepairActionKind::GeometryConvertedToBspline,
                converted,
            ),
        ))
    }
}

/// Recognize and replace NURBS surfaces AND curves with their elementary
/// analytic forms. Runs surface recognition (face NURBS → analytic
/// surface) and curve recognition (edge NURBS → analytic curve) in
/// sequence; reports the combined count.
#[derive(Debug)]
struct ConvertToElementaryOp;

impl HealOperator for ConvertToElementaryOp {
    fn name(&self) -> &'static str {
        "convert_to_elementary"
    }

    fn execute(
        &self,
        topo: &mut Topology,
        solid_id: SolidId,
        ctx: &mut HealContext,
    ) -> Result<(SolidId, FixResult), HealError> {
        let surfaces = crate::custom::convert_to_elementary::convert_to_elementary(
            topo,
            solid_id,
            &ctx.tolerance,
        )?;
        let edges = crate::custom::convert_to_elementary::convert_edges_to_elementary(
            topo,
            solid_id,
            &ctx.tolerance,
        )?;
        let mut result = FixResult::changed(
            crate::status::Status::DONE1,
            crate::fix::RepairActionKind::SurfaceConvertedToElementary,
            surfaces,
        );
        result.merge(&FixResult::changed(
            crate::status::Status::DONE1,
            crate::fix::RepairActionKind::CurveConvertedToElementary,
            edges,
        ));
        Ok((solid_id, result))
    }
}

/// Repair missing or misaligned edges in shells.
#[derive(Debug)]
struct FixWireframeOp;

impl HealOperator for FixWireframeOp {
    fn name(&self) -> &'static str {
        "fix_wireframe"
    }

    fn execute(
        &self,
        topo: &mut Topology,
        solid_id: SolidId,
        ctx: &mut HealContext,
    ) -> Result<(SolidId, FixResult), HealError> {
        let (solid, report, _) = self.execute_with_history(topo, solid_id, ctx)?;
        Ok((solid, report))
    }

    fn execute_with_history(
        &self,
        topo: &mut Topology,
        solid_id: SolidId,
        ctx: &mut HealContext,
    ) -> Result<(SolidId, FixResult, crate::reshape::ReShape), HealError> {
        let config = FixConfig {
            fix_wireframe: crate::fix::FixMode::On,
            ..Default::default()
        };
        let solid = topo.solid(solid_id)?;
        let shells: Vec<_> = std::iter::once(solid.outer_shell())
            .chain(solid.inner_shells().iter().copied())
            .collect();
        let mut result = FixResult::ok();
        let mut histories = Vec::new();
        for shell in shells {
            let (report, history) =
                crate::fix::wireframe::fix_wireframe_with_history(topo, shell, ctx, &config)?;
            result.merge(&report);
            histories.push(history);
        }
        let mut replacements = crate::reshape::ReShape::new();
        if histories
            .iter()
            .any(|history| !history.edges.is_empty() || !history.vertices.is_empty())
        {
            let (live_edges, live_vertices) = crate::shared::live_boundary_entities(topo)?;
            for history in histories {
                for (source, target) in history.edges {
                    if !live_edges.contains(&source) {
                        replacements.replace_edge(source, target);
                    }
                }
                for (source, target) in history.vertices {
                    if !live_vertices.contains(&source) {
                        replacements.replace_vertex(source, target);
                    }
                }
            }
        }
        Ok((solid_id, result, replacements))
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod cavity_tests {
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::Topology;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::{Face, FaceId, FaceSurface};
    use remus_topology::shell::{Shell, ShellId};
    use remus_topology::solid::Solid;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    use crate::pipeline::process::HealProcess;
    use crate::test_fixtures::{cavity_shell, hollow_block, misoriented_edges};

    fn run(topo: &mut Topology, solid: remus_topology::solid::SolidId, step: &str) {
        let mut process = HealProcess::new();
        process.add_step(step);
        process.execute(topo, solid).unwrap();
    }

    /// Every use of every edge in `shell` carries a pcurve on its face.
    fn uses_without_pcurve(topo: &Topology, faces: &[FaceId]) -> usize {
        let mut missing = 0;
        for &fid in faces {
            let face = topo.face(fid).unwrap();
            for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                for oe in topo.wire(wid).unwrap().edges() {
                    missing += usize::from(
                        topo.pcurve_oriented(oe.edge(), fid, oe.is_forward())
                            .is_none(),
                    );
                }
            }
        }
        missing
    }

    fn shell_faces(topo: &Topology, shell: ShellId) -> Vec<FaceId> {
        topo.shell(shell).unwrap().faces().to_vec()
    }

    #[test]
    fn direct_faces_orients_the_cavity_shell() {
        let mut topo = Topology::new();
        let solid = hollow_block(&mut topo);
        let cavity = cavity_shell(&topo, solid);
        let flipped = *shell_faces(&topo, cavity).last().unwrap();
        topo.face_mut(flipped).unwrap().set_reversed(false);
        assert_eq!(misoriented_edges(&topo, cavity), 4);

        run(&mut topo, solid, "direct_faces");

        let outer = topo.solid(solid).unwrap().outer_shell();
        assert_eq!(misoriented_edges(&topo, outer), 0);
        assert_eq!(
            misoriented_edges(&topo, cavity),
            0,
            "direct_faces must propagate orientation through the cavity shell too"
        );
        assert!(
            topo.face(flipped).unwrap().is_reversed(),
            "the odd cavity face must be flipped back to match its five neighbours"
        );
    }

    #[test]
    fn same_parameter_builds_pcurves_on_cavity_faces() {
        let mut topo = Topology::new();
        let solid = hollow_block(&mut topo);
        let outer = shell_faces(&topo, topo.solid(solid).unwrap().outer_shell());
        let cavity = shell_faces(&topo, cavity_shell(&topo, solid));
        assert_eq!(uses_without_pcurve(&topo, &cavity), 24);

        run(&mut topo, solid, "same_parameter");

        assert_eq!(uses_without_pcurve(&topo, &outer), 0);
        assert_eq!(
            uses_without_pcurve(&topo, &cavity),
            0,
            "same_parameter must reach the cavity faces"
        );
    }

    #[test]
    fn same_parameter_builds_pcurves_on_hole_loops() {
        // A 4×4 square face at z = 0 with a 2×2 square hole: the hole edges
        // appear in the face's inner loop only.
        let mut topo = Topology::new();
        let square = |topo: &mut Topology, lo: f64, hi: f64, forward: bool| {
            let corners = [
                Point3::new(lo, lo, 0.0),
                Point3::new(hi, lo, 0.0),
                Point3::new(hi, hi, 0.0),
                Point3::new(lo, hi, 0.0),
            ];
            let vertices: Vec<_> = corners
                .iter()
                .map(|&p| topo.add_vertex(Vertex::new(p, 1e-7)))
                .collect();
            let mut edges: Vec<_> = (0..4)
                .map(|i| {
                    let edge = Edge::new(vertices[i], vertices[(i + 1) % 4], EdgeCurve::Line);
                    OrientedEdge::new(topo.add_edge(edge), true)
                })
                .collect();
            if !forward {
                edges.reverse();
                for oe in &mut edges {
                    *oe = OrientedEdge::new(oe.edge(), false);
                }
            }
            topo.add_wire(Wire::new(edges, true).unwrap())
        };
        let outer_loop = square(&mut topo, 0.0, 4.0, true);
        let hole_loop = square(&mut topo, 1.0, 3.0, false);
        let face = topo.add_face(Face::new(
            outer_loop,
            vec![hole_loop],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ));
        let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
        let solid = topo.add_solid(Solid::new(shell, vec![]));
        assert_eq!(uses_without_pcurve(&topo, &[face]), 8);

        run(&mut topo, solid, "same_parameter");

        assert_eq!(
            uses_without_pcurve(&topo, &[face]),
            0,
            "same_parameter must reach the hole loop as well as the outer loop"
        );
    }
}
