//! Topology healing: repair common defects in B-Rep models.
//!
//! Provides repair operations for common geometry issues encountered
//! in imported CAD files and boolean results.

use remus_math::compact_sort::CompactSort;
use std::collections::{HashMap, HashSet};

use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::shell::{Shell, ShellId};
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;
use remus_topology::wire::{OrientedEdge, Wire, WireId};

/// Combined result of [`repair_solid`]: validation before, healing, validation after.
#[derive(Debug, Clone)]
pub struct RepairReport {
    /// Validation issues found before healing.
    pub before: crate::validate::ValidationReport,
    /// Healing actions performed.
    pub healing: HealingReport,
    /// Validation issues remaining after healing.
    pub after: crate::validate::ValidationReport,
    /// Independent L2 validation issues remaining after healing.
    pub check_after: remus_check::validate::ValidationReport,
}

/// Verified result of the configurable L2 healing pipeline.
#[derive(Debug, Clone)]
pub struct ConfiguredRepairReport {
    /// Handle of the repaired solid, which may differ from the input.
    pub solid: SolidId,
    /// Typed repairs and refusals reported by the fixers.
    pub fixing: remus_heal::fix::FixResult,
    /// L3 validation report for the committed result.
    pub after: crate::validate::ValidationReport,
    /// Independent L2 validation report for the committed result.
    pub check_after: remus_check::validate::ValidationReport,
}

/// Verified result of a named configurable healing pipeline.
#[derive(Debug, Clone)]
pub struct PipelineRepairReport {
    /// Handle of the repaired solid, which may differ from the input.
    pub solid: SolidId,
    /// One typed fixer result per requested pipeline step.
    pub steps: Vec<remus_heal::fix::FixResult>,
    /// L3 validation report for the committed result.
    pub after: crate::validate::ValidationReport,
    /// Independent L2 validation report for the committed result.
    pub check_after: remus_check::validate::ValidationReport,
}

impl PipelineRepairReport {
    /// True only when both independent validators established validity.
    #[must_use]
    pub fn is_valid_after(&self) -> bool {
        self.after.is_valid() && self.check_after.is_valid()
    }
}

impl ConfiguredRepairReport {
    /// True only when both independent validators established validity.
    #[must_use]
    pub fn is_valid_after(&self) -> bool {
        self.after.is_valid() && self.check_after.is_valid()
    }
}

impl RepairReport {
    /// Whether the solid is valid after repair (no remaining errors).
    #[must_use]
    pub fn is_valid_after(&self) -> bool {
        self.after.is_valid() && self.check_after.is_valid()
    }

    /// Total number of repairs performed.
    #[must_use]
    pub fn total_repairs(&self) -> usize {
        self.healing.total()
    }
}

/// Validate, heal, and re-validate a solid in one pass.
///
/// This is the top-level convenience function for repairing imported models.
/// It chains: `validate_solid` → `heal_solid` → `validate_solid`, returning
/// all three reports so the caller can see what was found, what was fixed,
/// and what remains.
///
/// # Errors
///
/// Returns a typed validation failure or unavailable-verifier refusal when
/// the post-repair topology cannot be established as valid. Any mutation is
/// rolled back on error.
pub fn repair_solid(
    topo: &mut Topology,
    solid: SolidId,
    tolerance: f64,
) -> Result<RepairReport, crate::OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let before = crate::validate::validate_solid(topo, solid)?;
        let healing = heal_solid_unverified(topo, solid, tolerance)?;
        let (after, check_after) = verify_healing(topo, solid, &healing)?;

        Ok(RepairReport {
            before,
            healing,
            after,
            check_after,
        })
    })
}

/// Run the configurable fixer transactionally and commit only a fully
/// disclosed result accepted by both validators.
///
/// # Errors
///
/// Returns a typed refusal if a requested fix was declined, either validator
/// cannot produce a verdict, or the repaired solid remains invalid. Every
/// failure rolls topology back to its pre-healing state.
pub fn fix_shape_verified(
    topo: &mut Topology,
    solid: SolidId,
    config: &remus_heal::fix::FixConfig,
    tolerance: Option<f64>,
) -> Result<ConfiguredRepairReport, crate::OperationsError> {
    fix_shape_verified_with_history(topo, solid, config, tolerance).map(|(report, _)| report)
}

pub(crate) fn fix_shape_verified_with_history(
    topo: &mut Topology,
    solid: SolidId,
    config: &remus_heal::fix::FixConfig,
    tolerance: Option<f64>,
) -> Result<(ConfiguredRepairReport, remus_heal::reshape::ReShape), crate::OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let (new_solid, fixing, history) =
            remus_heal::fix::fix_shape_with_history(topo, solid, config, tolerance)?;

        if !fixing.refusals.is_empty() || fixing.status.is_fail() {
            return Err(crate::OperationsError::HealingRepairRefused {
                refusal_count: fixing.refusals.iter().map(|refusal| refusal.count).sum(),
                actions: fixing.actions.clone(),
                refusals: fixing.refusals.clone(),
            });
        }

        let (after, check_after) = verify_configured_healing(topo, new_solid, &fixing)?;
        Ok((
            ConfiguredRepairReport {
                solid: new_solid,
                fixing,
                after,
                check_after,
            },
            history,
        ))
    })
}

/// Run a named healing pipeline transactionally and commit only a fully
/// disclosed result accepted by both validators.
///
/// # Errors
///
/// Returns a typed refusal for an unavailable repair or unverifiable result;
/// every failure restores the pre-pipeline topology.
pub fn run_heal_pipeline_verified(
    topo: &mut Topology,
    solid: SolidId,
    process: &remus_heal::pipeline::process::HealProcess,
) -> Result<PipelineRepairReport, crate::OperationsError> {
    verify_heal_pipeline_execution(topo, |topo| {
        process
            .execute(topo, solid)
            .map(|(solid, steps)| (solid, steps, ()))
    })
    .map(|(report, ())| report)
}

pub(crate) fn run_heal_pipeline_verified_with_history(
    topo: &mut Topology,
    solid: SolidId,
    process: &remus_heal::pipeline::process::HealProcess,
) -> Result<
    (
        PipelineRepairReport,
        Vec<remus_heal::pipeline::process::StepHistory>,
    ),
    crate::OperationsError,
> {
    verify_heal_pipeline_execution(topo, |topo| process.execute_with_history(topo, solid))
}

fn verify_heal_pipeline_execution<H>(
    topo: &mut Topology,
    execute: impl FnOnce(
        &mut Topology,
    )
        -> Result<(SolidId, Vec<remus_heal::fix::FixResult>, H), remus_heal::HealError>,
) -> Result<(PipelineRepairReport, H), crate::OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let (new_solid, steps, history) = execute(topo)?;
        let mut aggregate = remus_heal::fix::FixResult::ok();
        for step in &steps {
            aggregate.merge(step);
        }
        if !aggregate.refusals.is_empty() || aggregate.status.is_fail() {
            return Err(crate::OperationsError::HealingRepairRefused {
                refusal_count: aggregate.refusals.iter().map(|refusal| refusal.count).sum(),
                actions: aggregate.actions.clone(),
                refusals: aggregate.refusals.clone(),
            });
        }
        let (after, check_after) = verify_configured_healing(topo, new_solid, &aggregate)?;
        Ok((
            PipelineRepairReport {
                solid: new_solid,
                steps,
                after,
                check_after,
            },
            history,
        ))
    })
}

/// Merge unambiguous full-turn cycles of open circular arcs into closed edges.
///
/// This is the operations-layer entry point for conservative import cleanup.
/// Ambiguous or cross-anchored cycles are left unchanged.
///
/// # Errors
///
/// Returns an error if a topology lookup or wire replacement fails.
pub fn merge_split_rim_arcs(
    topo: &mut Topology,
    solid: SolidId,
    tolerance: Tolerance,
) -> Result<usize, crate::OperationsError> {
    Ok(remus_heal::upgrade::merge_split_rim_arcs::merge_split_rim_arcs(topo, solid, tolerance)?)
}

pub use crate::error_payloads::{HealingChange, HealingChangeKind, HealingReport};

/// Run all healing operations on a solid.
///
/// This is the top-level repair function. It runs:
/// 1. Merge coincident vertices (close gaps)
/// 2. Remove degenerate edges (shorter than tolerance)
/// 3. Fix face orientations (ensure outward normals)
///
/// # Errors
///
/// Returns a typed validation failure or unavailable-verifier refusal when
/// the post-healing topology cannot be established as valid. Any mutation is
/// rolled back on error.
pub fn heal_solid(
    topo: &mut Topology,
    solid: SolidId,
    tolerance: f64,
) -> Result<HealingReport, crate::OperationsError> {
    remus_topology::transaction::run_transacted(topo, |topo| {
        let healing = heal_solid_unverified(topo, solid, tolerance)?;
        verify_healing(topo, solid, &healing)?;
        Ok(healing)
    })
}

fn heal_solid_unverified(
    topo: &mut Topology,
    solid: SolidId,
    tolerance: f64,
) -> Result<HealingReport, crate::OperationsError> {
    // Must run before vertex merging.
    let wire_gaps_closed = close_wire_gaps(topo, solid, tolerance)?;
    let vertices_merged = merge_coincident_vertices(topo, solid, tolerance)?;
    let degenerate_edges_removed = remove_degenerate_edges(topo, solid, tolerance)?;
    let small_faces_removed = remove_small_faces(topo, solid, tolerance)?;
    let duplicate_faces_removed = remove_duplicate_faces(topo, solid, tolerance)?;
    // Run last, after topology is clean.
    let orientations_fixed = fix_face_orientations(topo, solid)?;

    Ok(HealingReport {
        vertices_merged,
        degenerate_edges_removed,
        orientations_fixed,
        wire_gaps_closed,
        small_faces_removed,
        duplicate_faces_removed,
    })
}

fn verify_healing(
    topo: &Topology,
    solid: SolidId,
    healing: &HealingReport,
) -> Result<
    (
        crate::validate::ValidationReport,
        remus_check::validate::ValidationReport,
    ),
    crate::OperationsError,
> {
    let after = crate::validate::validate_solid(topo, solid).map_err(|error| {
        crate::OperationsError::HealingVerificationUnavailable {
            validator: "operations",
            reason: error.to_string(),
            healing: healing.clone(),
        }
    })?;
    let check_after = remus_check::validate::validate_solid(
        topo,
        solid,
        &remus_check::validate::ValidateOptions::default(),
    )
    .map_err(
        |error| crate::OperationsError::HealingVerificationUnavailable {
            validator: "check",
            reason: error.to_string(),
            healing: healing.clone(),
        },
    )?;

    let operations_errors = after.error_count();
    let check_errors = check_after.error_count();
    if operations_errors > 0 || check_errors > 0 {
        return Err(crate::OperationsError::HealingValidationFailed {
            operations_errors,
            check_errors,
            healing: healing.clone(),
        });
    }

    Ok((after, check_after))
}

fn verify_configured_healing(
    topo: &Topology,
    solid: SolidId,
    fixing: &remus_heal::fix::FixResult,
) -> Result<
    (
        crate::validate::ValidationReport,
        remus_check::validate::ValidationReport,
    ),
    crate::OperationsError,
> {
    let after = crate::validate::validate_solid(topo, solid).map_err(|error| {
        crate::OperationsError::ConfiguredHealingVerificationUnavailable {
            validator: "operations",
            reason: error.to_string(),
            actions: fixing.actions.clone(),
        }
    })?;
    let check_after = remus_check::validate::validate_solid(
        topo,
        solid,
        &remus_check::validate::ValidateOptions::default(),
    )
    .map_err(
        |error| crate::OperationsError::ConfiguredHealingVerificationUnavailable {
            validator: "check",
            reason: error.to_string(),
            actions: fixing.actions.clone(),
        },
    )?;

    let operations_errors = after.error_count();
    let check_errors = check_after.error_count();
    if operations_errors > 0 || check_errors > 0 {
        return Err(crate::OperationsError::ConfiguredHealingValidationFailed {
            operations_errors,
            check_errors,
            actions: fixing.actions.clone(),
        });
    }

    Ok((after, check_after))
}

/// Merge near-coincident vertices in a solid.
///
/// Finds vertex pairs that are within `tolerance` of each other and
/// merges them by updating all edge references to point to a single
/// canonical vertex. This fixes small gaps caused by floating-point
/// imprecision during modeling operations.
///
/// Returns the number of vertices merged.
///
/// Every shell (outer plus each cavity) is merged on its own, over every
/// boundary loop of its faces, holes included: a cavity vertex never merges
/// into an outer-shell vertex.
///
/// # Errors
/// Returns an error if topology lookups fail.
pub fn merge_coincident_vertices(
    topo: &mut Topology,
    solid: SolidId,
    tolerance: f64,
) -> Result<usize, crate::OperationsError> {
    let tol = if tolerance > 0.0 {
        tolerance
    } else {
        Tolerance::new().linear
    };

    let mut merged = 0;
    for slot in 0..solid_shell_ids(topo, solid)?.len() {
        let shell_id = solid_shell_ids(topo, solid)?[slot];
        merged += merge_shell_coincident_vertices(topo, solid, shell_id, tol)?;
    }
    Ok(merged)
}

/// The outer shell followed by every cavity shell, in solid order.
fn solid_shell_ids(
    topo: &Topology,
    solid: SolidId,
) -> Result<Vec<ShellId>, crate::OperationsError> {
    let solid_data = topo.solid(solid)?;
    Ok(std::iter::once(solid_data.outer_shell())
        .chain(solid_data.inner_shells().iter().copied())
        .collect())
}

/// Every edge use of a shell, in face then loop order (outer loop first,
/// then each hole loop).
fn shell_oriented_edges(
    topo: &Topology,
    shell_id: ShellId,
) -> Result<Vec<OrientedEdge>, crate::OperationsError> {
    let mut uses = Vec::new();
    for &fid in topo.shell(shell_id)?.faces() {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            uses.extend_from_slice(topo.wire(wid)?.edges());
        }
    }
    Ok(uses)
}

fn merge_shell_coincident_vertices(
    topo: &mut Topology,
    solid: SolidId,
    shell_id: ShellId,
    tol: f64,
) -> Result<usize, crate::OperationsError> {
    let uses = shell_oriented_edges(topo, shell_id)?;

    let mut vertex_ids: Vec<VertexId> = Vec::new();
    let mut positions: Vec<Point3> = Vec::new();
    let mut seen = std::collections::HashSet::new();

    for oe in &uses {
        let edge = topo.edge(oe.edge())?;
        for &vid in &[edge.start(), edge.end()] {
            if seen.insert(vid.index()) {
                let point = topo.vertex(vid)?.point();
                vertex_ids.push(vid);
                positions.push(point);
            }
        }
    }

    // Build merge map: for each vertex, find the canonical (lowest-index)
    // vertex it should merge into. Candidate discovery is the shared
    // conservative spatial index (`remus_heal::fix::vertex_merge`); the exact
    // predicate, tolerance policy, canonical representative, deterministic
    // order, and nontransitive semantics equal the legacy all-pairs scan
    // (PERF-H01).
    let plan = remus_heal::fix::vertex_merge::plan_coincident_merges(&positions, tol);
    debug_assert_eq!(plan.merge_target.len(), vertex_ids.len());
    let mut merge_to: HashMap<usize, VertexId> = HashMap::new();
    let mut merged_count = 0;

    for (j, target) in plan.merge_target.iter().enumerate() {
        if let Some(i) = *target {
            merge_to.insert(vertex_ids[j].index(), vertex_ids[i]);
            merged_count += 1;
        }
    }

    if merged_count == 0 {
        return Ok(0);
    }

    let mut edge_ids: Vec<EdgeId> = uses.iter().map(OrientedEdge::edge).collect();
    edge_ids.compact_sort_by_key(|e| e.index());
    edge_ids.dedup_by_key(|e| e.index());

    let moved = edge_ids
        .iter()
        .filter_map(|&eid| {
            let edge = topo.edge(eid).ok()?;
            let new_start = merge_to
                .get(&edge.start().index())
                .copied()
                .unwrap_or_else(|| edge.start());
            let new_end = merge_to
                .get(&edge.end().index())
                .copied()
                .unwrap_or_else(|| edge.end());
            if new_start != edge.start() || new_end != edge.end() {
                Some((eid, (new_start, new_end)))
            } else {
                None
            }
        })
        .collect();

    apply_edge_repairs(topo, solid, &moved, &std::collections::BTreeSet::new())?;

    Ok(merged_count)
}

/// Remove degenerate edges (shorter than tolerance) from a solid.
///
/// An edge shorter than `tolerance` measured along its curve is considered
/// degenerate. Full-turn curved edges are preserved. Such edges are collapsed: their two
/// vertices are fused into the start vertex (every edge of the solid using
/// the end vertex is re-pointed, or copied for this solid when a face
/// outside it uses the edge too), so the loops stay connected, and their
/// references in wires are removed, each wire rebuilt without them. Every
/// boundary loop of every face is visited, cavities and holes included. A
/// loop whose every edge is degenerate has nothing to rebuild and is left
/// whole, its edges with it.
///
/// Returns the number of degenerate edges removed.
///
/// # Errors
/// Returns an error if topology lookups fail.
pub fn remove_degenerate_edges(
    topo: &mut Topology,
    solid: SolidId,
    tolerance: f64,
) -> Result<usize, crate::OperationsError> {
    use std::collections::{BTreeMap, BTreeSet};

    let tol = if tolerance > 0.0 {
        tolerance
    } else {
        Tolerance::new().linear
    };
    let tol_sq = tol * tol;

    let face_ids = remus_topology::explorer::solid_faces(topo, solid)?;
    let mut loops: Vec<(FaceId, WireId)> = Vec::new();
    for &fid in &face_ids {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            loops.push((fid, wid));
        }
    }

    let mut drop: BTreeSet<EdgeId> = BTreeSet::new();
    let mut keep: BTreeSet<EdgeId> = BTreeSet::new();
    for &(_, wid) in &loops {
        let mut short = Vec::new();
        let wire = topo.wire(wid)?;
        for oe in wire.edges() {
            if edge_is_degenerate(topo, oe.edge(), tol_sq)? {
                short.push(oe.edge());
            }
        }
        if short.len() == wire.edges().len() {
            keep.extend(short);
        } else {
            drop.extend(short);
        }
    }
    drop.retain(|edge| !keep.contains(edge));
    if drop.is_empty() {
        return Ok(0);
    }

    // Fuse each dropped edge's end vertex into its start, transitively.
    let mut parent: BTreeMap<VertexId, VertexId> = BTreeMap::new();
    let find = |parent: &BTreeMap<VertexId, VertexId>, mut v: VertexId| {
        while let Some(&p) = parent.get(&v) {
            v = p;
        }
        v
    };
    for &eid in &drop {
        let edge = topo.edge(eid)?;
        let (a, b) = (find(&parent, edge.start()), find(&parent, edge.end()));
        if a != b {
            parent.insert(b, a);
        }
    }
    let mut solid_edges: Vec<EdgeId> = Vec::new();
    for &(_, wid) in &loops {
        solid_edges.extend(topo.wire(wid)?.edges().iter().map(OrientedEdge::edge));
    }
    solid_edges.compact_sort_by_key(|e| e.index());
    solid_edges.dedup_by_key(|e| e.index());
    let mut moved: BTreeMap<EdgeId, (VertexId, VertexId)> = BTreeMap::new();
    for eid in solid_edges {
        if drop.contains(&eid) {
            continue;
        }
        let edge = topo.edge(eid)?;
        let (new_start, new_end) = (find(&parent, edge.start()), find(&parent, edge.end()));
        if (new_start, new_end) != (edge.start(), edge.end()) {
            moved.insert(eid, (new_start, new_end));
        }
    }

    apply_edge_repairs(topo, solid, &moved, &drop)
}

/// Apply endpoint changes and removals to this solid alone. Wires are
/// rebuilt, and shared edges are copied with their per-use authority.
#[allow(clippy::too_many_lines)]
fn apply_edge_repairs(
    topo: &mut Topology,
    solid: SolidId,
    moved: &std::collections::BTreeMap<EdgeId, (VertexId, VertexId)>,
    drop: &std::collections::BTreeSet<EdgeId>,
) -> Result<usize, crate::OperationsError> {
    use std::collections::{BTreeMap, BTreeSet};
    let changed: BTreeSet<_> = moved.keys().chain(drop.iter()).copied().collect();
    if changed.is_empty() {
        return Ok(0);
    }
    isolate_repair_faces(topo, solid, &changed)?;
    let face_ids = remus_topology::explorer::solid_faces(topo, solid)?;
    let mut loops = Vec::new();
    for &fid in &face_ids {
        let face = topo.face(fid)?;
        loops.extend(
            std::iter::once(face.outer_wire())
                .chain(face.inner_wires().iter().copied())
                .map(|wid| (fid, wid)),
        );
    }
    // An edge another face outside this solid also uses gets a copy for
    // this solid; the rest are re-pointed in place, as in
    // `merge_coincident_vertices` (a fusion within tolerance changes neither
    // the curve nor its trim). Scanned only when there is something to move.
    let own: BTreeSet<FaceId> = face_ids.iter().copied().collect();
    let mut shared: BTreeSet<EdgeId> = BTreeSet::new();
    if !moved.is_empty() {
        for (fid, face) in topo.faces().iter() {
            if own.contains(&fid) {
                continue;
            }
            for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                if let Ok(wire) = topo.wire(wid) {
                    shared.extend(
                        wire.edges()
                            .iter()
                            .map(OrientedEdge::edge)
                            .filter(|e| moved.contains_key(e)),
                    );
                }
            }
        }
    }
    if !moved.is_empty() {
        let owned_wires: BTreeSet<_> = topo
            .faces()
            .iter()
            .flat_map(|(_, face)| {
                std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            })
            .collect();
        for (wid, wire) in topo.wires().iter() {
            if !owned_wires.contains(&wid) {
                shared.extend(
                    wire.edges()
                        .iter()
                        .map(OrientedEdge::edge)
                        .filter(|edge| moved.contains_key(edge)),
                );
            }
        }
    }
    let mut rekey: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    for (&eid, &(new_start, new_end)) in moved {
        if shared.contains(&eid) {
            let mut copy = topo.edge(eid)?.clone();
            copy.set_start(new_start);
            copy.set_end(new_end);
            rekey.insert(eid, topo.add_edge(copy));
        } else {
            let edge = topo.edge_mut(eid)?;
            edge.set_start(new_start);
            edge.set_end(new_end);
        }
    }

    // A copied edge carries its source's coedge authority on this solid's
    // faces, pcurve and periodic winding. Read it before the rebuild:
    // re-keying a face's loop drops the source edge's uses with it.
    let mut carried: Vec<CarriedUse> = Vec::new();
    if !rekey.is_empty() {
        for &fid in &face_ids {
            for (&source, &copy) in &rekey {
                for forward in [true, false] {
                    if let Some(coedge) = use_coedge(topo, source, fid, forward) {
                        let data = topo.coedge(coedge)?;
                        carried.push(CarriedUse {
                            face: fid,
                            copy,
                            forward,
                            pcurve: data.pcurve().cloned(),
                            winding: data.periodic_winding(),
                        });
                    }
                }
            }
        }
    }
    let mut removed_count = 0;
    for &(fid, wid) in &loops {
        removed_count += rebuild_wire_without(topo, fid, wid, drop, &rekey)?;
    }
    for used in carried {
        if let Some(pcurve) = used.pcurve {
            topo.set_pcurve_oriented(used.copy, used.face, used.forward, pcurve)?;
        }
        if used.winding != remus_topology::coedge::PeriodicWinding::ZERO
            && let Some(coedge) = use_coedge(topo, used.copy, used.face, used.forward)
        {
            topo.set_coedge_periodic_winding(coedge, used.winding)?;
        }
    }
    Ok(removed_count)
}

/// Copy only affected faces with another shell owner, and the shells that
/// need to point to those copies. The selected solid keeps its handle and
/// attributes; other solid and sheet roots keep their original subtrees.
#[allow(clippy::too_many_lines)]
fn isolate_repair_faces(
    topo: &mut Topology,
    solid: SolidId,
    changed: &std::collections::BTreeSet<EdgeId>,
) -> Result<(), crate::OperationsError> {
    use std::collections::{BTreeMap, BTreeSet};
    let shells = solid_shell_ids(topo, solid)?;
    let own: BTreeSet<_> = shells.iter().copied().collect();
    let mut foreign_shells = BTreeSet::new();
    for (id, other) in topo.solids().iter() {
        if id != solid {
            foreign_shells.extend(
                std::iter::once(other.outer_shell()).chain(other.inner_shells().iter().copied()),
            );
        }
    }
    let mut foreign_faces = BTreeSet::new();
    for (id, shell) in topo.shells().iter() {
        if !own.contains(&id) || foreign_shells.contains(&id) {
            foreign_faces.extend(shell.faces().iter().copied());
        }
    }
    let mut copied = BTreeMap::new();
    for face in remus_topology::explorer::solid_faces(topo, solid)? {
        if !foreign_faces.contains(&face) || copied.contains_key(&face) {
            continue;
        }
        let data = topo.face(face)?;
        let affected = std::iter::once(data.outer_wire())
            .chain(data.inner_wires().iter().copied())
            .any(|wid| {
                topo.wire(wid)
                    .is_ok_and(|wire| wire.edges().iter().any(|oe| changed.contains(&oe.edge())))
            });
        if !affected {
            continue;
        }
        let data = data.clone();
        let attributes = topo.attributes().face(face).cloned();
        let mut authority = Vec::new();
        for &lid in data.boundary_loops() {
            for &cid in topo.face_loop(lid)?.coedges() {
                let c = topo.coedge(cid)?;
                authority.push((
                    c.edge(),
                    c.is_forward(),
                    c.pcurve().cloned(),
                    c.periodic_winding(),
                ));
            }
        }
        let copy = topo.add_face(data);
        if let Some(attributes) = attributes {
            topo.set_face_attributes(copy, attributes)?;
        }
        for (edge, forward, pcurve, winding) in authority {
            if let Some(pcurve) = pcurve {
                topo.set_pcurve_oriented(edge, copy, forward, pcurve)?;
            }
            if let Some(cid) = use_coedge(topo, edge, copy, forward) {
                topo.set_coedge_periodic_winding(cid, winding)?;
            }
        }
        copied.insert(face, copy);
    }
    if copied.is_empty() {
        return Ok(());
    }
    let mut replacements = BTreeMap::new();
    for &shell in &shells {
        let original = topo.shell(shell)?;
        if original
            .faces()
            .iter()
            .any(|face| copied.contains_key(face))
        {
            let mut copy = original.clone();
            for face in copy.faces_mut() {
                if let Some(&replacement) = copied.get(face) {
                    *face = replacement;
                }
            }
            replacements.insert(shell, topo.add_shell(copy));
        }
    }
    let outer = replacements.get(&shells[0]).copied().unwrap_or(shells[0]);
    let inner = shells[1..]
        .iter()
        .map(|shell| replacements.get(shell).copied().unwrap_or(*shell))
        .collect();
    *topo.solid_mut(solid)? = remus_topology::solid::Solid::new(outer, inner);
    Ok(())
}

/// One use of a copied edge's source: the authority its copy takes over.
struct CarriedUse {
    face: FaceId,
    copy: EdgeId,
    forward: bool,
    pcurve: Option<remus_topology::pcurve::PCurve>,
    winding: remus_topology::coedge::PeriodicWinding,
}

/// The coedge of `face`'s use of `edge` in the given sense, if it has one.
fn use_coedge(
    topo: &Topology,
    edge: EdgeId,
    face: FaceId,
    forward: bool,
) -> Option<remus_topology::coedge::CoedgeId> {
    let loops = topo.loops_of_face(face)?;
    topo.coedges_of_edge(edge).into_iter().find(|&id| {
        topo.coedge(id)
            .is_ok_and(|c| c.is_forward() == forward && loops.contains(&c.parent_loop()))
    })
}

/// Drop the uses of `drop` from one boundary loop of `fid` and re-key the
/// uses of `rekey`, rebuilding the loop as a new wire when either applies;
/// returns the number of uses dropped.
fn rebuild_wire_without(
    topo: &mut Topology,
    fid: FaceId,
    wire_id: WireId,
    drop: &std::collections::BTreeSet<EdgeId>,
    rekey: &std::collections::BTreeMap<EdgeId, EdgeId>,
) -> Result<usize, crate::OperationsError> {
    let wire = topo.wire(wire_id)?;
    let is_closed = wire.is_closed();
    let new_edges: Vec<OrientedEdge> = wire
        .edges()
        .iter()
        .filter(|oe| !drop.contains(&oe.edge()))
        .map(|oe| match rekey.get(&oe.edge()) {
            Some(&copy) => OrientedEdge::new(copy, oe.is_forward()),
            None => *oe,
        })
        .collect();
    let removed_count = wire.edges().len() - new_edges.len();
    let rekeyed = wire.edges().iter().any(|oe| rekey.contains_key(&oe.edge()));

    if (removed_count > 0 || rekeyed) && !new_edges.is_empty() {
        // Create a NEW wire instead of modifying in-place. In-place
        // modification via wire_mut corrupts other solids that share
        // the same wire ID (analytic_boolean shares edges/wires across
        // faces via edge_map dedup in a single topology arena).
        let new_wire = remus_topology::wire::Wire::new(new_edges, is_closed)?;
        let new_wire_id = topo.add_wire(new_wire);
        let face = topo.face(fid)?;
        let outer = if face.outer_wire() == wire_id {
            new_wire_id
        } else {
            face.outer_wire()
        };
        let inner = face
            .inner_wires()
            .iter()
            .map(|&wire| if wire == wire_id { new_wire_id } else { wire })
            .collect();
        topo.set_face_boundary_wires(fid, outer, inner)?;
        return Ok(removed_count);
    }
    Ok(0)
}

/// Whether `edge_id` is certainly shorter than `sqrt(tol_sq)` along its
/// curve.
///
/// The chord is a lower bound on the length, so a long chord decides at once.
/// A short-chord Line is as long as its chord, which includes the zero-length
/// self-loop left when its two ends were fused. A full-turn circle or
/// ellipse with one vertex at both ends is a rim, never degenerate here: a
/// rim it bounds alone keeps it, so dropping it from its other wires would
/// unpair it. Any other short-chord curve, including a sliver whose ends
/// vertex merging fused, is degenerate only when its length is bounded below
/// the tolerance
/// over its parameter authority: a circle, parabola or hyperbola arc by its
/// arc length, an ellipse arc by semi-major times span, a polynomial NURBS by
/// its control polygon. A rational NURBS has no such cheap bound and is kept;
/// so is a curve without an authority it would otherwise be judged by.
/// Relative rounding allowance, in units of `f64::EPSILON`, for a closed-form
/// length that subtracts nearly equal terms.
const ROUNDING: f64 = 16.0 * f64::EPSILON;

fn edge_is_degenerate(
    topo: &Topology,
    edge_id: EdgeId,
    tol_sq: f64,
) -> Result<bool, crate::OperationsError> {
    let edge = topo.edge(edge_id)?;
    let start_vertex = topo.vertex(edge.start())?;
    let (start, end) = (start_vertex.point(), topo.vertex(edge.end())?.point());
    let chord_sq = (end - start).length_squared();
    // A NaN chord is unmeasurable, not short.
    if chord_sq.is_nan() || chord_sq >= tol_sq {
        return Ok(false);
    }
    if matches!(edge.curve(), EdgeCurve::Line) {
        return Ok(true);
    }
    // Once vertex merging closes a short arc, the strict check (which wants a
    // full turn on a closed circle) refuses its trim. The stored trim still
    // bounds the edge when it is a real interval whose ends land on the fused
    // vertex; any other invalid or missing trim leaves the extent unknown:
    // keep the edge.
    let (t0, t1) = match (edge.strict_domain(), edge.trim()) {
        (Ok(domain), _) => domain,
        (Err(_), Some((t0, t1)))
            if edge.start() == edge.end() && (t1 - t0).abs() > 0.0 && (t1 - t0).is_finite() =>
        {
            let reach = tol_sq.sqrt() + start_vertex.tolerance();
            let lands = |t: f64| {
                (edge.curve().evaluate_with_endpoints(t, start, end) - start).length() <= reach
            };
            if !(lands(t0) && lands(t1)) {
                return Ok(false);
            }
            (t0, t1)
        }
        (Err(_), _) => return Ok(false),
    };
    let span = (t1 - t0).abs();
    let full_turn = matches!(edge.curve(), EdgeCurve::Circle(_) | EdgeCurve::Ellipse(_))
        && span >= std::f64::consts::TAU - Tolerance::new().angular;
    if edge.start() == edge.end() && full_turn {
        return Ok(false);
    }
    let upper_bound = match edge.curve() {
        EdgeCurve::Circle(circle) => circle.radius() * span,
        EdgeCurve::Ellipse(ellipse) => ellipse.semi_major().max(ellipse.semi_minor()) * span,
        // The closed forms below subtract nearly equal antiderivative values;
        // each is padded by ROUNDING ulps of the terms it subtracts, so the
        // rounded bound still lies above the true length.
        EdgeCurve::Parabola(parabola) => {
            // F(t) = f (s sqrt(1 + s^2) + asinh s), s = t / 2f; and the speed
            // sqrt(1 + s^2) peaks at an end, which caps the bound for long
            // arcs where the closed form's rounding grows.
            let two_f = 2.0 * parabola.focal_length();
            let term = |t: f64| {
                let s = t / two_f;
                parabola.focal_length() * (s.abs() * (1.0 + s * s).sqrt() + s.asinh().abs())
            };
            let closed = parabola.arc_length(t0, t1) + ROUNDING * (term(t0) + term(t1));
            let peak = t0.abs().max(t1.abs()) / two_f;
            let capped = span * (1.0 + peak * peak).sqrt() * (1.0 + ROUNDING);
            closed.min(capped)
        }
        // Speed sqrt(a^2 sinh^2 t + b^2 cosh^2 t) <= a |sinh t| + b cosh t,
        // integrated in closed form (the quadrature in `arc_length` can
        // undershoot).
        EdgeCurve::Hyperbola(hyperbola) => {
            let (lo, hi) = (t0.min(t1), t0.max(t1));
            let abs_sinh_integral = if lo >= 0.0 {
                hi.cosh() - lo.cosh()
            } else if hi <= 0.0 {
                lo.cosh() - hi.cosh()
            } else {
                (lo.cosh() - 1.0) + (hi.cosh() - 1.0)
            };
            let (a, b) = (hyperbola.semi_major(), hyperbola.semi_minor());
            let terms = a * (lo.cosh() + hi.cosh()) + b * (lo.sinh().abs() + hi.sinh().abs());
            a.mul_add(abs_sinh_integral, b * (hi.sinh() - lo.sinh())) + ROUNDING * terms
        }
        // A polynomial B-spline is no longer than its control polygon, and
        // any span of it no longer than the whole.
        EdgeCurve::NurbsCurve(curve) if !curve.is_rational() => curve
            .control_points()
            .windows(2)
            .map(|pair| (pair[1] - pair[0]).length())
            .sum(),
        EdgeCurve::NurbsCurve(_) | EdgeCurve::Line => return Ok(false),
    };
    // A NaN bound is unmeasurable, not short.
    Ok(upper_bound < tol_sq.sqrt())
}

/// Remove out-and-back spurs from face wires.
///
/// A *spur* is a consecutive pair of oriented edges in a wire that reference the
/// SAME edge with opposite orientations: the wire walks out along the edge and
/// immediately walks back. It encloses zero area (it never changes the face's
/// region) but it over-connects that edge — counting it twice for the face.
///
/// GFA's wire builder can emit a spur for a U-shaped face: when a notch opens
/// onto a single boundary edge (e.g. `(a−b) ∪ (a∩b)` where `b` meets `a` on two
/// faces, issue #801), the notched face's wire traverses the opening edge
/// out-and-back instead of leaving it as the clean boundary shared with the
/// filler face. The spur makes that edge non-manifold (3+ faces) and inflates
/// the measured volume. Stripping it is sound — the face region is unchanged
/// and the edge drops to its correct neighbours.
///
/// One out-and-back is NOT a spur: a cone face's seam run to its apex and
/// back. The two uses lie on opposite sides of the seam (u = 0 and u = 2π)
/// and turn at the apex singularity, so the pair bounds the whole face in
/// UV. Stripping it leaves a pointed cone (or a GFA band of one that reaches
/// the apex) bounded by its rim circle alone, which every consumer reads as
/// a different face. Pairs turning at a cone face's apex are kept.
///
/// Returns the number of oriented-edge occurrences removed (two per spur).
///
/// # Errors
/// Returns an error if topology lookups fail.
pub fn remove_wire_spurs(
    topo: &mut Topology,
    solid: SolidId,
) -> Result<usize, crate::OperationsError> {
    let face_ids = remus_topology::explorer::solid_faces(topo, solid)?;
    let mut removed = 0;

    // Only a turn at the singularity is a seam; a nearby excursion is a spur.
    let apex_tol = Tolerance::new().linear;
    for fid in face_ids {
        let (wire_ids, apex): (Vec<_>, Option<Point3>) = {
            let face = topo.face(fid)?;
            let apex = if let FaceSurface::Cone(cone) = face.surface() {
                Some(cone.apex())
            } else {
                None
            };
            (
                std::iter::once(face.outer_wire())
                    .chain(face.inner_wires().iter().copied())
                    .collect(),
                apex,
            )
        };

        for wid in wire_ids {
            let (mut oes, closed) = {
                let wire = topo.wire(wid)?;
                (wire.edges().to_vec(), wire.is_closed())
            };

            let n_removed = strip_wire_spurs(&mut oes, |out| {
                apex.is_some_and(|apex| {
                    turn_vertex_point(topo, out).is_some_and(|p| (p - apex).length() <= apex_tol)
                })
            });
            if n_removed == 0 {
                continue;
            }
            // Always write the stripped wire back when it still has an edge, so
            // the over-connected spur edge is never left behind. If stripping
            // takes the wire below three edges the face was already degenerate
            // (a spur wrapping a bigon or self-loop); the residual bigon is then
            // rejected by `validate_boolean_result` and the op drops to the mesh
            // fallback — strictly better than letting the spur survive into the
            // result. `Wire::new` only rejects an empty edge list.
            if oes.is_empty() {
                continue;
            }

            let new_wire = Wire::new(oes, closed)?;
            let new_wid = topo.add_wire(new_wire);
            let face = topo.face(fid)?;
            let outer = if face.outer_wire() == wid {
                new_wid
            } else {
                face.outer_wire()
            };
            let inner = face
                .inner_wires()
                .iter()
                .map(|&wire| if wire == wid { new_wid } else { wire })
                .collect();
            topo.set_face_boundary_wires(fid, outer, inner)?;
            removed += n_removed;
        }
    }

    Ok(removed)
}

/// Position of the vertex an oriented edge use ends at — where an out-and-back
/// pair starting with this use turns around.
fn turn_vertex_point(topo: &Topology, out: OrientedEdge) -> Option<Point3> {
    let edge = topo.edge(out.edge()).ok()?;
    if !matches!(edge.curve(), EdgeCurve::Line) {
        return None;
    }
    let vid = if out.is_forward() {
        edge.end()
    } else {
        edge.start()
    };
    topo.vertex(vid)
        .ok()
        .map(remus_topology::vertex::Vertex::point)
}

/// Strip consecutive same-edge opposite-orientation pairs (out-and-back spurs)
/// from an oriented-edge loop, including pairs exposed across the wrap-around
/// boundary. A pair whose outgoing use satisfies `keep` (it turns at a
/// singular point, see [`remove_wire_spurs`]) is left in place. Returns the
/// count removed.
fn strip_wire_spurs(oes: &mut Vec<OrientedEdge>, keep: impl Fn(OrientedEdge) -> bool) -> usize {
    let is_spur = |a: OrientedEdge, b: OrientedEdge| {
        a.edge() == b.edge() && a.is_forward() != b.is_forward() && !keep(a)
    };

    let original_len = oes.len();
    let input = std::mem::take(oes);
    let mut reduced = Vec::with_capacity(input.len());

    // A stack cancels every linear adjacent pair in one pass. Each edge is
    // pushed and popped at most once, avoiding repeated scans and Vec shifts
    // for spur-heavy, potentially imported wires.
    for edge in input {
        if reduced.last().is_some_and(|&last| is_spur(last, edge)) {
            reduced.pop();
        } else {
            reduced.push(edge);
        }
    }

    // The wire is cyclic. Linear reduction can leave inverse pairs at its two
    // ends, so peel those pairs using indices and pop (both O(1)). Removing a
    // boundary pair can expose another one. Cyclically the last use runs
    // into the first, so the last is the outgoing half of such a pair.
    let mut first = 0;
    while reduced.len().saturating_sub(first) >= 2
        && is_spur(reduced[reduced.len() - 1], reduced[first])
    {
        first += 1;
        reduced.pop();
    }

    if first > 0 {
        reduced.drain(..first);
    }
    let removed = original_len - reduced.len();
    *oes = reduced;
    removed
}

/// Align planar carriers with their directed outer boundaries.
///
/// A face-to-centroid vector cannot prove outward orientation for concave
/// solids or cavity walls. For straight, closed planar boundaries the signed
/// area vector instead certifies the carrier's sense. Face reversal (including
/// cavity material sense) is retained. Curved or unresolved boundaries are left
/// unchanged rather than guessing their orientation.
///
/// Returns the number of planar carriers corrected.
///
/// # Errors
/// Returns an error if topology lookups fail.
pub fn fix_face_orientations(
    topo: &mut Topology,
    solid: SolidId,
) -> Result<usize, crate::OperationsError> {
    let face_ids = remus_topology::explorer::solid_faces(topo, solid)?;
    let mut flips = Vec::new();
    for fid in face_ids {
        let face = topo.face(fid)?;
        let FaceSurface::Plane { normal, d } = face.surface() else {
            continue;
        };
        let edges = topo.wire(face.outer_wire())?.edges();
        if edges.len() < 3 {
            continue;
        }
        let mut points = Vec::with_capacity(edges.len());
        let mut previous_end = None;
        let mut closed = true;
        for oe in edges {
            let edge = topo.edge(oe.edge())?;
            if !matches!(edge.curve(), EdgeCurve::Line) {
                closed = false;
                break;
            }
            let (start, end) = if oe.is_forward() {
                (edge.start(), edge.end())
            } else {
                (edge.end(), edge.start())
            };
            if previous_end.is_some_and(|previous| previous != start) {
                closed = false;
                break;
            }
            points.push((start, topo.vertex(start)?.point()));
            previous_end = Some(end);
        }
        if !closed || previous_end != points.first().map(|&(id, _)| id) {
            continue;
        }
        // Work about a boundary point to avoid translation cancellation.
        let origin = points[0].1;
        let area = points
            .iter()
            .zip(points.iter().cycle().skip(1))
            .fold(Vec3::new(0., 0., 0.), |sum, ((_, a), (_, b))| {
                sum + (*a - origin).cross(*b - origin)
            });
        let alignment = area.dot(*normal);
        if alignment.is_finite() && alignment < 0.0 {
            flips.push((fid, -*normal, -*d));
        }
    }
    for &(fid, normal, d) in &flips {
        topo.face_mut(fid)?
            .set_surface(FaceSurface::Plane { normal, d });
    }
    Ok(flips.len())
}

/// Close gaps between consecutive edges in face wires.
///
/// When two consecutive edges in a wire don't share an endpoint (the end
/// of edge N doesn't match the start of edge N+1), this function closes
/// the gap by merging the mismatched vertices. This is common when
/// importing models from other CAD systems with different tolerances.
///
/// Every shell (outer plus each cavity) is scanned on its own, over every
/// boundary loop of its faces, holes included.
///
/// Returns the number of gaps closed.
///
/// # Errors
/// Returns an error if topology lookups fail.
pub fn close_wire_gaps(
    topo: &mut Topology,
    solid: SolidId,
    tolerance: f64,
) -> Result<usize, crate::OperationsError> {
    let tol = if tolerance > 0.0 {
        tolerance
    } else {
        Tolerance::new().linear
    };
    let tol_sq = tol * tol;

    let mut gaps_closed = 0;
    for slot in 0..solid_shell_ids(topo, solid)?.len() {
        gaps_closed += close_shell_wire_gaps(topo, solid, slot, tol_sq)?;
    }
    Ok(gaps_closed)
}

/// Find one gap at a time so a copied face/shell is always read through
/// the selected solid's current boundary on the next pass.
fn close_shell_wire_gaps(
    topo: &mut Topology,
    solid: SolidId,
    slot: usize,
    tol_sq: f64,
) -> Result<usize, crate::OperationsError> {
    let mut gaps_closed = 0;
    loop {
        let shell = solid_shell_ids(topo, solid)?[slot];
        let mut pair = None;
        'find: for &fid in topo.shell(shell)?.faces() {
            let face = topo.face(fid)?;
            for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                let edges = topo.wire(wid)?.edges();
                if edges.len() < 2 {
                    continue;
                }
                for (i, oe) in edges.iter().enumerate() {
                    let next = edges[(i + 1) % edges.len()];
                    let a = oe.oriented_end(topo.edge(oe.edge())?);
                    let b = next.oriented_start(topo.edge(next.edge())?);
                    if a != b
                        && (topo.vertex(a)?.point() - topo.vertex(b)?.point()).length_squared()
                            < tol_sq
                    {
                        pair = Some((b, a));
                        break 'find;
                    }
                }
            }
        }
        let Some((from, to)) = pair else {
            return Ok(gaps_closed);
        };
        let mut moved = std::collections::BTreeMap::new();
        for oe in shell_oriented_edges(topo, shell)? {
            let edge = topo.edge(oe.edge())?;
            let a = if edge.start() == from {
                to
            } else {
                edge.start()
            };
            let b = if edge.end() == from { to } else { edge.end() };
            if (a, b) != (edge.start(), edge.end()) {
                moved.insert(oe.edge(), (a, b));
            }
        }
        apply_edge_repairs(topo, solid, &moved, &std::collections::BTreeSet::new())?;
        gaps_closed += 1;
    }
}

/// Remove faces smaller than a minimum area threshold.
///
/// Faces with a bounding-box diagonal smaller than `tolerance` are
/// considered degenerate slivers and are removed from the shell.
/// This is common after boolean operations that produce micro-faces
/// at near-tangent intersections.
///
/// Returns the number of faces removed.
///
/// # Errors
/// Returns an error if topology lookups fail.
pub fn remove_small_faces(
    topo: &mut Topology,
    solid: SolidId,
    tolerance: f64,
) -> Result<usize, crate::OperationsError> {
    let tol = if tolerance > 0.0 {
        tolerance
    } else {
        Tolerance::new().linear
    };

    let solid_data = topo.solid(solid)?;
    let shell_id = solid_data.outer_shell();
    let shell = topo.shell(shell_id)?;
    let face_ids: Vec<_> = shell.faces().to_vec();

    let mut small_faces: Vec<FaceId> = Vec::new();

    for &fid in &face_ids {
        let face = topo.face(fid)?;
        let wire = topo.wire(face.outer_wire())?;

        // Compute bounding box of the face's outer wire.
        let mut min_pt = Vec3::new(f64::MAX, f64::MAX, f64::MAX);
        let mut max_pt = Vec3::new(f64::MIN, f64::MIN, f64::MIN);

        for oe in wire.edges() {
            let edge = topo.edge(oe.edge())?;
            for &vid in &[edge.start(), edge.end()] {
                let pos = topo.vertex(vid)?.point();
                min_pt = Vec3::new(
                    min_pt.x().min(pos.x()),
                    min_pt.y().min(pos.y()),
                    min_pt.z().min(pos.z()),
                );
                max_pt = Vec3::new(
                    max_pt.x().max(pos.x()),
                    max_pt.y().max(pos.y()),
                    max_pt.z().max(pos.z()),
                );
            }
        }

        let diagonal = (max_pt - min_pt).length();
        if diagonal < tol {
            small_faces.push(fid);
        }
    }

    if small_faces.is_empty() {
        return Ok(0);
    }

    let removed_count = small_faces.len();
    let small_set: std::collections::HashSet<usize> =
        small_faces.iter().map(|f| f.index()).collect();

    // Rebuild the shell without the small faces.
    let remaining: Vec<FaceId> = face_ids
        .into_iter()
        .filter(|f| !small_set.contains(&f.index()))
        .collect();

    if remaining.is_empty() {
        return Ok(0); // Don't remove ALL faces
    }

    let new_shell =
        remus_topology::shell::Shell::new(remaining).map_err(crate::OperationsError::Topology)?;
    *topo.shell_mut(shell_id)? = new_shell;

    Ok(removed_count)
}

/// Remove duplicate (coincident) faces from a solid.
///
/// This conservative pass only removes unperforated planar polygon faces whose
/// ordered boundary vertices coincide with the same winding and whose effective
/// normals agree. Curved/perforated faces are retained until their trimmed
/// regions can be compared in parameter space.
///
/// Returns the number of duplicate faces removed.
///
/// # Errors
/// Returns an error if topology lookups fail.
pub fn remove_duplicate_faces(
    topo: &mut Topology,
    solid: SolidId,
    tolerance: f64,
) -> Result<usize, crate::OperationsError> {
    const NORMAL_PARALLEL_COS_TOL: f64 = 1e-6;

    let tol = if tolerance > 0.0 {
        tolerance
    } else {
        Tolerance::new().linear
    };

    let solid_data = topo.solid(solid)?;
    let shell_id = solid_data.outer_shell();
    let shell = topo.shell(shell_id)?;
    let face_ids: Vec<_> = shell.faces().to_vec();

    // (face, effective plane normal, ordered outer-boundary vertices).
    let mut face_data: Vec<(FaceId, Vec3, Vec<Point3>)> = Vec::new();

    for &fid in &face_ids {
        let face = topo.face(fid)?;
        if !face.inner_wires().is_empty() {
            continue;
        }
        let Some(normal) = face
            .effective_plane_normal()
            .and_then(|normal| normal.normalize().ok())
        else {
            continue;
        };

        let wire = topo.wire(face.outer_wire())?;
        let mut points = Vec::with_capacity(wire.edges().len());
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge())?;
            if !matches!(edge.curve(), EdgeCurve::Line) {
                points.clear();
                break;
            }
            points.push(topo.vertex(oe.oriented_start(edge))?.point());
        }
        if !points.is_empty() {
            face_data.push((fid, normal, points));
        }
    }

    // Mark the later face of each exact geometric duplicate pair.
    let mut duplicates: std::collections::HashSet<usize> = std::collections::HashSet::new();

    for i in 0..face_data.len() {
        if duplicates.contains(&face_data[i].0.index()) {
            continue;
        }
        for j in (i + 1)..face_data.len() {
            if duplicates.contains(&face_data[j].0.index()) {
                continue;
            }

            let (_, normal_a, points_a) = &face_data[i];
            let (fid_j, normal_b, points_b) = &face_data[j];
            if points_a.len() != points_b.len() {
                continue;
            }
            if normal_a.dot(*normal_b) < 1.0 - NORMAL_PARALLEL_COS_TOL {
                continue;
            }
            if boundaries_coincide_with_same_winding(points_a, points_b, tol) {
                duplicates.insert(fid_j.index());
            }
        }
    }

    if duplicates.is_empty() {
        return Ok(0);
    }

    let removed_count = duplicates.len();

    // Rebuild shell without duplicates.
    let remaining: Vec<FaceId> = face_ids
        .into_iter()
        .filter(|f| !duplicates.contains(&f.index()))
        .collect();

    if remaining.is_empty() {
        return Ok(0);
    }

    let new_shell =
        remus_topology::shell::Shell::new(remaining).map_err(crate::OperationsError::Topology)?;
    *topo.shell_mut(shell_id)? = new_shell;

    Ok(removed_count)
}

fn boundaries_coincide_with_same_winding(a: &[Point3], b: &[Point3], tolerance: f64) -> bool {
    if a.is_empty() || a.len() != b.len() {
        return false;
    }

    (0..b.len()).any(|offset| {
        (a[0] - b[offset]).length() < tolerance
            && (0..a.len())
                .all(|index| (a[index] - b[(offset + index) % b.len()]).length() < tolerance)
    })
}

// ── Face Unification ──────────────────────────────────────────────

/// Compare two face surfaces for geometric equivalence.
///
/// Two surfaces are equivalent if they represent the same infinite surface
/// (e.g., same plane, same cylinder axis/radius). This is the same logic
/// used by wireframe edge filtering in `tessellate.rs`.
/// Check if two surfaces are geometrically equivalent.
#[must_use]
pub fn surfaces_equivalent_pub(a: &FaceSurface, b: &FaceSurface) -> bool {
    surfaces_equivalent(a, b)
}

fn surfaces_equivalent(a: &FaceSurface, b: &FaceSurface) -> bool {
    let tol = Tolerance::new();
    let lin = tol.linear;
    let ang = tol.angular;

    match (a, b) {
        (FaceSurface::Plane { normal: na, d: da }, FaceSurface::Plane { normal: nb, d: db }) => {
            // Relaxed tolerance for plane comparison. Mesh boolean and face
            // splitting create coplanar triangles whose normals differ by
            // varying amounts from floating-point cross-product computation.
            // 1e-4 radians (~0.006°) and 1e-3 mm are tight enough to avoid
            // false merges while allowing mesh-derived coplanar faces to unify.
            let plane_ang = 1e-4_f64;
            let plane_lin = 1e-3_f64;
            let dot = na.dot(*nb);
            (dot.abs() - 1.0).abs() < plane_ang && (da - db * dot.signum()).abs() < plane_lin
        }
        (FaceSurface::Cylinder(ca), FaceSurface::Cylinder(cb)) => {
            (ca.radius() - cb.radius()).abs() < lin
                && ca.axis().dot(cb.axis()).abs() > 1.0 - ang
                && {
                    let d = cb.origin() - ca.origin();
                    d.cross(ca.axis()).length_squared() < lin * lin
                }
        }
        (FaceSurface::Cone(ca), FaceSurface::Cone(cb)) => {
            (ca.half_angle() - cb.half_angle()).abs() < ang
                && ca.axis().dot(cb.axis()).abs() > 1.0 - ang
                && {
                    let d = cb.apex() - ca.apex();
                    d.dot(d) < lin * lin
                }
        }
        (FaceSurface::Sphere(sa), FaceSurface::Sphere(sb)) => {
            (sa.radius() - sb.radius()).abs() < lin && {
                let d = sb.center() - sa.center();
                d.dot(d) < lin * lin
            }
        }
        (FaceSurface::Torus(ta), FaceSurface::Torus(tb)) => {
            (ta.major_radius() - tb.major_radius()).abs() < lin
                && (ta.minor_radius() - tb.minor_radius()).abs() < lin
                && ta.z_axis().dot(tb.z_axis()).abs() > 1.0 - ang
                && {
                    let d = tb.center() - ta.center();
                    d.dot(d) < lin * lin
                }
        }
        // Different surface types are never equivalent.
        (
            FaceSurface::Plane { .. }
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_)
            | FaceSurface::Nurbs(_),
            _,
        ) => false,
    }
}

/// Check that two faces' normals point in the same direction at their shared edge.
///
/// Evaluates the surface normal on both faces at a shared boundary vertex.
/// Returns `false` if normals point in opposite directions (dot product < 0),
/// preventing merging of faces on opposite sides of the same surface.
/// Also returns `false` when the check cannot be evaluated (no shared vertex
/// found, projection failure) — safe default that prevents silent bypass.
fn normals_compatible_at_edge(
    topo: &Topology,
    face_a: FaceId,
    face_b: FaceId,
    surface: &FaceSurface,
) -> bool {
    // For plane faces, compare plane normals directly.
    if let FaceSurface::Plane { normal: na, .. } = surface {
        let Ok(fb) = topo.face(face_b) else {
            return false;
        };
        let nb = match fb.surface() {
            FaceSurface::Plane { normal, .. } => *normal,
            _ => return false,
        };
        let Ok(fa) = topo.face(face_a) else {
            return false;
        };
        let eff_na = if fa.is_reversed() { -*na } else { *na };
        let eff_nb = if fb.is_reversed() { -nb } else { nb };
        return eff_na.dot(eff_nb) > 0.0;
    }

    // For curved surfaces, sample the normal at a shared vertex.
    let sample_pt = find_shared_vertex(topo, face_a, face_b);
    let Some(pt) = sample_pt else {
        return false; // Can't verify — skip merge to be safe
    };
    let Ok(fa) = topo.face(face_a) else {
        return false;
    };
    let Ok(fb) = topo.face(face_b) else {
        return false;
    };
    let uv_a = fa.surface().project_point(pt);
    let uv_b = fb.surface().project_point(pt);
    let (Some((ua, va)), Some((ub, vb))) = (uv_a, uv_b) else {
        return false;
    };
    let mut na = fa.surface().normal(ua, va);
    let mut nb = fb.surface().normal(ub, vb);
    if fa.is_reversed() {
        na = -na;
    }
    if fb.is_reversed() {
        nb = -nb;
    }
    na.dot(nb) > 0.0
}

/// Find a vertex shared between two faces' outer and inner wires.
fn find_shared_vertex(
    topo: &Topology,
    face_a: FaceId,
    face_b: FaceId,
) -> Option<remus_math::vec::Point3> {
    let fa = topo.face(face_a).ok()?;
    let fb = topo.face(face_b).ok()?;

    // Collect vertex indices AND quantized positions from face B.
    let mut b_verts: std::collections::HashSet<usize> = std::collections::HashSet::new();
    let mut b_positions: std::collections::HashSet<QVPos> = std::collections::HashSet::new();
    for wid in std::iter::once(fb.outer_wire()).chain(fb.inner_wires().iter().copied()) {
        let Ok(wire) = topo.wire(wid) else { continue };
        for oe in wire.edges() {
            let Ok(e) = topo.edge(oe.edge()) else {
                continue;
            };
            for &vid in &[e.start(), e.end()] {
                b_verts.insert(vid.index());
                if let Ok(v) = topo.vertex(vid) {
                    b_positions.insert(quantize_vertex(v.point()));
                }
            }
        }
    }

    // Find first matching vertex in face A.
    // Try VertexId matching first, then fall back to position matching
    // for GFA faces with different VertexIds at the same position.
    // Position fallback uses quantize_vertex (1e7 scale = 1/tolerance).
    // Only reliably matches vertices from the same computation path
    // (bit-identical or within one grid cell). Vertices that straddle
    // a grid-cell boundary may not match — this is a safe false negative
    // (normals_compatible_at_edge returns false, preventing merge).
    for wid in std::iter::once(fa.outer_wire()).chain(fa.inner_wires().iter().copied()) {
        let Ok(wire) = topo.wire(wid) else { continue };
        for oe in wire.edges() {
            let Ok(e) = topo.edge(oe.edge()) else {
                continue;
            };
            for &vid in &[e.start(), e.end()] {
                if b_verts.contains(&vid.index()) {
                    return topo
                        .vertex(vid)
                        .ok()
                        .map(remus_topology::vertex::Vertex::point);
                }
                if let Ok(v) = topo.vertex(vid) {
                    let qp = quantize_vertex(v.point());
                    if b_positions.contains(&qp) {
                        return Some(v.point());
                    }
                }
            }
        }
    }
    None
}

/// Union-Find: find root with path compression.
fn uf_find(parent: &mut [usize], mut x: usize) -> usize {
    while parent[x] != x {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    x
}

/// Union-Find: merge two sets.
fn uf_union(parent: &mut [usize], a: usize, b: usize) {
    let ra = uf_find(parent, a);
    let rb = uf_find(parent, b);
    if ra != rb {
        parent[rb] = ra;
    }
}

/// Partition two-use edges in input order, retaining doubled seams separately
/// from internal edges. Cross-group and non-manifold edges remain boundaries.
fn index_unify_group_edges<'a>(
    edges: impl Iterator<Item = (usize, &'a [FaceId])>,
    face_groups: &HashMap<FaceId, usize>,
    group_count: usize,
) -> Vec<Vec<(usize, bool)>> {
    let mut grouped = vec![Vec::new(); group_count];
    for (edge, faces) in edges {
        count_unify_edge_visit();
        let [a, b] = faces else { continue };
        if let (Some(&ga), Some(&gb)) = (face_groups.get(a), face_groups.get(b))
            && ga == gb
        {
            grouped[ga].push((edge, a == b));
        }
    }
    grouped
}

#[cfg(test)]
std::thread_local! {
    static UNIFY_EDGE_VISITS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

#[inline]
fn count_unify_edge_visit() {
    #[cfg(test)]
    UNIFY_EDGE_VISITS.with(|count| count.set(count.get() + 1));
}

/// Unify adjacent faces that lie on the same geometric surface.
///
/// This merges co-surface face fragments produced by boolean operations
/// back into single faces, reducing face count and improving topology
/// quality.
///
/// The algorithm:
/// 1. Build an edge→face adjacency map
/// 2. Group faces by surface equivalence using connected-component analysis
/// 3. For each group of ≥2 faces, merge their outer wires by removing
///    internal shared edges and splicing the remaining edge chains
/// 4. Rebuild the shell with unified faces
///
/// Returns the number of faces removed by unification.
///
/// # Errors
///
/// Returns an error if topology lookups fail.
pub fn unify_faces(topo: &mut Topology, solid: SolidId) -> Result<usize, crate::OperationsError> {
    Ok(unify_faces_with_history(topo, solid)?.faces_merged)
}

/// What [`unify_faces_checked`] learned about the solid while unifying it.
///
/// `unify_faces` needs the strict verdicts on its input and on its merged
/// candidate to decide whether a merge may be rejected. Callers that need
/// those verdicts — a boolean gate that would otherwise validate the same
/// solid again — read them here instead of paying for further strict
/// validations. The candidate is validated only when a merge happened;
/// otherwise the solid is the input and so is its verdict.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct UnifyFacesReport {
    /// Faces removed by unification; zero when nothing merged or the merge
    /// was reverted.
    pub faces_merged: usize,
    /// Strict validation error count of the solid before unification.
    pub input_errors: usize,
    /// Strict validation error count of the solid as it stands after the
    /// call: the merged candidate when it was kept, the unchanged input when
    /// the merge was reverted.
    pub result_errors: usize,
    /// A merge was computed but rolled back because the merged candidate
    /// failed strict validation while the input had passed it.
    pub reverted: bool,
}

/// [`unify_faces`] that also reports the strict validations it performs.
///
/// Same merge, same acceptance rule and same tolerances as [`unify_faces`];
/// the only addition is that the input is always strictly validated, and an
/// input that already fails has its merged result validated too, so
/// `result_errors` is always the verdict on the solid the caller is left
/// holding. When nothing merges, that solid is the input and the one
/// validation answers both counts.
///
/// # Errors
///
/// Returns an error if topology lookups fail.
pub fn unify_faces_checked(
    topo: &mut Topology,
    solid: SolidId,
) -> Result<UnifyFacesReport, crate::OperationsError> {
    let input_errors = crate::validate::validate_solid(topo, solid)?.error_count();
    let plan = plan_unify(topo, solid)?;
    let (history, verdict) = merge_planned(topo, solid, &plan, input_errors == 0)?;
    let (result_errors, reverted) = match verdict {
        MergedVerdict::Input { reverted } => (input_errors, reverted),
        MergedVerdict::Candidate { error_count } => (error_count, false),
    };
    Ok(UnifyFacesReport {
        faces_merged: history.faces_merged,
        input_errors,
        result_errors,
        reverted,
    })
}

/// Which merges a scoped unification ([`unify_faces_checked_scoped`])
/// carries out.
pub(crate) struct UnifyScope<'a> {
    /// Keep one shared ruling as the seam of a cylinder or cone group whose
    /// merge would otherwise leave a full-turn band with no seam (two
    /// boss-wall pieces split along two rulings by a boolean).
    pub(crate) keep_band_seam: bool,
    /// Merge only groups of planar faces: curved faces keep their pieces.
    pub(crate) planar_only: bool,
    /// Merge a group only when this accepts its faces.
    pub(crate) allow: &'a dyn Fn(&[FaceId]) -> bool,
}

/// [`unify_faces_checked`] restricted to the groups `scope` allows, and
/// optionally keeping a full-turn band's seam. Every merge it carries out is
/// the same as [`unify_faces_checked`]'s.
///
/// # Errors
/// Returns an error if a topology lookup fails.
pub(crate) fn unify_faces_checked_scoped(
    topo: &mut Topology,
    solid: SolidId,
    scope: &UnifyScope<'_>,
) -> Result<UnifyFacesReport, crate::OperationsError> {
    let input_errors = crate::validate::validate_solid(topo, solid)?.error_count();
    let mut plan = plan_unify(topo, solid)?;
    plan.keep_band_seam = scope.keep_band_seam;
    let mut kept = Vec::with_capacity(plan.merge_groups.len());
    for group in std::mem::take(&mut plan.merge_groups) {
        let faces: Vec<FaceId> = group.iter().map(|&at| plan.all_face_ids[at]).collect();
        let Some(&first) = faces.first() else {
            continue;
        };
        if scope.planar_only && !topo.face(first)?.surface().is_planar() {
            continue;
        }
        if (scope.allow)(&faces) {
            kept.push(group);
        }
    }
    plan.merge_groups = kept;
    let (history, verdict) = merge_planned(topo, solid, &plan, input_errors == 0)?;
    let (result_errors, reverted) = match verdict {
        MergedVerdict::Input { reverted } => (input_errors, reverted),
        MergedVerdict::Candidate { error_count } => (error_count, false),
    };
    Ok(UnifyFacesReport {
        faces_merged: history.faces_merged,
        input_errors,
        result_errors,
        reverted,
    })
}

/// Merge co-surface faces only when the resulting solid passes strict validation.
///
/// Returns the number of removed faces. A declined merge leaves the input
/// solid in place and returns zero. Callers needing the input's strict error
/// count can use [`unify_faces_checked`].
///
/// # Errors
/// Returns an error if a topology lookup fails.
pub fn unify_faces_if_strict(
    topo: &mut Topology,
    solid: SolidId,
) -> Result<usize, crate::OperationsError> {
    // Preserve malformed-input errors before planning. The orientation probe
    // only adds issues to this report. Its verdict on the input cannot change
    // whether the strictly validated candidate is accepted.
    crate::validate::validate_solid_with_options(
        topo,
        solid,
        &crate::validate::ValidationOptions {
            orientation: crate::validate::OrientationCheck::Skip,
            ..Default::default()
        },
    )?;
    let plan = plan_unify(topo, solid)?;
    let (history, verdict) = merge_planned(topo, solid, &plan, true)?;
    Ok(match verdict {
        MergedVerdict::Candidate { error_count: 0 } => history.faces_merged,
        _ => 0,
    })
}

/// Construction history for [`unify_faces`].
pub(crate) struct FaceUnifyHistory {
    pub(crate) faces_merged: usize,
    pub(crate) modified: Vec<(FaceId, FaceId)>,
}

enum UnifyTransactionError {
    Operation(crate::OperationsError),
    InvalidCandidate {
        faces_merged: usize,
        error_count: usize,
    },
}

impl From<crate::OperationsError> for UnifyTransactionError {
    fn from(error: crate::OperationsError) -> Self {
        Self::Operation(error)
    }
}

/// [`unify_faces`] with the exact input-face to final-face association recorded
/// by the merge groups that rebuild the shell.
///
/// # Errors
///
/// Returns an error if topology lookups fail.
pub(crate) fn unify_faces_with_history(
    topo: &mut Topology,
    solid: SolidId,
) -> Result<FaceUnifyHistory, crate::OperationsError> {
    unify_faces_with_history_where(topo, solid, |_, faces| faces.first().copied())
}

/// [`unify_faces_with_history`], merging only the planned groups `select`
/// takes: it is shown each group's faces before anything is merged and
/// names the group face whose carrier and orientation the merged face
/// keeps, or `None` to leave the group as it stands.
///
/// # Errors
///
/// Returns an error if topology lookups fail.
pub(crate) fn unify_faces_with_history_where(
    topo: &mut Topology,
    solid: SolidId,
    select: impl Fn(&Topology, &[FaceId]) -> Option<FaceId>,
) -> Result<FaceUnifyHistory, crate::OperationsError> {
    unify_faces_with_history_selecting(topo, solid, |topo, faces| {
        let keep = select(topo, faces)?;
        Some(
            std::iter::once(keep)
                .chain(faces.iter().copied().filter(|&face| face != keep))
                .collect(),
        )
    })
}

/// [`unify_faces_with_history_where`], merging for each planned group only
/// the faces `select` names: the first keeps its carrier and orientation,
/// and the rest are merged into it; the group's other faces are left as
/// they stand. A selection of fewer than two of the group's faces, or of a
/// face outside it, leaves the whole group as it stands.
///
/// # Errors
///
/// Returns an error if topology lookups fail.
pub(crate) fn unify_faces_with_history_selecting(
    topo: &mut Topology,
    solid: SolidId,
    select: impl Fn(&Topology, &[FaceId]) -> Option<Vec<FaceId>>,
) -> Result<FaceUnifyHistory, crate::OperationsError> {
    // Only the revert rule reads the input verdict here, and only after a
    // merge, so the orientation probe (nearly all of a strict validation on
    // curved faces) waits for a planned merge on an input that passed
    // everything else; its issues are all errors. Validating before planning
    // keeps a malformed input's error, since the probe's only fallible steps
    // are lookups the rest of the validator has already made.
    let input = crate::validate::validate_solid_with_options(
        topo,
        solid,
        &crate::validate::ValidationOptions {
            orientation: crate::validate::OrientationCheck::Skip,
            ..Default::default()
        },
    )?;
    let mut plan = plan_unify(topo, solid)?;
    let faces = &plan.all_face_ids;
    let mut group_faces = Vec::new();
    plan.merge_groups.retain_mut(|group| {
        group_faces.clear();
        group_faces.extend(group.iter().map(|&at| faces[at]));
        let Some(chosen) = select(topo, &group_faces) else {
            return false;
        };
        let distinct: HashSet<FaceId> = chosen.iter().copied().collect();
        if chosen.len() < 2
            || distinct.len() != chosen.len()
            || chosen.iter().any(|face| !group_faces.contains(face))
        {
            return false;
        }
        group.retain(|&at| distinct.contains(&faces[at]));
        let Some(keep) = group.iter().position(|&at| faces[at] == chosen[0]) else {
            return false;
        };
        // The merge takes its carrier from the group's first face.
        group[..=keep].rotate_right(1);
        true
    });
    if plan.merge_groups.is_empty() {
        return Ok(plan.unchanged());
    }
    let input_was_valid =
        input.is_valid() && crate::validate::orientation_error_count(topo, solid)? == 0;
    let (history, _) = merge_planned(topo, solid, &plan, input_was_valid)?;
    Ok(history)
}

/// Which strict verdict describes the solid [`merge_planned`] leaves behind.
enum MergedVerdict {
    /// The solid is the input: nothing merged, or the merge was reverted.
    Input { reverted: bool },
    /// The merged candidate was kept with this strict error count.
    Candidate { error_count: usize },
}

/// The shared tail of [`unify_faces_with_history`] and
/// [`unify_faces_checked`]: the transacted merge, one strict validation of the
/// candidate when a merge happened, and the revert rule.
fn merge_planned<V: std::ops::Deref<Target = [FaceId]>>(
    topo: &mut Topology,
    solid: SolidId,
    plan: &UnifyPlan<V>,
    input_was_valid: bool,
) -> Result<(FaceUnifyHistory, MergedVerdict), crate::OperationsError> {
    if plan.merge_groups.is_empty() {
        return Ok((plan.unchanged(), MergedVerdict::Input { reverted: false }));
    }
    match remus_topology::transaction::run_transacted(topo, |topo| {
        let result = apply_unify(topo, plan)?;
        if result.faces_merged == 0 {
            // Nothing was consumed, so the shell was not rebuilt and the
            // solid is still the input; only orphan edges were added.
            return Ok((result, MergedVerdict::Input { reverted: false }));
        }
        let validation = crate::validate::validate_solid(topo, solid)?;
        if input_was_valid && !validation.is_valid() {
            return Err(UnifyTransactionError::InvalidCandidate {
                faces_merged: result.faces_merged,
                error_count: validation.error_count(),
            });
        }
        let error_count = validation.error_count();
        Ok((result, MergedVerdict::Candidate { error_count }))
    }) {
        Ok(merged) => Ok(merged),
        Err(UnifyTransactionError::InvalidCandidate {
            faces_merged,
            error_count,
        }) => {
            log::warn!(
                "unify_faces: reverting {} face merge(s) because the candidate failed strict validation with {} error(s)",
                faces_merged,
                error_count
            );
            Ok((plan.unchanged(), MergedVerdict::Input { reverted: true }))
        }
        Err(UnifyTransactionError::Operation(error)) => Err(error),
    }
}

/// Steps 1–3 of [`unify_faces`]: which faces merge, decided without touching
/// the topology. It owns everything [`apply_unify`] reads, so the decision is
/// made before any transaction opens. `V` is the explorer's per-edge face
/// list, read only as a slice.
struct UnifyPlan<V> {
    shell_id: remus_topology::shell::ShellId,
    all_face_ids: Vec<FaceId>,
    edge_face_map: std::collections::BTreeMap<usize, V>,
    /// Positions in `all_face_ids`, each group sorted and the groups ordered
    /// by their first position. The merged face takes the carrier of its
    /// group's first face, so a caller choosing that carrier
    /// ([`unify_faces_with_history_where`]) moves its face to the front.
    merge_groups: Vec<Vec<usize>>,
    /// Keep one shared ruling of a cylinder or cone group as the merged
    /// face's seam when dropping every shared edge would leave a full-turn
    /// band with no seam (see [`band_seam_ruling`]). Off for every public
    /// entry point, which keep their merges byte for byte.
    keep_band_seam: bool,
}

impl<V> UnifyPlan<V> {
    /// The history of a call that leaves every face in place.
    fn unchanged(&self) -> FaceUnifyHistory {
        FaceUnifyHistory {
            faces_merged: 0,
            modified: self.all_face_ids.iter().map(|&face| (face, face)).collect(),
        }
    }
}

/// The unvalidated, untransacted merge, kept as the stage the scaling guard
/// and the differential oracle drive directly.
#[cfg(test)]
fn unify_faces_with_history_impl(
    topo: &mut Topology,
    solid: SolidId,
) -> Result<FaceUnifyHistory, crate::OperationsError> {
    let plan = plan_unify(topo, solid)?;
    apply_unify(topo, &plan)
}

#[allow(clippy::too_many_lines)]
fn plan_unify(
    topo: &Topology,
    solid: SolidId,
) -> Result<UnifyPlan<impl std::ops::Deref<Target = [FaceId]> + use<>>, crate::OperationsError> {
    let solid_data = topo.solid(solid)?;
    let shell_id = solid_data.outer_shell();
    let shell = topo.shell(shell_id)?;
    let all_face_ids: Vec<FaceId> = shell.faces().to_vec();
    let original_count = all_face_ids.len();

    if original_count < 2 {
        return Ok(UnifyPlan {
            shell_id,
            all_face_ids,
            edge_face_map: std::collections::BTreeMap::new(),
            merge_groups: Vec::new(),
            keep_band_seam: false,
        });
    }

    // Step 1: Build edge→face map (topology-shared edges).
    let edge_face_map = remus_topology::explorer::edge_to_face_map(topo, solid)?;

    // Step 1b: Build geometric edge→face map for unshared curved edges.
    // Groups edges by (vertex_pair, curve_geometry) so that Circle edges with
    // the same center/radius/normal connecting the same vertices are treated
    // as the same edge for face adjacency purposes.
    #[allow(clippy::type_complexity)]
    let mut geom_edge_faces: HashMap<(usize, usize, u8, i64, i64, i64, i64), Vec<FaceId>> =
        HashMap::new();
    let q = |v: f64| -> i64 { (v * 1e5).round() as i64 };
    for &fid in &all_face_ids {
        let face = topo.face(fid)?;
        // Check outer wire + inner wires for geometric edge adjacency.
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wid)?;
            for oe in wire.edges() {
                let edge = topo.edge(oe.edge())?;
                let si = edge.start().index();
                let ei = edge.end().index();
                let (kmin, kmax) = if si <= ei { (si, ei) } else { (ei, si) };
                #[allow(clippy::type_complexity)]
                let key: Option<(usize, usize, u8, i64, i64, i64, i64)> = match edge.curve() {
                    remus_topology::edge::EdgeCurve::Circle(c) => {
                        let center = c.center();
                        Some((
                            kmin,
                            kmax,
                            1, // Circle type tag.
                            q(center.x()),
                            q(center.y()),
                            q(center.z()),
                            q(c.radius()),
                        ))
                    }
                    remus_topology::edge::EdgeCurve::Ellipse(e) => {
                        let center = e.center();
                        Some((
                            kmin,
                            kmax,
                            2, // Ellipse type tag.
                            q(center.x()),
                            q(center.y()),
                            q(center.z()),
                            q(e.semi_major()),
                        ))
                    }
                    // No geometric key is minted for these, so they fall back
                    // to topological edge identity rather than being merged by
                    // a coarse quantized key.
                    remus_topology::edge::EdgeCurve::Line
                    | remus_topology::edge::EdgeCurve::Hyperbola(_)
                    | remus_topology::edge::EdgeCurve::Parabola(_)
                    | remus_topology::edge::EdgeCurve::NurbsCurve(_) => None,
                };
                if let Some(k) = key {
                    geom_edge_faces.entry(k).or_default().push(fid);
                }
            }
        }
    }

    // Step 1c: Position-based edge adjacency for GFA results with duplicate vertices.
    // GFA sub-faces from different original faces have different EdgeIds at the
    // same position. Group faces by quantized vertex-pair position to catch
    // adjacencies that the topology-based edge_face_map misses.
    let pos_scale = 1e7_f64; // 1.0 / default linear tolerance
    #[allow(clippy::type_complexity)]
    let mut pos_edge_faces: HashMap<((i64, i64, i64), (i64, i64, i64)), Vec<FaceId>> =
        HashMap::new();
    for &fid in &all_face_ids {
        let face = topo.face(fid)?;
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wid)?;
            for oe in wire.edges() {
                let edge = topo.edge(oe.edge())?;
                let sp = topo.vertex(edge.start())?.point();
                let ep = topo.vertex(edge.end())?.point();
                let qs = (
                    (sp.x() * pos_scale).round() as i64,
                    (sp.y() * pos_scale).round() as i64,
                    (sp.z() * pos_scale).round() as i64,
                );
                let qe = (
                    (ep.x() * pos_scale).round() as i64,
                    (ep.y() * pos_scale).round() as i64,
                    (ep.z() * pos_scale).round() as i64,
                );
                let key = if qs <= qe { (qs, qe) } else { (qe, qs) };
                pos_edge_faces.entry(key).or_default().push(fid);
            }
        }
    }

    // Step 2: Find connected components of faces sharing edges on the same surface.
    let face_index_map: HashMap<usize, usize> = all_face_ids
        .iter()
        .enumerate()
        .map(|(i, fid)| (fid.index(), i))
        .collect();

    let n = all_face_ids.len();
    let mut parent: Vec<usize> = (0..n).collect();

    // Union faces sharing topology edges on the same surface.
    // Before merging, check that face normals at a shared vertex point in
    // the same direction. This prevents merging faces on opposite sides of
    // the same surface (e.g., opposite cylinder walls, or coplanar faces
    // with opposite normals from a shelled solid).
    for faces in edge_face_map.values() {
        if faces.len() < 2 {
            continue;
        }
        for i in 0..faces.len() {
            for j in (i + 1)..faces.len() {
                let fa_idx = match face_index_map.get(&faces[i].index()) {
                    Some(&idx) => idx,
                    None => continue,
                };
                let fb_idx = match face_index_map.get(&faces[j].index()) {
                    Some(&idx) => idx,
                    None => continue,
                };
                let surface_a = topo.face(faces[i])?.surface().clone();
                let surface_b = topo.face(faces[j])?.surface().clone();
                if !surfaces_equivalent(&surface_a, &surface_b) {
                    continue;
                }
                // Normal direction pre-check: evaluate normals at a shared
                // vertex on both faces. If normals point in opposite
                // directions, the faces are on opposite sides of the surface
                // and must NOT be merged.
                if !normals_compatible_at_edge(topo, faces[i], faces[j], &surface_a) {
                    continue;
                }
                uf_union(&mut parent, fa_idx, fb_idx);
            }
        }
    }

    // Union faces sharing geometrically-equivalent curved edges on the same surface.
    for faces in geom_edge_faces.values() {
        if faces.len() < 2 {
            continue;
        }
        for i in 0..faces.len() {
            for j in (i + 1)..faces.len() {
                let fa_idx = match face_index_map.get(&faces[i].index()) {
                    Some(&idx) => idx,
                    None => continue,
                };
                let fb_idx = match face_index_map.get(&faces[j].index()) {
                    Some(&idx) => idx,
                    None => continue,
                };
                let surface_a = topo.face(faces[i])?.surface().clone();
                let surface_b = topo.face(faces[j])?.surface().clone();
                if surfaces_equivalent(&surface_a, &surface_b)
                    && normals_compatible_at_edge(topo, faces[i], faces[j], &surface_a)
                {
                    uf_union(&mut parent, fa_idx, fb_idx);
                }
            }
        }
    }

    // Union faces sharing edges at the same position (different EdgeIds).
    // This catches GFA sub-faces from different original faces that have
    // different EdgeIds at the same geometric position.
    for faces in pos_edge_faces.values() {
        if faces.len() < 2 {
            continue;
        }
        // Deduplicate face IDs (same face can appear multiple times)
        let mut unique: Vec<FaceId> = faces.clone();
        unique.compact_sort_by_key(|f| f.index());
        unique.dedup();
        if unique.len() < 2 {
            continue;
        }
        for i in 0..unique.len() {
            for j in (i + 1)..unique.len() {
                let fa_idx = match face_index_map.get(&unique[i].index()) {
                    Some(&idx) => idx,
                    None => continue,
                };
                let fb_idx = match face_index_map.get(&unique[j].index()) {
                    Some(&idx) => idx,
                    None => continue,
                };
                let surface_a = topo.face(unique[i])?.surface().clone();
                let surface_b = topo.face(unique[j])?.surface().clone();
                if surfaces_equivalent(&surface_a, &surface_b)
                    && normals_compatible_at_edge(topo, unique[i], unique[j], &surface_a)
                {
                    uf_union(&mut parent, fa_idx, fb_idx);
                }
            }
        }
    }

    // Step 3: Group faces by their root.
    let mut groups: HashMap<usize, Vec<usize>> = HashMap::new();
    for i in 0..n {
        let root = uf_find(&mut parent, i);
        groups.entry(root).or_default().push(i);
    }

    // Only process groups with ≥2 faces.
    // Sort groups by their lowest face index so downstream processing
    // (especially `canonical_vtx` first-seen-wins) is deterministic.
    // Without the sort, `groups.into_values()` returns groups in HashMap
    // iteration order, and the first group to insert a vertex into
    // `canonical_vtx` "wins" the canonical mapping — which then drives
    // different edge re-allocations between runs.
    let mut merge_groups: Vec<Vec<usize>> = groups.into_values().filter(|g| g.len() >= 2).collect();
    for g in &mut merge_groups {
        g.compact_sort_unstable();
    }
    merge_groups.compact_sort_unstable_by_key(|g| g.first().copied().unwrap_or(usize::MAX));

    Ok(UnifyPlan {
        shell_id,
        all_face_ids,
        edge_face_map,
        merge_groups,
        keep_band_seam: false,
    })
}

/// Steps 4–6 of [`unify_faces`]: rebuild the shell from a [`UnifyPlan`].
/// Adds entities only; the shell is replaced only when a group was consumed.
#[allow(clippy::too_many_lines)]
fn apply_unify<V: std::ops::Deref<Target = [FaceId]>>(
    topo: &mut Topology,
    plan: &UnifyPlan<V>,
) -> Result<FaceUnifyHistory, crate::OperationsError> {
    /// Maximum boundary edges for a merged face. Groups whose boundary
    /// exceeds this are skipped to prevent O(N²) slowdowns in subsequent
    /// boolean intersection computations. 200 edges is generous for any
    /// practical merged face (a merged rectangle has 4-20 edges).
    const MAX_BOUNDARY_EDGES: usize = 200;

    let shell_id = plan.shell_id;
    let all_face_ids = &plan.all_face_ids;
    let merge_groups = &plan.merge_groups;
    let original_count = all_face_ids.len();

    if merge_groups.is_empty() {
        return Ok(plan.unchanged());
    }

    // Step 4: Pre-compute boundary edges for all merge groups and build
    // a global edge replacement map. This ensures all merged faces share
    // canonical vertices at junction points where edges from different
    // input solids meet at the same position.

    #[allow(clippy::items_after_statements)]
    struct MergeGroupData {
        face_ids: Vec<FaceId>,
        boundary_edges: Vec<OrientedEdge>,
        inner_wires: Vec<remus_topology::wire::WireId>,
        surface: FaceSurface,
        reversed: bool,
    }

    let mut group_data: Vec<MergeGroupData> = Vec::new();

    // Index once: rescanning every edge for every group is quadratic on
    // triangulated solids with many small coplanar regions.
    let mut face_groups = HashMap::new();
    for (group, faces) in merge_groups.iter().enumerate() {
        for &i in faces {
            face_groups.insert(all_face_ids[i], group);
        }
    }
    let group_edges = index_unify_group_edges(
        plan.edge_face_map
            .iter()
            .map(|(&edge, faces)| (edge, &**faces)),
        &face_groups,
        merge_groups.len(),
    );

    for (group, shared_edges) in merge_groups.iter().zip(&group_edges) {
        let group_face_ids: Vec<FaceId> = group.iter().map(|&i| all_face_ids[i]).collect();

        let mut internal_edges: HashSet<usize> = HashSet::new();

        // The seam meridian of a periodic group surface, as the `u` of a
        // seam Line edge — one a face in the group uses twice. A boolean
        // can split a lateral AT its seam: the two pieces then share the
        // seam edge like any internal edge, but dropping it leaves the
        // merged face with a seam that runs only part of the height and the
        // far rim demoted to an inner wire; the shell still validates, and
        // the periodic tessellator produces an open mesh from it (a boss
        // standing on a shaft's base, at 90° and 180° round the shaft).
        //
        // Only a doubled seam line is evidence. Falling back to the surface
        // frame's `u = 0` protected an ordinary section generator that
        // happened to lie on that meridian — three overlapping cylinders in
        // a row kept their lens generators, and every merged wall came back
        // with a bogus inner wire and an open mesh.
        let seam_u_of = |p: Point3| -> Option<f64> {
            let face = topo.face(group_face_ids[0]).ok()?;
            match face.surface() {
                FaceSurface::Cylinder(c) => Some(c.project_point(p).0),
                FaceSurface::Cone(c) => Some(c.project_point(p).0),
                _ => None,
            }
        };
        let line_meridian = |edge_idx: usize| -> Option<f64> {
            let eid = topo.edge_id_from_index(edge_idx)?;
            let edge = topo.edge(eid).ok()?;
            if !matches!(edge.curve(), EdgeCurve::Line) {
                return None;
            }
            let s = topo.vertex(edge.start()).ok()?.point();
            let e = topo.vertex(edge.end()).ok()?.point();
            let (us, ue) = (seam_u_of(s)?, seam_u_of(e)?);
            let du = (us - ue).rem_euclid(std::f64::consts::TAU);
            (du.min(std::f64::consts::TAU - du) < 1e-6).then_some(us)
        };
        let seam_u: Option<f64> = shared_edges
            .iter()
            .filter(|(_, is_seam)| {
                count_unify_edge_visit();
                *is_seam
            })
            .find_map(|(edge_idx, _)| line_meridian(*edge_idx));
        let on_seam = |edge_idx: usize| -> bool {
            let (Some(seam), Some(u)) = (seam_u, line_meridian(edge_idx)) else {
                return false;
            };
            let du = (u - seam).rem_euclid(std::f64::consts::TAU);
            du.min(std::f64::consts::TAU - du) < 1e-6
        };

        for &(edge_idx, is_seam) in shared_edges {
            count_unify_edge_visit();
            // Two face-uses from the SAME face is a seam, not a shared edge:
            // `edge_to_face_map` records a seam twice because it appears twice
            // in one face's wire. Dropping it as internal deletes the seam of
            // every cylinder/cone/sphere in the group — two stacked coaxial
            // bore bands then merge into a pair of disjoint rim circles, which
            // reassemble as an outer wire plus a bogus inner wire.
            if !is_seam && !on_seam(edge_idx) {
                internal_edges.insert(edge_idx);
            }
        }
        let kept_seam = if plan.keep_band_seam && seam_u.is_none() {
            band_seam_ruling(
                topo,
                &group_face_ids,
                &internal_edges,
                seam_u_of,
                line_meridian,
            )?
        } else {
            None
        };
        if let Some(seam) = kept_seam {
            internal_edges.remove(&seam);
        }

        let mut boundary_edges: Vec<OrientedEdge> = Vec::new();
        let mut all_inner_wires: Vec<remus_topology::wire::WireId> = Vec::new();
        let mut representative_surface: Option<FaceSurface> = None;
        let mut representative_reversed = false;

        for &fid in &group_face_ids {
            let face = topo.face(fid)?;
            if representative_surface.is_none() {
                representative_surface = Some(face.surface().clone());
                representative_reversed = face.is_reversed();
            }
            // Grouping compares effective outward normals. Equivalent planes
            // can therefore have opposite surface normals and reversed flags;
            // their stored wires must be oriented to the representative face
            // before removing shared edges and assembling the merged loops.
            let reverse_wire = face.is_reversed() != representative_reversed;
            let orient =
                |oe: &OrientedEdge| OrientedEdge::new(oe.edge(), oe.is_forward() ^ reverse_wire);
            let outer_wire = face.outer_wire();
            let inner_wires = face.inner_wires().to_vec();
            // An inner wire containing an edge shared with another face in
            // this group is a hole boundary absorbed by the merge (e.g. an
            // annulus merged with the disc that fills its hole). Dissolve it
            // into the boundary pool so its internal edges drop out; carrying
            // it over verbatim would leave a hole wire whose region is no
            // longer missing, producing an open shell with free edges.
            for wid in inner_wires {
                let wire = topo.wire(wid)?;
                let has_internal = wire
                    .edges()
                    .iter()
                    .any(|oe| internal_edges.contains(&oe.edge().index()));
                if has_internal {
                    for oe in wire.edges() {
                        if !internal_edges.contains(&oe.edge().index()) {
                            boundary_edges.push(orient(oe));
                        }
                    }
                } else if reverse_wire {
                    let reversed = Wire::new(
                        wire.edges().iter().rev().map(orient).collect(),
                        wire.is_closed(),
                    )?;
                    all_inner_wires.push(topo.add_wire(reversed));
                } else {
                    all_inner_wires.push(wid);
                }
            }

            let wire = topo.wire(outer_wire)?;
            for oe in wire.edges() {
                if !internal_edges.contains(&oe.edge().index()) {
                    boundary_edges.push(orient(oe));
                }
            }
        }

        // The loop walk closes as soon as it is back where it started, so a
        // walk started on the kept seam would close round the lower loop
        // and leave the upper one an inner wire. Starting from an edge clear
        // of the seam's ends, it goes up the seam, round the upper loop and
        // back down.
        if let Some(seam) = kept_seam {
            let seam_id = topo.edge_id_from_index(seam).ok_or_else(|| {
                crate::OperationsError::InvalidInput {
                    reason: "unify: kept seam is not in the arena".to_string(),
                }
            })?;
            let seam_edge = topo.edge(seam_id)?;
            let seam_ends = [
                quantize_vertex(topo.vertex(seam_edge.start())?.point()),
                quantize_vertex(topo.vertex(seam_edge.end())?.point()),
            ];
            let mut clear = Vec::with_capacity(boundary_edges.len());
            let mut touching = Vec::new();
            for oe in boundary_edges {
                let edge = topo.edge(oe.edge())?;
                let ends = [
                    quantize_vertex(topo.vertex(edge.start())?.point()),
                    quantize_vertex(topo.vertex(edge.end())?.point()),
                ];
                if ends.iter().any(|end| seam_ends.contains(end)) {
                    touching.push(oe);
                } else {
                    clear.push(oe);
                }
            }
            clear.extend(touching);
            boundary_edges = clear;
        }

        // Skip groups whose merged boundary would be too complex.
        // A face with hundreds of boundary edges can cause O(N²) or worse
        // performance in subsequent boolean intersection computations.
        if boundary_edges.len() > MAX_BOUNDARY_EDGES {
            log::debug!(
                "unify_faces: skipping merge group with {} boundary edges (limit {})",
                boundary_edges.len(),
                MAX_BOUNDARY_EDGES
            );
            continue;
        }

        let Some(surface) = representative_surface else {
            continue;
        };

        group_data.push(MergeGroupData {
            face_ids: group_face_ids,
            boundary_edges,
            inner_wires: all_inner_wires,
            surface,
            reversed: representative_reversed,
        });
    }

    // Build global canonical vertex map from ALL boundary edges across
    // ALL merge groups. First-seen VertexId at each quantized position
    // becomes canonical.
    let quantize_vtx = quantize_vertex;
    let mut canonical_vtx: HashMap<QVPos, VertexId> = HashMap::new();
    for gd in &group_data {
        for oe in &gd.boundary_edges {
            let edge = topo.edge(oe.edge())?;
            for &vid in &[edge.start(), edge.end()] {
                let pos = topo.vertex(vid)?.point();
                canonical_vtx.entry(quantize_vtx(pos)).or_insert(vid);
            }
        }
    }

    // Build edge replacement map: old EdgeId → new EdgeId with canonical vertices.
    let mut edge_replace: HashMap<usize, EdgeId> = HashMap::new();
    let mut replacement_plans = Vec::new();
    for gd in &group_data {
        for oe in &gd.boundary_edges {
            let eid = oe.edge();
            if edge_replace.contains_key(&eid.index()) {
                continue;
            }
            let edge = topo.edge(eid)?;
            let sp = topo.vertex(edge.start())?.point();
            let ep = topo.vertex(edge.end())?.point();
            let canon_start = canonical_vtx
                .get(&quantize_vtx(sp))
                .copied()
                .ok_or_else(|| crate::OperationsError::InvalidInput {
                    reason: "canonical vertex not found for edge start".to_string(),
                })?;
            let canon_end = canonical_vtx
                .get(&quantize_vtx(ep))
                .copied()
                .ok_or_else(|| crate::OperationsError::InvalidInput {
                    reason: "canonical vertex not found for edge end".to_string(),
                })?;
            if canon_start != edge.start() || canon_end != edge.end() {
                let source_start_tolerance = topo.vertex(edge.start())?.tolerance();
                let source_end_tolerance = topo.vertex(edge.end())?.tolerance();
                let canonical_start_tolerance = topo.vertex(canon_start)?.tolerance();
                let canonical_end_tolerance = topo.vertex(canon_end)?.tolerance();
                let edge_tolerance = edge.tolerance();
                if [
                    source_start_tolerance,
                    source_end_tolerance,
                    canonical_start_tolerance,
                    canonical_end_tolerance,
                ]
                .into_iter()
                .any(|value| !value.is_finite() || value < 0.0)
                    || edge_tolerance.is_some_and(|value| !value.is_finite() || value < 0.0)
                {
                    return Err(crate::OperationsError::InvalidInput {
                        reason: format!(
                            "unify_faces edge has invalid tolerance authority (source \
                             {source_start_tolerance}/{source_end_tolerance}, canonical \
                             {canonical_start_tolerance}/{canonical_end_tolerance}, edge \
                             {edge_tolerance:?})"
                        ),
                    });
                }
                let source_range =
                    edge.strict_domain()
                        .map_err(|error| crate::OperationsError::InvalidInput {
                            reason: format!(
                                "unify_faces cannot canonicalize an edge without parameter \
                             authority: {error}"
                            ),
                        })?;
                let trim = (!matches!(edge.curve(), EdgeCurve::Line)).then_some(source_range);
                let curve = edge.curve().clone();
                if let Some(range) = trim {
                    let tolerance = edge_tolerance
                        .unwrap_or_else(|| canonical_start_tolerance.max(canonical_end_tolerance));
                    let source_start = topo.vertex(edge.start())?.point();
                    let source_end = topo.vertex(edge.end())?.point();
                    let expected_points = [
                        topo.vertex(canon_start)?.point(),
                        curve.evaluate_with_endpoints(
                            f64::midpoint(range.0, range.1),
                            source_start,
                            source_end,
                        ),
                        topo.vertex(canon_end)?.point(),
                    ];
                    for (label, parameter, expected) in [
                        ("start", range.0, expected_points[0]),
                        (
                            "midpoint",
                            f64::midpoint(range.0, range.1),
                            expected_points[1],
                        ),
                        ("end", range.1, expected_points[2]),
                    ] {
                        let actual = curve.evaluate_with_endpoints(
                            parameter,
                            expected_points[0],
                            expected_points[2],
                        );
                        let residual = (actual - expected).length();
                        if !residual.is_finite() || residual > tolerance {
                            return Err(crate::OperationsError::InvalidInput {
                                reason: format!(
                                    "unify_faces canonical edge {label} changes its certified \
                                     curve by {residual} (tolerance {tolerance})"
                                ),
                            });
                        }
                    }
                }
                let mut probe =
                    Edge::with_tolerance(canon_start, canon_end, curve.clone(), edge_tolerance);
                probe.set_trim(trim);
                probe
                    .strict_domain()
                    .map_err(|error| crate::OperationsError::InvalidInput {
                        reason: format!(
                            "unify_faces canonical edge has invalid parameter authority: {error}"
                        ),
                    })?;
                replacement_plans.push((eid, canon_start, canon_end, curve, edge_tolerance, trim));
            }
        }
    }
    for (eid, canon_start, canon_end, curve, tolerance, trim) in replacement_plans {
        let mut new_edge = Edge::with_tolerance(canon_start, canon_end, curve, tolerance);
        new_edge.set_trim(trim);
        let new_eid = topo.add_edge(new_edge);
        edge_replace.insert(eid.index(), new_eid);
    }

    // Step 5: For each merge group, form loops and build merged faces.
    let mut merged_face_ids: Vec<FaceId> = Vec::new();
    let mut consumed: HashSet<usize> = HashSet::new();
    let mut modified: Vec<(FaceId, FaceId)> = Vec::with_capacity(all_face_ids.len());

    for gd in group_data {
        // Apply edge replacements to boundary edges.
        let replaced_edges: Vec<OrientedEdge> = gd
            .boundary_edges
            .iter()
            .map(|oe| {
                if let Some(&new_eid) = edge_replace.get(&oe.edge().index()) {
                    OrientedEdge::new(new_eid, oe.is_forward())
                } else {
                    *oe
                }
            })
            .collect();

        // A seam that would stop short inside the merged face: leave the
        // group as it stands.
        if seam_dead_ends(topo, &gd.surface, &replaced_edges)? {
            log::debug!(
                "unify_faces: skipping a merge group of {} faces whose seam would end inside it",
                gd.face_ids.len()
            );
            continue;
        }

        let mut loops = order_edges_into_loops(topo, &replaced_edges)?;
        // A seam-bearing band's boundary is one loop that the position-walk
        // cannot trace, because each closed rim looks like a finished loop on
        // its own. Rebuild it explicitly rather than accept the split.
        if loops.len() > 1
            && !gd.surface.is_planar()
            && let Some(band) = assemble_seam_band_loop(topo, &replaced_edges)?
        {
            loops = vec![band];
        }

        if loops.is_empty() {
            continue;
        }

        let mut all_inner_wires = gd.inner_wires;

        // Select the outer wire by enclosed 3D area (Newell normal magnitude).
        // Edge count is unreliable — a hole tessellated into many short edges
        // would be misclassified as the outer boundary.
        let outer_idx = if loops.len() > 1 {
            let loop_areas = loops
                .iter()
                .map(|edges| loop_area_3d(topo, edges))
                .collect::<Result<Vec<_>, _>>()?;
            loop_areas
                .iter()
                .enumerate()
                .max_by(|(_, area_a), (_, area_b)| {
                    area_a
                        .partial_cmp(area_b)
                        .unwrap_or(std::cmp::Ordering::Equal)
                })
                .map_or(0, |(i, _)| i)
        } else {
            0
        };
        let outer_loop = loops.remove(outer_idx);

        let new_wire = Wire::new(outer_loop, true).map_err(crate::OperationsError::Topology)?;
        let new_wire_id = topo.add_wire(new_wire);

        // Convert remaining loops to inner wires.
        for inner_loop in loops {
            if let Ok(iw) = Wire::new(inner_loop, true) {
                all_inner_wires.push(topo.add_wire(iw));
            }
        }

        let new_face = if gd.reversed {
            Face::new_reversed(new_wire_id, all_inner_wires, gd.surface)
        } else {
            Face::new(new_wire_id, all_inner_wires, gd.surface)
        };
        let new_face_id = topo.add_face(new_face);
        merged_face_ids.push(new_face_id);

        for &fid in &gd.face_ids {
            consumed.insert(fid.index());
            modified.push((fid, new_face_id));
        }
    }

    if consumed.is_empty() {
        return Ok(FaceUnifyHistory {
            faces_merged: 0,
            modified: all_face_ids.iter().map(|&face| (face, face)).collect(),
        });
    }

    // Step 6: Rebuild the shell with unmerged faces + new merged faces.
    let mut new_faces: Vec<FaceId> = all_face_ids
        .iter()
        .copied()
        .filter(|f| !consumed.contains(&f.index()))
        .collect();
    new_faces.extend(merged_face_ids);
    modified.extend(
        all_face_ids
            .iter()
            .copied()
            .filter(|face| !consumed.contains(&face.index()))
            .map(|face| (face, face)),
    );

    let new_shell = Shell::new(new_faces).map_err(crate::OperationsError::Topology)?;
    *topo.shell_mut(shell_id)? = new_shell;

    let final_count = topo.shell(shell_id)?.faces().len();
    Ok(FaceUnifyHistory {
        faces_merged: original_count - final_count,
        modified,
    })
}

/// Compute the enclosed 3D area of a loop of oriented edges using Newell's method.
///
/// Samples along each edge's curve rather than using endpoint vertices only:
/// a full-circle edge has coincident endpoints, so an endpoint-only polygon
/// degenerates (< 3 distinct points) and reads as area 0, which breaks
/// outer-loop selection for merged faces bounded by whole circles.
///
fn loop_area_3d(
    topo: &Topology,
    loop_edges: &[OrientedEdge],
) -> Result<f64, crate::OperationsError> {
    const SAMPLES_PER_EDGE: usize = 8;
    let mut positions: Vec<Point3> = Vec::with_capacity(loop_edges.len() * SAMPLES_PER_EDGE);
    for oe in loop_edges {
        let edge = topo.edge(oe.edge())?;
        let (sp, ep) = (
            topo.vertex(edge.start())?.point(),
            topo.vertex(edge.end())?.point(),
        );
        let (t_min, t_max) =
            crate::authoritative_edge_domain(edge, "face-unification loop-area sampling")?;
        // Sample the edge from its oriented start, excluding the final
        // endpoint (the next edge in the loop supplies it).
        for i in 0..SAMPLES_PER_EDGE {
            let frac = i as f64 / SAMPLES_PER_EDGE as f64;
            let frac = if oe.is_forward() { frac } else { 1.0 - frac };
            let t = t_min + (t_max - t_min) * frac;
            positions.push(edge.curve().evaluate_with_endpoints(t, sp, ep));
        }
    }
    if positions.len() < 3 {
        return Ok(0.0);
    }
    // Newell normal magnitude = 2× enclosed area.
    Ok(crate::winding::newell_normal(&positions).length() * 0.5)
}

/// Quantized 3D position key for vertex matching in edge chaining.
/// The shared ruling to keep as the seam of a merged cylinder or cone group
/// whose other boundary edges close into two or more loops that each wind
/// once round the axis: a full-turn band, which without a seam the periodic
/// tessellator cannot close. The ruling must join two of those loops; the
/// one with the smallest edge index is taken, so the choice is deterministic.
/// `None` when the boundary does not read as such loops (a vertex of degree
/// other than two, fewer than two winding loops, no joining ruling).
fn band_seam_ruling(
    topo: &Topology,
    group: &[FaceId],
    internal: &HashSet<usize>,
    u_of: impl Fn(Point3) -> Option<f64>,
    ruling_meridian: impl Fn(usize) -> Option<f64>,
) -> Result<Option<usize>, crate::OperationsError> {
    use std::collections::{BTreeMap, BTreeSet};
    const SAMPLES: usize = 16;
    // Boundary edges (each once) and the quantized ends that join them.
    let mut edges: BTreeSet<usize> = BTreeSet::new();
    for &face in group {
        let face = topo.face(face)?;
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oe in topo.wire(wire)?.edges() {
                if !internal.contains(&oe.edge().index()) {
                    edges.insert(oe.edge().index());
                }
            }
        }
    }
    let mut ends: BTreeMap<usize, (QVPos, QVPos)> = BTreeMap::new();
    let mut at: BTreeMap<QVPos, Vec<usize>> = BTreeMap::new();
    for &index in &edges {
        let Some(id) = topo.edge_id_from_index(index) else {
            return Ok(None);
        };
        let edge = topo.edge(id)?;
        let a = quantize_vertex(topo.vertex(edge.start())?.point());
        let b = quantize_vertex(topo.vertex(edge.end())?.point());
        ends.insert(index, (a, b));
        at.entry(a).or_default().push(index);
        at.entry(b).or_default().push(index);
    }
    if at.values().any(|incident| incident.len() != 2) {
        return Ok(None);
    }
    // The unwrapped change of `u` along an edge, from its start to its end.
    let turn_of = |index: usize| -> Result<Option<f64>, crate::OperationsError> {
        let Some(id) = topo.edge_id_from_index(index) else {
            return Ok(None);
        };
        let edge = topo.edge(id)?;
        let start = topo.vertex(edge.start())?.point();
        let end = topo.vertex(edge.end())?.point();
        let Ok((t0, t1)) = edge.strict_domain() else {
            return Ok(None);
        };
        let mut total = 0.0;
        let Some(mut previous) = u_of(start) else {
            return Ok(None);
        };
        for k in 1..=SAMPLES {
            #[allow(clippy::cast_precision_loss)]
            let t = t0 + (t1 - t0) * (k as f64 / SAMPLES as f64);
            let point = if k == SAMPLES {
                end
            } else {
                edge.curve().evaluate_with_endpoints(t, start, end)
            };
            let Some(u) = u_of(point) else {
                return Ok(None);
            };
            let du = (u - previous + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU)
                - std::f64::consts::PI;
            total += du;
            previous = u;
        }
        Ok(Some(total))
    };
    // Walk each cycle, summing the turn in the walking direction.
    let mut loop_of: BTreeMap<QVPos, usize> = BTreeMap::new();
    let mut winding: Vec<bool> = Vec::new();
    let mut seen: BTreeSet<usize> = BTreeSet::new();
    for &first in &edges {
        if seen.contains(&first) {
            continue;
        }
        let id = winding.len();
        let (mut vertex, _) = ends[&first];
        let mut edge = first;
        let mut total = 0.0;
        loop {
            seen.insert(edge);
            let (a, b) = ends[&edge];
            let Some(turn) = turn_of(edge)? else {
                return Ok(None);
            };
            let (forward, next_vertex) = if a == vertex { (true, b) } else { (false, a) };
            total += if forward { turn } else { -turn };
            loop_of.insert(vertex, id);
            vertex = next_vertex;
            let Some(&next) = at[&vertex].iter().find(|&&other| other != edge) else {
                return Ok(None);
            };
            if next == first {
                loop_of.insert(vertex, id);
                break;
            }
            edge = next;
        }
        winding.push(((total.abs() - std::f64::consts::TAU).abs()) < 0.5);
    }
    if winding.iter().filter(|&&w| w).count() < 2 {
        return Ok(None);
    }
    let mut candidates: Vec<usize> = internal.iter().copied().collect();
    candidates.compact_sort_unstable();
    for index in candidates {
        if ruling_meridian(index).is_none() {
            continue;
        }
        let Some(id) = topo.edge_id_from_index(index) else {
            continue;
        };
        let edge = topo.edge(id)?;
        let a = quantize_vertex(topo.vertex(edge.start())?.point());
        let b = quantize_vertex(topo.vertex(edge.end())?.point());
        if let (Some(&la), Some(&lb)) = (loop_of.get(&a), loop_of.get(&b))
            && la != lb
            && winding[la]
            && winding[lb]
        {
            return Ok(Some(index));
        }
    }
    Ok(None)
}

type QVPos = (i64, i64, i64);

/// Quantize a vertex position for position-based edge chaining.
fn quantize_vertex(p: Point3) -> QVPos {
    let scale = 1e7; // 1 / linear tolerance (1e-7)
    (
        (p.x() * scale).round() as i64,
        (p.y() * scale).round() as i64,
        (p.z() * scale).round() as i64,
    )
}

/// How near a seam's end must be to a singular point of its surface to
/// count as standing on it.
const SEAM_ON_SINGULARITY: f64 = 1e-6;

/// The points of `surface` where all its meridians meet (a cone's apex, a
/// sphere's poles), or `None` for a surface whose seams are not judged: a
/// plane has none, and a NURBS surface may collapse a boundary to a point
/// that is not read here.
fn seam_singularities(surface: &FaceSurface) -> Option<Vec<Point3>> {
    match surface {
        FaceSurface::Cylinder(_) | FaceSurface::Torus(_) => Some(Vec::new()),
        FaceSurface::Cone(cone) => Some(vec![cone.apex()]),
        FaceSurface::Sphere(sphere) => {
            let to_pole = sphere.z_axis() * sphere.radius();
            Some(vec![sphere.center() + to_pole, sphere.center() - to_pole])
        }
        FaceSurface::Plane { .. } | FaceSurface::Nurbs(_) => None,
    }
}

/// Whether a seam of the merged boundary `edges` on `surface` stops where
/// nothing else of that boundary passes.
///
/// A seam is an edge the boundary runs both ways. Merging a seamed wall with
/// a neighbour of the same surface that reaches past the seam's foot drops
/// the rim the foot stood on, and the seam is left hanging into the merged
/// face from one end: its far rim closes on it as a loop of its own and is
/// demoted to an inner wire. The shell still validates, but the periodic
/// tessellator emits nothing for the face and ray casts miscount it (a bore
/// wall grown under its own seam by a fillet running into it).
///
/// A seam that ends on a singular point of the surface ends where it
/// should: at a cone's apex or a sphere's pole it turns back on itself with
/// nothing else there (a pointed cone's two bands merging back into one).
fn seam_dead_ends(
    topo: &Topology,
    surface: &FaceSurface,
    edges: &[OrientedEdge],
) -> Result<bool, crate::OperationsError> {
    let Some(singular) = seam_singularities(surface) else {
        return Ok(false);
    };
    let mut uses: HashMap<usize, (bool, bool)> = HashMap::new();
    for oe in edges {
        let slot = uses.entry(oe.edge().index()).or_insert((false, false));
        if oe.is_forward() {
            slot.0 = true;
        } else {
            slot.1 = true;
        }
    }
    let mut passes: HashMap<QVPos, HashSet<usize>> = HashMap::new();
    for oe in edges {
        let edge = topo.edge(oe.edge())?;
        for vertex in [edge.start(), edge.end()] {
            passes
                .entry(quantize_vertex(topo.vertex(vertex)?.point()))
                .or_default()
                .insert(oe.edge().index());
        }
    }
    for oe in edges {
        if uses.get(&oe.edge().index()) != Some(&(true, true)) {
            continue;
        }
        let edge = topo.edge(oe.edge())?;
        for vertex in [edge.start(), edge.end()] {
            let point = topo.vertex(vertex)?.point();
            let alone = passes
                .get(&quantize_vertex(point))
                .is_none_or(|through| through.len() < 2);
            let on_singularity = singular
                .iter()
                .any(|&at| (point - at).length() <= SEAM_ON_SINGULARITY);
            if alone && !on_singularity {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Edge info for wire ordering: oriented edge with quantized vertex positions.
///
/// Uses quantized 3D positions instead of vertex indices so that edges
/// from different input solids at the same geometric location can chain
/// correctly even when they reference different vertex entities.
struct EdgeInfo {
    oe: OrientedEdge,
    start_pos: QVPos,
    end_pos: QVPos,
}

/// Order boundary edges into one or more closed loops.
///
/// Returns a `Vec<Vec<OrientedEdge>>` where each inner vec is a closed
/// loop with edges chained end-to-start. Empty if edges can't form any
/// valid loop.
/// Reassemble the boundary of a merged seam-bearing band into one loop.
///
/// Two stacked coaxial bands (a bore re-drilled deeper, a boss grown in two
/// steps) merge into a band whose boundary is a closed rim circle at each end
/// plus the seam edges running between them. A rim's start and end vertex are
/// the same point, so the generic position-walk closes a loop the moment it
/// steps onto one and hands back three loops — an outer wire and two bogus
/// inner wires — instead of the single loop the band really has.
///
/// The band's wire is `[low rim, seam chain up, high rim, seam chain back
/// down]`, matching what `make_cylinder` builds. Each rim keeps the
/// orientation it had in its own band so the merged face's normal convention
/// is unchanged.
///
/// Returns `None` unless the edge multiset is exactly that shape (two distinct
/// closed rims used once each, every other edge used once forward and once
/// reversed, chaining between the two rim vertices), so any other non-planar
/// group falls through to the generic walker.
fn assemble_seam_band_loop(
    topo: &Topology,
    edges: &[OrientedEdge],
) -> Result<Option<Vec<OrientedEdge>>, crate::OperationsError> {
    let mut rims: Vec<OrientedEdge> = Vec::new();
    let mut seam_dirs: HashMap<usize, (bool, bool)> = HashMap::new();
    let mut seam_edges: Vec<OrientedEdge> = Vec::new();

    for oe in edges {
        let edge = topo.edge(oe.edge())?;
        let sp = quantize_vertex(topo.vertex(edge.start())?.point());
        let ep = quantize_vertex(topo.vertex(edge.end())?.point());
        if sp == ep {
            rims.push(*oe);
            continue;
        }
        let slot = seam_dirs.entry(oe.edge().index()).or_insert((false, false));
        if oe.is_forward() {
            if slot.0 {
                return Ok(None); // same direction twice: not a seam
            }
            slot.0 = true;
        } else {
            if slot.1 {
                return Ok(None);
            }
            slot.1 = true;
        }
        if seam_edges.iter().all(|e| e.edge() != oe.edge()) {
            seam_edges.push(*oe);
        }
    }

    if rims.len() != 2 || rims[0].edge() == rims[1].edge() || seam_edges.is_empty() {
        return Ok(None);
    }
    if !seam_dirs.values().all(|&(f, r)| f && r) {
        return Ok(None);
    }

    // Chain the seam edges into a path between the two rim vertices.
    let rim_pos = |oe: &OrientedEdge| -> Result<QVPos, crate::OperationsError> {
        let e = topo.edge(oe.edge())?;
        Ok(quantize_vertex(topo.vertex(e.start())?.point()))
    };
    let (pos_a, pos_b) = (rim_pos(&rims[0])?, rim_pos(&rims[1])?);

    let mut remaining: Vec<OrientedEdge> = seam_edges;
    let mut chain: Vec<OrientedEdge> = Vec::with_capacity(remaining.len());
    let mut cursor = pos_a;
    while !remaining.is_empty() {
        let mut advanced = false;
        for i in 0..remaining.len() {
            let edge = topo.edge(remaining[i].edge())?;
            let sp = quantize_vertex(topo.vertex(edge.start())?.point());
            let ep = quantize_vertex(topo.vertex(edge.end())?.point());
            // Orient the edge so it leads away from the cursor.
            let forward = if sp == cursor {
                true
            } else if ep == cursor {
                false
            } else {
                continue;
            };
            cursor = if forward { ep } else { sp };
            chain.push(OrientedEdge::new(remaining[i].edge(), forward));
            remaining.remove(i);
            advanced = true;
            break;
        }
        if !advanced {
            return Ok(None); // seam edges do not form a single path
        }
    }
    if cursor != pos_b {
        return Ok(None); // path does not reach the far rim
    }

    let mut loop_edges = Vec::with_capacity(chain.len() * 2 + 2);
    loop_edges.push(rims[0]);
    loop_edges.extend(chain.iter().copied());
    loop_edges.push(rims[1]);
    loop_edges.extend(
        chain
            .iter()
            .rev()
            .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward())),
    );
    Ok(Some(loop_edges))
}

fn order_edges_into_loops(
    topo: &Topology,
    edges: &[OrientedEdge],
) -> Result<Vec<Vec<OrientedEdge>>, crate::OperationsError> {
    if edges.is_empty() {
        return Ok(Vec::new());
    }

    let mut infos: Vec<EdgeInfo> = Vec::with_capacity(edges.len());
    for oe in edges {
        let edge = topo.edge(oe.edge())?;
        let sp = topo.vertex(edge.start())?.point();
        let ep = topo.vertex(edge.end())?.point();
        let (start_pos, end_pos) = if oe.is_forward() {
            (quantize_vertex(sp), quantize_vertex(ep))
        } else {
            (quantize_vertex(ep), quantize_vertex(sp))
        };
        infos.push(EdgeInfo {
            oe: *oe,
            start_pos,
            end_pos,
        });
    }

    // Build a map from start_position → edge index for quick lookup.
    let mut start_map: HashMap<QVPos, Vec<usize>> = HashMap::new();
    for (i, info) in infos.iter().enumerate() {
        start_map.entry(info.start_pos).or_default().push(i);
    }

    // Edges the boundary uses in both directions: a periodic face's seam,
    // which one loop must walk up and back down.
    let mut orientations: HashMap<usize, (bool, bool)> = HashMap::new();
    for info in &infos {
        let slot = orientations.entry(info.oe.edge().index()).or_default();
        if info.oe.is_forward() {
            slot.0 = true;
        } else {
            slot.1 = true;
        }
    }
    let doubled = |idx: usize| -> bool {
        orientations
            .get(&infos[idx].oe.edge().index())
            .is_some_and(|&(f, r)| f && r)
    };

    let mut used = vec![false; edges.len()];
    let mut loops: Vec<Vec<OrientedEdge>> = Vec::new();

    // Walk chains starting from each unused edge.
    while let Some(start_idx) = used.iter().position(|&u| !u) {
        let mut chain = Vec::new();
        chain.push(infos[start_idx].oe);
        used[start_idx] = true;
        let chain_start = infos[start_idx].start_pos;
        let mut current_end = infos[start_idx].end_pos;
        let mut last_edge = infos[start_idx].oe.edge();

        let max_steps = edges.len();
        for _ in 1..=max_steps {
            if current_end == chain_start {
                break; // loop closed
            }
            let candidates = match start_map.get(&current_end) {
                Some(c) => c,
                None => break, // broken chain
            };
            // At a vertex where a seam meets other edges, the walk must not
            // double straight back along the edge it arrived on while
            // another edge leaves — a merged wall whose seam a boolean had
            // split at the notch's ceiling was walked up one seam piece and
            // back down it, leaving the rest of the seam and the far rim as
            // a bogus inner wire. And leaving a rim vertex, a seam is taken
            // before the rim so the loop is `rim, seam up, rim, seam down`,
            // the band shape `make_cylinder` builds.
            let pick = candidates
                .iter()
                .copied()
                .filter(|&idx| !used[idx])
                .min_by_key(|&idx| {
                    let u_turn = infos[idx].oe.edge() == last_edge;
                    (u_turn, !doubled(idx))
                });
            let Some(idx) = pick else {
                break; // dead end
            };
            used[idx] = true;
            chain.push(infos[idx].oe);
            current_end = infos[idx].end_pos;
            last_edge = infos[idx].oe.edge();
        }

        // Only keep the chain if it forms a closed loop.
        if current_end == chain_start && !chain.is_empty() {
            loops.push(chain);
        }
    }

    Ok(loops)
}

/// Convert all analytic geometry in a solid to NURBS (B-Spline) representation.
///
/// Replaces every analytic surface (Plane, Cylinder, Cone, Sphere, Torus) with
/// its NURBS equivalent and every analytic curve (Line, Circle, Ellipse) with
/// a NURBS curve. NURBS surfaces and curves already in the model are left
/// untouched.
///
/// Returns the number of faces and edges that were converted.
///
/// Converts every analytic surface and curve to a NURBS representation.
/// Stored pcurves are dropped on conversion — see
/// `remus_heal::custom::convert_to_bspline` for the full rationale.
///
/// # Errors
///
/// Returns an error if any topology lookup or NURBS construction fails.
pub fn convert_to_bspline(
    topo: &mut Topology,
    solid: SolidId,
) -> Result<usize, crate::OperationsError> {
    remus_heal::custom::convert_to_bspline::convert_solid_to_bspline(topo, solid).map_err(|e| {
        crate::OperationsError::InvalidInput {
            reason: format!("convert_to_bspline failed: {e}"),
        }
    })
}

/// Recognize and replace NURBS surfaces and edges with their analytic
/// (elementary) forms wherever possible.
///
/// Runs both face-surface recognition (Plane, Cylinder, Sphere, Cone,
/// Torus) and edge-curve recognition (Line, Circle, Ellipse) in
/// sequence. Returns the combined number of replacements.
///
/// This is the inverse of [`convert_to_bspline`]: STEP/IGES imports
/// that came in as NURBS (e.g., from CAD systems that export
/// everything as B-splines) can be normalized back into the analytic
/// forms that remus's intersection / blend / boolean operators
/// handle most efficiently.
///
/// Hyperbola and Parabola curve types are recognized but cannot yet
/// be stored as analytic `EdgeCurve` variants (no
/// `EdgeCurve::Hyperbola`/`Parabola` exists in topology); they keep
/// their NURBS representation.
///
/// # Atomicity
///
/// Recognition runs in two passes (surfaces, then edges). Each pass
/// snapshots its inputs before mutating, and individual mutations
/// can't fail on valid topology — the only failure path is the
/// initial topology lookup at the start of each pass. A pass that
/// gets past its snapshot will run to completion.
///
/// As a result, an error from the *edge* pass means the surface
/// pass already committed its mutations: the topology is in a
/// partially converted state (analytic surfaces, NURBS edges).
/// In practice the edge-pass failure mode requires malformed
/// topology — a cleanly-loaded solid won't hit it. Callers that
/// need transactional semantics should checkpoint the topology
/// first and restore on error.
///
/// # Errors
///
/// Returns an error if any topology lookup fails. See the
/// "Atomicity" section above for partial-mutation semantics.
pub fn convert_to_elementary(
    topo: &mut Topology,
    solid: SolidId,
    tolerance: f64,
) -> Result<usize, crate::OperationsError> {
    let tol = remus_math::tolerance::Tolerance {
        linear: tolerance,
        ..remus_math::tolerance::Tolerance::new()
    };
    let surfaces =
        remus_heal::custom::convert_to_elementary::convert_to_elementary(topo, solid, &tol)
            .map_err(|e| crate::OperationsError::InvalidInput {
                reason: format!("convert_to_elementary (surfaces) failed: {e}"),
            })?;
    let edges =
        remus_heal::custom::convert_to_elementary::convert_edges_to_elementary(topo, solid, &tol)
            .map_err(|e| crate::OperationsError::InvalidInput {
            reason: format!("convert_to_elementary (edges) failed: {e}"),
        })?;
    Ok(surfaces + edges)
}

#[cfg(test)]
mod tests;
