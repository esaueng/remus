//! Shape rebuilding via entity replacement tracking.
//!
//! [`ReShape`] records vertex/edge/wire/face/shell replacements and
//! removals during fixing.  After all fixes are recorded, call
//! [`ReShape::apply`] to rebuild the solid with all substitutions
//! applied atomically.
//!
//! Modelled after industry-standard B-Rep reshape utilities.

use remus_math::compact_sort::CompactSort;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use remus_topology::Topology;
use remus_topology::coedge::PeriodicWinding;
use remus_topology::edge::EdgeId;
use remus_topology::face::FaceId;
use remus_topology::shell::{Shell, ShellId};
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::VertexId;
use remus_topology::wire::{OrientedEdge, WireId};

use crate::HealError;

/// Action to perform on a vertex during reshape.
#[derive(Debug, Clone)]
pub enum VertexAction {
    /// Replace with another vertex.
    Replace(VertexId),
    /// Remove the vertex entirely.
    Remove,
}

/// Action to perform on an edge during reshape.
#[derive(Debug, Clone)]
pub enum EdgeAction {
    /// Replace with a single edge.
    Replace(EdgeId),
    /// Replace with multiple edges (split).
    Split(Vec<EdgeId>),
    /// Remove the edge entirely.
    Remove,
}

/// Action to perform on a wire during reshape.
#[derive(Debug, Clone)]
pub enum WireAction {
    /// Replace with another wire.
    Replace(WireId),
    /// Remove the wire entirely.
    Remove,
}

/// Action to perform on a face during reshape.
#[derive(Debug, Clone)]
pub enum FaceAction {
    /// Replace with another face.
    Replace(FaceId),
    /// Replace with multiple faces (split).
    Split(Vec<FaceId>),
    /// Remove the face entirely.
    Remove,
}

/// Action to perform on a shell during reshape.
#[derive(Debug, Clone)]
pub enum ShellAction {
    /// Replace with another shell.
    Replace(ShellId),
    /// Remove the shell entirely.
    Remove,
}

/// Tracks entity replacements and removals for atomic shape rebuilding.
#[derive(Debug, Default, Clone)]
pub struct ReShape {
    vertices: HashMap<VertexId, VertexAction>,
    applied_vertex_splits: HashMap<VertexId, Vec<VertexId>>,
    edges: HashMap<EdgeId, EdgeAction>,
    wires: HashMap<WireId, WireAction>,
    faces: HashMap<FaceId, FaceAction>,
    shells: HashMap<ShellId, ShellAction>,
}

type CarriedPCurve = (
    EdgeId,
    bool,
    remus_topology::pcurve::PCurve,
    PeriodicWinding,
);

/// A reorder can flip a use's sense, and the rebuilt boundary keeps a pcurve
/// only for a use whose sense it still has. A use that changed sense, and has
/// no pcurve in either sense now, takes its old one with the range reversed:
/// the same 2D curve traversed the other way.
fn carry_flipped_pcurves(
    topo: &mut Topology,
    face_id: FaceId,
    before: Vec<CarriedPCurve>,
) -> Result<(), HealError> {
    let mut uses: Vec<OrientedEdge> = Vec::new();
    let face = topo.face(face_id)?;
    for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
        uses.extend_from_slice(topo.wire(wid)?.edges());
    }
    for (edge, forward, pcurve, winding) in before {
        let flipped = uses
            .iter()
            .any(|oe| oe.edge() == edge && oe.is_forward() != forward);
        if flipped
            && topo.pcurve_oriented(edge, face_id, forward).is_none()
            && topo.pcurve_oriented(edge, face_id, !forward).is_none()
        {
            let reversed = remus_topology::pcurve::PCurve::new(
                pcurve.curve().clone(),
                pcurve.t_end(),
                pcurve.t_start(),
            );
            topo.set_pcurve_oriented(edge, face_id, !forward, reversed)?;
            // Reversing traversal swaps the endpoints of the same lifted
            // trace; it does not move that trace back to its base branch.
            for loop_id in topo.face(face_id)?.boundary_loops().to_vec() {
                for coedge_id in topo.face_loop(loop_id)?.coedges().to_vec() {
                    let coedge = topo.coedge(coedge_id)?;
                    if coedge.edge() == edge && coedge.is_forward() != forward {
                        topo.set_coedge_periodic_winding(coedge_id, winding)?;
                    }
                }
            }
        }
    }
    Ok(())
}

impl ReShape {
    /// Create an empty reshape tracker.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Record descendants of a vertex split already applied to topology.
    ///
    /// The source must remain among the targets. This metadata never redirects
    /// edges when [`Self::apply`] is called.
    ///
    /// # Errors
    ///
    /// Returns [`HealError::FixFailed`] if the retained source is absent or a
    /// pending vertex action conflicts with the completed split.
    pub fn record_applied_vertex_split(
        &mut self,
        source: VertexId,
        targets: Vec<VertexId>,
    ) -> Result<(), HealError> {
        if !targets.contains(&source) || self.vertices.contains_key(&source) {
            return Err(HealError::FixFailed(
                "applied vertex split requires a retained source without a pending action".into(),
            ));
        }
        let descendants = self.applied_vertex_splits.entry(source).or_default();
        descendants.extend(targets);
        descendants.compact_sort_by_key(|id| id.index());
        descendants.dedup();
        Ok(())
    }

    /// Resolve recorded vertex, edge, and face replacement chains.
    ///
    /// Only explicitly recorded sources are returned. Empty targets mean a
    /// recorded removal; absent sources carry no replacement claim. Shared
    /// split targets are deduplicated without confusing convergence with cycles.
    ///
    /// # Errors
    ///
    /// Returns [`HealError::FixFailed`] for cyclic replacement chains or a
    /// pending vertex action conflicting with an applied split.
    pub fn entity_history(
        &self,
    ) -> Result<
        BTreeMap<remus_topology::journal::EntityKey, Vec<remus_topology::journal::EntityKey>>,
        HealError,
    > {
        use remus_topology::journal::EntityKey;
        let mut graph = BTreeMap::new();
        for (&source, action) in &self.vertices {
            graph.insert(
                EntityKey::vertex(source.index()),
                match action {
                    VertexAction::Replace(target) => vec![EntityKey::vertex(target.index())],
                    VertexAction::Remove => Vec::new(),
                },
            );
        }
        for (&source, targets) in &self.applied_vertex_splits {
            if self.vertices.contains_key(&source) {
                return Err(HealError::FixFailed(
                    "applied vertex split conflicts with a pending vertex action".into(),
                ));
            }
            graph.insert(
                EntityKey::vertex(source.index()),
                targets
                    .iter()
                    .map(|id| EntityKey::vertex(id.index()))
                    .collect(),
            );
        }
        for (&source, action) in &self.edges {
            graph.insert(
                EntityKey::edge(source.index()),
                match action {
                    EdgeAction::Replace(target) => vec![EntityKey::edge(target.index())],
                    EdgeAction::Split(targets) => targets
                        .iter()
                        .map(|target| EntityKey::edge(target.index()))
                        .collect(),
                    EdgeAction::Remove => Vec::new(),
                },
            );
        }
        for (&source, action) in &self.faces {
            graph.insert(
                EntityKey::face(source.index()),
                match action {
                    FaceAction::Replace(target) => vec![EntityKey::face(target.index())],
                    FaceAction::Split(targets) => targets
                        .iter()
                        .map(|target| EntityKey::face(target.index()))
                        .collect(),
                    FaceAction::Remove => Vec::new(),
                },
            );
        }
        let mut resolved: BTreeMap<EntityKey, Vec<EntityKey>> = BTreeMap::new();
        let mut active = BTreeSet::new();
        for &root in graph.keys() {
            let mut pending = vec![(root, false)];
            while let Some((source, exiting)) = pending.pop() {
                if resolved.contains_key(&source) {
                    continue;
                }
                let Some(targets) = graph.get(&source) else {
                    resolved.insert(source, vec![source]);
                    continue;
                };
                if targets.as_slice() == [source] {
                    resolved.insert(source, vec![source]);
                    continue;
                }
                if exiting {
                    let mut leaves = BTreeSet::new();
                    for target in targets {
                        // A direct self-target represents the retained split component.
                        if *target == source {
                            leaves.insert(source);
                            continue;
                        }
                        let known = resolved.get(target).ok_or_else(|| {
                            HealError::FixFailed("incomplete replacement history traversal".into())
                        })?;
                        leaves.extend(known.iter().copied());
                    }
                    resolved.insert(source, leaves.into_iter().collect());
                    active.remove(&source);
                } else {
                    if !active.insert(source) {
                        return Err(HealError::FixFailed(format!(
                            "cyclic replacement history at {source:?}"
                        )));
                    }
                    pending.push((source, true));
                    pending.extend(
                        targets
                            .iter()
                            .rev()
                            .filter(|&&target| target != source)
                            .map(|&target| (target, false)),
                    );
                }
            }
        }
        resolved.retain(|source, _| graph.contains_key(source));
        Ok(resolved)
    }

    // ── Vertex operations ───────────────────────────────────────────

    /// Record that `from` should be replaced by `to`.
    pub fn replace_vertex(&mut self, from: VertexId, to: VertexId) {
        if from == to {
            return;
        }
        let source_root = self.resolve_vertex(from);
        let target_root = self.resolve_vertex(to);
        // Later repair passes may choose an earlier alias as the retained vertex.
        // Reroot that equivalence class before joining it to avoid reverse cycles.
        self.vertices.remove(&to);
        if target_root != to {
            self.vertices.insert(target_root, VertexAction::Replace(to));
        }
        if source_root != to {
            self.vertices.insert(source_root, VertexAction::Replace(to));
        }
    }

    /// Record that a vertex should be removed.
    pub fn remove_vertex(&mut self, id: VertexId) {
        self.vertices.insert(id, VertexAction::Remove);
    }

    /// Resolve a vertex through the replacement chain.
    #[must_use]
    pub fn resolve_vertex(&self, mut id: VertexId) -> VertexId {
        let mut seen = HashSet::new();
        while seen.insert(id) {
            let Some(VertexAction::Replace(target)) = self.vertices.get(&id) else {
                break;
            };
            id = *target;
        }
        id
    }

    /// Check if a vertex is marked for removal.
    #[must_use]
    pub fn is_vertex_removed(&self, id: VertexId) -> bool {
        matches!(self.vertices.get(&id), Some(VertexAction::Remove))
    }

    // ── Edge operations ─────────────────────────────────────────────

    /// Record that `from` should be replaced by `to`.
    pub fn replace_edge(&mut self, from: EdgeId, to: EdgeId) {
        self.edges.insert(from, EdgeAction::Replace(to));
    }

    /// Record that an edge was split into multiple edges.
    pub fn split_edge(&mut self, from: EdgeId, into: Vec<EdgeId>) {
        self.edges.insert(from, EdgeAction::Split(into));
    }

    /// Record that an edge should be removed.
    pub fn remove_edge(&mut self, id: EdgeId) {
        self.edges.insert(id, EdgeAction::Remove);
    }

    /// Resolve an edge through the replacement chain.
    #[must_use]
    pub fn resolve_edge(&self, mut id: EdgeId) -> Option<EdgeId> {
        let mut depth = 0;
        loop {
            match self.edges.get(&id) {
                Some(EdgeAction::Replace(target)) => {
                    id = *target;
                    depth += 1;
                    if depth > 100 {
                        return Some(id);
                    }
                }
                Some(EdgeAction::Remove) => return None,
                Some(EdgeAction::Split(_)) | None => return Some(id),
            }
        }
    }

    /// Check if an edge is marked for removal.
    #[must_use]
    pub fn is_edge_removed(&self, id: EdgeId) -> bool {
        matches!(self.edges.get(&id), Some(EdgeAction::Remove))
    }

    /// Get edge action if any.
    #[must_use]
    pub fn edge_action(&self, id: EdgeId) -> Option<&EdgeAction> {
        self.edges.get(&id)
    }

    // ── Wire operations ─────────────────────────────────────────────

    /// Record that `from` should be replaced by `to`.
    pub fn replace_wire(&mut self, from: WireId, to: WireId) {
        self.wires.insert(from, WireAction::Replace(to));
    }

    /// Record that a wire should be removed.
    pub fn remove_wire(&mut self, id: WireId) {
        self.wires.insert(id, WireAction::Remove);
    }

    /// The wire that currently stands for `id`: the end of its replacement
    /// chain, or `id` itself when it has none (or was removed).
    pub(crate) fn current_wire(&self, id: WireId) -> WireId {
        self.resolve_wire(id).unwrap_or(id)
    }

    /// Resolve a wire through the replacement chain.
    fn resolve_wire(&self, mut id: WireId) -> Option<WireId> {
        let mut seen = HashSet::new();
        while seen.insert(id) {
            match self.wires.get(&id) {
                Some(WireAction::Replace(target)) => id = *target,
                Some(WireAction::Remove) => return None,
                None => return Some(id),
            }
        }
        Some(id)
    }

    // ── Face operations ─────────────────────────────────────────────

    /// Record that `from` should be replaced by `to`.
    pub fn replace_face(&mut self, from: FaceId, to: FaceId) {
        self.faces.insert(from, FaceAction::Replace(to));
    }

    /// Record that a face was split into multiple faces.
    pub fn split_face(&mut self, from: FaceId, into: Vec<FaceId>) {
        self.faces.insert(from, FaceAction::Split(into));
    }

    /// Record that a face should be removed.
    pub fn remove_face(&mut self, id: FaceId) {
        self.faces.insert(id, FaceAction::Remove);
    }

    /// Check if a face is marked for removal.
    #[must_use]
    pub fn is_face_removed(&self, id: FaceId) -> bool {
        matches!(self.faces.get(&id), Some(FaceAction::Remove))
    }

    /// Resolve a face through a chain of single-face replacements.
    fn resolve_face(&self, mut id: FaceId) -> Option<FaceId> {
        let mut seen = HashSet::new();
        while seen.insert(id) {
            match self.faces.get(&id) {
                Some(FaceAction::Replace(target)) => id = *target,
                Some(FaceAction::Remove) => return None,
                Some(FaceAction::Split(_)) | None => return Some(id),
            }
        }
        Some(id)
    }

    // ── Shell operations ────────────────────────────────────────────

    /// Record that `from` should be replaced by `to`.
    pub fn replace_shell(&mut self, from: ShellId, to: ShellId) {
        self.shells.insert(from, ShellAction::Replace(to));
    }

    /// Record that a shell should be removed.
    pub fn remove_shell(&mut self, id: ShellId) {
        self.shells.insert(id, ShellAction::Remove);
    }

    /// Resolve a shell through the replacement chain.
    fn resolve_shell(&self, mut id: ShellId) -> Option<ShellId> {
        let mut seen = HashSet::new();
        while seen.insert(id) {
            match self.shells.get(&id) {
                Some(ShellAction::Replace(target)) => id = *target,
                Some(ShellAction::Remove) => return None,
                None => return Some(id),
            }
        }
        Some(id)
    }

    /// Final shells referenced by the solid after shell substitutions.
    fn final_shell_ids(
        &self,
        topo: &Topology,
        solid_id: SolidId,
    ) -> Result<Vec<ShellId>, HealError> {
        let solid = topo.solid(solid_id)?;
        let mut shells = Vec::new();
        let mut seen = HashSet::new();
        if let Some(outer) = self.resolve_shell(solid.outer_shell())
            && seen.insert(outer)
        {
            shells.push(outer);
        }
        for &inner in solid.inner_shells() {
            if let Some(inner) = self.resolve_shell(inner)
                && seen.insert(inner)
            {
                shells.push(inner);
            }
        }
        Ok(shells)
    }

    /// Expand a face action to the final face IDs, including split targets.
    fn resolved_faces(&self, id: FaceId) -> Vec<FaceId> {
        let mut pending = vec![id];
        let mut resolved = Vec::new();
        let mut seen = HashSet::new();
        while let Some(id) = pending.pop() {
            let Some(id) = self.resolve_face(id) else {
                continue;
            };
            if !seen.insert(id) {
                continue;
            }
            match self.faces.get(&id) {
                Some(FaceAction::Split(targets)) => {
                    pending.extend(targets.iter().rev().copied());
                }
                Some(FaceAction::Remove) => {}
                Some(FaceAction::Replace(_)) | None => resolved.push(id),
            }
        }
        resolved
    }

    /// Final faces after shell and face substitutions.
    fn final_face_ids(&self, topo: &Topology, solid_id: SolidId) -> Result<Vec<FaceId>, HealError> {
        let mut faces = Vec::new();
        let mut seen = HashSet::new();
        for shell_id in self.final_shell_ids(topo, solid_id)? {
            for &face_id in topo.shell(shell_id)?.faces() {
                for resolved in self.resolved_faces(face_id) {
                    if seen.insert(resolved) {
                        faces.push(resolved);
                    }
                }
            }
        }
        Ok(faces)
    }

    /// Expand an edge action to the final edge IDs, including split targets.
    fn resolved_edges(&self, id: EdgeId) -> Vec<EdgeId> {
        let mut pending = vec![id];
        let mut resolved = Vec::new();
        let mut seen = HashSet::new();
        while let Some(id) = pending.pop() {
            let Some(id) = self.resolve_edge(id) else {
                continue;
            };
            if !seen.insert(id) {
                continue;
            }
            match self.edges.get(&id) {
                Some(EdgeAction::Split(targets)) => {
                    pending.extend(targets.iter().rev().copied());
                }
                Some(EdgeAction::Remove) => {}
                Some(EdgeAction::Replace(_)) | None => resolved.push(id),
            }
        }
        resolved
    }

    // ── Apply ───────────────────────────────────────────────────────

    /// Whether pending replacements or removals have been recorded.
    ///
    /// Completed split metadata alone requires no topology application.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.vertices.is_empty()
            && self.edges.is_empty()
            && self.wires.is_empty()
            && self.faces.is_empty()
            && self.shells.is_empty()
    }

    /// Apply all recorded replacements to a solid, rebuilding the shape tree.
    ///
    /// Returns the (possibly new) solid ID after all substitutions.
    ///
    /// # Errors
    ///
    /// Returns [`HealError`] if entity lookups fail during rebuilding or the
    /// face actions would empty a retained shell. The latter is checked
    /// before any substitutions are applied.
    pub fn apply(&self, topo: &mut Topology, solid_id: SolidId) -> Result<SolidId, HealError> {
        if self.is_empty() {
            return Ok(solid_id);
        }

        // Qualify each retained shell's face list before any other change.
        let face_replacements = self.plan_face_replacements(topo, solid_id)?;

        // 1. Apply vertex replacements to all final edges.
        if !self.vertices.is_empty() {
            self.apply_vertex_replacements(topo, solid_id)?;
        }

        // 2. Substitute wires before rebuilding their edge lists.
        if !self.wires.is_empty() {
            self.apply_wire_replacements(topo, solid_id)?;
        }

        // 3. Rebuild wires (remove/split edges, rebuild edge lists).
        if !self.edges.is_empty() {
            self.apply_edge_replacements(topo, solid_id)?;
        }

        // 4. Rebuild each shell's face list.
        for (shell, replacement) in face_replacements {
            *topo.shell_mut(shell)? = replacement;
        }

        // 5. Rebuild the solid's outer and inner shell references.
        self.apply_shell_replacements(topo, solid_id)?;

        Ok(solid_id)
    }

    /// Apply vertex replacements: update edge start/end vertices.
    fn apply_vertex_replacements(
        &self,
        topo: &mut Topology,
        solid_id: SolidId,
    ) -> Result<(), HealError> {
        let face_ids = self.final_face_ids(topo, solid_id)?;
        let mut edge_ids = Vec::new();
        for fid in face_ids {
            let face = topo.face(fid)?;
            let wire_ids =
                std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied());
            for wire_id in wire_ids {
                let Some(wire_id) = self.resolve_wire(wire_id) else {
                    continue;
                };
                for oe in topo.wire(wire_id)?.edges() {
                    edge_ids.extend(self.resolved_edges(oe.edge()));
                }
            }
        }
        edge_ids.compact_sort_by_key(|e| e.index());
        edge_ids.dedup_by_key(|e| e.index());

        let mut updates = Vec::new();
        for eid in edge_ids {
            let edge = topo.edge(eid)?;
            let new_start = self.resolve_vertex(edge.start());
            let new_end = self.resolve_vertex(edge.end());
            if new_start != edge.start() || new_end != edge.end() {
                updates.push((eid, new_start, new_end));
            }
        }

        for (eid, new_start, new_end) in updates {
            let edge = topo.edge_mut(eid)?;
            // `set_start`/`set_end`, never a whole-`Edge` rebuild: an explicit
            // trim (RFC 0002, Stage 3) and an edge-specific tolerance are not
            // recoverable from the endpoints, and a vertex merge changes neither
            // the curve nor the parameter interval on it.
            edge.set_start(new_start);
            edge.set_end(new_end);
        }

        Ok(())
    }

    /// Apply wire replacements to every final face on every shell.
    fn apply_wire_replacements(
        &self,
        topo: &mut Topology,
        solid_id: SolidId,
    ) -> Result<(), HealError> {
        for face_id in self.final_face_ids(topo, solid_id)? {
            let face = topo.face(face_id)?;
            let old_outer = face.outer_wire();
            let old_inner = face.inner_wires().to_vec();
            let new_outer = self.resolve_wire(old_outer).ok_or_else(|| {
                HealError::FixFailed(format!(
                    "cannot remove outer wire {old_outer:?} from retained face {face_id:?}"
                ))
            })?;
            let new_inner: Vec<_> = old_inner
                .iter()
                .filter_map(|&wire| self.resolve_wire(wire))
                .collect();

            if new_outer != old_outer || new_inner != old_inner {
                let mut before = Vec::new();
                for &loop_id in topo.face(face_id)?.boundary_loops() {
                    for &coedge_id in topo.face_loop(loop_id)?.coedges() {
                        let coedge = topo.coedge(coedge_id)?;
                        if let Some(pcurve) = coedge.pcurve() {
                            before.push((
                                coedge.edge(),
                                coedge.is_forward(),
                                pcurve.clone(),
                                coedge.periodic_winding(),
                            ));
                        }
                    }
                }
                topo.set_face_boundary_wires(face_id, new_outer, new_inner)?;
                carry_flipped_pcurves(topo, face_id, before)?;
            }
        }
        Ok(())
    }

    /// Apply edge replacements: rebuild wires with new edge lists.
    fn apply_edge_replacements(
        &self,
        topo: &mut Topology,
        solid_id: SolidId,
    ) -> Result<(), HealError> {
        let face_ids = self.final_face_ids(topo, solid_id)?;
        for fid in face_ids {
            let face = topo.face(fid)?;
            let all_wires: Vec<_> = std::iter::once(face.outer_wire())
                .chain(face.inner_wires().iter().copied())
                .collect();

            for wire_id in all_wires {
                let wire = topo.wire(wire_id)?;
                let old_edges: Vec<OrientedEdge> = wire.edges().to_vec();
                let is_closed = wire.is_closed();
                let mut new_edges = Vec::new();
                let mut any_changed = false;

                for oe in &old_edges {
                    let mut replacements = self.resolved_edges(oe.edge());
                    if replacements.len() != 1 || replacements[0] != oe.edge() {
                        any_changed = true;
                    }
                    if !oe.is_forward() {
                        replacements.reverse();
                    }
                    for replacement in replacements {
                        new_edges.push(OrientedEdge::new(replacement, oe.is_forward()));
                    }
                }

                if any_changed {
                    if new_edges.is_empty() {
                        return Err(HealError::FixFailed(format!(
                            "edge replacements would empty wire {wire_id:?} on retained face {fid:?}"
                        )));
                    }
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
                }
            }
        }

        Ok(())
    }

    /// Compute the updated face lists for shells retained by the repair.
    fn plan_face_replacements(
        &self,
        topo: &Topology,
        solid_id: SolidId,
    ) -> Result<Vec<(ShellId, Shell)>, HealError> {
        let mut replacements = Vec::new();
        if self.faces.is_empty() {
            return Ok(replacements);
        }
        for shell_id in self.final_shell_ids(topo, solid_id)? {
            let old_faces = topo.shell(shell_id)?.faces();
            let new_faces: Vec<_> = old_faces
                .iter()
                .flat_map(|&face_id| self.resolved_faces(face_id))
                .collect();
            if new_faces != old_faces {
                if new_faces.is_empty() {
                    return Err(HealError::FixFailed(format!(
                        "face actions would empty a retained shell {shell_id:?}"
                    )));
                }
                replacements.push((shell_id, Shell::new(new_faces)?));
            }
        }
        Ok(replacements)
    }

    /// Apply shell replacements (if any shells themselves were replaced).
    fn apply_shell_replacements(
        &self,
        topo: &mut Topology,
        solid_id: SolidId,
    ) -> Result<(), HealError> {
        if self.shells.is_empty() {
            return Ok(());
        }

        let solid = topo.solid(solid_id)?;
        let old_outer = solid.outer_shell();
        let old_inner = solid.inner_shells().to_vec();
        let new_outer = self.resolve_shell(old_outer).ok_or_else(|| {
            HealError::FixFailed(format!(
                "cannot remove outer shell {old_outer:?} from solid {solid_id:?}"
            ))
        })?;
        let new_inner: Vec<_> = old_inner
            .iter()
            .filter_map(|&shell| self.resolve_shell(shell))
            .collect();

        if new_outer != old_outer || new_inner != old_inner {
            *topo.solid_mut(solid_id)? = Solid::new(new_outer, new_inner);
        }

        Ok(())
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::Topology;
    use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
    use remus_topology::face::{Face, FaceId, FaceSurface};
    use remus_topology::shell::{Shell, ShellId};
    use remus_topology::solid::{Solid, SolidId};
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire, WireId};

    use super::ReShape;

    #[test]
    fn applied_vertex_splits_compose_and_refuse_conflicting_actions() {
        use remus_topology::journal::EntityKey;
        let mut topo = Topology::new();
        let ids: Vec<_> = (0..4)
            .map(|_| topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7)))
            .collect();
        let mut history = ReShape::new();
        assert!(
            history
                .record_applied_vertex_split(ids[0], vec![ids[1]])
                .is_err()
        );
        history
            .record_applied_vertex_split(ids[0], vec![ids[1], ids[0], ids[1]])
            .unwrap();
        history
            .record_applied_vertex_split(ids[1], vec![ids[1], ids[2]])
            .unwrap();
        history.replace_vertex(ids[3], ids[0]);
        let claims = history.entity_history().unwrap();
        let expected: Vec<_> = ids[..3]
            .iter()
            .map(|id| EntityKey::vertex(id.index()))
            .collect();
        assert_eq!(claims[&EntityKey::vertex(ids[0].index())], expected);
        assert_eq!(claims[&EntityKey::vertex(ids[3].index())], expected);
        assert_eq!(history.resolve_vertex(ids[0]), ids[0]);
        let mut conflicting = history.clone();
        conflicting.remove_vertex(ids[0]);
        assert!(conflicting.entity_history().is_err());
        assert!(
            conflicting
                .record_applied_vertex_split(ids[0], vec![ids[0]])
                .is_err()
        );
        history.replace_vertex(ids[2], ids[0]);
        assert!(history.entity_history().is_err());
    }

    #[test]
    fn entity_history_retains_split_components_without_accepting_cross_entity_cycles() {
        use remus_topology::journal::EntityKey;
        let mut topo = Topology::new();
        let vertices: Vec<_> = (0..4)
            .map(|i| topo.add_vertex(Vertex::new(Point3::new(f64::from(i), 0.0, 0.0), 1e-7)))
            .collect();
        let a = topo.add_edge(Edge::new(vertices[0], vertices[3], EdgeCurve::Line));
        topo.edge_mut(a).unwrap().set_end(vertices[1]);
        let b = topo.add_edge(Edge::new(vertices[1], vertices[3], EdgeCurve::Line));
        topo.edge_mut(b).unwrap().set_end(vertices[2]);
        let c = topo.add_edge(Edge::new(vertices[2], vertices[3], EdgeCurve::Line));
        let mut history = ReShape::new();
        history.split_edge(a, vec![a, b]);
        history.split_edge(b, vec![b, c]);
        let claims = history.entity_history().unwrap();
        assert_eq!(
            claims[&EntityKey::edge(a.index())],
            vec![
                EntityKey::edge(a.index()),
                EntityKey::edge(b.index()),
                EntityKey::edge(c.index())
            ]
        );
        assert_eq!(
            claims[&EntityKey::edge(b.index())],
            vec![EntityKey::edge(b.index()), EntityKey::edge(c.index())]
        );
        history.replace_edge(c, a);
        assert!(history.entity_history().is_err());
        let mut identity = ReShape::new();
        identity.split_edge(a, vec![a]);
        assert_eq!(
            identity.entity_history().unwrap()[&EntityKey::edge(a.index())],
            vec![EntityKey::edge(a.index())]
        );
    }

    #[test]
    fn entity_history_composes_splits_merges_and_removals() {
        use remus_topology::journal::EntityKey;
        let mut topo = Topology::new();
        let vertices: Vec<_> = (0..4)
            .map(|i| topo.add_vertex(Vertex::new(Point3::new(f64::from(i), 0.0, 0.0), 1e-7)))
            .collect();
        let edges: Vec<_> = (0..5)
            .map(|_| topo.add_edge(Edge::new(vertices[0], vertices[1], EdgeCurve::Line)))
            .collect();
        let wire = add_wire(&mut topo, edges[0]);
        let faces: Vec<_> = (0..4).map(|_| add_face(&mut topo, wire)).collect();
        let mut reshape = ReShape::new();
        reshape.replace_vertex(vertices[0], vertices[1]);
        reshape.replace_vertex(vertices[1], vertices[2]);
        reshape.remove_vertex(vertices[3]);
        reshape.split_edge(edges[0], vec![edges[1], edges[2]]);
        reshape.replace_edge(edges[1], edges[3]);
        reshape.split_edge(edges[2], vec![edges[3], edges[4]]);
        reshape.remove_edge(edges[4]);
        reshape.split_face(faces[0], vec![faces[1], faces[2]]);
        reshape.replace_face(faces[1], faces[3]);
        reshape.remove_face(faces[2]);
        let history = reshape.entity_history().unwrap();
        assert_eq!(
            history[&EntityKey::vertex(vertices[0].index())],
            vec![EntityKey::vertex(vertices[2].index())]
        );
        assert!(history[&EntityKey::vertex(vertices[3].index())].is_empty());
        assert_eq!(
            history[&EntityKey::edge(edges[0].index())],
            vec![EntityKey::edge(edges[3].index())]
        );
        assert!(!history.contains_key(&EntityKey::edge(edges[3].index())));
        assert_eq!(
            history[&EntityKey::face(faces[0].index())],
            vec![EntityKey::face(faces[3].index())]
        );
        assert!(history[&EntityKey::face(faces[2].index())].is_empty());
    }

    #[test]
    fn entity_history_refuses_cycles_without_confusing_identity() {
        let mut topo = Topology::new();
        let a = add_edge(
            &mut topo,
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
        );
        let b = add_edge(
            &mut topo,
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
        );
        let mut reshape = ReShape::new();
        reshape.replace_edge(a, a);
        assert!(reshape.entity_history().is_ok());
        reshape.replace_edge(a, b);
        reshape.replace_edge(b, a);
        assert!(
            matches!(reshape.entity_history(),Err(crate::HealError::FixFailed(reason)) if reason.contains("cyclic replacement history"))
        );
    }

    #[test]
    fn successive_vertex_merges_reroot_existing_aliases() {
        let mut topo = Topology::new();
        let vertices: Vec<_> = (0..4)
            .map(|i| topo.add_vertex(Vertex::new(Point3::new(f64::from(i), 0.0, 0.0), 1e-7)))
            .collect();
        let mut reshape = ReShape::new();
        reshape.replace_vertex(vertices[0], vertices[1]);
        reshape.replace_vertex(vertices[1], vertices[0]);
        assert_eq!(reshape.resolve_vertex(vertices[1]), vertices[0]);
        reshape.replace_vertex(vertices[1], vertices[2]);
        reshape.replace_vertex(vertices[3], vertices[1]);
        for &vertex in &vertices {
            assert_eq!(reshape.resolve_vertex(vertex), vertices[1]);
        }
        assert!(reshape.entity_history().is_ok());
    }

    #[test]
    fn entity_history_resolves_long_chains_without_truncation() {
        use remus_topology::journal::EntityKey;
        let mut topo = Topology::new();
        let vertices: Vec<_> = (0..1024)
            .map(|i| topo.add_vertex(Vertex::new(Point3::new(f64::from(i), 0.0, 0.0), 1e-7)))
            .collect();
        let mut reshape = ReShape::new();
        for pair in vertices.windows(2) {
            reshape.replace_vertex(pair[0], pair[1]);
        }
        let last = *vertices.last().unwrap();
        let history = reshape.entity_history().unwrap();
        assert_eq!(
            history[&EntityKey::vertex(vertices[0].index())],
            vec![EntityKey::vertex(last.index())]
        );
        assert_eq!(reshape.resolve_vertex(vertices[0]), last);
        reshape.remove_vertex(last);
        assert!(
            reshape
                .entity_history()
                .unwrap()
                .values()
                .all(Vec::is_empty)
        );
    }

    fn add_edge(topo: &mut Topology, start: Point3, end: Point3) -> EdgeId {
        let start = topo.add_vertex(Vertex::new(start, 1e-7));
        let end = topo.add_vertex(Vertex::new(end, 1e-7));
        topo.add_edge(Edge::new(start, end, EdgeCurve::Line))
    }

    fn add_wire(topo: &mut Topology, edge: EdgeId) -> WireId {
        topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], false).unwrap())
    }

    fn add_face(topo: &mut Topology, wire: WireId) -> FaceId {
        topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: 0.0,
            },
        ))
    }

    fn add_shell(topo: &mut Topology, faces: Vec<FaceId>) -> ShellId {
        topo.add_shell(Shell::new(faces).unwrap())
    }

    fn add_solid(topo: &mut Topology, outer: ShellId, inner: Vec<ShellId>) -> SolidId {
        topo.add_solid(Solid::new(outer, inner))
    }

    #[test]
    fn apply_resolves_edge_wire_and_face_replacement_chains() {
        let mut topo = Topology::new();
        let edge_a = add_edge(
            &mut topo,
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
        );
        let edge_b = add_edge(
            &mut topo,
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
        );
        let edge_c = add_edge(
            &mut topo,
            Point3::new(0.0, 2.0, 0.0),
            Point3::new(1.0, 2.0, 0.0),
        );
        let wire_a = add_wire(&mut topo, edge_a);
        let wire_b = add_wire(&mut topo, edge_a);
        let wire_c = add_wire(&mut topo, edge_a);
        let face_a = add_face(&mut topo, wire_a);
        let face_b = add_face(&mut topo, wire_a);
        let face_c = add_face(&mut topo, wire_a);
        let shell = add_shell(&mut topo, vec![face_a]);
        let solid = add_solid(&mut topo, shell, vec![]);

        let mut reshape = ReShape::new();
        reshape.replace_edge(edge_a, edge_b);
        reshape.replace_edge(edge_b, edge_c);
        reshape.replace_wire(wire_a, wire_b);
        reshape.replace_wire(wire_b, wire_c);
        reshape.replace_face(face_a, face_b);
        reshape.replace_face(face_b, face_c);

        reshape.apply(&mut topo, solid).unwrap();

        let final_face = topo.shell(shell).unwrap().faces()[0];
        assert_eq!(final_face, face_c, "face replacement chain stopped early");
        let final_wire = topo.face(final_face).unwrap().outer_wire();
        let final_edges = topo.wire(final_wire).unwrap().edges();
        assert_eq!(final_edges.len(), 1);
        assert_eq!(
            final_edges[0].edge(),
            edge_c,
            "edge replacement chain stopped early"
        );
        assert_ne!(final_wire, wire_a, "wire replacement was not applied");
    }

    #[test]
    fn apply_updates_vertices_edges_wires_faces_and_shells_on_inner_shells() {
        let mut topo = Topology::new();
        let outer_edge = add_edge(
            &mut topo,
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
        );
        let outer_wire = add_wire(&mut topo, outer_edge);
        let outer_face = add_face(&mut topo, outer_wire);
        let outer_shell = add_shell(&mut topo, vec![outer_face]);

        let old_start = topo.add_vertex(Vertex::new(Point3::new(0.0, 1.0, 0.0), 1e-7));
        let end = topo.add_vertex(Vertex::new(Point3::new(1.0, 1.0, 0.0), 1e-7));
        let new_start = topo.add_vertex(Vertex::new(Point3::new(0.0, 1.0, 1.0), 1e-7));
        let inner_edge = topo.add_edge(Edge::new(old_start, end, EdgeCurve::Line));
        let replacement_edge = topo.add_edge(Edge::new(old_start, end, EdgeCurve::Line));
        let inner_wire = add_wire(&mut topo, inner_edge);
        let replacement_wire = add_wire(&mut topo, inner_edge);
        let kept_face = add_face(&mut topo, inner_wire);
        let removed_face = add_face(&mut topo, inner_wire);
        let old_inner_shell = add_shell(&mut topo, vec![kept_face, removed_face]);
        let new_inner_shell = add_shell(&mut topo, vec![kept_face, removed_face]);
        let solid = add_solid(&mut topo, outer_shell, vec![old_inner_shell]);

        let mut reshape = ReShape::new();
        reshape.replace_vertex(old_start, new_start);
        reshape.replace_edge(inner_edge, replacement_edge);
        reshape.replace_wire(inner_wire, replacement_wire);
        reshape.remove_face(removed_face);
        reshape.replace_shell(old_inner_shell, new_inner_shell);

        reshape.apply(&mut topo, solid).unwrap();

        let solid_data = topo.solid(solid).unwrap();
        assert_eq!(solid_data.outer_shell(), outer_shell);
        assert_eq!(solid_data.inner_shells(), &[new_inner_shell]);
        assert_eq!(topo.shell(new_inner_shell).unwrap().faces(), &[kept_face]);

        let final_wire = topo.face(kept_face).unwrap().outer_wire();
        let final_edge = topo.wire(final_wire).unwrap().edges()[0].edge();
        assert_eq!(final_edge, replacement_edge);
        assert_eq!(topo.edge(final_edge).unwrap().start(), new_start);
    }

    #[test]
    fn final_shell_ids_deduplicates_resolved_shells_in_reference_order() {
        let mut topo = Topology::new();
        let edge = add_edge(
            &mut topo,
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
        );
        let wire = add_wire(&mut topo, edge);
        let face = add_face(&mut topo, wire);
        let outer = add_shell(&mut topo, vec![face]);
        let old_inner = add_shell(&mut topo, vec![face]);
        let new_inner = add_shell(&mut topo, vec![face]);
        let solid = add_solid(
            &mut topo,
            outer,
            vec![old_inner, new_inner, old_inner, outer],
        );

        let mut reshape = ReShape::new();
        reshape.replace_shell(old_inner, new_inner);

        assert_eq!(
            reshape.final_shell_ids(&topo, solid).unwrap(),
            vec![outer, new_inner]
        );
    }

    #[test]
    fn apply_retains_shell_when_face_actions_would_remove_every_face() {
        let mut topo = Topology::new();
        let edge = add_edge(
            &mut topo,
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
        );
        let wire = add_wire(&mut topo, edge);
        let face = add_face(&mut topo, wire);
        let keep = add_face(&mut topo, wire);
        let other_removed = add_face(&mut topo, wire);
        let outer = add_shell(&mut topo, vec![keep, other_removed]);
        let shell = add_shell(&mut topo, vec![face]);
        let solid = add_solid(&mut topo, outer, vec![shell]);

        let mut reshape = ReShape::new();
        reshape.remove_face(other_removed);
        reshape.remove_face(face);
        let result = reshape.apply(&mut topo, solid);
        assert!(
            matches!(result, Err(crate::HealError::FixFailed(message)) if message.contains("empty a retained shell"))
        );
        assert_eq!(topo.shell(shell).unwrap().faces(), &[face]);
        assert_eq!(topo.shell(outer).unwrap().faces(), &[keep, other_removed]);
    }

    #[test]
    fn unrelated_face_actions_leave_an_existing_empty_shell_alone() {
        let mut topo = Topology::new();
        let edge = add_edge(
            &mut topo,
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
        );
        let wire = add_wire(&mut topo, edge);
        let face = add_face(&mut topo, wire);
        let shell = topo.add_shell(Shell::empty());
        let empty = add_solid(&mut topo, shell, vec![]);

        let mut reshape = ReShape::new();
        reshape.remove_face(face);
        assert_eq!(reshape.apply(&mut topo, empty).unwrap(), empty);
        assert!(topo.shell(shell).unwrap().faces().is_empty());
    }

    #[test]
    fn automatic_small_face_heal_keeps_a_shell_of_only_small_faces() {
        let mut topo = Topology::new();
        let outer_face =
            remus_topology::builder::make_rectangle_face(&mut topo, 2.0, 1.0, 1e-7).unwrap();
        let tiny_face =
            remus_topology::builder::make_rectangle_face(&mut topo, 1e-8, 1e-8, 1e-7).unwrap();
        let outer = add_shell(&mut topo, vec![outer_face]);
        let cavity = add_shell(&mut topo, vec![tiny_face]);
        let solid = add_solid(&mut topo, outer, vec![cavity]);
        assert!(
            crate::analysis::face::analyze_face(
                &topo,
                tiny_face,
                &remus_math::tolerance::Tolerance::default()
            )
            .unwrap()
            .is_small
        );

        // Default (Auto) healing declines the removal instead of failing.
        let (_, report) =
            crate::fix::fix_shape(&mut topo, solid, &crate::fix::FixConfig::default()).unwrap();

        assert_eq!(topo.shell(cavity).unwrap().faces(), &[tiny_face]);
        assert_eq!(topo.shell(outer).unwrap().faces(), &[outer_face]);
        let tiny_wire = topo.face(tiny_face).unwrap().outer_wire();
        assert_eq!(topo.wire(tiny_wire).unwrap().edges().len(), 4);
        assert!(
            report
                .actions
                .iter()
                .all(|action| action.kind != crate::fix::RepairActionKind::SmallFaceRemoved)
        );
    }

    #[test]
    fn shape_fix_reports_when_the_requested_removal_would_empty_a_shell() {
        let mut topo = Topology::new();
        let face = remus_topology::builder::make_rectangle_face(&mut topo, 2.0, 1.0, 1e-7).unwrap();
        let shell = add_shell(&mut topo, vec![face]);
        let solid = add_solid(&mut topo, shell, vec![]);
        let config = crate::fix::FixConfig {
            fix_small_area: crate::fix::FixMode::On,
            ..Default::default()
        };

        let result = crate::fix::fix_shape(&mut topo, solid, &config);
        assert!(
            matches!(result, Err(crate::HealError::FixFailed(message)) if message.contains("empty a retained shell"))
        );
        assert_eq!(topo.shell(shell).unwrap().faces(), &[face]);
    }

    #[test]
    fn automatic_small_face_heal_preserves_a_full_torus() {
        let mut topo = Topology::new();
        let center = Point3::new(0.0, 0.0, 0.0);
        let surface = remus_math::surfaces::ToroidalSurface::new(center, 3.0, 1.0).unwrap();
        let v = topo.add_vertex(Vertex::new(Point3::new(4.0, 0.0, 0.0), 1e-7));
        let a = topo.add_edge(Edge::new(v, v, EdgeCurve::Line));
        let b = topo.add_edge(Edge::new(v, v, EdgeCurve::Line));
        let wire = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(a, true),
                    OrientedEdge::new(b, true),
                    OrientedEdge::new(a, false),
                    OrientedEdge::new(b, false),
                ],
                true,
            )
            .unwrap(),
        );
        let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Torus(surface)));
        let shell = add_shell(&mut topo, vec![face]);
        let solid = add_solid(&mut topo, shell, vec![]);

        let (_, report) =
            crate::fix::fix_shape(&mut topo, solid, &crate::fix::FixConfig::default()).unwrap();
        assert_eq!(topo.shell(shell).unwrap().faces(), &[face]);
        let retained_wire = topo.face(face).unwrap().outer_wire();
        let seam_uses: Vec<_> = topo
            .wire(retained_wire)
            .unwrap()
            .edges()
            .iter()
            .map(|edge| (edge.edge(), edge.is_forward()))
            .collect();
        assert_eq!(seam_uses, [(a, true), (b, true), (a, false), (b, false)]);
        assert!(
            report
                .actions
                .iter()
                .all(|action| action.kind != crate::fix::RepairActionKind::SmallFaceRemoved)
        );
    }

    #[test]
    fn explicit_same_parameter_still_refuses_full_torus_seam_markers() {
        let mut topo = Topology::new();
        let center = Point3::new(0.0, 0.0, 0.0);
        let surface = remus_math::surfaces::ToroidalSurface::new(center, 3.0, 1.0).unwrap();
        let v = topo.add_vertex(Vertex::new(Point3::new(4.0, 0.0, 0.0), 1e-7));
        let a = topo.add_edge(Edge::new(v, v, EdgeCurve::Line));
        let b = topo.add_edge(Edge::new(v, v, EdgeCurve::Line));
        let uses = [(a, true), (b, true), (a, false), (b, false)];
        let wire = topo.add_wire(
            Wire::new(
                uses.iter()
                    .map(|&(edge, forward)| OrientedEdge::new(edge, forward))
                    .collect(),
                true,
            )
            .unwrap(),
        );
        let face = topo.add_face(Face::new(wire, vec![], FaceSurface::Torus(surface)));
        let shell = add_shell(&mut topo, vec![face]);
        let solid = add_solid(&mut topo, shell, vec![]);
        let config = crate::fix::FixConfig {
            fix_same_parameter: crate::fix::FixMode::On,
            fix_small_area: crate::fix::FixMode::Off,
            fix_degenerate_edges: crate::fix::FixMode::Off,
            ..crate::fix::FixConfig::default()
        };

        let (_, report) = crate::fix::fix_shape(&mut topo, solid, &config).unwrap();

        // Each marker is a seam used in both senses with no pcurve: the
        // explicit request is disclosed as the typed seam refusal, once per
        // marker, and the markers stay as they were.
        let seam_refusals: usize = report
            .refusals
            .iter()
            .filter(|refusal| refusal.kind == crate::fix::RepairRefusalKind::AmbiguousSeamPcurve)
            .map(|refusal| refusal.count)
            .sum();
        assert_eq!(seam_refusals, 4, "two seams, each with two uses");
        assert_eq!(topo.shell(shell).unwrap().faces(), &[face]);
        let retained: Vec<_> = topo
            .wire(topo.face(face).unwrap().outer_wire())
            .unwrap()
            .edges()
            .iter()
            .map(|edge| (edge.edge(), edge.is_forward()))
            .collect();
        assert_eq!(retained, uses);
    }

    #[test]
    fn apply_reverses_split_edge_order_for_reversed_wire_use() {
        let mut topo = Topology::new();
        let start = Point3::new(0.0, 0.0, 0.0);
        let middle = Point3::new(1.0, 0.0, 0.0);
        let end = Point3::new(2.0, 0.0, 0.0);
        let original = add_edge(&mut topo, start, end);
        let first = add_edge(&mut topo, start, middle);
        let second = add_edge(&mut topo, middle, end);
        let wire =
            topo.add_wire(Wire::new(vec![OrientedEdge::new(original, false)], false).unwrap());
        let face = add_face(&mut topo, wire);
        let shell = add_shell(&mut topo, vec![face]);
        let solid = add_solid(&mut topo, shell, vec![]);

        let mut reshape = ReShape::new();
        reshape.split_edge(original, vec![first, second]);
        reshape.apply(&mut topo, solid).unwrap();

        let final_wire = topo.face(face).unwrap().outer_wire();
        let final_edges = topo.wire(final_wire).unwrap().edges();
        assert_eq!(final_edges.len(), 2);
        assert_eq!(final_edges[0].edge(), second);
        assert!(!final_edges[0].is_forward());
        assert_eq!(final_edges[1].edge(), first);
        assert!(!final_edges[1].is_forward());
    }
    /// A quarter-circle use on a cylinder has the same nonzero lift at
    /// both endpoints. Reversing the use swaps those endpoints and must
    /// retain the lifted trace rather than reset its branch to zero.
    #[test]
    fn flipped_cylinder_use_keeps_its_lifted_trace() {
        use remus_math::curves::Circle3D;
        use remus_math::curves2d::{Curve2D, Line2D};
        use remus_math::surfaces::CylindricalSurface;
        use remus_math::vec::{Point2, Vec2};
        use remus_topology::coedge::PeriodicWinding;
        use remus_topology::pcurve::PCurve;
        let mut topo = Topology::new();
        let origin = Point3::new(0.0, 0.0, 0.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let x = Vec3::new(1.0, 0.0, 0.0);
        let circle = Circle3D::new_with_ref(origin, z, 1.0, x).unwrap();
        let end = std::f64::consts::FRAC_PI_2;
        let a = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
        let b = topo.add_vertex(Vertex::new(circle.evaluate(end), 1e-7));
        let mut arc = Edge::new(a, b, EdgeCurve::Circle(circle));
        arc.set_trim(Some((0.0, end)));
        let arc = topo.add_edge(arc);
        let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(arc, true)], false).unwrap());
        let carrier =
            FaceSurface::Cylinder(CylindricalSurface::with_ref_dir(origin, z, 1.0, x).unwrap());
        let face = topo.add_face(Face::new(wire, vec![], carrier.clone()));
        let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
        let solid = topo.add_solid(Solid::new(shell, vec![]));
        let pc = PCurve::new(
            Curve2D::Line(
                Line2D::new(Point2::new(std::f64::consts::TAU, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
            ),
            0.0,
            end,
        );
        topo.set_pcurve_oriented(arc, face, true, pc).unwrap();
        let cid = topo
            .face_loop(topo.face(face).unwrap().boundary_loops()[0])
            .unwrap()
            .coedges()[0];
        topo.set_coedge_periodic_winding(cid, PeriodicWinding::new(1, 0))
            .unwrap();
        let reversed =
            topo.add_wire(Wire::new(vec![OrientedEdge::new(arc, false)], false).unwrap());
        let mut reshape = ReShape::new();
        reshape.replace_wire(wire, reversed);
        reshape.apply(&mut topo, solid).unwrap();
        let cid = topo
            .face_loop(topo.face(face).unwrap().boundary_loops()[0])
            .unwrap()
            .coedges()[0];
        let c = topo.coedge(cid).unwrap();
        assert_eq!(c.periodic_winding(), PeriodicWinding::new(1, 0));
        let pc = c.pcurve().unwrap();
        for (t, vertex) in [(pc.t_start(), b), (pc.t_end(), a)] {
            let uv = pc.evaluate(t);
            assert!(
                (carrier.evaluate(uv.x(), uv.y()).unwrap() - topo.vertex(vertex).unwrap().point())
                    .length()
                    < 1e-12
            );
            let principal = carrier
                .project_point(topo.vertex(vertex).unwrap().point())
                .unwrap();
            assert!((uv.x() - principal.0 - std::f64::consts::TAU).abs() < 1e-12);
        }
    }
}
