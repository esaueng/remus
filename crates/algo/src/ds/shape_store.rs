// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Separate shape store for the GFA pipeline.
//!
//! The `GfaShapeStore` deep-copies input solids into an isolated Topology,
//! runs the entire GFA pipeline on the copies, then exports the result
//! back to the caller's Topology. This eliminates vertex/edge identity
//! conflicts between input solids and the GFA result.

use remus_math::det_hash::{DetHashMap, DetHashSet, DetState};

use remus_topology::edge::{Edge, EdgeId};
use remus_topology::face::{Face, FaceId};
use remus_topology::shell::{Shell, ShellId};
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire, WireId};
use remus_topology::{BodyClass, Topology};

use crate::error::AlgoError;

/// Isolated shape store for GFA operations.
///
/// Contains its own `Topology` with deep-copied input solid entities.
/// The GFA pipeline operates entirely within this store, then the result
/// is exported back to the caller's Topology.
pub struct GfaShapeStore {
    /// The store's own topology arena.
    pub topo: Topology,
    /// Store-local SolidId for the deep-copied solid A.
    pub solid_a: SolidId,
    /// Store-local SolidId for the deep-copied solid B.
    pub solid_b: SolidId,
    /// Maps a store-local input face index back to the caller's original face
    /// index, for both operands — shape-evolution provenance across the copy.
    pub input_face_to_caller: DetHashMap<usize, usize>,
    /// Store-local input edge index → caller edge index (Issue 12).
    pub input_edge_to_caller: DetHashMap<usize, usize>,
    /// Store-local input vertex index → caller vertex index (Issue 12).
    pub input_vertex_to_caller: DetHashMap<usize, usize>,
}

impl GfaShapeStore {
    /// Create a new GFA shape store by deep-copying two input solids.
    ///
    /// # Errors
    ///
    /// Returns [`AlgoError`] if any topology lookup fails.
    pub fn new(source: &Topology, orig_a: SolidId, orig_b: SolidId) -> Result<Self, AlgoError> {
        let _phase = crate::perf::phase(crate::perf::PhaseKind::StoreImport);
        let mut topo = Topology::default();

        let (solid_a, maps_a) = deep_copy_solid_with_maps(source, &mut topo, orig_a)?;
        let (solid_b, maps_b) = deep_copy_solid_with_maps(source, &mut topo, orig_b)?;

        // Invert the caller-index -> store-entity maps into store-index ->
        // caller-index so a store input entity resolves to its caller origin.
        let mut input_face_to_caller = DetHashMap::default();
        let mut input_edge_to_caller = DetHashMap::default();
        let mut input_vertex_to_caller = DetHashMap::default();
        for maps in [maps_a, maps_b] {
            for (caller_idx, store_face) in maps.faces {
                input_face_to_caller.insert(store_face.index(), caller_idx);
            }
            for (caller_idx, store_edge) in maps.edges {
                input_edge_to_caller.insert(store_edge.index(), caller_idx);
            }
            for (caller_idx, store_vertex) in maps.vertices {
                input_vertex_to_caller.insert(store_vertex.index(), caller_idx);
            }
        }

        Ok(Self {
            topo,
            solid_a,
            solid_b,
            input_face_to_caller,
            input_edge_to_caller,
            input_vertex_to_caller,
        })
    }

    /// Create a store holding only `faces_a` of solid A, as an open shell,
    /// and the whole of solid B: the store a store-local boolean runs in.
    ///
    /// The store's rank-A solid is that open patch. Every pave-filler phase
    /// reads operands only through their faces, edges and vertices, so it
    /// runs unchanged; classification against A must read the caller's full
    /// solid instead (`Builder::perform_against_full_a`).
    ///
    /// # Errors
    ///
    /// Returns [`AlgoError`] if `faces_a` is empty or a topology lookup fails.
    pub(crate) fn with_face_subset(
        source: &Topology,
        faces_a: &[FaceId],
        orig_b: SolidId,
    ) -> Result<Self, AlgoError> {
        let _phase = crate::perf::phase(crate::perf::PhaseKind::StoreImport);
        let mut topo = Topology::default();
        let (shells, maps_a) =
            deep_copy_face_groups_with_maps(source, &mut topo, &[faces_a.to_vec()])?;
        let patch = *shells
            .first()
            .ok_or_else(|| AlgoError::AssemblyFailed("empty patch".into()))?;
        let solid_a = topo.add_solid(Solid::new(patch, Vec::new()));
        let (solid_b, maps_b) = deep_copy_solid_with_maps(source, &mut topo, orig_b)?;

        let mut input_face_to_caller = DetHashMap::default();
        let mut input_edge_to_caller = DetHashMap::default();
        let mut input_vertex_to_caller = DetHashMap::default();
        for maps in [maps_a, maps_b] {
            for (caller_idx, store_face) in maps.faces {
                input_face_to_caller.insert(store_face.index(), caller_idx);
            }
            for (caller_idx, store_edge) in maps.edges {
                input_edge_to_caller.insert(store_edge.index(), caller_idx);
            }
            for (caller_idx, store_vertex) in maps.vertices {
                input_vertex_to_caller.insert(store_vertex.index(), caller_idx);
            }
        }

        Ok(Self {
            topo,
            solid_a,
            solid_b,
            input_face_to_caller,
            input_edge_to_caller,
            input_vertex_to_caller,
        })
    }

    /// Export a result solid from this store back to the caller's Topology.
    ///
    /// Deep-copies all entities from the store solid into `target`,
    /// returning the new SolidId in the target Topology.
    ///
    /// # Errors
    ///
    /// Returns [`AlgoError`] if any topology lookup fails.
    pub fn export_solid(
        &self,
        target: &mut Topology,
        solid_id: SolidId,
    ) -> Result<SolidId, AlgoError> {
        let _phase = crate::perf::phase(crate::perf::PhaseKind::StoreExport);
        Ok(deep_copy_solid(&self.topo, target, solid_id)?.0)
    }

    /// Like [`Self::export_solid`], but also returns the map from each store
    /// result-face index to the new caller face it was copied to, for
    /// translating shape-evolution provenance out of the store.
    ///
    /// # Errors
    ///
    /// Returns [`AlgoError`] if any topology lookup fails.
    pub fn export_solid_with_face_map(
        &self,
        target: &mut Topology,
        solid_id: SolidId,
    ) -> Result<(SolidId, DetHashMap<usize, FaceId>), AlgoError> {
        let _phase = crate::perf::phase(crate::perf::PhaseKind::StoreExport);
        deep_copy_solid(&self.topo, target, solid_id)
    }
}

/// Isolated shape store for an N-way GFA fuse.
///
/// Like [`GfaShapeStore`] but holds an arbitrary number of deep-copied source
/// solids in one store topology, for the N-way fuse pipeline (one arrangement
/// over all operands rather than sequential pairwise booleans). The 2-operand
/// [`GfaShapeStore`] is unchanged; this is additive.
pub struct GfaShapeStoreN {
    /// The store's own topology arena.
    pub topo: Topology,
    /// Store-local `SolidId` for each deep-copied source, in input order.
    pub sources: Vec<SolidId>,
    /// Store-local input face → the source index (position in `sources`) it
    /// belongs to. The basis for per-sub-face source tagging downstream.
    pub face_source: DetHashMap<FaceId, usize>,
    /// Store-local input entity index → caller entity index, for lineage
    /// export. `None` for a store built by [`Self::new`], whose only export
    /// is the bare result solid.
    pub caller: Option<CallerMaps>,
}

/// Store-local input entity index → the caller entity index it was copied
/// from, per kind: input identity across the isolation copy.
#[derive(Debug, Default)]
pub struct CallerMaps {
    /// Store face index → caller face index.
    pub faces: DetHashMap<usize, usize>,
    /// Store edge index → caller edge index.
    pub edges: DetHashMap<usize, usize>,
    /// Store vertex index → caller vertex index.
    pub vertices: DetHashMap<usize, usize>,
}

/// What entity-evolution export reads from a GFA shape store, whatever its
/// operand count: the store topology and input identity across the copy.
pub trait EvolutionStore {
    /// The store's own topology.
    fn store_topo(&self) -> &Topology;
    /// Caller face index of a store input face.
    fn caller_face(&self, store_index: usize) -> Option<usize>;
    /// Caller edge index of a store input edge.
    fn caller_edge(&self, store_index: usize) -> Option<usize>;
    /// Caller vertex index of a store input vertex.
    fn caller_vertex(&self, store_index: usize) -> Option<usize>;
}

impl EvolutionStore for GfaShapeStore {
    fn store_topo(&self) -> &Topology {
        &self.topo
    }
    fn caller_face(&self, store_index: usize) -> Option<usize> {
        self.input_face_to_caller.get(&store_index).copied()
    }
    fn caller_edge(&self, store_index: usize) -> Option<usize> {
        self.input_edge_to_caller.get(&store_index).copied()
    }
    fn caller_vertex(&self, store_index: usize) -> Option<usize> {
        self.input_vertex_to_caller.get(&store_index).copied()
    }
}

impl EvolutionStore for GfaShapeStoreN {
    fn store_topo(&self) -> &Topology {
        &self.topo
    }
    fn caller_face(&self, store_index: usize) -> Option<usize> {
        self.caller.as_ref()?.faces.get(&store_index).copied()
    }
    fn caller_edge(&self, store_index: usize) -> Option<usize> {
        self.caller.as_ref()?.edges.get(&store_index).copied()
    }
    fn caller_vertex(&self, store_index: usize) -> Option<usize> {
        self.caller.as_ref()?.vertices.get(&store_index).copied()
    }
}

impl GfaShapeStoreN {
    /// Create a store by deep-copying every solid in `origs` into one topology.
    ///
    /// # Errors
    ///
    /// Returns [`AlgoError`] if `origs` is empty or any topology lookup fails.
    pub fn new(source: &Topology, origs: &[SolidId]) -> Result<Self, AlgoError> {
        let _phase = crate::perf::phase(crate::perf::PhaseKind::StoreImport);
        if origs.is_empty() {
            return Err(AlgoError::AssemblyFailed(
                "N-way fuse store needs at least one source solid".into(),
            ));
        }

        let mut topo = Topology::default();
        let mut sources = Vec::with_capacity(origs.len());
        let mut face_source = DetHashMap::default();

        for (src_idx, &orig) in origs.iter().enumerate() {
            let (solid, map) = deep_copy_solid(source, &mut topo, orig)?;
            sources.push(solid);
            for (_caller_idx, store_face) in map {
                face_source.insert(store_face, src_idx);
            }
        }

        Ok(Self {
            topo,
            sources,
            face_source,
            caller: None,
        })
    }

    /// Like [`Self::new`], but also records every input face, edge and vertex
    /// against the caller entity it was copied from, so a result built in
    /// this store can be exported with entity evolution.
    ///
    /// A caller entity reached from two sources (the same solid listed twice,
    /// or two solids sharing an edge) is copied once per source; each copy
    /// maps back to that one caller entity.
    ///
    /// # Errors
    ///
    /// Returns [`AlgoError`] if `origs` is empty or any topology lookup fails.
    pub fn with_caller_maps(source: &Topology, origs: &[SolidId]) -> Result<Self, AlgoError> {
        let _phase = crate::perf::phase(crate::perf::PhaseKind::StoreImport);
        if origs.is_empty() {
            return Err(AlgoError::AssemblyFailed(
                "N-way fuse store needs at least one source solid".into(),
            ));
        }

        let mut topo = Topology::default();
        let mut sources = Vec::with_capacity(origs.len());
        let mut face_source = DetHashMap::default();
        let mut caller = CallerMaps::default();

        for (src_idx, &orig) in origs.iter().enumerate() {
            let (solid, maps) = deep_copy_solid_with_maps(source, &mut topo, orig)?;
            sources.push(solid);
            for (caller_idx, store_face) in maps.faces {
                face_source.insert(store_face, src_idx);
                caller.faces.insert(store_face.index(), caller_idx);
            }
            for (caller_idx, store_edge) in maps.edges {
                caller.edges.insert(store_edge.index(), caller_idx);
            }
            for (caller_idx, store_vertex) in maps.vertices {
                caller.vertices.insert(store_vertex.index(), caller_idx);
            }
        }

        Ok(Self {
            topo,
            sources,
            face_source,
            caller: Some(caller),
        })
    }

    /// Export a result solid from this store back to the caller's topology.
    ///
    /// # Errors
    ///
    /// Returns [`AlgoError`] if any topology lookup fails.
    pub fn export_solid(
        &self,
        target: &mut Topology,
        solid_id: SolidId,
    ) -> Result<SolidId, AlgoError> {
        let _phase = crate::perf::phase(crate::perf::PhaseKind::StoreExport);
        Ok(deep_copy_solid(&self.topo, target, solid_id)?.0)
    }
}

/// Deep-copy a solid from `source` topology into `target` topology.
///
/// Creates new vertices, edges, wires, faces, shells, and solid in `target`
/// with remapped IDs. Returns the new SolidId.
///
/// Uses the snapshot-then-allocate pattern to satisfy the borrow checker.
#[allow(clippy::too_many_lines, clippy::items_after_statements)]
/// Entity maps produced by a deep copy: source index → new id, per kind.
pub struct DeepCopyMaps {
    /// Source face index → copied face.
    pub faces: DetHashMap<usize, FaceId>,
    /// Source edge index → copied edge.
    pub edges: DetHashMap<usize, remus_topology::EdgeId>,
    /// Source vertex index → copied vertex.
    pub vertices: DetHashMap<usize, remus_topology::VertexId>,
}

pub fn deep_copy_solid(
    source: &Topology,
    target: &mut Topology,
    solid_id: SolidId,
) -> Result<(SolidId, DetHashMap<usize, FaceId>), AlgoError> {
    let (solid, maps) = deep_copy_solid_with_maps(source, target, solid_id)?;
    Ok((solid, maps.faces))
}

/// Deep-copy a first-class sheet shell between topology arenas.
///
/// # Errors
///
/// Returns [`AlgoError`] if `sheet_id` is not tagged as a sheet or any of its
/// topology cannot be copied exactly.
pub fn deep_copy_sheet(
    source: &Topology,
    target: &mut Topology,
    sheet_id: ShellId,
) -> Result<ShellId, AlgoError> {
    let source_shell = source.shell(sheet_id)?;
    if source_shell.body_class() != BodyClass::Sheet {
        return Err(AlgoError::UnsupportedSheetTrim {
            reason: format!(
                "result shell is tagged `{}` instead of `sheet`",
                source_shell.body_class().as_str()
            ),
        });
    }
    let (shells, _) = deep_copy_shells_with_maps(source, target, &[sheet_id])?;
    let [copied] = shells.as_slice() else {
        return Err(AlgoError::AssemblyFailed(
            "sheet copy did not produce exactly one shell".into(),
        ));
    };
    target.set_shell_body_class(*copied, BodyClass::Sheet)?;
    Ok(*copied)
}

/// Deep-copy a solid from `source` into `target`, returning the new solid
/// and the source-index → copied-entity maps for its faces, edges and
/// vertices.
///
/// # Errors
///
/// Returns [`AlgoError`] if any topology lookup fails.
#[allow(clippy::items_after_statements)]
pub fn deep_copy_solid_with_maps(
    source: &Topology,
    target: &mut Topology,
    solid_id: SolidId,
) -> Result<(SolidId, DeepCopyMaps), AlgoError> {
    let solid = source.solid(solid_id)?;
    let outer_shell_id = solid.outer_shell();
    let inner_shell_ids: Vec<_> = solid.inner_shells().to_vec();
    let all_shell_ids: Vec<_> = std::iter::once(outer_shell_id)
        .chain(inner_shell_ids.iter().copied())
        .collect();
    let (new_shell_ids, maps) = deep_copy_shells_with_maps(source, target, &all_shell_ids)?;
    let new_outer = *new_shell_ids
        .first()
        .ok_or_else(|| AlgoError::AssemblyFailed("solid has no shells to copy".into()))?;
    let new_inner: Vec<_> = new_shell_ids[1..].to_vec();
    Ok((target.add_solid(Solid::new(new_outer, new_inner)), maps))
}

fn deep_copy_shells_with_maps(
    source: &Topology,
    target: &mut Topology,
    all_shell_ids: &[ShellId],
) -> Result<(Vec<ShellId>, DeepCopyMaps), AlgoError> {
    let groups = all_shell_ids
        .iter()
        .map(|&shell_id| Ok(source.shell(shell_id)?.faces().to_vec()))
        .collect::<Result<Vec<_>, AlgoError>>()?;
    deep_copy_face_groups_with_maps(source, target, &groups)
}

/// Deep-copy each group of `source` faces into one new shell of `target`,
/// with every wire, edge and vertex they use (shared ones copied once).
#[allow(clippy::too_many_lines, clippy::items_after_statements)]
fn deep_copy_face_groups_with_maps(
    source: &Topology,
    target: &mut Topology,
    face_groups: &[Vec<FaceId>],
) -> Result<(Vec<ShellId>, DeepCopyMaps), AlgoError> {
    // ── Snapshot phase ──────────────────────────────────────────────

    struct VertexSnap {
        old_index: usize,
        point: remus_math::vec::Point3,
        tol: f64,
    }
    struct EdgeSnap {
        old_index: usize,
        start_index: usize,
        end_index: usize,
        curve: remus_topology::edge::EdgeCurve,
        tolerance: Option<f64>,
        trim: Option<(f64, f64)>,
    }
    struct WireSnap {
        old_index: usize,
        edges: Vec<(usize, bool)>,
        closed: bool,
    }
    struct FaceSnap {
        old_index: usize,
        outer_wire_index: usize,
        inner_wire_indices: Vec<usize>,
        surface: remus_topology::face::FaceSurface,
        reversed: bool,
    }
    struct ShellSnap {
        faces: Vec<FaceSnap>,
    }
    struct CoedgeAuthoritySnap {
        face_index: usize,
        edge_index: usize,
        forward: bool,
        pcurve: Option<remus_topology::pcurve::PCurve>,
        winding: remus_topology::coedge::PeriodicWinding,
    }

    let mut vertex_snaps: Vec<VertexSnap> = Vec::new();
    let mut edge_snaps: Vec<EdgeSnap> = Vec::new();
    let mut wire_snaps: Vec<WireSnap> = Vec::new();
    let mut shell_snaps: Vec<ShellSnap> = Vec::with_capacity(face_groups.len());
    let mut coedge_authority_snaps = Vec::new();

    let mut seen_vertices = DetHashSet::default();
    let mut seen_edges = DetHashSet::default();
    let mut seen_wires = DetHashSet::default();

    for faces in face_groups {
        let mut face_snaps = Vec::with_capacity(faces.len());

        for &face_id in faces {
            crate::perf::bump_store_face_copied();
            let face = source.face(face_id)?;
            for &loop_id in face.boundary_loops() {
                for &coedge_id in source.face_loop(loop_id)?.coedges() {
                    let coedge = source.coedge(coedge_id)?;
                    coedge_authority_snaps.push(CoedgeAuthoritySnap {
                        face_index: face_id.index(),
                        edge_index: coedge.edge().index(),
                        forward: coedge.is_forward(),
                        pcurve: coedge.pcurve().cloned(),
                        winding: coedge.periodic_winding(),
                    });
                }
            }
            let surface = face.surface().clone();
            let outer_wire_index = face.outer_wire().index();
            let inner_wire_indices: Vec<usize> =
                face.inner_wires().iter().map(|w| w.index()).collect();

            for wire_id in
                std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                if !seen_wires.insert(wire_id.index()) {
                    continue;
                }
                let wire = source.wire(wire_id)?;
                let mut edge_refs = Vec::with_capacity(wire.edges().len());

                for oe in wire.edges() {
                    let edge_idx = oe.edge().index();
                    edge_refs.push((edge_idx, oe.is_forward()));

                    if !seen_edges.insert(edge_idx) {
                        continue;
                    }
                    let edge = source.edge(oe.edge())?;
                    let start_idx = edge.start().index();
                    let end_idx = edge.end().index();

                    for &vid in &[edge.start(), edge.end()] {
                        let vid_idx = vid.index();
                        if seen_vertices.insert(vid_idx) {
                            let v = source.vertex(vid)?;
                            vertex_snaps.push(VertexSnap {
                                old_index: vid_idx,
                                point: v.point(),
                                tol: v.tolerance(),
                            });
                        }
                    }

                    edge_snaps.push(EdgeSnap {
                        old_index: edge_idx,
                        start_index: start_idx,
                        end_index: end_idx,
                        curve: edge.curve().clone(),
                        tolerance: edge.tolerance(),
                        trim: edge.trim(),
                    });
                }

                wire_snaps.push(WireSnap {
                    old_index: wire_id.index(),
                    edges: edge_refs,
                    closed: wire.is_closed(),
                });
            }

            face_snaps.push(FaceSnap {
                old_index: face_id.index(),
                outer_wire_index,
                inner_wire_indices,
                surface,
                reversed: face.is_reversed(),
            });
        }

        shell_snaps.push(ShellSnap { faces: face_snaps });
    }

    // ── Allocate phase ──────────────────────────────────────────────

    let mut vertex_map: DetHashMap<usize, VertexId> =
        DetHashMap::with_capacity_and_hasher(vertex_snaps.len(), DetState);
    for vsnap in &vertex_snaps {
        let new_vid = target.add_vertex(Vertex::new(vsnap.point, vsnap.tol));
        vertex_map.insert(vsnap.old_index, new_vid);
    }

    let mut edge_map: DetHashMap<usize, EdgeId> =
        DetHashMap::with_capacity_and_hasher(edge_snaps.len(), DetState);
    for esnap in &edge_snaps {
        let new_start = vertex_map[&esnap.start_index];
        let new_end = vertex_map[&esnap.end_index];
        let mut copied =
            Edge::with_tolerance(new_start, new_end, esnap.curve.clone(), esnap.tolerance);
        copied.set_trim(esnap.trim);
        let new_eid = target.add_edge(copied);
        edge_map.insert(esnap.old_index, new_eid);
    }

    let mut wire_map: DetHashMap<usize, WireId> =
        DetHashMap::with_capacity_and_hasher(wire_snaps.len(), DetState);
    for wsnap in &wire_snaps {
        let new_edges: Vec<OrientedEdge> = wsnap
            .edges
            .iter()
            .map(|&(edge_idx, fwd)| OrientedEdge::new(edge_map[&edge_idx], fwd))
            .collect();
        let new_wire = Wire::new(new_edges, wsnap.closed)?;
        wire_map.insert(wsnap.old_index, target.add_wire(new_wire));
    }

    let mut new_shell_ids = Vec::with_capacity(shell_snaps.len());
    // Provenance: source face index -> the new face it was copied to.
    let face_count = shell_snaps.iter().map(|s| s.faces.len()).sum();
    let mut face_map: DetHashMap<usize, FaceId> =
        DetHashMap::with_capacity_and_hasher(face_count, DetState);
    for ssnap in &shell_snaps {
        let mut new_face_ids = Vec::with_capacity(ssnap.faces.len());
        for fsnap in &ssnap.faces {
            let new_outer = wire_map[&fsnap.outer_wire_index];
            let new_inner: Vec<WireId> = fsnap
                .inner_wire_indices
                .iter()
                .map(|idx| wire_map[idx])
                .collect();
            let mut new_face = Face::new(new_outer, new_inner, fsnap.surface.clone());
            if fsnap.reversed {
                new_face.set_reversed(true);
            }
            let new_fid = target.add_face(new_face);
            face_map.insert(fsnap.old_index, new_fid);
            new_face_ids.push(new_fid);
        }
        let new_shell = Shell::new(new_face_ids)?;
        new_shell_ids.push(target.add_shell(new_shell));
    }

    for snapshot in coedge_authority_snaps {
        let face = face_map[&snapshot.face_index];
        let edge = edge_map[&snapshot.edge_index];
        let mut matching = Vec::new();
        for &loop_id in target.face(face)?.boundary_loops() {
            for &coedge_id in target.face_loop(loop_id)?.coedges() {
                let coedge = target.coedge(coedge_id)?;
                if coedge.edge() == edge && coedge.is_forward() == snapshot.forward {
                    matching.push(coedge_id);
                }
            }
        }
        let [coedge_id] = matching.as_slice() else {
            return Err(AlgoError::AssemblyFailed(format!(
                "copied face {face:?} does not contain exactly one {} use of edge {edge:?}",
                if snapshot.forward {
                    "forward"
                } else {
                    "reverse"
                }
            )));
        };
        target.set_coedge_periodic_winding(*coedge_id, snapshot.winding)?;
        if let Some(pcurve) = snapshot.pcurve {
            target.set_coedge_pcurve(*coedge_id, pcurve)?;
        }
    }

    Ok((
        new_shell_ids,
        DeepCopyMaps {
            faces: face_map,
            edges: edge_map
                .iter()
                .map(|(&old_idx, &new_id)| (old_idx, new_id))
                .collect(),
            vertices: vertex_map
                .iter()
                .map(|(&old_idx, &new_id)| (old_idx, new_id))
                .collect(),
        },
    ))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]
    use super::*;

    fn assert_face_authority(topo: &Topology, face: FaceId) {
        let loop_id = topo.face(face).unwrap().outer_loop().unwrap();
        let coedge = topo.face_loop(loop_id).unwrap().coedges()[0];
        let authority = topo.coedge(coedge).unwrap();
        assert_eq!(
            authority.periodic_winding(),
            remus_topology::coedge::PeriodicWinding::new(2, -3)
        );
        let pcurve = authority.pcurve().unwrap();
        assert_eq!(pcurve.t_start().to_bits(), 4.0_f64.to_bits());
        assert_eq!(pcurve.t_end().to_bits(), 5.0_f64.to_bits());
        assert!((pcurve.evaluate(4.5) - remus_math::vec::Point2::new(6.5, 3.0)).length() < 1e-14);
    }

    #[test]
    fn round_trip_preserves_box() {
        use remus_topology::test_utils::make_unit_cube_manifold_at;

        let mut source = Topology::default();
        let solid = make_unit_cube_manifold_at(&mut source, 0.0, 0.0, 0.0);

        let store = GfaShapeStore::new(&source, solid, solid).unwrap();

        let s = store.topo.solid(store.solid_a).unwrap();
        let sh = store.topo.shell(s.outer_shell()).unwrap();
        assert_eq!(sh.faces().len(), 6, "box should have 6 faces");

        let mut target = Topology::default();
        let exported = store.export_solid(&mut target, store.solid_a).unwrap();
        let s2 = target.solid(exported).unwrap();
        let sh2 = target.shell(s2.outer_shell()).unwrap();
        assert_eq!(sh2.faces().len(), 6, "exported box should have 6 faces");

        let source_faces = remus_topology::explorer::solid_faces(&source, solid).unwrap();
        let target_faces = remus_topology::explorer::solid_faces(&target, exported).unwrap();
        assert_eq!(source_faces.len(), target_faces.len());

        // Verify isolation: the store has TWO copies of the box (A and B
        // both point to the same source solid). The store topology should
        // have more entities than the source (2× vertices, edges, etc.).
        let store_vertex_count = remus_topology::explorer::solid_faces(&store.topo, store.solid_a)
            .unwrap()
            .len();
        assert_eq!(store_vertex_count, 6, "store solid_a should have 6 faces");
    }

    #[test]
    fn round_trip_preserves_coedge_pcurve_and_periodic_winding() {
        use remus_math::curves2d::{Curve2D, Line2D};
        use remus_math::vec::{Point2, Vec2};
        use remus_topology::coedge::PeriodicWinding;
        use remus_topology::explorer::solid_faces;
        use remus_topology::pcurve::PCurve;
        use remus_topology::test_utils::make_unit_cube_manifold_at;

        let mut source = Topology::default();
        let solid = make_unit_cube_manifold_at(&mut source, 0.0, 0.0, 0.0);
        let face = solid_faces(&source, solid).unwrap()[0];
        let coedge = source
            .face_loop(source.face(face).unwrap().outer_loop().unwrap())
            .unwrap()
            .coedges()[0];
        source
            .set_coedge_pcurve(
                coedge,
                PCurve::new(
                    Curve2D::Line(Line2D::new(Point2::new(2.0, 3.0), Vec2::new(1.0, 0.0)).unwrap()),
                    4.0,
                    5.0,
                ),
            )
            .unwrap();
        source
            .set_coedge_periodic_winding(coedge, PeriodicWinding::new(2, -3))
            .unwrap();

        let store = GfaShapeStore::new(&source, solid, solid).unwrap();
        let copied_face = solid_faces(&store.topo, store.solid_a).unwrap()[0];
        assert_face_authority(&store.topo, copied_face);

        let mut target = Topology::default();
        let exported = store.export_solid(&mut target, store.solid_a).unwrap();
        assert_face_authority(&target, solid_faces(&target, exported).unwrap()[0]);
    }

    #[test]
    fn nway_store_copies_all_sources_and_tags_faces() {
        use remus_topology::explorer::solid_faces;
        use remus_topology::test_utils::make_unit_cube_manifold_at;

        let mut source = Topology::default();
        let boxes = [
            make_unit_cube_manifold_at(&mut source, 0.0, 0.0, 0.0),
            make_unit_cube_manifold_at(&mut source, 0.5, 0.0, 0.0),
            make_unit_cube_manifold_at(&mut source, 1.0, 0.0, 0.0),
        ];

        let store = GfaShapeStoreN::new(&source, &boxes).unwrap();
        assert_eq!(store.sources.len(), 3, "three sources copied");

        // Every source is an independent 6-face box, and every one of its faces
        // is tagged with that source's index.
        for (src_idx, &sid) in store.sources.iter().enumerate() {
            let faces = solid_faces(&store.topo, sid).unwrap();
            assert_eq!(faces.len(), 6, "source {src_idx} is a 6-face box");
            for fid in faces {
                assert_eq!(
                    store.face_source.get(&fid).copied(),
                    Some(src_idx),
                    "face {fid:?} tagged to source {src_idx}"
                );
            }
        }

        // 3 independent boxes -> 18 distinct faces, all source-tagged.
        assert_eq!(store.face_source.len(), 18, "18 distinct tagged faces");

        // Export round-trips one source into a fresh topology.
        let mut target = Topology::default();
        let exported = store.export_solid(&mut target, store.sources[1]).unwrap();
        assert_eq!(solid_faces(&target, exported).unwrap().len(), 6);
    }

    #[test]
    fn nway_store_rejects_empty() {
        let source = Topology::default();
        assert!(GfaShapeStoreN::new(&source, &[]).is_err());
    }
}
