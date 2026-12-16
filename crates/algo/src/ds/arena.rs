// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! GFA arena — owns all transient state for a boolean operation.

use std::collections::BTreeMap;

use remus_topology::arena::Arena;
use remus_topology::edge::EdgeId;
use remus_topology::face::FaceId;
use remus_topology::vertex::VertexId;

use super::curve::IntersectionCurveDS;
use super::face_info::FaceInfo;
use super::interference::InterferenceTable;
use super::pave::{CommonBlock, CommonBlockId, Pave, PaveBlock, PaveBlockId};

/// Owns all transient GFA state for a single boolean operation.
///
/// The PaveFiller reads from `&Topology` and writes to `&mut GfaArena`.
/// Only the Builder's `make_split_edges` phase commits new entities
/// into `&mut Topology`.
#[derive(Debug, Clone)]
pub struct GfaArena {
    /// Arena for pave block allocation.
    pub pave_blocks: Arena<PaveBlock>,
    /// Construction lineage for FF section edges: the store-space edge index
    /// of an intersection-curve edge, mapped to the store-space indices of
    /// the two faces whose intersection generated it (Issue 12; the split
    /// lineage needs no table — pave blocks record `original_edge` →
    /// `split_edge` already).
    pub section_edge_origins: std::collections::BTreeMap<usize, (usize, usize)>,
    /// Intersection curves from face-face intersection.
    pub curves: Vec<IntersectionCurveDS>,
    /// Per-face intersection state.
    pub face_info: BTreeMap<FaceId, FaceInfo>,
    /// All interference records.
    pub interference: InterferenceTable,
    /// Same-domain vertex mapping (original to canonical).
    /// When two vertices are coincident, they map to the same canonical vertex.
    pub same_domain_vertices: BTreeMap<VertexId, VertexId>,
    /// Per-edge pave blocks (original edge to its pave block IDs).
    pub edge_pave_blocks: BTreeMap<EdgeId, Vec<PaveBlockId>>,
    /// CommonBlocks grouping coincident pave blocks.
    pub common_blocks: Arena<CommonBlock>,
    /// Reverse map: PaveBlock → its CommonBlock (if any).
    pub pb_to_cb: BTreeMap<PaveBlockId, CommonBlockId>,
    /// Spatial index over pave-block endpoint vertices, for O(1) coincidence
    /// lookup during intersection (built after VV, when `edge_pave_blocks` and
    /// the same-domain mapping are fixed). `None` falls back to a linear scan.
    pub pave_vertex_index: Option<super::PaveVertexIndex>,
}

impl GfaArena {
    /// Creates a new empty GFA arena.
    #[must_use]
    pub fn new() -> Self {
        Self {
            pave_blocks: Arena::new(),
            section_edge_origins: std::collections::BTreeMap::new(),
            curves: Vec::new(),
            face_info: BTreeMap::new(),
            interference: InterferenceTable::default(),
            same_domain_vertices: BTreeMap::new(),
            edge_pave_blocks: BTreeMap::new(),
            common_blocks: Arena::new(),
            pb_to_cb: BTreeMap::new(),
            pave_vertex_index: None,
        }
    }

    /// Build [`Self::pave_vertex_index`] over the current pave-block endpoint
    /// vertices, for O(1) coincidence lookups during intersection.
    ///
    /// Call once after Phase VV, when `edge_pave_blocks` (fixed at init) and the
    /// same-domain mapping (set only by VV) no longer change. The build walks
    /// the blocks in `edge_pave_blocks` ascending-`EdgeId` order, start-before-
    /// end within each block, recording each vertex's position as `rank` so the
    /// index reproduces the linear scan's first-match tie-break exactly. Each
    /// entry carries the larger of its declared vertex-ball radius and the
    /// operation floor; invalid tolerance values are rejected before the index
    /// becomes visible.
    pub fn build_pave_vertex_index(
        &mut self,
        topo: &remus_topology::Topology,
        floor: f64,
    ) -> Result<(), remus_topology::TopologyError> {
        if !floor.is_finite() || floor.is_sign_negative() {
            return Err(remus_topology::TopologyError::InvalidToleranceValue {
                entity: "predicate floor",
                value: floor,
            });
        }
        let mut entries: Vec<(u32, VertexId, remus_math::vec::Point3, f64)> = Vec::new();
        let mut max_radius = floor;
        let mut rank: u32 = 0;
        for pbs in self.edge_pave_blocks.values() {
            for &pb_id in pbs {
                if let Some(pb) = self.pave_blocks.get(pb_id) {
                    for vid in [pb.start.vertex, pb.end.vertex] {
                        let resolved = self.resolve_vertex(vid);
                        let v = topo.vertex(resolved)?;
                        let tolerance = v.tolerance();
                        if !tolerance.is_finite() || tolerance.is_sign_negative() {
                            return Err(remus_topology::TopologyError::InvalidToleranceValue {
                                entity: "vertex",
                                value: tolerance,
                            });
                        }
                        let radius = tolerance.max(floor);
                        max_radius = max_radius.max(radius);
                        entries.push((rank, resolved, v.point(), radius));
                        rank = rank.saturating_add(1);
                    }
                }
            }
        }
        // The same index also serves the EF grazing-contact lookup, whose
        // radius is capped at 1e-3. A larger cell keeps both lookups bounded to
        // the same 3x3x3 stencil rather than scanning every pave endpoint.
        self.pave_vertex_index = Some(super::PaveVertexIndex::build(
            max_radius.max(1e-3),
            entries.into_iter(),
        ));
        Ok(())
    }

    /// Resolves a vertex to its same-domain canonical vertex.
    /// Returns the input vertex if no SD mapping exists.
    /// Follows chains transitively (e.g. vb→va→vc returns vc).
    #[must_use]
    pub fn resolve_vertex(&self, v: VertexId) -> VertexId {
        let mut current = v;
        loop {
            match self.same_domain_vertices.get(&current).copied() {
                Some(parent) if parent != current => current = parent,
                _ => return current,
            }
        }
    }

    /// Registers two vertices as same-domain (coincident).
    /// Both map to the one with the lower index.
    pub fn merge_vertices(&mut self, v1: VertexId, v2: VertexId) {
        let canonical = if v1.index() <= v2.index() { v1 } else { v2 };
        let other = if canonical == v1 { v2 } else { v1 };
        self.same_domain_vertices.insert(other, canonical);
    }

    /// Gets or creates the `FaceInfo` for the given face.
    pub fn face_info_mut(&mut self, face: FaceId) -> &mut FaceInfo {
        self.face_info.entry(face).or_default()
    }

    /// Gets the `FaceInfo` for the given face, if it exists.
    #[must_use]
    pub fn face_info(&self, face: FaceId) -> Option<&FaceInfo> {
        self.face_info.get(&face)
    }

    /// Initializes a pave block for an edge from its start/end vertices.
    pub fn init_edge_pave_block(
        &mut self,
        edge: EdgeId,
        start_vertex: VertexId,
        start_param: f64,
        end_vertex: VertexId,
        end_param: f64,
    ) -> PaveBlockId {
        let start = Pave::new(start_vertex, start_param);
        let end = Pave::new(end_vertex, end_param);
        let pb = PaveBlock::new(edge, start, end);
        let pb_id = self.pave_blocks.alloc(pb);
        self.edge_pave_blocks.entry(edge).or_default().push(pb_id);
        pb_id
    }

    /// Collect leaf pave blocks (blocks with no children).
    ///
    /// If a block has children, recursively returns their leaves instead.
    pub fn collect_leaf_pave_blocks(&self, pb_ids: &[PaveBlockId]) -> Vec<PaveBlockId> {
        let mut leaves = Vec::new();
        for &pb_id in pb_ids {
            if let Some(pb) = self.pave_blocks.get(pb_id) {
                if pb.children.is_empty() {
                    leaves.push(pb_id);
                } else {
                    leaves.extend(self.collect_leaf_pave_blocks(&pb.children));
                }
            }
        }
        leaves
    }

    /// Create a new CommonBlock grouping the given PaveBlocks.
    pub fn create_common_block(&mut self, pbs: Vec<PaveBlockId>) -> CommonBlockId {
        let cb = CommonBlock {
            pave_blocks: pbs,
            split_edge: None,
        };
        let cb_id = self.common_blocks.alloc(cb);
        // Register reverse mapping after alloc (pave_blocks moved into CB).
        if let Some(cb) = self.common_blocks.get(cb_id) {
            for &pb in &cb.pave_blocks {
                self.pb_to_cb.insert(pb, cb_id);
            }
        }
        cb_id
    }
}

impl Default for GfaArena {
    fn default() -> Self {
        Self::new()
    }
}
