// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Finalize pave block structure by splitting at extra paves.
//!
//! For each edge's pave blocks, if a pave block has accumulated `extra_paves`
//! from intersection phases (VE, EE, EF), this phase splits it into child
//! pave blocks and updates `edge_pave_blocks` to reference the leaves.

use crate::ds::GfaArena;
use crate::error::AlgoError;
use remus_math::compact_sort::CompactSort;

/// Split all pave blocks at their extra paves.
///
/// After this, each pave block represents a contiguous edge segment
/// with no pending intersection points. The `edge_pave_blocks` map
/// is updated to reference leaf (unsplit) pave blocks only.
///
/// # Errors
///
/// Returns [`AlgoError`] if arena operations fail.
#[allow(clippy::unnecessary_wraps)] // Result kept for API consistency with other phases
pub fn perform(arena: &mut GfaArena) -> Result<(), AlgoError> {
    // Collect edges that need processing (can't iterate and mutate simultaneously)
    let edges: Vec<_> = arena.edge_pave_blocks.keys().copied().collect();

    for edge_id in edges {
        let pb_ids: Vec<_> = arena
            .edge_pave_blocks
            .get(&edge_id)
            .cloned()
            .unwrap_or_default();

        let mut new_pb_ids = Vec::new();
        for pb_id in pb_ids {
            let has_extras = arena
                .pave_blocks
                .get(pb_id)
                .is_some_and(|pb| !pb.extra_paves.is_empty());

            if has_extras {
                let children = split_at_extra_paves(arena, pb_id);
                log::debug!(
                    "MakeBlocks: edge {edge_id:?} pave block {pb_id:?} split into {} children",
                    children.len(),
                );
                new_pb_ids.extend(children);
            } else {
                // No extras — keep the original pave block as a leaf
                new_pb_ids.push(pb_id);
            }
        }

        arena.edge_pave_blocks.insert(edge_id, new_pb_ids);
    }

    Ok(())
}

/// Split one pave block at its accumulated extra paves and record the
/// children on it. Returns the children in traversal order; a block whose
/// extras all fall on its ends still yields one child spanning it.
///
/// Shared by the operand-edge blocks here and the face-face section blocks
/// in [`super::section_paves`].
pub(super) fn split_at_extra_paves(
    arena: &mut GfaArena,
    pb_id: crate::ds::PaveBlockId,
) -> Vec<crate::ds::PaveBlockId> {
    // Snapshot all data we need before mutating
    let Some((original_edge, start, end, extra_paves)) = arena
        .pave_blocks
        .get(pb_id)
        .map(|pb| (pb.original_edge, pb.start, pb.end, pb.extra_paves.clone()))
    else {
        return Vec::new();
    };

    let mut sorted_paves = extra_paves;
    sorted_paves.retain(|pave| {
        let lo = start.parameter.min(end.parameter) + 1e-10;
        let hi = start.parameter.max(end.parameter) - 1e-10;
        pave.parameter > lo && pave.parameter < hi
    });
    if end.parameter >= start.parameter {
        // hot: 2,095+ calls, ~66k n*log2(n) work in one criterion --test + native perf pass.
        #[allow(clippy::disallowed_methods)]
        sorted_paves.sort_by(|a, b| a.parameter.total_cmp(&b.parameter));
    } else {
        sorted_paves.compact_sort_by(|a, b| b.parameter.total_cmp(&a.parameter));
    }
    sorted_paves.dedup_by(|a, b| (a.parameter - b.parameter).abs() < 1e-10);

    let mut prev_pave = start;
    let mut children = Vec::new();

    for pave in &sorted_paves {
        let child = crate::ds::PaveBlock::new(original_edge, prev_pave, *pave);
        let child_id = arena.pave_blocks.alloc(child);
        children.push(child_id);
        prev_pave = *pave;
    }

    let last_child = crate::ds::PaveBlock::new(original_edge, prev_pave, end);
    let last_id = arena.pave_blocks.alloc(last_child);
    children.push(last_id);

    if let Some(pb) = arena.pave_blocks.get_mut(pb_id) {
        pb.children.clone_from(&children);
    }
    children
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use remus_math::vec::Point3;
    use remus_topology::Topology;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::vertex::Vertex;

    use crate::ds::{GfaArena, Pave};

    #[test]
    fn descending_block_splits_in_source_traversal_order() {
        let mut topo = Topology::new();
        let v_start = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
        let v_end = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), 1e-7));
        let v_high = topo.add_vertex(Vertex::new(Point3::new(0.25, 0.0, 0.0), 1e-7));
        let v_low = topo.add_vertex(Vertex::new(Point3::new(0.75, 0.0, 0.0), 1e-7));
        let edge = topo.add_edge(Edge::new(v_start, v_end, EdgeCurve::Line));

        let mut arena = GfaArena::new();
        arena.init_edge_pave_block(edge, v_start, 5.0, v_end, 1.0);
        let pb_id = arena.edge_pave_blocks[&edge][0];
        let pb = arena.pave_blocks.get_mut(pb_id).unwrap();
        pb.add_extra_pave(Pave::new(v_low, 2.0));
        pb.add_extra_pave(Pave::new(v_high, 4.0));

        super::perform(&mut arena).unwrap();

        let ranges: Vec<_> = arena.edge_pave_blocks[&edge]
            .iter()
            .map(|&id| arena.pave_blocks.get(id).unwrap().parameter_range())
            .collect();
        assert_eq!(ranges, vec![(5.0, 4.0), (4.0, 2.0), (2.0, 1.0)]);
    }
}
