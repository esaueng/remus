//! Shell fixing — face-level fixes, orientation consistency.

use std::collections::HashMap;

use remus_topology::Topology;
use remus_topology::shell::ShellId;

use super::FixResult;
use super::config::{FixConfig, FixMode};
use crate::HealError;
use crate::context::HealContext;
use crate::status::Status;

/// Fix a shell: run face-level fixes, then repair orientation consistency.
///
/// 1. Runs [`analyze_shell`](crate::analysis::shell::analyze_shell) to detect
///    boundary edges, non-manifold edges, and orientation inconsistencies.
/// 2. Iterates all faces and calls [`fix_face`](super::face::fix_face) on each.
/// 3. If `config.fix_orientation` permits, traverses the shell via BFS and
///    flips faces whose shared-edge directions disagree with their neighbors.
///
/// # Errors
///
/// Returns [`HealError`] if entity lookups fail.
#[allow(clippy::too_many_lines)]
pub fn fix_shell(
    topo: &mut Topology,
    shell_id: ShellId,
    ctx: &mut HealContext,
    config: &FixConfig,
) -> Result<FixResult, HealError> {
    let mut result = FixResult::ok();

    let analysis = crate::analysis::shell::analyze_shell(topo, shell_id)?;

    if !analysis.boundary_edges.is_empty() {
        ctx.warn(format!(
            "shell has {} boundary (free) edges",
            analysis.boundary_edges.len()
        ));
    }
    if !analysis.non_manifold_edges.is_empty() {
        ctx.warn(format!(
            "shell has {} non-manifold edges",
            analysis.non_manifold_edges.len()
        ));
    }

    let shell = topo.shell(shell_id)?;
    let face_ids: Vec<_> = shell.faces().to_vec();

    // Automatic small-face removal never empties a shell: when every face
    // is small the shell is a small feature in its own right, and removing
    // them all would leave invalid topology (`fix_small_faces` declines the
    // same case). Decline it here, with a warning, rather than fail the whole
    // heal; an explicit `On` request still reaches the reshape's refusal.
    let mut face_config = config.clone();
    if config.fix_small_area == FixMode::Auto && !face_ids.is_empty() {
        let mut all_small = true;
        for &fid in &face_ids {
            if !crate::analysis::face::analyze_face(topo, fid, &ctx.tolerance)?.is_small {
                all_small = false;
                break;
            }
        }
        if all_small {
            ctx.warn(format!(
                "all {} faces in shell {shell_id:?} are small; skipping removal to preserve shell",
                face_ids.len()
            ));
            // The automatic fixers that delete boundary pieces would
            // dismantle the same small feature edge by edge.
            for mode in [
                &mut face_config.fix_small_area,
                &mut face_config.fix_small_edges,
                &mut face_config.fix_degenerate_edges,
                &mut face_config.fix_notched,
                &mut face_config.fix_tail,
            ] {
                if *mode == FixMode::Auto {
                    *mode = FixMode::Off;
                }
            }
        }
    }

    for &fid in &face_ids {
        let face_result = super::face::fix_face(topo, fid, ctx, &face_config)?;
        result.merge(&face_result);
    }

    let should_fix_orientation = config
        .fix_orientation
        .should_fix(!analysis.orientation_consistent);

    if should_fix_orientation {
        let orientation_result = fix_orientation(topo, shell_id, ctx)?;
        result.merge(&orientation_result);
    }

    Ok(result)
}

/// Check and repair face orientation consistency within a shell.
///
/// For each edge shared by exactly two faces, the two faces should
/// traverse that edge in opposite directions. If they traverse it in the
/// same direction, one face is flipped (its `reversed` flag is toggled).
///
/// Uses a BFS traversal starting from the first face: each visited face
/// is considered "correctly oriented", and neighbors that disagree are
/// flipped to match.
#[allow(clippy::too_many_lines)]
fn fix_orientation(
    topo: &mut Topology,
    shell_id: ShellId,
    ctx: &mut HealContext,
) -> Result<FixResult, HealError> {
    let shell = topo.shell(shell_id)?;
    let face_ids: Vec<_> = shell.faces().to_vec();

    if face_ids.is_empty() {
        return Ok(FixResult::ok());
    }

    let _face_idx_map: HashMap<usize, usize> = face_ids
        .iter()
        .enumerate()
        .map(|(i, fid)| (fid.index(), i))
        .collect();

    let mut face_edge_info: Vec<(usize, usize, bool)> = Vec::new();

    for (i, &fid) in face_ids.iter().enumerate() {
        let face = topo.face(fid)?;
        // Read the wires and edges the face fixers left behind: the face
        // still names its originals until the reshape is applied.
        let wire_ids: Vec<_> = std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .map(|wid| ctx.reshape.current_wire(wid))
            .collect();

        // Compose the face's own reversal into the wire's sense. A face flagged
        // `is_reversed` traverses its boundary opposite to what its wire
        // records, so the raw flag is not the direction the shell actually sees.
        // Reading it raw made this pass flip faces that were already correct:
        // `fix_shape` on a box with a cylindrical through-hole came back with
        // volume 1041.9 instead of 874.3, and disabling `fix_orientation` alone
        // restored it. Mirrors `offset::assemble::orient_shell_faces`.
        let face_reversed = face.is_reversed();

        for wid in wire_ids {
            let wire = topo.wire(wid)?;
            for oe in wire.edges() {
                let Some(edge) = ctx.reshape.resolve_edge(oe.edge()) else {
                    continue;
                };
                let effective_forward = oe.is_forward() != face_reversed;
                face_edge_info.push((i, edge.index(), effective_forward));
            }
        }
    }

    // Key: edge index. Value: vec of (face_position, is_forward).
    let mut edge_faces: HashMap<usize, Vec<(usize, bool)>> = HashMap::new();
    for &(face_pos, edge_idx, is_forward) in &face_edge_info {
        edge_faces
            .entry(edge_idx)
            .or_default()
            .push((face_pos, is_forward));
    }

    // Build per-face edge list for efficient BFS neighbor lookup.
    let n = face_ids.len();
    let mut face_edges: Vec<Vec<(usize, bool)>> = vec![Vec::new(); n];
    for &(face_pos, edge_idx, is_forward) in &face_edge_info {
        face_edges[face_pos].push((edge_idx, is_forward));
    }

    let mut visited = vec![false; n];
    let mut needs_flip = vec![false; n];
    let mut queue = std::collections::VecDeque::new();

    visited[0] = true;
    queue.push_back(0);

    while let Some(current) = queue.pop_front() {
        for &(edge_idx, is_forward) in &face_edges[current] {
            if let Some(neighbors) = edge_faces.get(&edge_idx) {
                for &(neighbor_pos, neighbor_fwd) in neighbors {
                    if neighbor_pos == current || visited[neighbor_pos] {
                        continue;
                    }
                    visited[neighbor_pos] = true;

                    // In a consistently oriented shell, adjacent faces
                    // traverse the shared edge in opposite directions.
                    let current_effective_fwd = if needs_flip[current] {
                        !is_forward
                    } else {
                        is_forward
                    };

                    if current_effective_fwd == neighbor_fwd {
                        // Same direction: neighbor needs to be flipped.
                        needs_flip[neighbor_pos] = true;
                    }

                    queue.push_back(neighbor_pos);
                }
            }
        }
    }

    let mut flipped_count = 0usize;
    for (i, &fid) in face_ids.iter().enumerate() {
        if needs_flip[i] {
            let face = topo.face_mut(fid)?;
            let current_reversed = face.is_reversed();
            face.set_reversed(!current_reversed);
            flipped_count += 1;
        }
    }

    if flipped_count > 0 {
        ctx.info(format!(
            "flipped {flipped_count} faces for orientation consistency"
        ));
        Ok(FixResult::changed(
            Status::DONE1,
            super::RepairActionKind::ShellFaceOrientationFixed,
            flipped_count,
        ))
    } else {
        Ok(FixResult::ok())
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests {
    use super::*;
    use remus_topology::face::FaceSurface;
    use remus_topology::test_utils::make_unit_cube_manifold;
    use remus_topology::wire::{OrientedEdge, Wire};

    /// One cube face with one use's sense flipped: the reorder flips it
    /// back, so the shell pass must read the reordered wire and flip nothing.
    #[test]
    fn orientation_reads_the_reordered_wires() {
        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let shell = topo.solid(solid).unwrap().outer_shell();
        let faces = topo.shell(shell).unwrap().faces().to_vec();
        let face = faces[2];
        let wire = topo.face(face).unwrap().outer_wire();
        let mut uses = topo.wire(wire).unwrap().edges().to_vec();
        uses[2] = OrientedEdge::new(uses[2].edge(), !uses[2].is_forward());
        let broken = topo.add_wire(Wire::new(uses, true).unwrap());
        topo.set_face_boundary_wires(face, broken, vec![]).unwrap();

        let sense = |topo: &Topology| -> Vec<(bool, remus_math::vec::Vec3)> {
            faces
                .iter()
                .map(|&f| {
                    let face = topo.face(f).unwrap();
                    let FaceSurface::Plane { normal, .. } = face.surface() else {
                        unreachable!("a cube face is planar");
                    };
                    (face.is_reversed(), *normal)
                })
                .collect()
        };
        let before = sense(&topo);
        let mut ctx = HealContext::new();
        fix_shell(&mut topo, shell, &mut ctx, &FixConfig::default()).unwrap();
        assert_ne!(ctx.reshape.current_wire(broken), broken);
        for (k, ((rev0, n0), (rev1, n1))) in before.iter().zip(sense(&topo)).enumerate() {
            assert_eq!(*rev0, rev1, "face {k} flipped");
            assert!(n0.dot(n1) > 0.0, "face {k} normal flipped");
        }
    }

    /// A use whose sense the reorder flips keeps its pcurve through the
    /// reshape: the old one, range reversed.
    #[test]
    fn a_flipped_use_keeps_its_pcurve_through_the_reshape() {
        use remus_math::curves2d::{Curve2D, Line2D};
        use remus_math::vec::{Point2, Vec2};
        use remus_topology::pcurve::PCurve;

        let mut topo = Topology::new();
        let solid = make_unit_cube_manifold(&mut topo);
        let shell = topo.solid(solid).unwrap().outer_shell();
        let face = topo.shell(shell).unwrap().faces()[2];
        let wire = topo.face(face).unwrap().outer_wire();
        let mut uses = topo.wire(wire).unwrap().edges().to_vec();
        uses[2] = OrientedEdge::new(uses[2].edge(), !uses[2].is_forward());
        let broken = topo.add_wire(Wire::new(uses.clone(), true).unwrap());
        topo.set_face_boundary_wires(face, broken, vec![]).unwrap();
        let line = Line2D::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        for oe in &uses {
            topo.set_pcurve_oriented(
                oe.edge(),
                face,
                oe.is_forward(),
                PCurve::new(Curve2D::Line(line.clone()), 0.0, 1.0),
            )
            .unwrap();
        }

        // Both periodic coordinates must survive a flipped use, not just
        // the pcurve geometry. The reshape is independent of carrier type.
        let winding = remus_topology::coedge::PeriodicWinding::new(2, -3);
        for lid in topo.face(face).unwrap().boundary_loops().to_vec() {
            for cid in topo.face_loop(lid).unwrap().coedges().to_vec() {
                topo.set_coedge_periodic_winding(cid, winding).unwrap();
            }
        }
        let mut ctx = HealContext::new();
        let config = FixConfig {
            fix_same_parameter: crate::fix::config::FixMode::Off,
            ..FixConfig::default()
        };
        fix_shell(&mut topo, shell, &mut ctx, &config).unwrap();
        ctx.reshape.apply(&mut topo, solid).unwrap();

        let rebuilt = topo.face(face).unwrap().outer_wire();
        assert_ne!(rebuilt, broken);
        for &lid in topo.face(face).unwrap().boundary_loops() {
            for &cid in topo.face_loop(lid).unwrap().coedges() {
                assert_eq!(topo.coedge(cid).unwrap().periodic_winding(), winding);
            }
        }
        for oe in topo.wire(rebuilt).unwrap().edges() {
            let pcurve = topo.pcurve_oriented(oe.edge(), face, oe.is_forward());
            assert!(pcurve.is_some(), "use of {:?} lost its pcurve", oe.edge());
            let pcurve = pcurve.unwrap();
            if oe.edge() == uses[2].edge() {
                assert!((pcurve.t_start() - 1.0).abs() < 1e-15, "{pcurve:?}");
            }
        }
    }
}
