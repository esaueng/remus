//! Exact union boundary of two axis-aligned boxes in general position.
//! Each source face contributes its rectangle minus the part inside the
//! other box. Every new corner takes all three coordinates from input
//! planes, so adjacent trims agree exactly, without a section solve.

use remus_math::aabb::Aabb3;
use remus_math::context::{OperationContext, WorkBudgets};
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

use super::{BooleanOp, FaceSpec, allowed_operand_box, assembly};

/// A rejected clipped boundary must leave the ordinary exact solver
/// available, even when the caller permits approximate results.
pub(super) fn attempt(
    topo: &mut Topology,
    solids: [SolidId; 2],
    boxes: [Aabb3; 2],
    context: &OperationContext,
    mut finish: impl FnMut(&mut Topology, Option<SolidId>) -> Result<SolidId, crate::OperationsError>,
) -> Result<SolidId, crate::OperationsError> {
    if let Some(result) = try_fuse(topo, solids, boxes, context, |topo, solid| {
        finish(topo, Some(solid))
    }) {
        return Ok(result);
    }
    context.check_cancelled()?;
    finish(topo, None)
}

fn try_fuse(
    topo: &mut Topology,
    solids: [SolidId; 2],
    boxes: [Aabb3; 2],
    context: &OperationContext,
    accept: impl FnOnce(&mut Topology, SolidId) -> Result<SolidId, crate::OperationsError>,
) -> Option<SolidId> {
    let tol = context.tolerance;
    let [a, b] = boxes;
    let common = allowed_operand_box(BooleanOp::Intersect, a, b);
    let envelope = a.union(b);
    // Leave nonstandard work limits to the engine that enforces them.
    if context.budgets != WorkBudgets::new() || tol.linear > context.max_entity_tolerance {
        return None;
    }
    // Four distinct levels per axis, with positive overlap. Keep contacts,
    // slivers and nearly coplanar faces on the general tolerance path.
    for axis in 0..3 {
        let levels = [envelope.min, common.min, common.max, envelope.max].map(|p| p.0[axis]);
        if !levels
            .windows(2)
            .all(|w| (w[1] - w[0]).is_finite() && w[1] - w[0] > 10.0 * tol.linear)
        {
            return None;
        }
    }
    let mut specs = Vec::with_capacity(12);
    for (solid, bounds) in solids.into_iter().zip(boxes) {
        clip_box(topo, solid, bounds, common, tol.linear, &mut specs)?;
    }
    // Each corner belongs to exactly three faces: either an original
    // corner or an edge crossing the other box's face.
    let uses: usize = specs
        .iter()
        .map(|f| f.vertices().len() + f.inner_wires().iter().map(Vec::len).sum::<usize>())
        .sum();
    remus_topology::transaction::run_transacted(topo, |topo| {
        let built = assembly::assemble_solid_mixed_with_shared_vertices(topo, &specs, &[], tol)?;
        let (f, e, v) = remus_topology::explorer::solid_entity_counts(topo, built.solid)?;
        if f != specs.len() || 2 * e != uses || 3 * v != uses {
            return Err(crate::OperationsError::NonManifoldResult);
        }
        accept(topo, built.solid)
    })
    .ok()
}

/// The classifier reads six approximate plane equations. Require all six
/// exact, outward rectangular trims as well, including the actual edge
/// geometry. Never fill a hole or straighten a nearly axial face.
#[allow(clippy::float_cmp)]
fn clip_box(
    topo: &Topology,
    solid: SolidId,
    bounds: Aabb3,
    common: Aabb3,
    linear: f64,
    specs: &mut Vec<FaceSpec>,
) -> Option<()> {
    let body = topo.solid(solid).ok()?;
    let shell = topo.shell(body.outer_shell()).ok()?;
    if !body.inner_shells().is_empty() || shell.faces().len() != 6 {
        return None;
    }
    remus_topology::validation::validate_shell_closed(shell, topo).ok()?;
    let mut seen = [false; 6];
    for &fid in shell.faces() {
        let face = topo.face(fid).ok()?;
        let &FaceSurface::Plane { normal, d } = face.surface() else {
            return None;
        };
        let axis = normal.0.iter().position(|n| n.abs() == 1.0)?;
        let positive = normal.0[axis] > 0.0;
        let side = 2 * axis + usize::from(positive);
        let u = (axis + 1) % 3;
        let v = (axis + 2) % 3;
        let level = if positive { bounds.max } else { bounds.min }.0[axis];
        if seen[side]
            || normal.0[u] != 0.0
            || normal.0[v] != 0.0
            || d != normal.0[axis] * level
            || face.is_reversed()
            || !face.inner_wires().is_empty()
        {
            return None;
        }
        seen[side] = true;
        let rectangle = |b: Aabb3| {
            let mut p = b.min;
            p.0[axis] = level;
            let mut q = b.max;
            q.0[axis] = level;
            let mut corners = [p, p, q, q];
            corners[1].0[u] = q.0[u];
            corners[3].0[u] = p.0[u];
            if !positive {
                corners.swap(1, 3);
            }
            corners
        };
        let outer = rectangle(bounds);
        verify_rectangle(topo, fid, outer, linear)?;
        let emit = |vertices, inner_wires| FaceSpec::Planar {
            vertices,
            normal,
            d,
            inner_wires,
        };
        if level < common.min.0[axis] || level > common.max.0[axis] {
            specs.push(emit(outer.to_vec(), vec![]));
        } else {
            let inner = rectangle(common);
            if [u, v]
                .into_iter()
                .all(|k| bounds.min.0[k] < common.min.0[k] && bounds.max.0[k] > common.max.0[k])
            {
                specs.push(emit(
                    outer.to_vec(),
                    vec![inner.into_iter().rev().collect()],
                ));
            } else {
                for vertices in difference(outer, inner)? {
                    specs.push(emit(vertices, vec![]));
                }
            }
        }
    }
    Some(())
}

/// Shared assembly creates fresh vertices at the operation tolerance.
/// Decline if that would shrink an input tolerance or lose a stored trim.
fn verify_rectangle(
    topo: &Topology,
    fid: remus_topology::face::FaceId,
    outer: [Point3; 4],
    linear: f64,
) -> Option<()> {
    let wire = topo.wire(topo.face(fid).ok()?.outer_wire()).ok()?;
    if !wire.is_closed() || wire.edges().len() != 4 {
        return None;
    }
    let first = wire.edges()[0];
    let corner = topo
        .vertex(first.oriented_start(topo.edge(first.edge()).ok()?))
        .ok()?
        .point();
    let offset = outer.iter().position(|p| *p == corner)?;
    for (i, oe) in wire.edges().iter().enumerate() {
        let edge = topo.edge(oe.edge()).ok()?;
        let start = topo.vertex(oe.oriented_start(edge)).ok()?;
        let end = topo.vertex(oe.oriented_end(edge)).ok()?;
        if !matches!(edge.curve(), EdgeCurve::Line)
            || edge.trim().is_some()
            || topo.has_pcurve(oe.edge(), fid).ok()?
            || !(0.0..=linear).contains(&start.tolerance())
            || edge
                .tolerance()
                .is_some_and(|t| !(0.0..=linear).contains(&t))
        {
            return None;
        }
        let j = (offset + i) % 4;
        if start.point() != outer[j] || end.point() != outer[(j + 1) % 4] {
            return None;
        }
    }
    Some(())
}

/// Subtract a rectangle touching at least one side. Walk the outer edges
/// forward and the inner edges backward, cancelling their shared intervals.
/// The remainder may vanish, be one loop, or split into two separate faces.
#[allow(clippy::float_cmp)]
fn difference(outer: [Point3; 4], inner: [Point3; 4]) -> Option<Vec<Vec<Point3>>> {
    let mut segments = Vec::with_capacity(8);
    for i in 0..4 {
        let j = (i + 1) % 4;
        let (p, q, r, s) = (outer[i], outer[j], inner[i], inner[j]);
        let shared = (0..3).all(|k| p.0[k] != q.0[k] || p.0[k] == r.0[k]);
        if shared {
            if p != r {
                segments.push((p, r));
            }
            if s != q {
                segments.push((s, q));
            }
        } else {
            segments.extend([(p, q), (s, r)]);
        }
    }
    let mut loops = Vec::new();
    while let Some((start, mut next)) = segments.pop() {
        let mut vertices = vec![start];
        while next != start {
            vertices.push(next);
            let index = segments.iter().position(|&(p, _)| p == next)?;
            next = segments.swap_remove(index).1;
        }
        loops.push(vertices);
    }
    Some(loops)
}

#[cfg(test)]
mod tests;
