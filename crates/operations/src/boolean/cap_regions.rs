//! Construction history for certified disconnected cap operations.
//! Each retained piece is copied from its source. The one possible
//! new patch is the annular wall of a nested cut.

use super::{
    BooleanOp, EdgeCurve, EdgeEvent, EntityEvolution, FaceId, FaceSurface, SolidId, Topology,
    VertexEvent, assembly, exact_only_refusal,
};
use crate::OperationsError;
use crate::copy::{CopiedSolidEntities, copy_solid_with_entity_map};
use remus_algo::{CapRelation, gfa::BooleanRegion};
use remus_math::{compact_sort::CompactSort, tolerance::Tolerance};
use remus_topology::{shell::Shell, solid::Solid};

fn shell_solid(topo: &mut Topology, faces: Vec<FaceId>) -> Result<SolidId, OperationsError> {
    let shell = topo.add_shell(Shell::new(faces)?);
    Ok(topo.add_solid(Solid::new(shell, vec![])))
}

fn copied(copy: CopiedSolidEntities) -> BooleanRegion {
    let mut evolution = EntityEvolution {
        faces: copy
            .face_map
            .into_iter()
            .map(|(from, to)| (to.index(), Some(from)))
            .collect(),
        edges: copy
            .edge_map
            .into_iter()
            .map(|(from, to)| (to.index(), EdgeEvent::Preserved(from)))
            .collect(),
        vertices: copy
            .vertex_map
            .into_iter()
            .map(|(from, to)| (to.index(), VertexEvent::Preserved(from)))
            .collect(),
    };
    evolution.faces.compact_sort_by_key(|e| e.0);
    evolution.edges.compact_sort_by_key(|e| e.0);
    evolution.vertices.compact_sort_by_key(|e| e.0);
    BooleanRegion {
        solid: copy.solid,
        evolution,
    }
}

/// The relation covers *every* component, including the clearance of
/// mixed extras. The single-component and contact cases keep their GFA
/// construction. Empty results use the normal history API convention.
pub(super) fn build(
    topo: &mut Topology,
    op: BooleanOp,
    a: SolidId,
    b: SolidId,
) -> Result<Option<Vec<BooleanRegion>>, OperationsError> {
    let tol = Tolerance::new();
    let Some(pair @ (CapRelation::Separate | CapRelation::AInsideB | CapRelation::BInsideA)) =
        remus_algo::cap_relation(topo, a, b, tol)
    else {
        return Ok(None);
    };
    let left = assembly::face_components(topo, a);
    let right = assembly::face_components(topo, b);
    if left.len() == 1 && right.len() == 1 {
        return Ok(None);
    }
    let cut = op == BooleanOp::Cut && pair == CapRelation::BInsideA;
    let pieces = match (pair, op) {
        (CapRelation::Separate, BooleanOp::Fuse) => left.into_iter().chain(right).collect(),
        (CapRelation::Separate, BooleanOp::Intersect) | (CapRelation::AInsideB, BooleanOp::Cut) => {
            Vec::new()
        }
        (CapRelation::AInsideB, BooleanOp::Fuse)
        | (CapRelation::BInsideA, BooleanOp::Intersect) => right,
        _ => left,
    };
    let mut regions = Vec::with_capacity(pieces.len());
    let mut cuts = 0;
    for faces in pieces {
        let source = shell_solid(topo, faces)?;
        let region = if cut
            && remus_algo::cap_relation(topo, source, b, tol) == Some(CapRelation::BInsideA)
        {
            cuts += 1;
            collar(topo, source, b, tol)?
                .ok_or_else(|| exact_only_refusal("unsupported spherical annulus"))?
        } else {
            copied(copy_solid_with_entity_map(topo, source)?)
        };
        if !crate::validate::validate_solid(topo, region.solid)?.is_valid() {
            return Err(exact_only_refusal("invalid spherical cap region"));
        }
        regions.push(region);
    }
    if cuts != usize::from(cut) {
        return Err(exact_only_refusal("ambiguous nested cap component"));
    }
    Ok(Some(regions))
}

/// Merging disconnected solids preserves every result entity ID.
pub(super) fn join(
    topo: &mut Topology,
    regions: Vec<BooleanRegion>,
) -> Result<(SolidId, EntityEvolution), OperationsError> {
    let mut iter = regions.into_iter();
    let Some(first) = iter.next() else {
        return Err(OperationsError::EmptyResult {
            reason: "no cap regions".into(),
        });
    };
    if iter.len() == 0 {
        return Ok((first.solid, first.evolution));
    }
    let mut solids = vec![first.solid];
    let mut evolution = first.evolution;
    for region in iter {
        solids.push(region.solid);
        evolution.faces.extend(region.evolution.faces);
        evolution.edges.extend(region.evolution.edges);
        evolution.vertices.extend(region.evolution.vertices);
    }
    let result = crate::compound_ops::merge_disjoint_solids(topo, &solids)?;
    if !crate::validate::validate_solid(topo, result)?.is_valid() {
        return Err(exact_only_refusal("invalid joined spherical cap regions"));
    }
    Ok((result, evolution))
}

/// For a certified nested pair, the two complete discs already bound
/// the difference. Use the outer cap axis as the pole of a single
/// spherical annulus. Inside the open hemisphere, the outer rim
/// identifies the patch even if the complete inner disc misses the
/// pole. A rim through the pole still needs the general builder.
pub(super) fn collar(
    topo: &mut Topology,
    outer: SolidId,
    inner: SolidId,
    tol: remus_math::tolerance::Tolerance,
) -> Result<Option<BooleanRegion>, OperationsError> {
    use remus_math::surfaces::SphericalSurface;
    use remus_topology::face::Face;
    use remus_topology::wire::{OrientedEdge, Wire};

    let disc = |s| {
        let mut plane = None;
        let mut ball = None;
        for id in remus_topology::explorer::solid_faces(topo, s).ok()? {
            let face = topo.face(id).ok()?;
            if let FaceSurface::Sphere(surface) = face.surface() {
                ball = Some((surface.center(), surface.radius()));
            } else {
                let edge = topo.wire(face.outer_wire()).ok()?.edges().first()?;
                let EdgeCurve::Circle(c) = topo.edge(edge.edge()).ok()?.curve() else {
                    return None;
                };
                plane = Some((id, -face.effective_plane_normal()?, c.center()));
            }
        }
        Some((plane?, ball?))
    };
    let (Some(((base, axis, p), (center, radius))), Some(((tool, n, q), ball))) =
        (disc(outer), disc(inner))
    else {
        return Ok(None);
    };
    if (center, radius) != ball
        || (p - center).dot(axis) <= tol.linear
        || ((center - q) + axis * radius).dot(n).abs() <= tol.linear
    {
        return Ok(None);
    }

    // Copy both discs with their construction records and oppose each
    // effective traversal on the new wall. The copies keep the original
    // edge and vertex lineage even on rims split by the old sphere seam.
    let discs = shell_solid(topo, vec![base, tool])?;
    let copies = copy_solid_with_entity_map(topo, discs)?;
    let (Some(&base), Some(&cut)) = (
        copies.face_map.get(&base.index()),
        copies.face_map.get(&tool.index()),
    ) else {
        return Err(exact_only_refusal("missing copied cap disc"));
    };
    topo.face_mut(cut)?.compose_orientation(true);
    let mut boundary = |id| -> Result<_, crate::OperationsError> {
        let face = topo.face(id)?;
        let edges = topo.wire(face.outer_wire())?.edges();
        let uses = if face.is_reversed() {
            edges.to_vec()
        } else {
            edges
                .iter()
                .rev()
                .map(|e| OrientedEdge::new(e.edge(), !e.is_forward()))
                .collect()
        };
        Ok(topo.add_wire(Wire::new(uses, true)?))
    };
    let surface = SphericalSurface::with_axis(center, radius, axis)?;
    let wall = Face::new(
        boundary(base)?,
        vec![boundary(cut)?],
        FaceSurface::Sphere(surface),
    );
    let wall = topo.add_face(wall);
    let mut region = copied(copies);
    region.solid = shell_solid(topo, vec![base, cut, wall])?;
    // The new annulus may replace several patches. It has no single
    // originating face. Every edge, by contrast, comes from a disc.
    region.evolution.faces.push((wall.index(), None));
    Ok(Some(region))
}
