//! Moving a cylinder's periodic seam off the path of a planar face move.
//!
//! A periodic cylinder face carries an artificial seam: one ruling edge its
//! loop uses twice, where the angular parameter wraps. A box placed with a
//! corner on a boss's axis meets the boss exactly on that ruling (primitive
//! cylinders put the seam at their `+x` ruling), so the vertex where the
//! box's side face, its top and the boss meet is also an end of the boss's
//! seam. Moving the side face slides that corner round the boss wall, away
//! from the seam, and the one vertex has to become two: the corner and the
//! seam's foot on the rim it now stands on. The topology-preserving planar
//! move ([`remus_offset::move_faces_with_entity_map`]) rightly refuses that.
//!
//! The seam carries no geometry, so [`relocate_torn_seams`] moves it first.
//! On a private copy of the solid every such seam is re-cut at a ruling clear
//! of the move, and the cylinder's reference direction is turned so the
//! parameter wraps there. The ruling is one where each of the face's two
//! boundary chains (the loop with the seam taken out: one round each end of
//! the wall) crosses exactly once, at a vertex that is not on a moved face,
//! with no ruling edge there. Where no angle has a vertex on both chains, the
//! widest clear gap between the chains' vertices is split in the middle: the
//! rim arc each chain crosses there is cut in two, in every face that uses
//! it. Every surface is unchanged, and so is every other edge; only the seam
//! ruling and any split rim arcs are replaced. When no clear ruling exists
//! the seam stays and the move keeps its own verdict.
//!
//! Scope: a seam face with one loop whose edges are rulings (lines along the
//! axis) and rim arcs (circles about the axis), which is every boss or bore
//! wall a prismatic block meets square. Anything else is left alone.

use std::collections::{BTreeMap, BTreeSet};

use remus_math::compact_sort::CompactSort;
use std::f64::consts::TAU;

use remus_math::curves::Circle3D;
use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

use crate::OperationsError;
use crate::copy::CopiedSolidEntities;

/// Rim arcs a seam move split: each arc and its two pieces, in its own
/// direction.
pub type SplitArcs = Vec<(EdgeId, [EdgeId; 2])>;

/// A copy with its torn seams moved clear, and every rim arc the moves split
/// on the copy: the arc and its two pieces, in its own direction.
pub struct Relocated {
    pub copy: CopiedSolidEntities,
    pub splits: SplitArcs,
}

/// A seam to move: the cylinder face and its seam edge.
struct TornSeam {
    face: FaceId,
    seam: EdgeId,
}

/// A copy of `solid` with every cylinder seam that a move of `faces` would
/// tear re-cut at a clear ruling, or `None` when no seam is torn or a torn
/// seam has no clear ruling to move to. A rim arc cut to make room for the
/// seam is reported with its pieces, so a caller's edge history can carry it
/// to both.
///
/// A seam is torn when one of its ends is a vertex of a moved face, its
/// cylinder is not moved, and the move is not along the cylinder's axis (an
/// axial move slides the corner along the seam itself).
///
/// # Errors
///
/// Topology read errors and copy failures.
pub fn relocate_torn_seams(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
) -> Result<Option<Relocated>, OperationsError> {
    let Some(direction) = common_normal(topo, faces)? else {
        return Ok(None);
    };
    let torn = torn_seams(topo, solid, faces, direction)?;
    if torn.is_empty() {
        return Ok(None);
    }
    let moved_vertices: BTreeSet<VertexId> = moved_vertices(topo, faces)?;
    let copy = crate::copy::copy_solid_with_entity_map(topo, solid)?;
    let moved_on_copy: BTreeSet<VertexId> = moved_vertices
        .iter()
        .filter_map(|vertex| copy.vertex_map.get(&vertex.index()).copied())
        .collect();
    let mut splits = Vec::new();
    for seam in torn {
        let (Some(&face), Some(&edge)) = (
            copy.face_map.get(&seam.face.index()),
            copy.edge_map.get(&seam.seam.index()),
        ) else {
            return Ok(None);
        };
        if !relocate_seam(topo, copy.solid, face, edge, &moved_on_copy, &mut splits)? {
            return Ok(None);
        }
    }
    Ok(Some(Relocated { copy, splits }))
}

/// Re-cut, in place, the seam of the cylinder face of `solid` whose seam
/// ruling ends at `vertex`, at a clear ruling (as [`relocate_torn_seams`]
/// does, with `moved` the vertices of the moved faces), so that `vertex`
/// no longer ends a seam. Returns every rim arc cut to make room, with its
/// pieces, or `None` (nothing changed) when no seam ends at `vertex` or it
/// has no clear ruling to move to.
///
/// A planar move that slides a corner along a boss rim past the foot of the
/// boss's seam needs this: the seam carries no geometry, but its foot is a
/// vertex the corner cannot pass.
///
/// # Errors
///
/// Topology read errors.
pub fn relocate_seam_at(
    topo: &mut Topology,
    solid: SolidId,
    vertex: VertexId,
    moved: &BTreeSet<VertexId>,
) -> Result<Option<SplitArcs>, OperationsError> {
    let mut found = None;
    for face in remus_topology::explorer::solid_faces(topo, solid)? {
        if !matches!(topo.face(face)?.surface(), FaceSurface::Cylinder(_)) {
            continue;
        }
        let mut uses: BTreeMap<EdgeId, usize> = BTreeMap::new();
        for oe in topo.face_oriented_edges(face)? {
            *uses.entry(oe.edge()).or_default() += 1;
        }
        for (edge, count) in uses {
            let data = topo.edge(edge)?;
            if count == 2
                && matches!(data.curve(), EdgeCurve::Line)
                && (data.start() == vertex || data.end() == vertex)
            {
                if found.is_some() {
                    return Ok(None);
                }
                found = Some((face, edge));
            }
        }
    }
    let Some((face, seam)) = found else {
        return Ok(None);
    };
    let mut splits = Vec::new();
    if relocate_seam(topo, solid, face, seam, moved, &mut splits)? {
        Ok(Some(splits))
    } else {
        Ok(None)
    }
}

/// The common outward normal of a planar selection, or `None`.
fn common_normal(topo: &Topology, faces: &[FaceId]) -> Result<Option<Vec3>, OperationsError> {
    let mut normal: Option<Vec3> = None;
    for &face in faces {
        let Some(own) = topo.face(face)?.effective_plane_normal() else {
            return Ok(None);
        };
        if normal.is_some_and(|first| first.dot(own) < 1.0 - Tolerance::new().angular) {
            return Ok(None);
        }
        normal.get_or_insert(own);
    }
    Ok(normal)
}

fn moved_vertices(
    topo: &Topology,
    faces: &[FaceId],
) -> Result<BTreeSet<VertexId>, OperationsError> {
    let mut vertices = BTreeSet::new();
    for &face in faces {
        for oe in topo.face_oriented_edges(face)? {
            let edge = topo.edge(oe.edge())?;
            vertices.insert(edge.start());
            vertices.insert(edge.end());
        }
    }
    Ok(vertices)
}

/// Seams of unmoved, non-axial cylinder faces that end on a moved vertex.
fn torn_seams(
    topo: &Topology,
    solid: SolidId,
    faces: &[FaceId],
    direction: Vec3,
) -> Result<Vec<TornSeam>, OperationsError> {
    let selected: BTreeSet<FaceId> = faces.iter().copied().collect();
    let moved = moved_vertices(topo, faces)?;
    let mut torn = Vec::new();
    for face in remus_topology::explorer::solid_faces(topo, solid)? {
        if selected.contains(&face) {
            continue;
        }
        let FaceSurface::Cylinder(cylinder) = topo.face(face)?.surface() else {
            continue;
        };
        if cylinder.axis().dot(direction).abs() >= 1.0 - Tolerance::new().angular {
            continue;
        }
        let mut uses: BTreeMap<EdgeId, usize> = BTreeMap::new();
        for oe in topo.face_oriented_edges(face)? {
            *uses.entry(oe.edge()).or_default() += 1;
        }
        for (edge, count) in uses {
            if count != 2 {
                continue;
            }
            let data = topo.edge(edge)?;
            if matches!(data.curve(), EdgeCurve::Line)
                && (moved.contains(&data.start()) || moved.contains(&data.end()))
            {
                torn.push(TornSeam { face, seam: edge });
            }
        }
    }
    Ok(torn)
}

/// One boundary chain of a seam face, read angularly about the axis.
struct Chain {
    edges: Vec<OrientedEdge>,
    /// `(vertex, angle)` of each edge's start, in chain order.
    starts: Vec<(VertexId, f64)>,
    /// Each rim arc with its open span `(from, sweep)`, counter-clockwise
    /// about the cylinder axis.
    arcs: Vec<(EdgeId, f64, f64)>,
}

impl Chain {
    fn arcs_through(&self, angle: f64, angular: f64) -> Vec<EdgeId> {
        self.arcs
            .iter()
            .filter(|&&(_, from, sweep)| {
                let along = (angle - from).rem_euclid(TAU);
                along > angular && along < sweep - angular
            })
            .map(|&(edge, _, _)| edge)
            .collect()
    }
}

/// The seam face's loop split into its two boundary chains, read angularly.
struct SeamLoop {
    cylinder: CylindricalSurface,
    /// Chain A runs from the seam's end round the wall back to it, chain B
    /// from its start.
    a: Chain,
    b: Chain,
    old_angle: f64,
    angular: f64,
}

fn seam_loop(
    topo: &Topology,
    face: FaceId,
    seam: EdgeId,
) -> Result<Option<SeamLoop>, OperationsError> {
    let data = topo.face(face)?;
    let FaceSurface::Cylinder(cylinder) = data.surface().clone() else {
        return Ok(None);
    };
    if !data.inner_wires().is_empty() {
        return Ok(None);
    }
    let edges: Vec<OrientedEdge> = topo.wire(data.outer_wire())?.edges().to_vec();
    let at: Vec<usize> = edges
        .iter()
        .enumerate()
        .filter_map(|(index, oe)| (oe.edge() == seam).then_some(index))
        .collect();
    let [first, second] = at.as_slice() else {
        return Ok(None);
    };
    let (first, second) = (*first, *second);
    // The loop is `seam, A…, seam⁻¹, B…`.
    let rotated: Vec<OrientedEdge> = edges[first..]
        .iter()
        .chain(&edges[..first])
        .copied()
        .collect();
    let split = second - first;
    let a_edges = rotated[1..split].to_vec();
    let b_edges = rotated[split + 1..].to_vec();
    if a_edges.is_empty() || b_edges.is_empty() {
        return Ok(None);
    }
    let angular = (Tolerance::new().linear / cylinder.radius()).max(1e-12) * 10.0;
    let (Some(a), Some(b)) = (
        chain(topo, &cylinder, a_edges, angular)?,
        chain(topo, &cylinder, b_edges, angular)?,
    ) else {
        return Ok(None);
    };
    let old_angle = cylinder
        .project_point(topo.vertex(topo.edge(seam)?.start())?.point())
        .0;
    Ok(Some(SeamLoop {
        cylinder,
        a,
        b,
        old_angle,
        angular,
    }))
}

/// Where one boundary chain crosses a candidate ruling.
#[derive(Clone, Copy)]
enum Crossing {
    /// At an existing vertex: the chain's only vertex there, or one end of
    /// the chain's ruling edge there.
    Vertex(VertexId, f64),
    /// Through the interior of a rim arc, which must be split there.
    Arc(EdgeId, f64),
}

impl Crossing {
    const fn height(self) -> f64 {
        match self {
            Self::Vertex(_, height) | Self::Arc(_, height) => height,
        }
    }

    const fn splits(self) -> usize {
        match self {
            Self::Vertex(..) => 0,
            Self::Arc(..) => 1,
        }
    }
}

/// Every way `chain` may cross the ruling at `angle`: its only vertex there,
/// either end of its only edge there when that edge is a ruling, or the one
/// rim arc running through it. Empty when it crosses there any other way.
fn crossings(
    topo: &Topology,
    cylinder: &CylindricalSurface,
    chain: &Chain,
    angle: f64,
    angular: f64,
) -> Result<Vec<Crossing>, OperationsError> {
    let height = |vertex: VertexId| -> Result<f64, OperationsError> {
        Ok(cylinder.project_point(topo.vertex(vertex)?.point()).1)
    };
    let at: Vec<usize> = chain
        .starts
        .iter()
        .enumerate()
        .filter_map(|(index, &(_, other))| (angle_gap(angle, other) <= angular).then_some(index))
        .collect();
    let through = chain.arcs_through(angle, angular);
    Ok(match (at.as_slice(), through.as_slice()) {
        ([index], []) => {
            let vertex = chain.starts[*index].0;
            vec![Crossing::Vertex(vertex, height(vertex)?)]
        }
        // Two vertices there are the ends of one ruling edge of the chain
        // only when one follows the other along it.
        ([first, second], []) => {
            let ruling = if (first + 1) % chain.starts.len() == *second {
                *first
            } else if (second + 1) % chain.starts.len() == *first {
                *second
            } else {
                return Ok(Vec::new());
            };
            if !matches!(
                topo.edge(chain.edges[ruling].edge())?.curve(),
                EdgeCurve::Line
            ) {
                return Ok(Vec::new());
            }
            let mut ends = Vec::with_capacity(2);
            for index in [*first, *second] {
                let vertex = chain.starts[index].0;
                ends.push(Crossing::Vertex(vertex, height(vertex)?));
            }
            ends
        }
        ([], [arc]) => vec![Crossing::Arc(*arc, arc_height(topo, cylinder, *arc)?)],
        _ => Vec::new(),
    })
}

/// Re-cut the seam `seam` of cylinder face `face` at a clear ruling,
/// splitting a rim arc where a chain crosses one there. `false` (with
/// nothing changed) when there is none.
///
/// The ruling is the one needing the fewest splits, then farthest from the
/// old seam: a split rim may be an edge a later stage rounds again, and the
/// rounding reads two arcs meeting at the seam's foot as a corner. Where a
/// chain crosses along one of its own ruling edges (a block wall's seam with
/// the boss), the new seam starts from that edge's end facing the other
/// chain, as a primitive's seam starts from the top of its block seam.
fn relocate_seam(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    seam: EdgeId,
    moved: &BTreeSet<VertexId>,
    splits: &mut SplitArcs,
) -> Result<bool, OperationsError> {
    let Some(read) = seam_loop(topo, face, seam)? else {
        return Ok(false);
    };
    // Candidate angles: every vertex angle and the middle of every gap.
    let mut angles: Vec<f64> = read
        .a
        .starts
        .iter()
        .chain(&read.b.starts)
        .map(|&(_, angle)| angle)
        .chain(std::iter::once(read.old_angle))
        .collect();
    angles.compact_sort_by(f64::total_cmp);
    angles.dedup_by(|a, b| (*a - *b).abs() <= read.angular);
    let mut candidates = angles.clone();
    for (index, &from) in angles.iter().enumerate() {
        let to = angles[(index + 1) % angles.len()];
        let gap = (to - from).rem_euclid(TAU);
        let gap = if gap <= read.angular { TAU } else { gap };
        candidates.push((from + gap / 2.0).rem_euclid(TAU));
    }

    let usable = |crossing: &&Crossing| match crossing {
        Crossing::Vertex(vertex, _) => !moved.contains(vertex),
        Crossing::Arc(..) => true,
    };
    // Fewest splits, then most clearance; ties keep the first candidate, so
    // the choice is deterministic.
    let mut best: Option<(usize, f64, f64, Crossing, Crossing)> = None;
    for angle in candidates {
        let clearance = angle_gap(angle, read.old_angle);
        if clearance <= read.angular {
            continue;
        }
        let a_options = crossings(topo, &read.cylinder, &read.a, angle, read.angular)?;
        let b_options = crossings(topo, &read.cylinder, &read.b, angle, read.angular)?;
        // The facing ends: the pair nearest each other along the axis.
        let mut pair: Option<(f64, Crossing, Crossing)> = None;
        for a in a_options.iter().filter(usable) {
            for b in b_options.iter().filter(usable) {
                let span = (a.height() - b.height()).abs();
                if span > Tolerance::new().linear && pair.is_none_or(|(other, _, _)| span < other) {
                    pair = Some((span, *a, *b));
                }
            }
        }
        let Some((_, a, b)) = pair else {
            continue;
        };
        let cost = a.splits() + b.splits();
        let better = best.is_none_or(|(other_cost, other_clearance, _, _, _)| {
            cost < other_cost || (cost == other_cost && clearance > other_clearance + read.angular)
        });
        if better {
            best = Some((cost, clearance, angle, a, b));
        }
    }
    let Some((_, _, angle, a, b)) = best else {
        return Ok(false);
    };
    cut_seam_at(
        topo,
        solid,
        face,
        seam,
        &read.cylinder,
        angle,
        [a, b],
        splits,
    )
}

/// Re-cut, in place, the seam of cylinder face `face` of `solid` at the
/// ruling through the projection of `toward` on its cylinder, splitting the
/// rim arc each boundary chain crosses there. Returns whether the seam moved:
/// `false` when the face has no single seam ruling, its loop is not one
/// [`relocate_torn_seams`] reads, the seam already lies on that ruling, or a
/// chain crosses the ruling other than once (nothing changed), or a later
/// step declines after a rim arc was split (the split stays).
///
/// The seam carries no geometry, so every face's point set is unchanged
/// either way; only where the parameter wraps (and so where a mesher puts a
/// ruling of samples) moves. The boolean mesh fallback runs this on a
/// private copy of an operand.
///
/// # Errors
///
/// Topology read errors.
pub fn relocate_seam_toward(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    toward: Point3,
) -> Result<bool, OperationsError> {
    let mut seams = Vec::new();
    let mut uses: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for oe in topo.face_oriented_edges(face)? {
        *uses.entry(oe.edge()).or_default() += 1;
    }
    for (edge, count) in uses {
        if count == 2 && matches!(topo.edge(edge)?.curve(), EdgeCurve::Line) {
            seams.push(edge);
        }
    }
    let [seam] = seams.as_slice() else {
        return Ok(false);
    };
    let seam = *seam;
    let Some(read) = seam_loop(topo, face, seam)? else {
        return Ok(false);
    };
    let angle = read.cylinder.project_point(toward).0;
    if angle_gap(angle, read.old_angle) <= read.angular {
        return Ok(false);
    }
    let a_options = crossings(topo, &read.cylinder, &read.a, angle, read.angular)?;
    let b_options = crossings(topo, &read.cylinder, &read.b, angle, read.angular)?;
    // The facing ends: the pair nearest each other along the axis.
    let mut pair: Option<(f64, Crossing, Crossing)> = None;
    for a in &a_options {
        for b in &b_options {
            let span = (a.height() - b.height()).abs();
            if span > Tolerance::new().linear && pair.is_none_or(|(other, _, _)| span < other) {
                pair = Some((span, *a, *b));
            }
        }
    }
    let Some((_, a, b)) = pair else {
        return Ok(false);
    };
    let mut splits = Vec::new();
    cut_seam_at(
        topo,
        solid,
        face,
        seam,
        &read.cylinder,
        angle,
        [a, b],
        &mut splits,
    )
}

/// Make the crossings `[a, b]` of the ruling at `angle` vertices (splitting
/// a rim arc where one runs through it) and re-cut the seam of `face`
/// between them. `false` when a split or the re-read declines.
#[allow(clippy::too_many_arguments)]
fn cut_seam_at(
    topo: &mut Topology,
    solid: SolidId,
    face: FaceId,
    seam: EdgeId,
    cylinder: &CylindricalSurface,
    angle: f64,
    [a, b]: [Crossing; 2],
    splits: &mut SplitArcs,
) -> Result<bool, OperationsError> {
    let mut ends = Vec::with_capacity(2);
    for crossing in [a, b] {
        ends.push(match crossing {
            Crossing::Vertex(vertex, _) => vertex,
            Crossing::Arc(arc, height) => {
                let point = cylinder.evaluate(angle, height);
                let Some((pieces, cut)) = split_arc(topo, solid, arc, point)? else {
                    return Ok(false);
                };
                splits.push((arc, pieces));
                cut
            }
        });
    }
    let Some(read) = seam_loop(topo, face, seam)? else {
        return Ok(false);
    };
    let index_of = |chain: &Chain, vertex: VertexId| {
        chain.starts.iter().position(|&(other, _)| other == vertex)
    };
    let (Some(a_index), Some(b_index)) = (index_of(&read.a, ends[0]), index_of(&read.b, ends[1]))
    else {
        return Ok(false);
    };
    recut(topo, face, &read, a_index, b_index)?;
    Ok(true)
}

/// Replace the face's loop with one whose seam runs from chain B's vertex
/// `b_index` to chain A's vertex `a_index`, and turn the frame to wrap there.
fn recut(
    topo: &mut Topology,
    face: FaceId,
    read: &SeamLoop,
    a_index: usize,
    b_index: usize,
) -> Result<(), OperationsError> {
    let a_vertex = read.a.starts[a_index].0;
    let b_vertex = read.b.starts[b_index].0;
    // The new seam runs like the old one's first use: from chain B to A.
    let new_seam = topo.add_edge(Edge::new(b_vertex, a_vertex, EdgeCurve::Line));
    let mut loop_edges = Vec::with_capacity(read.a.edges.len() + read.b.edges.len() + 2);
    loop_edges.push(OrientedEdge::new(new_seam, true));
    loop_edges.extend(
        read.a.edges[a_index..]
            .iter()
            .chain(&read.a.edges[..a_index])
            .copied(),
    );
    loop_edges.push(OrientedEdge::new(new_seam, false));
    loop_edges.extend(
        read.b.edges[b_index..]
            .iter()
            .chain(&read.b.edges[..b_index])
            .copied(),
    );
    let wire = topo.add_wire(Wire::new(loop_edges, true)?);

    let cylinder = &read.cylinder;
    let foot = topo.vertex(a_vertex)?.point();
    let offset = foot - cylinder.origin();
    let radial = offset - cylinder.axis() * offset.dot(cylinder.axis());
    let reframed = CylindricalSurface::with_ref_dir(
        cylinder.origin(),
        cylinder.axis(),
        cylinder.radius(),
        radial,
    )
    .map_err(OperationsError::Math)?;
    // Parameters on the face shift with the frame: its pcurves go stale.
    let stale: Vec<(EdgeId, bool)> = topo
        .pcurves_for_face(face)
        .into_iter()
        .map(|(edge, forward, _)| (edge, forward))
        .collect();
    for (edge, forward) in stale {
        topo.remove_pcurve_oriented(edge, face, forward)?;
    }
    topo.face_mut(face)?
        .set_surface(FaceSurface::Cylinder(reframed));
    topo.set_face_boundary_wires(face, wire, Vec::new())?;
    Ok(())
}

/// The axial height of rim arc `edge` on `cylinder`.
fn arc_height(
    topo: &Topology,
    cylinder: &CylindricalSurface,
    edge: EdgeId,
) -> Result<f64, OperationsError> {
    Ok(cylinder
        .project_point(topo.vertex(topo.edge(edge)?.start())?.point())
        .1)
}

/// Cut circle edge `edge` at `point` in every face of `solid` that uses it,
/// each piece keeping the edge's carrier and direction: the pieces in the
/// edge's own order and the cut vertex, or `None` (nothing changed) when
/// `point` is not strictly inside the edge's domain.
fn split_arc(
    topo: &mut Topology,
    solid: SolidId,
    edge: EdgeId,
    point: Point3,
) -> Result<Option<([EdgeId; 2], VertexId)>, OperationsError> {
    let data = topo.edge(edge)?.clone();
    let EdgeCurve::Circle(circle) = data.curve().clone() else {
        return Ok(None);
    };
    let (t0, t1) = crate::authoritative_edge_domain(&data, "seam relocation")?;
    let (low, high) = if t0 <= t1 { (t0, t1) } else { (t1, t0) };
    let at = low + (circle.project(point) - low).rem_euclid(TAU);
    let margin = Tolerance::new().angular;
    if at <= low + margin || at >= high - margin {
        return Ok(None);
    }
    let cut = topo.add_vertex(Vertex::new(circle.evaluate(at), Tolerance::new().linear));
    let piece = |from: VertexId, to: VertexId, range: (f64, f64), circle: &Circle3D| {
        let mut piece = Edge::new(from, to, EdgeCurve::Circle(circle.clone()));
        piece.set_trim(Some(range));
        piece
    };
    let first = topo.add_edge(piece(data.start(), cut, (t0, at), &circle));
    let second = topo.add_edge(piece(cut, data.end(), (at, t1), &circle));

    for face in remus_topology::explorer::solid_faces(topo, solid)? {
        let face_data = topo.face(face)?.clone();
        let wires: Vec<_> = std::iter::once(face_data.outer_wire())
            .chain(face_data.inner_wires().iter().copied())
            .collect();
        if !wires.iter().try_fold(false, |found, &wire| {
            Ok::<_, OperationsError>(
                found || topo.wire(wire)?.edges().iter().any(|oe| oe.edge() == edge),
            )
        })? {
            continue;
        }
        let mut rebuilt = Vec::with_capacity(wires.len());
        for wire in wires {
            let old = topo.wire(wire)?.edges().to_vec();
            if !old.iter().any(|oe| oe.edge() == edge) {
                rebuilt.push(wire);
                continue;
            }
            let mut edges = Vec::with_capacity(old.len() + 1);
            for oe in old {
                if oe.edge() != edge {
                    edges.push(oe);
                } else if oe.is_forward() {
                    edges.push(OrientedEdge::new(first, true));
                    edges.push(OrientedEdge::new(second, true));
                } else {
                    edges.push(OrientedEdge::new(second, false));
                    edges.push(OrientedEdge::new(first, false));
                }
            }
            rebuilt.push(topo.add_wire(Wire::new(edges, true)?));
        }
        for forward in [true, false] {
            if topo.pcurve_oriented(edge, face, forward).is_some() {
                topo.remove_pcurve_oriented(edge, face, forward)?;
            }
        }
        topo.set_face_boundary_wires(face, rebuilt[0], rebuilt[1..].to_vec())?;
    }
    Ok(Some(([first, second], cut)))
}

/// The angular reading of one boundary chain, or `None` when it holds an
/// edge that is neither a ruling nor a rim arc.
fn chain(
    topo: &Topology,
    cylinder: &CylindricalSurface,
    edges: Vec<OrientedEdge>,
    angular: f64,
) -> Result<Option<Chain>, OperationsError> {
    let axis = cylinder.axis();
    let mut starts = Vec::with_capacity(edges.len());
    let mut arcs = Vec::new();
    for oe in &edges {
        let data = topo.edge(oe.edge())?;
        let (start, end) = if oe.is_forward() {
            (data.start(), data.end())
        } else {
            (data.end(), data.start())
        };
        let from = cylinder.project_point(topo.vertex(start)?.point()).0;
        let to = cylinder.project_point(topo.vertex(end)?.point()).0;
        starts.push((start, from));
        match data.curve() {
            EdgeCurve::Line => {
                if angle_gap(from, to) > angular {
                    return Ok(None);
                }
            }
            EdgeCurve::Circle(circle) => {
                let turn = circle.normal().dot(axis);
                if turn.abs() < 1.0 - Tolerance::new().angular {
                    return Ok(None);
                }
                // The arc covers its domain; read it counter-clockwise about
                // the cylinder axis from whichever end the axis sees first.
                let (t0, t1) = crate::authoritative_edge_domain(data, "seam relocation")?;
                let (low, high) = if t0 <= t1 { (t0, t1) } else { (t1, t0) };
                let sweep = high - low;
                let first = if turn > 0.0 { low } else { high };
                let begin = cylinder.project_point(circle.evaluate(first)).0;
                arcs.push((oe.edge(), begin, sweep.min(TAU)));
            }
            // A seam face's chains read only rulings and rim arcs; any other
            // boundary curve declines the relocation, a future variant too.
            EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return Ok(None),
        }
    }
    Ok(Some(Chain {
        edges,
        starts,
        arcs,
    }))
}

/// Unsigned angular distance on the circle.
fn angle_gap(a: f64, b: f64) -> f64 {
    let gap = (a - b).rem_euclid(TAU);
    gap.min(TAU - gap)
}
