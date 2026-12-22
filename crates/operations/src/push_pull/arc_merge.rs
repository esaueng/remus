//! Rim arcs split by a vertex that carries no geometry, joined so a planar
//! face move can slide a corner past it.
//!
//! A fused block and boss often leave the boss's rim on the block top as
//! several arcs of one circle, cut at vertices that meet nothing else: two
//! arcs, one carrier, the same two faces either side. Moving a block side
//! slides the corner where the side meets the rim along that circle. Once it
//! passes such a vertex, the arc between the corner and the vertex has no
//! length left, and the topology-preserving move
//! ([`remus_offset::move_faces_with_entity_map`]) refuses `unproven`
//! ("rebuilt analytic edge lost its source trim branch"), although the body
//! without the vertex moves exactly.
//!
//! [`merge_at`] joins the two arcs at such a vertex into one edge. The arcs
//! must follow each other along one circle (one ends at the vertex where the
//! other starts, at the same parameter up to one turn and a few roundings),
//! span less than a turn together, and bound the same two faces, one after
//! the other in each face's wire. The joined edge is the first arc's circle
//! over the union of the two trims: the second arc's points move onto it by
//! at most a bound read from the two circles' own centres, radii and frames,
//! which must lie within both edges' tolerances, and the joined edge must
//! still meet both far vertices within its tolerance. So the body is
//! unchanged within its stated tolerances and only the vertex goes. Anything
//! else is left alone. Every join and rebuild runs in a private arena; only
//! an accepted build is copied into the caller's.

use crate::boundary_evolution::CollectEntityMap;
use remus_math::compact_sort::CompactSort;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::TAU;

use remus_math::curves::Circle3D;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;
use remus_topology::wire::{OrientedEdge, Wire, WireId};

use super::through_copy;
use crate::OperationsError;
use crate::copy::CopiedSolidEntities;

/// Two parameters name one point of a circle when they differ by at most
/// this many roundings of the larger (after a whole number of turns).
const PARAMETER_ULPS: f64 = 16.0;

/// Relative roundings [`outward`] covers: well past the handful a norm of a
/// difference and a sum of three nonnegative terms can lose.
const OUTWARD_ULPS: f64 = 32.0;

/// An absolute pad above anything underflow can lose from a norm: a squared
/// component is lost or coarsened only below `2⁻¹⁰²²`, so a norm loses less
/// than `2⁻⁵⁰⁰ ≈ 3e-151` to it. Far below every tolerance an edge carries.
const UNDERFLOW_PAD: f64 = 1e-150;

/// Ulps of `|v − p|` by which a line join pads the shared vertex's distance
/// from the chord: each component of `(v − p) × (q − p)` is a difference of
/// two rounded products, wrong by a few ulps of `|v − p||q − p|` however
/// small the difference, and the vertex differences add one rounding each.
const CROSS_ULPS: f64 = 8.0;

/// The refusal of a rebuilt rim arc whose end slid past its other end.
const LOST_TRIM_BRANCH: &str = "rebuilt analytic edge lost its source trim branch";

/// Joins (and seam re-cuts) at most this many times before giving up.
const MAX_JOINS: usize = 16;

/// The source edge a rebuild refused with [`LOST_TRIM_BRANCH`], or `None`
/// for any other refusal.
pub(super) fn lost_trim_edge(error: &remus_offset::OffsetError) -> Option<EdgeId> {
    match error {
        remus_offset::OffsetError::TopologyChange {
            edge: Some(edge),
            reason,
            ..
        } if reason == LOST_TRIM_BRANCH => Some(*edge),
        _ => None,
    }
}

/// [`lost_trim_edge`] of an operations-level refusal.
pub(super) fn lost_trim_edge_of(error: &OperationsError) -> Option<EdgeId> {
    match error {
        OperationsError::Offset(error) => lost_trim_edge(error),
        _ => None,
    }
}

/// Source edges that have no one-to-one image in a rebuild on a copy, each
/// with an edge of the result it went into: an arc joined with another maps
/// to the joined edge's image, a rim arc a seam re-cut split maps to both
/// pieces' images.
pub(super) type CarriedEdges = Vec<(usize, EdgeId)>;

/// Run `rebuild` (a topology-preserving move or wall replacement of
/// `faces`) on a copy of `solid` in a private arena, where the rim arc it
/// could not rebuild, `refused` (a source edge, which it refused with
/// [`LOST_TRIM_BRANCH`]), is first joined with the arc beyond its far end
/// ([`merge_at`]). When that end is the foot of a cylinder's seam, the seam
/// is first re-cut at a clear ruling
/// ([`crate::seam_relocation::relocate_seam_at`]), so the arcs either side
/// of the foot meet at a vertex that carries nothing else. The rebuild runs
/// again after each join, on the arc it names next, and the first build is
/// copied into `topo`, with its maps read from `solid` and the source edges
/// without a one-to-one image in [`CarriedEdges`].
///
/// Joining two arcs of one circle and re-cutting a seam leave every surface
/// and every point of the body where it was, so the rebuild on the copy
/// moves the same body under its own certificates. `None` when an arc's end
/// cannot be joined, the rebuild refuses anything else, or [`MAX_JOINS`]
/// are spent: the caller keeps its refusal. Every join and trial rebuild
/// runs in the private arena, so `topo` is then exactly as the caller left
/// it, its handle slots included.
pub(super) fn rebuild_with_merged_arcs(
    topo: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
    refused: EdgeId,
    rebuild: impl Fn(
        &mut Topology,
        SolidId,
        &[FaceId],
    ) -> Result<remus_offset::MoveFacesEntityResult, OperationsError>,
) -> Option<(remus_offset::MoveFacesEntityResult, CarriedEdges)> {
    #[cfg(test)]
    if tests::skip_join() {
        return None;
    }
    let mut work = Topology::new();
    let (copy, rebuilt, carried) =
        rebuild_privately(topo, &mut work, solid, faces, refused, rebuild)
            .ok()
            .flatten()?;
    // Only an accepted build reaches the caller's arena.
    let output = remus_topology::transaction::run_transacted(topo, |topo| {
        crate::copy::copy_solid_between_with_entity_map(&work, topo, rebuilt.solid)
    })
    .ok()?;
    let mut edges = Vec::new();
    for (copied, sources) in &carried {
        let result = rebuilt
            .edge_map
            .get(copied)
            .and_then(|piece| output.edge_map.get(&piece.index()))?;
        edges.extend(sources.iter().map(|&source| (source, *result)));
    }
    edges.compact_sort_unstable_by_key(|&(source, piece)| (source, piece.index()));
    // Source to copy, copy to rebuilt, rebuilt to output.
    let result = remus_offset::MoveFacesEntityResult {
        solid: output.solid,
        face_map: through_copy(
            &through_copy(&copy.face_map, &rebuilt.face_map, |face| face.index()),
            &output.face_map,
            |face| face.index(),
        ),
        edge_map: through_copy(
            &through_copy(&copy.edge_map, &rebuilt.edge_map, |edge| edge.index()),
            &output.edge_map,
            |edge| edge.index(),
        ),
        vertex_map: through_copy(
            &through_copy(&copy.vertex_map, &rebuilt.vertex_map, |vertex| {
                vertex.index()
            }),
            &output.vertex_map,
            |vertex| vertex.index(),
        ),
    };
    Some((result, edges))
}

/// The private copy of `solid` in `work`, the first rebuild there that
/// builds, and the copy edges it carries for source edges other than their
/// own copy's (by copy edge index), or `None`.
#[allow(clippy::type_complexity)]
fn rebuild_privately(
    topo: &Topology,
    work: &mut Topology,
    solid: SolidId,
    faces: &[FaceId],
    refused: EdgeId,
    rebuild: impl Fn(
        &mut Topology,
        SolidId,
        &[FaceId],
    ) -> Result<remus_offset::MoveFacesEntityResult, OperationsError>,
) -> Result<
    Option<(
        CopiedSolidEntities,
        remus_offset::MoveFacesEntityResult,
        BTreeMap<usize, Vec<usize>>,
    )>,
    OperationsError,
> {
    let copy = crate::copy::copy_solid_between_with_entity_map(topo, work, solid)?;
    let on_copy: Vec<FaceId> = faces
        .iter()
        .filter_map(|face| copy.face_map.get(&face.index()).copied())
        .collect();
    if on_copy.len() != faces.len() {
        return Ok(None);
    }
    let mut moving = BTreeSet::new();
    for &face in &on_copy {
        for oriented in work.face_oriented_edges(face)? {
            let edge = work.edge(oriented.edge())?;
            moving.insert(edge.start());
            moving.insert(edge.end());
        }
    }
    let source_of: BTreeMap<usize, usize> = copy
        .edge_map
        .iter()
        .map(|(&source, copied)| (copied.index(), source))
        .collect_entity_map();
    // Copy edges that carry source edges other than their own copy's.
    let mut carried: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let Some(&first) = copy.edge_map.get(&refused.index()) else {
        return Ok(None);
    };
    let mut failing = first;
    for _ in 0..MAX_JOINS {
        let edge = work.edge(failing)?;
        let Some(joined) = join_past(
            work,
            copy.solid,
            [edge.start(), edge.end()],
            &moving,
            &mut carried,
            &source_of,
        )?
        else {
            return Ok(None);
        };
        let mut sources = Vec::new();
        for piece in joined.sources {
            sources.extend(carried_sources(&mut carried, &source_of, piece));
        }
        sources.compact_sort_unstable();
        sources.dedup();
        carried.insert(joined.edge.index(), sources);
        match rebuild(work, copy.solid, &on_copy) {
            Ok(rebuilt) => return Ok(Some((copy, rebuilt, carried))),
            Err(error) => match lost_trim_edge_of(&error) {
                Some(next) => failing = next,
                None => return Ok(None),
            },
        }
    }
    Ok(None)
}

/// Join the arc ending at one of `ends` that does not move with the arc
/// beyond it, re-cutting a seam whose foot is there first.
fn join_past(
    topo: &mut Topology,
    solid: SolidId,
    ends: [VertexId; 2],
    moving: &BTreeSet<VertexId>,
    carried: &mut BTreeMap<usize, Vec<usize>>,
    source_of: &BTreeMap<usize, usize>,
) -> Result<Option<Merged>, OperationsError> {
    for vertex in ends {
        if let Some(joined) = merge_at(topo, solid, vertex)? {
            return Ok(Some(joined));
        }
        if moving.contains(&vertex) {
            continue;
        }
        let Some(splits) = crate::seam_relocation::relocate_seam_at(topo, solid, vertex, moving)?
        else {
            continue;
        };
        for (arc, pieces) in splits {
            let sources = carried_sources(carried, source_of, arc);
            for piece in pieces {
                carried.insert(piece.index(), sources.clone());
            }
        }
        if let Some(joined) = merge_at(topo, solid, vertex)? {
            return Ok(Some(joined));
        }
    }
    Ok(None)
}

/// The source edges copy edge `edge` carries: those recorded for it in
/// `carried` (a joined or split edge, taken out), else its own source.
fn carried_sources(
    carried: &mut BTreeMap<usize, Vec<usize>>,
    source_of: &BTreeMap<usize, usize>,
    edge: EdgeId,
) -> Vec<usize> {
    carried.remove(&edge.index()).unwrap_or_else(|| {
        source_of
            .get(&edge.index())
            .map_or_else(Vec::new, |&source| vec![source])
    })
}

/// The joined arc and the two it replaces, in order along the circle.
#[derive(Debug, Clone, Copy)]
pub(super) struct Merged {
    pub edge: EdgeId,
    pub sources: [EdgeId; 2],
}

/// Join the two arcs of `solid` that meet at `vertex` into one edge, when
/// they are provably one arc cut by a vertex that carries nothing else (see
/// the module docs). `Ok(None)` leaves the topology untouched.
///
/// # Errors
///
/// Topology read and wire replacement errors.
pub(super) fn merge_at(
    topo: &mut Topology,
    solid: SolidId,
    vertex: VertexId,
) -> Result<Option<Merged>, OperationsError> {
    merge_where(topo, solid, vertex, false)
}

/// Join the two straight edges of `solid` that meet at `vertex` into one
/// segment, when they are provably two pieces of it cut by a vertex that
/// carries nothing else ([`joined_line`]); two arcs there are left alone,
/// as is every other layout. `Ok(None)` leaves the topology untouched.
///
/// # Errors
///
/// Topology read and wire replacement errors.
pub(super) fn merge_lines_at(
    topo: &mut Topology,
    solid: SolidId,
    vertex: VertexId,
) -> Result<Option<Merged>, OperationsError> {
    merge_where(topo, solid, vertex, true)
}

fn merge_where(
    topo: &mut Topology,
    solid: SolidId,
    vertex: VertexId,
    lines_only: bool,
) -> Result<Option<Merged>, OperationsError> {
    // Every wire use of every edge at `vertex`, by face.
    let mut incident: BTreeSet<usize> = BTreeSet::new();
    let mut uses: Vec<(FaceId, WireId, Vec<OrientedEdge>)> = Vec::new();
    for face in solid_faces(topo, solid)? {
        let data = topo.face(face)?;
        let mut wires = vec![data.outer_wire()];
        wires.extend(data.inner_wires().iter().copied());
        for wire in wires {
            let edges = topo.wire(wire)?.edges().to_vec();
            let mut touches = false;
            for oriented in &edges {
                let edge = topo.edge(oriented.edge())?;
                if edge.start() == vertex || edge.end() == vertex {
                    incident.insert(oriented.edge().index());
                    touches = true;
                }
            }
            if touches {
                uses.push((face, wire, edges));
            }
        }
    }
    let [first_index, second_index] = incident.iter().copied().collect::<Vec<_>>()[..] else {
        return Ok(None);
    };
    let (Some(a), Some(b)) = (
        topo.edge_id_from_index(first_index),
        topo.edge_id_from_index(second_index),
    ) else {
        return Ok(None);
    };
    // `first` ends at the vertex and `second` starts there, each as stored
    // or, for a segment, the other way round (`turned`): a boolean leaves
    // the pieces of one side stored head to head.
    let (first, second, turned) = {
        let (ea, eb) = (topo.edge(a)?, topo.edge(b)?);
        if ea.end() == vertex && eb.start() == vertex {
            (a, b, [false, false])
        } else if eb.end() == vertex && ea.start() == vertex {
            (b, a, [false, false])
        } else if lines_only {
            (a, b, [ea.end() != vertex, eb.start() != vertex])
        } else {
            return Ok(None);
        }
    };
    let joined = if lines_only {
        let (ea, eb) = (topo.edge(first)?, topo.edge(second)?);
        if !matches!((ea.curve(), eb.curve()), (EdgeCurve::Line, EdgeCurve::Line)) {
            return Ok(None);
        }
        joined_line(topo, (ea, turned[0]), (eb, turned[1]))?
    } else {
        joined_edge(topo, first, second)?
    };
    let Some(replacement) = joined else {
        return Ok(None);
    };

    // Each face using the arcs uses both, one after the other, the same way.
    let mut faces: BTreeSet<usize> = BTreeSet::new();
    let mut rewrites = Vec::with_capacity(uses.len());
    for (face, wire, edges) in &uses {
        let Some(rewritten) = rewritten_wire(edges, (first, turned[0]), (second, turned[1])) else {
            return Ok(None);
        };
        if !faces.insert(face.index()) {
            return Ok(None);
        }
        rewrites.push((*wire, rewritten));
    }
    if faces.len() != 2 {
        return Ok(None);
    }

    let edge = topo.add_edge(replacement);
    for (wire, (edges, forward, at)) in rewrites {
        let closed = topo.wire(wire)?.is_closed();
        let mut edges = edges;
        edges.insert(at, OrientedEdge::new(edge, forward));
        topo.replace_boundary_wire(wire, Wire::new(edges, closed)?)?;
    }
    Ok(Some(Merged {
        edge,
        sources: [first, second],
    }))
}

/// The one edge `first` then `second` make, or `None` when they are not two
/// pieces of one circle in order.
///
/// The joined edge is `first`'s circle over both trims, so `second`'s points
/// are read off `first`'s circle at their own parameters. That moves each of
/// them by at most [`circle_deviation`], which must stay within both edges'
/// tolerances; the parameters must meet at the shared vertex within a few
/// roundings of their own magnitude, and the joined arc must still reach
/// both far vertices.
fn joined_edge(
    topo: &Topology,
    first: EdgeId,
    second: EdgeId,
) -> Result<Option<Edge>, OperationsError> {
    let (ea, eb) = (topo.edge(first)?, topo.edge(second)?);
    let (EdgeCurve::Circle(circle), EdgeCurve::Circle(other)) = (ea.curve(), eb.curve()) else {
        return Ok(None);
    };
    if ea.end() != eb.start() || ea.start() == eb.end() || ea.is_closed() || eb.is_closed() {
        return Ok(None);
    }
    let (Ok((a0, a1)), Ok((b0, b1))) = (ea.strict_domain(), eb.strict_domain()) else {
        return Ok(None);
    };
    if a0 >= a1 || b0 >= b1 {
        return Ok(None);
    }
    let turns = ((a1 - b0) / TAU).round();
    let (b0, b1) = (turns.mul_add(TAU, b0), turns.mul_add(TAU, b1));
    let roundings = PARAMETER_ULPS * f64::EPSILON * a1.abs().max(b0.abs()).max(TAU);
    if !b1.is_finite() || (a1 - b0).abs() > roundings || b1 - a0 >= TAU - roundings {
        return Ok(None);
    }
    // How far `second`'s points move onto `first`'s circle, and the arc
    // between the two parameters at the shared vertex, against the tighter
    // of the two edges' tolerances there.
    let shared = topo.vertex(ea.end())?.tolerance();
    let allowed = ea
        .effective_tolerance(shared)
        .min(eb.effective_tolerance(shared));
    let deviation = outward(circle_deviation(circle, other) + circle.radius() * (a1 - b0).abs());
    if !deviation.is_finite() || deviation > allowed {
        return Ok(None);
    }
    let tolerance = match (ea.tolerance(), eb.tolerance()) {
        (None, None) => None,
        (first, second) => Some(first.unwrap_or(0.0).max(second.unwrap_or(0.0))),
    };
    let mut edge = Edge::with_tolerance(
        ea.start(),
        eb.end(),
        EdgeCurve::Circle(circle.clone()),
        tolerance,
    );
    edge.set_trim(Some((a0, b1)));
    if edge.strict_domain().is_err() {
        return Ok(None);
    }
    // The joined arc still meets both far vertices where the pieces did.
    for (vertex, parameter) in [(ea.start(), a0), (eb.end(), b1)] {
        let vertex = topo.vertex(vertex)?;
        let miss = outward((circle.evaluate(parameter) - vertex.point()).length());
        if !miss.is_finite() || miss > edge.effective_tolerance(vertex.tolerance()) {
            return Ok(None);
        }
    }
    Ok(Some(edge))
}

/// The one line `first` then `second` make, or `None` when they are not two
/// pieces of one segment in order.
///
/// The shared vertex must lie strictly between the far ends, and its
/// distance from their chord, rounded outward, within both edges'
/// tolerances there: every point of either piece is then within that
/// distance of the chord (the distance is linear along each piece), so the
/// joined segment moves no point of the body past the pieces' tolerances.
/// Neither piece may carry a trim, and the joined segment carries none.
/// Each piece comes with whether it is read against its stored direction.
fn joined_line(
    topo: &Topology,
    (ea, ea_turned): (&Edge, bool),
    (eb, eb_turned): (&Edge, bool),
) -> Result<Option<Edge>, OperationsError> {
    let ends = |edge: &Edge, turned: bool| {
        if turned {
            (edge.end(), edge.start())
        } else {
            (edge.start(), edge.end())
        }
    };
    let ((from, shared), (meets, to)) = (ends(ea, ea_turned), ends(eb, eb_turned));
    if shared != meets
        || from == to
        || ea.start() == ea.end()
        || eb.start() == eb.end()
        || ea.trim().is_some()
        || eb.trim().is_some()
    {
        return Ok(None);
    }
    let shared = topo.vertex(shared)?;
    let (p, v, q) = (
        topo.vertex(from)?.point(),
        shared.point(),
        topo.vertex(to)?.point(),
    );
    let chord = q - p;
    let length = chord.length();
    if !length.is_finite() || length <= 0.0 {
        return Ok(None);
    }
    // Strictly between: the shared vertex is ahead of `p` and behind `q`
    // along the chord.
    if (v - p).dot(chord) <= 0.0 || (q - v).dot(chord) <= 0.0 {
        return Ok(None);
    }
    let allowed = ea
        .effective_tolerance(shared.tolerance())
        .min(eb.effective_tolerance(shared.tolerance()));
    // `|(v − p) × (q − p)| / |q − p|`, padded by the cancellation the
    // cross product's differences carry relative to their operands (never
    // to the result, which may be far smaller), then rounded outward.
    let offset = v - p;
    let cancellation = CROSS_ULPS * f64::EPSILON * offset.length();
    let deviation = outward(offset.cross(chord).length() / length + cancellation);
    if !deviation.is_finite() || deviation > allowed {
        return Ok(None);
    }
    let tolerance = match (ea.tolerance(), eb.tolerance()) {
        (None, None) => None,
        (first, second) => Some(first.unwrap_or(0.0).max(second.unwrap_or(0.0))),
    };
    Ok(Some(Edge::with_tolerance(
        from,
        to,
        EdgeCurve::Line,
        tolerance,
    )))
}

/// `x` rounded outward past the relative error of the few roundings a sum of
/// nonnegative norms (squares, a square root, a hypotenuse, additions)
/// carries, so a bound computed in floating point never falls below its exact
/// value: an absolute pad smaller than half an ulp of `x` would round away.
/// The absolute [`UNDERFLOW_PAD`] covers what a relative pad cannot: norms
/// whose squares underflow (to zero, or to a few subnormal bits).
fn outward(x: f64) -> f64 {
    (OUTWARD_ULPS * f64::EPSILON).mul_add(x, x) + UNDERFLOW_PAD
}

/// An upper bound on `|a(t) − b(t)|` over every parameter `t`, from each
/// circle's own centre, radius and frame (never their position in space):
/// `a(t) − b(t) = Δc + cos t·P + sin t·Q`, with `P = r_a u_a − r_b u_b` and
/// `Q = r_a v_a − r_b v_b`, is at most `|Δc| + √(|P|² + |Q|²)`. The bound
/// adds a few roundings of the radii for its own products, and is infinite
/// when the normals disagree by more than the bound allows over the radius.
fn circle_deviation(a: &Circle3D, b: &Circle3D) -> f64 {
    let (ra, rb) = (a.radius(), b.radius());
    let p = a.u_axis() * ra - b.u_axis() * rb;
    let q = a.v_axis() * ra - b.v_axis() * rb;
    let bound = outward(
        (a.center() - b.center()).length()
            + p.length().hypot(q.length())
            + PARAMETER_ULPS * f64::EPSILON * (ra + rb),
    );
    if (a.normal() - b.normal()).length() * ra.max(rb) > bound {
        return f64::INFINITY;
    }
    bound
}

/// `edges` without `first` and `second`, the orientation the joined edge
/// takes and where it goes, when the wire uses them once each, one after
/// the other along their own direction (`first`, `second` forward, or
/// `second`, `first` reversed, cyclically). Each comes with whether its
/// direction is the other way round than it is stored.
fn rewritten_wire(
    edges: &[OrientedEdge],
    (first, first_turned): (EdgeId, bool),
    (second, second_turned): (EdgeId, bool),
) -> Option<(Vec<OrientedEdge>, bool, usize)> {
    let at_first: Vec<usize> = (0..edges.len())
        .filter(|&i| edges[i].edge() == first)
        .collect();
    let at_second: Vec<usize> = (0..edges.len())
        .filter(|&i| edges[i].edge() == second)
        .collect();
    let ([i], [j]) = (at_first.as_slice(), at_second.as_slice()) else {
        return None;
    };
    let (i, j) = (*i, *j);
    let forward = edges[i].is_forward() != first_turned;
    if (edges[j].is_forward() != second_turned) != forward || edges.len() < 3 {
        return None;
    }
    let n = edges.len();
    // Forward: `first` then `second`. Reversed: `second` then `first`.
    let (lead, follow) = if forward { (i, j) } else { (j, i) };
    if (lead + 1) % n != follow {
        return None;
    }
    let mut rest: Vec<OrientedEdge> = Vec::with_capacity(n - 1);
    let mut at = 0;
    for (k, oriented) in edges.iter().enumerate() {
        if k == lead {
            at = rest.len();
        } else if k != follow {
            rest.push(*oriented);
        }
    }
    Some((rest, forward, at))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use remus_topology::edge::EdgeCurve;
    use std::cell::Cell;

    thread_local! {
        static SKIP: Cell<bool> = const { Cell::new(false) };
        static REACHED: Cell<usize> = const { Cell::new(0) };
    }

    /// The hook at the join's entry: counts the visit and, when the test
    /// asks, skips the join (the caller keeps its plain refusal).
    pub(super) fn skip_join() -> bool {
        REACHED.with(|reached| reached.set(reached.get() + 1));
        SKIP.with(Cell::get)
    }

    /// `f` run with the join skipped or not, and how often it was reached.
    fn with_join<T>(skip: bool, f: impl FnOnce() -> T) -> (T, usize) {
        struct Reset;
        impl Drop for Reset {
            fn drop(&mut self) {
                SKIP.with(|cell| cell.set(false));
            }
        }
        let _reset = Reset;
        SKIP.with(|cell| cell.set(skip));
        REACHED.with(|reached| reached.set(0));
        let value = f();
        (value, REACHED.with(Cell::get))
    }

    fn oriented(edges: &[(usize, bool)], ids: &[EdgeId]) -> Vec<OrientedEdge> {
        edges
            .iter()
            .map(|&(k, forward)| OrientedEdge::new(ids[k], forward))
            .collect()
    }

    fn ids(topo: &mut Topology, count: usize) -> Vec<EdgeId> {
        let v = topo.add_vertex(remus_topology::vertex::Vertex::new(
            remus_math::vec::Point3::new(0.0, 0.0, 0.0),
            1e-7,
        ));
        (0..count)
            .map(|_| topo.add_edge(Edge::new(v, v, EdgeCurve::Line)))
            .collect()
    }

    use remus_math::vec::{Point3, Vec3};
    use remus_topology::vertex::Vertex;

    fn circle(centre: [f64; 3], radius: f64) -> Circle3D {
        Circle3D::with_axes(
            Point3::new(centre[0], centre[1], centre[2]),
            Vec3::new(0.0, 0.0, 1.0),
            radius,
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap()
    }

    /// Two arcs, `a` over `trims[0]` then `b` over `trims[1]`, through
    /// vertices on `a` at its ends and on `b` at its far end, every
    /// tolerance 1e-7; the joined edge, if any.
    fn join(a: &Circle3D, b: &Circle3D, trims: [(f64, f64); 2]) -> Option<Edge> {
        let mut topo = Topology::new();
        let mut vertex = |point: Point3| topo.add_vertex(Vertex::new(point, 1e-7));
        let start = vertex(a.evaluate(trims[0].0));
        let shared = vertex(a.evaluate(trims[0].1));
        let end = vertex(b.evaluate(trims[1].1));
        let mut edge = |from, to, circle: &Circle3D, trim| {
            let mut edge =
                Edge::with_tolerance(from, to, EdgeCurve::Circle(circle.clone()), Some(1e-7));
            edge.set_trim(Some(trim));
            topo.add_edge(edge)
        };
        let first = edge(start, shared, a, trims[0]);
        let second = edge(shared, end, b, trims[1]);
        joined_edge(&topo, first, second).unwrap()
    }

    /// Review of #2144: circles 1e12 from the origin whose radii differ by
    /// 1e-3 and centres by 1e-3 are no rounding apart: the second arc would
    /// move by 2e-3 onto the first's circle, far past its tolerance, although
    /// both meet the shared and far vertices. The scale is the circles' own,
    /// never their distance from the origin.
    #[test]
    fn arcs_of_different_circles_far_out_are_not_joined() {
        let a = circle([0.0, 0.0, 1e12], 10.0);
        let b = circle([0.001, 0.0, 1e12], 9.999);
        assert!(circle_deviation(&a, &b) > 1e-3);
        assert!(join(&a, &b, [(-1e-5, 0.0), (0.0, TAU - 2e-5)]).is_none());
        // The same pair near the origin, and a pair 1e-7 apart in radius.
        let near = circle([0.0, 0.0, 0.0], 10.0);
        assert!(
            join(
                &near,
                &circle([0.001, 0.0, 0.0], 9.999),
                [(-1e-5, 0.0), (0.0, 3.0)]
            )
            .is_none()
        );
        assert!(
            join(
                &near,
                &circle([0.0, 0.0, 0.0], 10.0 + 1e-7),
                [(-1.0, 0.0), (0.0, 3.0)]
            )
            .is_none()
        );
    }

    /// Re-check of #2144: centres `(2⁻²³, 2⁻⁵⁰, 0)` apart on equal circles of
    /// radius `2⁻³⁰` lie `√(2⁻⁴⁶ + 2⁻¹⁰⁰)` apart, just past `2⁻²³`. Squaring
    /// rounds the `2⁻¹⁰⁰` term away and the bound's absolute pad is below half
    /// an ulp, so an unrounded bound read exactly `2⁻²³` and accepted a join
    /// at that tolerance. The outward bound stays strictly above it.
    #[test]
    fn the_deviation_bound_is_rounded_outward() {
        let (r, d, e) = (2f64.powi(-30), 2f64.powi(-23), 2f64.powi(-50));
        let a = circle([0.0, 0.0, 0.0], r);
        let b = circle([d, e, 0.0], r);
        assert!(circle_deviation(&a, &b) > d);
        assert!(outward(d) > d);
        // Re-check of the fix: circles the smallest subnormal apart, whose
        // squared offset underflows to zero, bound above zero, so zero
        // tolerances refuse them.
        let s = f64::from_bits(1);
        let (tiny_a, tiny_b) = (circle([0.0, 0.0, 0.0], s), circle([s, 0.0, 0.0], s));
        assert!(circle_deviation(&tiny_a, &tiny_b) >= s);
        assert!(outward(0.0) > 0.0);
        // Identical carriers still bound near zero, so they keep joining.
        assert!(circle_deviation(&a, &a) <= 2.0 * PARAMETER_ULPS * f64::EPSILON * r * 2.0);
    }

    /// Arcs of one circle up to rounding join, at the generator's scale and
    /// (bit-identical carriers) 1e12 from the origin; a reversed normal does
    /// not.
    #[test]
    fn arcs_of_one_circle_are_joined() {
        let up = |x: f64| f64::from_bits(x.to_bits() + 1);
        let a = circle([20.5, 49.25, 19.5], 6.25);
        let b = circle([up(20.5), 49.25, up(19.5)], up(6.25));
        let joined = join(&a, &b, [(0.3, 1.2), (1.2, 2.5)]).expect("one circle");
        assert_eq!(joined.strict_domain().unwrap(), (0.3, 2.5));
        let far = circle([3.0, -4.0, 1e12], 10.0);
        let joined = join(&far, &far, [(-1e-5, 0.0), (0.0, TAU - 2e-5)]).expect("one circle");
        assert_eq!(joined.strict_domain().unwrap(), (-1e-5, TAU - 2e-5));
        let flipped =
            Circle3D::with_axes(a.center(), -a.normal(), a.radius(), a.u_axis(), a.v_axis())
                .unwrap();
        assert!(join(&a, &flipped, [(0.3, 1.2), (1.2, 2.5)]).is_none());
    }

    /// The generator's seed 206 (rung 1): the block's `y_min` face moved by
    /// −3.25, tangent to its boss. The move refuses; the arc join is tried
    /// and declines.
    fn seed_206_refusal(skip: bool) -> (String, Topology, usize) {
        use crate::primitives::{make_box, make_cylinder};
        use remus_math::mat::Mat4;
        use remus_topology::face::FaceSurface;
        let mut topo = Topology::new();
        let block = make_box(&mut topo, 44.5, 31.5, 22.5).unwrap();
        crate::transform::transform_solid(&mut topo, block, &Mat4::translation(-34.0, -34.0, 0.0))
            .unwrap();
        let boss = make_cylinder(&mut topo, 4.25, 40.0).unwrap();
        crate::transform::transform_solid(&mut topo, boss, &Mat4::translation(-29.75, -33.0, 0.0))
            .unwrap();
        let body = crate::compound_ops::fuse_solids(&mut topo, &[block, boss]).unwrap();
        crate::heal::unify_faces_checked(&mut topo, body).unwrap();
        let side: Vec<FaceId> = solid_faces(&topo, body)
            .unwrap()
            .into_iter()
            .filter(|&face| {
                matches!(topo.face(face).unwrap().surface(), FaceSurface::Plane { normal, d }
                    if (normal.y().abs() - 1.0).abs() < 1e-12 && (d / normal.y() + 34.0).abs() < 1e-9)
            })
            .collect();
        assert!(!side.is_empty(), "the block's y_min side");
        let (error, reached) = with_join(skip, || {
            crate::push_pull::move_faces(&mut topo, body, &side, -3.25).expect_err("refused")
        });
        (error.to_string(), topo, reached)
    }

    /// Review of #2144: a join that declines leaves the caller's arena
    /// exactly as the plain refusal leaves it (its whole image: every slot,
    /// retired or live, and the journal), not with the trial joins and
    /// rebuilds in it.
    #[test]
    fn a_declined_join_leaves_the_arena_as_the_plain_refusal() {
        let (plain, plain_topo, _) = seed_206_refusal(true);
        let (joined, joined_topo, reached) = seed_206_refusal(false);
        assert!(reached > 0, "the join was tried");
        assert!(plain.contains(LOST_TRIM_BRANCH), "{plain}");
        assert_eq!(joined, plain);
        assert_eq!(
            joined_topo.allocated_slot_count(),
            plain_topo.allocated_slot_count()
        );
        assert_eq!(
            format!("{:?}", joined_topo.to_image()),
            format!("{:?}", plain_topo.to_image())
        );
    }

    #[test]
    fn a_forward_pair_is_replaced_in_place() {
        let mut topo = Topology::new();
        let e = ids(&mut topo, 4);
        let wire = oriented(&[(0, true), (1, true), (2, true), (3, true)], &e);
        let (rest, forward, at) = rewritten_wire(&wire, (e[1], false), (e[2], false)).unwrap();
        assert!(forward);
        assert_eq!(at, 1);
        assert_eq!(rest.len(), 2);
    }

    #[test]
    fn a_reversed_pair_and_a_wrapped_pair_are_replaced() {
        let mut topo = Topology::new();
        let e = ids(&mut topo, 4);
        let wire = oriented(&[(2, false), (1, false), (0, true), (3, true)], &e);
        let (_, forward, at) = rewritten_wire(&wire, (e[1], false), (e[2], false)).unwrap();
        assert!(!forward);
        assert_eq!(at, 0);
        let wire = oriented(&[(2, true), (0, true), (3, true), (1, true)], &e);
        let (rest, forward, at) = rewritten_wire(&wire, (e[1], false), (e[2], false)).unwrap();
        assert!(forward);
        assert_eq!((at, rest.len()), (2, 2));
    }

    #[test]
    fn pairs_out_of_order_or_mixed_are_left() {
        let mut topo = Topology::new();
        let e = ids(&mut topo, 4);
        // `second` before `first` going forward.
        let wire = oriented(&[(2, true), (1, true), (0, true), (3, true)], &e);
        assert!(rewritten_wire(&wire, (e[1], false), (e[2], false)).is_none());
        // Not adjacent.
        let wire = oriented(&[(1, true), (0, true), (2, true), (3, true)], &e);
        assert!(rewritten_wire(&wire, (e[1], false), (e[2], false)).is_none());
        // Mixed orientation.
        let wire = oriented(&[(1, true), (2, false), (0, true)], &e);
        assert!(rewritten_wire(&wire, (e[1], false), (e[2], false)).is_none());
    }

    /// Two pieces stored head to head (`second` read against its stored
    /// direction) are replaced where a wire runs along both, either way
    /// round, and left where it turns back.
    #[test]
    fn a_pair_stored_head_to_head_is_replaced() {
        let mut topo = Topology::new();
        let e = ids(&mut topo, 4);
        let pair = |wire: &[OrientedEdge]| rewritten_wire(wire, (e[1], false), (e[2], true));
        let wire = oriented(&[(0, true), (1, true), (2, false), (3, true)], &e);
        let (rest, forward, at) = pair(&wire).unwrap();
        assert!(forward);
        assert_eq!((at, rest.len()), (1, 2));
        let wire = oriented(&[(0, true), (2, true), (1, false), (3, true)], &e);
        let (_, forward, at) = pair(&wire).unwrap();
        assert!(!forward);
        assert_eq!(at, 1);
        let wire = oriented(&[(0, true), (1, true), (2, true), (3, true)], &e);
        assert!(pair(&wire).is_none());
    }

    /// Two lines `p → v → q` through vertices of tolerance `tolerance`, the
    /// edges carrying none; the joined edge, if any.
    fn join_lines(p: [f64; 3], v: [f64; 3], q: [f64; 3], tolerance: f64) -> Option<Edge> {
        let mut topo = Topology::new();
        let mut vertex =
            |[x, y, z]: [f64; 3]| topo.add_vertex(Vertex::new(Point3::new(x, y, z), tolerance));
        let (start, shared, end) = (vertex(p), vertex(v), vertex(q));
        let first = Edge::new(start, shared, EdgeCurve::Line);
        let second = Edge::new(shared, end, EdgeCurve::Line);
        let joined = joined_line(&topo, (&first, false), (&second, false)).unwrap();
        // The same pieces stored head to head, or both the other way round,
        // join alike.
        let turned = |edge: &Edge| Edge::new(edge.end(), edge.start(), EdgeCurve::Line);
        for (a, b, ways) in [
            (first.clone(), turned(&second), (false, true)),
            (turned(&first), second.clone(), (true, false)),
            (turned(&first), turned(&second), (true, true)),
        ] {
            let again = joined_line(&topo, (&a, ways.0), (&b, ways.1)).unwrap();
            let ends = |edge: &Edge| (edge.start(), edge.end());
            assert_eq!(again.as_ref().map(ends), joined.as_ref().map(ends));
        }
        joined
    }

    /// Collinear pieces, and pieces whose shared vertex is within the
    /// tolerance of their chord, join into the one segment between the far
    /// ends; past the tolerance, folded back or closed they stay apart.
    #[test]
    fn line_pieces_join_only_along_their_chord() {
        let joined = join_lines([0.0, 0.0, 0.0], [3.0, 0.0, 0.0], [10.0, 0.0, 0.0], 1e-7)
            .expect("collinear pieces join");
        assert!(matches!(joined.curve(), EdgeCurve::Line));
        assert!(joined.trim().is_none());
        assert!(join_lines([0.0, 0.0, 0.0], [3.0, 5e-8, 0.0], [10.0, 0.0, 0.0], 1e-7).is_some());
        assert!(join_lines([0.0, 0.0, 0.0], [3.0, 2e-7, 0.0], [10.0, 0.0, 0.0], 1e-7).is_none());
        // The shared vertex past an end, or the far ends one vertex.
        assert!(join_lines([0.0, 0.0, 0.0], [12.0, 0.0, 0.0], [10.0, 0.0, 0.0], 1e-7).is_none());
        assert!(join_lines([0.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [10.0, 0.0, 0.0], 1e-7).is_none());
        assert!(join_lines([0.0, 0.0, 0.0], [3.0, 0.0, 0.0], [0.0, 0.0, 0.0], 1e-7).is_none());
    }

    /// A shared vertex a hair off the chord far from the origin: the
    /// distance computed from rounded differences can come out below the
    /// tolerance while the exact one is not; the pad keeps a vertex exactly
    /// at the tolerance (and the rounding of its coordinates) apart, and a
    /// vertex on the chord joins at any offset.
    #[test]
    fn line_join_bound_is_outward_far_from_the_origin() {
        for far in [0.0, 1e6, 1e9] {
            let p = [far, far, far];
            let q = [far + 10.0, far, far];
            assert!(
                join_lines(p, [far + 4.0, far, far], q, 1e-7).is_some(),
                "on the chord at {far}"
            );
            assert!(
                join_lines(p, [far + 4.0, far + 1e-7, far], q, 1e-7).is_none(),
                "at the tolerance at {far}"
            );
        }
    }
}
