//! The general closure: kept faces grown over their own carriers.
//!
//! The gap the deleted faces leave is closed from the kept faces around it,
//! each grown within its own carrier: a plane, cylinder, cone, sphere or
//! torus. For a NURBS neighbour, the exact cases in `untrim` and
//! `notch` recover whole inner wires or a certified domain boundary without
//! moving a vertex or fitting a curve.
//!
//! 1. **Wound.** The edges between deleted and kept faces, chained into
//!    loops in the direction their kept faces use them. Where several wound
//!    edges leave one vertex (the pinch where two deleted faces touch), the
//!    loop goes on along the edge of the same deleted face, then of the same
//!    edge-connected group of deleted faces; any other choice is refused.
//! 2. **Classes.** Kept faces around the wound grouped by carrier: one
//!    surface and one material side.
//! 3. **Vertices.** A wound vertex no kept edge reaches disappears with the
//!    deleted faces (or, between two curved kept faces whose carriers both
//!    hold it, stays: a blend's run-out tip). A vertex whose kept faces all
//!    lie on planes follows the planar rule: on three independent kept
//!    planes it stays; on two (the line where its kept faces meet) it moves
//!    along that line into the gap until the line meets another kept
//!    carrier of its loop, or stays when it first meets another wound vertex
//!    coming the other way along the same line. Any other vertex stays when
//!    it lies on three kept surfaces, or on two with no kept edge between
//!    different surfaces leading into it; otherwise it slides along the kept
//!    edge between two different surfaces (or, on one surface, its one kept
//!    edge, such as a seam) until that edge's own curve, run on into the
//!    gap, meets another kept carrier of its loop. Every meeting is
//!    enumerated: zero or several are refused, never chosen among. A curve
//!    run on into the gap is a line, a circle or an ellipse, met with each
//!    carrier in closed form ([`carrier::first_hit`]).
//! 4. **Edges.** Between consecutive surviving vertices of a loop, the run of
//!    wound edges of one kept face is replaced by an edge between their new
//!    positions, shared with the one other kept class whose carrier holds
//!    both ends. Between two planes this is the straight edge; otherwise it
//!    is an arc of one of the exact curves where the two carriers meet
//!    ([`carrier::branches`]): every arc of every such curve through both
//!    ends is a candidate, and a candidate is kept only when (a) on the
//!    face's own carrier, the arc followed by the wound run back to its
//!    start winds zero times round the carrier's axis (and, on a torus, its
//!    tube), and (b) when the rest of the loop lies on the other class alone,
//!    the arc followed by that rest winds zero times on the other carrier.
//!    For a run that is the whole loop, the closing curve must run the way
//!    the wound run did. Exactly one candidate is used; none or several are
//!    refused. A run collapses when its ends meet, and is absorbed when no
//!    other class holds both ends (the face then grows across the gap and
//!    joins a face of its own class on the far side). An arc through another
//!    vertex of the result is split there.
//!
//!    The criterion is sound because a kept face grows over a patch of its
//!    own carrier whose boundary is the wound run, the new edge and the
//!    paths its moved vertices took along kept edges. That closed boundary
//!    bounds the patch, so it is null-homologous on the carrier: it winds
//!    zero times round any axis or tube the carrier wraps. The arc the true
//!    closure uses therefore passes (a), and (b) likewise for the other
//!    face. A wrong arc can pass both only when the windings cannot tell
//!    it apart, and then two candidates pass and the closure is refused.
//! 5. **Kept edges.** A kept line or open circle or ellipse whose ends moved
//!    is re-cut on its own carrier and in its own direction; one whose ends
//!    meet is dropped; any other re-cut is refused.
//! 6. **Rewrite.** Each class's kept and new edges are traced into cycles,
//!    following each kept face's own boundary order where several uses
//!    leave one vertex; faces of one class that share a cycle merge. A
//!    planar face takes the one cycle that winds positively about its
//!    outward normal as its outer wire; a curved face the cycle holding its
//!    own outer wire. Straight edges meeting at a vertex of two edges on the
//!    same two faces in a line are joined. The result is built on a private
//!    arena and copied into the caller's.
//!
//! Anything outside this (another partial NURBS rim, a pair of carriers with no
//! closed-form intersection here, a closure the classes do not agree on)
//! is refused with a typed reason; nothing is written to the caller's arena
//! before the result is complete. New and re-cut edges carry no pcurves.

mod notch;
mod untrim;
pub(super) use untrim::requires_certified_trim;

use remus_math::compact_sort::CollectBTreeSet;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::TAU;

use remus_math::compact_sort::CompactSort;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::journal::EntityKey;
use remus_topology::shell::Shell;
use remus_topology::solid::{Solid, SolidId};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

use crate::OperationsError;
use crate::copy::copy_solid_between_with_entity_map;
use crate::defeature::{MAX_HEAL_DISPLACEMENT_FACTOR, MIN_PLANE_TRIPLE_DET};
use crate::error_payloads::DeleteFacesError;
use crate::evolution::EvolutionMap;

use super::Closed;
use super::carrier::{self, Arc, Branch, Carrier, Curved};

/// Smallest `|n₁ × n₂|` of unit normals read as two distinct planes, and
/// smallest `|n · d|` of a plane's normal and a line's direction read as the
/// line crossing the plane.
const MIN_SINE: f64 = 1e-6;

/// Samples per curved edge when a cycle's winding is read.
const CURVE_SAMPLES: usize = 16;

/// Samples per candidate arc when its winding is read.
const ARC_SAMPLES: usize = 64;

fn ambiguous(closures: usize, reason: impl Into<String>) -> OperationsError {
    DeleteFacesError::AmbiguousClosure {
        closures,
        reason: reason.into(),
    }
    .into()
}

fn unsupported(face: FaceId, surface: &'static str, detail: impl Into<String>) -> OperationsError {
    DeleteFacesError::UnsupportedNeighbour {
        face: face.index(),
        surface,
        detail: detail.into(),
    }
    .into()
}

/// One use of an edge by a face of the outer shell.
#[derive(Debug, Clone, Copy)]
struct Use {
    face: FaceId,
    /// Whether the face, turning the way its material does, runs the edge
    /// from its start to its end (a reversed face stores its wires the
    /// other way round).
    forward: bool,
}

/// A wound edge, directed as its kept face uses it.
#[derive(Debug, Clone, Copy)]
struct WoundEdge {
    edge: EdgeId,
    kept: FaceId,
    deleted: FaceId,
    from: VertexId,
    to: VertexId,
    /// Whether the kept face, turning the way its material does, runs the
    /// edge from its start to its end.
    forward: bool,
}

/// Where a wound vertex ends up.
#[derive(Debug, Clone, Copy)]
enum Fate {
    /// No kept edge reaches it: it goes with the deleted faces.
    Vanish,
    /// It stays where it is.
    Stay,
    /// It moves to this point.
    Move(Point3),
}

impl Fate {
    fn agrees(&self, other: &Self, eps: f64) -> bool {
        match (self, other) {
            (Self::Vanish, Self::Vanish) | (Self::Stay, Self::Stay) => true,
            (Self::Move(a), Self::Move(b)) => (*a - *b).length() <= eps,
            _ => false,
        }
    }
}

/// A wound vertex on exactly two kept planes (and no other kept face), and
/// the direction from its kept edges into the gap along their line.
#[derive(Debug, Clone, Copy)]
struct Junction {
    vertex: VertexId,
    point: Point3,
    planes: [usize; 2],
    axis: Vec3,
    into_gap: Option<Vec3>,
    lp: usize,
}

/// One edge a run is replaced by, between two nodes; `arc` is `None` for a
/// straight edge.
#[derive(Debug, Clone)]
struct Piece {
    from: usize,
    to: usize,
    arc: Option<Arc>,
}

/// How a run of wound edges of one kept face is replaced.
#[derive(Debug, Clone)]
enum RunFate {
    /// Its ends meet: no edge remains.
    Collapsed,
    /// The face grows across the gap: no edge remains here.
    Absorbed,
    /// Edges between the new ends, shared with this class.
    Edges { across: usize, pieces: Vec<Piece> },
}

#[derive(Debug, Clone)]
struct Run {
    face: FaceId,
    edges: Vec<EdgeId>,
    fate: RunFate,
}

/// A vertex of the result.
#[derive(Debug, Clone)]
struct Node {
    point: Point3,
    /// The source vertex reused unmoved.
    keep: Option<VertexId>,
    /// Every source vertex that ends here.
    origins: Vec<VertexId>,
    alive: bool,
}

#[derive(Debug, Clone, PartialEq)]
enum EdgeKind {
    /// Exact clamped boundary span shared by the two sides of a notch.
    Section(Box<remus_math::nurbs::curve::NurbsCurve>),
    /// A source edge carried with both ends where they were.
    Kept(EdgeId),
    /// A source line, circle or ellipse whose ends moved.
    Recut(EdgeId),
    /// An edge the closure adds (or a join of several).
    New,
}

/// An edge of the result.
#[derive(Debug, Clone)]
struct ResultEdge {
    a: usize,
    b: usize,
    kind: EdgeKind,
    line: bool,
    /// For a new or re-cut conic: the arc from `a` to `b`, positive sweep.
    arc: Option<Arc>,
    /// A point of the edge away from its ends.
    mid: Point3,
    /// Source edges that end up as this edge.
    sources: Vec<EdgeId>,
    alive: bool,
    /// The edge this one was joined into.
    joined_into: Option<usize>,
}

/// One use of a result edge by a class's boundary.
#[derive(Debug, Clone, Copy)]
struct Half {
    edge: usize,
    from: usize,
    to: usize,
    class: usize,
    /// The kept face this use came from, for kept edges.
    face: Option<FaceId>,
    /// Whether the use runs from the edge's start to its end, turning the
    /// way the face's material does.
    forward: bool,
    /// The use after this one along its kept face's own boundary.
    next: Option<usize>,
    /// Whether it lies on a kept face's outer wire.
    outer: bool,
}

/// An item of a kept face's boundary walk.
#[derive(Debug, Clone, Copy)]
enum Item {
    Half(usize),
    Wound(EdgeId),
}

/// The analysis of one deletion, read from the caller's arena.
struct Analysis {
    outer_faces: Vec<FaceId>,
    touched: BTreeSet<FaceId>,
    nodes: Vec<Node>,
    node_of: BTreeMap<VertexId, usize>,
    edges: Vec<ResultEdge>,
    kept_edge: BTreeMap<EdgeId, usize>,
    /// Wound edge -> the result edge its run became.
    wound_edge: BTreeMap<EdgeId, Option<usize>>,
    /// Result faces: representative source face, members, cycles (outer first).
    groups: Vec<Group>,
    /// Local changes that leave the remaining trims intact.
    untrim: BTreeMap<FaceId, TrimEdit>,
}

enum TrimEdit {
    RemoveInner(BTreeSet<usize>),
    /// The open outer wire, in stored order, followed by a shared edge.
    Bridge {
        kept: Vec<OrientedEdge>,
        edge: usize,
        forward: bool,
    },
}

#[derive(Debug, Clone)]
struct Group {
    rep: FaceId,
    members: Vec<FaceId>,
    cycles: Vec<Vec<Half>>,
}

/// Close the gap left by deleting `selected` (faces of the outer shell),
/// writing the result into `topo` as a new solid.
pub(super) fn close(
    topo: &mut Topology,
    solid: SolidId,
    selected: &BTreeSet<FaceId>,
) -> Result<Closed, OperationsError> {
    let analysis = analyse(topo, solid, selected)?;
    build(topo, solid, selected, &analysis)
}

/// The points of `edge` in the direction a use of it runs.
fn edge_points(
    topo: &Topology,
    edge: EdgeId,
    forward: bool,
) -> Result<Vec<Point3>, OperationsError> {
    let data = topo.edge(edge)?;
    let mut points = crate::tessellate::sample_edge_fixed(topo, edge, CURVE_SAMPLES)?;
    if data.is_closed()
        && let Some(&first) = points.first()
    {
        points.push(first);
    }
    if !forward {
        points.reverse();
    }
    Ok(points)
}

/// The polyline of a chain of wound edges, in loop order.
fn chain_points(
    topo: &Topology,
    wounds: &[WoundEdge],
    chain: &[usize],
) -> Result<Vec<Point3>, OperationsError> {
    let mut points: Vec<Point3> = Vec::new();
    for &index in chain {
        let mut samples = edge_points(topo, wounds[index].edge, wounds[index].forward)?;
        if !points.is_empty() {
            samples.remove(0);
        }
        points.extend(samples);
    }
    Ok(points)
}

#[allow(clippy::too_many_lines)]
fn analyse(
    topo: &Topology,
    solid: SolidId,
    selected: &BTreeSet<FaceId>,
) -> Result<Analysis, OperationsError> {
    let tol = Tolerance::new();
    let outer_faces: Vec<FaceId> = topo
        .shell(topo.solid(solid)?.outer_shell())?
        .faces()
        .to_vec();

    // Edge uses and the faces at each vertex.
    let mut uses: BTreeMap<EdgeId, Vec<Use>> = BTreeMap::new();
    let mut vertex_faces: BTreeMap<VertexId, BTreeSet<FaceId>> = BTreeMap::new();
    for &face in &outer_faces {
        let data = topo.face(face)?;
        for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
            for oe in topo.wire(wire)?.edges() {
                uses.entry(oe.edge()).or_default().push(Use {
                    face,
                    forward: oe.is_forward() != data.is_reversed(),
                });
                let edge = topo.edge(oe.edge())?;
                for vertex in [edge.start(), edge.end()] {
                    vertex_faces.entry(vertex).or_default().insert(face);
                }
            }
        }
    }
    for (edge, list) in &uses {
        if list.len() != 2 {
            return Err(DeleteFacesError::InvalidSelection {
                reason: format!(
                    "the solid is not edge-manifold: edge {} has {} face uses",
                    edge.index(),
                    list.len()
                ),
            }
            .into());
        }
    }

    // Wound edges, and the edges both of whose faces are kept.
    let mut wounds: Vec<WoundEdge> = Vec::new();
    let mut kept_at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    for (&edge, list) in &uses {
        let (a, b) = (list[0], list[1]);
        let data = topo.edge(edge)?;
        match (selected.contains(&a.face), selected.contains(&b.face)) {
            (true, true) => {}
            (false, false) => {
                kept_at.entry(data.start()).or_default().push(edge);
                if data.end() != data.start() {
                    kept_at.entry(data.end()).or_default().push(edge);
                }
            }
            (deleted_a, _) => {
                let (kept, deleted) = if deleted_a { (b, a) } else { (a, b) };
                let (from, to) = if kept.forward {
                    (data.start(), data.end())
                } else {
                    (data.end(), data.start())
                };
                wounds.push(WoundEdge {
                    edge,
                    kept: kept.face,
                    deleted: deleted.face,
                    from,
                    to,
                    forward: kept.forward,
                });
            }
        }
    }
    if wounds.is_empty() {
        return Err(DeleteFacesError::InvalidSelection {
            reason: "the selection shares no edge with a kept face".into(),
        }
        .into());
    }
    let wound_set: BTreeSet<EdgeId> = wounds.iter().map(|w| w.edge).collect_btree_set();
    // By insertion: `BTreeSet::from_iter` would sort first, compiling a copy
    // of the standard sort for vertex handles.
    let mut wound_vertices: BTreeSet<VertexId> = BTreeSet::new();
    wound_vertices.extend(wounds.iter().map(|w| w.from));

    // Do this before classifying any carrier. An entire inner rim can
    // disappear without needing any carrier-carrier intersection.
    for wound in &wounds {
        if matches!(topo.face(wound.kept)?.surface(), FaceSurface::Nurbs(_)) {
            if wounds
                .iter()
                .any(|w| kept_at.contains_key(&w.from) || kept_at.contains_key(&w.to))
            {
                return notch::analyse(topo, outer_faces, selected, &wounds, &kept_at, wound.kept);
            }
            return untrim::analyse(topo, outer_faces, selected, &wounds);
        }
    }

    // Edge-connected components of the deleted faces.
    let selected_list: Vec<FaceId> = selected.iter().copied().collect();
    let mut parent: Vec<usize> = (0..selected_list.len()).collect();
    let position = |face: FaceId| selected_list.binary_search(&face).ok();
    for list in uses.values() {
        if let (Some(a), Some(b)) = (position(list[0].face), position(list[1].face)) {
            let (ra, rb) = (root(&mut parent, a), root(&mut parent, b));
            if ra != rb {
                parent[ra.max(rb)] = ra.min(rb);
            }
        }
    }
    let component_of: Vec<usize> = wounds
        .iter()
        .map(|w| position(w.deleted).map_or(0, |i| root(&mut parent, i)))
        .collect();

    // Classes of every kept face the closure may read: those with a wound
    // edge or a wound vertex.
    let mut candidates: BTreeSet<FaceId> = wounds.iter().map(|w| w.kept).collect_btree_set();
    for vertex in &wound_vertices {
        for face in vertex_faces.get(vertex).into_iter().flatten() {
            if !selected.contains(face) {
                candidates.insert(*face);
            }
        }
    }
    let mut scale = 0.0_f64;
    for w in &wounds {
        let p = topo.vertex(w.from)?.point();
        scale = scale.max(p.x().abs()).max(p.y().abs()).max(p.z().abs());
    }
    // A length tolerance for "on a carrier" and "the same point": the
    // kernel's linear tolerance plus the rounding of coordinates where the
    // part lies.
    let eps = tol.linear + 64.0 * f64::EPSILON * scale;
    let mut classes: Vec<Carrier> = Vec::new();
    let mut class_rep: Vec<FaceId> = Vec::new();
    let mut class_of: BTreeMap<FaceId, usize> = BTreeMap::new();
    for &face in &candidates {
        let data = topo.face(face)?;
        let first = topo
            .wire(data.outer_wire())?
            .edges()
            .first()
            .copied()
            .ok_or_else(|| ambiguous(0, format!("kept face {} has no boundary", face.index())))?;
        let anchor = topo
            .vertex(first.oriented_start(topo.edge(first.edge())?))?
            .point();
        let Some(carrier) = Carrier::of_face(data, anchor) else {
            return Err(unsupported(
                face,
                data.surface().type_tag(),
                "the closure grows only plane, cylinder, cone, sphere and torus faces",
            ));
        };
        let class = if let Some(found) = classes.iter().position(|c| c.same_class(&carrier, eps)) {
            found
        } else {
            classes.push(carrier);
            class_rep.push(face);
            classes.len() - 1
        };
        class_of.insert(face, class);
    }

    // Chain the wound into loops.
    let mut outgoing: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
    for (index, w) in wounds.iter().enumerate() {
        outgoing.entry(w.from).or_default().push(index);
    }
    let mut loops: Vec<Vec<usize>> = Vec::new();
    let mut visited = vec![false; wounds.len()];
    for start in 0..wounds.len() {
        if visited[start] {
            continue;
        }
        let mut cycle = Vec::new();
        let mut at = start;
        loop {
            visited[at] = true;
            cycle.push(at);
            let here = wounds[at];
            let open: Vec<usize> = outgoing
                .get(&here.to)
                .into_iter()
                .flatten()
                .copied()
                .filter(|&i| i == start || !visited[i])
                .collect();
            let tiers = [
                open.iter()
                    .copied()
                    .filter(|&i| wounds[i].deleted == here.deleted)
                    .collect::<Vec<_>>(),
                open.iter()
                    .copied()
                    .filter(|&i| component_of[i] == component_of[at])
                    .collect(),
                open.clone(),
            ];
            let Some(choice) = tiers.iter().find(|tier| !tier.is_empty()) else {
                return Err(ambiguous(
                    0,
                    format!(
                        "the gap's boundary does not close at vertex {}",
                        here.to.index()
                    ),
                ));
            };
            let [next] = choice.as_slice() else {
                return Err(ambiguous(
                    choice.len(),
                    format!(
                        "the gap's boundary passes vertex {} more than once",
                        here.to.index()
                    ),
                ));
            };
            if *next == start {
                break;
            }
            at = *next;
        }
        loops.push(cycle);
    }
    // Loops bounding one edge-connected component of the deleted faces
    // bound one gap (a ring has two): a kept face of any of them may close
    // a vertex of another.
    let mut component_classes: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
    for cycle in &loops {
        component_classes
            .entry(component_of[cycle[0]])
            .or_default()
            .extend(cycle.iter().map(|&i| class_of[&wounds[i].kept]));
    }
    let loop_classes: Vec<BTreeSet<usize>> = loops
        .iter()
        .map(|cycle| component_classes[&component_of[cycle[0]]].clone())
        .collect();

    // The span of the deleted patch bounds how far a vertex may move.
    let mut lo = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut hi = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for &face in selected {
        for vertex in remus_topology::explorer::face_vertices(topo, face)? {
            let p = topo.vertex(vertex)?.point();
            lo = Point3::new(lo.x().min(p.x()), lo.y().min(p.y()), lo.z().min(p.z()));
            hi = Point3::new(hi.x().max(p.x()), hi.y().max(p.y()), hi.z().max(p.z()));
        }
    }
    let max_move = (hi - lo).length() * MAX_HEAL_DISPLACEMENT_FACTOR;

    // Vertex fates: planar junctions' lines first, then their events; every
    // other vertex by the curved rule.
    let mut fates: BTreeMap<VertexId, Fate> = BTreeMap::new();
    let mut settle = |vertex: VertexId, fate: Fate| -> Result<(), OperationsError> {
        if let Some(previous) = fates.get(&vertex) {
            if !previous.agrees(&fate, eps) {
                return Err(ambiguous(
                    2,
                    format!(
                        "the loops through vertex {} disagree on where it goes",
                        vertex.index()
                    ),
                ));
            }
            return Ok(());
        }
        fates.insert(vertex, fate);
        Ok(())
    };
    let mut junctions: Vec<Junction> = Vec::new();
    for (lp, cycle) in loops.iter().enumerate() {
        for (k, &index) in cycle.iter().enumerate() {
            let outgoing = wounds[index];
            let incoming = wounds[cycle[(k + cycle.len() - 1) % cycle.len()]];
            let vertex = outgoing.from;
            let point = topo.vertex(vertex)?.point();
            let kept_edges = kept_at.get(&vertex).cloned().unwrap_or_default();
            let at_classes: BTreeSet<usize> = vertex_faces
                .get(&vertex)
                .into_iter()
                .flatten()
                .filter(|face| !selected.contains(face))
                .map(|face| class_of[face])
                .collect_btree_set();
            let all_planar = at_classes.iter().all(|&c| classes[c].plane().is_some());
            if kept_edges.is_empty() {
                if incoming.kept == outgoing.kept {
                    settle(vertex, Fate::Vanish)?;
                    continue;
                }
                let (a, b) = (class_of[&incoming.kept], class_of[&outgoing.kept]);
                if !all_planar && classes[a].holds(point, eps) && classes[b].holds(point, eps) {
                    settle(vertex, Fate::Stay)?;
                    continue;
                }
                return Err(ambiguous(
                    0,
                    format!(
                        "kept faces {} and {} meet at vertex {} with no edge between them",
                        incoming.kept.index(),
                        outgoing.kept.index(),
                        vertex.index()
                    ),
                ));
            }
            if !all_planar {
                let fate = curved_fate(
                    topo,
                    vertex,
                    point,
                    &kept_edges,
                    &at_classes,
                    &loop_classes[lp],
                    &classes,
                    &class_rep,
                    &uses,
                    &class_of,
                    eps,
                    max_move,
                )?;
                settle(vertex, fate)?;
                continue;
            }
            let planes: Vec<usize> = at_classes.iter().copied().collect();
            if spans_three(&classes, &planes) {
                settle(vertex, Fate::Stay)?;
                continue;
            }
            let Some((pair, axis)) = spanning_pair(&classes, &planes) else {
                return Err(ambiguous(
                    0,
                    format!(
                        "coplanar kept faces meet the gap at vertex {}",
                        vertex.index()
                    ),
                ));
            };
            // The kept edges run along the line into the vertex; the gap
            // lies on past it.
            let mut into_gap: Option<Vec3> = None;
            let mut movable = true;
            for &edge in &kept_edges {
                let data = topo.edge(edge)?;
                if !matches!(data.curve(), EdgeCurve::Line) {
                    movable = false;
                    continue;
                }
                let far = if data.start() == vertex {
                    data.end()
                } else {
                    data.start()
                };
                let Ok(direction) = (point - topo.vertex(far)?.point()).normalize() else {
                    movable = false;
                    continue;
                };
                if direction.cross(axis).length() > MIN_SINE {
                    return Err(ambiguous(
                        0,
                        format!(
                            "kept edge {} at vertex {} leaves the line its faces meet along",
                            edge.index(),
                            vertex.index()
                        ),
                    ));
                }
                match into_gap {
                    None => into_gap = Some(direction),
                    Some(previous) if previous.dot(direction) > 0.0 => {}
                    Some(_) => movable = false,
                }
            }
            junctions.push(Junction {
                vertex,
                point,
                planes: pair,
                axis,
                into_gap: into_gap.filter(|_| movable),
                lp,
            });
        }
    }
    for junction in &junctions {
        let fate = resolve(
            junction,
            &junctions,
            &classes,
            &loop_classes[junction.lp],
            eps,
            max_move,
        );
        let fate = match fate {
            Ok(fate) => fate,
            Err(Unresolved::Unsupported(class, detail)) => {
                return Err(unsupported(class_rep[class], classes[class].kind(), detail));
            }
            Err(Unresolved::None) => {
                return Err(no_meeting(topo, junction.vertex, &vertex_faces, selected));
            }
            Err(Unresolved::Many(count)) => {
                return Err(ambiguous(
                    count,
                    format!(
                        "the line through vertex {} meets {count} kept carriers at different points",
                        junction.vertex.index()
                    ),
                ));
            }
            Err(Unresolved::Pinned) => {
                return Err(ambiguous(
                    0,
                    format!(
                        "vertex {} must move but a curved or opposing kept edge holds it",
                        junction.vertex.index()
                    ),
                ));
            }
        };
        settle(junction.vertex, fate)?;
    }

    // Touched kept faces, rebuilt: those with a wound edge, planar faces at
    // a wound vertex, and curved faces at a wound vertex that moves or
    // vanishes. Untouched faces are carried as they are.
    let mut touched: BTreeSet<FaceId> = wounds.iter().map(|w| w.kept).collect_btree_set();
    for vertex in &wound_vertices {
        let changes = matches!(fates.get(vertex), Some(Fate::Move(_) | Fate::Vanish));
        for face in vertex_faces.get(vertex).into_iter().flatten() {
            if !selected.contains(face) && (changes || classes[class_of[face]].plane().is_some()) {
                touched.insert(*face);
            }
        }
    }
    let touched_class: BTreeMap<FaceId, usize> =
        touched.iter().map(|face| (*face, class_of[face])).collect();

    // Nodes: every vertex a kept edge reaches, and every surviving wound
    // vertex; moved vertices share a node with anything already there.
    let mut nodes: Vec<Node> = Vec::new();
    let mut node_of: BTreeMap<VertexId, usize> = BTreeMap::new();
    let mut touched_vertices: BTreeSet<VertexId> = BTreeSet::new();
    for &face in &touched {
        for vertex in remus_topology::explorer::face_vertices(topo, face)? {
            touched_vertices.insert(vertex);
        }
    }
    let moved = |vertex: &VertexId| matches!(fates.get(vertex), Some(Fate::Move(_)));
    for &vertex in &touched_vertices {
        if moved(&vertex) || matches!(fates.get(&vertex), Some(Fate::Vanish)) {
            continue;
        }
        node_of.insert(vertex, nodes.len());
        nodes.push(Node {
            point: topo.vertex(vertex)?.point(),
            keep: Some(vertex),
            origins: vec![vertex],
            alive: true,
        });
    }
    for (&vertex, fate) in &fates {
        let Fate::Move(point) = *fate else {
            continue;
        };
        let found = nodes.iter().position(|n| (n.point - point).length() <= eps);
        let index = found.unwrap_or_else(|| {
            nodes.push(Node {
                point,
                keep: None,
                origins: Vec::new(),
                alive: true,
            });
            nodes.len() - 1
        });
        nodes[index].origins.push(vertex);
        node_of.insert(vertex, index);
    }

    // Kept edges of touched faces, the class boundary uses they carry, and
    // each touched face's boundary walk.
    let mut edges: Vec<ResultEdge> = Vec::new();
    let mut kept_edge: BTreeMap<EdgeId, usize> = BTreeMap::new();
    let mut halves: Vec<Half> = Vec::new();
    let mut walks: Vec<(bool, Vec<Item>)> = Vec::new();
    for &face in &touched {
        let class = class_of[&face];
        let data = topo.face(face)?;
        for (w, wire) in std::iter::once(data.outer_wire())
            .chain(data.inner_wires().iter().copied())
            .enumerate()
        {
            let outer = w == 0;
            let mut walk = Vec::new();
            for oe in topo.wire(wire)?.edges() {
                let edge = oe.edge();
                if wound_set.contains(&edge) {
                    walk.push(Item::Wound(edge));
                    continue;
                }
                let index = if let Some(&index) = kept_edge.get(&edge) {
                    index
                } else {
                    let result = carried_edge(topo, face, edge, &nodes, &node_of, eps)?;
                    edges.push(result);
                    kept_edge.insert(edge, edges.len() - 1);
                    edges.len() - 1
                };
                if !edges[index].alive {
                    continue;
                }
                let e = topo.edge(edge)?;
                let forward = oe.is_forward() != data.is_reversed();
                let (from, to) = if forward {
                    (e.start(), e.end())
                } else {
                    (e.end(), e.start())
                };
                walk.push(Item::Half(halves.len()));
                halves.push(Half {
                    edge: index,
                    from: node_of[&from],
                    to: node_of[&to],
                    class,
                    face: Some(face),
                    forward,
                    next: None,
                    outer,
                });
            }
            if data.is_reversed() {
                walk.reverse();
            }
            walks.push((outer, walk));
        }
    }

    // Runs: wound edges of one kept face between surviving vertices.
    let survives = |vertex: VertexId| !matches!(fates.get(&vertex), Some(Fate::Vanish) | None);
    let mut runs: Vec<Run> = Vec::new();
    for (lp, cycle) in loops.iter().enumerate() {
        let Some(first) = cycle.iter().position(|&i| survives(wounds[i].from)) else {
            runs.push(Run {
                face: wounds[cycle[0]].kept,
                edges: cycle.iter().map(|&i| wounds[i].edge).collect(),
                fate: RunFate::Absorbed,
            });
            continue;
        };
        let n = cycle.len();
        let curved_loop = loop_classes[lp]
            .iter()
            .any(|&c| classes[c].curved().is_some());
        let mut k = 0;
        while k < n {
            let start_k = k;
            let start = cycle[(first + k) % n];
            let face = wounds[start].kept;
            let mut chain = vec![start];
            k += 1;
            while k < n && !survives(wounds[cycle[(first + k) % n]].from) {
                let index = cycle[(first + k) % n];
                if wounds[index].kept != face {
                    return Err(ambiguous(0, "a run of the gap's boundary changes face"));
                }
                chain.push(index);
                k += 1;
            }
            let whole = chain.len() == n;
            let end_vertex = wounds[cycle[(first + k + n - 1) % n]].to;
            let (from, to) = (node_of[&wounds[start].from], node_of[&end_vertex]);
            let own = class_of[&face];
            let fate = if from == to && !(whole && curved_loop) {
                RunFate::Collapsed
            } else if !curved_loop {
                planar_run(
                    &classes,
                    own,
                    &loop_classes[lp],
                    &nodes,
                    from,
                    to,
                    face,
                    eps,
                )?
            } else {
                // The rest of the loop, from the run's end round to its start.
                let rest: Vec<usize> = (k..start_k + n).map(|j| cycle[(first + j) % n]).collect();
                curved_run(
                    topo,
                    &CurvedRun {
                        face,
                        own,
                        from,
                        to,
                        whole,
                        chain: &chain,
                        rest: &rest,
                    },
                    &wounds,
                    &classes,
                    &class_rep,
                    &class_of,
                    &loop_classes[lp],
                    &nodes,
                    eps,
                )?
            };
            runs.push(Run {
                face,
                edges: chain.iter().map(|&i| wounds[i].edge).collect(),
                fate,
            });
        }
    }

    // New edges from the runs, each agreed by the two classes it separates.
    let mut wound_edge: BTreeMap<EdgeId, Option<usize>> = BTreeMap::new();
    let mut run_halves: Vec<Vec<usize>> = Vec::with_capacity(runs.len());
    let mut new_edges: Vec<usize> = Vec::new();
    for run in &runs {
        let RunFate::Edges { across, pieces } = &run.fate else {
            for &edge in &run.edges {
                wound_edge.insert(edge, None);
            }
            run_halves.push(Vec::new());
            continue;
        };
        let across = *across;
        let own = class_of[&run.face];
        let mut own_halves = Vec::with_capacity(pieces.len());
        let mut first_piece = None;
        for piece in pieces {
            let (a, b, arc, along) = match &piece.arc {
                Some(arc) if arc.sweep < 0.0 => (
                    piece.to,
                    piece.from,
                    Some(Arc {
                        branch: arc.branch.clone(),
                        start: arc.start + arc.sweep,
                        sweep: -arc.sweep,
                    }),
                    false,
                ),
                other => (piece.from, piece.to, other.clone(), true),
            };
            let mid = arc.as_ref().map_or_else(
                || nodes[a].point + (nodes[b].point - nodes[a].point) * 0.5,
                |arc| arc.at(0.5),
            );
            let same = |e: &ResultEdge| {
                e.alive
                    && (e.a.min(e.b), e.a.max(e.b)) == (a.min(b), a.max(b))
                    && (e.mid - mid).length() <= 16.0 * eps
            };
            if edges.iter().any(|e| same(e) && e.kind != EdgeKind::New) {
                return Err(ambiguous(
                    2,
                    format!(
                        "the new edge of kept face {} doubles a kept edge",
                        run.face.index()
                    ),
                ));
            }
            let existing = new_edges.iter().copied().find(|&i| same(&edges[i]));
            // The own use's direction along the edge, read on the edge that
            // already exists when the other class made it (its curve may be
            // parameterized the other way).
            let own_forward = match (existing, &piece.arc) {
                (Some(i), Some(ours)) if a == b => edges[i].arc.as_ref().is_some_and(|theirs| {
                    (theirs.at(0.25) - ours.at(0.25)).length()
                        < (theirs.at(0.75) - ours.at(0.25)).length()
                }),
                (Some(i), _) => piece.from == edges[i].a,
                (None, _) if a == b => along,
                (None, _) => piece.from == a,
            };
            let wanted: BTreeSet<(usize, usize, usize, bool)> = [
                (own, piece.from, piece.to, own_forward),
                (across, piece.to, piece.from, !own_forward),
            ]
            .into_iter()
            .collect_btree_set();
            let index = if let Some(index) = existing {
                let ours: BTreeSet<(usize, usize, usize, bool)> = halves
                    .iter()
                    .filter(|h| h.edge == index)
                    .map(|h| (h.class, h.from, h.to, h.forward))
                    .collect_btree_set();
                if ours != wanted {
                    return Err(ambiguous(
                        2,
                        format!(
                            "kept faces disagree on the new edge of kept face {}",
                            run.face.index()
                        ),
                    ));
                }
                let own_half = halves
                    .iter()
                    .position(|h| h.edge == index && h.class == own)
                    .ok_or_else(|| ambiguous(0, "a new edge lost its use"))?;
                own_halves.push(own_half);
                index
            } else {
                edges.push(ResultEdge {
                    a,
                    b,
                    kind: EdgeKind::New,
                    line: arc.is_none(),
                    arc,
                    mid,
                    sources: Vec::new(),
                    alive: true,
                    joined_into: None,
                });
                let index = edges.len() - 1;
                new_edges.push(index);
                own_halves.push(halves.len());
                for (class, from, to, forward) in [
                    (own, piece.from, piece.to, own_forward),
                    (across, piece.to, piece.from, !own_forward),
                ] {
                    halves.push(Half {
                        edge: index,
                        from,
                        to,
                        class,
                        face: None,
                        forward,
                        next: None,
                        outer: false,
                    });
                }
                index
            };
            first_piece.get_or_insert(index);
        }
        if let Some(first) = first_piece {
            edges[first].sources.extend(run.edges.iter().copied());
        }
        for &edge in &run.edges {
            wound_edge.insert(edge, first_piece);
        }
        run_halves.push(own_halves);
    }

    // Each kept face's boundary order, read where several uses of one class
    // leave a vertex.
    let mut run_of: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for (r, run) in runs.iter().enumerate() {
        if let Some(&first) = run.edges.first() {
            run_of.insert(first, r);
        }
    }
    for (outer, walk) in &walks {
        let mut sequence: Vec<Option<usize>> = Vec::new();
        for item in walk {
            match *item {
                Item::Half(h) => sequence.push(Some(h)),
                Item::Wound(edge) => {
                    let Some(&r) = run_of.get(&edge) else {
                        continue;
                    };
                    match runs[r].fate {
                        RunFate::Absorbed => sequence.push(None),
                        RunFate::Collapsed => {}
                        RunFate::Edges { .. } => {
                            sequence.extend(run_halves[r].iter().map(|&h| Some(h)));
                        }
                    }
                }
            }
        }
        let n = sequence.len();
        for i in 0..n {
            let (Some(a), Some(b)) = (sequence[i], sequence[(i + 1) % n]) else {
                continue;
            };
            if halves[a].to == halves[b].from {
                halves[a].next = Some(b);
            }
            if *outer {
                halves[a].outer = true;
                halves[b].outer = true;
            }
        }
        if *outer {
            for h in sequence.into_iter().flatten() {
                halves[h].outer = true;
            }
        }
    }

    let groups = trace(
        &classes,
        &touched_class,
        &halves,
        &nodes,
        &touched,
        topo,
        &edges,
        eps,
    )?;
    let mut analysis = Analysis {
        outer_faces,
        touched,
        nodes,
        node_of,
        edges,
        kept_edge,
        wound_edge,
        groups,
        untrim: BTreeMap::new(),
    };
    join_collinear(&mut analysis, eps);
    Ok(analysis)
}

/// The error for a planar junction whose line meets nothing across the gap.
fn no_meeting(
    topo: &Topology,
    vertex: VertexId,
    vertex_faces: &BTreeMap<VertexId, BTreeSet<FaceId>>,
    selected: &BTreeSet<FaceId>,
) -> OperationsError {
    let deleted: BTreeSet<usize> = vertex_faces
        .get(&vertex)
        .into_iter()
        .flatten()
        .filter(|face| selected.contains(face))
        .map(|face| face.index())
        .collect_btree_set();
    let curved = vertex_faces
        .get(&vertex)
        .into_iter()
        .flatten()
        .filter(|face| selected.contains(face))
        .any(|face| {
            topo.face(*face)
                .is_ok_and(|data| !matches!(data.surface(), FaceSurface::Plane { .. }))
        });
    let reason = format!(
        "the line through vertex {} meets no kept face across the gap",
        vertex.index()
    );
    if curved {
        DeleteFacesError::BlendConsumedFace {
            faces: deleted.into_iter().collect(),
            reason,
        }
        .into()
    } else {
        ambiguous(0, reason)
    }
}

/// A kept edge of a touched face as the result carries it: unchanged, or
/// re-cut on its own carrier when an end moved, or dropped when its ends
/// meet.
fn carried_edge(
    topo: &Topology,
    face: FaceId,
    edge: EdgeId,
    nodes: &[Node],
    node_of: &BTreeMap<VertexId, usize>,
    eps: f64,
) -> Result<ResultEdge, OperationsError> {
    let e = topo.edge(edge)?;
    let (a, b) = (node_of[&e.start()], node_of[&e.end()]);
    let line = matches!(e.curve(), EdgeCurve::Line);
    let unchanged = nodes[a].keep == Some(e.start()) && nodes[b].keep == Some(e.end());
    let result = |kind, arc: Option<Arc>, mid, alive| ResultEdge {
        a,
        b,
        kind,
        line,
        arc,
        mid,
        sources: vec![edge],
        alive,
        joined_into: None,
    };
    if unchanged {
        let samples = crate::tessellate::sample_edge_fixed(topo, edge, 3)?;
        let mid = if line {
            nodes[a].point + (nodes[b].point - nodes[a].point) * 0.5
        } else {
            samples.get(1).copied().unwrap_or(nodes[a].point)
        };
        return Ok(result(EdgeKind::Kept(edge), None, mid, true));
    }
    let (pa, pb) = (nodes[a].point, nodes[b].point);
    if line {
        let mid = pa + (pb - pa) * 0.5;
        return Ok(result(EdgeKind::Recut(edge), None, mid, a != b));
    }
    let refuse = |why: &str| {
        unsupported(
            face,
            "curved edge",
            format!(
                "the closure would re-trim {} edge {} of kept face {}: {why}",
                e.curve().type_tag(),
                edge.index(),
                face.index()
            ),
        )
    };
    let branch = match e.curve() {
        EdgeCurve::Circle(c) if !e.is_closed() => Branch::Circle(c.clone()),
        EdgeCurve::Ellipse(c) if !e.is_closed() => Branch::Ellipse(c.clone()),
        EdgeCurve::Line
        | EdgeCurve::Circle(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => {
            return Err(refuse("only open circles and ellipses are re-cut"));
        }
    };
    for point in [pa, pb] {
        if branch.distance(point) > 16.0 * eps {
            return Err(refuse("its new end is off its curve"));
        }
    }
    let (t0, t1) = e
        .strict_domain()
        .map_err(|error| refuse(&format!("it has no parameter range: {error}")))?;
    let shift = |t: f64, point: Point3| {
        let delta =
            (branch.param(point) - t + std::f64::consts::PI).rem_euclid(TAU) - std::f64::consts::PI;
        t + delta
    };
    let (n0, n1) = (shift(t0, pa), shift(t1, pb));
    let arc = Arc {
        branch,
        start: n0,
        sweep: n1 - n0,
    };
    if a == b && (arc.at(0.5) - pa).length() <= eps {
        return Ok(result(EdgeKind::Recut(edge), None, pa, false));
    }
    if n1 - n0 <= Tolerance::new().angular || n1 - n0 >= TAU {
        return Err(refuse("it would reverse or wrap"));
    }
    let mid = arc.at(0.5);
    Ok(result(EdgeKind::Recut(edge), Some(arc), mid, true))
}

/// A run between planar classes: the straight edge shared with the one
/// other plane holding both ends.
#[allow(clippy::too_many_arguments)]
fn planar_run(
    classes: &[Carrier],
    own: usize,
    loop_classes: &BTreeSet<usize>,
    nodes: &[Node],
    from: usize,
    to: usize,
    face: FaceId,
    eps: f64,
) -> Result<RunFate, OperationsError> {
    let across: Vec<usize> = loop_classes
        .iter()
        .copied()
        .filter(|&c| {
            c != own
                && !classes[c].same_surface(&classes[own], eps)
                && classes[c].holds(nodes[from].point, eps)
                && classes[c].holds(nodes[to].point, eps)
        })
        .collect();
    match across.as_slice() {
        [] => Ok(RunFate::Absorbed),
        [across] => Ok(RunFate::Edges {
            across: *across,
            pieces: vec![Piece {
                from,
                to,
                arc: None,
            }],
        }),
        many => Err(ambiguous(
            many.len(),
            format!(
                "the new edge of kept face {} lies on {} other kept planes",
                face.index(),
                many.len()
            ),
        )),
    }
}

/// A run of a loop that holds a curved class.
struct CurvedRun<'a> {
    face: FaceId,
    own: usize,
    from: usize,
    to: usize,
    /// The run is the whole loop.
    whole: bool,
    chain: &'a [usize],
    rest: &'a [usize],
}

/// The edges a run between curved (or mixed) classes is replaced by: the
/// one admissible arc of the exact curves where its carrier meets another
/// kept carrier holding both ends.
#[allow(clippy::too_many_arguments)]
fn curved_run(
    topo: &Topology,
    run: &CurvedRun<'_>,
    wounds: &[WoundEdge],
    classes: &[Carrier],
    class_rep: &[FaceId],
    class_of: &BTreeMap<FaceId, usize>,
    loop_classes: &BTreeSet<usize>,
    nodes: &[Node],
    eps: f64,
) -> Result<RunFate, OperationsError> {
    let own = run.own;
    let (pf, pt) = (nodes[run.from].point, nodes[run.to].point);
    let across: Vec<usize> = loop_classes
        .iter()
        .copied()
        .filter(|&c| {
            c != own
                && !classes[c].same_surface(&classes[own], eps)
                && classes[c].holds(pf, eps)
                && classes[c].holds(pt, eps)
        })
        .collect();
    if across.is_empty() {
        return Ok(RunFate::Absorbed);
    }
    let wound = chain_points(topo, wounds, run.chain)?;
    let mut back = wound.clone();
    back.reverse();
    let mut candidates: Vec<(usize, Arc)> = Vec::new();
    for &c in &across {
        let rest_on_c = !run.whole && run.rest.iter().all(|&i| class_of[&wounds[i].kept] == c);
        let rest = if rest_on_c {
            Some(chain_points(topo, wounds, run.rest)?)
        } else {
            None
        };
        let found = carrier::branches(&classes[own], &classes[c], eps).map_err(|detail| {
            unsupported(
                class_rep[c],
                classes[c].kind(),
                format!(
                    "kept {} face {} and kept {} face {} meet along no exact curve: {detail}",
                    classes[own].kind(),
                    run.face.index(),
                    classes[c].kind(),
                    class_rep[c].index()
                ),
            )
        })?;
        for branch in found {
            for arc in carrier::arcs_between(&branch, pf, pt, 16.0 * eps) {
                let samples = arc.samples(ARC_SAMPLES);
                let admissible = if run.whole {
                    same_sense(&classes[own], &samples, &wound, eps)
                } else {
                    let mut own_loop = samples.clone();
                    own_loop.extend(back.iter().copied());
                    let own_ok = winds_zero(&classes[own], &own_loop, eps);
                    let rest_ok = rest.as_ref().is_none_or(|rest| {
                        let mut other = samples.clone();
                        other.extend(rest.iter().copied());
                        winds_zero(&classes[c], &other, eps)
                    });
                    own_ok && rest_ok
                };
                if admissible
                    && !candidates.iter().any(|(_, other)| {
                        (other.at(0.5) - arc.at(0.5)).length() <= 16.0 * eps
                            && other.sweep.signum() == arc.sweep.signum()
                    })
                {
                    candidates.push((c, arc));
                }
            }
        }
    }
    let [(across, arc)] = candidates.as_slice() else {
        return Err(ambiguous(
            candidates.len(),
            format!(
                "{} branches of the curves kept face {} meets its neighbours along close its run",
                candidates.len(),
                run.face.index()
            ),
        ));
    };
    // Split the arc at every other vertex of the result on it.
    let mut cuts: Vec<f64> = nodes
        .iter()
        .enumerate()
        .filter(|&(i, node)| node.alive && i != run.from && i != run.to)
        .filter_map(|(_, node)| arc.fraction_of(node.point, 16.0 * eps))
        .collect();
    cuts.compact_sort_unstable_by(f64::total_cmp);
    let mut stops: Vec<(f64, usize)> = vec![(0.0, run.from)];
    for cut in cuts {
        let index = nodes
            .iter()
            .position(|n| n.alive && (n.point - arc.at(cut)).length() <= 16.0 * eps)
            .ok_or_else(|| ambiguous(0, "a split point lost its vertex"))?;
        stops.push((cut, index));
    }
    stops.push((1.0, run.to));
    let straight = matches!(arc.branch, Branch::Line { .. });
    let pieces = stops
        .windows(2)
        .map(|pair| Piece {
            from: pair[0].1,
            to: pair[1].1,
            arc: (!straight).then(|| arc.between(pair[0].0, pair[1].0)),
        })
        .collect();
    Ok(RunFate::Edges {
        across: *across,
        pieces,
    })
}

/// Whether a closed polygon winds zero times round every axis and tube of
/// `carrier` (undecided readings pass).
fn winds_zero(carrier: &Carrier, polygon: &[Point3], eps: f64) -> bool {
    let Some(surface) = carrier.curved() else {
        return true;
    };
    let about_axis = surface.axis().is_none_or(|(origin, axis)| {
        carrier::turns_about(polygon, origin, axis, eps).is_none_or(|t| t.abs() < 0.5)
    });
    let about_tube = match surface {
        Curved::Torus(torus) => {
            carrier::turns_about_tube(polygon, torus, eps).is_none_or(|t| t.abs() < 0.5)
        }
        _ => true,
    };
    about_axis && about_tube
}

/// Whether a closed curve runs the same way round as the closed wound run
/// (undecided readings pass).
fn same_sense(carrier: &Carrier, curve: &[Point3], wound: &[Point3], eps: f64) -> bool {
    match carrier {
        Carrier::Plane(plane) => {
            let (a, b) = (
                signed_area(curve, plane.normal),
                signed_area(wound, plane.normal),
            );
            a * b >= 0.0
        }
        Carrier::Curved { .. } => {
            let mut together = curve.to_vec();
            together.extend(wound.iter().rev().copied());
            winds_zero(carrier, &together, eps)
        }
    }
}

fn signed_area(points: &[Point3], normal: Vec3) -> f64 {
    let Some(&origin) = points.first() else {
        return 0.0;
    };
    let mut area = Vec3::new(0.0, 0.0, 0.0);
    for i in 0..points.len() {
        let (a, b) = (points[i] - origin, points[(i + 1) % points.len()] - origin);
        area += a.cross(b);
    }
    area.dot(normal)
}

/// Where a wound vertex with a curved kept face ends up; see the module
/// docs (step 3).
#[allow(clippy::too_many_arguments)]
fn curved_fate(
    topo: &Topology,
    vertex: VertexId,
    point: Point3,
    kept_edges: &[EdgeId],
    at_classes: &BTreeSet<usize>,
    loop_classes: &BTreeSet<usize>,
    classes: &[Carrier],
    class_rep: &[FaceId],
    uses: &BTreeMap<EdgeId, Vec<Use>>,
    class_of: &BTreeMap<FaceId, usize>,
    eps: f64,
    max_move: f64,
) -> Result<Fate, OperationsError> {
    // Distinct kept surfaces holding the vertex.
    let mut holding: Vec<usize> = Vec::new();
    for &c in at_classes.iter().chain(loop_classes) {
        if classes[c].holds(point, eps)
            && !holding
                .iter()
                .any(|&h| classes[h].same_surface(&classes[c], eps))
        {
            holding.push(c);
        }
    }
    if holding.len() >= 3 {
        return Ok(Fate::Stay);
    }
    let pinned = || {
        ambiguous(
            0,
            format!(
                "vertex {} must move but no kept edge leads it into the gap",
                vertex.index()
            ),
        )
    };
    // Kept edges between two different surfaces, and every distinct kept
    // edge.
    let mut cross: Vec<(EdgeId, [usize; 2])> = Vec::new();
    let mut distinct: Vec<EdgeId> = Vec::new();
    for &edge in kept_edges {
        if distinct.contains(&edge) {
            continue;
        }
        distinct.push(edge);
        let list = &uses[&edge];
        let (Some(&a), Some(&b)) = (class_of.get(&list[0].face), class_of.get(&list[1].face))
        else {
            continue;
        };
        if !classes[a].same_surface(&classes[b], eps) {
            cross.push((edge, [a, b]));
        }
    }
    let slides: Vec<(EdgeId, Vec<usize>)> = if cross.is_empty() {
        if holding.len() >= 2 {
            return Ok(Fate::Stay);
        }
        let [edge] = distinct.as_slice() else {
            return Err(pinned());
        };
        let list = &uses[edge];
        let own: Vec<usize> = list
            .iter()
            .filter_map(|u| class_of.get(&u.face).copied())
            .collect();
        vec![(*edge, own)]
    } else {
        cross
            .into_iter()
            .map(|(edge, pair)| (edge, pair.to_vec()))
            .collect()
    };
    let mut hits: Vec<Point3> = Vec::new();
    for (edge, own) in &slides {
        let data = topo.edge(*edge)?;
        if data.is_closed() {
            return Err(pinned());
        }
        let (start, end) = (
            topo.vertex(data.start())?.point(),
            topo.vertex(data.end())?.point(),
        );
        let Some(branch) = Branch::of_edge(data.curve(), start, end) else {
            return Err(pinned());
        };
        let sign = if data.end() == vertex { 1.0 } else { -1.0 };
        let at = branch.param(point);
        let reach = if branch.closed() { TAU } else { max_move };
        let mut seen: Vec<usize> = Vec::new();
        for &c in loop_classes {
            if own
                .iter()
                .any(|&o| classes[o].same_surface(&classes[c], eps))
                || seen
                    .iter()
                    .any(|&s| classes[s].same_surface(&classes[c], eps))
            {
                continue;
            }
            seen.push(c);
            let hit = carrier::first_hit(&branch, at, sign, reach, &classes[c], eps).map_err(
                |detail| {
                    unsupported(
                        class_rep[c],
                        classes[c].kind(),
                        format!(
                            "vertex {} slides along edge {}: {detail}",
                            vertex.index(),
                            edge.index()
                        ),
                    )
                },
            )?;
            if let Some((_, p)) = hit
                && (p - point).length() <= max_move
                && !hits.iter().any(|q| (*q - p).length() <= eps)
            {
                hits.push(p);
            }
        }
    }
    match hits.as_slice() {
        [p] => Ok(Fate::Move(*p)),
        [] if holding.len() >= 2 => Ok(Fate::Stay),
        [] => Err(ambiguous(
            0,
            format!(
                "the kept edges through vertex {} meet no kept face across the gap",
                vertex.index()
            ),
        )),
        many => Err(ambiguous(
            many.len(),
            format!(
                "the kept edges through vertex {} meet {} kept carriers at different points",
                vertex.index(),
                many.len()
            ),
        )),
    }
}

/// Whether three of `planes` are independent.
fn spans_three(classes: &[Carrier], planes: &[usize]) -> bool {
    let normal = |c: usize| classes[c].plane().map(|p| p.normal);
    for i in 0..planes.len() {
        for j in (i + 1)..planes.len() {
            for k in (j + 1)..planes.len() {
                let (Some(a), Some(b), Some(c)) =
                    (normal(planes[i]), normal(planes[j]), normal(planes[k]))
                else {
                    continue;
                };
                if a.dot(b.cross(c)).abs() >= MIN_PLANE_TRIPLE_DET {
                    return true;
                }
            }
        }
    }
    false
}

/// The best-conditioned pair of distinct planes among `planes`, and the
/// direction of their line.
fn spanning_pair(classes: &[Carrier], planes: &[usize]) -> Option<([usize; 2], Vec3)> {
    let normal = |c: usize| classes[c].plane().map(|p| p.normal);
    let mut best: Option<([usize; 2], Vec3, f64)> = None;
    for i in 0..planes.len() {
        for j in (i + 1)..planes.len() {
            let (Some(a), Some(b)) = (normal(planes[i]), normal(planes[j])) else {
                continue;
            };
            let cross = a.cross(b);
            let sine = cross.length();
            if sine >= MIN_SINE && best.is_none_or(|(_, _, s)| sine > s) {
                best = Some(([planes[i], planes[j]], cross * (1.0 / sine), sine));
            }
        }
    }
    best.map(|(pair, axis, _)| (pair, axis))
}

enum Unresolved {
    /// No corner and no meeting vertex along the line.
    None,
    /// Several corners at different points.
    Many(usize),
    /// The vertex must move, but a kept edge holds it.
    Pinned,
    /// The line meets a kept carrier with no closed form here.
    Unsupported(usize, String),
}

/// Where a junction ends up along its line.
fn resolve(
    junction: &Junction,
    all: &[Junction],
    classes: &[Carrier],
    loop_classes: &BTreeSet<usize>,
    eps: f64,
    max_move: f64,
) -> Result<Fate, Unresolved> {
    let origin = junction.point;
    // Directions along the line: the gap's when known; both otherwise, so a
    // vertex a kept edge pins still has its events read.
    let direction = junction.into_gap.unwrap_or(junction.axis);
    let both_ways = junction.into_gap.is_none();
    let mut meet: Option<f64> = None;
    for other in all {
        if other.vertex == junction.vertex || other.axis.cross(junction.axis).length() > MIN_SINE {
            continue;
        }
        let offset = other.point - origin;
        if offset.cross(junction.axis).length() > eps {
            continue;
        }
        let t = offset.dot(direction);
        let facing = match (junction.into_gap, other.into_gap) {
            (Some(ours), Some(theirs)) => ours.dot(theirs) < -0.5 && t > eps,
            // A pinned vertex on the line still stops a moving one.
            (Some(_), None) => t > eps,
            (None, _) => false,
        };
        if facing {
            meet = Some(meet.map_or(t, |m: f64| m.min(t)));
        }
    }
    let [first, second] = junction.planes;
    let (Some(p1), Some(p2)) = (classes[first].plane(), classes[second].plane()) else {
        return Err(Unresolved::Pinned);
    };
    let mut corners: Vec<(f64, Point3)> = Vec::new();
    let consider = |t: f64, point: Point3, corners: &mut Vec<(f64, Point3)>| {
        let reach = if both_ways { t.abs() } else { t };
        if reach <= eps || reach > max_move {
            return;
        }
        if meet.is_some_and(|m| t >= m - eps) {
            return;
        }
        if !corners.iter().any(|(_, p)| (*p - point).length() <= eps) {
            corners.push((t, point));
        }
    };
    for &class in loop_classes {
        match &classes[class] {
            Carrier::Plane(plane) => {
                if plane.normal.dot(direction).abs() < MIN_SINE {
                    continue;
                }
                let Some(point) = carrier::corner3([p1, p2, plane], origin) else {
                    continue;
                };
                let t = (point - origin).dot(direction);
                consider(t, point, &mut corners);
            }
            curved @ Carrier::Curved { .. } => {
                let line = Branch::Line {
                    point: origin,
                    direction,
                };
                let signs: &[f64] = if both_ways { &[1.0, -1.0] } else { &[1.0] };
                for &sign in signs {
                    let hit = carrier::first_hit(&line, 0.0, sign, max_move, curved, eps)
                        .map_err(|detail| Unresolved::Unsupported(class, detail))?;
                    if let Some((t, point)) = hit {
                        consider(t, point, &mut corners);
                    }
                }
            }
        }
    }
    match corners.as_slice() {
        [] if meet.is_some() || both_ways => Ok(Fate::Stay),
        [] => Err(Unresolved::None),
        [(_, point)] if !both_ways => Ok(Fate::Move(*point)),
        [_] => Err(Unresolved::Pinned),
        many => Err(Unresolved::Many(many.len())),
    }
}

/// Trace each class's boundary uses into cycles, merge faces of one class
/// that share a cycle, and order each face's cycles outer first.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn trace(
    classes: &[Carrier],
    class_of: &BTreeMap<FaceId, usize>,
    halves: &[Half],
    nodes: &[Node],
    touched: &BTreeSet<FaceId>,
    topo: &Topology,
    edges: &[ResultEdge],
    eps: f64,
) -> Result<Vec<Group>, OperationsError> {
    let mut groups = Vec::new();
    for (class, carrier) in classes.iter().enumerate() {
        let ours: Vec<usize> = (0..halves.len())
            .filter(|&h| halves[h].class == class)
            .collect();
        if ours.is_empty() {
            continue;
        }
        let mut out: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        let mut incoming: BTreeMap<usize, usize> = BTreeMap::new();
        for &h in &ours {
            out.entry(halves[h].from).or_default().push(h);
            *incoming.entry(halves[h].to).or_default() += 1;
        }
        // On a plane every vertex of the closed faces is passed once; on a
        // curved carrier faces may touch at a vertex (a pinch), and each
        // face's own boundary order decides.
        if carrier.plane().is_some() {
            for (&node, list) in &out {
                if list.len() != 1 || incoming.get(&node).copied().unwrap_or(0) != 1 {
                    return Err(ambiguous(
                        0,
                        format!(
                            "the closed faces of one plane meet themselves at a vertex ({} uses leave it)",
                            list.len()
                        ),
                    ));
                }
            }
        }
        for (&node, list) in &out {
            if incoming.get(&node).copied().unwrap_or(0) != list.len() {
                return Err(ambiguous(0, "a closed face's boundary does not close"));
            }
        }
        if incoming.keys().any(|node| !out.contains_key(node)) {
            return Err(ambiguous(0, "a closed face's boundary does not close"));
        }
        let mut used: BTreeSet<usize> = BTreeSet::new();
        let mut cycles: Vec<Vec<Half>> = Vec::new();
        for &start in &ours {
            if used.contains(&start) {
                continue;
            }
            let mut cycle = Vec::new();
            let mut at = start;
            loop {
                used.insert(at);
                cycle.push(halves[at]);
                let to = halves[at].to;
                let walked = halves[at]
                    .next
                    .filter(|&n| halves[n].class == class && halves[n].from == to);
                let next = if let Some(n) = walked {
                    n
                } else {
                    let open: Vec<usize> = out
                        .get(&to)
                        .into_iter()
                        .flatten()
                        .copied()
                        .filter(|&n| n == start || !used.contains(&n))
                        .collect();
                    match open.as_slice() {
                        [n] => *n,
                        _ if open.contains(&start) && open.len() > 1 => {
                            return Err(ambiguous(
                                open.len(),
                                "the closed faces of one carrier meet at a vertex whose order no kept boundary gives",
                            ));
                        }
                        [] => {
                            return Err(ambiguous(0, "a closed face's boundary does not close"));
                        }
                        many => {
                            return Err(ambiguous(
                                many.len(),
                                "the closed faces of one carrier meet at a vertex whose order no kept boundary gives",
                            ));
                        }
                    }
                };
                if next == start {
                    break;
                }
                if used.contains(&next) {
                    return Err(ambiguous(0, "a closed face's boundary does not close"));
                }
                at = next;
            }
            cycles.push(cycle);
        }
        // Faces sharing a cycle merge. A cycle of new edges alone (a face
        // whose whole boundary was wound, closed again by its neighbours)
        // belongs to the class's one face, if it has one.
        let faces: Vec<FaceId> = class_of
            .iter()
            .filter(|&(_, &c)| c == class)
            .map(|(&face, _)| face)
            .collect();
        let mut parent: Vec<usize> = (0..faces.len()).collect();
        let position = |face: FaceId| faces.iter().position(|&f| f == face);
        let mut cycle_face: Vec<Option<usize>> = Vec::with_capacity(cycles.len());
        for cycle in &cycles {
            let members: Vec<usize> = cycle
                .iter()
                .filter_map(|h| h.face.and_then(position))
                .collect();
            for &other in members.iter().skip(1) {
                let (ra, rb) = (root(&mut parent, members[0]), root(&mut parent, other));
                if ra != rb {
                    parent[ra.max(rb)] = ra.min(rb);
                }
            }
            cycle_face.push(members.first().copied());
        }
        let roots: BTreeSet<usize> = (0..faces.len())
            .map(|i| root(&mut parent, i))
            .collect_btree_set();
        let lone = match (roots.len(), roots.first()) {
            (1, Some(&only)) => Some(only),
            _ => None,
        };
        let mut owners: Vec<usize> = Vec::with_capacity(cycles.len());
        for face in cycle_face {
            match face.or(lone) {
                Some(face) => owners.push(face),
                None => {
                    return Err(ambiguous(
                        roots.len(),
                        "a closed region is bounded by new edges alone",
                    ));
                }
            }
        }
        let mut by_root: BTreeMap<usize, Group> = BTreeMap::new();
        for (index, &face) in faces.iter().enumerate() {
            let r = root(&mut parent, index);
            let group = by_root.entry(r).or_insert_with(|| Group {
                rep: face,
                members: Vec::new(),
                cycles: Vec::new(),
            });
            group.members.push(face);
            group.rep = group.rep.min(face);
        }
        for (cycle, &face) in cycles.into_iter().zip(&owners) {
            let r = root(&mut parent, face);
            if let Some(group) = by_root.get_mut(&r) {
                group.cycles.push(cycle);
            }
        }
        for mut group in by_root.into_values() {
            let mut outer: Vec<usize> = Vec::new();
            if let Some(plane) = carrier.plane() {
                for (index, cycle) in group.cycles.iter().enumerate() {
                    let area = winding(topo, nodes, edges, cycle, plane.normal)?;
                    if area > eps * eps {
                        outer.push(index);
                    } else if area > -eps * eps {
                        return Err(ambiguous(0, "a closed face's boundary encloses no area"));
                    }
                }
            } else {
                outer = (0..group.cycles.len())
                    .filter(|&i| group.cycles[i].iter().any(|h| h.outer))
                    .collect();
                if outer.is_empty() && group.cycles.len() == 1 {
                    outer.push(0);
                }
            }
            if outer.len() != 1 {
                return Err(ambiguous(
                    outer.len(),
                    format!(
                        "kept face {} would have {} outer boundaries",
                        group.rep.index(),
                        outer.len()
                    ),
                ));
            }
            group.cycles.swap(0, outer[0]);
            groups.push(group);
        }
    }
    // Every touched face must end in a group.
    let grouped: BTreeSet<FaceId> = groups
        .iter()
        .flat_map(|g| g.members.clone())
        .collect_btree_set();
    if let Some(face) = touched.iter().find(|f| !grouped.contains(f)) {
        return Err(ambiguous(
            0,
            format!("kept face {} has no boundary left", face.index()),
        ));
    }
    Ok(groups)
}

fn root(parent: &mut [usize], mut node: usize) -> usize {
    while parent[node] != node {
        parent[node] = parent[parent[node]];
        node = parent[node];
    }
    node
}

/// Twice the signed area a cycle encloses about `normal`.
fn winding(
    topo: &Topology,
    nodes: &[Node],
    edges: &[ResultEdge],
    cycle: &[Half],
    normal: Vec3,
) -> Result<f64, OperationsError> {
    let mut points: Vec<Point3> = Vec::new();
    for half in cycle {
        let edge = &edges[half.edge];
        // From the half's start up to (not including) its end, which is the
        // next half's start.
        if let Some(arc) = &edge.arc {
            let mut samples = arc.samples(CURVE_SAMPLES);
            if !half.forward {
                samples.reverse();
            }
            samples.pop();
            points.extend(samples);
            continue;
        }
        match edge.kind {
            EdgeKind::Kept(source) if !edge.line => {
                let mut samples =
                    crate::tessellate::sample_edge_fixed(topo, source, CURVE_SAMPLES)?;
                if !half.forward {
                    samples.reverse();
                }
                samples.pop();
                points.extend(samples);
            }
            _ => points.push(nodes[half.from].point),
        }
    }
    Ok(signed_area(&points, normal))
}

/// Join straight edges that meet at a vertex of only those two edges, on
/// the same two faces, in a line.
fn join_collinear(analysis: &mut Analysis, eps: f64) {
    loop {
        // Result face (group) of every use of every edge.
        let mut faces_of: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for (g, group) in analysis.groups.iter().enumerate() {
            for cycle in &group.cycles {
                for half in cycle {
                    faces_of.entry(half.edge).or_default().push(g);
                }
            }
        }
        let mut incident: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for (index, edge) in analysis.edges.iter().enumerate() {
            if !edge.alive {
                continue;
            }
            incident.entry(edge.a).or_default().push(index);
            if edge.b != edge.a {
                incident.entry(edge.b).or_default().push(index);
            }
        }
        let mut joined = false;
        for (&node, list) in &incident {
            let [first, second] = list.as_slice() else {
                continue;
            };
            let (e1, e2) = (&analysis.edges[*first], &analysis.edges[*second]);
            if !e1.line || !e2.line {
                continue;
            }
            if matches!(e1.kind, EdgeKind::Kept(_)) && matches!(e2.kind, EdgeKind::Kept(_)) {
                continue;
            }
            let (Some(f1), Some(f2)) = (faces_of.get(first), faces_of.get(second)) else {
                continue;
            };
            let (mut s1, mut s2) = (f1.clone(), f2.clone());
            s1.compact_sort_unstable();
            s2.compact_sort_unstable();
            if s1.len() != 2 || s1 != s2 || s1[0] == s1[1] {
                continue;
            }
            let far1 = if e1.a == node { e1.b } else { e1.a };
            let far2 = if e2.a == node { e2.b } else { e2.a };
            let p = analysis.nodes[node].point;
            let (u, v) = (
                analysis.nodes[far1].point - p,
                analysis.nodes[far2].point - p,
            );
            let (lu, lv) = (u.length(), v.length());
            if lu <= eps || lv <= eps || u.dot(v) > -(1.0 - 1e-12) * lu * lv {
                continue;
            }
            let chord = analysis.nodes[far2].point - analysis.nodes[far1].point;
            if (p - analysis.nodes[far1].point).cross(chord).length() > eps * chord.length() {
                continue;
            }
            let (first, second) = (*first, *second);
            let mut sources = analysis.edges[first].sources.clone();
            sources.extend(analysis.edges[second].sources.iter().copied());
            let mid = analysis.nodes[far1].point
                + (analysis.nodes[far2].point - analysis.nodes[far1].point) * 0.5;
            analysis.edges.push(ResultEdge {
                a: far1,
                b: far2,
                kind: EdgeKind::New,
                line: true,
                arc: None,
                mid,
                sources,
                alive: true,
                joined_into: None,
            });
            let index = analysis.edges.len() - 1;
            for old in [first, second] {
                analysis.edges[old].alive = false;
                analysis.edges[old].joined_into = Some(index);
            }
            analysis.nodes[node].alive = false;
            for group in &mut analysis.groups {
                for cycle in &mut group.cycles {
                    let n = cycle.len();
                    let Some(at) = (0..n).find(|&i| {
                        cycle[i].to == node && (cycle[i].edge == first || cycle[i].edge == second)
                    }) else {
                        continue;
                    };
                    let next = (at + 1) % n;
                    let (from, to) = (cycle[at].from, cycle[next].to);
                    cycle[at] = Half {
                        edge: index,
                        from,
                        to,
                        class: cycle[at].class,
                        face: None,
                        forward: from == far1,
                        next: None,
                        outer: cycle[at].outer || cycle[next].outer,
                    };
                    cycle.remove(next);
                }
            }
            joined = true;
            break;
        }
        if !joined {
            break;
        }
    }
}

/// Follow joins to the edge a result edge finally became.
fn final_edge(edges: &[ResultEdge], mut index: usize) -> Option<usize> {
    loop {
        let edge = &edges[index];
        if edge.alive {
            return Some(index);
        }
        index = edge.joined_into?;
    }
}

#[allow(clippy::too_many_lines)]
fn build(
    topo: &mut Topology,
    solid: SolidId,
    selected: &BTreeSet<FaceId>,
    analysis: &Analysis,
) -> Result<Closed, OperationsError> {
    let tol = Tolerance::new().linear;
    let lost = || DeleteFacesError::CheckFailed {
        route: "closure",
        reason: "the rebuilt body lost an entity in its copy".into(),
    };
    let mut work = Topology::new();
    let copied = copy_solid_between_with_entity_map(topo, &mut work, solid)?;
    let copy_vertex = |v: VertexId| copied.vertex_map.get(&v.index()).copied().ok_or_else(lost);
    let copy_edge = |e: EdgeId| copied.edge_map.get(&e.index()).copied().ok_or_else(lost);
    let copy_face = |f: FaceId| copied.face_map.get(&f.index()).copied().ok_or_else(lost);

    let mut node_vertex: Vec<Option<VertexId>> = vec![None; analysis.nodes.len()];
    for (index, node) in analysis.nodes.iter().enumerate() {
        if !node.alive {
            continue;
        }
        node_vertex[index] = Some(match node.keep {
            Some(vertex) => copy_vertex(vertex)?,
            None => work.add_vertex(Vertex::new(node.point, tol)),
        });
    }
    let mut edge_work: Vec<Option<EdgeId>> = vec![None; analysis.edges.len()];
    for (index, edge) in analysis.edges.iter().enumerate() {
        if !edge.alive {
            continue;
        }
        edge_work[index] = Some(match edge.kind {
            EdgeKind::Kept(source) => copy_edge(source)?,
            EdgeKind::Section(ref curve) => {
                let a = node_vertex[edge.a].ok_or_else(lost)?;
                let b = node_vertex[edge.b].ok_or_else(lost)?;
                let mut new = Edge::new(a, b, EdgeCurve::NurbsCurve((**curve).clone()));
                new.set_trim(Some(curve.domain()));
                work.add_edge(new)
            }
            EdgeKind::Recut(_) | EdgeKind::New => {
                let (Some(a), Some(b)) = (node_vertex[edge.a], node_vertex[edge.b]) else {
                    return Err(lost().into());
                };
                match &edge.arc {
                    Some(arc) => {
                        let mut new = Edge::new(a, b, arc.branch.edge_curve());
                        new.set_trim(Some((arc.start, arc.start + arc.sweep)));
                        work.add_edge(new)
                    }
                    None => work.add_edge(Edge::new(a, b, EdgeCurve::Line)),
                }
            }
        });
    }
    let mut result_face_of: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    for (&source, edit) in &analysis.untrim {
        let face = copy_face(source)?;
        let data = work.face(face)?;
        let mut outer = data.outer_wire();
        let mut inner = data.inner_wires().to_vec();
        match edit {
            TrimEdit::RemoveInner(omit) => {
                inner = inner
                    .into_iter()
                    .enumerate()
                    .filter_map(|(i, wire)| (!omit.contains(&i)).then_some(wire))
                    .collect();
            }
            TrimEdit::Bridge {
                kept,
                edge,
                forward,
            } => {
                let mut uses = Vec::with_capacity(kept.len() + 1);
                for oe in kept {
                    uses.push(OrientedEdge::new(copy_edge(oe.edge())?, oe.is_forward()));
                }
                uses.push(OrientedEdge::new(
                    edge_work[*edge].ok_or_else(lost)?,
                    *forward,
                ));
                outer = work.add_wire(Wire::new(uses, true)?);
            }
        }
        work.set_face_boundary_wires(face, outer, inner)?;
    }
    for group in &analysis.groups {
        // Cycles run the way the face's material turns; a reversed face
        // stores its wires the way its surface turns.
        let reversed = topo.face(group.rep)?.is_reversed();
        let mut wires = Vec::with_capacity(group.cycles.len());
        for cycle in &group.cycles {
            let mut oriented = Vec::with_capacity(cycle.len());
            for half in cycle {
                let id = edge_work[half.edge].ok_or_else(lost)?;
                oriented.push(OrientedEdge::new(id, half.forward != reversed));
            }
            if reversed {
                oriented.reverse();
            }
            wires.push(work.add_wire(Wire::new(oriented, true)?));
        }
        let face = copy_face(group.rep)?;
        work.set_face_boundary_wires(face, wires[0], wires[1..].to_vec())?;
        for &member in &group.members {
            result_face_of.insert(member, face);
        }
    }
    let reps: BTreeSet<FaceId> = analysis.groups.iter().map(|g| g.rep).collect_btree_set();
    let mut faces = Vec::new();
    for &face in &analysis.outer_faces {
        if selected.contains(&face) || (analysis.touched.contains(&face) && !reps.contains(&face)) {
            continue;
        }
        faces.push(copy_face(face)?);
    }
    let shell = work.add_shell(Shell::new(faces)?);
    let inner = work.solid(copied.solid)?.inner_shells().to_vec();
    let built = work.add_solid(Solid::new(shell, inner));

    let output = copy_solid_between_with_entity_map(&work, topo, built)?;
    let out_face = |f: FaceId| output.face_map.get(&f.index()).copied();
    let out_edge = |e: EdgeId| output.edge_map.get(&e.index()).copied();
    let out_vertex = |v: VertexId| output.vertex_map.get(&v.index()).copied();

    // Face history.
    let mut evolution = EvolutionMap::exact();
    let source_faces = remus_topology::explorer::solid_faces(topo, solid)?;
    for &face in &source_faces {
        if selected.contains(&face) {
            evolution.add_deleted(face.index());
            continue;
        }
        let work_face = match result_face_of.get(&face) {
            Some(&f) => f,
            None => copy_face(face)?,
        };
        let result = out_face(work_face).ok_or_else(lost)?;
        evolution.add_modified(face.index(), result.index());
    }

    // Edge and vertex history.
    let mut history: Vec<(EntityKey, Option<EntityKey>)> = Vec::new();
    for edge in remus_topology::explorer::solid_edges(topo, solid)? {
        let result_index = if let Some(&index) = analysis.kept_edge.get(&edge) {
            final_edge(&analysis.edges, index)
        } else if let Some(index) = analysis.wound_edge.get(&edge) {
            index.and_then(|i| final_edge(&analysis.edges, i))
        } else {
            None
        };
        let target =
            if analysis.kept_edge.contains_key(&edge) || analysis.wound_edge.contains_key(&edge) {
                result_index.and_then(|i| edge_work[i]).and_then(out_edge)
            } else if edge_is_deleted(topo, edge, selected, &analysis.outer_faces)? {
                None
            } else {
                out_edge(copy_edge(edge)?)
            };
        history.push((
            EntityKey::edge(edge.index()),
            target.map(|e| EntityKey::edge(e.index())),
        ));
    }
    let mut vertex_target: BTreeMap<VertexId, Option<VertexId>> = BTreeMap::new();
    for (index, node) in analysis.nodes.iter().enumerate() {
        let target = node_vertex[index].and_then(out_vertex);
        for &origin in &node.origins {
            vertex_target.insert(origin, target);
        }
    }
    for vertex in remus_topology::explorer::solid_vertices(topo, solid)? {
        let target = if let Some(target) = vertex_target.get(&vertex) {
            *target
        } else if analysis.node_of.contains_key(&vertex)
            || vertex_is_deleted(
                topo,
                vertex,
                selected,
                &analysis.outer_faces,
                &analysis.touched,
            )?
        {
            None
        } else {
            out_vertex(copy_vertex(vertex)?)
        };
        history.push((
            EntityKey::vertex(vertex.index()),
            target.map(|v| EntityKey::vertex(v.index())),
        ));
    }
    history.compact_sort_unstable();
    Ok(Closed {
        solid: output.solid,
        evolution,
        boundary_history: history,
    })
}

/// Whether every face of the outer shell using `edge` is deleted.
fn edge_is_deleted(
    topo: &Topology,
    edge: EdgeId,
    selected: &BTreeSet<FaceId>,
    outer: &[FaceId],
) -> Result<bool, OperationsError> {
    let mut used = false;
    for &face in outer {
        let data = topo.face(face)?;
        for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
            if topo.wire(wire)?.edges().iter().any(|oe| oe.edge() == edge) {
                if !selected.contains(&face) {
                    return Ok(false);
                }
                used = true;
            }
        }
    }
    Ok(used)
}

/// Whether `vertex` is on deleted faces of the outer shell and on no face
/// the result keeps unchanged.
fn vertex_is_deleted(
    topo: &Topology,
    vertex: VertexId,
    selected: &BTreeSet<FaceId>,
    outer: &[FaceId],
    touched: &BTreeSet<FaceId>,
) -> Result<bool, OperationsError> {
    let mut on_outer = false;
    for &face in outer {
        if remus_topology::explorer::face_vertices(topo, face)?.contains(&vertex) {
            on_outer = true;
            if !selected.contains(&face) && !touched.contains(&face) {
                return Ok(false);
            }
        }
    }
    Ok(on_outer)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use super::*;
    use crate::delete_faces::carrier::Plane;

    fn plane(normal: [f64; 3], anchor: [f64; 3]) -> Plane {
        Plane {
            normal: Vec3::new(normal[0], normal[1], normal[2])
                .normalize()
                .unwrap(),
            anchor: Point3::new(anchor[0], anchor[1], anchor[2]),
        }
    }

    #[test]
    fn corner_of_three_planes_far_from_the_origin() {
        let base = 1e6;
        let x = plane([1.0, 0.0, 0.0], [base + 3.0, 0.0, 0.0]);
        let y = plane([0.0, 1.0, 0.0], [0.0, base - 5.0, 0.0]);
        let z = plane([0.0, 0.0, -1.0], [0.0, 0.0, base + 7.0]);
        let origin = Point3::new(base, base, base);
        let p = carrier::corner3([&x, &y, &z], origin).unwrap();
        assert!((p - Point3::new(base + 3.0, base - 5.0, base + 7.0)).length() < 1e-9);
    }

    #[test]
    fn parallel_planes_have_no_corner() {
        let a = plane([0.0, 0.0, 1.0], [0.0, 0.0, 1.0]);
        let b = plane([0.0, 0.0, 1.0], [0.0, 0.0, 2.0]);
        let c = plane([1.0, 0.0, 0.0], [0.0, 0.0, 0.0]);
        assert!(carrier::corner3([&a, &b, &c], Point3::new(0.0, 0.0, 0.0)).is_none());
    }

    #[test]
    fn classes_tell_sides_apart() {
        let up = plane([0.0, 0.0, 1.0], [5.0, 3.0, 2.0]);
        let up_elsewhere = plane([0.0, 0.0, 1.0], [-9.0, 1.0, 2.0]);
        let down = plane([0.0, 0.0, -1.0], [5.0, 3.0, 2.0]);
        let higher = plane([0.0, 0.0, 1.0], [5.0, 3.0, 2.001]);
        assert!(up.same_class(&up_elsewhere, 1e-7));
        assert!(!up.same_class(&down, 1e-7));
        assert!(up.coplanar(&down, 1e-7));
        assert!(!up.same_class(&higher, 1e-7));
    }

    #[test]
    fn rank_of_kept_planes() {
        let classes = [
            Carrier::Plane(plane([1.0, 0.0, 0.0], [0.0; 3])),
            Carrier::Plane(plane([0.0, 1.0, 0.0], [0.0; 3])),
            Carrier::Plane(plane([0.0, 0.0, 1.0], [0.0; 3])),
            Carrier::Plane(plane([1.0, 1.0, 0.0], [0.0; 3])),
        ];
        assert!(spans_three(&classes, &[0, 1, 2]));
        assert!(!spans_three(&classes, &[0, 1, 3]));
        let (pair, axis) = spanning_pair(&classes, &[0, 1]).unwrap();
        assert_eq!(pair, [0, 1]);
        assert!((axis.dot(Vec3::new(0.0, 0.0, 1.0)).abs() - 1.0).abs() < 1e-12);
    }

    /// A box's top face alone: the four sides run on past it parallel to
    /// each other, so nothing closes the gap.
    #[test]
    fn a_box_top_has_no_closure() {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();
        let top = remus_topology::explorer::solid_faces(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|&face| {
                remus_topology::explorer::face_vertices(&topo, face)
                    .unwrap()
                    .into_iter()
                    .all(|v| topo.vertex(v).unwrap().point().z() > 3.9)
            })
            .unwrap();
        let selected: BTreeSet<FaceId> = std::iter::once(top).collect();
        let error = close(&mut topo, solid, &selected).err().unwrap();
        assert!(
            matches!(
                error,
                OperationsError::DeleteFaces(DeleteFacesError::AmbiguousClosure { .. })
            ),
            "{error}"
        );
    }
}
