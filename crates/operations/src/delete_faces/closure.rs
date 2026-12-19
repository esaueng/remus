//! The general closure for planar kept neighbours.
//!
//! The gap the deleted faces leave is closed from the kept faces around it,
//! each grown within its own plane:
//!
//! 1. **Wound.** The edges between deleted and kept faces, chained into
//!    loops in the direction their kept faces use them. A loop that passes a
//!    vertex twice, or does not close, is refused.
//! 2. **Classes.** Kept faces around the wound grouped by carrier: one plane
//!    and one outward side.
//! 3. **Vertices.** A wound vertex no kept edge reaches disappears with the
//!    deleted faces. One on three independent kept planes stays. One on two
//!    (the line where its kept faces meet) moves along that line into the gap
//!    until the line meets another kept carrier of its loop, or stays when it
//!    first meets another wound vertex coming the other way along the same
//!    line (the two faces of one class on either side of a slot join between
//!    them). Every corner the line meets before that is enumerated: zero or
//!    several are refused, never chosen among.
//! 4. **Edges.** Between consecutive surviving vertices of a loop, the run of
//!    wound edges of one kept face is replaced by the straight edge between
//!    their new positions, shared with the one other kept class whose plane
//!    holds both ends; it collapses when the ends meet; it is absorbed when
//!    no other class holds both ends (the face then grows across the gap and
//!    joins a face of its own class on the far side). Several such classes
//!    are refused.
//! 5. **Rewrite.** Each class's kept and new edges are traced into cycles;
//!    faces of one class that share a cycle merge, and each face takes the
//!    one cycle that winds positively about its outward normal as its outer
//!    wire and the rest as holes. Straight edges meeting at a vertex of two
//!    edges on the same two faces in a line are joined. The result is built
//!    on a private arena and copied into the caller's.
//!
//! Anything outside this (a curved kept face, a curved kept edge that would
//! be re-trimmed, a closure the classes do not agree on) is refused with a
//! typed reason; nothing is written to the caller's arena before the result
//! is complete.

use std::collections::{BTreeMap, BTreeSet};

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

/// Smallest `|n₁ × n₂|` of unit normals read as two distinct planes, and
/// smallest `|n · d|` of a plane's normal and a line's direction read as the
/// line crossing the plane.
const MIN_SINE: f64 = 1e-6;

/// Largest `1 - n₁ · n₂` of unit normals read as one direction.
const SAME_DIRECTION: f64 = 1e-9;

/// Samples per curved edge when a cycle's winding is read.
const CURVE_SAMPLES: usize = 16;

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

/// A kept face's plane: its outward unit normal and a point of the face.
#[derive(Debug, Clone, Copy)]
struct Carrier {
    normal: Vec3,
    anchor: Point3,
}

impl Carrier {
    fn offset(&self, point: Point3) -> f64 {
        self.normal.dot(point - self.anchor)
    }

    fn holds(&self, point: Point3, eps: f64) -> bool {
        self.offset(point).abs() <= eps
    }

    /// The same plane, either side.
    fn coplanar(&self, other: &Self, eps: f64) -> bool {
        1.0 - self.normal.dot(other.normal).abs() <= SAME_DIRECTION && self.holds(other.anchor, eps)
    }

    /// The same plane and the same outward side.
    fn same_class(&self, other: &Self, eps: f64) -> bool {
        1.0 - self.normal.dot(other.normal) <= SAME_DIRECTION && self.holds(other.anchor, eps)
    }
}

/// The corner of three planes, solved relative to `origin`.
fn corner(planes: [&Carrier; 3], origin: Point3) -> Option<Point3> {
    let [a, b, c] = planes;
    let bc = b.normal.cross(c.normal);
    let det = a.normal.dot(bc);
    if det.abs() < MIN_PLANE_TRIPLE_DET {
        return None;
    }
    let (da, db, dc) = (
        a.normal.dot(a.anchor - origin),
        b.normal.dot(b.anchor - origin),
        c.normal.dot(c.anchor - origin),
    );
    let ca = c.normal.cross(a.normal);
    let ab = a.normal.cross(b.normal);
    let v = (bc * da + ca * db + ab * dc) * (1.0 / det);
    Some(origin + v)
}

/// One use of an edge by a face of the outer shell.
#[derive(Debug, Clone, Copy)]
struct Use {
    face: FaceId,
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
}

/// Where a wound vertex ends up.
#[derive(Debug, Clone, Copy)]
enum Fate {
    /// No kept edge reaches it: it goes with the deleted faces.
    Vanish,
    /// It stays where it is.
    Stay,
    /// It moves to this corner.
    Move(Point3),
}

/// A wound vertex on exactly two kept planes, and the direction from its
/// kept edges into the gap along their line.
#[derive(Debug, Clone, Copy)]
struct Junction {
    vertex: VertexId,
    point: Point3,
    planes: [usize; 2],
    axis: Vec3,
    into_gap: Option<Vec3>,
    lp: usize,
}

/// How a run of wound edges of one kept face is replaced.
#[derive(Debug, Clone)]
enum RunFate {
    /// Its ends meet: no edge remains.
    Collapsed,
    /// The face grows across the gap: no edge remains here.
    Absorbed,
    /// A straight edge between the new ends, shared with this class.
    Edge {
        from: usize,
        to: usize,
        across: usize,
    },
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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum EdgeKind {
    /// A source edge carried with both ends where they were.
    Kept(EdgeId),
    /// A straight source edge whose ends moved.
    Recut(EdgeId),
    /// A straight edge the closure adds (or a join of several).
    New,
}

/// An edge of the result.
#[derive(Debug, Clone)]
struct ResultEdge {
    a: usize,
    b: usize,
    kind: EdgeKind,
    line: bool,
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
    forward: bool,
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
                    forward: oe.is_forward(),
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
    let wound_set: BTreeSet<EdgeId> = wounds.iter().map(|w| w.edge).collect();
    let wound_vertices: BTreeSet<VertexId> = wounds.iter().map(|w| w.from).collect();

    // Touched kept faces: those with a wound edge or a wound vertex. Every
    // one is rebuilt, so every one must be planar.
    let mut touched: BTreeSet<FaceId> = wounds.iter().map(|w| w.kept).collect();
    for vertex in &wound_vertices {
        for face in vertex_faces.get(vertex).into_iter().flatten() {
            if !selected.contains(face) {
                touched.insert(*face);
            }
        }
    }
    let mut classes: Vec<Carrier> = Vec::new();
    let mut class_of: BTreeMap<FaceId, usize> = BTreeMap::new();
    let mut scale = 0.0_f64;
    for w in &wounds {
        let p = topo.vertex(w.from)?.point();
        scale = scale.max(p.x().abs()).max(p.y().abs()).max(p.z().abs());
    }
    // A length tolerance for "on a plane" and "the same point": the kernel's
    // linear tolerance plus the rounding of coordinates where the part lies.
    let eps = tol.linear + 64.0 * f64::EPSILON * scale;
    for &face in &touched {
        let data = topo.face(face)?;
        let FaceSurface::Plane { normal, .. } = data.surface() else {
            return Err(unsupported(face, data.surface().type_tag(), ""));
        };
        let normal = normal.normalize()?;
        let normal = if data.is_reversed() { -normal } else { normal };
        let first = topo
            .wire(data.outer_wire())?
            .edges()
            .first()
            .copied()
            .ok_or_else(|| ambiguous(0, format!("kept face {} has no boundary", face.index())))?;
        let anchor = topo
            .vertex(first.oriented_start(topo.edge(first.edge())?))?
            .point();
        let carrier = Carrier { normal, anchor };
        let class = if let Some(found) = classes.iter().position(|c| c.same_class(&carrier, eps)) {
            found
        } else {
            classes.push(carrier);
            classes.len() - 1
        };
        class_of.insert(face, class);
    }

    // Chain the wound into loops.
    let mut outgoing: BTreeMap<VertexId, usize> = BTreeMap::new();
    for (index, w) in wounds.iter().enumerate() {
        if outgoing.insert(w.from, index).is_some() {
            return Err(ambiguous(
                0,
                format!(
                    "the gap's boundary passes vertex {} more than once",
                    w.from.index()
                ),
            ));
        }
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
            let Some(&next) = outgoing.get(&wounds[at].to) else {
                return Err(ambiguous(
                    0,
                    format!(
                        "the gap's boundary does not close at vertex {}",
                        wounds[at].to.index()
                    ),
                ));
            };
            if next == start {
                break;
            }
            if visited[next] {
                return Err(ambiguous(0, "the gap's boundary does not form loops"));
            }
            at = next;
        }
        loops.push(cycle);
    }
    // Loops bounding one edge-connected component of the deleted faces
    // bound one gap (a ring has two): a kept face of any of them may close
    // a vertex of another.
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
    let mut component_classes: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
    let mut loop_component: Vec<usize> = Vec::with_capacity(loops.len());
    for cycle in &loops {
        let component = position(wounds[cycle[0]].deleted).map_or(0, |i| root(&mut parent, i));
        loop_component.push(component);
        component_classes
            .entry(component)
            .or_default()
            .extend(cycle.iter().map(|&i| class_of[&wounds[i].kept]));
    }
    let loop_classes: Vec<BTreeSet<usize>> = loop_component
        .iter()
        .map(|component| component_classes[component].clone())
        .collect();

    // The span of the deleted patch bounds how far a corner may move.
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

    // Vertex fates: first the junctions' lines, then their events.
    let mut fates: BTreeMap<VertexId, Fate> = BTreeMap::new();
    let mut junctions: Vec<Junction> = Vec::new();
    for (lp, cycle) in loops.iter().enumerate() {
        for (k, &index) in cycle.iter().enumerate() {
            let outgoing = wounds[index];
            let incoming = wounds[cycle[(k + cycle.len() - 1) % cycle.len()]];
            let vertex = outgoing.from;
            let point = topo.vertex(vertex)?.point();
            let kept_edges = kept_at.get(&vertex).cloned().unwrap_or_default();
            if kept_edges.is_empty() {
                if incoming.kept != outgoing.kept {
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
                fates.insert(vertex, Fate::Vanish);
                continue;
            }
            let planes: Vec<usize> = vertex_faces
                .get(&vertex)
                .into_iter()
                .flatten()
                .filter(|face| !selected.contains(face))
                .map(|face| class_of[face])
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect();
            if spans_three(&classes, &planes) {
                fates.insert(vertex, Fate::Stay);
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
            Err(Unresolved::None) => {
                let deleted: BTreeSet<usize> = vertex_faces
                    .get(&junction.vertex)
                    .into_iter()
                    .flatten()
                    .filter(|face| selected.contains(face))
                    .map(|face| face.index())
                    .collect();
                let curved = vertex_faces
                    .get(&junction.vertex)
                    .into_iter()
                    .flatten()
                    .filter(|face| selected.contains(face))
                    .any(|face| {
                        topo.face(*face)
                            .is_ok_and(|data| !matches!(data.surface(), FaceSurface::Plane { .. }))
                    });
                let reason = format!(
                    "the line through vertex {} meets no kept face across the gap",
                    junction.vertex.index()
                );
                return Err(if curved {
                    DeleteFacesError::BlendConsumedFace {
                        faces: deleted.into_iter().collect(),
                        reason,
                    }
                    .into()
                } else {
                    ambiguous(0, reason)
                });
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
        fates.insert(junction.vertex, fate);
    }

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

    // Kept edges of touched faces, and the class boundary uses they carry.
    let mut edges: Vec<ResultEdge> = Vec::new();
    let mut kept_edge: BTreeMap<EdgeId, usize> = BTreeMap::new();
    let mut halves: Vec<Half> = Vec::new();
    for &face in &touched {
        let class = class_of[&face];
        let data = topo.face(face)?;
        for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
            for oe in topo.wire(wire)?.edges() {
                let edge = oe.edge();
                if wound_set.contains(&edge) {
                    continue;
                }
                let index = if let Some(&index) = kept_edge.get(&edge) {
                    index
                } else {
                    let e = topo.edge(edge)?;
                    let (a, b) = (node_of[&e.start()], node_of[&e.end()]);
                    let line = matches!(e.curve(), EdgeCurve::Line);
                    let unchanged =
                        nodes[a].keep == Some(e.start()) && nodes[b].keep == Some(e.end());
                    if !unchanged && !line {
                        return Err(unsupported(
                            face,
                            "curved edge",
                            format!(
                                "the closure would re-trim curved edge {} of kept face {}",
                                edge.index(),
                                face.index()
                            ),
                        ));
                    }
                    let collapsed = line && a == b;
                    edges.push(ResultEdge {
                        a,
                        b,
                        kind: if unchanged {
                            EdgeKind::Kept(edge)
                        } else {
                            EdgeKind::Recut(edge)
                        },
                        line,
                        sources: vec![edge],
                        alive: !collapsed,
                        joined_into: None,
                    });
                    kept_edge.insert(edge, edges.len() - 1);
                    edges.len() - 1
                };
                if !edges[index].alive {
                    continue;
                }
                let e = topo.edge(edge)?;
                halves.push(Half {
                    edge: index,
                    from: node_of[&oe.oriented_start(e)],
                    to: node_of[&oe.oriented_end(e)],
                    class,
                    face: Some(face),
                    forward: oe.is_forward(),
                });
            }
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
        let mut k = 0;
        while k < n {
            let start = cycle[(first + k) % n];
            let face = wounds[start].kept;
            let mut run_edges = vec![wounds[start].edge];
            k += 1;
            while k < n && !survives(wounds[cycle[(first + k) % n]].from) {
                let index = cycle[(first + k) % n];
                if wounds[index].kept != face {
                    return Err(ambiguous(0, "a run of the gap's boundary changes face"));
                }
                run_edges.push(wounds[index].edge);
                k += 1;
            }
            let end_vertex = wounds[cycle[(first + k + n - 1) % n]].to;
            let (from, to) = (node_of[&wounds[start].from], node_of[&end_vertex]);
            let fate = if from == to {
                RunFate::Collapsed
            } else {
                let own = class_of[&face];
                let across: Vec<usize> = loop_classes[lp]
                    .iter()
                    .copied()
                    .filter(|&c| {
                        c != own
                            && !classes[c].coplanar(&classes[own], eps)
                            && classes[c].holds(nodes[from].point, eps)
                            && classes[c].holds(nodes[to].point, eps)
                    })
                    .collect();
                match across.as_slice() {
                    [] => RunFate::Absorbed,
                    [across] => RunFate::Edge {
                        from,
                        to,
                        across: *across,
                    },
                    many => {
                        return Err(ambiguous(
                            many.len(),
                            format!(
                                "the new edge of kept face {} lies on {} other kept planes",
                                face.index(),
                                many.len()
                            ),
                        ));
                    }
                }
            };
            runs.push(Run {
                face,
                edges: run_edges,
                fate,
            });
        }
    }

    // New edges from the runs, each agreed by the two classes it separates.
    let mut wound_edge: BTreeMap<EdgeId, Option<usize>> = BTreeMap::new();
    let mut new_edge: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    for run in &runs {
        let RunFate::Edge { from, to, across } = run.fate else {
            for &edge in &run.edges {
                wound_edge.insert(edge, None);
            }
            continue;
        };
        let own = class_of[&run.face];
        let key = (from.min(to), from.max(to));
        if edges
            .iter()
            .any(|e| e.alive && (e.a.min(e.b), e.a.max(e.b)) == key && e.kind != EdgeKind::New)
        {
            return Err(ambiguous(
                2,
                format!(
                    "the new edge of kept face {} doubles a kept edge",
                    run.face.index()
                ),
            ));
        }
        let index = if let Some(&index) = new_edge.get(&key) {
            let ours: BTreeSet<(usize, usize, usize)> = halves
                .iter()
                .filter(|h| h.edge == index)
                .map(|h| (h.class, h.from, h.to))
                .collect();
            let wanted: BTreeSet<(usize, usize, usize)> =
                [(own, from, to), (across, to, from)].into_iter().collect();
            if ours != wanted {
                return Err(ambiguous(
                    2,
                    format!(
                        "kept faces disagree on the new edge of kept face {}",
                        run.face.index()
                    ),
                ));
            }
            edges[index].sources.extend(run.edges.iter().copied());
            index
        } else {
            edges.push(ResultEdge {
                a: from,
                b: to,
                kind: EdgeKind::New,
                line: true,
                sources: run.edges.clone(),
                alive: true,
                joined_into: None,
            });
            let index = edges.len() - 1;
            new_edge.insert(key, index);
            halves.push(Half {
                edge: index,
                from,
                to,
                class: own,
                face: None,
                forward: true,
            });
            halves.push(Half {
                edge: index,
                from: to,
                to: from,
                class: across,
                face: None,
                forward: false,
            });
            index
        };
        for &edge in &run.edges {
            wound_edge.insert(edge, Some(index));
        }
    }

    let groups = trace(
        &classes, &class_of, &halves, &nodes, &touched, topo, &edges, eps,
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
    };
    join_collinear(&mut analysis, eps);
    Ok(analysis)
}

/// Whether three of `planes` are independent.
fn spans_three(classes: &[Carrier], planes: &[usize]) -> bool {
    for i in 0..planes.len() {
        for j in (i + 1)..planes.len() {
            for k in (j + 1)..planes.len() {
                let (a, b, c) = (
                    classes[planes[i]].normal,
                    classes[planes[j]].normal,
                    classes[planes[k]].normal,
                );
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
    let mut best: Option<([usize; 2], Vec3, f64)> = None;
    for i in 0..planes.len() {
        for j in (i + 1)..planes.len() {
            let cross = classes[planes[i]].normal.cross(classes[planes[j]].normal);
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
    let mut corners: Vec<(f64, Point3)> = Vec::new();
    for &class in loop_classes {
        if classes[class].normal.dot(direction).abs() < MIN_SINE {
            continue;
        }
        let Some(point) = corner([&classes[first], &classes[second], &classes[class]], origin)
        else {
            continue;
        };
        let t = (point - origin).dot(direction);
        let reach = if both_ways { t.abs() } else { t };
        if reach <= eps || reach > max_move {
            continue;
        }
        if meet.is_some_and(|m| t >= m - eps) {
            continue;
        }
        if !corners.iter().any(|(_, p)| (*p - point).length() <= eps) {
            corners.push((t, point));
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
#[allow(clippy::too_many_arguments)]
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
        let ours: Vec<&Half> = halves.iter().filter(|h| h.class == class).collect();
        let mut out: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        let mut incoming: BTreeMap<usize, usize> = BTreeMap::new();
        for (index, half) in ours.iter().enumerate() {
            out.entry(half.from).or_default().push(index);
            *incoming.entry(half.to).or_default() += 1;
        }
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
        if incoming.keys().any(|node| !out.contains_key(node)) {
            return Err(ambiguous(0, "a closed face's boundary does not close"));
        }
        let mut used = vec![false; ours.len()];
        let mut cycles: Vec<Vec<Half>> = Vec::new();
        for start in 0..ours.len() {
            if used[start] {
                continue;
            }
            let mut cycle = Vec::new();
            let mut at = start;
            while !used[at] {
                used[at] = true;
                cycle.push(*ours[at]);
                at = out[&ours[at].to][0];
            }
            if at != start {
                return Err(ambiguous(0, "a closed face's boundary does not close"));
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
        let roots: BTreeSet<usize> = (0..faces.len()).map(|i| root(&mut parent, i)).collect();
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
            for (index, cycle) in group.cycles.iter().enumerate() {
                let area = winding(topo, nodes, edges, cycle, carrier.normal)?;
                if area > eps * eps {
                    outer.push(index);
                } else if area > -eps * eps {
                    return Err(ambiguous(0, "a closed face's boundary encloses no area"));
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
    let grouped: BTreeSet<FaceId> = groups.iter().flat_map(|g| g.members.clone()).collect();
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
        match edge.kind {
            EdgeKind::Kept(source) if !edge.line => {
                // From the half's start up to (not including) its end, which
                // is the next half's start.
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
    let Some(&origin) = points.first() else {
        return Ok(0.0);
    };
    let mut area = Vec3::new(0.0, 0.0, 0.0);
    for i in 0..points.len() {
        let (a, b) = (points[i] - origin, points[(i + 1) % points.len()] - origin);
        area += a.cross(b);
    }
    Ok(area.dot(normal))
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
            analysis.edges.push(ResultEdge {
                a: far1,
                b: far2,
                kind: EdgeKind::New,
                line: true,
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
            EdgeKind::Recut(_) | EdgeKind::New => {
                let (Some(a), Some(b)) = (node_vertex[edge.a], node_vertex[edge.b]) else {
                    return Err(lost().into());
                };
                work.add_edge(Edge::new(a, b, EdgeCurve::Line))
            }
        });
    }
    let mut result_face_of: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    for group in &analysis.groups {
        let mut wires = Vec::with_capacity(group.cycles.len());
        for cycle in &group.cycles {
            let mut oriented = Vec::with_capacity(cycle.len());
            for half in cycle {
                let edge = &analysis.edges[half.edge];
                let id = edge_work[half.edge].ok_or_else(lost)?;
                let forward = match edge.kind {
                    EdgeKind::Kept(_) | EdgeKind::Recut(_) if half.face.is_some() => half.forward,
                    _ => half.from == edge.a,
                };
                oriented.push(OrientedEdge::new(id, forward));
            }
            wires.push(work.add_wire(Wire::new(oriented, true)?));
        }
        let face = copy_face(group.rep)?;
        work.set_face_boundary_wires(face, wires[0], wires[1..].to_vec())?;
        for &member in &group.members {
            result_face_of.insert(member, face);
        }
    }
    let reps: BTreeSet<FaceId> = analysis.groups.iter().map(|g| g.rep).collect();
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

    fn plane(normal: [f64; 3], anchor: [f64; 3]) -> Carrier {
        Carrier {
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
        let p = corner([&x, &y, &z], origin).unwrap();
        assert!((p - Point3::new(base + 3.0, base - 5.0, base + 7.0)).length() < 1e-9);
    }

    #[test]
    fn parallel_planes_have_no_corner() {
        let a = plane([0.0, 0.0, 1.0], [0.0, 0.0, 1.0]);
        let b = plane([0.0, 0.0, 1.0], [0.0, 0.0, 2.0]);
        let c = plane([1.0, 0.0, 0.0], [0.0, 0.0, 0.0]);
        assert!(corner([&a, &b, &c], Point3::new(0.0, 0.0, 0.0)).is_none());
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
            plane([1.0, 0.0, 0.0], [0.0; 3]),
            plane([0.0, 1.0, 0.0], [0.0; 3]),
            plane([0.0, 0.0, 1.0], [0.0; 3]),
            plane([1.0, 1.0, 0.0], [0.0; 3]),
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
