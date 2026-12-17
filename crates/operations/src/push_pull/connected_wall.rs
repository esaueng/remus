//! A cylindrical wall stored as several faces, and the pipe tee two such
//! walls form.
//!
//! A STEP import or a boolean can store one cylindrical wall as several
//! faces: the run of an imported pipe tee is four patches, split along
//! rulings and ending on the branch. [`connected_wall`] gathers the faces
//! reachable from a seed face across shared edges whose faces lie on the same
//! cylinder (one axis line, one radius) with the same material side, and
//! sorts every edge bounding the group by what it meets: a sibling seam
//! between two of its faces, a cap on a plane square to the axis, a side on a
//! plane along it, or a crossing with a perpendicular cylinder whose axis
//! meets its own. Any other neighbour (a blend, a cone, an oblique plane or
//! cylinder, a coaxial wall of another radius or side) leaves the wall
//! unrecognized.
//!
//! [`pipe_tee`] pairs a wall with the one wall it crosses: two walls of one
//! material side, on perpendicular axes that meet, one (the run) reaching
//! past the other's axis on both sides and the other (the branch) standing on
//! one side of the run's axis. It orders their radii (run larger, equal,
//! branch larger), chains the crossing edges, finds the two tangent
//! junctions equal radii have, and reads the branch's foot from what the
//! boundary represents: buried in the run when the run is larger (the
//! branch's end inside the run is not part of the boundary, so it is never
//! reported), the two junctions at equal radii, and the foot plane through
//! the run's axis when the branch is larger.
//!
//! Nothing here intersects geometry. Every test reads the stored carriers,
//! edges and vertices, and compares lengths within the linear tolerance, or
//! within a vertex's own tolerance where that is looser.

use std::collections::{BTreeMap, BTreeSet};

use remus_math::surfaces::CylindricalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::adjacency::AdjacencyIndex;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::vertex::VertexId;
use remus_topology::wire::OrientedEdge;

use super::Concavity;

/// One edge bounding a [`ConnectedWall`] and the face across it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct WallContact {
    /// The bounding edge.
    pub(super) edge: EdgeId,
    /// The wall's face that uses the edge.
    pub(super) wall_face: FaceId,
    /// The face across the edge, outside the wall.
    pub(super) neighbour: FaceId,
}

/// Faces of one solid lying on one cylinder with one material side, joined
/// across shared edges, and the edges bounding them sorted by what they meet.
#[derive(Debug, Clone)]
pub(super) struct ConnectedWall {
    /// The wall's faces, in ascending handle order. The seed face is one.
    pub(super) faces: Vec<FaceId>,
    /// The seed face's carrier. Every face's carrier lies on the same
    /// cylinder within the linear tolerance; frames and origins may differ.
    pub(super) cylinder: CylindricalSurface,
    /// Which side of the cylinder holds the material.
    pub(super) concavity: Concavity,
    /// Edges between two of the wall's faces, or used twice by one face (a
    /// periodic seam), in ascending handle order.
    pub(super) seams: Vec<EdgeId>,
    /// Circles (or arcs) of the wall's own radius about its axis, shared with
    /// a plane square to the axis.
    pub(super) caps: Vec<WallContact>,
    /// Rulings shared with a plane along the axis.
    pub(super) sides: Vec<WallContact>,
    /// Edges shared with a cylinder whose axis is perpendicular to this
    /// wall's and meets it.
    pub(super) crossings: Vec<WallContact>,
}

/// How the radii of a [`PipeTee`]'s two walls compare.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum RadiusOrder {
    /// The run's radius exceeds the branch's by more than the tolerance.
    RunLarger,
    /// The radii agree within the linear tolerance.
    Equal,
    /// The branch's radius exceeds the run's by more than the tolerance.
    BranchLarger,
}

/// Which wall of a [`PipeTee`] a face belongs to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum TeePipe {
    /// The wall reaching past the other's axis on both sides.
    Run,
    /// The wall standing on one side of the run's axis.
    Branch,
}

/// Where a [`PipeTee`]'s branch ends at the run, as its boundary represents.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) enum BranchFoot {
    /// The run is larger: the branch wall ends on one closed crossing chain,
    /// and its end inside the run is not part of the boundary.
    Buried,
    /// The radii are equal: the branch wall ends on two crossing chains
    /// meeting at the two tangent junctions.
    Junctions,
    /// The branch is larger: the branch wall ends on caps on these planes
    /// through the run's axis, which the run meets along rulings.
    Plane(Vec<FaceId>),
}

/// A chain of crossing edges between a [`PipeTee`]'s run and branch, broken
/// at the tangent junctions and wherever the crossing edges do not continue
/// one another.
#[derive(Debug, Clone)]
pub(super) struct CrossingChain {
    /// The edges in walk order, each `forward` when walked from its start
    /// vertex to its end vertex.
    pub(super) edges: Vec<OrientedEdge>,
    /// The first and last vertex of an open chain; `None` for a closed loop.
    pub(super) ends: Option<(VertexId, VertexId)>,
}

/// Two walls of one material side crossing as a pipe tee.
#[derive(Debug, Clone)]
pub(super) struct PipeTee {
    /// The wall reaching past the branch's axis on both sides.
    pub(super) run: ConnectedWall,
    /// The wall standing on one side of the run's axis.
    pub(super) branch: ConnectedWall,
    /// The wall holding the face the tee was read from.
    pub(super) selected: TeePipe,
    /// Material side of both walls: [`Concavity::Boss`] for the exterior,
    /// [`Concavity::Hole`] for the bore.
    pub(super) concavity: Concavity,
    /// How the radii compare.
    pub(super) order: RadiusOrder,
    /// Where the two axes meet.
    pub(super) centre: Point3,
    /// Unit direction along the branch's axis, from the run into the branch.
    pub(super) branch_direction: Vec3,
    /// The crossing edges, chained.
    pub(super) chains: Vec<CrossingChain>,
    /// The vertices where the walls are tangent: two at equal radii (the
    /// centre plus and minus the radius across both axes), none otherwise.
    pub(super) junctions: Vec<VertexId>,
    /// Where the branch ends at the run.
    pub(super) foot: BranchFoot,
}

impl PipeTee {
    /// The wall `pipe` names.
    pub(super) const fn wall(&self, pipe: TeePipe) -> &ConnectedWall {
        match pipe {
            TeePipe::Run => &self.run,
            TeePipe::Branch => &self.branch,
        }
    }
}

/// The unit axis of `cylinder`, or `None` for a degenerate one.
fn unit_axis(cylinder: &CylindricalSurface) -> Option<Vec3> {
    cylinder.axis().normalize().ok()
}

/// Distance from `point` to the axis line of `cylinder`, whose unit axis is
/// `axis`.
fn axis_distance(cylinder: &CylindricalSurface, axis: Vec3, point: Point3) -> f64 {
    let offset = point - cylinder.origin();
    (offset - axis * offset.dot(axis)).length()
}

/// The vertices of `face`'s wires.
fn face_vertices(
    topo: &Topology,
    face: FaceId,
) -> Result<BTreeSet<VertexId>, crate::OperationsError> {
    let data = topo.face(face)?;
    let mut vertices = BTreeSet::new();
    for wire in std::iter::once(data.outer_wire()).chain(data.inner_wires().iter().copied()) {
        for oriented in topo.wire(wire)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            vertices.insert(edge.start());
            vertices.insert(edge.end());
        }
    }
    Ok(vertices)
}

/// Whether `face`, carried by `other`, lies on the cylinder `wall`: the same
/// radius within the linear tolerance, and `other`'s axis line within it of
/// `wall`'s where it passes each of `face`'s vertices (so over the face's
/// whole axial span) and across a turn.
fn on_wall_cylinder(
    topo: &Topology,
    wall: &CylindricalSurface,
    face: FaceId,
    other: &CylindricalSurface,
    tol: Tolerance,
) -> Result<bool, crate::OperationsError> {
    let (Some(axis), Some(other_axis)) = (unit_axis(wall), unit_axis(other)) else {
        return Ok(false);
    };
    if (wall.radius() - other.radius()).abs() > tol.linear
        || axis.cross(other_axis).length() * wall.radius() > tol.linear
        || axis_distance(wall, axis, other.origin()) > tol.linear
    {
        return Ok(false);
    }
    for vertex in face_vertices(topo, face)? {
        let offset = topo.vertex(vertex)?.point() - other.origin();
        let foot = other.origin() + other_axis * offset.dot(other_axis);
        if axis_distance(wall, axis, foot) > tol.linear {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether `a` and `b` have perpendicular axes that meet, within the linear
/// tolerance over the larger radius.
fn perpendicular_crossing(a: &CylindricalSurface, b: &CylindricalSurface, tol: Tolerance) -> bool {
    let (Some(axis_a), Some(axis_b)) = (unit_axis(a), unit_axis(b)) else {
        return false;
    };
    let normal = axis_a.cross(axis_b);
    let sine = normal.length();
    if axis_a.dot(axis_b).abs() * a.radius().max(b.radius()) > tol.linear || sine <= 0.5 {
        return false;
    }
    ((b.origin() - a.origin()).dot(normal) / sine).abs() <= tol.linear
}

/// The tolerance `vertex` is held to as an end of an edge stating
/// `edge_tolerance`: the linear tolerance, or the vertex's or the edge's own
/// where that is looser.
fn vertex_tolerance(
    topo: &Topology,
    vertex: VertexId,
    edge_tolerance: Option<f64>,
    tol: Tolerance,
) -> Option<f64> {
    topo.vertex(vertex).ok().map(|vertex| {
        vertex
            .tolerance()
            .max(edge_tolerance.unwrap_or(0.0))
            .max(tol.linear)
    })
}

/// Whether `vertex`, an end of an edge stating `edge_tolerance`, lies on
/// `cylinder` within its tolerance.
fn vertex_on(
    topo: &Topology,
    vertex: VertexId,
    edge_tolerance: Option<f64>,
    cylinder: &CylindricalSurface,
    tol: Tolerance,
) -> bool {
    let (Some(axis), Ok(data), Some(within)) = (
        unit_axis(cylinder),
        topo.vertex(vertex),
        vertex_tolerance(topo, vertex, edge_tolerance, tol),
    ) else {
        return false;
    };
    (axis_distance(cylinder, axis, data.point()) - cylinder.radius()).abs() <= within
}

/// What an edge bounding a wall meets.
enum ContactKind {
    Cap,
    Side,
    Crossing,
}

/// Sort the edge `edge` between the wall on `cylinder` and the face
/// `neighbour`, or `None` when it is none of a cap, a side or a crossing.
fn contact_kind(
    topo: &Topology,
    cylinder: &CylindricalSurface,
    edge: EdgeId,
    neighbour: FaceId,
    tol: Tolerance,
) -> Option<ContactKind> {
    let axis = unit_axis(cylinder)?;
    let radius = cylinder.radius();
    let data = topo.edge(edge).ok()?;
    let ends = [data.start(), data.end()];
    let on = |cylinder: &CylindricalSurface| {
        ends.iter()
            .all(|&v| vertex_on(topo, v, data.tolerance(), cylinder, tol))
    };
    if !on(cylinder) {
        return None;
    }
    match topo.face(neighbour).ok()?.surface() {
        FaceSurface::Plane { normal, .. } => {
            let normal = normal.normalize().ok()?;
            if normal.cross(axis).length() * radius <= tol.linear {
                // A plane square to the axis meets the wall in a circle of
                // its own radius about the axis.
                let EdgeCurve::Circle(circle) = data.curve() else {
                    return None;
                };
                let on_axis = axis_distance(cylinder, axis, circle.center()) <= tol.linear;
                let square =
                    circle.normal().normalize().ok()?.cross(axis).length() * radius <= tol.linear;
                (on_axis && square && (circle.radius() - radius).abs() <= tol.linear)
                    .then_some(ContactKind::Cap)
            } else {
                // A plane along the axis meets the wall in rulings.
                let EdgeCurve::Line = data.curve() else {
                    return None;
                };
                let from = topo.vertex(data.start()).ok()?.point();
                let to = topo.vertex(data.end()).ok()?.point();
                ((to - from).cross(axis).length() <= tol.linear
                    && normal.dot(axis).abs() * (to - from).length() <= tol.linear)
                    .then_some(ContactKind::Side)
            }
        }
        FaceSurface::Cylinder(other) => (perpendicular_crossing(cylinder, other, tol) && on(other))
            .then_some(ContactKind::Crossing),
        FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Torus(_)
        | FaceSurface::Nurbs(_) => None,
    }
}

/// The faces of `solid` on the cylinder of `face` with its material side,
/// joined to `face` across shared edges, with their bounding edges sorted.
///
/// Returns `None` when `face` is not a cylindrical face of `solid`, when an
/// edge of the wall is not shared by exactly two face uses, when a face
/// across a shared edge lies on the same cylinder with the other material
/// side, or when a bounding edge is not a cap, a side or a crossing (see the
/// module documentation).
///
/// # Errors
///
/// Returns an error when the topology cannot be read.
pub(super) fn connected_wall(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
) -> Result<Option<ConnectedWall>, crate::OperationsError> {
    let tol = Tolerance::new();
    let faces = solid_faces(topo, solid)?;
    if !faces.contains(&face) {
        return Ok(None);
    }
    let seed = topo.face(face)?;
    let FaceSurface::Cylinder(cylinder) = seed.surface() else {
        return Ok(None);
    };
    let cylinder = cylinder.clone();
    let reversed = seed.is_reversed();
    let adjacency = AdjacencyIndex::build_from_faces(topo, &faces)?;

    let mut members = BTreeSet::from([face]);
    let mut queue = vec![face];
    let mut seams = BTreeSet::new();
    // Bounding edges keyed by edge, so each is read once.
    let mut bounding: BTreeMap<EdgeId, (FaceId, FaceId)> = BTreeMap::new();
    while let Some(current) = queue.pop() {
        let data = topo.face(current)?;
        let wires: Vec<_> = std::iter::once(data.outer_wire())
            .chain(data.inner_wires().iter().copied())
            .collect();
        for wire in wires {
            for oriented in topo.wire(wire)?.edges() {
                let edge = oriented.edge();
                let &[first, second] = adjacency.faces_for_edge(edge) else {
                    return Ok(None);
                };
                let other = if first == current { second } else { first };
                let other_data = topo.face(other)?;
                let same_carrier = match other_data.surface() {
                    FaceSurface::Cylinder(other_cylinder) => {
                        other == face
                            || members.contains(&other)
                            || on_wall_cylinder(topo, &cylinder, other, other_cylinder, tol)?
                    }
                    FaceSurface::Plane { .. }
                    | FaceSurface::Cone(_)
                    | FaceSurface::Sphere(_)
                    | FaceSurface::Torus(_)
                    | FaceSurface::Nurbs(_) => false,
                };
                if same_carrier && other_data.is_reversed() != reversed {
                    return Ok(None);
                }
                if same_carrier {
                    seams.insert(edge);
                    if members.insert(other) {
                        queue.push(other);
                    }
                } else {
                    bounding.insert(edge, (current, other));
                }
            }
        }
    }

    let mut wall = ConnectedWall {
        faces: members.into_iter().collect(),
        cylinder,
        concavity: if reversed {
            Concavity::Hole
        } else {
            Concavity::Boss
        },
        seams: seams.into_iter().collect(),
        caps: Vec::new(),
        sides: Vec::new(),
        crossings: Vec::new(),
    };
    for (edge, (wall_face, neighbour)) in bounding {
        let contact = WallContact {
            edge,
            wall_face,
            neighbour,
        };
        match contact_kind(topo, &wall.cylinder, edge, neighbour, tol) {
            Some(ContactKind::Cap) => wall.caps.push(contact),
            Some(ContactKind::Side) => wall.sides.push(contact),
            Some(ContactKind::Crossing) => wall.crossings.push(contact),
            None => return Ok(None),
        }
    }
    Ok(Some(wall))
}

/// The least and greatest level, along `axis` from `centre`, of the vertices
/// of `wall`'s faces.
fn vertex_levels(
    topo: &Topology,
    wall: &ConnectedWall,
    centre: Point3,
    axis: Vec3,
) -> Result<(f64, f64), crate::OperationsError> {
    let mut range = (f64::INFINITY, f64::NEG_INFINITY);
    for &face in &wall.faces {
        for vertex in face_vertices(topo, face)? {
            let level = (topo.vertex(vertex)?.point() - centre).dot(axis);
            range = (range.0.min(level), range.1.max(level));
        }
    }
    Ok(range)
}

/// Chain `edges`, breaking at `breaks` and wherever a vertex is not shared by
/// exactly two of them. Open chains start from their least break vertex;
/// closed loops from their least edge.
fn chain_edges(
    topo: &Topology,
    edges: &[EdgeId],
    breaks: &BTreeSet<VertexId>,
) -> Result<Vec<CrossingChain>, crate::OperationsError> {
    let mut incident: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    let mut ends = BTreeMap::new();
    for &edge in edges {
        let data = topo.edge(edge)?;
        ends.insert(edge, (data.start(), data.end()));
        // A closed edge meets its one vertex at both ends.
        incident.entry(data.start()).or_default().push(edge);
        incident.entry(data.end()).or_default().push(edge);
    }
    let is_break = |vertex: &VertexId| {
        breaks.contains(vertex) || incident.get(vertex).is_none_or(|edges| edges.len() != 2)
    };
    let mut used = BTreeSet::new();
    let mut chains = Vec::new();
    let walk = |start: VertexId, first: EdgeId, used: &mut BTreeSet<EdgeId>| {
        let mut chain = Vec::new();
        let (mut vertex, mut edge) = (start, first);
        loop {
            used.insert(edge);
            let (from, to) = ends[&edge];
            let forward = from == vertex;
            chain.push(OrientedEdge::new(edge, forward));
            vertex = if forward { to } else { from };
            if vertex == start || is_break(&vertex) {
                break;
            }
            match incident[&vertex].iter().find(|next| !used.contains(*next)) {
                Some(&next) => edge = next,
                None => break,
            }
        }
        let closed = vertex == start && !is_break(&start);
        CrossingChain {
            edges: chain,
            ends: (!closed).then_some((start, vertex)),
        }
    };
    let starts: Vec<VertexId> = incident.keys().copied().filter(|v| is_break(v)).collect();
    for start in starts {
        for &edge in &incident[&start] {
            if !used.contains(&edge) {
                chains.push(walk(start, edge, &mut used));
            }
        }
    }
    for &edge in edges {
        if !used.contains(&edge) {
            let (start, _) = ends[&edge];
            chains.push(walk(start, edge, &mut used));
        }
    }
    Ok(chains)
}

/// The pipe tee the cylindrical face `face` of `solid` is part of: its wall
/// (see [`connected_wall`]) and the one wall that wall crosses.
///
/// Returns `None` unless both walls are recognized and every crossing of
/// each runs to the other; they share a material side; one reaches past the
/// other's axis on both sides and the other stands on one side of it; at
/// equal radii both tangent junctions are vertices of the crossing edges; and
/// the boundary represents the foot the radii call for: the crossing edges as
/// one closed chain with no cap or side near the run when the run is larger,
/// two chains from one junction to the other at equal radii, and caps on
/// planes through the run's axis, which the run meets along its only sides,
/// with two open chains ending there when the branch is larger. Neither wall
/// may have sides otherwise.
///
/// # Errors
///
/// Returns an error when the topology cannot be read.
pub(super) fn pipe_tee(
    topo: &Topology,
    solid: SolidId,
    face: FaceId,
) -> Result<Option<PipeTee>, crate::OperationsError> {
    let tol = Tolerance::new();
    let Some(selected) = connected_wall(topo, solid, face)? else {
        return Ok(None);
    };
    let Some(first) = selected.crossings.first() else {
        return Ok(None);
    };
    let Some(partner) = connected_wall(topo, solid, first.neighbour)? else {
        return Ok(None);
    };
    let runs_to = |from: &ConnectedWall, to: &ConnectedWall| {
        from.crossings
            .iter()
            .all(|contact| to.faces.binary_search(&contact.neighbour).is_ok())
    };
    if selected.concavity != partner.concavity
        || !runs_to(&selected, &partner)
        || !runs_to(&partner, &selected)
    {
        return Ok(None);
    }
    let (Some(axis_a), Some(axis_b)) =
        (unit_axis(&selected.cylinder), unit_axis(&partner.cylinder))
    else {
        return Ok(None);
    };
    // The axes are perpendicular and meet (every crossing checked it): the
    // centre is the foot of the partner's origin on the selected axis.
    let centre = selected.cylinder.origin()
        + axis_a * (partner.cylinder.origin() - selected.cylinder.origin()).dot(axis_a);
    let (a_low, a_high) = vertex_levels(topo, &selected, centre, axis_a)?;
    let (b_low, b_high) = vertex_levels(topo, &partner, centre, axis_b)?;
    let straddles = |low: f64, high: f64| low < -tol.linear && high > tol.linear;
    let (selected_pipe, run, branch, run_axis, branch_direction, branch_low) =
        match (straddles(a_low, a_high), straddles(b_low, b_high)) {
            (true, false) => {
                let up = b_low >= -tol.linear;
                let (direction, low) = if up {
                    (axis_b, b_low)
                } else {
                    (-axis_b, -b_high)
                };
                (TeePipe::Run, selected, partner, axis_a, direction, low)
            }
            (false, true) => {
                let up = a_low >= -tol.linear;
                let (direction, low) = if up {
                    (axis_a, a_low)
                } else {
                    (-axis_a, -a_high)
                };
                (TeePipe::Branch, partner, selected, axis_b, direction, low)
            }
            _ => return Ok(None),
        };
    // The crossings checked the axes square over the radii; over the walls'
    // represented spans a tilt moves them further.
    let span = [a_low, a_high, b_low, b_high]
        .into_iter()
        .fold(0.0_f64, |span, level| span.max(level.abs()));
    if branch_low < -tol.linear || axis_a.dot(axis_b).abs() * span > tol.linear {
        return Ok(None);
    }

    let run_radius = run.cylinder.radius();
    let branch_radius = branch.cylinder.radius();
    let order = if (run_radius - branch_radius).abs() <= tol.linear {
        RadiusOrder::Equal
    } else if run_radius > branch_radius {
        RadiusOrder::RunLarger
    } else {
        RadiusOrder::BranchLarger
    };

    let crossing_edges: Vec<EdgeId> = run.crossings.iter().map(|contact| contact.edge).collect();
    // Each crossing vertex with the loosest tolerance an edge through it states.
    let mut crossing_vertices: BTreeMap<VertexId, Option<f64>> = BTreeMap::new();
    for &edge in &crossing_edges {
        let data = topo.edge(edge)?;
        for vertex in [data.start(), data.end()] {
            let stated = crossing_vertices.entry(vertex).or_insert(None);
            *stated = match (*stated, data.tolerance()) {
                (Some(a), Some(b)) => Some(a.max(b)),
                (a, b) => a.or(b),
            };
        }
    }
    let mut junctions = Vec::new();
    if order == RadiusOrder::Equal {
        let Ok(across) = run_axis.cross(branch_direction).normalize() else {
            return Ok(None);
        };
        for side in [1.0, -1.0] {
            let expected = centre + across * (side * run_radius);
            let mut found = Vec::new();
            for (&vertex, &stated) in &crossing_vertices {
                let within = vertex_tolerance(topo, vertex, stated, tol).unwrap_or(tol.linear);
                if (topo.vertex(vertex)?.point() - expected).length() <= within {
                    found.push(vertex);
                }
            }
            let [junction] = found[..] else {
                return Ok(None);
            };
            junctions.push(junction);
        }
    }

    // Caps of the branch at its foot: within the tolerance of the run's axis
    // along the branch.
    let mut foot_faces = BTreeSet::new();
    for contact in &branch.caps {
        let EdgeCurve::Circle(circle) = topo.edge(contact.edge)?.curve() else {
            return Ok(None);
        };
        let level = (circle.center() - centre).dot(branch_direction);
        if level.abs() <= tol.linear {
            foot_faces.insert(contact.neighbour);
        } else if level <= tol.linear {
            return Ok(None);
        }
    }
    let breaks: BTreeSet<VertexId> = junctions.iter().copied().collect();
    let chains = chain_edges(topo, &crossing_edges, &breaks)?;
    let foot = match order {
        RadiusOrder::RunLarger => {
            let closed = chains.len() == 1 && chains[0].ends.is_none();
            if !closed || !foot_faces.is_empty() || !run.sides.is_empty() {
                return Ok(None);
            }
            BranchFoot::Buried
        }
        RadiusOrder::Equal => {
            let pair = (junctions[0], junctions[1]);
            let spans = chains.len() == 2
                && chains
                    .iter()
                    .all(|chain| chain.ends == Some(pair) || chain.ends == Some((pair.1, pair.0)));
            if !spans || !foot_faces.is_empty() || !run.sides.is_empty() {
                return Ok(None);
            }
            BranchFoot::Junctions
        }
        RadiusOrder::BranchLarger => {
            let on_foot = !run.sides.is_empty()
                && run
                    .sides
                    .iter()
                    .all(|contact| foot_faces.contains(&contact.neighbour));
            let open = chains.len() == 2 && chains.iter().all(|chain| chain.ends.is_some());
            if !on_foot || !open {
                return Ok(None);
            }
            BranchFoot::Plane(foot_faces.into_iter().collect())
        }
    };
    if !branch.sides.is_empty() {
        return Ok(None);
    }
    Ok(Some(PipeTee {
        concavity: run.concavity,
        run,
        branch,
        selected: selected_pipe,
        order,
        centre,
        branch_direction,
        chains,
        junctions,
        foot,
    }))
}

#[cfg(test)]
mod tests;
