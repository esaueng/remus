//! Moving a boss wall's seam slit out of a band's way.
//!
//! A boss fused onto a block's corner and unified keeps its side as one
//! cylinder face stored as touching cycles
//! ([`remus_topology::touching_cycles`]): the part beside the block as the
//! outer wire, then the boss's parametric seam as a slit (a ruling used once
//! each way, in one or more pieces) from a vertex of that wire up to the
//! full ring above the block. The slit carries no geometry: it stands where
//! the boss's primitive happened to put its seam. A seam band whose rail
//! contact runs beside it, or over it, would leave the slit's foot a hair
//! from the contact's (a rim arc a few millionths long, two boundary edges
//! closer than the validator's wire band, a sliver the mesher cannot keep
//! apart) or under the band.
//!
//! [`move_slit`] re-cuts the slit, in the body under construction (the
//! input's faces are copied, never edited), at a ruling clear of every
//! stretch the caller names:
//!
//! - the rim arcs either side of the old slit's ends join again where only
//!   the slit held them apart (one arc of the same circle, in every face of
//!   the body that uses them);
//! - the new slit runs along one ruling from the rim the old one stood on
//!   to the ring, starting at a rim or ring vertex where one lies on the
//!   ruling and otherwise splitting the arc there, in every face that uses
//!   it. The ruling is the one needing the fewest splits, then the one
//!   farthest from every other vertex of the face and every named stretch,
//!   so the choice is deterministic. It is cut in as many pieces as the old
//!   slit, meeting at the same fractions of its length, and each inner wire
//!   holds the same pieces it held (the unified boss's lower piece alone,
//!   the upper one with the ring), so the face keeps its wires: whatever
//!   reads the face by its wires (the validator's Euler count among them)
//!   reads it as before.
//!
//! The cylinder and every other edge and edge use are unchanged, so the
//! pcurves and periodic windings of the uses the face keeps are kept as
//! stored; the new slit and the joined or split arcs carry none, as edges a
//! cut builds carry none. The face's region is unchanged: the moved wires
//! again lead from a vertex the outer wire passes once along one ruling to
//! the ring, and the move stands only once the face reads as one walk
//! again.
//!
//! Scope: an outer wire and ring of rulings and coaxial circle arcs, the
//! slit's pieces in inner wires only, and no other inner wire. Anything else
//! is declined with nothing changed.

use std::f64::consts::TAU;

use remus_math::compact_sort::CompactSort;
use remus_math::curves::Circle3D;
use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, Wire};

use crate::BlendError;
use crate::body_edit::BodyEdit;
use crate::trimmer;

/// Tolerance of the vertices and edges this module compares and makes.
const VERTEX_TOL: f64 = 1e-7;

/// An angular stretch round the boss's axis the slit must stay clear of:
/// `sweep` radians counter-clockwise from `from`, in the face's cylinder
/// frame.
#[derive(Debug, Clone, Copy)]
pub struct Stretch {
    pub from: f64,
    pub sweep: f64,
}

impl Stretch {
    /// The stretch from `a` to `b` the short way round.
    pub fn between(a: f64, b: f64) -> Self {
        let sweep = (b - a).rem_euclid(TAU);
        if sweep <= TAU - sweep {
            Self { from: a, sweep }
        } else {
            Self {
                from: b,
                sweep: TAU - sweep,
            }
        }
    }

    /// Whether `angle` lies within `margin` of the stretch.
    pub fn holds(self, angle: f64, margin: f64) -> bool {
        (angle - self.from + margin).rem_euclid(TAU) <= self.sweep + 2.0 * margin
    }

    /// The angular distance from `angle` to the stretch (zero inside it).
    fn distance(self, angle: f64) -> f64 {
        if self.holds(angle, 0.0) {
            0.0
        } else {
            gap(angle, self.from).min(gap(angle, self.from + self.sweep))
        }
    }
}

/// Whether two uses are the same edge the same way round.
fn same(a: OrientedEdge, b: OrientedEdge) -> bool {
    a.edge() == b.edge() && a.is_forward() == b.is_forward()
}

/// Unsigned angular distance on the circle.
fn gap(a: f64, b: f64) -> f64 {
    let d = (a - b).rem_euclid(TAU);
    d.min(TAU - d)
}

/// The face's cylinder frame, for angles and heights.
struct Frame {
    cylinder: CylindricalSurface,
}

impl Frame {
    fn angle(&self, p: Point3) -> f64 {
        let d = p - self.cylinder.origin();
        d.dot(self.cylinder.y_axis())
            .atan2(d.dot(self.cylinder.x_axis()))
    }

    fn height(&self, p: Point3) -> f64 {
        self.cylinder.axis().dot(p - self.cylinder.origin())
    }

    fn point(&self, angle: f64, height: f64) -> Point3 {
        let (s, c) = angle.sin_cos();
        self.cylinder.origin()
            + self.cylinder.axis() * height
            + (self.cylinder.x_axis() * c + self.cylinder.y_axis() * s) * self.cylinder.radius()
    }
}

/// One use of a wire of the face, read round the axis.
#[derive(Debug, Clone, Copy)]
enum Piece {
    /// A ruling at this angle.
    Ruling { angle: f64 },
    /// A coaxial arc at this height covering `sweep` counter-clockwise from
    /// `from`.
    Arc { from: f64, sweep: f64, height: f64 },
}

/// A wire of the face read round the axis: its uses, each use's start
/// vertex and angle, and its piece.
#[derive(Debug, Clone)]
struct Read {
    uses: Vec<OrientedEdge>,
    starts: Vec<(VertexId, f64)>,
    pieces: Vec<Piece>,
}

/// Where a ruling crosses a wire.
#[derive(Debug, Clone, Copy)]
enum Crossing {
    /// At this vertex.
    Vertex(VertexId),
    /// Inside the arc used at this position.
    Arc(usize),
}

impl Read {
    fn of(
        topo: &Topology,
        frame: &Frame,
        uses: Vec<OrientedEdge>,
    ) -> Result<Option<Self>, BlendError> {
        let axis = frame.cylinder.axis();
        let radius = frame.cylinder.radius();
        let tol = VERTEX_TOL.max(1e-12 * radius);
        let mut starts = Vec::with_capacity(uses.len());
        let mut pieces = Vec::with_capacity(uses.len());
        for oe in &uses {
            let edge = topo.edge(oe.edge())?;
            let start = oe.oriented_start(edge);
            let a = topo.vertex(edge.start())?.point();
            let b = topo.vertex(edge.end())?.point();
            starts.push((start, frame.angle(topo.vertex(start)?.point())));
            pieces.push(match edge.curve() {
                EdgeCurve::Line => {
                    let off = |p: Point3| {
                        let d = p - frame.cylinder.origin();
                        d - axis * axis.dot(d)
                    };
                    if (off(a) - off(b)).length() > tol || (off(a).length() - radius).abs() > tol {
                        return Ok(None);
                    }
                    Piece::Ruling {
                        angle: frame.angle(a),
                    }
                }
                EdgeCurve::Circle(circle) => {
                    let normal = circle.u_axis().cross(circle.v_axis());
                    let centre = circle.center() - frame.cylinder.origin();
                    if normal.cross(axis).length() > 1e-12
                        || (centre - axis * axis.dot(centre)).length() > tol
                        || (circle.radius() - radius).abs() > tol
                    {
                        return Ok(None);
                    }
                    let Ok((t0, t1)) = edge.strict_domain() else {
                        return Ok(None);
                    };
                    let (low, high) = (t0.min(t1), t0.max(t1));
                    let sweep = high - low;
                    if !(sweep > 0.0 && sweep < TAU) {
                        return Ok(None);
                    }
                    let first = if normal.dot(axis) > 0.0 { low } else { high };
                    Piece::Arc {
                        from: frame.angle(circle.evaluate(first)),
                        sweep,
                        height: axis.dot(centre),
                    }
                }
                // The scope is rulings and coaxial arcs; anything else (a
                // future variant too) declines the move.
                EdgeCurve::NurbsCurve(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::Hyperbola(_)
                | EdgeCurve::Parabola(_) => return Ok(None),
            });
        }
        Ok(Some(Self {
            uses,
            starts,
            pieces,
        }))
    }

    /// The one place the ruling at `angle` crosses the wire, or `None` when
    /// it crosses it anywhere else too, along a ruling, or not at all.
    /// `skip` names vertices about to be joined away.
    fn crossing(&self, angle: f64, angular: f64, skip: &[VertexId]) -> Option<Crossing> {
        let mut found = None;
        let mut count = 0_usize;
        for (index, piece) in self.pieces.iter().enumerate() {
            let (vertex, at) = self.starts[index];
            if !skip.contains(&vertex) && gap(at, angle) <= angular {
                count += 1;
                found = Some(Crossing::Vertex(vertex));
            }
            match *piece {
                Piece::Ruling { angle: own } => {
                    if gap(own, angle) <= angular {
                        return None;
                    }
                }
                Piece::Arc { from, sweep, .. } => {
                    let along = (angle - from).rem_euclid(TAU);
                    if along > angular && along < sweep - angular {
                        count += 1;
                        found = Some(Crossing::Arc(index));
                    }
                }
            }
        }
        (count == 1).then_some(found).flatten()
    }

    /// The height of the crossing.
    fn height_at(&self, crossing: Crossing, frame: &Frame, topo: &Topology) -> Option<f64> {
        match crossing {
            Crossing::Vertex(vertex) => topo
                .vertex(vertex)
                .ok()
                .map(|data| frame.height(data.point())),
            Crossing::Arc(index) => match self.pieces[index] {
                Piece::Arc { height, .. } => Some(height),
                Piece::Ruling { .. } => None,
            },
        }
    }
}

/// The unified boss layout: the outer wire, the ring the slit reaches and
/// the slit itself.
struct Layout {
    outer: Read,
    ring: Read,
    slit: Vec<EdgeId>,
    angle: f64,
    foot: VertexId,
    top: VertexId,
    /// Where the slit's pieces meet, as fractions of the way from the foot
    /// to the top, in order.
    breaks: Vec<f64>,
    /// The pieces each inner wire holds, in the face's order: a range of
    /// pieces counted from the foot, the last one also holding the ring.
    groups: Vec<(usize, usize)>,
}

/// Two arcs of one circle meeting at `vertex`, to be joined into one.
#[derive(Debug, Clone)]
struct Join {
    vertex: VertexId,
    /// The use ending at `vertex` and the use leaving it, in the wire that
    /// was read.
    first: OrientedEdge,
    second: OrientedEdge,
    start: VertexId,
    end: VertexId,
    circle: Circle3D,
    /// The joined arc's trim, ascending, and whether the wire runs it the
    /// way its trim does.
    trim: (f64, f64),
    forward: bool,
    tolerance: Option<f64>,
}

/// What the move does, read before anything changes.
struct Plan {
    layout: Layout,
    joins: Vec<Join>,
    angle: f64,
    foot: Point3,
    top: Point3,
}

/// Re-cut the seam slit of `face` (an input face of the body under
/// construction) at a ruling clear of `clear` by more than `margin`
/// radians, as the module documentation describes. `keep_vertices` and
/// `keep_edges` are what the caller's build relies on: the move neither
/// joins away nor splits them. Returns the face now in the body, or `None`
/// (nothing changed) when the face is not the layout this module reads,
/// the old slit's ends inside `clear` cannot be joined away, or no ruling
/// is clear.
///
/// # Errors
///
/// Returns [`BlendError`] when a read or a rewrite fails after the move
/// began, or the moved face no longer reads as one walk.
pub fn move_slit(
    topo: &mut Topology,
    edit: &mut BodyEdit<'_>,
    face: FaceId,
    clear: &[Stretch],
    margin: f64,
    keep_vertices: &[VertexId],
    keep_edges: &[EdgeId],
) -> Result<Option<FaceId>, BlendError> {
    let Some(plan) = plan(topo, edit, face, clear, margin, keep_vertices, keep_edges)? else {
        return Ok(None);
    };
    apply(topo, edit, face, &plan).map(Some)
}

#[allow(clippy::too_many_lines)]
fn plan(
    topo: &Topology,
    edit: &BodyEdit<'_>,
    face: FaceId,
    clear: &[Stretch],
    margin: f64,
    keep_vertices: &[VertexId],
    keep_edges: &[EdgeId],
) -> Result<Option<Plan>, BlendError> {
    let data = topo.face(face)?;
    let FaceSurface::Cylinder(cylinder) = data.surface().clone() else {
        return Ok(None);
    };
    let frame = Frame { cylinder };
    let Some(layout) = layout(topo, &frame, face)? else {
        return Ok(None);
    };
    let angular = (VERTEX_TOL / frame.cylinder.radius()).max(1e-12) * 10.0;
    if layout.foot == layout.top
        || keep_vertices.contains(&layout.foot)
        || keep_vertices.contains(&layout.top)
    {
        return Ok(None);
    }

    // Every wire of the body, the face's as it will stand once the slit is
    // taken out.
    let mut body: Vec<Vec<OrientedEdge>> =
        vec![layout.outer.uses.clone(), layout.ring.uses.clone()];
    for other in edit.body_faces(topo) {
        if other == face {
            continue;
        }
        let other = topo.face(other)?;
        for wire in std::iter::once(other.outer_wire()).chain(other.inner_wires().iter().copied()) {
            let uses = topo.wire(wire)?.edges();
            if uses.iter().any(|oe| layout.slit.contains(&oe.edge())) {
                return Ok(None);
            }
            body.push(uses.to_vec());
        }
    }

    // Join the rim arcs either side of the slit's ends; an end inside a
    // stretch to keep clear must go.
    let mut joins = Vec::with_capacity(2);
    let inside = clear.iter().any(|s| s.holds(layout.angle, margin));
    for (read, vertex) in [(&layout.outer, layout.foot), (&layout.ring, layout.top)] {
        match join_at(topo, &read.uses, vertex, &body, &layout.slit, keep_edges)? {
            Some(join) => joins.push(join),
            None if inside => return Ok(None),
            None => {}
        }
    }
    let joined: Vec<VertexId> = joins.iter().map(|join| join.vertex).collect();
    let foot_height = frame.height(topo.vertex(layout.foot)?.point());

    // Candidate rulings: every vertex left, and the middle of every gap
    // between them and the stretches' ends.
    let mut angles: Vec<f64> = layout
        .outer
        .starts
        .iter()
        .chain(&layout.ring.starts)
        .filter(|(vertex, _)| !joined.contains(vertex))
        .map(|&(_, angle)| angle.rem_euclid(TAU))
        .chain(
            clear
                .iter()
                .flat_map(|s| [s.from, s.from + s.sweep])
                .map(|angle| angle.rem_euclid(TAU)),
        )
        .collect();
    angles.compact_sort_by(f64::total_cmp);
    angles.dedup_by(|a, b| (*a - *b).abs() <= angular);
    let mut candidates: Vec<f64> = layout
        .outer
        .starts
        .iter()
        .chain(&layout.ring.starts)
        .filter(|(vertex, _)| !joined.contains(vertex))
        .map(|&(_, angle)| angle)
        .collect();
    for (index, &from) in angles.iter().enumerate() {
        let to = angles[(index + 1) % angles.len()];
        let span = (to - from).rem_euclid(TAU);
        let span = if span <= angular { TAU } else { span };
        candidates.push(from + span / 2.0);
    }

    // Fewest splits, then most clearance; ties keep the first candidate.
    let mut best: Option<(usize, f64, f64, Crossing, Crossing)> = None;
    for angle in candidates {
        if clear.iter().any(|s| s.holds(angle, margin)) || gap(angle, layout.angle) <= margin {
            continue;
        }
        let (Some(foot), Some(top)) = (
            layout.outer.crossing(angle, angular, &joined),
            layout.ring.crossing(angle, angular, &joined),
        ) else {
            continue;
        };
        // The new foot stands on the old one's rim.
        let Some(height) = layout.outer.height_at(foot, &frame, topo) else {
            continue;
        };
        if (height - foot_height).abs() > VERTEX_TOL {
            continue;
        }
        let splits_kept = |read: &Read, crossing: Crossing| match crossing {
            Crossing::Arc(index) => !keep_edges.contains(&read.uses[index].edge()),
            Crossing::Vertex(vertex) => !keep_vertices.contains(&vertex),
        };
        if !splits_kept(&layout.outer, foot) || !splits_kept(&layout.ring, top) {
            continue;
        }
        let at = |crossing: Crossing| match crossing {
            Crossing::Vertex(vertex) => Some(vertex),
            Crossing::Arc(_) => None,
        };
        let mut clearance = clear
            .iter()
            .map(|s| s.distance(angle))
            .fold(f64::INFINITY, f64::min);
        for &(vertex, other) in layout.outer.starts.iter().chain(&layout.ring.starts) {
            if joined.contains(&vertex) || Some(vertex) == at(foot) || Some(vertex) == at(top) {
                continue;
            }
            clearance = clearance.min(gap(angle, other));
        }
        if clearance <= margin {
            continue;
        }
        let splits = usize::from(at(foot).is_none()) + usize::from(at(top).is_none());
        let better = best.is_none_or(|(other_splits, other_clearance, ..)| {
            splits < other_splits
                || (splits == other_splits && clearance > other_clearance + angular)
        });
        if better {
            best = Some((splits, clearance, angle, foot, top));
        }
    }
    let Some((_, _, angle, foot, top)) = best else {
        return Ok(None);
    };
    let point = |read: &Read, crossing: Crossing| -> Result<Option<Point3>, BlendError> {
        Ok(Some(match crossing {
            Crossing::Vertex(vertex) => topo.vertex(vertex)?.point(),
            Crossing::Arc(index) => {
                let EdgeCurve::Circle(circle) = topo.edge(read.uses[index].edge())?.curve() else {
                    return Ok(None);
                };
                let Some(height) = read.height_at(crossing, &frame, topo) else {
                    return Ok(None);
                };
                circle.evaluate(circle.project(frame.point(angle, height)))
            }
        }))
    };
    let (Some(foot), Some(top)) = (point(&layout.outer, foot)?, point(&layout.ring, top)?) else {
        return Ok(None);
    };
    Ok(Some(Plan {
        layout,
        joins,
        angle,
        foot,
        top,
    }))
}

/// Read `face` as the unified boss layout, or `None`.
fn layout(topo: &Topology, frame: &Frame, face: FaceId) -> Result<Option<Layout>, BlendError> {
    let data = topo.face(face)?;
    let outer: Vec<OrientedEdge> = topo.wire(data.outer_wire())?.edges().to_vec();
    let inners: Vec<Vec<OrientedEdge>> = data
        .inner_wires()
        .iter()
        .map(|&wire| Ok(topo.wire(wire)?.edges().to_vec()))
        .collect::<Result<_, BlendError>>()?;
    // The slit: straight edges used once each way, in inner wires only.
    let all: Vec<OrientedEdge> = outer
        .iter()
        .chain(inners.iter().flatten())
        .copied()
        .collect();
    let mut slit: Vec<EdgeId> = Vec::new();
    for oe in &all {
        let uses: Vec<&OrientedEdge> = all.iter().filter(|o| o.edge() == oe.edge()).collect();
        if uses.len() == 2
            && uses[0].is_forward() != uses[1].is_forward()
            && matches!(topo.edge(oe.edge())?.curve(), EdgeCurve::Line)
            && !slit.contains(&oe.edge())
        {
            slit.push(oe.edge());
        }
    }
    if slit.is_empty() || outer.iter().any(|oe| slit.contains(&oe.edge())) {
        return Ok(None);
    }
    // Every inner wire holds a piece of the slit; what is left of them once
    // it is taken out is the ring, one closed chain.
    if inners
        .iter()
        .any(|wire| !wire.iter().any(|oe| slit.contains(&oe.edge())))
    {
        return Ok(None);
    }
    let rest: Vec<Vec<OrientedEdge>> = inners
        .iter()
        .map(|wire| {
            wire.iter()
                .copied()
                .filter(|oe| !slit.contains(&oe.edge()))
                .collect::<Vec<_>>()
        })
        .filter(|rest| !rest.is_empty())
        .collect();
    let [ring] = rest.as_slice() else {
        return Ok(None);
    };
    for (index, oe) in ring.iter().enumerate() {
        let next = ring[(index + 1) % ring.len()];
        let (a, b) = (topo.edge(oe.edge())?, topo.edge(next.edge())?);
        if oe.oriented_end(a) != next.oriented_start(b) {
            return Ok(None);
        }
    }
    // The slit is one path along one ruling.
    let mut degree: Vec<(VertexId, usize)> = Vec::new();
    for &edge in &slit {
        let data = topo.edge(edge)?;
        for vertex in [data.start(), data.end()] {
            match degree.iter_mut().find(|(v, _)| *v == vertex) {
                Some(entry) => entry.1 += 1,
                None => degree.push((vertex, 1)),
            }
        }
    }
    let ends: Vec<VertexId> = degree
        .iter()
        .filter(|(_, count)| *count == 1)
        .map(|&(vertex, _)| vertex)
        .collect();
    if ends.len() != 2
        || degree.len() != slit.len() + 1
        || degree.iter().any(|(_, count)| *count > 2)
    {
        return Ok(None);
    }
    let Some(outer) = Read::of(topo, frame, outer)? else {
        return Ok(None);
    };
    let Some(ring) = Read::of(topo, frame, ring.clone())? else {
        return Ok(None);
    };
    let in_outer = |vertex: VertexId| outer.starts.iter().filter(|(v, _)| *v == vertex).count();
    let in_ring = |vertex: VertexId| ring.starts.iter().filter(|(v, _)| *v == vertex).count();
    let (foot, top) = match (ends[0], ends[1]) {
        (a, b) if in_outer(a) == 1 && in_ring(a) == 0 && in_ring(b) == 1 && in_outer(b) == 0 => {
            (a, b)
        }
        (a, b) if in_outer(b) == 1 && in_ring(b) == 0 && in_ring(a) == 1 && in_outer(a) == 0 => {
            (b, a)
        }
        _ => return Ok(None),
    };
    // The slit's inner vertices touch nothing else of the face.
    for &(vertex, count) in &degree {
        if count == 2 && (in_outer(vertex) > 0 || in_ring(vertex) > 0) {
            return Ok(None);
        }
    }
    // The slit's pieces in order up from the foot, where they meet, and
    // which of them each inner wire holds: the move keeps all of it, so the
    // face keeps its wires and the pieces their places along the slit.
    let mut chain: Vec<EdgeId> = Vec::with_capacity(slit.len());
    let mut meets: Vec<VertexId> = Vec::with_capacity(slit.len());
    let mut at = foot;
    while at != top {
        let mut next = None;
        for &edge in &slit {
            let data = topo.edge(edge)?;
            if chain.contains(&edge) {
                continue;
            }
            if data.start() == at {
                next = Some((edge, data.end()));
            } else if data.end() == at {
                next = Some((edge, data.start()));
            }
        }
        let Some((edge, far)) = next else {
            return Ok(None);
        };
        chain.push(edge);
        if far != top {
            meets.push(far);
        }
        at = far;
    }
    if chain.len() != slit.len() {
        return Ok(None);
    }
    let (low, high) = (
        frame.height(topo.vertex(foot)?.point()),
        frame.height(topo.vertex(top)?.point()),
    );
    let mut breaks = Vec::with_capacity(meets.len());
    let mut last = 0.0;
    for &vertex in &meets {
        let fraction = (frame.height(topo.vertex(vertex)?.point()) - low) / (high - low);
        if !fraction.is_finite() || fraction <= last || fraction >= 1.0 {
            return Ok(None);
        }
        breaks.push(fraction);
        last = fraction;
    }
    let mut groups = Vec::with_capacity(inners.len());
    for wire in &inners {
        let mut held: Vec<usize> = Vec::new();
        for oe in wire {
            let Some(piece) = chain.iter().position(|&edge| edge == oe.edge()) else {
                continue;
            };
            if wire.iter().filter(|o| o.edge() == oe.edge()).count() != 2 {
                return Ok(None);
            }
            if !held.contains(&piece) {
                held.push(piece);
            }
        }
        held.compact_sort_by(usize::cmp);
        let (Some(&first), Some(&end)) = (held.first(), held.last()) else {
            return Ok(None);
        };
        let holds_ring = wire.iter().any(|oe| !slit.contains(&oe.edge()));
        if end - first + 1 != held.len() || holds_ring != (end + 1 == chain.len()) {
            return Ok(None);
        }
        groups.push((first, end + 1));
    }
    let mut covered: Vec<(usize, usize)> = groups.clone();
    covered.compact_sort_by(|a, b| a.0.cmp(&b.0));
    if covered.first().map(|g| g.0) != Some(0)
        || covered.windows(2).any(|pair| pair[0].1 != pair[1].0)
        || covered.last().map(|g| g.1) != Some(chain.len())
    {
        return Ok(None);
    }
    let slit = chain;
    let tol = VERTEX_TOL.max(1e-12 * frame.cylinder.radius());
    let off = |p: Point3| {
        let d = p - frame.cylinder.origin();
        d - frame.cylinder.axis() * frame.cylinder.axis().dot(d)
    };
    let mut angle: Option<f64> = None;
    for &edge in &slit {
        let data = topo.edge(edge)?;
        let (a, b) = (
            topo.vertex(data.start())?.point(),
            topo.vertex(data.end())?.point(),
        );
        if (off(a) - off(b)).length() > tol
            || (off(a).length() - frame.cylinder.radius()).abs() > tol
            || angle.is_some_and(|first| (off(a) - off(frame.point(first, 0.0))).length() > tol)
        {
            return Ok(None);
        }
        angle.get_or_insert_with(|| frame.angle(a));
    }
    let Some(angle) = angle else {
        return Ok(None);
    };
    Ok(Some(Layout {
        outer,
        ring,
        slit,
        angle,
        foot,
        top,
        breaks,
        groups,
    }))
}

/// The join of the two arcs of the wire `uses` meeting at `vertex`, or
/// `None` when they are not two arcs of one circle that only the slit (or
/// nothing at all) holds apart: in every wire of the body they run on into
/// each other there, and no other edge of the body ends at `vertex`.
fn join_at(
    topo: &Topology,
    uses: &[OrientedEdge],
    vertex: VertexId,
    body: &[Vec<OrientedEdge>],
    slit: &[EdgeId],
    keep_edges: &[EdgeId],
) -> Result<Option<Join>, BlendError> {
    let n = uses.len();
    if n < 3 {
        return Ok(None);
    }
    let mut at = None;
    for (index, oe) in uses.iter().enumerate() {
        if oe.oriented_start(topo.edge(oe.edge())?) == vertex {
            at = Some(index);
            break;
        }
    }
    let Some(at) = at else {
        return Ok(None);
    };
    let first = uses[(at + n - 1) % n];
    let second = uses[at];
    if first.edge() == second.edge()
        || keep_edges.contains(&first.edge())
        || keep_edges.contains(&second.edge())
    {
        return Ok(None);
    }
    let (a, b) = (topo.edge(first.edge())?, topo.edge(second.edge())?);
    let (EdgeCurve::Circle(circle), EdgeCurve::Circle(other)) = (a.curve(), b.curve()) else {
        return Ok(None);
    };
    let (Ok((a0, a1)), Ok((b0, b1))) = (a.strict_domain(), b.strict_domain()) else {
        return Ok(None);
    };
    let start = first.oriented_start(a);
    let end = second.oriented_end(b);
    if start == end || start == vertex || end == vertex {
        return Ok(None);
    }
    let tol = topo
        .vertex(start)?
        .tolerance()
        .max(topo.vertex(end)?.tolerance())
        .max(topo.vertex(vertex)?.tolerance())
        .max(VERTEX_TOL);
    let n1 = circle.u_axis().cross(circle.v_axis());
    let n2 = other.u_axis().cross(other.v_axis());
    if (circle.center() - other.center()).length() > tol
        || (circle.radius() - other.radius()).abs() > tol
        || n1.cross(n2).length() > 1e-12
    {
        return Ok(None);
    }
    // Along the first arc's circle from its far end through `vertex`, and
    // on by the second arc's sweep, the same way.
    let (from, through) = if first.is_forward() {
        (a0, a1)
    } else {
        (a1, a0)
    };
    let way = (through - from).signum();
    let sweep = (b1 - b0).abs();
    let to = way.mul_add(sweep, through);
    let middle = way.mul_add(0.5 * sweep, through);
    if (to - from).abs() >= TAU - 1e-9
        || (circle.evaluate(to) - topo.vertex(end)?.point()).length() > tol
        || (circle.evaluate(from) - topo.vertex(start)?.point()).length() > tol
        || (circle.evaluate(middle) - other.evaluate(0.5 * (b0 + b1))).length() > tol
    {
        return Ok(None);
    }
    // No other edge of the body ends at `vertex`, and every wire that uses
    // the arcs runs from one into the other there, one way or the other.
    for wire in body {
        let m = wire.len();
        for (index, oe) in wire.iter().enumerate() {
            let data = topo.edge(oe.edge())?;
            let touches = data.start() == vertex || data.end() == vertex;
            if touches && oe.edge() != first.edge() && oe.edge() != second.edge() {
                if slit.contains(&oe.edge()) {
                    continue;
                }
                return Ok(None);
            }
            let next = wire[(index + 1) % m];
            let previous = wire[(index + m - 1) % m];
            let reversed = |o: OrientedEdge| OrientedEdge::new(o.edge(), !o.is_forward());
            if same(*oe, first) && !same(next, second) {
                return Ok(None);
            }
            if same(*oe, second) && !same(previous, first) {
                return Ok(None);
            }
            if same(*oe, reversed(second)) && !same(next, reversed(first)) {
                return Ok(None);
            }
            if same(*oe, reversed(first)) && !same(previous, reversed(second)) {
                return Ok(None);
            }
        }
    }
    let (trim, forward) = if way > 0.0 {
        ((from, to), true)
    } else {
        ((to, from), false)
    };
    let tolerance = match (a.tolerance(), b.tolerance()) {
        (Some(x), Some(y)) => Some(x.max(y)),
        (x, y) => x.or(y),
    };
    Ok(Some(Join {
        vertex,
        first,
        second,
        start,
        end,
        circle: circle.clone(),
        trim,
        forward,
        tolerance,
    }))
}

/// Join away the vertex of `face`'s outer wire that a split at `point`
/// would land beside, when nothing but the way the rim was cut put it there:
/// the vertex nearest `point` within `reach` lies farther from it than
/// [`VERTEX_TOL`] and its own tolerance (so a split there makes a new vertex
/// beside it rather than taking it over), it joins two arcs of one circle
/// and nothing else of the body ends at it, every wire of the body runs from
/// one arc into the other there, and neither it nor the arcs are among what
/// the caller keeps. A boss rim cut at the middle of an arc (as a fuse
/// leaves it) is such a vertex; a seam's foot, where a ruling ends too, is
/// not. The arcs become one arc of the same circle in every face of the
/// body, so a split at `point` cuts it exactly there, leaving no arc a hair
/// long. Returns whether a vertex was joined away.
///
/// # Errors
///
/// Returns [`BlendError`] when a read or a rewrite fails.
pub fn join_rim_split_beside(
    topo: &mut Topology,
    edit: &mut BodyEdit<'_>,
    face: FaceId,
    point: Point3,
    reach: f64,
    keep_vertices: &[VertexId],
    keep_edges: &[EdgeId],
) -> Result<bool, BlendError> {
    let uses = topo.wire(topo.face(face)?.outer_wire())?.edges().to_vec();
    let mut nearest: Option<(VertexId, f64)> = None;
    for oe in &uses {
        let vertex = oe.oriented_start(topo.edge(oe.edge())?);
        let distance = (topo.vertex(vertex)?.point() - point).length();
        if distance <= reach && nearest.is_none_or(|(_, best)| distance < best) {
            nearest = Some((vertex, distance));
        }
    }
    let Some((vertex, distance)) = nearest else {
        return Ok(false);
    };
    if distance <= VERTEX_TOL
        || distance <= topo.vertex(vertex)?.tolerance()
        || keep_vertices.contains(&vertex)
    {
        return Ok(false);
    }
    let mut body: Vec<Vec<OrientedEdge>> = Vec::new();
    for other in edit.body_faces(topo) {
        let other = topo.face(other)?;
        for wire in std::iter::once(other.outer_wire()).chain(other.inner_wires().iter().copied()) {
            body.push(topo.wire(wire)?.edges().to_vec());
        }
    }
    let Some(join) = join_at(topo, &uses, vertex, &body, &[], keep_edges)? else {
        return Ok(false);
    };
    join_arcs(topo, edit, &join, face)?;
    Ok(true)
}

/// Replace the two arcs of `join` by the one arc they make, in every wire of
/// the body that uses them (`face` names the failure).
fn join_arcs(
    topo: &mut Topology,
    edit: &mut BodyEdit<'_>,
    join: &Join,
    face: FaceId,
) -> Result<(), BlendError> {
    let (low, high) = if join.forward {
        (join.start, join.end)
    } else {
        (join.end, join.start)
    };
    let mut edge = Edge::with_tolerance(
        low,
        high,
        EdgeCurve::Circle(join.circle.clone()),
        join.tolerance,
    );
    edge.set_trim(Some(join.trim));
    let joined = topo.add_edge(edge);
    let along = OrientedEdge::new(joined, join.forward);
    let against = OrientedEdge::new(joined, !join.forward);
    let reversed = |o: OrientedEdge| OrientedEdge::new(o.edge(), !o.is_forward());
    edit.rewrite_wires(topo, None, |_, wire| {
        let uses = wire.edges();
        let m = uses.len();
        if !uses
            .iter()
            .any(|oe| oe.edge() == join.first.edge() || oe.edge() == join.second.edge())
        {
            return Ok(None);
        }
        for index in 0..m {
            let next = (index + 1) % m;
            let replacement = if same(uses[index], join.first) && same(uses[next], join.second) {
                along
            } else if same(uses[index], reversed(join.second))
                && same(uses[next], reversed(join.first))
            {
                against
            } else {
                continue;
            };
            let mut rebuilt = Vec::with_capacity(m - 1);
            for (k, &oe) in uses.iter().enumerate() {
                if k == index {
                    rebuilt.push(replacement);
                } else if k != next {
                    rebuilt.push(oe);
                }
            }
            return Ok(Some(Wire::new(rebuilt, wire.is_closed())?));
        }
        Err(BlendError::TrimmingFailure { face })
    })?;
    Ok(())
}

fn apply(
    topo: &mut Topology,
    edit: &mut BodyEdit<'_>,
    face: FaceId,
    plan: &Plan,
) -> Result<FaceId, BlendError> {
    let failure = || BlendError::TrimmingFailure { face };
    // Take the slit out: the outer wire and the ring.
    edit.rebound_face(
        topo,
        face,
        plan.layout.outer.uses.clone(),
        vec![plan.layout.ring.uses.clone()],
    )?;
    // Join the arcs at its ends.
    for join in &plan.joins {
        join_arcs(topo, edit, join, face)?;
    }
    // Split the rim and the ring where the new slit stands.
    let current = |edit: &BodyEdit<'_>| edit.replacements().get(&face).copied().unwrap_or(face);
    let wires = |topo: &Topology,
                 at: FaceId|
     -> Result<(Vec<OrientedEdge>, Vec<OrientedEdge>), BlendError> {
        let data = topo.face(at)?;
        let [ring] = data.inner_wires() else {
            return Err(failure());
        };
        Ok((
            topo.wire(data.outer_wire())?.edges().to_vec(),
            topo.wire(*ring)?.edges().to_vec(),
        ))
    };
    let (outer, _) = wires(topo, current(edit))?;
    let foot =
        trimmer::split_wire_at_reusing(topo, edit, &outer, plan.foot, VERTEX_TOL, VERTEX_TOL)?
            .ok_or_else(failure)?;
    let (_, ring) = wires(topo, current(edit))?;
    let top = trimmer::split_wire_at_reusing(topo, edit, &ring, plan.top, VERTEX_TOL, VERTEX_TOL)?
        .ok_or_else(failure)?;
    // The new slit, up from the rim to the ring and back.
    let (outer, ring) = wires(topo, current(edit))?;
    let starts = |uses: &[OrientedEdge]| -> Result<Vec<VertexId>, BlendError> {
        uses.iter()
            .map(|oe| Ok(oe.oriented_start(topo.edge(oe.edge())?)))
            .collect()
    };
    let (outer_starts, ring_starts) = (starts(&outer)?, starts(&ring)?);
    let Some(at) = ring_starts.iter().position(|&v| v == top) else {
        return Err(failure());
    };
    if outer_starts.iter().filter(|&&v| v == foot).count() != 1 || ring_starts.contains(&foot) {
        return Err(failure());
    }
    // Its pieces meet where the old ones did, along the ruling.
    let (low, high) = (topo.vertex(foot)?.point(), topo.vertex(top)?.point());
    let mut stops = Vec::with_capacity(plan.layout.breaks.len() + 2);
    stops.push(foot);
    for &fraction in &plan.layout.breaks {
        stops.push(topo.add_vertex(Vertex::new(low + (high - low) * fraction, VERTEX_TOL)));
    }
    stops.push(top);
    let pieces: Vec<EdgeId> = stops
        .windows(2)
        .map(|pair| topo.add_edge(Edge::new(pair[0], pair[1], EdgeCurve::Line)))
        .collect();
    let mut inners = Vec::with_capacity(plan.layout.groups.len());
    for &(first, end) in &plan.layout.groups {
        let held = &pieces[first..end];
        let mut inner = Vec::with_capacity(2 * held.len() + ring.len());
        inner.extend(held.iter().map(|&piece| OrientedEdge::new(piece, true)));
        if end == pieces.len() {
            inner.extend(ring[at..].iter().chain(&ring[..at]).copied());
        }
        inner.extend(
            held.iter()
                .rev()
                .map(|&piece| OrientedEdge::new(piece, false)),
        );
        inners.push(inner);
    }
    let moved = edit.rebound_face(topo, face, outer, inners)?;
    // The face reads as one walk again.
    let walks = remus_topology::touching_cycles::chart_walks(topo, topo.face(moved)?, true)?;
    if !walks.spliced || !walks.holes.is_empty() {
        return Err(failure());
    }
    log::debug!(
        "seam slit of face {face:?} moved from {:.6} to {:.6} rad",
        plan.layout.angle,
        plan.angle
    );
    Ok(moved)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used)]

    use std::f64::consts::{FRAC_PI_2, PI, TAU};

    use super::{Stretch, gap};

    #[test]
    fn a_stretch_runs_the_short_way_round() {
        let s = Stretch::between(0.25, 0.75);
        assert!((s.from - 0.25).abs() < 1e-15 && (s.sweep - 0.5).abs() < 1e-15);
        // Across the period: from 350° to 10° is 20°, not 340°.
        let (a, b) = (350f64.to_radians(), 10f64.to_radians());
        for s in [Stretch::between(a, b), Stretch::between(b, a)] {
            assert!((s.from - a).abs() < 1e-12, "{s:?}");
            assert!((s.sweep - 20f64.to_radians()).abs() < 1e-12, "{s:?}");
        }
        let point = Stretch::between(1.0, 1.0);
        assert!(point.sweep.abs() < f64::EPSILON);
    }

    #[test]
    fn a_stretch_holds_what_lies_within_its_margin() {
        let s = Stretch::between(-0.1, 0.1);
        for angle in [-0.1, 0.0, 0.1, TAU, TAU - 0.05, -TAU + 0.05] {
            assert!(s.holds(angle, 0.0), "{angle}");
        }
        assert!(!s.holds(0.11, 0.0));
        assert!(s.holds(0.11, 0.02));
        assert!(!s.holds(-0.13, 0.02));
        assert!(!s.holds(PI, 0.5));
        // A point stretch holds only what its margin reaches.
        let p = Stretch::between(FRAC_PI_2, FRAC_PI_2);
        assert!(p.holds(FRAC_PI_2 + 1e-9, 1e-8));
        assert!(!p.holds(FRAC_PI_2 + 1e-7, 1e-8));
    }

    #[test]
    fn distances_to_a_stretch_go_the_short_way_round() {
        let s = Stretch::between(0.0, 0.5);
        assert!(s.distance(0.25).abs() < f64::EPSILON);
        assert!((s.distance(0.75) - 0.25).abs() < 1e-15);
        assert!((s.distance(TAU - 0.25) - 0.25).abs() < 1e-12);
        assert!((s.distance(PI + 0.25) - (PI - 0.25)).abs() < 1e-12);
        assert!((gap(0.1, TAU - 0.1) - 0.2).abs() < 1e-12);
    }
}
