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
use remus_math::vec::{Point3, Vec3};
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
    #[cfg_attr(target_arch = "wasm32", inline(never))]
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
    #[cfg_attr(target_arch = "wasm32", inline(never))]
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
#[cfg_attr(target_arch = "wasm32", inline(never))]
fn gap(a: f64, b: f64) -> f64 {
    let d = (a - b).rem_euclid(TAU);
    d.min(TAU - d)
}

/// The face's cylinder frame, for angles and heights.
struct Frame {
    cylinder: CylindricalSurface,
}

impl Frame {
    #[cfg_attr(target_arch = "wasm32", inline(never))]
    fn angle(&self, p: Point3) -> f64 {
        let d = p - self.cylinder.origin();
        d.dot(self.cylinder.y_axis())
            .atan2(d.dot(self.cylinder.x_axis()))
    }

    /// The offset of `p` from the axis, square to it.
    #[cfg_attr(target_arch = "wasm32", inline(never))]
    fn off(&self, p: Point3) -> Vec3 {
        let d = p - self.cylinder.origin();
        d - self.cylinder.axis() * self.cylinder.axis().dot(d)
    }

    /// Whether the segment `a`–`b` lies along one ruling of the cylinder.
    fn ruling(&self, a: Point3, b: Point3, tol: f64) -> bool {
        let (a, b) = (self.off(a), self.off(b));
        (a - b).length() <= tol && (a.length() - self.cylinder.radius()).abs() <= tol
    }

    fn height(&self, p: Point3) -> f64 {
        self.cylinder.axis().dot(p - self.cylinder.origin())
    }

    #[cfg_attr(target_arch = "wasm32", inline(never))]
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
        let mut starts = Vec::new();
        let mut pieces = Vec::new();
        for oe in &uses {
            let edge = topo.edge(oe.edge())?;
            let start = oe.oriented_start(edge);
            let a = topo.vertex(edge.start())?.point();
            let b = topo.vertex(edge.end())?.point();
            starts.push((start, frame.angle(if oe.is_forward() { a } else { b })));
            pieces.push(match edge.curve() {
                EdgeCurve::Line => {
                    if !frame.ruling(a, b, tol) {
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
                | EdgeCurve::Parabola(_)
                | EdgeCurve::PerpendicularCylinderSection(_) => return Ok(None),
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
    let FaceSurface::Cylinder(cylinder) = data.surface() else {
        return Ok(None);
    };
    let frame = Frame {
        cylinder: cylinder.clone(),
    };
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
    let mut body = body_wires(topo, edit, Some(face))?;
    for wire in &body {
        if wire.iter().any(|oe| layout.slit.contains(&oe.edge())) {
            return Ok(None);
        }
    }
    body.push(layout.outer.uses.clone());
    body.push(layout.ring.uses.clone());

    // Join the rim arcs either side of the slit's ends; an end inside a
    // stretch to keep clear must go.
    let mut joins = Vec::new();
    let inside = clear.iter().any(|s| s.holds(layout.angle, margin));
    for (read, vertex) in [(&layout.outer, layout.foot), (&layout.ring, layout.top)] {
        match join_at(topo, &read.uses, vertex, &body, &layout.slit, keep_edges)? {
            Some(join) => joins.push(join),
            None if inside => return Ok(None),
            None => {}
        }
    }
    let mut joined: Vec<VertexId> = Vec::new();
    for join in &joins {
        joined.push(join.vertex);
    }
    let foot_height = frame.height(topo.vertex(layout.foot)?.point());

    // Candidate rulings: every vertex left, and the middle of every gap
    // between them and the stretches' ends.
    let reads = [&layout.outer, &layout.ring];
    let mut candidates: Vec<f64> = Vec::new();
    for read in reads {
        for &(vertex, angle) in &read.starts {
            if !joined.contains(&vertex) {
                candidates.push(angle);
            }
        }
    }
    let mut angles: Vec<f64> = Vec::new();
    angles.extend_from_slice(&candidates);
    for stretch in clear {
        angles.push(stretch.from);
        angles.push(stretch.from + stretch.sweep);
    }
    for angle in &mut angles {
        *angle = angle.rem_euclid(TAU);
    }
    angles.compact_sort_by(f64::total_cmp);
    let mut kept = 0;
    for index in 0..angles.len() {
        if kept == 0 || (angles[index] - angles[kept - 1]).abs() > angular {
            angles[kept] = angles[index];
            kept += 1;
        }
    }
    angles.truncate(kept);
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
        let mut clearance = f64::INFINITY;
        for stretch in clear {
            clearance = clearance.min(stretch.distance(angle));
        }
        for read in reads {
            for &(vertex, other) in &read.starts {
                if joined.contains(&vertex) || Some(vertex) == at(foot) || Some(vertex) == at(top) {
                    continue;
                }
                clearance = clearance.min(gap(angle, other));
            }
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
        foot,
        top,
    }))
}

/// Read `face` as the unified boss layout, or `None`.
fn layout(topo: &Topology, frame: &Frame, face: FaceId) -> Result<Option<Layout>, BlendError> {
    let data = topo.face(face)?;
    let mut wires: Vec<&[OrientedEdge]> = Vec::new();
    wires.push(topo.wire(data.outer_wire())?.edges());
    for &wire in data.inner_wires() {
        wires.push(topo.wire(wire)?.edges());
    }
    let (outer, inners) = (wires[0], &wires[1..]);
    // The slit: straight edges used once each way, in inner wires only.
    let mut slit: Vec<EdgeId> = Vec::new();
    for wire in &wires {
        for oe in *wire {
            let (mut count, mut forward) = (0_usize, 0_usize);
            for uses in &wires {
                for other in *uses {
                    if other.edge() == oe.edge() {
                        count += 1;
                        forward += usize::from(other.is_forward());
                    }
                }
            }
            if count == 2
                && forward == 1
                && !slit.contains(&oe.edge())
                && matches!(topo.edge(oe.edge())?.curve(), EdgeCurve::Line)
            {
                slit.push(oe.edge());
            }
        }
    }
    if slit.is_empty() || outer.iter().any(|oe| slit.contains(&oe.edge())) {
        return Ok(None);
    }
    // Every inner wire holds a piece of the slit; what is left of them once
    // it is taken out is the ring, one closed chain.
    let mut ring: Vec<OrientedEdge> = Vec::new();
    let mut rings = 0_usize;
    for wire in inners {
        let before = ring.len();
        for &oe in *wire {
            if !slit.contains(&oe.edge()) {
                ring.push(oe);
            }
        }
        if ring.len() == before + wire.len() {
            return Ok(None);
        }
        rings += usize::from(ring.len() > before);
    }
    if rings != 1 {
        return Ok(None);
    }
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
    if degree.len() != slit.len() + 1 {
        return Ok(None);
    }
    let Some(outer) = Read::of(topo, frame, outer.to_vec())? else {
        return Ok(None);
    };
    let Some(ring) = Read::of(topo, frame, ring)? else {
        return Ok(None);
    };
    // Its two ends: the foot, which the outer wire passes once and the ring
    // never, and the top, the other way round. Its inner vertices touch
    // nothing else of the face.
    let (mut foot, mut top) = (None, None);
    for &(vertex, count) in &degree {
        let (mut in_outer, mut in_ring) = (0_usize, 0_usize);
        for &(v, _) in &outer.starts {
            in_outer += usize::from(v == vertex);
        }
        for &(v, _) in &ring.starts {
            in_ring += usize::from(v == vertex);
        }
        let end = match (count, in_outer, in_ring) {
            (2, 0, 0) => continue,
            (1, 1, 0) => &mut foot,
            (1, 0, 1) => &mut top,
            _ => return Ok(None),
        };
        if end.replace(vertex).is_some() {
            return Ok(None);
        }
    }
    let (Some(foot), Some(top)) = (foot, top) else {
        return Ok(None);
    };
    // The slit's pieces in order up from the foot, where they meet, and
    // which of them each inner wire holds: the move keeps all of it, so the
    // face keeps its wires and the pieces their places along the slit.
    let mut chain: Vec<EdgeId> = Vec::new();
    let mut meets: Vec<VertexId> = Vec::new();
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
    let mut breaks = Vec::new();
    let mut last = 0.0;
    for &vertex in &meets {
        let fraction = (frame.height(topo.vertex(vertex)?.point()) - low) / (high - low);
        if !fraction.is_finite() || fraction <= last || fraction >= 1.0 {
            return Ok(None);
        }
        breaks.push(fraction);
        last = fraction;
    }
    // Each inner wire holds both uses of a run of pieces; as every piece is
    // used twice and only in inner wires, the runs then share no piece and
    // cover the slit.
    let mut groups = Vec::new();
    for wire in inners {
        let (mut first, mut end, mut uses, mut holds_ring) = (usize::MAX, 0, 0, false);
        for oe in *wire {
            let Some(piece) = chain.iter().position(|&edge| edge == oe.edge()) else {
                holds_ring = true;
                continue;
            };
            let mut count = 0_usize;
            for other in *wire {
                count += usize::from(other.edge() == oe.edge());
            }
            if count != 2 {
                return Ok(None);
            }
            first = first.min(piece);
            end = end.max(piece + 1);
            uses += 1;
        }
        if uses == 0 || 2 * (end - first) != uses || holds_ring != (end == chain.len()) {
            return Ok(None);
        }
        groups.push((first, end));
    }
    let slit = chain;
    let tol = VERTEX_TOL.max(1e-12 * frame.cylinder.radius());
    let mut angle: Option<f64> = None;
    for &edge in &slit {
        let data = topo.edge(edge)?;
        let (a, b) = (
            topo.vertex(data.start())?.point(),
            topo.vertex(data.end())?.point(),
        );
        if !frame.ruling(a, b, tol)
            || angle.is_some_and(|first| {
                (frame.off(a) - frame.off(frame.point(first, 0.0))).length() > tol
            })
        {
            return Ok(None);
        }
        if angle.is_none() {
            angle = Some(frame.angle(a));
        }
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
/// nothing at all) holds apart: the first arc's circle, run on from its end
/// the way the second arc runs, carries every point of the second arc to
/// within the rounding of the numbers they are read from, and the joined
/// trim, as it is stored, ends where the second arc does ([`carries`]),
/// however either circle is stored (its frame turned or reversed, its trim
/// run either way or any number of turns on) and whatever the tolerances
/// of the vertices (two circles a loose vertex holds together stay apart,
/// so neither arc's trim moves); in every wire of the body they run on into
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
    let (from_vertex, to_vertex) = (topo.vertex(start)?, topo.vertex(end)?);
    // The first arc runs from `from` through `through` on its circle, the
    // second from `onto` to `beyond` on its own; the joined arc runs on from
    // `through` by the second's sweep, to `to` as stored.
    let (from, through) = if first.is_forward() {
        (a0, a1)
    } else {
        (a1, a0)
    };
    let (onto, beyond) = if second.is_forward() {
        (b0, b1)
    } else {
        (b1, b0)
    };
    let way = (through - from).signum();
    let sweep = (beyond - onto).abs();
    let to = way.mul_add(sweep, through);
    // A join covers at most one turn. Allow rounding on that scale only:
    // neither a large parameter origin nor a small radius can buy extra arc.
    let advance = (to - through) * way;
    if advance <= 0.0
        || (advance - sweep).abs() > 16.0 * f64::EPSILON * TAU
        || (to - from).abs() >= TAU - 1e-9
        || !carries(
            [circle, other],
            [through, onto],
            [way, beyond - onto],
            [to, beyond],
        )
        || (circle.evaluate(to) - to_vertex.point()).length() > to_vertex.tolerance()
        || (circle.evaluate(from) - from_vertex.point()).length() > from_vertex.tolerance()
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

/// Whether the first circle, run on from its parameter `through` the way
/// the second runs from its parameter `onto` (`ways`: the sign of each
/// one's parameter along its arc), traces the second where it lies, and
/// ends at its parameter `to` where the second does at `beyond`: neither a
/// point of the second nor its end stands off the point of the first it is
/// carried to by more than the rounding of the numbers they are read from,
/// in any coordinate.
///
/// Each circle is read at its own end, in the frame of its radius `e` and
/// its tangent the way it runs `t` there (the sine and cosine of the stored
/// parameter, so whole turns of it, near or far, move neither frame); at
/// an angle `θ` on from the ends the difference of the two points is
/// `Δc + A cos θ + B sin θ` (`A = r₂e₂ − r₁e₁`, `B = r₂t₂ − r₁t₁`), so in
/// each coordinate it is at most `|Δc| + √(A² + B²)` over the whole circle,
/// in length whatever the radius, and bounds a turned or tilted frame,
/// another centre or radius, and a phase off the meeting. Traversal must
/// agree even when the radius fits inside the distance allowance.
/// Compare the stored ends in a common local frame to catch a joined
/// trim that rounds short of the second arc's end or past it. The rounding
/// allowed is that coordinate's own (its magnitude in the two centres, not
/// the others': a part far along one axis does not loosen the others) and
/// the radii's, never past [`VERTEX_TOL`].
fn carries(
    [circle, other]: [&Circle3D; 2],
    [through, onto]: [f64; 2],
    ways: [f64; 2],
    [to, beyond]: [f64; 2],
) -> bool {
    let frame = |c: &Circle3D, t: f64, way: f64| {
        let (u, v, r) = (c.u_axis(), c.v_axis(), c.radius());
        let (s, k) = t.sin_cos();
        ((u * k + v * s) * r, (v * k - u * s) * (way.signum() * r))
    };
    let (e1, t1) = frame(circle, through, ways[0]);
    let (e2, t2) = frame(other, onto, ways[1]);
    let axis = |c: &Circle3D| c.u_axis().cross(c.v_axis());
    if t1.dot(t2) <= 0.0 || axis(circle).dot(axis(other)) * ways[0] * ways[1] <= 0.0 {
        return false;
    }
    let (a, b) = (e2 - e1, t2 - t1);
    let (c1, c2) = (circle.center(), other.center());
    // Subtract the radii before adding the centre offset. Forming both
    // world points first can erase a short sweep or separate equal ends.
    let shift = c2 - c1;
    let miss = shift + (frame(other, beyond, ways[1]).0 - frame(circle, to, ways[0]).0);
    let radii = 4.0 * (circle.radius() + other.radius());
    (0..3).all(|i| {
        let rounding = 16.0 * f64::EPSILON * (c1.0[i].abs() + c2.0[i].abs() + radii);
        let rounding = rounding.min(VERTEX_TOL);
        shift.0[i].abs() + a.0[i].hypot(b.0[i]) <= rounding && miss.0[i].abs() <= rounding
    })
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
    let body = body_wires(topo, edit, None)?;
    let Some(join) = join_at(topo, &uses, vertex, &body, &[], keep_edges)? else {
        return Ok(false);
    };
    join_arcs(topo, edit, &join, face)?;
    Ok(true)
}

/// The uses of every wire of every face of the body but `skip`.
fn body_wires(
    topo: &Topology,
    edit: &BodyEdit<'_>,
    skip: Option<FaceId>,
) -> Result<Vec<Vec<OrientedEdge>>, BlendError> {
    let mut body = Vec::new();
    for face in edit.body_faces(topo) {
        if Some(face) == skip {
            continue;
        }
        face_wires(topo, face, &mut body)?;
    }
    Ok(body)
}

/// Push the uses of `face`'s outer wire, then of each inner wire, to `into`.
fn face_wires(
    topo: &Topology,
    face: FaceId,
    into: &mut Vec<Vec<OrientedEdge>>,
) -> Result<(), BlendError> {
    let data = topo.face(face)?;
    into.push(topo.wire(data.outer_wire())?.edges().to_vec());
    for &wire in data.inner_wires() {
        into.push(topo.wire(wire)?.edges().to_vec());
    }
    Ok(())
}

/// Replace the two arcs of `join` by the one arc they make, in every wire of
/// the body that uses them, every other wire kept as it is (`face` names the
/// failure).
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
    let mut at = None;
    let mut feet = 0_usize;
    for (index, oe) in ring.iter().enumerate() {
        let start = oe.oriented_start(topo.edge(oe.edge())?);
        if start == foot {
            return Err(failure());
        }
        if start == top && at.is_none() {
            at = Some(index);
        }
    }
    for oe in &outer {
        feet += usize::from(oe.oriented_start(topo.edge(oe.edge())?) == foot);
    }
    let Some(at) = at else {
        return Err(failure());
    };
    if feet != 1 {
        return Err(failure());
    }
    // Its pieces meet where the old ones did, along the ruling.
    let (low, high) = (topo.vertex(foot)?.point(), topo.vertex(top)?.point());
    let mut stops = Vec::new();
    stops.push(foot);
    for &fraction in &plan.layout.breaks {
        stops.push(topo.add_vertex(Vertex::new(low + (high - low) * fraction, VERTEX_TOL)));
    }
    stops.push(top);
    let mut pieces: Vec<EdgeId> = Vec::new();
    for pair in stops.windows(2) {
        pieces.push(topo.add_edge(Edge::new(pair[0], pair[1], EdgeCurve::Line)));
    }
    let mut inners = Vec::new();
    for &(first, end) in &plan.layout.groups {
        let held = &pieces[first..end];
        let mut inner = Vec::new();
        for &piece in held {
            inner.push(OrientedEdge::new(piece, true));
        }
        if end == pieces.len() {
            inner.extend_from_slice(&ring[at..]);
            inner.extend_from_slice(&ring[..at]);
        }
        for &piece in held.iter().rev() {
            inner.push(OrientedEdge::new(piece, false));
        }
        inners.push(inner);
    }
    let moved = edit.rebound_face(topo, face, outer, inners)?;
    // The face reads as one walk again.
    let walks = remus_topology::touching_cycles::chart_walks(topo, topo.face(moved)?, true)?;
    if !walks.spliced || !walks.holes.is_empty() {
        return Err(failure());
    }
    Ok(moved)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use std::f64::consts::{FRAC_PI_2, PI, TAU};

    use remus_math::curves::Circle3D;
    use remus_math::det_hash::DetHashMap;
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::Topology;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::{Face, FaceId, FaceSurface};
    use remus_topology::validation;
    use remus_topology::vertex::{Vertex, VertexId};
    use remus_topology::wire::{OrientedEdge, Wire, WireId};

    use super::{Stretch, gap, join_rim_split_beside};
    use crate::body_edit::EditScope;

    /// A rim: the circle of `radius` about `centre` square to z, cut at the
    /// angles `cuts` (from x).
    #[derive(Clone, Copy)]
    struct Rim {
        centre: Point3,
        radius: f64,
        cuts: [f64; 3],
    }

    /// The rim of radius 10 about the origin, cut at 0, 2 and 4 rad.
    fn rim() -> Rim {
        Rim {
            centre: Point3::new(0.0, 0.0, 0.0),
            radius: 10.0,
            cuts: [0.0, 2.0, 4.0],
        }
    }

    impl Rim {
        /// The rim moved by `by`.
        fn moved(self, by: Vec3) -> Self {
            Self {
                centre: self.centre + by,
                ..self
            }
        }

        fn at(&self, angle: f64) -> Point3 {
            self.centre + Vec3::new(angle.cos(), angle.sin(), 0.0) * self.radius
        }

        /// The rim's circle, its frame turned by `frame`.
        fn circle(&self, frame: f64) -> Circle3D {
            Circle3D::with_axes(
                self.centre,
                Vec3::new(0.0, 0.0, 1.0),
                self.radius,
                Vec3::new(frame.cos(), frame.sin(), 0.0),
                Vec3::new(-frame.sin(), frame.cos(), 0.0),
            )
            .unwrap()
        }

        /// How close two points of the rim agree at its placement.
        fn close(&self) -> f64 {
            let reach = self.centre.0.iter().fold(self.radius, |m, c| m + c.abs());
            1e-14 * reach.max(1.0)
        }
    }

    /// An arc of `circle` from `a` to `b`, its trim `(ta, tb)`, used the way
    /// `forward` says (stored from `b` to `a` when not).
    fn arc(
        topo: &mut Topology,
        circle: Circle3D,
        (a, b): (VertexId, VertexId),
        (ta, tb): (f64, f64),
        forward: bool,
    ) -> OrientedEdge {
        let (start, end, trim) = if forward {
            (a, b, (ta, tb))
        } else {
            (b, a, (tb, ta))
        };
        let mut edge = Edge::new(start, end, EdgeCurve::Circle(circle));
        edge.set_trim(Some(trim));
        OrientedEdge::new(topo.add_edge(edge), forward)
    }

    fn square(topo: &mut Topology, x: f64, y: f64) -> WireId {
        let corners = [(0.0, 0.0), (0.0, 0.1), (0.1, 0.1), (0.1, 0.0)]
            .map(|(dx, dy)| topo.add_vertex(Vertex::new(Point3::new(x + dx, y + dy, 0.0), 1e-7)));
        let uses = (0..4)
            .map(|k| {
                let edge = Edge::new(corners[k], corners[(k + 1) % 4], EdgeCurve::Line);
                OrientedEdge::new(topo.add_edge(edge), true)
            })
            .collect();
        topo.add_wire(Wire::new(uses, true).unwrap())
    }

    /// A planar face, the use of its rim's arc beside the cut and the rim.
    struct Disc {
        topo: Topology,
        face: FaceId,
        middle: OrientedEdge,
        rim: Rim,
    }

    /// A disc bounded by `rim`, three arcs cut at its `cuts`, holed by
    /// `holes` small squares. The arc between the second and third cuts
    /// lies on `middle`'s circle with its trim (`None`: the rim's own),
    /// used forward when `forward`; its far end has tolerance
    /// `far_tolerance`.
    fn disc(
        rim: Rim,
        holes: usize,
        middle: Option<(Circle3D, (f64, f64))>,
        forward: bool,
        far_tolerance: f64,
    ) -> Disc {
        let mut topo = Topology::new();
        let [c0, c1, c2] = rim.cuts;
        let [zero, cut, far] = rim
            .cuts
            .map(|angle| topo.add_vertex(Vertex::new(rim.at(angle), 1e-7)));
        topo.vertex_mut(far)
            .unwrap()
            .set_tolerance(far_tolerance)
            .unwrap();
        let first = arc(&mut topo, rim.circle(0.0), (zero, cut), (c0, c1), true);
        let (circle, trim) = middle.unwrap_or_else(|| (rim.circle(0.0), (c1, c2)));
        let second = arc(&mut topo, circle, (cut, far), trim, forward);
        let third = arc(
            &mut topo,
            rim.circle(0.0),
            (far, zero),
            (c2, c0 + TAU),
            true,
        );
        let outer = topo.add_wire(Wire::new(vec![first, second, third], true).unwrap());
        let inners = (0..holes)
            .map(|k| {
                let (i, j) = (k % 16, k / 16);
                #[allow(clippy::cast_precision_loss)]
                square(
                    &mut topo,
                    0.6f64.mul_add(i as f64, rim.centre.x() - 5.0),
                    0.6f64.mul_add(j as f64, rim.centre.y() - 4.0),
                )
            })
            .collect();
        let face = topo.add_face(Face::new(
            outer,
            inners,
            FaceSurface::Plane {
                normal: Vec3::new(0.0, 0.0, 1.0),
                d: rim.centre.z(),
            },
        ));
        Disc {
            topo,
            face,
            middle: second,
            rim,
        }
    }

    /// The points a use runs through: its start, its middle, its end.
    fn trace(topo: &Topology, oe: OrientedEdge) -> [Point3; 3] {
        let edge = topo.edge(oe.edge()).unwrap();
        let EdgeCurve::Circle(circle) = edge.curve() else {
            panic!("not an arc");
        };
        let (t0, t1) = edge.strict_domain().unwrap();
        let (from, to) = if oe.is_forward() { (t0, t1) } else { (t1, t0) };
        [from, f64::midpoint(from, to), to].map(|t| circle.evaluate(t))
    }

    /// The use runs along the rim from `from` to `to` (angles), through the
    /// rim's point halfway between them.
    fn assert_trace(disc: &Disc, oe: OrientedEdge, from: f64, to: f64, label: &str) {
        let rim = &disc.rim;
        let expected = [from, f64::midpoint(from, to), to].map(|angle| rim.at(angle));
        for (got, want) in trace(&disc.topo, oe).into_iter().zip(expected) {
            assert!(
                (got - want).length() < rim.close(),
                "{label}: runs through {got:?}, not {want:?}"
            );
        }
    }

    /// Join the rim's cut at its second cut from a split 5e-7 along the rim:
    /// the joined face, or `None` when nothing was joined (and nothing
    /// made).
    fn join(disc: &mut Disc) -> Option<FaceId> {
        let point = disc.rim.at(disc.rim.cuts[1] + 5e-7 / disc.rim.radius);
        join_near(disc, point)
    }

    fn join_near(disc: &mut Disc, point: Point3) -> Option<FaceId> {
        let wires = disc.topo.wires().slot_len();
        let edges = disc.topo.edges().slot_len();
        let mut scope = EditScope::new(&disc.topo, [disc.face]).unwrap();
        let mut replacements = DetHashMap::default();
        let mut edit = scope.edit(&mut replacements);
        let joined =
            join_rim_split_beside(&mut disc.topo, &mut edit, disc.face, point, 1e-5, &[], &[])
                .unwrap();
        if !joined {
            assert!(replacements.is_empty());
            assert_eq!(disc.topo.wires().slot_len(), wires, "a wire was made");
            assert_eq!(disc.topo.edges().slot_len(), edges, "an edge was made");
            return None;
        }
        Some(replacements[&disc.face])
    }

    /// The joined rim's arc runs from the first cut to the third on the
    /// rim's own circle, through the cut it joined away.
    fn assert_joined_rim(disc: &Disc, face: FaceId, label: &str) {
        let outer = disc
            .topo
            .wire(disc.topo.face(face).unwrap().outer_wire())
            .unwrap();
        assert_eq!(outer.edges().len(), 2, "{label}");
        let [c0, _, c2] = disc.rim.cuts;
        assert_trace(disc, outer.edges()[0], c0, c2, label);
    }

    /// A cut of one rim joined away leaves every hole wire of the face as it
    /// was: one new wire, the rim's, and the input face unchanged.
    #[test]
    fn a_rim_join_keeps_every_untouched_wire() {
        let mut disc = disc(rim(), 128, None, true, 1e-7);
        let before = disc.topo.face(disc.face).unwrap().clone();
        let (wires, live) = (disc.topo.wires().slot_len(), disc.topo.wires().len());
        let joined = join(&mut disc).expect("the cut is joined away");
        assert_eq!(disc.topo.wires().slot_len(), wires + 1, "wires made");
        assert_eq!(disc.topo.wires().len(), live + 1, "live wires");
        let after = disc.topo.face(joined).unwrap();
        assert_eq!(after.inner_wires(), before.inner_wires(), "hole wires");
        assert_ne!(after.outer_wire(), before.outer_wire());
        assert_joined_rim(&disc, joined, "128 holes");
        // The input face is untouched.
        let input = disc.topo.face(disc.face).unwrap();
        assert_eq!(input.outer_wire(), before.outer_wire());
        assert_eq!(input.inner_wires(), before.inner_wires());
        assert_eq!(disc.topo.wire(input.outer_wire()).unwrap().edges().len(), 3);
    }

    /// The placements every rim is read at: the origin, a million up z, a
    /// million out along x and y, and a semicircle of radius 1e8.
    fn rims() -> Vec<Rim> {
        let semicircle = Rim {
            radius: 1e8,
            cuts: [0.0, 2.0, 2.0 + PI],
            ..rim()
        };
        vec![
            rim(),
            rim().moved(Vec3::new(0.0, 0.0, 1e6)),
            rim().moved(Vec3::new(1e6, -1e6, 0.0)),
            semicircle,
        ]
    }

    /// One circle however it is stored: its frame turned, its trim run the
    /// other way, its frame reversed with its ends exchanged and its trim
    /// mapped to `(−t₁, −t₀)` (the review's equivalent storage, and the
    /// same with the trim a turn on), the use flipped to match. Each use is
    /// read first: it runs from the cut to the far end the rim's own way
    /// round, through the rim's point between them. The arcs join, both
    /// trims kept, at every placement.
    #[test]
    fn arcs_of_one_circle_however_stored_join() {
        for rim in rims() {
            let [_, c1, c2] = rim.cuts;
            let reversed = rim.circle(0.0).reversed();
            let cases = [
                ("own", rim.circle(0.0), (c1, c2), true),
                ("turned 0.3", rim.circle(0.3), (c1 - 0.3, c2 - 0.3), true),
                ("turned -1.1", rim.circle(-1.1), (c1 + 1.1, c2 + 1.1), true),
                ("descending trim", rim.circle(0.0), (c1, c2), false),
                (
                    "turned 2.5, descending",
                    rim.circle(2.5),
                    (c1 - 2.5, c2 - 2.5),
                    false,
                ),
                ("frame reversed", reversed.clone(), (-c1, -c2), false),
                (
                    "frame reversed, a turn on",
                    reversed,
                    (TAU - c1, TAU - c2),
                    false,
                ),
            ];
            for (name, circle, trim, forward) in cases {
                let label = format!("{name} at {:?} r {}", rim.centre, rim.radius);
                let mut disc = disc(rim, 0, Some((circle, trim)), forward, 1e-7);
                assert_trace(&disc, disc.middle, c1, c2, &label);
                let joined = join(&mut disc).unwrap_or_else(|| panic!("{label}: not joined"));
                assert_joined_rim(&disc, joined, &label);
            }
        }
    }

    /// A circle through the cut's ends that is not the rim's: moved off it
    /// along its bisector or tangent to it at the cut (the review's
    /// witnesses: 8e-5 off with a far vertex of 9e-5, and 8e-9 off read
    /// with the rim a million up z, where its centre's height loosened the
    /// test of the others), run the same way or reversed. Nothing is joined
    /// and nothing made, so the arc's trim stays where it was.
    #[test]
    fn arcs_of_another_circle_are_not_joined() {
        let normal = Vec3::new(0.0, 0.0, 1.0);
        for rim in rims().into_iter().take(3) {
            let [_, c1, c2] = rim.cuts;
            let (cut, far) = (rim.at(c1), rim.at(c2));
            let mut cases = Vec::new();
            for offset in [8e-5, -8e-5, 1e-6, -1e-6, 8e-9, -8e-9] {
                let bisector = f64::midpoint(c1, c2);
                let centre = rim.centre + Vec3::new(bisector.cos(), bisector.sin(), 0.0) * offset;
                let moved = Circle3D::with_axes(
                    centre,
                    normal,
                    (cut - centre).length(),
                    Vec3::new(1.0, 0.0, 0.0),
                    Vec3::new(0.0, 1.0, 0.0),
                )
                .unwrap();
                cases.push(moved);
                let centre = rim.centre + Vec3::new(c1.cos(), c1.sin(), 0.0) * offset;
                let tangent = Circle3D::with_axes(
                    centre,
                    normal,
                    rim.radius - offset,
                    Vec3::new(1.0, 0.0, 0.0),
                    Vec3::new(0.0, 1.0, 0.0),
                )
                .unwrap();
                cases.push(tangent);
            }
            // Each arc's trim runs from the cut to the far end the rim's way
            // round (its frame's angles near the rim's).
            let near = |t: f64, old: f64| old + (t - old + PI).rem_euclid(TAU) - PI;
            for circle in cases {
                let trim = (near(circle.project(cut), c1), near(circle.project(far), c2));
                for forward in [true, false] {
                    let label = format!("{circle:?} {forward}");
                    let mut disc = disc(rim, 0, Some((circle.clone(), trim)), forward, 9e-5);
                    let [from, middle, to] = trace(&disc.topo, disc.middle);
                    assert!((from - cut).length() < rim.close(), "{label}: from");
                    // Its far end and middle near the rim's (a circle
                    // tangent at the cut leaves the far end by 1.2e-4).
                    assert!((to - far).length() < 2e-4, "{label}: to");
                    let halfway = rim.at(f64::midpoint(c1, c2));
                    assert!((middle - halfway).length() < 2e-4, "{label}: middle");
                    let before = disc.topo.edge(disc.middle.edge()).unwrap().clone();
                    assert!(join(&mut disc).is_none(), "{label}: joined");
                    let after = disc.topo.edge(disc.middle.edge()).unwrap();
                    assert_eq!(after.trim(), before.trim(), "{label}");
                }
            }
        }
    }

    /// The review's tilted semicircle: the rim of radius 1e8 cut at 2 and
    /// 2 + π, the arc between turned 5e-13 rad about the diameter through
    /// its ends. Its ends stay on the rim's, its middle stands 5e-5 off;
    /// it is not joined. Untilted, the same arc joins (above).
    #[test]
    fn an_arc_tilted_about_its_ends_is_not_joined() {
        let rim = rims()[3];
        let [_, c1, c2] = rim.cuts;
        let axis = Vec3::new(c1.cos(), c1.sin(), 0.0);
        let tilt: f64 = 5e-13;
        // Rodrigues: turn `w` by `tilt` about `axis`.
        let turn = |w: Vec3| {
            w * tilt.cos() + axis.cross(w) * tilt.sin() + axis * (axis.dot(w) * (1.0 - tilt.cos()))
        };
        let tilted = Circle3D::with_axes(
            rim.centre,
            turn(Vec3::new(0.0, 0.0, 1.0)),
            rim.radius,
            turn(Vec3::new(1.0, 0.0, 0.0)),
            turn(Vec3::new(0.0, 1.0, 0.0)),
        )
        .unwrap();
        let mut disc = disc(rim, 0, Some((tilted, (c1, c2))), true, 1e-7);
        let [start, middle, end] = trace(&disc.topo, disc.middle);
        assert!((start - rim.at(c1)).length() < 1e-7);
        assert!((end - rim.at(c2)).length() < 1e-7);
        let off = (middle - rim.at(f64::midpoint(c1, c2))).length();
        assert!((off - 5e-5).abs() < 1e-6, "middle {off} off");
        let before = disc.topo.edge(disc.middle.edge()).unwrap().clone();
        assert!(join(&mut disc).is_none(), "tilted: joined");
        let after = disc.topo.edge(disc.middle.edge()).unwrap();
        assert_eq!(after.trim(), before.trim());
    }

    /// An arc from the cut to the far end the other way round the rim (the
    /// rest of its circle, back over the first arc), stored on the rim's own
    /// circle or on it reversed: each use is read first, running from the
    /// cut through the rim's point opposite the first arc's; it is not
    /// joined.
    #[test]
    fn an_arc_running_the_other_way_round_is_not_joined() {
        for rim in rims() {
            let [_, c1, c2] = rim.cuts;
            let cases = [
                ("own", rim.circle(0.0), (c1, c2 - TAU), false),
                (
                    "frame reversed",
                    rim.circle(0.0).reversed(),
                    (-c1, TAU - c2),
                    true,
                ),
            ];
            for (name, circle, trim, forward) in cases {
                let label = format!("{name} at {:?} r {}", rim.centre, rim.radius);
                let mut disc = disc(rim, 0, Some((circle, trim)), forward, 1e-7);
                assert_trace(&disc, disc.middle, c1, c2 - TAU, &label);
                assert!(join(&mut disc).is_none(), "{label}: joined");
            }
        }
    }

    /// Store the trim of the disc's first arc (from its first cut to its
    /// second) as `trim`, a whole number of turns on, say.
    fn set_first_trim(disc: &mut Disc, trim: (f64, f64)) {
        let outer = disc.topo.face(disc.face).unwrap().outer_wire();
        let first = disc.topo.wire(outer).unwrap().edges()[0].edge();
        disc.topo.edge_mut(first).unwrap().set_trim(Some(trim));
    }

    /// The disc is a valid input: its rim closes, every vertex holds the
    /// ends of its edges and every edge's domain is strict.
    fn assert_valid_input(disc: &Disc) {
        let face = disc.topo.face(disc.face).unwrap();
        validation::validate_wire_closed(disc.topo.wire(face.outer_wire()).unwrap(), &disc.topo)
            .unwrap();
        for (vertex, _) in disc.topo.vertices().iter() {
            validation::validate_vertex_ball(&disc.topo, vertex).unwrap();
        }
        for (_, edge) in disc.topo.edges().iter() {
            edge.strict_domain().unwrap();
        }
    }

    /// The review's rounded trim: the first arc's trim ends at
    /// `A = 2147487350.1268253` (the rim's cut `p` some 3.4e8 turns on, where
    /// a parameter's spacing is 4.8e-7), the second arc runs 1.5e-7 or
    /// 3.6e-7 on from `p` on the rim's own circle, and the far vertex
    /// holds 2e-6. The joined trim would end at `A` plus the second arc's
    /// sweep, which rounds to `A` (the arc swallowed) or to `A + 4.8e-7`
    /// (the arc run 1.2e-6 past its end): neither ends where the second arc
    /// does, so nothing is joined and nothing made. Read from `p`, where
    /// its sweep holds, the same rim joins.
    #[test]
    fn a_joined_trim_that_cannot_end_where_the_second_arc_does_is_not_made() {
        let through = 2_147_487_350.126_825_3_f64;
        let phase = through.sin().atan2(through.cos());
        for sweep in [1.5e-7, 3.6e-7] {
            let landed = through + sweep - through;
            assert!((landed - sweep).abs() > 1e-7, "{sweep}: lands at {landed}");
            let rim = Rim {
                cuts: [phase - 2.0, phase, phase + sweep],
                ..rim()
            };
            for (anchor, joins) in [(through, false), (phase, true)] {
                let label = format!("sweep {sweep}, first arc ending at {anchor}");
                let mut disc = disc(rim, 0, None, true, 2e-6);
                set_first_trim(&mut disc, (anchor - 2.0, anchor));
                assert_valid_input(&disc);
                let [start, middle, end] = trace(&disc.topo, disc.middle);
                assert!(
                    (end - start).length() > 0.99 * rim.radius * sweep,
                    "{label}"
                );
                assert!(
                    (middle - start).length() > 0.49 * rim.radius * sweep,
                    "{label}"
                );
                let before = disc.topo.edge(disc.middle.edge()).unwrap().clone();
                let joined = join(&mut disc);
                if joins {
                    let joined = joined.unwrap_or_else(|| panic!("{label}: not joined"));
                    assert_joined_rim(&disc, joined, &label);
                } else {
                    assert!(joined.is_none(), "{label}: joined");
                    let after = disc.topo.edge(disc.middle.edge()).unwrap();
                    assert_eq!(after.trim(), before.trim(), "{label}");
                }
            }
        }
    }

    /// The review's periodic anchor: the first arc's trim ends at
    /// `A = 2147487356.25` or at the rim's cut `p` it lies on, and the
    /// second arc's circle is the rim's with its frame turned to `p − 2`,
    /// trimmed `[2, 3]`. Both ends of each use lie on the rim's points;
    /// the arcs join either way, read at each arc's own end.
    #[test]
    fn arcs_of_one_circle_join_however_far_along_their_parameter() {
        let through = 2_147_487_356.25_f64;
        let phase = through.sin().atan2(through.cos());
        let rim = Rim {
            cuts: [phase - 2.0, phase, phase + 1.0],
            ..rim()
        };
        for anchor in [phase, through] {
            let label = format!("first arc ending at {anchor}");
            let middle = Some((rim.circle(phase - 2.0), (2.0, 3.0)));
            let mut disc = disc(rim, 0, middle, true, 1e-7);
            set_first_trim(&mut disc, (anchor - 2.0, anchor));
            assert_valid_input(&disc);
            assert_trace(&disc, disc.middle, phase, phase + 1.0, &label);
            let turned = rim.circle(0.0);
            assert!((turned.evaluate(anchor) - rim.at(phase)).length() < rim.close());
            assert!((turned.evaluate(anchor + 1.0) - rim.at(phase + 1.0)).length() < rim.close());
            let joined = join(&mut disc).unwrap_or_else(|| panic!("{label}: not joined"));
            assert_joined_rim(&disc, joined, &label);
        }
    }

    /// Whole turns loosen nothing (the review's witness): the rim's arc from
    /// 2 to 4 rad refitted with its centre 8e-9 along its bisector, both
    /// arcs' trims a whole number of turns on (none, one, 25 000), is not
    /// joined at any count and placement, its middle 3.7e-9 off the rim's;
    /// the rim's own circle, trimmed as many turns on, joins at every count
    /// and placement, the joined trim running from the first arc's start
    /// to the second's end as stored.
    #[test]
    fn whole_turns_loosen_nothing() {
        let normal = Vec3::new(0.0, 0.0, 1.0);
        let near = |t: f64, old: f64| old + (t - old + PI).rem_euclid(TAU) - PI;
        for rim in rims().into_iter().take(3) {
            let [c0, c1, c2] = rim.cuts;
            let (cut, far) = (rim.at(c1), rim.at(c2));
            for turns in [0.0, 1.0, 25_000.0] {
                let turn = turns * TAU;
                for offset in [8e-9, -8e-9, 0.0] {
                    let label = format!("{offset} off, {turns} turns on, at {:?}", rim.centre);
                    let bisector = f64::midpoint(c1, c2);
                    let centre =
                        rim.centre + Vec3::new(bisector.cos(), bisector.sin(), 0.0) * offset;
                    let (circle, trim) = if offset == 0.0 {
                        (rim.circle(0.0), (c1 + turn, c2 + turn))
                    } else {
                        let refit = Circle3D::with_axes(
                            centre,
                            normal,
                            (cut - centre).length(),
                            Vec3::new(1.0, 0.0, 0.0),
                            Vec3::new(0.0, 1.0, 0.0),
                        )
                        .unwrap();
                        let trim = (
                            near(refit.project(cut), c1) + turn,
                            near(refit.project(far), c2) + turn,
                        );
                        (refit, trim)
                    };
                    let mut disc = disc(rim, 0, Some((circle, trim)), true, 1e-7);
                    let first = (c0 + turn, c1 + turn);
                    set_first_trim(&mut disc, first);
                    assert_valid_input(&disc);
                    let [start, middle, end] = trace(&disc.topo, disc.middle);
                    assert!((start - cut).length() < 2e-8, "{label}: start");
                    assert!((end - far).length() < 2e-8, "{label}: end");
                    let off = (middle - rim.at(bisector)).length();
                    let before = disc.topo.edge(disc.middle.edge()).unwrap().clone();
                    let joined = join(&mut disc);
                    if offset == 0.0 {
                        let joined = joined.unwrap_or_else(|| panic!("{label}: not joined"));
                        let outer = disc.topo.face(joined).unwrap().outer_wire();
                        let uses = disc.topo.wire(outer).unwrap().edges().to_vec();
                        assert_eq!(uses.len(), 2, "{label}");
                        let edge = disc.topo.edge(uses[0].edge()).unwrap();
                        assert_eq!(edge.trim(), Some((first.0, trim.1)), "{label}");
                    } else {
                        assert!((off - 3.68e-9).abs() < 1e-9, "{label}: middle {off} off");
                        assert!(joined.is_none(), "{label}: joined");
                        let after = disc.topo.edge(disc.middle.edge()).unwrap();
                        assert_eq!(after.trim(), before.trim(), "{label}");
                    }
                }
            }
        }
    }

    #[test]
    fn a_large_translation_cannot_hide_a_lost_sweep() {
        let anchor = 2_147_485_925.414_557_f64;
        let phase = anchor.sin().atan2(anchor.cos());
        for sweep in [1.5e-7, 3.6e-7] {
            // The stored end rounds back to the join or past the far end.
            let local = Rim {
                cuts: [phase - 2.0, phase, phase + sweep],
                ..rim()
            };
            assert!((local.at(phase + sweep) - local.at(anchor + sweep)).length() > 1e-6);
            for x in [0.0, -34_359_738_368.0] {
                let rim = local.moved(Vec3::new(x, 0.0, 0.0));
                let mut disc = disc(rim, 0, None, true, 1e-7);
                set_first_trim(&mut disc, (anchor - 2.0, anchor));
                // Keep the far vertex distinct even when both ends round to the same x.
                let far = disc.topo.edge(disc.middle.edge()).unwrap().end();
                disc.topo
                    .vertex_mut(far)
                    .unwrap()
                    .set_point(rim.at(phase + sweep) + Vec3::new(0.0, 1e-9, 0.0));
                assert_valid_input(&disc);
                let before = format!("{:?}", disc.topo.to_image());
                assert!(
                    join_near(&mut disc, rim.at(phase - 4e-7)).is_none(),
                    "x={x}, sweep={sweep}"
                );
                assert_eq!(format!("{:?}", disc.topo.to_image()), before);
            }
        }
    }

    // At these placements even a wrong trim can pass a world-space point
    // comparison. Check the stored parameters on the original frame too.
    fn assert_joined_trim(disc: &Disc, joined: FaceId) {
        let outer = disc.topo.face(joined).unwrap().outer_wire();
        let first = disc.topo.wire(outer).unwrap().edges()[0];
        let [start, _, end] = disc.rim.cuts;
        assert_eq!(
            disc.topo.edge(first.edge()).unwrap().trim(),
            Some((start, end))
        );
    }

    #[test]
    fn a_large_translation_preserves_a_turned_frame_join() {
        for x in [0.0, 4_294_967_296.0] {
            let rim = rim().moved(Vec3::new(x, 0.0, 0.0));
            let middle = (rim.circle(0.2), (1.8, 3.8));
            let mut disc = disc(rim, 0, Some(middle), true, 2e-6);
            assert_valid_input(&disc);
            let joined = join_near(&mut disc, rim.at(2.0 - 5e-8))
                .unwrap_or_else(|| panic!("x={x}: equivalent arc refused"));
            assert_joined_rim(&disc, joined, "turned frame");
            assert_joined_trim(&disc, joined);
        }
    }

    #[test]
    fn joined_end_must_fit_its_own_vertex_ball() {
        let rim = rim().moved(Vec3::new(4_294_967_296.0, 0.0, 0.0));
        let turned = rim.circle(0.2);
        let endpoint = turned.evaluate(3.8);
        let miss = (rim.circle(0.0).evaluate(4.0) - endpoint).length();
        assert!(miss > 1e-7 && miss < 2e-6);
        for far_tol in [2e-6, 1e-8] {
            let mut disc = disc(rim, 0, Some((turned.clone(), (1.8, 3.8))), true, far_tol);
            // Both incident arcs agree on the far vertex before joining.
            let outer = disc.topo.face(disc.face).unwrap().outer_wire();
            let last = disc.topo.wire(outer).unwrap().edges()[2].edge();
            let edge = disc.topo.edge_mut(last).unwrap();
            edge.set_curve(EdgeCurve::Circle(turned.clone()));
            edge.set_trim(Some((3.8, TAU - 0.2)));
            let (far, first) = (edge.start(), edge.end());
            disc.topo.vertex_mut(far).unwrap().set_point(endpoint);
            disc.topo
                .vertex_mut(first)
                .unwrap()
                .set_tolerance(2e-6)
                .unwrap();
            assert_valid_input(&disc);
            let before = format!("{:?}", disc.topo.to_image());
            let joined = join_near(&mut disc, rim.at(2.0 - 5e-8));
            if far_tol >= miss {
                assert_joined_trim(&disc, joined.unwrap());
            } else {
                assert!(joined.is_none(), "borrowed the first vertex's tolerance");
                assert_eq!(format!("{:?}", disc.topo.to_image()), before);
            }
            validation::validate_vertex_ball(&disc.topo, far).unwrap();
            validation::validate_vertex_ball(&disc.topo, first).unwrap();
        }
    }

    #[test]
    fn a_small_placed_circle_cannot_hide_an_extra_radian() {
        let anchor = 9_007_199_254_740_992.0_f64;
        let phase = anchor.sin().atan2(anchor.cos());
        let sweep = 1.01;
        assert!((anchor + sweep - anchor - sweep).abs() > 0.98);
        for x in [0.0, 2e7] {
            let centre = Point3::new(x, x, 0.0);
            let point = centre + Vec3::new(phase.cos(), phase.sin(), 0.0) * 2e-7;
            // At the large anchor a two-radian span is exactly representable.
            for (angle, span, fits) in [
                (phase, sweep, true),
                (anchor, 2.0, true),
                (anchor, sweep, false),
            ] {
                let rim = Rim {
                    centre,
                    radius: 6e-8,
                    cuts: [phase - 2.0, phase, phase + span],
                };
                let mut disc = disc(rim, 0, None, true, 1e-7);
                set_first_trim(&mut disc, (angle - 2.0, angle));
                assert_valid_input(&disc);
                let before = format!("{:?}", disc.topo.to_image());
                let joined = join_near(&mut disc, point);
                if fits {
                    let outer = disc.topo.face(joined.unwrap()).unwrap().outer_wire();
                    let first = disc.topo.wire(outer).unwrap().edges()[0];
                    assert_eq!(
                        disc.topo.edge(first.edge()).unwrap().trim(),
                        Some((angle - 2.0, angle + span))
                    );
                    assert_valid_input(&disc);
                } else {
                    assert!(joined.is_none(), "x={x}: overshot the retained arc");
                    assert_eq!(format!("{:?}", disc.topo.to_image()), before);
                }
            }
        }
    }

    #[test]
    fn an_advancing_trim_can_still_overshoot_its_local_endpoint() {
        let anchor = 2_147_485_925.414_557_f64;
        let phase = anchor.sin().atan2(anchor.cos());
        let sweep = 4.3e-7;
        let to = anchor + sweep;
        assert!(to > anchor);
        let local = Rim {
            cuts: [phase - 2.0, phase, phase + sweep],
            ..rim()
        };
        let rim = local.moved(Vec3::new(-34_359_738_368.0, 0.0, 0.0));
        let circle = rim.circle(0.0);
        assert!((local.at(to) - local.at(phase + sweep)).length() > 4e-7);
        assert!((circle.evaluate(to) - circle.evaluate(phase + sweep)).length() < 1e-7);
        // Exercise the local endpoint test independently of the span check.
        assert!(!super::carries(
            [&circle, &circle],
            [anchor, phase],
            [1.0, sweep],
            [to, phase + sweep],
        ));
        let mut disc = disc(rim, 0, None, true, 1e-7);
        set_first_trim(&mut disc, (anchor - 2.0, anchor));
        assert_valid_input(&disc);
        assert!(join_near(&mut disc, rim.at(phase - 4e-7)).is_none());
    }

    #[test]
    fn opposite_traversal_is_refused_even_inside_the_rounding_allowance() {
        let phase = std::f64::consts::FRAC_PI_4;
        for sweep in [0.3, -0.3] {
            let rim = Rim {
                centre: Point3::new(2e7, 2e7, 0.0),
                radius: 6e-8,
                cuts: [0.1, phase, phase + sweep],
            };
            let mut disc = disc(rim, 0, None, true, 1e-7);
            assert_valid_input(&disc);
            let before = format!("{:?}", disc.topo.to_image());
            // On this tiny circle the opposite point is nearest the cut
            // only for the backtracking case. Aim radially for the control.
            let point = if sweep > 0.0 {
                rim.centre + Vec3::new(phase.cos(), phase.sin(), 0.0) * 2e-7
            } else {
                rim.at(0.1 + PI)
            };
            let distance = (rim.at(phase) - point).length();
            assert!(distance > 1e-7 && distance < 1e-5);
            assert!(distance < (rim.at(0.1) - point).length());
            assert!(distance < (rim.at(phase + sweep) - point).length());
            let joined = join_near(&mut disc, point);
            if sweep > 0.0 {
                let face = joined.unwrap();
                assert_joined_rim(&disc, face, "forward");
                assert_joined_trim(&disc, face);
            } else {
                assert!(joined.is_none(), "opposite traversal joined");
                assert_eq!(format!("{:?}", disc.topo.to_image()), before);
            }
        }
    }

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
