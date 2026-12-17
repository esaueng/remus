//! One boundary walk for a face whose wires touch its outer wire.
//!
//! Chart readers (the tessellator's CDT, the classifier's trim polygons)
//! read a face as one outer loop and strictly interior hole loops. A
//! periodic face can hold the same region as several closed wires that meet
//! at vertices instead. Face unification after a Boolean merges faces split
//! along a carrier's seam and closes each cycle wherever a trace returns to
//! its start:
//!
//! - on a torus, the two band boundaries each wind the tube period, and the
//!   seam segments that joined them become zero-area slits (one edge
//!   traversed both ways) touching those loops at their shared vertices;
//! - on a cylinder wall that stands partly outside a block and rises above
//!   its top (a boss whose axis lies outside the block's footprint), the
//!   lower part, the seam slit below the block top and the full ring above
//!   it come out as three cycles through the seam's vertices.
//!
//! Every piece is valid topology, but no single one is a chart polygon: a
//! loop winding a period cannot lie inside the outer one, and a slit has no
//! interior.
//!
//! Two closed walks through a common vertex join into one closed walk over
//! the same oriented edges, so the material on their left is unchanged.
//! Where the outer walk passes that vertex once, the join is unique, and on
//! the merged face the joined walk is the cut-open chart's polygon, the walk
//! the faces had before they were merged (the seam traversed once each way,
//! as on a primitive cylinder's wall). Where the outer walk passes it more
//! than once (a vertex on a doubled seam, once on each side of the cut-open
//! chart), the corner the cycle belongs in is a geometric question this
//! module does not answer, and the cycle stays a hole.
//!
//! The torus keeps the splice it has always had: every touching cycle joins
//! the first visit of the vertex it shares, and the tessellator refuses a
//! walk whose lift does not close. On a cylinder only the boss-wall cycles
//! are spliced, recognised from their structure alone (never from trim
//! direction, coedge orientation or allocation order), and only on a wall
//! that has a periodic seam: one whose stored outer wire provably winds
//! once round the axis. Such a wall wraps the axis, and its chart is cut
//! open along the doubled rulings joining that wire to the cycles above it.
//! A wall whose outer wire winds zero times (a partial wall) has no
//! periodic seam: a doubled ruling on it is an ordinary slit, and nothing
//! is spliced. The seam is read from the wires, not from the carrier's
//! `u = 0` ruling: a boss built and moved has its seam edge wherever the
//! primitive put it, a quarter turn from the carrier's `x_axis` in the
//! generator's parts. The cycles:
//!
//! - a **slit**: one straight edge along a ruling of the cylinder (both
//!   ends at one angle round the axis, on its radius), traversed once each
//!   way;
//! - a **ring**: a closed chain of arcs of one circle coaxial with the
//!   cylinder, of its radius, turning once round the axis monotonically,
//!   optionally reached along a ruling edge traversed once each way (the
//!   slit's continuation up to the ring's level). Every arc's height and
//!   radius are compared over the whole cycle with one tolerance, so the
//!   reading does not depend on where the stored ring starts.
//!
//! Each joins the outer walk only at a vertex the walk passes exactly once,
//! and the joined walk is kept only if it provably turns round the axis zero
//! times, so it closes in the `(u, v)` chart. The turn count is exact: each
//! edge is cut into rational Bézier spans (lines, conic arcs at most a
//! quarter turn, NURBS spans by Bézier decomposition) and a span counts only
//! once its control hull is proven to stay inside an open half-plane through
//! the axis (subdividing where it is not), so its turn is the difference of
//! its end angles. Where that proof fails, the cycles keep their stored
//! reading as holes.
//!
//! Callers treat a splice as an optional first attempt: where the spliced
//! walk cannot be read (a mesher refuses it), they read the stored wires
//! exactly as they would without this module.

use crate::edge::EdgeCurve;
use crate::face::{Face, FaceSurface};
use crate::vertex::VertexId;
use crate::wire::OrientedEdge;
use crate::{Topology, TopologyError};
use remus_math::surfaces::CylindricalSurface;
use remus_math::vec::{Point3, Vec3};
use std::f64::consts::{PI, TAU};

/// A face's boundary as one outer walk and the holes that touch nothing.
#[derive(Debug, Clone)]
pub struct ChartWalks {
    /// The outer walk, with every spliced cycle joined in.
    pub outer: Vec<OrientedEdge>,
    /// The cycles not spliced into the outer walk, in face order.
    pub holes: Vec<Vec<OrientedEdge>>,
    /// Whether any cycle was spliced into the outer walk.
    pub spliced: bool,
}

/// Reads `face`'s wires, splicing touching cycles into the outer walk when
/// `splice` is set; otherwise the wires are returned exactly as stored.
///
/// With `splice` set, a torus face splices every inner cycle that shares a
/// vertex with the outer walk at the first such visit, and a cylinder face
/// splices only boss-wall slits and rings (see the module documentation).
/// Faces on other carriers, and faces where nothing qualifies, come back
/// exactly as stored. Each splice inserts the cycle, rotated to start at the
/// shared vertex, before the outer edge that starts there, so the walk stays
/// a head-to-tail chain of the stored oriented edges.
///
/// # Errors
///
/// Returns an error if a wire, edge or vertex of the face is missing.
pub fn chart_walks(
    topo: &Topology,
    face: &Face,
    splice: bool,
) -> Result<ChartWalks, TopologyError> {
    let stored = stored_walks(topo, face)?;
    if !splice || stored.holes.is_empty() {
        return Ok(stored);
    }
    match face.surface() {
        FaceSurface::Torus(_) => splice_at_first_visit(topo, stored),
        FaceSurface::Cylinder(cylinder) => splice_boss_wall(topo, cylinder, stored),
        // No other carrier has been seen holding its region in touching
        // cycles; each keeps its stored wires.
        FaceSurface::Plane { .. }
        | FaceSurface::Cone(_)
        | FaceSurface::Sphere(_)
        | FaceSurface::Nurbs(_) => Ok(stored),
    }
}

fn stored_walks(topo: &Topology, face: &Face) -> Result<ChartWalks, TopologyError> {
    Ok(ChartWalks {
        outer: topo.wire(face.outer_wire())?.edges().to_vec(),
        holes: face
            .inner_wires()
            .iter()
            .map(|&wire| Ok(topo.wire(wire)?.edges().to_vec()))
            .collect::<Result<Vec<_>, TopologyError>>()?,
        spliced: false,
    })
}

/// The torus splice: the first hole (in face order) with an edge starting
/// at a vertex where an outer edge starts joins the first such outer edge,
/// until no hole touches the walk.
fn splice_at_first_visit(
    topo: &Topology,
    mut walks: ChartWalks,
) -> Result<ChartWalks, TopologyError> {
    // Each pass removes one hole, so the loop is bounded by the hole count.
    'pass: loop {
        let outer_starts = starts(topo, &walks.outer)?;
        for hole_index in 0..walks.holes.len() {
            for (hole_at, vertex) in starts(topo, &walks.holes[hole_index])?
                .into_iter()
                .enumerate()
            {
                if let Some(outer_at) = outer_starts.iter().position(|&start| start == vertex) {
                    let mut cycle = walks.holes.remove(hole_index);
                    cycle.rotate_left(hole_at);
                    walks.outer.splice(outer_at..outer_at, cycle);
                    walks.spliced = true;
                    continue 'pass;
                }
            }
        }
        return Ok(walks);
    }
}

/// The cylinder splice: on a wall whose stored outer wire winds once round
/// the axis, boss-wall slits and rings join the outer walk at a vertex it
/// passes exactly once; the result stands only if the joined walk turns
/// round the axis zero times.
///
/// Only the exact boss-wall layout is admitted: the cycles connected to the
/// outer wire through shared vertices (directly or through one another) are
/// at most one seam slit and at most one full ring, and every one of them
/// joins. Anything else (two slits, two rings, any other touching cycle, a
/// cycle that finds no join) keeps the stored wires. Admission reads the
/// set of connected cycles, never their order, so it does not depend on
/// the order of the inner wires.
fn splice_boss_wall(
    topo: &Topology,
    cylinder: &CylindricalSurface,
    stored: ChartWalks,
) -> Result<ChartWalks, TopologyError> {
    // No periodic seam (or no proof of one): nothing is cut open.
    if !matches!(walk_turns(topo, cylinder, &stored.outer)?, Some(1 | -1)) {
        return Ok(stored);
    }
    let connected = connected_cycles(topo, &stored)?;
    if connected.is_empty() {
        return Ok(stored);
    }
    let (mut slits, mut rings) = (0_usize, 0_usize);
    for &hole_index in &connected {
        let hole = &stored.holes[hole_index];
        if boss_wall_attachments(topo, cylinder, hole)?.is_none() {
            return Ok(stored);
        }
        if hole.len() == 2 && is_doubled(hole[0], hole[1]) {
            slits += 1;
        } else {
            rings += 1;
        }
    }
    if slits > 1 || rings > 1 {
        return Ok(stored);
    }
    let mut walks = stored.clone();
    // Each pass removes one hole, so the loop is bounded by the hole count.
    'pass: loop {
        let outer_starts = starts(topo, &walks.outer)?;
        for hole_index in 0..walks.holes.len() {
            let hole = &walks.holes[hole_index];
            let Some(attach) = boss_wall_attachments(topo, cylinder, hole)? else {
                continue;
            };
            let hole_starts = starts(topo, hole)?;
            // Candidate joins: an attachment vertex the outer walk passes
            // exactly once. A cycle with no such vertex, or with more than
            // one, stays a hole.
            let mut joins = attach.iter().filter_map(|&hole_at| {
                let vertex = hole_starts[hole_at];
                let mut visits = outer_starts
                    .iter()
                    .enumerate()
                    .filter(|&(_, &start)| start == vertex);
                match (visits.next(), visits.next()) {
                    (Some((outer_at, _)), None) => Some((outer_at, hole_at)),
                    _ => None,
                }
            });
            let (Some((outer_at, hole_at)), None) = (joins.next(), joins.next()) else {
                continue;
            };
            // The cycle must touch the walk at the join alone.
            let join = hole_starts[hole_at];
            let touches_elsewhere = hole_starts
                .iter()
                .any(|vertex| *vertex != join && outer_starts.contains(vertex));
            if touches_elsewhere {
                continue;
            }
            let mut cycle = walks.holes.remove(hole_index);
            cycle.rotate_left(hole_at);
            walks.outer.splice(outer_at..outer_at, cycle);
            walks.spliced = true;
            continue 'pass;
        }
        break;
    }
    // Every connected cycle must have joined, or none stands.
    if walks.holes.len() + connected.len() != stored.holes.len()
        || walk_turns(topo, cylinder, &walks.outer)? != Some(0)
    {
        return Ok(stored);
    }
    Ok(walks)
}

/// The indices of the holes connected to the outer walk through shared
/// vertices, directly or through other such holes, in ascending order.
fn connected_cycles(topo: &Topology, walks: &ChartWalks) -> Result<Vec<usize>, TopologyError> {
    let mut reached = starts(topo, &walks.outer)?;
    let hole_starts = walks
        .holes
        .iter()
        .map(|hole| starts(topo, hole))
        .collect::<Result<Vec<_>, TopologyError>>()?;
    let mut connected = vec![false; walks.holes.len()];
    // Each pass connects at least one more hole, or stops.
    loop {
        let mut grew = false;
        for (index, vertices) in hole_starts.iter().enumerate() {
            if !connected[index] && vertices.iter().any(|vertex| reached.contains(vertex)) {
                connected[index] = true;
                reached.extend_from_slice(vertices);
                grew = true;
            }
        }
        if !grew {
            break;
        }
    }
    Ok((0..walks.holes.len())
        .filter(|&index| connected[index])
        .collect())
}

/// The positions in `hole` at which a boss-wall cycle may join the outer
/// walk (each the index of the edge leaving that vertex), or `None` if
/// `hole` is neither a slit nor a ring on `cylinder`.
///
/// A slit joins at either end of its ruling. A ring reached along a ruling
/// joins at the ruling's far end from the circle; a bare ring joins at any
/// of its vertices.
fn boss_wall_attachments(
    topo: &Topology,
    cylinder: &CylindricalSurface,
    hole: &[OrientedEdge],
) -> Result<Option<Vec<usize>>, TopologyError> {
    let n = hole.len();
    // Slit: one ruling traversed once each way.
    if n == 2 && is_doubled(hole[0], hole[1]) {
        return Ok(is_ruling(topo, cylinder, hole[0])?.then(|| vec![0, 1]));
    }
    // Ring reached along a ruling: rotated, `[L, arcs.., L reversed]`.
    for k in 0..n {
        let previous = hole[(k + n - 1) % n];
        if n >= 3 && is_doubled(previous, hole[k]) {
            if !is_ruling(topo, cylinder, hole[k])? {
                return Ok(None);
            }
            let arcs: Vec<OrientedEdge> = (1..n - 1).map(|i| hole[(k + i) % n]).collect();
            return Ok(is_full_turn(topo, cylinder, &arcs)?.then(|| vec![k]));
        }
    }
    // Bare ring.
    Ok(is_full_turn(topo, cylinder, hole)?.then(|| (0..n).collect()))
}

fn is_doubled(a: OrientedEdge, b: OrientedEdge) -> bool {
    a.edge() == b.edge() && a.is_forward() != b.is_forward()
}

/// The linear tolerance for comparing positions near `points`: the larger
/// vertex tolerance, at least 1e-7, plus rounding at their magnitude.
fn tolerance_near(topo: &Topology, vertices: &[VertexId]) -> Result<f64, TopologyError> {
    let mut tol = 1e-7_f64;
    let mut scale = 1.0_f64;
    for &vertex in vertices {
        let vertex = topo.vertex(vertex)?;
        tol = tol.max(vertex.tolerance());
        let p = vertex.point();
        scale = scale.max(p.x().abs()).max(p.y().abs()).max(p.z().abs());
    }
    Ok(1024.0f64.mul_add(f64::EPSILON * scale, tol))
}

/// The component of `offset` square to `axis` (a unit vector).
fn radial(offset: Vec3, axis: Vec3) -> Vec3 {
    offset - axis * offset.dot(axis)
}

/// Whether `oriented` is a straight edge along a ruling of `cylinder`: both
/// ends on the cylinder at one angle round the axis, and apart along it.
fn is_ruling(
    topo: &Topology,
    cylinder: &CylindricalSurface,
    oriented: OrientedEdge,
) -> Result<bool, TopologyError> {
    let edge = topo.edge(oriented.edge())?;
    if !matches!(edge.curve(), EdgeCurve::Line) || edge.start() == edge.end() {
        return Ok(false);
    }
    let tol = tolerance_near(topo, &[edge.start(), edge.end()])?;
    let axis = cylinder.axis();
    let a = topo.vertex(edge.start())?.point();
    let b = topo.vertex(edge.end())?.point();
    let (ra, rb) = (
        radial(a - cylinder.origin(), axis),
        radial(b - cylinder.origin(), axis),
    );
    Ok((ra - rb).length() <= tol
        && (ra.length() - cylinder.radius()).abs() <= tol
        && (b - a).dot(axis).abs() > tol)
}

/// Whether `arcs` is a closed chain of arcs of one circle coaxial with
/// `cylinder`, of its radius, turning once round the axis monotonically.
///
/// Each arc's turn is read from its stored trim and its circle's own frame,
/// signed by the coedge's direction, so the answer does not depend on how
/// the trim is stored (ascending or descending) or which way the edge runs.
/// Heights and radii are compared over the whole cycle (their spread, every
/// pair including the closing one) against one tolerance read from every
/// arc's vertices, so the answer does not depend on which arc comes first.
fn is_full_turn(
    topo: &Topology,
    cylinder: &CylindricalSurface,
    arcs: &[OrientedEdge],
) -> Result<bool, TopologyError> {
    if arcs.is_empty() {
        return Ok(false);
    }
    let axis = cylinder.axis();
    let mut vertices = Vec::with_capacity(2 * arcs.len());
    for &oriented in arcs {
        let edge = topo.edge(oriented.edge())?;
        vertices.extend([edge.start(), edge.end()]);
    }
    let tol = tolerance_near(topo, &vertices)?;
    let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut narrow, mut wide) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut total = 0.0_f64;
    let mut sign: Option<bool> = None;
    for &oriented in arcs {
        let edge = topo.edge(oriented.edge())?;
        let EdgeCurve::Circle(circle) = edge.curve() else {
            return Ok(false);
        };
        let Ok((t0, t1)) = edge.strict_domain() else {
            return Ok(false);
        };
        let frame_normal = circle.u_axis().cross(circle.v_axis());
        let along = frame_normal.dot(axis);
        let offset = circle.center() - cylinder.origin();
        if frame_normal.cross(axis).length() > 1e-9
            || radial(offset, axis).length() > tol
            || (circle.radius() - cylinder.radius()).abs() > tol
        {
            return Ok(false);
        }
        let height = offset.dot(axis);
        low = low.min(height);
        high = high.max(height);
        narrow = narrow.min(circle.radius());
        wide = wide.max(circle.radius());
        let direction = if oriented.is_forward() { 1.0 } else { -1.0 };
        let turn = (t1 - t0) * along.signum() * direction;
        let positive = turn > 0.0;
        if !turn.is_finite() || !(positive || turn < 0.0) || sign.is_some_and(|s| s != positive) {
            return Ok(false);
        }
        sign = Some(positive);
        total += turn;
    }
    Ok(high - low <= tol && wide - narrow <= tol && (total.abs() - TAU).abs() <= 1e-6)
}

/// How many times `walk` turns round `cylinder`'s axis, or `None` when that
/// cannot be proven.
///
/// The walk is read in the plane square to the axis, where each edge is a
/// chain of rational Bézier spans with positive weights ([`edge_spans`]). A
/// span lies in its control hull, so once every control point is proven to
/// lie in one open half-plane through the axis, the span's turn is the
/// difference of its end angles, taken in that half-plane. A span that
/// cannot be proven so is halved, at most [`MAX_SPAN_DEPTH`] times. Edges
/// are joined by the (tiny) turn between one edge's end and the next one's
/// start. `None` if an edge has no span form (a parabola or hyperbola, a
/// curve without an authoritative range), a span cannot be proven within
/// the work bound, or the total is not within 1e-6 rad of a whole number of
/// turns.
fn walk_turns(
    topo: &Topology,
    cylinder: &CylindricalSurface,
    walk: &[OrientedEdge],
) -> Result<Option<i64>, TopologyError> {
    let frame = PlaneFrame::of(cylinder);
    let mut total = 0.0_f64;
    let mut budget = MAX_SPANS;
    let mut first: Option<[f64; 2]> = None;
    let mut last: Option<[f64; 2]> = None;
    for &oriented in walk {
        let Some(mut spans) = edge_spans(topo, oriented, &frame)? else {
            return Ok(None);
        };
        if !oriented.is_forward() {
            spans.reverse();
            for span in &mut spans {
                span.reverse();
            }
        }
        for span in spans {
            let (Some(&(start, _)), Some(&(end, _))) = (span.first(), span.last()) else {
                return Ok(None);
            };
            match last {
                Some(before) => match turn_between(before, start) {
                    Some(step) => total += step,
                    None => return Ok(None),
                },
                None => first = Some(start),
            }
            let Some(turn) = span_turn(&span, frame.floor, MAX_SPAN_DEPTH, &mut budget) else {
                return Ok(None);
            };
            total += turn;
            last = Some(end);
        }
    }
    let (Some(first), Some(last)) = (first, last) else {
        return Ok(None);
    };
    let Some(step) = turn_between(last, first) else {
        return Ok(None);
    };
    total += step;
    let turns = (total / TAU).round();
    #[allow(clippy::cast_possible_truncation)]
    Ok(((total - turns * TAU).abs() <= 1e-6).then_some(turns as i64))
}

/// How many times a span may be halved before its turn counts as unproven.
const MAX_SPAN_DEPTH: u32 = 16;
/// The most spans one walk may be read as, halved spans included.
const MAX_SPANS: usize = 1 << 14;

/// The plane square to a cylinder's axis, in the cylinder's own frame.
struct PlaneFrame {
    origin: Point3,
    x: Vec3,
    y: Vec3,
    /// The distance from the axis below which a point is too near it for
    /// its angle to count.
    floor: f64,
}

impl PlaneFrame {
    fn of(cylinder: &CylindricalSurface) -> Self {
        Self {
            origin: cylinder.origin(),
            x: cylinder.x_axis(),
            y: cylinder.y_axis(),
            floor: 1e-9 * cylinder.radius(),
        }
    }

    fn project(&self, point: Point3) -> [f64; 2] {
        let offset = point - self.origin;
        [offset.dot(self.x), offset.dot(self.y)]
    }
}

/// A rational Bézier span in the plane square to the axis: its control
/// points with their weights, in curve order.
type Span = Vec<([f64; 2], f64)>;

/// The signed turn from `a` to `b` about the axis, in `(-π, π)`; `None` if
/// either point is at the axis or the two are opposite.
fn turn_between(a: [f64; 2], b: [f64; 2]) -> Option<f64> {
    let cross = a[0].mul_add(b[1], -(a[1] * b[0]));
    let dot = a[0].mul_add(b[0], a[1] * b[1]);
    let step = cross.atan2(dot);
    (a != [0.0, 0.0] && b != [0.0, 0.0] && step.abs() < PI - 1e-9).then_some(step)
}

/// The turn of `span` about the axis: the difference of its end angles once
/// its control hull is proven to lie in an open half-plane through the axis,
/// else that of its halves.
fn span_turn(span: &Span, floor: f64, depth: u32, budget: &mut usize) -> Option<f64> {
    *budget = budget.checked_sub(1)?;
    if span
        .iter()
        .any(|&(_, weight)| !(weight > 0.0 && weight.is_finite()))
    {
        return None;
    }
    let (reference, _) = *span.first()?;
    let near_axis = |q: [f64; 2]| q[0].hypot(q[1]) <= floor;
    if !near_axis(reference) {
        // Angles of every control point from the first one's, in (-π, π].
        let mut low = 0.0_f64;
        let mut high = 0.0_f64;
        let mut readable = true;
        for &(q, _) in span {
            if near_axis(q) {
                readable = false;
                break;
            }
            let cross = reference[0].mul_add(q[1], -(reference[1] * q[0]));
            let dot = reference[0].mul_add(q[0], reference[1] * q[1]);
            let angle = cross.atan2(dot);
            low = low.min(angle);
            high = high.max(angle);
        }
        if readable && high - low < PI - 1e-9 {
            let (end, _) = *span.last()?;
            return turn_between(reference, end);
        }
    }
    let depth = depth.checked_sub(1)?;
    let (left, right) = halve(span);
    Some(span_turn(&left, floor, depth, budget)? + span_turn(&right, floor, depth, budget)?)
}

/// The two halves of a rational Bézier span at its parameter midpoint (de
/// Casteljau in homogeneous coordinates).
fn halve(span: &Span) -> (Span, Span) {
    let mut row: Vec<[f64; 3]> = span.iter().map(|&(q, w)| [q[0] * w, q[1] * w, w]).collect();
    let n = row.len();
    let mut left = Vec::with_capacity(n);
    let mut right = Vec::with_capacity(n);
    let point = |h: [f64; 3]| ([h[0] / h[2], h[1] / h[2]], h[2]);
    for level in 0..n {
        left.push(point(row[0]));
        right.push(point(row[n - 1 - level]));
        for i in 0..n - 1 - level {
            row[i] = [
                0.5 * (row[i][0] + row[i + 1][0]),
                0.5 * (row[i][1] + row[i + 1][1]),
                0.5 * (row[i][2] + row[i + 1][2]),
            ];
        }
    }
    right.reverse();
    (left, right)
}

/// `oriented`'s edge as rational Bézier spans in the plane square to the
/// axis, running from the edge's start to its end (the edge's own sense,
/// not the coedge's); `None` for a curve with no such form here.
fn edge_spans(
    topo: &Topology,
    oriented: OrientedEdge,
    frame: &PlaneFrame,
) -> Result<Option<Vec<Span>>, TopologyError> {
    let edge = topo.edge(oriented.edge())?;
    if matches!(edge.curve(), EdgeCurve::Line) {
        let a = frame.project(topo.vertex(edge.start())?.point());
        let b = frame.project(topo.vertex(edge.end())?.point());
        return Ok(Some(vec![vec![(a, 1.0), (b, 1.0)]]));
    }
    let Ok((t0, t1)) = edge.strict_domain() else {
        return Ok(None);
    };
    let (lo, hi) = if t0 <= t1 { (t0, t1) } else { (t1, t0) };
    let mut spans = match edge.curve() {
        EdgeCurve::Circle(circle) => conic_spans(
            frame,
            circle.center(),
            circle.u_axis() * circle.radius(),
            circle.v_axis() * circle.radius(),
            lo,
            hi,
        ),
        EdgeCurve::Ellipse(ellipse) => conic_spans(
            frame,
            ellipse.center(),
            ellipse.u_axis() * ellipse.semi_major(),
            ellipse.v_axis() * ellipse.semi_minor(),
            lo,
            hi,
        ),
        EdgeCurve::NurbsCurve(curve) => nurbs_spans(frame, curve, lo, hi),
        // Not planar: no span in a plane frame.
        EdgeCurve::Line
        | EdgeCurve::Parabola(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::PerpendicularCylinderSection(_) => None,
    };
    if t0 > t1
        && let Some(spans) = &mut spans
    {
        spans.reverse();
        for span in spans.iter_mut() {
            span.reverse();
        }
    }
    Ok(spans)
}

/// The arc `center + u cos t + v sin t`, `t` in `[lo, hi]`, as rational
/// quadratic spans of at most a quarter turn of its parameter.
fn conic_spans(
    frame: &PlaneFrame,
    center: Point3,
    u: Vec3,
    v: Vec3,
    lo: f64,
    hi: f64,
) -> Option<Vec<Span>> {
    let sweep = hi - lo;
    if !(sweep.is_finite() && sweep > 0.0) {
        return None;
    }
    let pieces = (sweep / (0.5 * PI)).ceil().max(1.0);
    if pieces > 64.0 {
        return None;
    }
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let count = pieces as usize;
    let at = |t: f64| center + u * t.cos() + v * t.sin();
    #[allow(clippy::cast_precision_loss)]
    let spans = (0..count)
        .map(|k| {
            let a = sweep.mul_add(k as f64 / pieces, lo);
            let b = if k + 1 == count {
                hi
            } else {
                sweep.mul_add((k + 1) as f64 / pieces, lo)
            };
            let half = 0.5 * (b - a);
            let middle = 0.5 * (a + b);
            let weight = half.cos();
            let control = center + (u * middle.cos() + v * middle.sin()) * (1.0 / weight);
            vec![
                (frame.project(at(a)), 1.0),
                (frame.project(control), weight),
                (frame.project(at(b)), 1.0),
            ]
        })
        .collect();
    Some(spans)
}

/// `curve` over `[lo, hi]` as its Bézier spans.
fn nurbs_spans(
    frame: &PlaneFrame,
    curve: &remus_math::nurbs::curve::NurbsCurve,
    lo: f64,
    hi: f64,
) -> Option<Vec<Span>> {
    use remus_math::nurbs::decompose::curve_to_bezier_segments;
    use remus_math::nurbs::knot_ops::curve_split;
    let (start, end) = curve.domain();
    if !(lo >= start && hi <= end && lo < hi) {
        return None;
    }
    let mut piece = curve.clone();
    if hi < end && hi > lo {
        piece = curve_split(&piece, hi).ok()?.0;
    }
    if lo > start {
        piece = curve_split(&piece, lo).ok()?.1;
    }
    let segments = curve_to_bezier_segments(&piece).ok()?;
    Some(
        segments
            .iter()
            .map(|segment| {
                let p = segment.degree();
                segment
                    .control_points()
                    .iter()
                    .zip(segment.weights())
                    .take(p + 1)
                    .map(|(&point, &weight)| (frame.project(point), weight))
                    .collect()
            })
            .collect(),
    )
}

fn starts(topo: &Topology, wire: &[OrientedEdge]) -> Result<Vec<VertexId>, TopologyError> {
    wire.iter()
        .map(|oriented| Ok(oriented.oriented_start(topo.edge(oriented.edge())?)))
        .collect()
}

#[cfg(test)]
mod tests;
