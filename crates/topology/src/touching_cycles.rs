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
//! direction, coedge orientation or allocation order):
//!
//! - a **slit**: one straight edge along a ruling of the cylinder, traversed
//!   once each way;
//! - a **ring**: a closed chain of arcs of one circle coaxial with the
//!   cylinder, of its radius, turning once round the axis monotonically,
//!   optionally reached along a ruling edge traversed once each way (the
//!   slit's continuation up to the ring's level).
//!
//! Each joins the outer walk only at a vertex the walk passes exactly once,
//! and the joined walk is kept only if it turns round the axis zero times,
//! so it closes in the `(u, v)` chart. Otherwise every cycle keeps its
//! stored reading as a hole.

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

/// The cylinder splice: boss-wall slits and rings join the outer walk at a
/// vertex it passes exactly once; the result stands only if the joined walk
/// turns round the axis zero times.
fn splice_boss_wall(
    topo: &Topology,
    cylinder: &CylindricalSurface,
    stored: ChartWalks,
) -> Result<ChartWalks, TopologyError> {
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
    if walks.spliced && walk_turns(topo, cylinder, &walks.outer)? != Some(0) {
        return Ok(stored);
    }
    Ok(walks)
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
/// ends on the cylinder, at the same angle round its axis, and apart.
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
    Ok((ra.length() - cylinder.radius()).abs() <= tol
        && (rb.length() - cylinder.radius()).abs() <= tol
        && (ra - rb).length() <= tol
        && (b - a).dot(axis).abs() > tol)
}

/// Whether `arcs` is a closed chain of arcs of one circle coaxial with
/// `cylinder`, of its radius, turning once round the axis monotonically.
///
/// Each arc's turn is read from its stored trim and its circle's own frame,
/// signed by the coedge's direction, so the answer does not depend on how
/// the trim is stored (ascending or descending) or which way the edge runs.
fn is_full_turn(
    topo: &Topology,
    cylinder: &CylindricalSurface,
    arcs: &[OrientedEdge],
) -> Result<bool, TopologyError> {
    let axis = cylinder.axis();
    let mut level = None;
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
        let tol = tolerance_near(topo, &[edge.start(), edge.end()])?;
        let frame_normal = circle.u_axis().cross(circle.v_axis());
        let along = frame_normal.dot(axis);
        let offset = circle.center() - cylinder.origin();
        let height = offset.dot(axis);
        if frame_normal.cross(axis).length() > 1e-9
            || radial(offset, axis).length() > tol
            || (circle.radius() - cylinder.radius()).abs() > tol
            || level.is_some_and(|level: f64| (height - level).abs() > tol)
        {
            return Ok(false);
        }
        level = Some(height);
        let direction = if oriented.is_forward() { 1.0 } else { -1.0 };
        let turn = (t1 - t0) * along.signum() * direction;
        let positive = turn > 0.0;
        if !turn.is_finite() || !(positive || turn < 0.0) || sign.is_some_and(|s| s != positive) {
            return Ok(false);
        }
        sign = Some(positive);
        total += turn;
    }
    Ok(!arcs.is_empty() && (total.abs() - TAU).abs() <= 1e-6)
}

/// Samples per edge when reading how far a walk turns round the axis.
const TURN_SAMPLES: usize = 64;

/// How many times `walk` turns round `cylinder`'s axis, read from points
/// sampled along each edge over its own parameter range; `None` if a sample
/// lies near the axis, two consecutive samples are a quarter turn or more
/// apart, an edge has no authoritative range, or the total is not within
/// 1e-6 rad of a whole number of turns.
fn walk_turns(
    topo: &Topology,
    cylinder: &CylindricalSurface,
    walk: &[OrientedEdge],
) -> Result<Option<i64>, TopologyError> {
    let axis = cylinder.axis();
    let (x, y) = (cylinder.x_axis(), cylinder.y_axis());
    let angle = |p: Point3| -> Option<f64> {
        let offset = radial(p - cylinder.origin(), axis);
        (offset.length() > 0.5 * cylinder.radius()).then(|| offset.dot(y).atan2(offset.dot(x)))
    };
    let mut total = 0.0_f64;
    let mut previous: Option<f64> = None;
    let mut first: Option<f64> = None;
    for &oriented in walk {
        let edge = topo.edge(oriented.edge())?;
        let start = topo.vertex(edge.start())?.point();
        let end = topo.vertex(edge.end())?.point();
        let Ok((t0, t1)) = edge.strict_domain() else {
            return Ok(None);
        };
        for i in 0..=TURN_SAMPLES {
            #[allow(clippy::cast_precision_loss)]
            let s = i as f64 / TURN_SAMPLES as f64;
            let s = if oriented.is_forward() { s } else { 1.0 - s };
            let point = match i {
                0 if oriented.is_forward() => start,
                0 => end,
                _ if i == TURN_SAMPLES && oriented.is_forward() => end,
                _ if i == TURN_SAMPLES => start,
                _ => edge
                    .curve()
                    .evaluate_with_endpoints((t1 - t0).mul_add(s, t0), start, end),
            };
            let Some(theta) = angle(point) else {
                return Ok(None);
            };
            if let Some(before) = previous {
                let step = (theta - before + PI).rem_euclid(TAU) - PI;
                if step.abs() >= 0.5 * PI {
                    return Ok(None);
                }
                total += step;
            } else {
                first = Some(theta);
            }
            previous = Some(theta);
        }
    }
    if let (Some(first), Some(last)) = (first, previous) {
        let step = (first - last + PI).rem_euclid(TAU) - PI;
        if step.abs() >= 0.5 * PI {
            return Ok(None);
        }
        total += step;
    }
    let turns = (total / TAU).round();
    #[allow(clippy::cast_possible_truncation)]
    Ok(((total - turns * TAU).abs() <= 1e-6).then_some(turns as i64))
}

fn starts(topo: &Topology, wire: &[OrientedEdge]) -> Result<Vec<VertexId>, TopologyError> {
    wire.iter()
        .map(|oriented| Ok(oriented.oriented_start(topo.edge(oriented.edge())?)))
        .collect()
}

#[cfg(test)]
mod tests;
