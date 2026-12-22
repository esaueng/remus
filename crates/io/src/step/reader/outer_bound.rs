//! Certificates the outer-bound retag needs beyond the nesting reader.
//!
//! [`super::StepBuilder::check_explicit_planar_outer`] takes a holed planar
//! face's outer bound from the certified loop-nesting reader when the file's
//! `FACE_OUTER_BOUND` tag is certainly wrong. The reader decides how loops
//! nest once they are projected onto the plane, and reads every edge it is
//! given. Three things it does not certify are checked here first. A face
//! that fails any of them keeps its tags, as before the retag existed, if it
//! is within the limits every face used to have; a larger one, which those
//! limits refused, is never built on an unchecked tag
//! (`StepBuilder::require_checked_outer`):
//!
//! - [`bounds_in_budget`]: the reader extracts every Bézier span of every
//!   NURBS edge before its work limit applies, at a cost growing with the
//!   cube of the degree. The face's whole extraction work is bounded first.
//! - [`bounds_in_plane`]: projection hides an edge that leaves the plane.
//!   Every edge is certified to lie within its tolerance of the face's plane
//!   (lines by their vertices, circles and ellipses by their frame, NURBS by
//!   their control hull).
//! - [`loop_is_simple`]: the reader certifies loops apart from each other,
//!   never a loop apart from itself. The bound taken as outer is certified
//!   to be a simple closed curve up to its tolerance. Only lines and
//!   circular arcs are read; any other edge leaves it uncertified, except
//!   that a face past those limits may have one whole ellipse there
//!   ([`is_whole_ellipse`]).
//!
//! "Simple up to its tolerance": edges that share no vertex never come within
//! their margins of each other, and edges that share a vertex meet only near
//! it. Where two edges leave a vertex at an angle, near means within a few
//! margins. Where they leave tangent (a slot's arcs, a line run into a
//! round), no `f64` reading can place a second meeting that close: carriers
//! tangent within their rounding `e` may cross again anywhere within
//! `√(4 e / κ)` of the vertex (`κ` their relative curvature), microns for
//! ordinary parts. Such a junction is accepted when the carriers are
//! certified not to reach across each other by more than that rounding, so
//! any second meeting it hides lies where the two curves are still within
//! their margins of each other, which is a tangency, not a fold of the
//! bound.

use std::f64::consts::{FRAC_PI_4, TAU};

use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::vertex::VertexId;
use remus_topology::wire::WireId;

/// Bézier extraction work a face's bounds may cost: the sum over every NURBS
/// edge of its knot spans times `(degree + 1)³`.
pub(super) const MAX_EXTRACTION_WORK: usize = 1 << 22;

/// Edges the bound taken as outer may have.
const MAX_SIMPLE_EDGES: usize = 4096;

/// Piece-pair visits the simplicity certificate may spend.
const MAX_PAIR_VISITS: usize = 1 << 20;

/// Bisections of one piece pair before it is left undecided: enough to
/// halve two edges `2^64` times longer than the disk round their shared
/// vertex down to it (the visit budget bounds the work).
const MAX_DEPTH: u32 = 160;

const EPS: f64 = f64::EPSILON;

/// The tolerance an edge is read within: its own, its vertices', and never
/// less than the kernel's linear tolerance.
fn edge_tolerance(topo: &Topology, edge: &Edge) -> Option<f64> {
    let start = topo.vertex(edge.start()).ok()?.tolerance();
    let end = topo.vertex(edge.end()).ok()?.tolerance();
    let tol = Tolerance::new()
        .linear
        .max(edge.tolerance().unwrap_or(0.0))
        .max(start)
        .max(end);
    tol.is_finite().then_some(tol)
}

/// Every edge of `wires`, once per use.
fn wire_edges<'t>(topo: &'t Topology, wires: &[WireId]) -> Option<Vec<&'t Edge>> {
    let mut edges = Vec::new();
    for &wire in wires {
        for oriented in topo.wire(wire).ok()?.edges() {
            edges.push(topo.edge(oriented.edge()).ok()?);
        }
    }
    Some(edges)
}

/// Whether reading `wires` costs the nesting reader at most
/// [`MAX_EXTRACTION_WORK`] in Bézier extraction.
pub(super) fn bounds_in_budget(topo: &Topology, wires: &[WireId]) -> bool {
    let Some(edges) = wire_edges(topo, wires) else {
        return false;
    };
    let mut work = 0usize;
    for edge in edges {
        if let EdgeCurve::NurbsCurve(curve) = edge.curve() {
            let knots = curve.knots();
            let spans = knots
                .windows(2)
                .filter(|pair| pair[1] > pair[0])
                .count()
                .max(1);
            let per_span = (curve.degree().saturating_add(1)).saturating_pow(3);
            work = work.saturating_add(spans.saturating_mul(per_span));
            if work > MAX_EXTRACTION_WORK {
                return false;
            }
        }
    }
    true
}

/// Whether every edge of `wires` lies within its tolerance of the plane
/// `normal · x = d`.
pub(super) fn bounds_in_plane(topo: &Topology, wires: &[WireId], normal: Vec3, d: f64) -> bool {
    let length = normal.length();
    if !(length.is_finite() && length > 0.0 && d.is_finite()) {
        return false;
    }
    let unit = normal * (1.0 / length);
    let offset = d / length;
    // Rounding in the signed distance, from the coordinates' magnitude.
    let distance = |p: Point3| {
        let size = p.x().abs() + p.y().abs() + p.z().abs() + offset.abs();
        (
            (unit.dot(p - Point3::new(0.0, 0.0, 0.0)) - offset).abs(),
            8.0 * EPS * size,
        )
    };
    let tilt = |axis: Vec3| {
        let axis_length = axis.length();
        (axis_length.is_finite() && axis_length > 0.0)
            .then(|| unit.cross(axis * (1.0 / axis_length)).length())
    };
    let Some(edges) = wire_edges(topo, wires) else {
        return false;
    };
    edges.into_iter().all(|edge| {
        let Some(tol) = edge_tolerance(topo, edge) else {
            return false;
        };
        let within = |p: Point3, reach: f64| {
            let (off, rounding) = distance(p);
            off + reach + rounding <= tol
        };
        let ends = [edge.start(), edge.end()].into_iter().all(|vertex| {
            topo.vertex(vertex)
                .is_ok_and(|vertex| within(vertex.point(), 0.0))
        });
        ends && match edge.curve() {
            EdgeCurve::Line => true,
            EdgeCurve::Circle(circle) => tilt(circle.normal())
                .is_some_and(|tilt| within(circle.center(), circle.radius() * tilt)),
            EdgeCurve::Ellipse(ellipse) => tilt(ellipse.normal())
                .is_some_and(|tilt| within(ellipse.center(), ellipse.semi_major() * tilt)),
            // A rational curve with positive weights lies in its control
            // points' hull.
            EdgeCurve::NurbsCurve(curve) => {
                curve
                    .weights()
                    .iter()
                    .all(|&weight| weight.is_finite() && weight > 0.0)
                    && curve.control_points().iter().all(|&p| within(p, 0.0))
            }
            EdgeCurve::Parabola(_) | EdgeCurve::Hyperbola(_) => false,
        }
    })
}

type P2 = [f64; 2];

/// An orthonormal frame in the plane, at a point of the loop.
struct Frame {
    origin: Point3,
    x: Vec3,
    y: Vec3,
}

impl Frame {
    fn new(origin: Point3, normal: Vec3) -> Option<Self> {
        let length = normal.length();
        if !(length.is_finite() && length > 0.0) {
            return None;
        }
        let n = normal * (1.0 / length);
        let helper = if n.x().abs() <= n.y().abs() && n.x().abs() <= n.z().abs() {
            Vec3::new(1.0, 0.0, 0.0)
        } else if n.y().abs() <= n.z().abs() {
            Vec3::new(0.0, 1.0, 0.0)
        } else {
            Vec3::new(0.0, 0.0, 1.0)
        };
        let x = n.cross(helper);
        let x = x * (1.0 / x.length());
        let y = n.cross(x);
        Some(Self { origin, x, y })
    }

    /// The point in the frame, with a bound on its rounding.
    ///
    /// The bound scales with the point's offset from the frame's origin, a
    /// vertex of the loop, not with its distance from the world origin: the
    /// stored coordinates are the data, so the difference `p − origin` is
    /// rounded once relative to its own size, and the projection on the
    /// unit axes a few times more. A loop far from the world origin is read
    /// as it is at the origin.
    fn point(&self, p: Point3) -> (P2, f64) {
        let d = p - self.origin;
        let size = d.x().abs() + d.y().abs() + d.z().abs();
        ([d.dot(self.x), d.dot(self.y)], 16.0 * EPS * size)
    }
}

/// A circular arc in the frame: `c + r (cos φ, sin φ)` for `φ` from `start`
/// over `sweep` (signed).
#[derive(Clone, Copy)]
struct Arc2 {
    c: P2,
    r: f64,
    start: f64,
    sweep: f64,
}

impl Arc2 {
    fn at(&self, angle: f64) -> P2 {
        [
            self.r.mul_add(angle.cos(), self.c[0]),
            self.r.mul_add(angle.sin(), self.c[1]),
        ]
    }

    /// Whether `p`, a point of this arc's circle, is certified off the arc
    /// by more than `margin` along it.
    fn excludes(&self, p: P2, margin: f64) -> bool {
        let angle = (p[1] - self.c[1]).atan2(p[0] - self.c[0]);
        let along = if self.sweep >= 0.0 {
            (angle - self.start).rem_euclid(TAU)
        } else {
            (self.start - angle).rem_euclid(TAU)
        };
        let slack = margin / self.r + 1e-12;
        along > self.sweep.abs() + slack && along < TAU - slack
    }
}

#[derive(Clone, Copy)]
enum Prim {
    Segment,
    Arc(Arc2),
}

/// One edge of the loop in the frame, with its ends and its margin.
struct Edge2 {
    prim: Prim,
    ends: [P2; 2],
    vertices: [VertexId; 2],
    /// Tolerance plus rounding: two edges closer than the sum of their
    /// margins are not certified apart.
    margin: f64,
    /// A bound on the rounding of the ends and the carrier in the frame.
    rounding: f64,
    bounds: [f64; 4],
}

/// A piece of an edge: a chord and how far the edge strays from it.
#[derive(Clone, Copy)]
struct Piece {
    a: P2,
    b: P2,
    deviation: f64,
    arc: Option<(Arc2, f64, f64)>,
}

impl Piece {
    fn split(&self) -> (Self, Self) {
        if let Some((arc, from, span)) = self.arc {
            let half = span * 0.5;
            (
                arc_piece(arc, from, half, self.a, arc.at(from + half)),
                arc_piece(arc, from + half, half, arc.at(from + half), self.b),
            )
        } else {
            let mid = [(self.a[0] + self.b[0]) * 0.5, (self.a[1] + self.b[1]) * 0.5];
            (Self { b: mid, ..*self }, Self { a: mid, ..*self })
        }
    }

    fn length(&self) -> f64 {
        distance(self.a, self.b) + self.deviation
    }
}

fn arc_piece(arc: Arc2, from: f64, span: f64, a: P2, b: P2) -> Piece {
    let half = 0.5 * span.abs();
    Piece {
        a,
        b,
        deviation: arc.r * (1.0 - half.cos()) + 4.0 * EPS * (arc.r + norm1(arc.c)),
        arc: Some((arc, from, span)),
    }
}

/// Whether `wire`, read in the plane with normal `normal`, is certified a
/// simple closed curve: every edge a line or a circular arc, every vertex
/// met by exactly two edge ends, edges that share no vertex certified
/// farther apart than their tolerances, and edges that share one certified
/// to meet nowhere else.
pub(super) fn loop_is_simple(topo: &Topology, wire: WireId, normal: Vec3) -> bool {
    loop_is_simple_inner(topo, wire, normal).unwrap_or(false)
}

/// Whether `wire` is one whole ellipse: a simple closed curve, which
/// [`loop_is_simple`] does not read.
pub(super) fn is_whole_ellipse(topo: &Topology, wire: WireId) -> bool {
    let Ok([oriented]) = topo.wire(wire).map(remus_topology::wire::Wire::edges) else {
        return false;
    };
    topo.edge(oriented.edge()).is_ok_and(|edge| {
        matches!(edge.curve(), EdgeCurve::Ellipse(_))
            && edge.is_closed()
            && edge
                .strict_domain()
                .is_ok_and(|(from, to)| ((to - from).abs() - TAU).abs() <= 1e-9)
    })
}

#[allow(clippy::too_many_lines)]
fn loop_is_simple_inner(topo: &Topology, wire: WireId, normal: Vec3) -> Option<bool> {
    let oriented = topo.wire(wire).ok()?.edges();
    if oriented.is_empty() || oriented.len() > MAX_SIMPLE_EDGES {
        return Some(false);
    }
    let first = topo.edge(oriented[0].edge()).ok()?;
    let frame = Frame::new(topo.vertex(first.start()).ok()?.point(), normal)?;
    let unit = normal * (1.0 / normal.length());

    let mut edges = Vec::with_capacity(oriented.len());
    let mut degree = std::collections::BTreeMap::<VertexId, usize>::new();
    for use_ in oriented {
        let edge = topo.edge(use_.edge()).ok()?;
        let tol = edge_tolerance(topo, edge)?;
        let (start, start_error) = frame.point(topo.vertex(edge.start()).ok()?.point());
        let (end, end_error) = frame.point(topo.vertex(edge.end()).ok()?.point());
        let mut error = start_error.max(end_error);
        let prim = match edge.curve() {
            EdgeCurve::Line => {
                if edge.start() == edge.end() {
                    return Some(false);
                }
                Prim::Segment
            }
            EdgeCurve::Circle(circle) => {
                let r = circle.radius();
                let (c, centre_error) = frame.point(circle.center());
                error = error.max(centre_error) + 4.0 * EPS * r;
                let (t0, t1) = match edge.trim() {
                    Some(trim) => trim,
                    None if edge.start() == edge.end() => (0.0, TAU),
                    None => return Some(false),
                };
                let side = circle.normal().dot(unit).signum();
                let sweep = side * (t1 - t0);
                if !(r.is_finite() && r > 0.0 && sweep.is_finite())
                    || sweep.abs() > TAU * (1.0 + 1e-12)
                    || (edge.start() != edge.end() && sweep.abs() >= TAU)
                {
                    return Some(false);
                }
                let start_angle = (start[1] - c[1]).atan2(start[0] - c[0]);
                Prim::Arc(Arc2 {
                    c,
                    r,
                    start: start_angle,
                    sweep,
                })
            }
            EdgeCurve::Ellipse(_)
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Parabola(_)
            | EdgeCurve::Hyperbola(_) => return Some(false),
        };
        for vertex in [edge.start(), edge.end()] {
            *degree.entry(vertex).or_default() += 1;
        }
        let margin = tol + error;
        let bounds = match prim {
            Prim::Segment => [
                start[0].min(end[0]),
                start[1].min(end[1]),
                start[0].max(end[0]),
                start[1].max(end[1]),
            ],
            Prim::Arc(arc) => [
                arc.c[0] - arc.r,
                arc.c[1] - arc.r,
                arc.c[0] + arc.r,
                arc.c[1] + arc.r,
            ],
        };
        let bounds = [
            bounds[0] - margin,
            bounds[1] - margin,
            bounds[2] + margin,
            bounds[3] + margin,
        ];
        if !bounds.iter().all(|value| value.is_finite()) {
            return Some(false);
        }
        edges.push(Edge2 {
            prim,
            ends: [start, end],
            vertices: [edge.start(), edge.end()],
            margin,
            rounding: error,
            bounds,
        });
    }
    // A vertex met by more than two edge ends pinches the loop.
    if degree.values().any(|&count| count != 2) {
        return Some(false);
    }
    // With every vertex met twice the edges form disjoint cycles: they must
    // be one.
    if !one_cycle(&edges) {
        return Some(false);
    }

    let mut order: Vec<usize> = (0..edges.len()).collect();
    order.sort_by(|&a, &b| edges[a].bounds[0].total_cmp(&edges[b].bounds[0]));
    let mut visits = 0usize;
    for (rank, &i) in order.iter().enumerate() {
        for &j in &order[rank + 1..] {
            if edges[j].bounds[0] > edges[i].bounds[2] {
                break;
            }
            let (a, b) = (&edges[i], &edges[j]);
            if a.bounds[1] > b.bounds[3] || b.bounds[1] > a.bounds[3] {
                continue;
            }
            let shared: Vec<usize> = (0..2)
                .filter(|&end| b.vertices.contains(&a.vertices[end]))
                .collect();
            let decided = if shared.is_empty() {
                apart(a, b, &[], &mut visits)
            } else {
                meet_only_at_shared(a, b, &shared, &mut visits)
            };
            if !decided || visits > MAX_PAIR_VISITS {
                return Some(false);
            }
        }
    }
    Some(true)
}

fn pieces(edge: &Edge2) -> Vec<Piece> {
    match edge.prim {
        Prim::Segment => vec![Piece {
            a: edge.ends[0],
            b: edge.ends[1],
            deviation: 0.0,
            arc: None,
        }],
        Prim::Arc(arc) => {
            let count = (arc.sweep.abs() / FRAC_PI_4).ceil().max(1.0);
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let count = count as usize;
            #[allow(clippy::cast_precision_loss)]
            let step = arc.sweep / count as f64;
            (0..count)
                .map(|index| {
                    #[allow(clippy::cast_precision_loss)]
                    let from = step.mul_add(index as f64, arc.start);
                    let a = if index == 0 {
                        edge.ends[0]
                    } else {
                        arc.at(from)
                    };
                    let b = if index + 1 == count {
                        edge.ends[1]
                    } else {
                        arc.at(from + step)
                    };
                    arc_piece(arc, from, step, a, b)
                })
                .collect()
        }
    }
}

/// The root of `node` in a union-find forest, halving the path.
fn root(parent: &mut [usize], mut node: usize) -> usize {
    while parent[node] != node {
        parent[node] = parent[parent[node]];
        node = parent[node];
    }
    node
}

/// Whether the edges' vertices connect them into one cycle.
fn one_cycle(edges: &[Edge2]) -> bool {
    let mut index = std::collections::BTreeMap::<VertexId, usize>::new();
    let mut parent: Vec<usize> = Vec::new();
    let mut id = |vertex: VertexId, parent: &mut Vec<usize>| {
        *index.entry(vertex).or_insert_with(|| {
            parent.push(parent.len());
            parent.len() - 1
        })
    };
    for edge in edges {
        let start = id(edge.vertices[0], &mut parent);
        let end = id(edge.vertices[1], &mut parent);
        let (start, end) = (root(&mut parent, start), root(&mut parent, end));
        parent[start] = end;
    }
    let first = root(&mut parent, 0);
    (0..parent.len()).all(|node| root(&mut parent, node) == first)
}

/// Whether two edges are certified farther apart than their margins,
/// except within the disks `(centre, radius)` around their shared
/// vertices: a pair of pieces both inside one disk is not compared.
fn apart(a: &Edge2, b: &Edge2, disks: &[(P2, f64)], visits: &mut usize) -> bool {
    let margin = a.margin + b.margin;
    let first = pieces(a);
    let second = pieces(b);
    first.iter().all(|p| {
        second
            .iter()
            .all(|q| pieces_apart(*p, *q, margin, disks, MAX_DEPTH, visits))
    })
}

fn pieces_apart(
    p: Piece,
    q: Piece,
    margin: f64,
    disks: &[(P2, f64)],
    depth: u32,
    visits: &mut usize,
) -> bool {
    *visits += 1;
    if *visits > MAX_PAIR_VISITS {
        return false;
    }
    let gap = segments_distance(p.a, p.b, q.a, q.b);
    if gap > p.deviation + q.deviation + margin {
        return true;
    }
    let inside = |piece: &Piece, centre: P2, radius: f64| {
        distance(piece.a, centre).max(distance(piece.b, centre)) + piece.deviation <= radius
    };
    if disks
        .iter()
        .any(|&(centre, radius)| inside(&p, centre, radius) && inside(&q, centre, radius))
    {
        return true;
    }
    if depth == 0 || p.length().max(q.length()) <= margin {
        return false;
    }
    if p.length() >= q.length() {
        let (p0, p1) = p.split();
        pieces_apart(p0, q, margin, disks, depth - 1, visits)
            && pieces_apart(p1, q, margin, disks, depth - 1, visits)
    } else {
        let (q0, q1) = q.split();
        pieces_apart(p, q0, margin, disks, depth - 1, visits)
            && pieces_apart(p, q1, margin, disks, depth - 1, visits)
    }
}

/// The unit direction in which `edge` leaves its end `end`.
fn departure(edge: &Edge2, end: usize) -> Option<P2> {
    let direction = match edge.prim {
        Prim::Segment => sub(edge.ends[1 - end], edge.ends[end]),
        Prim::Arc(arc) => {
            let (angle, sense) = if end == 0 {
                (arc.start, arc.sweep.signum())
            } else {
                (arc.start + arc.sweep, -arc.sweep.signum())
            };
            [-sense * angle.sin(), sense * angle.cos()]
        }
    };
    let length = norm(direction);
    (length.is_finite() && length > 0.0).then(|| scale(direction, 1.0 / length))
}

/// The smallest sine of the angle between two edges leaving a shared vertex
/// that the disk round it is sized from: below it the edges leave nearly
/// together (a cusp), read by [`cusp_radius`].
const MIN_DEPARTURE_SINE: f64 = 1.0 / 16.0;

/// The radius of the disk round a cusp, where a line and an arc or two arcs
/// of different circles leave their one shared vertex nearly together, or
/// `None` when their carriers are not certified tangent.
///
/// Their carriers must not cross: the depth `δ` by which the circle reaches
/// across the line, or two circles into each other, read in closed form
/// (`r − dist(c, line)`, `r₁ + r₂ − d` or `d − |r₁ − r₂|`), is at most its
/// rounding. Then the carriers meet only at their tangency, up to rounding,
/// and separate from it as `κ s² / 2` at distance `s`, `κ` their relative
/// curvature: beyond `√(8 m / κ)` they are `4 m` apart, so the disk holds
/// every place the edges come within their margins `m` of each other. A
/// residual that moves the vertex across the other carrier (a real crossing
/// near the vertex) gives a positive depth far above its rounding.
fn cusp_radius(a: &Edge2, b: &Edge2, margin: f64) -> Option<f64> {
    let (depth, error, curvature) = carrier_depth(a, b)?;
    if !(depth <= error && curvature > 0.0) {
        return None;
    }
    let radius = (8.0 * (margin + error) / curvature).sqrt();
    radius.is_finite().then_some(radius)
}

/// Whether the carriers of a line and an arc, or of two arcs of different
/// circles, are certified not to cross: tangent up to rounding, or apart.
/// They then meet at most at their tangency, up to rounding: a crossing the
/// rounding hides stays where the carriers are within that rounding of each
/// other (see the module notes on simplicity up to tolerance).
fn carriers_do_not_cross(a: &Edge2, b: &Edge2) -> bool {
    carrier_depth(a, b).is_some_and(|(depth, error, _)| depth <= error)
}

/// The depth by which the carriers of a line and an arc, or of two arcs of
/// different circles, reach across each other near their tangency (positive
/// when they cross), with a bound on its rounding and their relative
/// curvature there.
fn carrier_depth(a: &Edge2, b: &Edge2) -> Option<(f64, f64, f64)> {
    let rounding = 4.0 * (a.rounding + b.rounding);
    let (depth, error, curvature) = match (a.prim, b.prim) {
        (Prim::Segment, Prim::Arc(arc)) | (Prim::Arc(arc), Prim::Segment) => {
            let line = if matches!(a.prim, Prim::Segment) {
                a
            } else {
                b
            };
            let [p, q] = line.ends;
            let along = sub(q, p);
            let length = norm(along);
            let lever = norm(sub(arc.c, p));
            if length <= 0.0 {
                return None;
            }
            let reach = arc.r - cross(along, sub(arc.c, p)).abs() / length;
            let error = rounding * (1.0 + 2.0 * lever / length) + 16.0 * EPS * (arc.r + lever);
            (reach, error, 1.0 / arc.r)
        }
        (Prim::Arc(first), Prim::Arc(second)) => {
            let gap = distance(first.c, second.c);
            let outside = first.r + second.r - gap;
            let inside = gap - (first.r - second.r).abs();
            let error = rounding + 16.0 * EPS * (gap + first.r + second.r);
            if outside.abs() <= inside.abs() {
                (outside, error, 1.0 / first.r + 1.0 / second.r)
            } else {
                (inside, error, (1.0 / first.r - 1.0 / second.r).abs())
            }
        }
        (Prim::Segment, Prim::Segment) => return None,
    };
    (depth.is_finite() && error.is_finite() && curvature.is_finite())
        .then_some((depth, error, curvature))
}

/// Whether two edges that share the vertices at `a`'s ends `shared` meet
/// nowhere else, up to their margins.
///
/// Two lines meet once, at their shared end, unless they run along each
/// other; two arcs of one circle must lie on either side of their shared
/// ends. Otherwise the edges are compared piece by piece as edges that share
/// no vertex are, except within a disk around each shared vertex. Edges
/// leaving a vertex at an angle whose sine is `σ` are at least `σ · s`
/// apart at distance `s` from it, up to their bending and their margins `m`,
/// so the disk's radius is `4 m / σ`: any contact inside it lies within a
/// few margins of the vertex. Edges leaving nearly together (a cusp, `σ`
/// under [`MIN_DEPARTURE_SINE`]) are certified only as tangent carriers
/// that do not cross ([`cusp_radius`]), and only at a loop's one shared
/// vertex; edges whose disk would cover a quarter of either edge are not
/// certified.
fn meet_only_at_shared(a: &Edge2, b: &Edge2, shared: &[usize], visits: &mut usize) -> bool {
    let margin = a.margin + b.margin;
    if matches!((a.prim, b.prim), (Prim::Segment, Prim::Segment)) {
        if shared.len() == 2 {
            return false;
        }
        let corner = a.ends[shared[0]];
        let at = usize::from(b.vertices[0] != a.vertices[shared[0]]);
        let (p, q) = (a.ends[1 - shared[0]], b.ends[1 - at]);
        let u = sub(p, corner);
        let length = norm(u);
        if length <= margin {
            return false;
        }
        // Off the line through the shared end by more than the margins: the
        // two lines meet once, at that end.
        let off = cross(u, sub(q, corner)).abs() / length;
        return off > margin || dot(u, sub(q, corner)) < 0.0;
    }
    if let (Prim::Arc(first), Prim::Arc(second)) = (a.prim, b.prim)
        && distance(first.c, second.c) <= margin
    {
        if (first.r - second.r).abs() > margin {
            return false;
        }
        let mid = |arc: &Arc2| arc.at(arc.start + 0.5 * arc.sweep);
        return first.excludes(mid(&second), margin)
            && second.excludes(mid(&first), margin)
            && first.sweep.abs() + second.sweep.abs() <= TAU * (1.0 + 1e-12);
    }
    let span = |edge: &Edge2| match edge.prim {
        Prim::Segment => distance(edge.ends[0], edge.ends[1]),
        Prim::Arc(arc) => arc.r * arc.sweep.abs().min(std::f64::consts::PI),
    };
    let shortest = span(a).min(span(b));
    let mut disks = Vec::with_capacity(shared.len());
    let mut cusp = false;
    for &end in shared {
        let at = usize::from(b.vertices[0] != a.vertices[end]);
        let (Some(leave_a), Some(leave_b)) = (departure(a, end), departure(b, at)) else {
            return false;
        };
        let sine = if dot(leave_a, leave_b) <= 0.0 {
            1.0
        } else {
            cross(leave_a, leave_b).abs()
        };
        let radius = if sine >= MIN_DEPARTURE_SINE {
            4.0 * margin / sine
        } else if shared.len() == 1 {
            cusp = true;
            match cusp_radius(a, b, margin) {
                Some(radius) => radius,
                None => return false,
            }
        } else {
            return false;
        };
        if radius > 0.25 * shortest {
            return false;
        }
        disks.push((a.ends[end], radius));
    }
    // Where the carriers meet: the shared vertex accounts for the meeting
    // nearest it, inside its disk; any other must be certified off one of
    // the edges, or the disk could hide a real crossing. Carriers that do
    // not cross (a cusp, or a line running on tangent into an arc) meet at
    // most at their tangency, up to rounding. Edges that
    // share both ends leave each at a transversal angle, so each disk holds
    // one meeting of the carriers (the vertex lies within the margins of
    // both, which cross there at that angle); the disks must be disjoint,
    // and a line and a circle, or two circles, meet at most twice: there is
    // no other meeting to hide.
    if let [(first, near), (second, far)] = disks[..]
        && distance(first, second) <= near + far
    {
        return false;
    }
    if shared.len() == 1 && !cusp && !carriers_do_not_cross(a, b) && !others_off(a, b, &disks) {
        return false;
    }
    apart(a, b, &disks, visits)
}

/// Whether every place the carriers of a line and an arc, or of two arcs of
/// different circles, meet is either the one nearest a shared vertex (one
/// per vertex, within its disk) or certified off one of the edges by more
/// than the margins and its rounding.
fn others_off(a: &Edge2, b: &Edge2, disks: &[(P2, f64)]) -> bool {
    let Some((meetings, error)) = carrier_meetings(a, b) else {
        return false;
    };
    let mut used = [false; 2];
    for &(vertex, radius) in disks {
        let nearest = (0..meetings.len())
            .filter(|&index| !used[index])
            .min_by(|&i, &j| {
                distance(meetings[i], vertex).total_cmp(&distance(meetings[j], vertex))
            });
        match nearest {
            Some(index) if distance(meetings[index], vertex) <= radius + error => {
                used[index] = true;
            }
            _ => return false,
        }
    }
    let slack = a.margin + b.margin + error;
    (0..meetings.len())
        .filter(|&index| !used[index])
        .all(|index| off_edge(a, meetings[index], slack) || off_edge(b, meetings[index], slack))
}

/// Whether `p`, a point of the edge's carrier, is certified off the edge by
/// more than `slack`.
fn off_edge(edge: &Edge2, p: P2, slack: f64) -> bool {
    match edge.prim {
        Prim::Segment => {
            let along = sub(edge.ends[1], edge.ends[0]);
            let length = norm(along);
            if length <= 0.0 {
                return false;
            }
            let t = dot(sub(p, edge.ends[0]), along) / length;
            t < -slack || t > length + slack
        }
        Prim::Arc(arc) => arc.excludes(p, slack),
    }
}

/// The points where the carriers of a line and an arc, or of two arcs of
/// different circles, meet (none, one or two), with a bound on their
/// rounding; `None` when the pair is neither or the bound is not finite.
fn carrier_meetings(a: &Edge2, b: &Edge2) -> Option<(Vec<P2>, f64)> {
    let rounding = 4.0 * (a.rounding + b.rounding);
    let (base, along, offset, half_squared, scale_error) = match (a.prim, b.prim) {
        (Prim::Segment, Prim::Arc(arc)) | (Prim::Arc(arc), Prim::Segment) => {
            let line = if matches!(a.prim, Prim::Segment) {
                a
            } else {
                b
            };
            let [p, q] = line.ends;
            let length = norm(sub(q, p));
            if length <= 0.0 {
                return None;
            }
            let u = scale(sub(q, p), 1.0 / length);
            let w = sub(arc.c, p);
            let lever = norm(w);
            // The foot of the centre on the line, and the half chord.
            let foot = dot(w, u);
            let off = cross(u, w);
            let size = lever + arc.r;
            let error = rounding * (1.0 + 2.0 * lever / length) + 16.0 * EPS * size;
            (
                p,
                u,
                foot,
                arc.r.mul_add(arc.r, -(off * off)),
                (error, size),
            )
        }
        (Prim::Arc(first), Prim::Arc(second)) => {
            let gap = distance(first.c, second.c);
            if !gap.is_finite() || gap <= 0.0 {
                return None;
            }
            let u = scale(sub(second.c, first.c), 1.0 / gap);
            let size = gap + first.r + second.r;
            // The radical line's distance from the first centre.
            let foot = (gap * gap + first.r * first.r - second.r * second.r) / (2.0 * gap);
            let error = rounding + 16.0 * EPS * size;
            let foot_error = (2.0 * error * size + 8.0 * EPS * size * size) / gap;
            (
                first.c,
                u,
                foot,
                first.r.mul_add(first.r, -(foot * foot)),
                (error + foot_error, size),
            )
        }
        (Prim::Segment, Prim::Segment) => return None,
    };
    let (error, size) = scale_error;
    // A bound on the rounding of the half chord's square.
    let square_error = 2.0 * error * size + 16.0 * EPS * size * size;
    if !(half_squared.is_finite() && square_error.is_finite()) {
        return None;
    }
    // A line meets a circle along itself; two circles meet across the line
    // between their centres.
    let chord = if matches!((a.prim, b.prim), (Prim::Arc(_), Prim::Arc(_))) {
        [-along[1], along[0]]
    } else {
        along
    };
    let centre = [
        along[0].mul_add(offset, base[0]),
        along[1].mul_add(offset, base[1]),
    ];
    if half_squared <= square_error {
        if half_squared < -square_error {
            return Some((Vec::new(), error));
        }
        // Near tangency the rounding cannot tell none, one or two meetings
        // apart: count two, both somewhere within the half chord the
        // square's rounding allows of the foot, so a shared vertex claiming
        // one leaves the other to be certified off an edge.
        return Some((vec![centre, centre], error + (2.0 * square_error).sqrt()));
    }
    let half = half_squared.sqrt();
    let point_error = error + square_error / half;
    Some((
        vec![
            [
                chord[0].mul_add(half, centre[0]),
                chord[1].mul_add(half, centre[1]),
            ],
            [
                chord[0].mul_add(-half, centre[0]),
                chord[1].mul_add(-half, centre[1]),
            ],
        ],
        point_error,
    ))
}

fn sub(p: P2, q: P2) -> P2 {
    [p[0] - q[0], p[1] - q[1]]
}

fn scale(v: P2, s: f64) -> P2 {
    [v[0] * s, v[1] * s]
}

fn dot(u: P2, v: P2) -> f64 {
    u[0].mul_add(v[0], u[1] * v[1])
}

fn cross(u: P2, v: P2) -> f64 {
    u[0].mul_add(v[1], -(u[1] * v[0]))
}

fn norm(v: P2) -> f64 {
    v[0].hypot(v[1])
}

fn norm1(v: P2) -> f64 {
    v[0].abs() + v[1].abs()
}

fn distance(p: P2, q: P2) -> f64 {
    norm(sub(p, q))
}

fn segment_distance(p: P2, a: P2, b: P2) -> f64 {
    let ab = sub(b, a);
    let len_sq = dot(ab, ab);
    let t = if len_sq > 0.0 {
        (dot(sub(p, a), ab) / len_sq).clamp(0.0, 1.0)
    } else {
        0.0
    };
    distance(p, [t.mul_add(ab[0], a[0]), t.mul_add(ab[1], a[1])])
}

/// Distance between two segments, less a bound on its rounding.
fn segments_distance(a0: P2, a1: P2, b0: P2, b1: P2) -> f64 {
    let crossing = {
        let d1 = cross(sub(a1, a0), sub(b0, a0));
        let d2 = cross(sub(a1, a0), sub(b1, a0));
        let d3 = cross(sub(b1, b0), sub(a0, b0));
        let d4 = cross(sub(b1, b0), sub(a1, b0));
        d1 * d2 <= 0.0 && d3 * d4 <= 0.0
    };
    if crossing {
        return 0.0;
    }
    let d = segment_distance(a0, b0, b1)
        .min(segment_distance(a1, b0, b1))
        .min(segment_distance(b0, a0, a1))
        .min(segment_distance(b1, a0, a1));
    let size = norm1(a0) + norm1(a1) + norm1(b0) + norm1(b1);
    d - 16.0 * EPS * size
}
