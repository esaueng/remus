//! Bands of a meridian no ring torus or sphere carries.
//!
//! An arc whose circle reaches the axis (a spindle), an arc on the far side of
//! its circle's centre (a lemon), an ellipse or a spline sweeps an exact
//! rational surface over each stretch of up to a quarter turn: every pole of
//! the meridian turns on its own circle. The meridian must be proven clear of
//! the axis between its ends; an end on the axis stays one point, and the
//! patch closes there.

use std::collections::VecDeque;
use std::f64::consts::{FRAC_PI_2, PI};

use remus_math::aabb::Aabb3;
use remus_math::bvh::Bvh;
use remus_math::compact_sort::CompactSort;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::knot_ops::curve_knot_insert;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::FaceSurface;
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::{OrientedEdge, WireId};

use super::{arc_mid_control_point, radial_axial, rotate_point, rotate_vec};
use crate::OperationsError;

/// Halvings after which a meridian not proven clear of the axis is refused.
const CLEARANCE_DEPTH: u32 = 24;

/// Cuts of a loop's splines after which the sign of its area is unresolved.
const AREA_CUTS: usize = 8192;

/// Pairs of pieces after which two sides are not proven to cross.
const CROSSING_PAIRS: usize = 4096;

/// Cuts of a Bézier piece after which it is not proven to lie where it is
/// held, and of a spline after which it is not proven to stay between its ends.
const STRAIGHT_CUTS: usize = 1024;

/// Middle weight, the cosine of half its angle, past which an arc is too
/// shallow for its poles to give its circle's plane and centre back.
const SHALLOWEST: f64 = 0.999;

/// Steps between two heights at which how two stretches of a profile lie about
/// the axis can change.
const LEVELS: u32 = 8;

/// One piece of a meridian, in the direction its wire runs it.
pub(super) struct Piece {
    /// The piece's exact rational form over its whole domain.
    curve: NurbsCurve,
    /// Whether it starts, and whether it ends, on the axis.
    poles: (bool, bool),
}

pub(super) fn refusal(reason: &str) -> OperationsError {
    OperationsError::Unsupported {
        operation: "revolve",
        reason: reason.into(),
    }
}

/// The edge `use_` runs, cut into new edges a patch can end on, each with its
/// piece, in the order and direction of the wire.
///
/// A circle stays a circle, in arcs of at most a quarter turn, as only such an
/// arc is a side of one patch. Any other curve becomes its exact rational
/// form, stored towards the axis where it ends there, as its patch runs, and
/// so does an arc that ends beside its vertex on the axis, where the patch
/// closes: the edge is what is swept. A closed edge, or one from the axis back
/// to it, is cut at least once.
pub(super) fn pieces(
    topo: &mut Topology,
    use_: OrientedEdge,
    origin: Point3,
    axis: Vec3,
) -> Result<Vec<(OrientedEdge, Piece)>, OperationsError> {
    let edge = topo.edge(use_.edge())?;
    let (start, end) = (use_.oriented_start(edge), use_.oriented_end(edge));
    let (a, b) = crate::authoritative_edge_domain(edge, "revolve meridian")?;
    let (a, b) = if use_.is_forward() { (a, b) } else { (b, a) };
    let tolerance = edge.tolerance();
    let lin = Tolerance::new().linear;
    let on_axis = |topo: &Topology, v: VertexId| -> Result<bool, OperationsError> {
        Ok(radial_axial(topo.vertex(v)?.point(), origin, axis).0 < lin)
    };
    let (from_pole, to_pole) = (on_axis(topo, start)?, on_axis(topo, end)?);
    let least = if start == end || (from_pole && to_pole) {
        2
    } else {
        1
    };

    let cuts = forms(edge, (a, b), least)?;
    let count = cuts.len();
    let mut from = start;
    let mut out = Vec::with_capacity(count);
    for (i, (curve, trim, form)) in cuts.into_iter().enumerate() {
        let to = if i + 1 == count {
            end
        } else {
            let at = form.evaluate(form.domain().1);
            topo.add_vertex(Vertex::new(at, lin))
        };
        let poles = (i == 0 && from_pole, i + 1 == count && to_pole);
        // The patch's corners are the vertices themselves where it closes, and
        // where the edge is these same poles.
        let ends = [topo.vertex(from)?.point(), topo.vertex(to)?.point()];
        let spline = matches!(curve, EdgeCurve::NurbsCurve(_));
        let free = spline || leaves(&form, poles, ends);
        let trim = if free { form.domain() } else { trim };
        let form = if spline {
            held(&form, (true, true), ends[0], ends[1])?
        } else {
            closed(&form, poles, ends, origin, axis)?
        };
        if !clear_of_axis(&form, poles, origin, axis)? {
            return Err(refusal(
                "a curved meridian is not proven clear of the axis between its ends",
            ));
        }
        let forward = !(free && poles.0);
        let (curve, ends) = match (free, forward) {
            (false, _) => (curve, (from, to)),
            (true, true) => (EdgeCurve::NurbsCurve(form.clone()), (from, to)),
            (true, false) => (EdgeCurve::NurbsCurve(form.reversed()), (to, from)),
        };
        let mut edge = Edge::with_tolerance(ends.0, ends.1, curve, tolerance);
        edge.set_trim(Some(trim));
        out.push((
            OrientedEdge::new(topo.add_edge(edge), forward),
            Piece { curve: form, poles },
        ));
        from = to;
    }
    Ok(out)
}

/// A piece's stored curve and trim, and its exact rational form over its whole
/// domain, all running one way.
type Form = (EdgeCurve, (f64, f64), NurbsCurve);

/// `curve` from `a` to `b`, either way round, cut into at least `least` pieces
/// a patch can end on: arcs of at most a quarter turn, and splines at their
/// kinks.
fn forms(edge: &Edge, (a, b): (f64, f64), least: u32) -> Result<Vec<Form>, OperationsError> {
    let curve = edge.curve();
    let mut cuts: Vec<Form> = Vec::new();
    let whole = |c: NurbsCurve| {
        let domain = c.domain();
        (EdgeCurve::NurbsCurve(c.clone()), domain, c)
    };
    match curve {
        EdgeCurve::Line => return Err(refusal("a line is no curved meridian")),
        EdgeCurve::Circle(circle) => {
            let (circle, a, b) = if a < b {
                (circle.clone(), a, b)
            } else {
                (circle.reversed(), -a, -b)
            };
            for (a, b) in quarters(a, b, least) {
                let form = remus_geometry::convert::circle_to_nurbs(&circle, a, b)
                    .map_err(|e| refusal(&e.to_string()))?;
                // A shallow arc is stored as its poles.
                if form.weights().iter().any(|&w| w < 1.0 && w > SHALLOWEST) {
                    cuts.push(whole(form));
                } else {
                    cuts.push((EdgeCurve::Circle(circle.clone()), (a, b), form));
                }
            }
        }
        EdgeCurve::Ellipse(ellipse) => {
            for (a, b) in quarters(a, b, least) {
                let form = remus_geometry::convert::ellipse_to_nurbs(ellipse, a, b)
                    .map_err(|e| refusal(&e.to_string()))?;
                cuts.push(whole(form));
            }
        }
        EdgeCurve::NurbsCurve(curve) => {
            let mut smooth = smooth_pieces(curve, a.min(b), a.max(b), edge.tolerance())?;
            if smooth.len() == 1 && least > 1 {
                smooth = halves(&smooth[0])?.to_vec();
            }
            if a > b {
                smooth.reverse();
                smooth = smooth.iter().map(NurbsCurve::reversed).collect();
            }
            cuts.extend(smooth.into_iter().map(whole));
        }
        EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
            let (low, high) = (a.min(b), a.max(b));
            let form = match curve {
                EdgeCurve::Hyperbola(c) => {
                    remus_heal::construct::convert_curve::hyperbola_to_nurbs(c, low, high)
                }
                EdgeCurve::Parabola(c) => {
                    remus_heal::construct::convert_curve::parabola_to_nurbs(c, low, high)
                }
                EdgeCurve::Line
                | EdgeCurve::Circle(_)
                | EdgeCurve::Ellipse(_)
                | EdgeCurve::NurbsCurve(_) => return Err(refusal("no open conic")),
            }
            .map_err(|e| refusal(&e.to_string()))?;
            cuts.push(whole(if a < b { form } else { form.reversed() }));
        }
    }

    Ok(cuts)
}

/// `[a, b]`, either way round, in at least `least` equal steps of at most a
/// quarter turn; a span within rounding of whole quarters takes no extra one.
fn quarters(a: f64, b: f64, least: u32) -> Vec<(f64, f64)> {
    let ratio = (b - a).abs() / FRAC_PI_2;
    let count = (least..=4)
        .find(|&n| ratio - f64::from(n) <= 1e-12)
        .unwrap_or(4);
    let at = |i: u32| {
        if i == count {
            b
        } else {
            (b - a).mul_add(f64::from(i) / f64::from(count), a)
        }
    };
    (0..count).map(|i| (at(i), at(i + 1))).collect()
}

/// The part of `curve` over `[a, b]`, clamped at both ends, over `[0, 1]`.
///
/// Each end is inserted as a knot until the curve runs through a pole there,
/// which moves no point of it. Knots are compared exactly and an end is
/// inserted where it lies, however near a knot or an end of the domain, as
/// the size of a parameter says nothing about the length of curve it spans.
/// Every blend is of two neighbouring poles, weighed between nought and one.
#[allow(clippy::float_cmp)] // knots of one vector, compared as stored
fn part(curve: &NurbsCurve, a: f64, b: f64) -> Result<NurbsCurve, OperationsError> {
    let p = curve.degree();
    let all = curve.knots();
    let count = curve.control_points().len();
    let (low, high) = curve.domain();
    if !(low <= a && a < b && b <= high) {
        return Err(refusal("a spline meridian trimmed outside its own domain"));
    }
    // The spans `[a, b]` runs through, and the poles and knots they read.
    let first = (p..count).rev().find(|&k| all[k] <= a).unwrap_or(p);
    let last = (first..count)
        .find(|&k| all[k + 1] >= b)
        .unwrap_or(count - 1);
    let mut knots = all[first - p..=last + p + 1].to_vec();
    let range = first - p..=last;
    let mut poles: Vec<(Point3, f64)> = curve.control_points()[range.clone()]
        .iter()
        .copied()
        .zip(curve.weights()[range].iter().copied())
        .collect();
    // Weights near the ends of the range of numbers blend like any others.
    let heaviest = poles.iter().fold(0.0_f64, |m, pole| m.max(pole.1));
    if !(1e-150..=1e150).contains(&heaviest) {
        for pole in &mut poles {
            pole.1 /= heaviest;
        }
    }
    for at in [a, b] {
        while knots.iter().filter(|&&k| k == at).count() < p {
            insert(&mut knots, &mut poles, p, at)?;
        }
    }
    let unresolved = || refusal("a spline meridian whose ends are not resolved");
    let from = knots.iter().rposition(|&k| k == a).ok_or_else(unresolved)?;
    let to = knots.iter().position(|&k| k == b).ok_or_else(unresolved)?;
    if from < p || to <= from {
        return Err(unresolved());
    }
    let mut kept = vec![0.0; p + 1];
    kept.extend(knots[from + 1..to].iter().map(|k| (k - a) / (b - a)));
    // Knots that run together over `[0, 1]` would leave another curve.
    let stay = knots[from..to]
        .windows(2)
        .zip(kept[p..].windows(2))
        .all(|(was, is)| (was[0] < was[1]) == (is[0] < is[1]) && is[1] < 1.0);
    if !stay {
        return Err(refusal("a spline meridian whose knots are not resolved"));
    }
    kept.resize(kept.len() + p + 1, 1.0);
    let (points, weights) = poles[from - p..to].iter().copied().unzip();
    Ok(NurbsCurve::new(p, kept, points, weights)?)
}

/// Inserts the knot `u` once.
#[allow(clippy::float_cmp)] // knots of one vector, compared as stored
fn insert(
    knots: &mut Vec<f64>,
    poles: &mut Vec<(Point3, f64)>,
    p: usize,
    u: f64,
) -> Result<(), OperationsError> {
    let unresolved = || refusal("a spline meridian whose ends are not resolved");
    let after = knots.partition_point(|&k| k <= u);
    let before = knots.partition_point(|&k| k < u);
    if after <= p || before == 0 || before > poles.len() || after > poles.len() + p {
        return Err(unresolved());
    }
    let mut blended = Vec::with_capacity(p);
    for i in after - p..before {
        let share = (u - knots[i]) / (knots[i + p] - knots[i]);
        let ((q0, w0), (q1, w1)) = (poles[i - 1], poles[i]);
        let weight = (1.0 - share).mul_add(w0, share * w1);
        if !weight.is_finite() || weight <= 0.0 {
            return Err(unresolved());
        }
        let toward = share * w1 / weight;
        let at = if toward <= 0.5 {
            q0 + (q1 - q0) * toward
        } else {
            q1 + (q0 - q1) * ((1.0 - share) * w0 / weight)
        };
        blended.push((at, weight));
    }
    poles.splice(after - p..before - 1, blended);
    knots.insert(after, u);
    Ok(())
}

/// A curve over `[0, 1]` cut at its middle.
fn halves(curve: &NurbsCurve) -> Result<[NurbsCurve; 2], OperationsError> {
    Ok([part(curve, 0.0, 0.5)?, part(curve, 0.5, 1.0)?])
}

/// A curve over `[0, 1]` in two parts that overlap: a point of it is well
/// inside one of them, or near an end of it, but never where they were cut.
fn overlapping(curve: &NurbsCurve) -> Result<[NurbsCurve; 2], OperationsError> {
    Ok([part(curve, 0.0, 0.5625)?, part(curve, 0.4375, 1.0)?])
}

/// A Bézier piece of a side: which side, the stretch of it the piece covers,
/// as its place in the side's run of pieces, and the piece over `[0, 1]`.
struct SidePiece {
    side: usize,
    from: f64,
    to: f64,
    curve: NurbsCurve,
}

impl SidePiece {
    /// The parts of it `overlapping` gives.
    fn cut(&self) -> Result<[Self; 2], OperationsError> {
        let [first, last] = overlapping(&self.curve)?;
        let at = |t: f64| (self.to - self.from).mul_add(t, self.from);
        let of = |from, to, curve| Self {
            side: self.side,
            from,
            to,
            curve,
        };
        Ok([
            of(self.from, at(0.5625), first),
            of(at(0.4375), self.to, last),
        ])
    }

    /// What to compare to tell whether the two cross. Where both cover one
    /// stretch of a side they are one curve, which runs one way there and does
    /// not cross itself: each is compared with the rest of the other.
    fn against(&self, other: &Self) -> Result<Vec<[NurbsCurve; 2]>, OperationsError> {
        let (a, b) = if self.from <= other.from {
            (self, other)
        } else {
            (other, self)
        };
        if a.side != b.side || a.to <= b.from {
            return Ok(vec![[a.curve.clone(), b.curve.clone()]]);
        }
        if b.to <= a.to || a.from >= b.from {
            return Ok(Vec::new());
        }
        let before = part(&a.curve, 0.0, (b.from - a.from) / (a.to - a.from))?;
        let after = part(&b.curve, (a.to - b.from) / (b.to - b.from), 1.0)?;
        Ok(vec![[before, b.curve.clone()], [a.curve.clone(), after]])
    }
}

/// The last half of one piece and the first of the next, both over `[0, 1]`
/// and of one degree, as one curve through the point where they meet.
fn bridge(from: &NurbsCurve, to: &NurbsCurve) -> Result<NurbsCurve, OperationsError> {
    let (from, to) = (part(from, 0.5, 1.0)?, part(to, 0.0, 0.5)?);
    let p = from.degree();
    let (mut poles, mut weights) = (from.control_points().to_vec(), from.weights().to_vec());
    let even = weights[weights.len() - 1] / to.weights()[0];
    poles.extend(&to.control_points()[1..]);
    weights.extend(to.weights()[1..].iter().map(|w| w * even));
    let half =
        |knots: &[f64], by: f64| knots.iter().map(|k| k.mul_add(0.5, by)).collect::<Vec<_>>();
    let mut knots = half(&from.knots()[..from.knots().len() - 1], 0.0);
    knots.extend(half(&to.knots()[p + 1..], 0.5));
    Ok(NurbsCurve::new(p, knots, poles, weights)?)
}

/// The rational Bézier pieces of `curve`, in order.
fn beziers(curve: &NurbsCurve) -> Result<Vec<NurbsCurve>, OperationsError> {
    let (low, high) = curve.domain();
    spans(curve, low, high)
}

/// The rational Bézier pieces of `curve` over `[a, b]`, in order.
fn spans(curve: &NurbsCurve, a: f64, b: f64) -> Result<Vec<NurbsCurve>, OperationsError> {
    let mut breaks = vec![a];
    breaks.extend(curve.knots().iter().filter(|&&k| a < k && k < b));
    breaks.push(b);
    breaks.dedup();
    breaks.windows(2).map(|w| part(curve, w[0], w[1])).collect()
}

/// The rational Bézier pieces of the curved `edge` as it is swept, from its
/// start to its end and on both vertices. What is asked of a profile is asked
/// of these.
///
/// A stored curve may end as far beside its vertex as the two state. The sweep
/// moves that end onto the vertex for any curve but a circle, whose arc only
/// closes on the axis: another end is joined to its vertex here over no more
/// than about the distance between them, and is the arc itself before that.
fn swept(
    topo: &Topology,
    edge: &Edge,
    origin: Point3,
    axis: Vec3,
) -> Result<Vec<NurbsCurve>, OperationsError> {
    let lin = Tolerance::new().linear;
    let start = topo.vertex(edge.start())?.point();
    let end = topo.vertex(edge.end())?.point();
    let poles = [start, end].map(|p| radial_axial(p, origin, axis).0 < lin);
    let range = crate::authoritative_edge_domain(edge, "revolve meridian")?;
    let cuts = forms(edge, range, 1)?;
    let count = cuts.len();
    let mut run = Vec::with_capacity(count);
    for (i, (curve, _, form)) in cuts.into_iter().enumerate() {
        let at = (i == 0, i + 1 == count);
        let poles = (at.0 && poles[0], at.1 && poles[1]);
        if !matches!(curve, EdgeCurve::Circle(_)) {
            run.extend(beziers(&held(&form, at, start, end)?)?);
            continue;
        }
        let form = closed(&form, poles, [start, end], origin, axis)?;
        let points = form.control_points();
        let gaps = [points[0] - start, points[points.len() - 1] - end].map(Vec3::length);
        let mut arc = beziers(&form)?;
        for (gap, here, first) in [(gaps[0], at.0, true), (gaps[1], at.1, false)] {
            if !here || gap <= lin {
                continue;
            }
            for _ in 0..CLEARANCE_DEPTH {
                let k = if first { 0 } else { arc.len() - 1 };
                if polygon_length(&arc[k]) <= gap {
                    break;
                }
                let cut = halves(&arc[k])?;
                arc.splice(k..=k, cut);
            }
            let k = if first { 0 } else { arc.len() - 1 };
            arc[k] = held(&arc[k], (first, !first), start, end)?;
        }
        run.extend(arc);
    }
    Ok(run)
}

/// Whether an end of `form`, of those `at` names, is off its vertex by more
/// than rounding: a surface that starts at the vertex there leaves the curve.
fn leaves(form: &NurbsCurve, at: (bool, bool), [start, end]: [Point3; 2]) -> bool {
    let points = form.control_points();
    let rounding = 16.0 * f64::EPSILON * super::largest_coordinate(points);
    let off = |p: Point3, vertex: Point3| (p - vertex).length() > rounding;
    (at.0 && off(points[0], start)) || (at.1 && off(points[points.len() - 1], end))
}

/// Whether an end of an arc whose vertex is on the axis is farther from it
/// than the edge states, or than the tolerance where that is less or the edge
/// states nothing; `None` where the arc has no trim.
pub(super) fn leaves_its_pole(
    topo: &Topology,
    edge: &Edge,
    circle: &remus_math::curves::Circle3D,
    origin: Point3,
    axis: Vec3,
) -> Option<bool> {
    let lin = Tolerance::new().linear;
    let stays = edge.tolerance().map_or(lin, |stated| stated.min(lin));
    let (a, b) = edge.strict_domain().ok()?;
    let mut far = false;
    for (at, vertex) in [(a, edge.start()), (b, edge.end())] {
        let vertex = topo.vertex(vertex).ok()?.point();
        let end = circle.evaluate(at);
        let rounding = 16.0 * f64::EPSILON * super::largest_coordinate(&[circle.center(), end]);
        far |= radial_axial(vertex, origin, axis).0 < lin
            && (end - vertex).length() > stays.max(rounding);
    }
    Some(far)
}

/// Length of a curve's control polygon, which its own is no longer than.
fn polygon_length(curve: &NurbsCurve) -> f64 {
    let points = curve.control_points();
    points.windows(2).map(|w| (w[1] - w[0]).length()).sum()
}

/// Whether every point of the Bézier `pieces` is `within` a convex set. Proven
/// on their hulls, cut until they tell, and disproven by a point of a piece,
/// so it is an answer about the curve and not about its poles or knots.
fn lies(pieces: &[NurbsCurve], within: impl Fn(&Point3) -> bool) -> Result<bool, OperationsError> {
    for piece in pieces {
        let mut cuts = 0;
        let mut open = vec![piece.clone()];
        while let Some(piece) = open.pop() {
            let points = piece.control_points();
            if points.iter().all(&within) {
                continue;
            }
            if cuts == STRAIGHT_CUTS || !within(&points[0]) || !within(&points[points.len() - 1]) {
                return Ok(false);
            }
            cuts += 1;
            open.extend(halves(&piece)?);
        }
    }
    Ok(true)
}

/// `curve` over `[a, b]`, cut where it may turn a corner, so that each piece
/// is smooth and sweeps a smooth patch: at a knot repeated as often as the
/// degree, and either side of a span no longer than the tolerance, as two
/// knots a rounding apart turn a corner too. It is also cut either side of a
/// span that takes next to none of the parameter, for its piece to have a
/// whole range of its own. A piece is left out while it and
/// those left out before it fit the tighter of edge and linear tolerances: the
/// next one starts at its end.
fn smooth_pieces(
    curve: &NurbsCurve,
    a: f64,
    b: f64,
    tolerance: Option<f64>,
) -> Result<Vec<NurbsCurve>, OperationsError> {
    curve.validate()?;
    let lin = Tolerance::new().linear;
    let lin = tolerance.map_or(lin, |stated| stated.min(lin));
    let p = curve.degree();
    let inside: Vec<f64> = curve
        .knots()
        .iter()
        .copied()
        .filter(|&k| a < k && k < b)
        .collect();
    // Each knot, and whether the curve is cut there.
    let mut breaks = vec![(a, true)];
    #[allow(clippy::float_cmp)] // knots of one vector, compared as stored
    for run in inside.chunk_by(|a, b| a == b) {
        if run.len() > p {
            return Err(refusal("a spline meridian that comes apart at a knot"));
        }
        breaks.push((run[0], run.len() == p));
    }
    breaks.push((b, true));
    let least = (b - a) * 2_f64.powi(-20);
    for i in 1..breaks.len() {
        let (from, to) = (breaks[i - 1].0, breaks[i].0);
        if to - from < least || polygon_length(&part(curve, from, to)?) <= lin {
            breaks[i - 1].1 = true;
            breaks[i].1 = true;
        }
    }
    let cuts: Vec<f64> = breaks.iter().filter(|b| b.1).map(|b| b.0).collect();
    let mut pieces = Vec::with_capacity(cuts.len());
    let mut left_out = 0.0;
    for cut in cuts.windows(2) {
        let piece = part(curve, cut[0], cut[1])?;
        left_out += polygon_length(&piece);
        if left_out > lin {
            pieces.push(piece);
            left_out = 0.0;
        }
    }
    if pieces.is_empty() {
        pieces.push(part(curve, a, b)?);
    }
    Ok(pieces)
}

/// Whether `edge` is a spline whose whole path is the straight segment between
/// its ends: it then sweeps what a line between its corners does, and counts
/// as one.
///
/// It lies on the chord within the rounding of its coordinates, or within the
/// tolerance of an axis it runs along, as nothing is swept there. Neither its
/// poles nor its weights matter, only where the curve goes: it is cut until
/// its hulls prove that, and that it stays between its ends. One that meets
/// the axis at one end alone and turns back on itself is refused.
pub(super) fn straight(
    topo: &Topology,
    edge: &Edge,
    origin: Point3,
    axis: Vec3,
) -> Result<bool, OperationsError> {
    Ok(straight_run(topo, edge, origin, axis)?.is_some())
}

/// The spans of a [`straight`] spline between its knots. Each is read in its
/// own knots, as another's length in the parameter says nothing of it.
fn straight_run(
    topo: &Topology,
    edge: &Edge,
    origin: Point3,
    axis: Vec3,
) -> Result<Option<Vec<NurbsCurve>>, OperationsError> {
    let EdgeCurve::NurbsCurve(curve) = edge.curve() else {
        return Ok(None);
    };
    curve.validate()?;
    let (a, b) = crate::authoritative_edge_domain(edge, "revolve meridian")?;
    let Ok(spans) = spans(curve, a.min(b), a.max(b)) else {
        return Ok(None);
    };
    let points: Vec<Point3> = spans
        .iter()
        .flat_map(|span| span.control_points().iter().copied())
        .collect();
    let lin = Tolerance::new().linear;
    let (first, last) = (points[0], points[points.len() - 1]);
    let chord = last - first;
    let length = chord.length();
    if length <= lin {
        return Ok(None);
    }
    let along = chord * (1.0 / length);
    let on_axis = |p: &Point3| radial_axial(*p, origin, axis).0 < lin;
    let start = on_axis(&topo.vertex(edge.start())?.point());
    let end = on_axis(&topo.vertex(edge.end())?.point());
    let rounding = (16.0 * f64::EPSILON * (super::largest_coordinate(&points) + length)).min(lin);
    let off = |p: &Point3| ((*p - first) - along * (*p - first).dot(along)).length();
    let along_axis = start && end && lies(&swept(topo, edge, origin, axis)?, on_axis)?;
    if !along_axis && !lies(&spans, |p| off(p) <= rounding)? {
        return Ok(None);
    }
    let at = |p: Point3| (p - first).dot(along);
    if !stays_between(&spans, at, length, false)? {
        return Ok(None);
    }
    if start != end && !stays_between(&spans, at, length, true)? {
        return Err(refusal("a side that turns back on itself from the axis"));
    }
    Ok(Some(spans))
}

/// Whether a curve along a line stays between its ends, `at` nought and
/// `length` along it, to the tolerance, and with `one_way` never turns back
/// by more than that. Proven on the hulls of its pieces, in order, and
/// disproven by a point of it.
fn stays_between(
    spans: &[NurbsCurve],
    at: impl Fn(Point3) -> f64,
    length: f64,
    one_way: bool,
) -> Result<bool, OperationsError> {
    let lin = Tolerance::new().linear;
    let mut farthest = 0.0_f64;
    let mut cuts = 0;
    let mut open: Vec<NurbsCurve> = spans.iter().rev().cloned().collect();
    while let Some(piece) = open.pop() {
        let run: Vec<f64> = piece.control_points().iter().map(|&p| at(p)).collect();
        let within = |low: f64, v: f64| v >= low - lin && v <= length + lin;
        let mut low = if one_way { farthest } else { 0.0 };
        let proven = run.iter().all(|&v| {
            let kept = within(low, v);
            if one_way {
                low = low.max(v);
            }
            kept
        });
        if proven {
            farthest = farthest.max(run[run.len() - 1]);
            continue;
        }
        let low = if one_way { farthest } else { 0.0 };
        if cuts == STRAIGHT_CUTS || !within(low, run[0]) || !within(low, run[run.len() - 1]) {
            return Ok(false);
        }
        cuts += 1;
        let [first, second] = halves(&piece)?;
        open.push(second);
        open.push(first);
    }
    Ok(true)
}

/// The use of a [`straight`] spline's edge to sweep, or `None` for any other
/// edge: the edge itself where it runs its segment evenly from corner to
/// corner, as its ruled wall's own side does, and otherwise a new one between
/// the same corners that does.
/// One with an end on the axis is swept as a line, whose cone, plane or edge
/// along the axis meets the axis where a ruled wall has a side of no length.
pub(super) fn evened(
    topo: &mut Topology,
    use_: OrientedEdge,
    origin: Point3,
    axis: Vec3,
) -> Result<Option<OrientedEdge>, OperationsError> {
    let edge = topo.edge(use_.edge())?;
    let Some(run) = straight_run(topo, edge, origin, axis)? else {
        return Ok(None);
    };
    let ends = [edge.start(), edge.end()];
    let points = [topo.vertex(ends[0])?.point(), topo.vertex(ends[1])?.point()];
    let lin = Tolerance::new().linear;
    let mut even;
    if points
        .iter()
        .any(|&p| radial_axial(p, origin, axis).0 < lin)
    {
        even = Edge::with_tolerance(ends[0], ends[1], EdgeCurve::Line, edge.tolerance());
    } else {
        let (a, b) = crate::authoritative_edge_domain(edge, "revolve meridian")?;
        let met = if a < b {
            points
        } else {
            [points[1], points[0]]
        };
        if let [span] = run.as_slice()
            && let &[from, to] = span.weights()
            && from.to_bits() == to.to_bits()
            && !leaves(span, (true, true), met)
        {
            return Ok(Some(use_));
        }
        let knots = vec![0.0, 0.0, 1.0, 1.0];
        let curve = NurbsCurve::new(1, knots, points.to_vec(), vec![1.0; 2])?;
        let curve = EdgeCurve::NurbsCurve(curve);
        even = Edge::with_tolerance(ends[0], ends[1], curve, edge.tolerance());
        even.set_trim(Some((0.0, 1.0)));
    }
    Ok(Some(OrientedEdge::new(
        topo.add_edge(even),
        use_.is_forward(),
    )))
}

/// The signed area of a closed loop of edges, and how far from it the value
/// given can be.
#[derive(Clone, Copy)]
pub(super) struct SignedArea {
    pub(super) value: f64,
    error: f64,
}

impl SignedArea {
    /// Whether the loop turns counterclockwise, or `None` where the data do
    /// not say.
    pub(super) fn turns_ccw(self) -> Option<bool> {
        (self.value.abs() > self.error).then_some(self.value > 0.0)
    }
}

/// A Bézier stretch of a spline in the plane of its loop, and twice the area
/// between it and its chord.
struct Stretch {
    curve: NurbsCurve,
    /// Where the edge it is a stretch of begins, and which way that runs.
    from: Point3,
    sign: f64,
    bulge: Bulge,
    /// Length of its control polygon, which its own is no longer than.
    length: f64,
}

/// Twice the area between a Bézier curve and its chord.
#[derive(Clone, Copy)]
struct Bulge {
    value: f64,
    /// How far from it the true one can be.
    slack: f64,
    /// What it may have lost to rounding.
    rounding: f64,
}

impl Stretch {
    fn new(curve: NurbsCurve, from: Point3, sign: f64) -> Self {
        let (hull, series) = (hull_bulge(&curve), series_bulge(&curve));
        let bulge = match series {
            Some(b) if b.slack + b.rounding < hull.slack => b,
            Some(_) | None => hull,
        };
        let length = polygon_length(&curve);
        Self {
            curve,
            from,
            sign,
            bulge,
            length,
        }
    }

    /// Twice the area its chord sweeps about the start of its edge.
    fn chord(&self) -> f64 {
        let points = self.curve.control_points();
        let run = points[points.len() - 1] - points[0];
        self.sign * cross(points[0] - self.from, run)
    }
}

/// None, and how far from that it can be. Weights are positive: the curve lies
/// in the hull of its poles, and crosses a line no more often than their
/// polygon does. So it is no higher over the chord than they are, and runs no
/// longer along it.
fn hull_bulge(curve: &NurbsCurve) -> Bulge {
    let points = curve.control_points();
    let (first, last) = (points[0], points[points.len() - 1]);
    // A closed one is measured from a line through its end instead.
    let far = points.iter().fold(last - first, |far, &p| {
        let to = p - first;
        if last == first && to.length() > far.length() {
            to
        } else {
            far
        }
    });
    let (mut high, mut run) = (0.0_f64, 0.0);
    if let Ok(along) = far.normalize() {
        for p in points {
            high = high.max(cross(along, *p - first).abs());
        }
        for w in points.windows(2) {
            run += along.dot(w[1] - w[0]).abs();
        }
    }
    Bulge {
        value: 0.0,
        slack: 2.0 * high * run,
        rounding: 0.0,
    }
}

/// Terms kept of the series in [`series_bulge`].
const TERMS: usize = 6;

/// It in closed form, where the weights are near enough each other to say.
///
/// With `(X, Y) / W` the curve about its start it is `∫ (X Y' − Y X') / W²`,
/// the quotient's own derivative falling out. All but `W` are polynomials,
/// whose integral over `[0, 1]` is the mean of their Bernstein coefficients.
/// `W` is a constant times `1 + δ`, where `δ` is within the `d < 1` its own
/// coefficients are, and `1 / (1 + δ)² = Σ (k + 1) (−δ)^k`. What is left out
/// after `K` terms comes to at most `Σ_{k ≥ K} (k + 1) d^k` of the mean of the
/// numerator's size. Equal weights leave nothing out.
fn series_bulge(curve: &NurbsCurve) -> Option<Bulge> {
    let p = curve.degree();
    let weights = curve.weights();
    let (low, high) = weights
        .iter()
        .fold((f64::INFINITY, 0.0_f64), |(a, b), &w| (a.min(w), b.max(w)));
    let middle = low / 2.0 + high / 2.0;
    let spread = (high - low) / 2.0 / middle;
    // Binomials of the degrees met here stay well inside what a float holds.
    if p > 24 || !spread.is_finite() || spread > 0.5 {
        return None;
    }
    let first = curve.control_points()[0];
    let along = |of: &dyn Fn(Vec3) -> f64| -> Vec<f64> {
        let poles = curve.control_points().iter().zip(weights);
        poles.map(|(&q, w)| of(q - first) * (w / middle)).collect()
    };
    let (x, y) = (along(&|v| v.x()), along(&|v| v.y()));
    #[allow(clippy::cast_precision_loss)]
    let degree = p as f64;
    let slope = |c: &[f64]| -> Vec<f64> { c.windows(2).map(|w| degree * (w[1] - w[0])).collect() };
    let size = |c: &[f64]| -> Vec<f64> { c.iter().map(|v| v.abs()).collect() };
    #[allow(clippy::cast_precision_loss)]
    let mean = |c: &[f64]| c.iter().sum::<f64>() / c.len() as f64;
    let (dx, dy) = (slope(&x), slope(&y));
    let (one, other) = (product(&x, &dy), product(&y, &dx));
    let swept: Vec<f64> = one.iter().zip(&other).map(|(a, b)| a - b).collect();
    let terms = mean(&product(&size(&x), &size(&dy))) + mean(&product(&size(&y), &size(&dx)));

    let mut value = mean(&swept);
    let slack = if spread > 0.0 {
        let off: Vec<f64> = weights.iter().map(|w| (w - middle) / middle).collect();
        let mut term = swept.clone();
        let (mut factor, mut power) = (1.0, 1.0);
        for _ in 1..TERMS {
            term = product(&term, &off).iter().map(|v| -v).collect();
            factor += 1.0;
            power *= spread;
            value += factor * mean(&term);
        }
        power *= spread;
        let left = factor.mul_add(1.0 - spread, 1.0);
        power * left / (1.0 - spread).powi(2) * mean(&size(&swept))
    } else {
        0.0
    };
    Some(Bulge {
        value,
        slack,
        rounding: 32.0 * f64::EPSILON * degree * terms / (1.0 - spread).powi(2),
    })
}

/// Bernstein coefficients of the product of two polynomials given by theirs.
fn product(a: &[f64], b: &[f64]) -> Vec<f64> {
    let row = |n: usize| -> Vec<f64> {
        let mut row = vec![1.0_f64; n];
        for k in 1..n {
            #[allow(clippy::cast_precision_loss)]
            let step = (n - k) as f64 / k as f64;
            row[k] = row[k - 1] * step;
        }
        row
    };
    let (over_a, over_b) = (row(a.len()), row(b.len()));
    let mut out = vec![0.0; a.len() + b.len() - 1];
    for (i, (p, m)) in a.iter().zip(&over_a).enumerate() {
        for (j, (q, n)) in b.iter().zip(&over_b).enumerate() {
            out[i + j] += (p * m) * (q * n);
        }
    }
    let over = row(out.len());
    out.iter().zip(over).map(|(c, n)| c / n).collect()
}

/// A sum of many terms that keeps what each addition drops.
#[derive(Clone, Copy, Default)]
struct Sum {
    value: f64,
    dropped: f64,
}

impl Sum {
    fn add(&mut self, term: f64) {
        let next = self.value + term;
        self.dropped += if self.value.abs() >= term.abs() {
            (self.value - next) + term
        } else {
            (term - next) + self.value
        };
        self.value = next;
    }

    fn total(self) -> f64 {
        self.value + self.dropped
    }
}

/// The third component of `a × b`, of two vectors in the plane of a loop.
fn cross(a: Vec3, b: Vec3) -> f64 {
    a.x().mul_add(b.y(), -(a.y() * b.x()))
}

/// `x − sin x`, or `sinh x − x`, without cancellation.
fn past_sine(x: f64, hyperbolic: bool) -> f64 {
    if x.abs() >= 1.0 {
        return if hyperbolic {
            x.sinh() - x
        } else {
            x - x.sin()
        };
    }
    let square = if hyperbolic { x * x } else { -x * x };
    let mut term = x * x * x / 6.0;
    let mut sum = 0.0;
    for k in 2..12 {
        sum += term;
        let n = 2.0 * f64::from(k);
        term *= square / (n * (n + 1.0));
    }
    sum
}

/// Two unit vectors across `normal`, a unit vector, that turn with it.
fn in_plane(normal: Vec3) -> Result<(Vec3, Vec3), OperationsError> {
    let least = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ]
    .into_iter()
    .fold(None, |best: Option<Vec3>, e| match best {
        Some(b) if b.dot(normal).abs() <= e.dot(normal).abs() => Some(b),
        _ => Some(e),
    })
    .unwrap_or(normal);
    let u = normal.cross(least).normalize()?;
    Ok((u, normal.cross(u)))
}

/// The area of a loop of edges as they run, seen against `normal`, decided
/// from what is stored.
///
/// The loop is laid in its plane from one of its own corners, so where it lies
/// changes nothing but the coordinates it is stored with, and how far a
/// corner is off the plane does not count. Its area is that of the polygon of
/// its corners, and between each curve and its chord. A conic's is a closed
/// form, and so is a spline's of even weights. Any other spline's lies between
/// bounds, and it is cut, where they are widest, until they leave the sign of
/// the whole in no doubt. What is left is rounding, which is bounded too, so
/// an unresolved sign is that of an area lost in it.
pub(super) fn signed_area(
    topo: &Topology,
    uses: &[OrientedEdge],
    normal: Vec3,
) -> Result<SignedArea, OperationsError> {
    let normal = normal.normalize()?;
    let (u, v) = in_plane(normal)?;
    let Some(first) = uses.first() else {
        return Ok(SignedArea {
            value: 0.0,
            error: 0.0,
        });
    };
    let about = topo.vertex(topo.edge(first.edge())?.start())?.point();
    let laid = |p: Point3| {
        let to = p - about;
        Point3::new(to.dot(u), to.dot(v), 0.0)
    };

    let origin = Point3::new(0.0, 0.0, 0.0);
    // Twice the area, and what of it is in doubt.
    let (mut twice, mut doubt) = (Sum::default(), 0.0);
    let (mut reach, mut length) = (0.0_f64, 0.0);
    let mut open = Vec::new();
    for use_ in uses {
        let edge = topo.edge(use_.edge())?;
        let start = laid(topo.vertex(edge.start())?.point());
        let end = laid(topo.vertex(edge.end())?.point());
        let sign = if use_.is_forward() { 1.0 } else { -1.0 };
        twice.add(sign * cross(start - origin, end - start));
        reach = reach.max((start - origin).length());
        length += (end - start).length();
        let (x, y, scale, hyperbolic) = match edge.curve() {
            EdgeCurve::Line => continue,
            EdgeCurve::Circle(c) => (c.u_axis(), c.v_axis(), c.radius() * c.radius(), false),
            EdgeCurve::Ellipse(e) => {
                let scale = e.semi_major() * e.semi_minor();
                (e.u_axis(), e.v_axis(), scale, false)
            }
            EdgeCurve::Hyperbola(h) => {
                let scale = -h.semi_major() * h.semi_minor();
                (h.u_axis(), h.v_axis(), scale, true)
            }
            EdgeCurve::Parabola(p) => {
                let (a, b) = crate::authoritative_edge_domain(edge, "revolve meridian")?;
                let handed = sign * p.axis_dir().cross(p.u_axis()).dot(normal);
                let (run, scale) = (b - a, handed / (12.0 * p.focal_length()));
                twice.add(-scale * run * run * run);
                let shift = (a.abs() + b.abs()).max(run.abs());
                doubt += 16.0 * f64::EPSILON * scale.abs() * run * run * shift;
                continue;
            }
            EdgeCurve::NurbsCurve(curve) => {
                curve.validate()?;
                let (a, b) = crate::authoritative_edge_domain(edge, "revolve meridian")?;
                let sign = if a < b { sign } else { -sign };
                let (a, b) = (a.min(b), a.max(b));
                let poles = curve.control_points().iter().map(|&p| laid(p)).collect();
                let curve = NurbsCurve::new(
                    curve.degree(),
                    curve.knots().to_vec(),
                    poles,
                    curve.weights().to_vec(),
                )?;
                let pieces = spans(&curve, a, b)?;
                let from = pieces[0].control_points()[0];
                open.extend(pieces.into_iter().map(|p| Stretch::new(p, from, sign)));
                continue;
            }
        };
        let (a, b) = crate::authoritative_edge_domain(edge, "revolve meridian")?;
        let (run, scale) = (b - a, sign * scale * x.cross(y).dot(normal));
        let bulge = past_sine(run, hyperbolic);
        twice.add(scale * bulge);
        // The sine's own rounding, where it is not summed, and the trim's.
        let sine = if run.abs() < 1.0 { 0.0 } else { run.abs() };
        let speed = if hyperbolic {
            run * run / 2.0 * run.cosh()
        } else {
            (run * run / 2.0).min(2.0)
        };
        doubt += 16.0
            * f64::EPSILON
            * scale.abs()
            * speed.mul_add(a.abs() + b.abs(), bulge.abs() + sine);
    }

    let most = AREA_CUTS.max(64 * open.len());
    let (mut cuts, mut rounds) = (0, 0.0);
    loop {
        let (mut sum, mut slack, mut lost) = (twice, 0.0, doubt);
        let (mut far, mut run) = (reach, length);
        for stretch in &open {
            sum.add(stretch.chord());
            sum.add(stretch.sign * stretch.bulge.value);
            slack += stretch.bulge.slack;
            lost += stretch.bulge.rounding;
            run += stretch.length;
            for p in stretch.curve.control_points() {
                far = far.max((*p - origin).length());
            }
        }
        // Every point is off by a few roundings of its distance from the
        // first corner, and by as many more each time its curve was cut.
        // Neighbours share it, so that moves the outline, and no more.
        let rounding = (8.0 * f64::EPSILON * (rounds + 2.0) * far).mul_add(run, lost);
        let read = SignedArea {
            value: sum.total() / 2.0,
            error: f64::midpoint(slack, rounding),
        };
        if read.turns_ccw().is_some() || slack <= rounding || cuts >= most {
            return Ok(read);
        }
        #[allow(clippy::cast_precision_loss)]
        let widest = slack / (2.0 * open.len() as f64);
        let mut next = Vec::with_capacity(open.len() + 1);
        for stretch in open {
            if stretch.bulge.slack < widest {
                next.push(stretch);
                continue;
            }
            cuts += 1;
            for half in halves(&stretch.curve)? {
                next.push(Stretch::new(half, stretch.from, stretch.sign));
            }
        }
        open = next;
        rounds += 1.0;
    }
}

/// A profile's boundary as it is swept: its corners, points all along its
/// edges, and the Bézier pieces of its curves.
struct Outline {
    corners: Vec<Point3>,
    points: Vec<Point3>,
    pieces: Vec<NurbsCurve>,
    /// Twice the vector areas of the outer wire, through its corners and
    /// through its points: neither depends on where the wire begins.
    areas: [Vec3; 2],
}

impl Outline {
    fn read(
        topo: &Topology,
        wires: &[WireId],
        origin: Point3,
        axis: Vec3,
    ) -> Result<Self, OperationsError> {
        let area = |points: &[Point3]| {
            let turns = points
                .windows(2)
                .map(|w| (w[0] - points[0], w[1] - points[0]));
            turns.fold(Vec3::new(0.0, 0.0, 0.0), |sum, (a, b)| sum + a.cross(b))
        };
        let zero = Vec3::new(0.0, 0.0, 0.0);
        let mut read = Self {
            corners: Vec::new(),
            points: Vec::new(),
            pieces: Vec::new(),
            areas: [zero, zero],
        };
        for (index, &wire) in wires.iter().enumerate() {
            for use_ in topo.wire(wire)?.edges() {
                let edge = topo.edge(use_.edge())?;
                let corner = topo.vertex(use_.oriented_start(edge))?.point();
                read.corners.push(corner);
                read.points.push(corner);
                if matches!(edge.curve(), EdgeCurve::Line) {
                    continue;
                }
                let run = swept(topo, edge, origin, axis)?;
                let mut inside: Vec<_> = run.iter().flat_map(along).collect();
                if !use_.is_forward() {
                    inside.reverse();
                }
                read.points.extend(inside);
                read.pieces.extend(run);
            }
            if index == 0 {
                read.areas = [area(&read.corners), area(&read.points)];
            }
        }
        read.corners.compact_sort_by(before);
        read.points.compact_sort_by(before);
        Ok(read)
    }

    /// The normals of the planes the boundary may lie in, the likeliest first,
    /// and whether that is one through the axis: that plane, so that a corner's
    /// own error does not tilt it off the axis, then those of the corners, and
    /// of points along the edges too.
    fn normals(&self, origin: Point3, axis: Vec3) -> [(Option<Vec3>, bool); 5] {
        let alike: Vec<_> = self.points.iter().map(|&p| (p, 0.0)).collect();
        let through_axis = through_axis(&alike, origin, axis);
        let [by_corners, by_points] = self.areas.map(|area| area.normalize().ok());
        [
            (through_axis, true),
            (by_corners, false),
            (plane_normal(&self.corners), false),
            (by_points, false),
            (plane_normal(&self.points), false),
        ]
    }

    /// A point of the plane square to `normal` half way between the farthest
    /// points of the boundary on either side: no corner is farther from it
    /// than half of what the boundary strays, whichever comes first.
    fn middle(&self, normal: Vec3) -> Point3 {
        let first = self.corners[0];
        let (low, high) = spread(self.points.iter().map(|&p| (p - first).dot(normal)));
        first + normal * f64::midpoint(low, high)
    }
}

/// The normal of the plane through the axis that `points` stray from least,
/// each beyond what is allowed it. One within the tolerance of the axis is not
/// asked, as how the plane leans is next to nothing to it.
fn through_axis(points: &[(Point3, f64)], origin: Point3, axis: Vec3) -> Option<Vec3> {
    let lin = Tolerance::new().linear;
    let turns = points.iter().map(|(p, _)| axis.cross(*p - origin));
    let widest = turns.fold(Vec3::new(0.0, 0.0, 0.0), |far, to| {
        if to.length() > far.length() { to } else { far }
    });
    let reach = widest.length();
    let normal = widest.normalize().ok().filter(|_| reach > lin)?;
    let across = normal.cross(axis);
    let places: Vec<(f64, f64, f64)> = points
        .iter()
        .map(|(p, allowed)| {
            let to = *p - origin;
            (to.dot(across), to.dot(normal), *allowed)
        })
        .filter(|(r, _, _)| r.abs() >= lin)
        .collect();
    let most = |of: &dyn Fn(&(f64, f64, f64)) -> f64| spread(places.iter().map(of)).1;
    let strays = |lean: f64| most(&|&(r, y, allowed)| lean.mul_add(-r, y).abs() - allowed);
    // Leaning by more takes every point farther than any is now.
    let nearest = -most(&|(r, _, _)| -r.abs());
    let bound = 2.0 * most(&|(_, y, _)| y.abs()) / nearest;
    let (mut low, mut high) = (-bound, bound);
    for _ in 0..200 {
        let third = (high - low) / 3.0;
        if strays(low + third) <= strays(high - third) {
            high -= third;
        } else {
            low += third;
        }
    }
    (normal - across * f64::midpoint(low, high))
        .normalize()
        .ok()
}

/// The plane a flat cap lies in, by its normal, which points along `normal`,
/// and a point of it: one that holds every edge of every wire, as it is swept
/// and all along, within what that edge states, or the tolerance where it
/// states nothing, and the rounding of its coordinates. `None` where none is
/// proven to.
///
/// Planes are tried square to `normal`, to that through the axis which the
/// edges stray from least beyond what they state, and to any normal the
/// boundary gives, or the edges that state least do. The first that holds and
/// has those edges within the tolerance is taken, else the one that has them
/// nearest. Where edges are farther from it than that, four straight sides get
/// no flat cap, as a ruled one holds them exactly, and no outline does that
/// could touch itself in the plane.
///
/// The plane is half way between the farthest points of the edges that state
/// least, and no farther from there than another edge needs: a loose edge does
/// not move it off a tight one. Neither where a wire begins nor how its edges
/// are stored matters.
///
/// The other cap is this one turned, and so are the edges on it but for a
/// corner on the axis where those stay where they are: such a corner is held
/// to the cap after `turn` as well.
pub(super) fn flat_cap(
    topo: &Topology,
    wires: &[WireId],
    normal: Vec3,
    (origin, axis): (Point3, Vec3),
    turn: Option<f64>,
) -> Result<Option<(Vec3, Point3)>, OperationsError> {
    let lin = Tolerance::new().linear;
    let mut edges = Vec::new();
    for &wire in wires {
        for use_ in topo.wire(wire)?.edges() {
            let edge = topo.edge(use_.edge())?;
            let mut points = vec![
                topo.vertex(edge.start())?.point(),
                topo.vertex(edge.end())?.point(),
            ];
            let pieces = if matches!(edge.curve(), EdgeCurve::Line) {
                Vec::new()
            } else {
                swept(topo, edge, origin, axis)?
            };
            points.extend(pieces.iter().flat_map(along));
            edges.push((points, pieces, edge.tolerance().unwrap_or(lin)));
        }
    }
    let least = edges.iter().map(|e| e.2).fold(f64::INFINITY, f64::min);
    let mut stated: Vec<(Point3, f64)> = edges
        .iter()
        .flat_map(|e| e.0.iter().map(|&p| (p, e.2)))
        .collect();
    stated.compact_sort_by(|(p, a), (q, b)| before(p, q).then_with(|| a.total_cmp(b)));
    let tightest = stated.iter().filter(|(_, within)| *within <= least);
    let tightest: Vec<_> = tightest.map(|(p, _)| *p).collect();
    let read = Outline::read(topo, wires, origin, axis)?;
    let given = read.normals(origin, axis).map(|(normal, _)| normal);
    let normals = [Some(normal), through_axis(&stated, origin, axis)]
        .into_iter()
        .chain(given)
        .chain(std::iter::once(plane_normal(&tightest)));
    let all: Vec<_> = stated.iter().map(|(p, _)| *p).collect();
    let near = 2.0 * (lin + level_rounding(&all, origin, normal));
    let mut best: Option<(f64, f64, Vec3, f64)> = None;
    for square in normals.flatten() {
        let square = if square.dot(normal) < 0.0 {
            -square
        } else {
            square
        };
        let turned = turn.map(|angle| rotate_vec(square, axis, angle));
        // The middle of the tightest edges, and the levels that hold all.
        let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
        let (mut from, mut to) = (f64::NEG_INFINITY, f64::INFINITY);
        let (mut lowest, mut highest) = (f64::INFINITY, f64::NEG_INFINITY);
        for (points, pieces, stated) in &edges {
            let mut hold = |(least_read, most_read): (f64, f64), rounding: f64| {
                let within = stated.max(rounding);
                from = from.max(most_read - within);
                to = to.min(least_read + within);
                lowest = lowest.min(least_read);
                highest = highest.max(most_read);
                if *stated <= least {
                    low = low.min(least_read);
                    high = high.max(most_read);
                }
            };
            let rounding = level_rounding(points, origin, square);
            let mut read = spread(points.iter().map(|p| (*p - origin).dot(square)));
            for piece in pieces {
                read.0 = read.0.min(-reach(piece, origin, -square, rounding)?);
                read.1 = read.1.max(reach(piece, origin, square, rounding)?);
            }
            hold(read, rounding);
            let Some(turned) = turned else { continue };
            for p in &points[..2] {
                if radial_axial(*p, origin, axis).0 < lin {
                    let there = (*p - origin).dot(turned);
                    hold((there, there), level_rounding(&[*p], origin, turned));
                }
            }
        }
        // Rounding does not tell two planes apart.
        let width = high - low;
        if from > to || best.as_ref().is_some_and(|b| width >= 0.999 * b.0) {
            continue;
        }
        // Off the very ends of those levels, for the rounding of the plane.
        let inset = (to - from) / 1024.0;
        let level = f64::midpoint(low, high).max(from + inset).min(to - inset);
        best = Some((width, highest - lowest, square, level));
        if width <= near {
            break;
        }
    }
    let Some((_, wide, square, level)) = best else {
        return Ok(None);
    };
    if wide > near
        && ((turn.is_none() && four_convex_sides(topo, wires, square)?)
            || !clear_outline(topo, wires, square, wide, (origin, axis))?)
    {
        return Ok(None);
    }
    Ok(Some((square, origin + square * level)))
}

/// Whether the profile is four straight sides that turn one way about `normal`:
/// the ruled patch between them then lies on every side, wherever the corners
/// are, and does not fold.
fn four_convex_sides(
    topo: &Topology,
    wires: &[WireId],
    normal: Vec3,
) -> Result<bool, OperationsError> {
    let [wire] = wires else { return Ok(false) };
    let mut corners = Vec::new();
    for use_ in topo.wire(*wire)?.edges() {
        let edge = topo.edge(use_.edge())?;
        if !matches!(edge.curve(), EdgeCurve::Line) {
            return Ok(false);
        }
        corners.push(topo.vertex(use_.oriented_start(edge))?.point());
    }
    let turn = |i: usize| {
        let [a, b, c] = [0, 1, 2].map(|k| corners[(i + k) % 4]);
        (b - a).cross(c - b).dot(normal)
    };
    Ok(corners.len() == 4 && ((0..4).all(|i| turn(i) > 0.0) || (0..4).all(|i| turn(i) < 0.0)))
}

/// Whether the wires of a flat cap stay clear of themselves however they are
/// brought into its plane.
///
/// Points up to `h` off the plane move in it by up to `√2 h` from one way of
/// projecting them to another (along the normal, or along the coordinate it
/// takes most of), and two of them by twice that against each other. A narrow
/// outline can then touch or fold onto itself, and a mesh of it loses a part.
/// Two sides with no common corner have to be farther apart than that, and so
/// has the far end of a side from the one before it.
fn clear_outline(
    topo: &Topology,
    wires: &[WireId],
    normal: Vec3,
    wide: f64,
    (origin, axis): (Point3, Vec3),
) -> Result<bool, OperationsError> {
    let least = std::f64::consts::SQRT_2 * wide;
    let flat = |p: Point3| p + normal * -(p - origin).dot(normal);
    let mut sides = Vec::new();
    for &wire in wires {
        sides.extend(tracks(topo, wire, (origin, axis))?.into_iter().map(|side| {
            let points: Vec<_> = side.points.iter().map(|&p| flat(p)).collect();
            (points, side.ends)
        }));
    }
    let off = |p: Point3, line: &[Point3]| {
        line.windows(2)
            .map(|w| {
                let (to, from) = (w[1] - w[0], p - w[0]);
                let long = to.dot(to);
                let t = if long > 0.0 {
                    (from.dot(to) / long).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                (from - to * t).length()
            })
            .fold(f64::INFINITY, f64::min)
    };
    for (i, (a, ends)) in sides.iter().enumerate() {
        for (b, others) in &sides[i + 1..] {
            let apart = |end: usize| !others.contains(&ends[end]);
            let away = |end: usize| !ends.contains(&others[end]);
            let near = if apart(0) && apart(1) {
                a.iter().any(|&p| off(p, b) <= least) || b.iter().any(|&p| off(p, a) <= least)
            } else {
                (apart(0) && off(a[0], b) <= least)
                    || (apart(1) && off(a[a.len() - 1], b) <= least)
                    || (away(0) && off(b[0], a) <= least)
                    || (away(1) && off(b[b.len() - 1], a) <= least)
            };
            if near {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// A side of a profile, by points along it in the direction its wire runs, and
/// the vertices it runs between.
struct Track {
    points: Vec<Point3>,
    ends: [VertexId; 2],
    within: f64,
}

/// The sides of a wire: the two ends of a line, and points all along any other.
fn tracks(
    topo: &Topology,
    wire: WireId,
    (origin, axis): (Point3, Vec3),
) -> Result<Vec<Track>, OperationsError> {
    let mut sides = Vec::new();
    for use_ in topo.wire(wire)?.edges() {
        let edge = topo.edge(use_.edge())?;
        let mut ends = [edge.start(), edge.end()];
        let mut points = if matches!(edge.curve(), EdgeCurve::Line) {
            vec![topo.vertex(ends[0])?.point(), topo.vertex(ends[1])?.point()]
        } else {
            let pieces = swept(topo, edge, origin, axis)?;
            pieces.iter().flat_map(along).collect()
        };
        if !use_.is_forward() {
            ends.reverse();
            points.reverse();
        }
        let within = edge.tolerance().unwrap_or(0.0);
        sides.push(Track {
            points,
            ends,
            within,
        });
    }
    Ok(sides)
}

/// Where the quadratic that reads `start`, `middle` and `end` at 0, 1/2 and 1
/// is zero between 0 and 1.
fn unit_roots([start, middle, end]: [f64; 3]) -> [Option<f64>; 2] {
    let square = 2.0 * (start + end - 2.0 * middle);
    let slope = end - start - square;
    let under = slope.mul_add(slope, -4.0 * square * start);
    if under < 0.0 {
        return [None; 2];
    }
    let half = -0.5 * (slope + under.sqrt().copysign(slope));
    [half / square, start / half].map(|t| (t > 0.0 && t < 1.0).then_some(t))
}

/// A planar profile that strays from its carrier by more than the tolerance,
/// read without it.
pub(super) struct OffCarrier {
    /// The normal its boundary strays least along.
    pub normal: Vec3,
    /// The normal of the plane through the axis that it strays from least.
    pub through: Option<Vec3>,
    /// Whether each wire, the outer one first, runs so that `∮ ρ² dz` over it
    /// is positive: it then faces against the turn.
    pub turns: Vec<bool>,
}

/// Reads a planar profile that strays from the carrier square to `normal` by
/// more than the tolerance; `None` where it does not, and the carrier says.
///
/// What a turn does to a profile depends on its boundary in the half-plane of
/// radius and height, and on no plane that nearly holds it. The volume swept
/// is `θ ∮ −(ρ²/2) dz`, whose sign says which way it faces. It sweeps through
/// itself where two of its points come to one radius and height. It is refused
/// where the image of its boundary crosses itself, and where a straight run
/// between two points of it at one height comes nearer to the axis than
/// either: such a run turns back on itself. A turn whose sign is within its
/// rounding is refused too.
pub(super) fn off_carrier(
    topo: &Topology,
    wires: &[WireId],
    normal: Vec3,
    origin: Point3,
    axis: Vec3,
) -> Result<Option<OffCarrier>, OperationsError> {
    let lin = Tolerance::new().linear;
    let outline = Outline::read(topo, wires, origin, axis)?;
    let strays = |normal: Vec3| {
        let (low, high) = spread(outline.points.iter().map(|&p| (p - origin).dot(normal)));
        (high - low) / 2.0
    };
    let (mut nearest, mut own) = (strays(normal), normal);
    if nearest <= lin + level_rounding(&outline.points, origin, normal) {
        return Ok(None);
    }
    let fits = outline.normals(origin, axis);
    let through = fits.iter().find(|fit| fit.1).and_then(|fit| fit.0);
    for normal in fits.into_iter().filter_map(|(normal, _)| normal) {
        let far = strays(normal);
        // Rounding does not tell two planes apart.
        if far < 0.999 * nearest {
            (nearest, own) = (far, normal);
        }
    }
    let mut loops = Vec::new();
    for &wire in wires {
        loops.push(tracks(topo, wire, (origin, axis))?);
    }
    let sides: Vec<&Track> = loops.iter().flatten().collect();

    // Each straight stretch as it lies about the axis, and its height.
    let square = |p: Point3| {
        let to = p - origin;
        let height = to.dot(axis);
        (to - axis * height, height)
    };
    let mut runs = Vec::new();
    for (at, side) in sides.iter().enumerate() {
        for w in side.points.windows(2) {
            runs.push((at, [square(w[0]), square(w[1])]));
        }
    }
    let folded = || refusal("a profile that turns back over itself about the axis");
    // How far a run from `p` to `q` comes nearer to the axis than its ends.
    let dips = |p: Vec3, q: Vec3| {
        let to = q - p;
        let long = to.dot(to);
        let foot = if long > 0.0 { -p.dot(to) / long } else { 0.0 };
        if foot > 0.0 && foot < 1.0 {
            p.length().min(q.length()) - (p + to * foot).length()
        } else {
            0.0
        }
    };
    for (i, (side, [a, b])) in runs.iter().enumerate() {
        let level = (b.1 - a.1).abs() <= lin;
        if level && dips(a.0, b.0) > lin {
            return Err(folded());
        }
        for (other, [c, d]) in &runs[i + 1..] {
            let low = a.1.min(b.1).max(c.1.min(d.1));
            let high = a.1.max(b.1).min(c.1.max(d.1));
            if low > high {
                continue;
            }
            let met = side == other
                || sides[*side]
                    .ends
                    .iter()
                    .any(|v| sides[*other].ends.contains(v));
            let deep = if met {
                lin + sides[*side].within.max(sides[*other].within)
            } else {
                lin
            };
            let (mut nearer, mut farther) = (false, false);
            // A level run is at its height all along: by its two ends.
            let at = |[from, to]: &[(Vec3, f64); 2], height: f64| {
                let rise = to.1 - from.1;
                if rise.abs() <= lin {
                    [from.0, to.0]
                } else {
                    let t = ((height - from.1) / rise).clamp(0.0, 1.0);
                    [from.0 + (to.0 - from.0) * t; 2]
                }
            };
            let height = |t: f64| (high - low).mul_add(t, low);
            // Each end of the run across them is nearest to the axis, or both
            // are as far from it, at the roots of a quadratic in the height.
            let mut turns = vec![0.0, 1.0];
            let ends = [0.0, 0.5, 1.0].map(|t| {
                let [p, q] = [&[*a, *b], &[*c, *d]].map(|run| at(run, height(t))[0]);
                [p.dot(q - p), q.dot(q - p), p.dot(p) - q.dot(q)]
            });
            for i in 0..3 {
                let read = ends.map(|end| end[i]);
                turns.extend(unit_roots(read).into_iter().flatten());
            }
            turns.compact_sort_by(f64::total_cmp);
            for step in turns.windows(2).flat_map(|w| {
                (0..=LEVELS).map(|i| (w[1] - w[0]).mul_add(f64::from(i) / f64::from(LEVELS), w[0]))
            }) {
                for p in at(&[*a, *b], height(step)) {
                    for q in at(&[*c, *d], height(step)) {
                        if dips(p, q) > lin {
                            return Err(folded());
                        }
                        let over = p.length() - q.length();
                        nearer |= over < -deep;
                        farther |= over > deep;
                    }
                }
            }
            // Two level runs, or one that ends at the other, only touch.
            let through = high - low > lin
                || (level != ((d.1 - c.1).abs() <= lin)
                    && low - a.1.min(b.1).min(c.1.min(d.1)) > lin
                    && a.1.max(b.1).max(c.1.max(d.1)) - high > lin);
            if nearer && farther && through {
                return Err(folded());
            }
        }
    }
    // `∮ ρ² dz` over straight stretches, on which `ρ²` is a quadratic.
    let mut turns = Vec::new();
    for sides in &loops {
        let (mut turn, mut size) = (0.0, 0.0_f64);
        for w in sides.iter().flat_map(|side| side.points.windows(2)) {
            let ((p, low), (q, high)) = (square(w[0]), square(w[1]));
            let mean = (p.dot(p) + p.dot(q) + q.dot(q)) / 3.0;
            turn += (high - low) * mean;
            size += (high.abs() + low.abs()) * mean;
        }
        if turn.abs() <= 64.0 * f64::EPSILON * size {
            return Err(refusal("a profile whose turn about the axis is unresolved"));
        }
        turns.push(turn > 0.0);
    }
    Ok(Some(OffCarrier {
        normal: own,
        through,
        turns,
    }))
}

/// The rounding of how far `points` lie along `normal` from `origin`: each
/// coordinate brings its own, by as much of it as the normal takes.
fn level_rounding(points: &[Point3], origin: Point3, normal: Vec3) -> f64 {
    let size = |p: &Point3| (0..3).map(|i| (normal.0[i] * p.0[i]).abs()).sum::<f64>();
    16.0 * f64::EPSILON * points.iter().map(size).fold(size(&origin), f64::max)
}

/// How far a Bézier piece reaches along `direction` from `origin`: no less
/// than any point of it, by its hull, which is cut where it reaches farthest
/// until a point of the piece is as far to `rounding`, or as often as allowed.
fn reach(
    piece: &NurbsCurve,
    origin: Point3,
    direction: Vec3,
    rounding: f64,
) -> Result<f64, OperationsError> {
    let far = |p: &Point3| (*p - origin).dot(direction);
    let hull = |c: &NurbsCurve| spread(c.control_points().iter().map(far)).1;
    let ends = |c: &NurbsCurve| {
        let points = c.control_points();
        far(&points[0]).max(far(&points[points.len() - 1]))
    };
    let mut seen = ends(piece);
    let mut open = vec![(hull(piece), piece.clone())];
    let bound = |open: &[(f64, NurbsCurve)]| spread(open.iter().map(|(far, _)| *far)).1;
    for _ in 0..STRAIGHT_CUTS {
        let farthest = bound(&open);
        if farthest <= seen + rounding {
            break;
        }
        let Some(k) = open.iter().position(|(far, _)| *far >= farthest) else {
            break;
        };
        for half in halves(&open.swap_remove(k).1)? {
            seen = seen.max(ends(&half));
            open.push((hull(&half), half));
        }
        open.retain(|(far, _)| *far > seen);
    }
    Ok(bound(&open).max(seen))
}

/// An order of points that no wire's start or direction decides.
fn before(p: &Point3, q: &Point3) -> std::cmp::Ordering {
    let by = |i: usize| p.0[i].total_cmp(&q.0[i]);
    by(0).then_with(|| by(1)).then_with(|| by(2))
}

/// The least and the greatest of `values`.
fn spread(values: impl Iterator<Item = f64>) -> (f64, f64) {
    values.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), d| {
        (a.min(d), b.max(d))
    })
}

/// Points all along a Bézier piece, its ends among them.
fn along(piece: &NurbsCurve) -> impl Iterator<Item = Point3> + '_ {
    const STEPS: u32 = 8;
    let (a, b) = piece.domain();
    (0..=STEPS).map(move |i| piece.evaluate((b - a).mul_add(f64::from(i) / f64::from(STEPS), a)))
}

/// The plane every edge of a boundary lies in to the tolerance, by its normal,
/// one way or the other, and a point of it; `None` where there is no such
/// plane, or no one.
///
/// It is square to the plane through the axis where one holds the boundary, so
/// that a corner's own error does not tilt it off the axis, or to that of the
/// corners, or where they give none that holds, of points along the edges too.
/// It lies half way between the farthest points on either side. Each edge is
/// held to it as it is swept, all along: neither its poles, nor its knots, nor
/// how it is stored, nor where the wires begin matter.
pub(super) fn boundary_plane(
    topo: &Topology,
    wires: &[WireId],
    origin: Point3,
    axis: Vec3,
) -> Result<Option<(Vec3, Point3)>, OperationsError> {
    let lin = Tolerance::new().linear;
    let outline = Outline::read(topo, wires, origin, axis)?;
    for (normal, holds_axis) in outline.normals(origin, axis) {
        let Some(normal) = normal else { continue };
        let middle = outline.middle(normal);
        let level = |p: &Point3| {
            (*p - middle).dot(normal).abs() <= lin
                && (!holds_axis || (*p - origin).dot(normal).abs() <= lin)
        };
        if outline.corners.iter().all(level) && lies(&outline.pieces, level)? {
            return Ok(Some((normal, middle)));
        }
    }
    Ok(None)
}

/// The normal of the plane through the widest of `points`; `None` for points
/// on a line.
fn plane_normal(points: &[Point3]) -> Option<Vec3> {
    let first = *points.first()?;
    let widest = |of: &dyn Fn(Point3) -> Vec3| {
        points
            .iter()
            .map(|&p| of(p))
            .fold(Vec3::new(0.0, 0.0, 0.0), |far, to| {
                if to.length() > far.length() { to } else { far }
            })
    };
    let along = widest(&|p| p - first).normalize().ok()?;
    widest(&|p| along.cross(p - first)).normalize().ok()
}

/// Refuses a planar boundary proven to cross itself where a side of it is no
/// line or circle, whose crossings with each other are found elsewhere.
///
/// Two Bézier pieces cross where the ends of each lie on opposite sides of
/// the strip along the other's chord that holds its poles, by more than the
/// tolerance: each then runs through the overlap of the two strips from side
/// to side, one along it and one across. Pieces are cut, into parts that
/// overlap, until that or a strip between them settles it. A contact, or a
/// crossing no deeper than the tolerance, proves nothing and is left to the
/// construction, and so is what the budget leaves open. An arc that ends
/// beside its vertex is read as `swept` gives it, joined to the vertex over
/// its last stretch: it crosses the side it meets there where it runs past
/// that side by more than the tolerance before it is joined.
pub(super) fn refuse_crossing_curves(
    topo: &Topology,
    wires: &[WireId],
    normal: Vec3,
    origin: Point3,
    axis: Vec3,
) -> Result<(), OperationsError> {
    let (u, v) = in_plane(normal.normalize()?)?;
    let mut about = None;
    let mut pieces = Vec::new();
    let mut curved = false;
    let mut side = 0;
    for &wire in wires {
        for use_ in topo.wire(wire)?.edges() {
            side += 1;
            let edge = topo.edge(use_.edge())?;
            let ends = [edge.start(), edge.end()].map(|v| topo.vertex(v).map(Vertex::point));
            let [start, end] = ends;
            let (start, end) = (start?, end?);
            let about = *about.get_or_insert(start);
            let laid = |p: &Point3| {
                let to = *p - about;
                Point3::new(to.dot(u), to.dot(v), 0.0)
            };
            let segment =
                matches!(edge.curve(), EdgeCurve::Line) || straight(topo, edge, origin, axis)?;
            curved |= !matches!(edge.curve(), EdgeCurve::Line | EdgeCurve::Circle(_));
            let run = if segment {
                let poles = vec![start, end];
                vec![NurbsCurve::new(
                    1,
                    vec![0.0, 0.0, 1.0, 1.0],
                    poles,
                    vec![1.0; 2],
                )?]
            } else {
                swept(topo, edge, origin, axis)?
            };
            // Across each joint too, as a crossing there is inside no piece.
            let joints: Vec<_> = run
                .windows(2)
                .map(|w| bridge(&w[0], &w[1]))
                .collect::<Result<_, _>>()?;
            for (run, start) in [(run, 0.0), (joints, 0.5)] {
                let mut from = start;
                for piece in run {
                    let curve = NurbsCurve::new(
                        piece.degree(),
                        piece.knots().to_vec(),
                        piece.control_points().iter().map(laid).collect(),
                        piece.weights().to_vec(),
                    )?;
                    let to = from + 1.0;
                    pieces.push(SidePiece {
                        side,
                        from,
                        to,
                        curve,
                    });
                    from = to;
                }
            }
        }
    }
    if !curved {
        return Ok(());
    }
    // A piece that runs one way along its chord does not cross itself. Any
    // other, and one that closes on itself, is cut until its parts do.
    let mut whole = Vec::with_capacity(pieces.len());
    let mut cuts = 0;
    let mut open = pieces;
    while let Some(piece) = open.pop() {
        if cuts == CROSSING_PAIRS || one_way(&piece.curve) {
            whole.push(piece);
        } else {
            cuts += 1;
            open.extend(piece.cut()?);
        }
    }
    let boxed = |s: &SidePiece| Aabb3::from_points(s.curve.control_points().iter().copied());
    let boxes: Vec<_> = whole.iter().map(boxed).enumerate().collect();
    let tree = Bvh::build(&boxes);
    let mut near = Vec::new();
    for (i, bounds) in &boxes {
        near.clear();
        tree.query_overlap_into(bounds, &mut near);
        for &j in near.iter().filter(|&&j| j < *i) {
            for [a, b] in whole[*i].against(&whole[j])? {
                if cross_over(&a, &b)? {
                    return Err(OperationsError::InvalidInput {
                        reason: "revolve profile contains crossing edges".into(),
                    });
                }
            }
        }
    }
    Ok(())
}

/// Whether each pole of a Bézier piece lies no less far along its chord than
/// the one before, as every point of it then does, or the piece is no longer
/// than the tolerance.
fn one_way(piece: &NurbsCurve) -> bool {
    let points = piece.control_points();
    let steps = || points.windows(2).map(|w| w[1] - w[0]);
    let chord = points[points.len() - 1] - points[0];
    steps().map(Vec3::length).sum::<f64>() <= Tolerance::new().linear
        || (chord.length() > 0.0 && steps().all(|step| step.dot(chord) >= 0.0))
}

/// Whether two Bézier pieces in the plane `z = 0` are proven to cross.
fn cross_over(a: &NurbsCurve, b: &NurbsCurve) -> Result<bool, OperationsError> {
    let lin = Tolerance::new().linear;
    // The poles of one across the other's strip: whether they all lie past one
    // side of it, and whether its ends lie past either.
    let across = |strip: &NurbsCurve, other: &NurbsCurve| -> Option<(bool, bool)> {
        let points = strip.control_points();
        let along = (points[points.len() - 1] - points[0]).normalize().ok()?;
        let high = |p: &Point3| cross(along, *p - points[0]);
        let (low, top) = points
            .iter()
            .map(high)
            .fold((0.0_f64, 0.0_f64), |(a, b), h| (a.min(h), b.max(h)));
        let others = other.control_points();
        let past = others.iter().all(|p| high(p) > top) || others.iter().all(|p| high(p) < low);
        let [from, to] = [high(&others[0]), high(&others[others.len() - 1])];
        let (least, most) = (from.min(to), from.max(to));
        Some((past, least < low - lin && most > top + lin))
    };
    // The largest first: a crossing shows long before a contact is cut away.
    let mut open = VecDeque::from([(a.clone(), b.clone())]);
    let mut work = 0;
    while let Some((a, b)) = open.pop_front() {
        work += 1;
        let boxes = [&a, &b].map(|c| Aabb3::from_points(c.control_points().iter().copied()));
        if !boxes[0].intersects(boxes[1]) {
            continue;
        }
        let (over, under) = (across(&a, &b), across(&b, &a));
        if [over, under].iter().flatten().any(|read| read.0) {
            continue;
        }
        if let (Some((_, true)), Some((_, true))) = (over, under) {
            return Ok(true);
        }
        let (long, short) = (polygon_length(&a), polygon_length(&b));
        if work > CROSSING_PAIRS || long.max(short) <= lin {
            continue;
        }
        if long >= short {
            open.extend(overlapping(&a)?.map(|part| (part, b.clone())));
        } else {
            open.extend(overlapping(&b)?.map(|part| (a.clone(), part)));
        }
    }
    Ok(false)
}

/// Which side of the line its points turn square to the plane at, seen along
/// the plane, a planar profile lies on: the sign of `(axis × (p − origin)) ·
/// normal` over it.
///
/// That line is the axis itself where the plane holds it. A profile on both
/// sides of it sweeps through itself, once each way: where the plane misses
/// the axis, two points of it, one either side, turn on one circle. On one
/// side no two do, as a circle about the axis meets the plane twice at most,
/// evenly about that line.
///
/// Proven on the ends of lines and the hulls of curves; a profile proven on
/// neither side is refused.
pub(super) fn side(
    topo: &Topology,
    wires: &[WireId],
    normal: Vec3,
    origin: Point3,
    axis: Vec3,
) -> Result<bool, OperationsError> {
    let lin = Tolerance::new().linear;
    let square = || refusal("the profile's plane is square to the axis");
    let across = normal.cross(axis);
    let sine = across.length();
    let across = across.normalize().map_err(|_| square())?;
    let mut ends = Vec::new();
    let mut curves = Vec::new();
    for &wire in wires {
        for use_ in topo.wire(wire)?.edges() {
            let edge = topo.edge(use_.edge())?;
            ends.push(topo.vertex(edge.start())?.point());
            ends.push(topo.vertex(edge.end())?.point());
            if !matches!(edge.curve(), EdgeCurve::Line) {
                for piece in swept(topo, edge, origin, axis)? {
                    ends.push(piece.evaluate(0.5));
                    curves.push(piece);
                }
            }
        }
    }
    let past = |p: &Point3| across.dot(*p - origin);
    let farthest = ends
        .iter()
        .map(past)
        .fold(0.0, |far: f64, d| if d.abs() > far.abs() { d } else { far });
    // A plane square to the axis sweeps itself: how far the profile rises
    // along the axis tells, not the angle.
    let rises = ends.iter().map(|&p| (p - ends[0]).dot(axis));
    let (least, most) = rises.fold((0.0_f64, 0.0_f64), |(a, b), z| (a.min(z), b.max(z)));
    if most - least <= lin {
        return Err(square());
    }
    // Near square the line is only as sure as the normal's rounding leaves it.
    let reach = ends
        .iter()
        .map(|&p| (p - origin).length())
        .fold(0.0, f64::max);
    let unsure = 4.0 * f64::EPSILON * reach * (1.0 / sine - 1.0).max(0.0);
    let on_side = |p: &Point3| past(p) * farthest.signum() > unsure - lin;
    let both = || refusal("a profile not proven on one side of the axis sweeps through itself");
    if !ends.iter().all(on_side) {
        return Err(both());
    }
    let mut open: Vec<_> = curves.into_iter().map(|c| (c, 0)).collect();
    while let Some((piece, depth)) = open.pop() {
        let points = piece.control_points();
        if points.iter().all(on_side) {
            continue;
        }
        let ends_on = points.first().is_some_and(on_side) && points.last().is_some_and(on_side);
        if depth == CLEARANCE_DEPTH || !ends_on {
            return Err(both());
        }
        open.extend(halves(&piece)?.map(|half| (half, depth + 1)));
    }
    Ok(farthest > 0.0)
}

/// Whether the curve stays off the axis but for the ends on it, proven on the
/// poles of its rational Bézier pieces: all on one side of a plane through the
/// axis. Weights are positive, so each piece lies in the hull of its poles.
fn clear_of_axis(
    curve: &NurbsCurve,
    poles: (bool, bool),
    origin: Point3,
    axis: Vec3,
) -> Result<bool, OperationsError> {
    let lin = Tolerance::new().linear;
    let radial = |p: Point3| {
        let v = p - origin;
        v - axis * v.dot(axis)
    };
    let (low, high) = curve.domain();
    let Ok(side) = radial(curve.evaluate(f64::midpoint(low, high))).normalize() else {
        return Ok(false);
    };
    let segments = beziers(curve)?;
    let last = segments.len();
    let mut open: Vec<(NurbsCurve, (bool, bool), u32)> = segments
        .into_iter()
        .enumerate()
        .map(|(i, s)| (s, (i == 0 && poles.0, i + 1 == last && poles.1), 0))
        .collect();
    while let Some((piece, poles, depth)) = open.pop() {
        let points = piece.control_points();
        let n = points.len();
        let clear = |i: usize| {
            (i == 0 && poles.0) || (i + 1 == n && poles.1) || radial(points[i]).dot(side) > lin
        };
        if (0..n).all(clear) && n > usize::from(poles.0) + usize::from(poles.1) {
            continue;
        }
        // An end off the axis is on the curve: no cut brings it clear.
        if depth == CLEARANCE_DEPTH || !clear(0) || !clear(n - 1) {
            return Ok(false);
        }
        let [first, second] = halves(&piece)?;
        open.push((first, (poles.0, false), depth + 1));
        open.push((second, (false, poles.1), depth + 1));
    }
    Ok(true)
}

/// The curve with the ends named moved onto their vertices.
fn held(
    curve: &NurbsCurve,
    ends: (bool, bool),
    start: Point3,
    end: Point3,
) -> Result<NurbsCurve, OperationsError> {
    let mut points = curve.control_points().to_vec();
    if let (true, Some(first)) = (ends.0, points.first_mut()) {
        *first = start;
    }
    if let (true, Some(last)) = (ends.1, points.last_mut()) {
        *last = end;
    }
    Ok(NurbsCurve::new(
        curve.degree(),
        curve.knots().to_vec(),
        points,
        curve.weights().to_vec(),
    )?)
}

/// An arc of at most a quarter turn with the ends `at` names, which are on the
/// axis, moved onto their vertices.
///
/// Only the last stretch before such an end moves, a few times as long as the
/// end is far from its vertex, and leaves the arc along its tangent; the rest
/// is the arc itself. The stretch is longer where only so it stays clear of
/// the axis, up to the whole arc. An end within the tolerance of its vertex
/// moves the whole arc, by no more than that: the arc then stays one Bézier
/// piece, whose surface is measured in closed form.
fn closed(
    form: &NurbsCurve,
    at: (bool, bool),
    ends: [Point3; 2],
    origin: Point3,
    axis: Vec3,
) -> Result<NurbsCurve, OperationsError> {
    let whole = held(form, at, ends[0], ends[1])?;
    let points = form.control_points();
    let last = points.len() - 1;
    let (a, b) = form.domain();
    // Of the arc, for each end that moves.
    let share = |named: bool, i: usize, next: usize, vertex: Point3| {
        let gap = (points[i] - vertex).length();
        (named && gap > Tolerance::new().linear)
            .then(|| 4.0 * gap / (points[i] - points[next]).length())
    };
    let shares = [
        share(at.0, 0, 1, ends[0]),
        share(at.1, last, last - 1, ends[1]),
    ];
    if shares == [None, None] {
        return Ok(whole);
    }
    for longer in [1.0, 8.0, 64.0, 512.0] {
        let shares = shares.map(|share| share.map(|share| share * longer));
        if shares.iter().flatten().any(|&share| share > 0.25) {
            break;
        }
        let mut arc = form.clone();
        for (share, from, to) in [(shares[0], a, b), (shares[1], b, a)] {
            if let Some(share) = share {
                arc = curve_knot_insert(&arc, share.mul_add(to - from, from), form.degree())?;
            }
        }
        let arc = held(&arc, at, ends[0], ends[1])?;
        if clear_of_axis(&arc, at, origin, axis)? {
            return Ok(arc);
        }
    }
    Ok(whole)
}

/// What a side of the profile sweeps, seen in the profile's plane: the band
/// through the ends of a line, the torus or sphere of an arc, or a patch.
pub(super) enum Side<'a> {
    Line,
    Arc(remus_math::curves::Circle3D, [Point3; 2]),
    Patch(&'a Piece),
}

impl<'a> Side<'a> {
    pub(super) fn read(
        topo: &Topology,
        use_: OrientedEdge,
        piece: Option<&'a Piece>,
    ) -> Result<Self, OperationsError> {
        if let Some(piece) = piece {
            return Ok(Self::Patch(piece));
        }
        let edge = topo.edge(use_.edge())?;
        let EdgeCurve::Circle(circle) = edge.curve() else {
            return Ok(Self::Line);
        };
        let (a, b) = crate::authoritative_edge_domain(edge, "revolve meridian")?;
        let mut ends = [a, b].map(|t| circle.evaluate(t));
        if !use_.is_forward() {
            ends.reverse();
        }
        Ok(Self::Arc(circle.clone(), ends))
    }

    /// Where the side itself ends, in the wire's order, which may be beside
    /// its corners; a line's band ends at them.
    pub(super) fn ends(&self) -> Option<[Point3; 2]> {
        match self {
            Self::Line => None,
            Self::Arc(_, ends) => Some(*ends),
            Self::Patch(piece) => Some(piece.ends()),
        }
    }

    /// How far `at`, beside the `corner` the side starts or ends at, is from
    /// what the side sweeps, or a little more.
    pub(super) fn distance(&self, at: Point3, corner: Point3) -> f64 {
        match self {
            Self::Line => (at - corner).length(),
            Self::Arc(circle, _) => {
                let to = at - circle.center();
                let high = to.dot(circle.normal());
                ((to - circle.normal() * high).length() - circle.radius()).hypot(high)
            }
            Self::Patch(piece) => piece.distance(at),
        }
    }
}

impl Piece {
    /// The distance from `at`, beside an end of the piece, to the nearest
    /// point of it found.
    fn distance(&self, at: Point3) -> f64 {
        const HALVINGS: i32 = 40;
        let (a, b) = self.curve.domain();
        let off = |t: f64| (self.curve.evaluate(t) - at).length();
        // Closer and closer to both ends, in order.
        let near = |i: i32| 0.5_f64.powi(HALVINGS - i);
        let shares = (0..HALVINGS).map(near);
        let mut steps = vec![a];
        steps.extend(shares.clone().map(|share| share.mul_add(b - a, a)));
        steps.extend(shares.rev().skip(1).map(|share| share.mul_add(a - b, b)));
        steps.push(b);
        let nearest = (0..steps.len()).min_by(|&i, &j| off(steps[i]).total_cmp(&off(steps[j])));
        let nearest = nearest.unwrap_or(0);
        let mut low = steps[nearest.saturating_sub(1)];
        let mut high = steps[(nearest + 1).min(steps.len() - 1)];
        let mut least = off(steps[nearest]);
        for _ in 0..100 {
            let third = (high - low) / 3.0;
            let (p, q) = (low + third, high - third);
            let (far, near) = (off(p), off(q));
            least = least.min(far).min(near);
            if far <= near {
                high = q;
            } else {
                low = p;
            }
        }
        least
    }

    pub(super) fn poles(&self) -> [bool; 2] {
        [self.poles.0, self.poles.1]
    }

    /// The ends of the piece itself, which may be beside its vertices.
    pub(super) fn ends(&self) -> [Point3; 2] {
        let points = self.curve.control_points();
        [points[0], points[points.len() - 1]]
    }

    /// The poles turned by `turn`, an end on the axis staying where it is.
    fn turned(&self, turn: impl Fn(Point3) -> Point3) -> Vec<Point3> {
        let points = self.curve.control_points();
        let last = points.len() - 1;
        let fixed = |i: usize| (i == 0 && self.poles.0) || (i == last && self.poles.1);
        points
            .iter()
            .enumerate()
            .map(|(i, &p)| if fixed(i) { p } else { turn(p) })
            .collect()
    }

    /// The piece's edge turned by `angle`, stored the way `use_` stores it,
    /// between its turned vertices in the wire's order.
    pub(super) fn turned_edge(
        &self,
        topo: &mut Topology,
        use_: OrientedEdge,
        (start, end): (VertexId, VertexId),
        (origin, axis): (Point3, Vec3),
        angle: f64,
    ) -> Result<EdgeId, OperationsError> {
        let source = topo.edge(use_.edge())?;
        let (tolerance, trim) = (source.tolerance(), source.trim());
        let curve = if let EdgeCurve::Circle(c) = source.curve() {
            EdgeCurve::Circle(remus_math::curves::Circle3D::with_axes(
                rotate_point(c.center(), origin, axis, angle),
                rotate_vec(c.normal(), axis, angle),
                c.radius(),
                rotate_vec(c.u_axis(), axis, angle),
                rotate_vec(c.v_axis(), axis, angle),
            )?)
        } else {
            let turned = NurbsCurve::new(
                self.curve.degree(),
                self.curve.knots().to_vec(),
                self.turned(|p| rotate_point(p, origin, axis, angle)),
                self.curve.weights().to_vec(),
            )?;
            EdgeCurve::NurbsCurve(if use_.is_forward() {
                turned
            } else {
                turned.reversed()
            })
        };
        let (start, end) = if use_.is_forward() {
            (start, end)
        } else {
            (end, start)
        };
        let mut turned = Edge::with_tolerance(start, end, curve, tolerance);
        turned.set_trim(trim);
        Ok(topo.add_edge(turned))
    }

    /// The patch swept from `angle` through `step`, at most a quarter turn,
    /// and whether its normal opposes the profile's direction crossed with
    /// the sweep's.
    ///
    /// Its first parameter turns and its second runs along the meridian,
    /// towards the axis where the piece ends there.
    pub(super) fn patch(
        &self,
        (origin, axis): (Point3, Vec3),
        angle: f64,
        step: f64,
    ) -> Result<(FaceSurface, bool), OperationsError> {
        let half = step / 2.0;
        let between = half.cos();
        let from = self.turned(|p| rotate_point(p, origin, axis, angle));
        let middle = self.turned(|p| {
            let p = rotate_point(p, origin, axis, angle);
            arc_mid_control_point(p, origin, axis, half, between)
        });
        let to = self.turned(|p| rotate_point(p, origin, axis, angle + step));
        let mut rows = [from, middle, to];
        let along = self.poles.1;
        let curve = if along {
            self.curve.clone()
        } else {
            for row in &mut rows {
                row.reverse();
            }
            self.curve.reversed()
        };
        let weights = curve.weights().to_vec();
        let surface = NurbsSurface::new(
            2,
            curve.degree(),
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            curve.knots().to_vec(),
            rows.to_vec(),
            vec![
                weights.clone(),
                weights.iter().map(|w| w * between).collect(),
                weights,
            ],
        )?;
        Ok((FaceSurface::Nurbs(surface), along))
    }
}

/// Whether an arc about a centre `offset` from the axis, in a plane holding
/// it, stays on the centre's side of the axis: its torus is then a spindle
/// with the band clear of the points where it meets itself.
pub(super) fn on_centre_side(
    circle: &remus_math::curves::Circle3D,
    (a, b): (f64, f64),
    offset: Vec3,
) -> bool {
    let lin = Tolerance::new().linear;
    let Ok(side) = offset.normalize() else {
        return false;
    };
    let (u, v) = (circle.u_axis().dot(side), circle.v_axis().dot(side));
    let reach = |t: f64| (u * t.cos() + v * t.sin()).mul_add(circle.radius(), offset.length());
    // Farthest towards, and past, the axis.
    let farthest = v.atan2(u) + PI;
    let past = (farthest - a.min(b)).rem_euclid(2.0 * PI);
    reach(a) > lin && reach(b) > lin && past > (b - a).abs()
}

#[cfg(test)]
mod area_tests;
