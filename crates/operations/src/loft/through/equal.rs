//! Stacks whose sections are all one profile: their loft is its prism.
//!
//! A section is the region its loops bound, so two sections are one profile
//! when each loop of the one traces the same curve as a loop of the other,
//! wherever it starts, whichever way it runs, however it is cut and whatever
//! order the holes are listed in.
//!
//! Every edge is read as Bézier pieces of the span it traces. Two loops are
//! walked side by side from a common point, and the longer piece is split
//! where the shorter one ends. Each pair of pieces is then compared on its
//! control nets, which bounds the distance between the two curves over their
//! whole length. Finding the common points is a search, but what it finds is
//! only used once the nets agree, so a miss declines and never misleads.
//!
//! The sections are not compared with each other but with the loops the prism
//! will be raised from, where arcs of one circle have become that circle. So
//! no rim of the prism is farther than the tolerance from its section.

use std::collections::VecDeque;
use std::f64::consts::{FRAC_PI_2, TAU};

use remus_math::curves::Circle3D;
use remus_math::det_hash::DetHashMap;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::vec::{Point3, Vec3};
use remus_topology::vertex::Vertex;
use remus_topology::wire::WireId;

use super::{
    Edge, EdgeCurve, Face, FaceId, FaceSurface, OrientedEdge, SolidId, Tolerance, Topology, Wire,
    add_certified_full_turn_ring, dot_normal_point, invalid, profile_source_domain, read_circle,
};
use crate::OperationsError;

/// Splits spent on matching one pair of loops, beyond the pieces they have.
const MAX_SPLITS: usize = 4096;

/// A rational Bézier piece: weighted points off the stack's anchor, weights.
#[derive(Clone)]
struct Piece(Vec<(Vec3, f64)>);

/// The loops of one section, the outer one first, moved down to the first.
struct Outline(Vec<VecDeque<Piece>>);

fn mix(a: (Vec3, f64), b: (Vec3, f64), t: f64) -> (Vec3, f64) {
    (a.0 * (1.0 - t) + b.0 * t, a.1 * (1.0 - t) + b.1 * t)
}

/// False for a bound that is not a number.
fn within(gap: f64, tol: f64) -> bool {
    gap <= tol
}

fn place((p, w): (Vec3, f64)) -> Vec3 {
    p * w.recip()
}

impl Piece {
    fn start(&self) -> Vec3 {
        place(self.0[0])
    }

    fn end(&self) -> Vec3 {
        place(self.0[self.0.len() - 1])
    }

    fn reversed(mut self) -> Self {
        self.0.reverse();
        self
    }

    fn split(&self, t: f64) -> [Self; 2] {
        let mut net = self.0.clone();
        let mut left = vec![net[0]];
        let mut right = vec![net[net.len() - 1]];
        while net.len() > 1 {
            net = net.windows(2).map(|w| mix(w[0], w[1], t)).collect();
            left.push(net[0]);
            right.push(net[net.len() - 1]);
        }
        right.reverse();
        [Self(left), Self(right)]
    }

    #[allow(clippy::cast_precision_loss)]
    fn elevated(&self, degree: usize) -> Self {
        let mut net = self.0.clone();
        while net.len() <= degree {
            let n = net.len() as f64;
            let mut next = vec![net[0]];
            for (i, pair) in net.windows(2).enumerate() {
                next.push(mix(pair[1], pair[0], (i + 1) as f64 / n));
            }
            next.push(net[net.len() - 1]);
            net = next;
        }
        Self(net)
    }

    /// The same curve at the speed that gives both ends the weight one.
    #[allow(clippy::cast_precision_loss)]
    fn standard(&self) -> Vec<(Vec3, f64)> {
        let last = self.0.len() - 1;
        let first = self.0[0].1;
        let speed = (first / self.0[last].1).powf((last as f64).recip());
        let mut scale = first.recip();
        self.0
            .iter()
            .map(|&(p, w)| {
                let point = (place((p, w)), w * scale);
                scale *= speed;
                point
            })
            .collect()
    }

    /// A bound for the distance between two pieces at equal parameters of
    /// their standard forms.
    fn apart(&self, other: &Self) -> f64 {
        let degree = self.0.len().max(other.0.len()) - 1;
        let [a, b] = [self, other].map(|p| p.elevated(degree).standard());
        let origin = b[0].0;
        let (mut points, mut weights, mut reach) = (0.0_f64, 0.0_f64, 0.0_f64);
        for (&(p, w), &(q, v)) in a.iter().zip(&b) {
            points = points.max((p - q).length());
            weights = weights.max((v / w - 1.0).abs());
            reach = reach.max((q - origin).length());
        }
        // A weight off by the share `e` moves the shares of the points by
        // no more than `2e / (1 - e)` together.
        if weights < 0.5 {
            points + reach * 2.0 * weights / (1.0 - weights)
        } else {
            f64::INFINITY
        }
    }

    /// The parameter where the piece comes nearest to a point, if that is
    /// within `reach`.
    #[allow(clippy::cast_precision_loss)]
    fn find(&self, point: Vec3, reach: f64) -> Option<(f64, f64)> {
        const LEVELS: i32 = 12;
        // Halve the piece, keeping the halves whose hulls come near enough.
        let mut near = vec![(self.clone(), 0.0)];
        let mut width = 1.0_f64;
        for _ in 0..LEVELS {
            let half = 0.5 * width;
            let mut next = Vec::new();
            for (piece, from) in &near {
                let [left, right] = piece.split(0.5);
                next.extend([(left, *from), (right, from + half)]);
            }
            next.retain(|(piece, _)| piece.box_gap(point) <= reach);
            // A piece a few reaches long is near all over. The parts it has
            // been cut in are short enough to start from.
            if next.len() > 64 {
                break;
            }
            (near, width) = (next, half);
        }
        let mut best: Option<(f64, f64)> = None;
        for (_, from) in near {
            let mut t = from + 0.5 * width;
            for _ in 0..12 {
                let (p, d) = self.at(t);
                let step = (p - point).dot(d) / d.length_squared();
                if !step.is_finite() {
                    break;
                }
                t = (t - step).clamp(0.0, 1.0);
            }
            let gap = (self.at(t).0 - point).length();
            if gap <= reach && best.is_none_or(|(_, least)| gap < least) {
                best = Some((t, gap));
            }
        }
        best
    }

    /// Distance from a point to the box round the piece's hull.
    fn box_gap(&self, point: Vec3) -> f64 {
        let mut low = [f64::INFINITY; 3];
        let mut high = [f64::NEG_INFINITY; 3];
        for &pole in &self.0 {
            let p = place(pole);
            for (k, x) in [p.x(), p.y(), p.z()].into_iter().enumerate() {
                low[k] = low[k].min(x);
                high[k] = high[k].max(x);
            }
        }
        [point.x(), point.y(), point.z()]
            .into_iter()
            .enumerate()
            .fold(0.0, |gap: f64, (k, x)| gap.max(low[k] - x).max(x - high[k]))
    }

    /// The point and derivative at a parameter.
    #[allow(clippy::cast_precision_loss)]
    fn at(&self, t: f64) -> (Vec3, Vec3) {
        let mut net = self.0.clone();
        while net.len() > 2 {
            net = net.windows(2).map(|w| mix(w[0], w[1], t)).collect();
        }
        let (a, b) = (net[0], net[net.len() - 1]);
        let (p, w) = mix(a, b, t);
        let point = p * w.recip();
        let slope = ((b.0 - a.0) - point * (b.1 - a.1)) * ((self.0.len() - 1) as f64 / w);
        (point, slope)
    }
}

/// The Bézier pieces of the span an edge traces, in its own direction.
///
/// `None` for a span that cannot be read: a carrier with weights out of
/// range or a hyperbola arc too long for its weights.
#[allow(clippy::cast_precision_loss, clippy::cast_possible_truncation)]
#[allow(clippy::cast_sign_loss, clippy::many_single_char_names)]
fn pieces(
    curve: &EdgeCurve,
    (from, to): (f64, f64),
    [start, end]: [Point3; 2],
    anchor: Point3,
) -> Option<Vec<Piece>> {
    let conic = |ends: [Point3; 2], tip: Point3, weight: f64| {
        Piece(vec![
            (ends[0] - anchor, 1.0),
            ((tip - anchor) * weight, weight),
            (ends[1] - anchor, 1.0),
        ])
    };
    let turns = |tip: &dyn Fn(f64, f64) -> Point3| {
        let sweep = to - from;
        let count = (sweep.abs() / FRAC_PI_2).ceil().max(1.0);
        if !count.is_finite() || count > 5.0 {
            return None;
        }
        let half = 0.5 * sweep / count;
        let cuts = (0..count as usize).map(|i| {
            let t = [i, i + 1].map(|i| from + sweep * (i as f64 / count));
            let ends = t.map(|t| curve.evaluate_with_endpoints(t, start, end));
            conic(ends, tip(0.5 * (t[0] + t[1]), half.cos()), half.cos())
        });
        Some(cuts.collect())
    };
    let ends = [from, to].map(|t| curve.evaluate_with_endpoints(t, start, end));
    match curve {
        EdgeCurve::Line => Some(vec![Piece(vec![
            (start - anchor, 1.0),
            (end - anchor, 1.0),
        ])]),
        EdgeCurve::Circle(c) => turns(&|t, cos| {
            let r = c.radius() / cos;
            c.center() + c.u_axis() * (r * t.cos()) + c.v_axis() * (r * t.sin())
        }),
        EdgeCurve::Ellipse(e) => turns(&|t, cos| {
            let (a, b) = (e.semi_major() / cos, e.semi_minor() / cos);
            e.center() + e.u_axis() * (a * t.cos()) + e.v_axis() * (b * t.sin())
        }),
        EdgeCurve::Hyperbola(h) => {
            let (t, weight) = (0.5 * (from + to), (0.5 * (to - from)).cosh());
            if !weight.is_finite() || weight > 1e6 {
                return None;
            }
            let (a, b) = (h.semi_major() / weight, h.semi_minor() / weight);
            let tip = h.center() + h.u_axis() * (a * t.cosh()) + h.v_axis() * (b * t.sinh());
            Some(vec![conic(ends, tip, weight)])
        }
        EdgeCurve::Parabola(p) => {
            let tip = ends[0] + p.tangent(from) * (0.5 * (to - from));
            Some(vec![conic(ends, tip, 1.0)])
        }
        EdgeCurve::NurbsCurve(nurbs) => {
            let mut spans = spans(nurbs, (from.min(to), from.max(to)), anchor)?;
            if from > to {
                spans.reverse();
                spans = spans.into_iter().map(Piece::reversed).collect();
            }
            Some(spans)
        }
    }
}

/// The Bézier pieces of a spline between two parameters, one for each knot
/// span whatever the multiplicity of the knots round it.
fn spans(curve: &NurbsCurve, (lo, hi): (f64, f64), anchor: Point3) -> Option<Vec<Piece>> {
    let (degree, knots) = (curve.degree(), curve.knots());
    let heaviest = curve.weights().iter().copied().fold(0.0, f64::max);
    let net: Vec<(Vec3, f64)> = curve
        .control_points()
        .iter()
        .zip(curve.weights())
        .map(|(&p, &w)| ((p - anchor) * (w / heaviest), w / heaviest))
        .collect();
    if degree == 0 || net.iter().any(|&(_, w)| w.is_nan() || w < 1e-12) {
        return None;
    }
    let mut out = Vec::new();
    for i in degree..net.len() {
        let (from, to) = (lo.max(knots[i]), hi.min(knots[i + 1]));
        if knots[i] >= knots[i + 1] || from >= to {
            continue;
        }
        let piece = (0..=degree).map(|ends| {
            let mut d = net[i - degree..=i].to_vec();
            for r in 1..=degree {
                let at = if r <= ends { to } else { from };
                for j in (r..=degree).rev() {
                    let (left, right) = (knots[i - degree + j], knots[i + 1 + j - r]);
                    d[j] = mix(d[j - 1], d[j], (at - left) / (right - left));
                }
            }
            d[degree]
        });
        out.push(Piece(piece.collect()));
    }
    (!out.is_empty()).then_some(out)
}

/// A loop as pieces that meet end to start, moved by `shift`.
fn read_loop(
    topo: &Topology,
    wire: WireId,
    anchor: Point3,
    shift: Vec3,
    tol: f64,
) -> Result<Option<VecDeque<Piece>>, OperationsError> {
    let mut out: VecDeque<Piece> = VecDeque::new();
    let wire = topo.wire(wire)?;
    remus_topology::validation::validate_wire_closed(wire, topo)?;
    for oe in wire.edges() {
        let edge = topo.edge(oe.edge())?;
        let ends = [topo.vertex(edge.start())?, topo.vertex(edge.end())?];
        let mut stated = ends
            .map(Vertex::tolerance)
            .into_iter()
            .chain(edge.tolerance());
        if stated.any(|t| !t.is_finite() || t < 0.0) {
            return Ok(None);
        }
        let [start, end] = ends.map(Vertex::point);
        let whole = matches!(edge.curve(), EdgeCurve::Circle(_))
            && edge.is_closed()
            && edge.trim().is_none();
        let domain = match edge.curve() {
            // A raw closed circle's vertex can be anywhere on its carrier.
            EdgeCurve::Circle(c) if whole => {
                let t = c.project(start);
                (t, t + TAU)
            }
            EdgeCurve::Line => (0.0, 1.0),
            EdgeCurve::Circle(_)
            | EdgeCurve::NurbsCurve(_)
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => profile_source_domain(edge, start, end)?,
        };
        let Some(mut read) = pieces(edge.curve(), domain, [start, end], anchor) else {
            return Ok(None);
        };
        // The edge must run between its own vertices.
        let gap = |p: Vec3, v: Point3| (p - (v - anchor)).length();
        let (first, last) = (read[0].start(), read[read.len() - 1].end());
        if !within(gap(first, start), tol) || !within(gap(last, end), tol) {
            return Ok(None);
        }
        if !oe.is_forward() {
            read.reverse();
            read = read.into_iter().map(Piece::reversed).collect();
        }
        for mut piece in read {
            for (p, w) in &mut piece.0 {
                *p += shift * *w;
            }
            if out
                .back()
                .is_some_and(|last| !within((last.end() - piece.start()).length(), tol))
            {
                return Ok(None);
            }
            out.push_back(piece);
        }
    }
    let closed = match (out.front(), out.back()) {
        (Some(first), Some(last)) => (last.end() - first.start()).length() <= tol,
        _ => false,
    };
    Ok(closed.then_some(out))
}

/// Whether two loops trace one curve within `tol`, in the same direction.
fn traces(a: &VecDeque<Piece>, mut b: VecDeque<Piece>, tol: f64) -> bool {
    // Start `b` where `a` starts.
    let Some(start) = a.front().map(Piece::start) else {
        return false;
    };
    let nearest = b
        .iter()
        .enumerate()
        .filter_map(|(i, piece)| piece.find(start, tol).map(|(t, gap)| (i, t, gap)))
        .min_by(|x, y| x.2.total_cmp(&y.2));
    let Some((index, t, _)) = nearest else {
        return false;
    };
    b.rotate_left(index);
    let Some(cut) = b.pop_front() else {
        return false;
    };
    // From a corner that is as good as there, or else from the very place.
    let mut corner = b.clone();
    if (cut.start() - start).length() <= tol {
        corner.push_front(cut.clone());
    } else if (cut.end() - start).length() <= tol {
        corner.push_back(cut.clone());
    }
    if corner.len() > b.len() && side_by_side(a.clone(), corner, tol) {
        return true;
    }
    let [left, right] = cut.split(t);
    b.push_front(right);
    b.push_back(left);
    side_by_side(a.clone(), b, tol)
}

/// Whether two loops keep within `tol` of each other from start to end.
fn side_by_side(mut a: VecDeque<Piece>, mut b: VecDeque<Piece>, tol: f64) -> bool {
    let mut splits = 0;
    loop {
        let (p, q) = match (a.pop_front(), b.pop_front()) {
            (Some(p), Some(q)) => (p, q),
            (None, None) => return true,
            // One loop goes on where the other has closed.
            (Some(_), None) | (None, Some(_)) => return false,
        };
        let level = (p.end() - q.end()).length() <= tol;
        if level && a.is_empty() == b.is_empty() && within(p.apart(&q), tol) {
            continue;
        }
        splits += 1;
        if splits > MAX_SPLITS {
            return false;
        }
        // Pieces that end as good as together may still not be one stretch of
        // the curve. The one that goes on past the other's end meets it best.
        let on = [q.find(p.end(), tol), p.find(q.end(), tol)];
        let (short, cut) = match on {
            [Some((t, gap)), other] if !level || other.is_none_or(|(_, o)| gap <= o) => {
                let [short, rest] = q.split(t);
                b.push_front(rest);
                (p, short)
            }
            [_, Some((t, _))] => {
                let [short, rest] = p.split(t);
                a.push_front(rest);
                (q, short)
            }
            [_, None] => return false,
        };
        if !within(short.apart(&cut), tol) {
            return false;
        }
    }
}

fn same_loop(a: &VecDeque<Piece>, b: &VecDeque<Piece>, tol: f64) -> bool {
    traces(a, b.clone(), tol) || {
        let back = b.iter().rev().cloned().map(Piece::reversed).collect();
        traces(a, back, tol)
    }
}

fn same_region(a: &Outline, b: &Outline, tol: f64) -> bool {
    if a.0.len() != b.0.len() || !same_loop(&a.0[0], &b.0[0], tol) {
        return false;
    }
    let mut left: Vec<usize> = (1..b.0.len()).collect();
    a.0[1..].iter().all(|hole| {
        let found = left.iter().position(|&i| same_loop(hole, &b.0[i], tol));
        found.map(|i| left.swap_remove(i)).is_some()
    })
}

/// The first section's loops as the prism takes them, and how far it rises.
pub(super) struct Prism {
    /// For each loop, the outer one first, the circle it becomes, if it is one.
    circles: Vec<Option<Circle3D>>,
    height: f64,
}

/// Whether a loop is within `tol` of a plane through the anchor's point `on`:
/// its poles are, or those of its pieces cut in up to eight are.
fn flat(outline: &VecDeque<Piece>, normal: Vec3, on: Vec3, tol: f64) -> bool {
    fn held(piece: &Piece, near: &dyn Fn(Vec3) -> bool, cuts: u8) -> bool {
        piece.0.iter().all(|&pole| near(place(pole)))
            || (cuts > 0
                && near(piece.start())
                && near(piece.end())
                && piece
                    .split(0.5)
                    .iter()
                    .all(|half| held(half, near, cuts - 1)))
    }
    let near = |p: Vec3| within((p - on).dot(normal).abs(), tol);
    outline.iter().all(|piece| held(piece, &near, 3))
}

/// The prism every section is a section of, each within the tolerance.
pub(super) fn prism(
    topo: &Topology,
    profiles: &[FaceId],
    axis: Vec3,
) -> Result<Option<Prism>, OperationsError> {
    let linear = Tolerance::new().linear;
    let mut anchor = None;
    let mut circles = Vec::new();
    let mut first: Option<Outline> = None;
    let mut last = 0.0;
    for &id in profiles {
        remus_topology::validation::validate_face_loops(topo, id)?;
        let face = topo.face(id)?;
        let FaceSurface::Plane { normal, d } = face.surface() else {
            return Err(invalid("sections must be planar"));
        };
        let unit = normal.normalize()?;
        if !within(unit.cross(axis).length(), Tolerance::new().angular) {
            return Err(invalid("section planes must be parallel"));
        }
        let wires: Vec<WireId> = std::iter::once(face.outer_wire())
            .chain(face.inner_wires().iter().copied())
            .collect();
        let mut far = 0.0_f64;
        for &wire in &wires {
            for oe in topo.wire(wire)?.edges() {
                let p = topo.vertex(topo.edge(oe.edge())?.start())?.point();
                far = far.max((p - Point3::new(0.0, 0.0, 0.0)).length());
            }
        }
        // A point read this far out is only good to its rounding.
        let tol = linear - 4.0 * f64::EPSILON * far;
        if !within(0.5 * linear, tol) {
            return Ok(None);
        }
        let edges = topo.wire(wires[0])?.edges();
        let own = topo
            .vertex(
                topo.edge(edges.first().ok_or_else(|| invalid("empty loop"))?.edge())?
                    .start(),
            )?
            .point();
        let anchor = *anchor.get_or_insert(own);
        let rise = (own - anchor).dot(axis);
        if first.is_some() && !within(linear, rise - last) {
            return Err(invalid("section heights must rise"));
        }
        last = rise;
        // The section's own plane, from the anchor and moved down with it.
        let above = d / normal.length() - dot_normal_point(unit, anchor);
        let on = unit * above - axis * rise;
        let mut loops = Vec::with_capacity(wires.len());
        for &wire in &wires {
            let Some(read) = read_loop(topo, wire, anchor, -axis * rise, tol)? else {
                return Ok(None);
            };
            if !flat(&read, unit, on, tol) {
                return Err(invalid("section leaves its plane"));
            }
            loops.push(read);
        }
        let outline = Outline(loops);
        if first.is_none() {
            // The caps go through the first loop's first vertex.
            let mut built = Vec::with_capacity(wires.len());
            for (&wire, own) in wires.iter().zip(&outline.0) {
                let circle = read_circle(topo, wire, axis).ok();
                let rim = match &circle {
                    Some(circle) => {
                        let start = circle.evaluate(0.0);
                        let curve = EdgeCurve::Circle(circle.clone());
                        match pieces(&curve, (0.0, TAU), [start, start], anchor) {
                            Some(rim) => rim.into(),
                            None => return Ok(None),
                        }
                    }
                    None => own.clone(),
                };
                if !flat(&rim, axis, Vec3::new(0.0, 0.0, 0.0), tol) {
                    return Ok(None);
                }
                // Any other loop is its own rim.
                if circle.is_some() && !same_loop(&rim, own, tol) {
                    return Ok(None);
                }
                circles.push(circle);
                built.push(rim);
            }
            first = Some(Outline(built));
        } else if !first
            .as_ref()
            .is_some_and(|first| same_region(first, &outline, tol))
        {
            return Ok(None);
        }
    }
    Ok(Some(Prism {
        circles,
        height: last,
    }))
}

/// Raise a copy of the profile. A loop that is one circle becomes one edge
/// again, and any other closed edge is cut in two.
pub(super) fn raise(
    topo: &mut Topology,
    profile: FaceId,
    prism: &Prism,
    axis: Vec3,
    cap_normal: Vec3,
) -> Result<SolidId, OperationsError> {
    let face = topo.face(profile)?;
    let wires: Vec<WireId> = std::iter::once(face.outer_wire())
        .chain(face.inner_wires().iter().copied())
        .collect();
    let on = topo
        .vertex(topo.edge(topo.wire(wires[0])?.edges()[0].edge())?.start())?
        .point();
    let mut loops = Vec::with_capacity(wires.len());
    for (wire, circle) in wires.into_iter().zip(&prism.circles) {
        loops.push(match circle {
            Some(circle) => ring(topo, circle.clone())?,
            None => copy_loop(topo, wire)?,
        });
    }
    let surface = FaceSurface::Plane {
        normal: cap_normal,
        d: dot_normal_point(cap_normal, on),
    };
    let copy = topo.add_face(Face::new(loops.remove(0), loops, surface));
    crate::extrude::extrude_preserving_curves(topo, copy, axis, prism.height)
}

fn ring(topo: &mut Topology, circle: Circle3D) -> Result<WireId, OperationsError> {
    let (_, edge) = add_certified_full_turn_ring(topo, circle, Tolerance::new().linear)?;
    Ok(topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true)?))
}

fn copy_loop(topo: &mut Topology, wire: WireId) -> Result<WireId, OperationsError> {
    let source = topo.wire(wire)?.edges().to_vec();
    let mut vertices = DetHashMap::default();
    let mut edges = Vec::with_capacity(source.len());
    for oe in source {
        let edge = topo.edge(oe.edge())?.clone();
        let ids = [edge.start(), edge.end()];
        let ends = [topo.vertex(ids[0])?.clone(), topo.vertex(ids[1])?.clone()];
        let points = [ends[0].point(), ends[1].point()];
        let [start, end] = [0, 1].map(|i| {
            *vertices
                .entry(ids[i])
                .or_insert_with(|| topo.add_vertex(ends[i].clone()))
        });
        let mut parts = if edge.is_closed() && !matches!(edge.curve(), EdgeCurve::Line) {
            let (a, b) = profile_source_domain(&edge, points[0], points[1])?;
            let half = 0.5 * (a + b);
            let mut middle = ends[0].clone();
            middle.set_point(
                edge.curve()
                    .evaluate_with_endpoints(half, points[0], points[1]),
            );
            let middle = topo.add_vertex(middle);
            vec![
                (start, middle, Some((a, half))),
                (middle, end, Some((half, b))),
            ]
        } else {
            vec![(start, end, edge.trim())]
        };
        if !oe.is_forward() {
            parts.reverse();
        }
        for (from, to, trim) in parts {
            let mut copy = Edge::with_tolerance(from, to, edge.curve().clone(), edge.tolerance());
            copy.set_trim(trim);
            edges.push(OrientedEdge::new(topo.add_edge(copy), oe.is_forward()));
        }
    }
    Ok(topo.add_wire(Wire::new(edges, true)?))
}
