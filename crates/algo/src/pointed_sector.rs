//! The stretch round its axis that a cone wall leaves out between two rulings.
//!
//! Where it comes to the cone's apex along one ruling and leaves it along
//! another, the apex has no angle, so the largest gap between samples along such a
//! wall's boundary says nothing certain: with the angle the apex projects to
//! it can be cut in two, and without it an edge that runs unevenly in its
//! parameter can leave a wider gap on the wall itself. The boundary says it
//! exactly. The wall covers what its rim runs through between the two
//! rulings, so each edge's own turn about the axis is added up along the wire
//! and nothing is sampled ([`pointed_sector_gap`]).
//!
//! Any other wall between two rulings, a frustum's or one with a leaning rim,
//! still has its ends from them. Samples only tell on which side of the two it
//! lies, never how wide it is ([`gap_between_rulings`]).

use std::f64::consts::{PI, TAU};

use remus_math::curves::Circle3D;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::surfaces::ConicalSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::Face;
use remus_topology::vertex::Vertex;

/// The part of a spline that `range` keeps, with how far rounding may have
/// moved the poles it was cut out by.
///
/// Cutting the trim out blends poles by their weights and shares of a knot
/// interval. Weights and knots at the ends of the number range round it off
/// the curve, and knots out of order, by as little as their rounding, let a
/// blend leave its poles: `None` for those.
pub fn kept_span(n: &NurbsCurve, range: (f64, f64)) -> Option<(NurbsCurve, f64)> {
    let weights = n.weights().iter();
    let (light, heavy) = weights.fold((f64::INFINITY, 0.0_f64), |(low, high), &w| {
        (low.min(w), high.max(w))
    });
    let plain = n.knots().is_sorted() && n.knots().iter().all(|k| k.abs() < 1e100);
    if !(light > 1e-100 && heavy < 1e100 && plain) {
        return None;
    }
    // Up to twice the degree of blends follow one another. Each rounds by a
    // few parts of the heaviest pole, which counts in full where the lightest
    // is what is left.
    let zero = Point3::new(0.0, 0.0, 0.0);
    let far = |p: &Point3| (*p - zero).length();
    let far = n.control_points().iter().map(far).fold(0.0, f64::max);
    let blends = 32 * n.degree();
    #[allow(clippy::cast_precision_loss)]
    let off = blends as f64 * f64::EPSILON * (heavy / light) * far;
    crate::chart_trim::nurbs_span(n, range).map(|kept| (kept, off))
}

/// `turn` brought to within half a turn of zero.
fn wrapped(turn: f64) -> f64 {
    (turn + PI).rem_euclid(TAU) - PI
}

/// A cone's rim circle, about which the turns of a rim are read.
struct Rim<'a> {
    cone: &'a ConicalSurface,
    /// Height of the rim along the axis, from the apex.
    height: f64,
    radius: f64,
    tol: f64,
}

impl Rim<'_> {
    /// Height along the axis, distance from it and angle round it.
    fn read(&self, p: Point3) -> (f64, f64, f64) {
        let arm = p - self.cone.apex();
        let (x, y) = (arm.dot(self.cone.x_axis()), arm.dot(self.cone.y_axis()));
        (arm.dot(self.cone.axis()), x.hypot(y), y.atan2(x))
    }

    /// Angles nearer than this are one: ten linear tolerances along the rim,
    /// the band beside a ruling where the ray classifier trusts no crossing.
    fn slack(&self) -> f64 {
        10.0 * self.tol / self.radius
    }

    /// The angle of a point at the rim's height known to within `off`,
    /// unless that and its rounding could turn it noticeably.
    fn angle(&self, p: Point3, off: f64) -> Option<f64> {
        let zero = Point3::new(0.0, 0.0, 0.0);
        let sizes = (p - zero).length() + (self.cone.apex() - zero).length();
        let rounding = 8.0f64.mul_add(f64::EPSILON * sizes, off);
        let (height, from_axis, angle) = self.read(p);
        let level = (height - self.height).abs() + rounding <= self.tol;
        (level && rounding * self.radius <= self.tol * from_axis).then_some(angle)
    }

    /// How far a rim edge turns about the axis along its own direction, and
    /// the least and greatest turn it passes through on the way.
    fn turn(&self, topo: &Topology, edge: &Edge) -> Option<(f64, f64, f64)> {
        let ends = [edge.start(), edge.end()].map(|v| topo.vertex(v).map(Vertex::point));
        let (start, end) = (ends[0].as_ref().ok()?, ends[1].as_ref().ok()?);
        let (first, last) = (self.angle(*start, 0.0)?, self.angle(*end, 0.0)?);
        let range = edge.strict_domain().ok()?;
        let (from, turn, low, high) = match edge.curve() {
            EdgeCurve::Circle(circle) => self.arc(circle, range)?,
            EdgeCurve::NurbsCurve(n) => self.spline(n, range)?,
            EdgeCurve::Line
            | EdgeCurve::Ellipse(_)
            | EdgeCurve::Hyperbola(_)
            | EdgeCurve::Parabola(_) => return None,
        };
        let met = |a: f64, b: f64| wrapped(a - b).abs() <= self.slack();
        (met(from, first) && met(from + turn, last)).then_some((turn, low, high))
    }

    /// The angle a circle about the axis starts at over `range`, its turn and
    /// the least and greatest turn on the way.
    fn arc(&self, circle: &Circle3D, range: (f64, f64)) -> Option<(f64, f64, f64, f64)> {
        let (height, aside, _) = self.read(circle.center());
        let along = circle.normal().dot(self.cone.axis());
        let tilt = circle.normal().cross(self.cone.axis()).length() * circle.radius();
        let off = [height - self.height, aside, tilt];
        if off.iter().any(|off| off.abs() > self.tol) {
            return None;
        }
        let from = self.angle(circle.evaluate(range.0), 0.0)?;
        let turn = (range.1 - range.0).copysign((range.1 - range.0) * along);
        Some((from, turn, turn.min(0.0), turn.max(0.0)))
    }

    /// The same of a spline, by the poles of what `range` keeps of it: each
    /// span turns by no more than its own do, where those face one side of
    /// the axis.
    fn spline(&self, n: &NurbsCurve, range: (f64, f64)) -> Option<(f64, f64, f64, f64)> {
        let (kept, off) = kept_span(n, range)?;
        // The poles of a carrier clamped at both ends start and end on it.
        let (degree, knots) = (kept.degree(), kept.knots());
        let clamped = |ends: &[f64]| ends.windows(2).all(|k| k[0].to_bits() == k[1].to_bits());
        if !clamped(&knots[..=degree]) || !clamped(&knots[knots.len() - degree - 1..]) {
            return None;
        }
        let poles = kept.control_points().iter();
        let angles: Option<Vec<f64>> = poles.map(|&p| self.angle(p, off)).collect();
        let angles = angles?;
        // Consecutive poles share a span, so they lie within half a turn.
        let mut turns = Vec::with_capacity(angles.len());
        let mut turn = 0.0;
        for (i, &angle) in angles.iter().enumerate() {
            turn += wrapped(angle - angles[i.saturating_sub(1)]);
            turns.push(turn);
        }
        let reach = |turns: &[f64]| {
            let ends = (f64::INFINITY, f64::NEG_INFINITY);
            let ends = turns
                .iter()
                .fold(ends, |(low, high), &t| (low.min(t), high.max(t)));
            (ends.0, ends.1)
        };
        let one_sided = |poles: &[f64]| {
            let (low, high) = reach(poles);
            high - low < 0.9 * PI
        };
        if !turns.windows(degree + 1).all(one_sided) {
            return None;
        }
        let (low, high) = reach(&turns);
        let from = angles[0];
        // Written from the lower end of the trim to the upper.
        if range.0 < range.1 {
            Some((from, turn, low, high))
        } else {
            Some((from + turn, -turn, low - turn, high - turn))
        }
    }
}

/// The stretch of the cone's own angle, from where it opens to where it
/// closes in the sense of growing angles, that a wall which runs up to the
/// cone's apex leaves out. The wall is then exactly what lies between the
/// apex and the height of its rim outside that stretch.
///
/// Given only where that is certain: the wall's outer wire leaves the apex
/// along one ruling and comes back along another, each of them straight
/// edges, and between them runs round the axis at one height, in circles and
/// splines whose turns, added up along the wire, stay between the two. `None`
/// for any other wall, one of a whole turn among them.
pub fn pointed_sector_gap(
    topo: &Topology,
    face: &Face,
    cone: &ConicalSurface,
) -> Option<(f64, f64)> {
    let tol = Tolerance::default().linear;
    let at_apex = |p: Point3| (p - cone.apex()).length() <= tol;
    let point = |v| topo.vertex(v).ok().map(Vertex::point);
    let uses = topo.wire(face.outer_wire()).ok()?.edges();
    let mut edges = Vec::with_capacity(uses.len());
    for oe in uses {
        let edge = topo.edge(oe.edge()).ok()?;
        let ends = (point(edge.start())?, point(edge.end())?);
        let on = oe.is_forward();
        edges.push((edge, on, if on { ends } else { (ends.1, ends.0) }));
    }
    // The wire from the apex and back to it, without what stays at it.
    let leaving =
        |(_, _, (from, to)): &(&Edge, bool, (Point3, Point3))| at_apex(*from) && !at_apex(*to);
    let first = edges.iter().position(leaving)?;
    edges.rotate_left(first);
    let back = edges.iter().position(|(_, _, (_, to))| at_apex(*to))?;
    if !edges[back + 1..]
        .iter()
        .all(|(edge, _, (from, to))| at_apex(*from) && at_apex(*to) && stays_at(edge, cone.apex()))
    {
        return None;
    }
    let edges = &edges[..=back];
    let chained = |pair: &[(&Edge, bool, (Point3, Point3))]| {
        (pair[0].2.1 - pair[1].2.0).length() <= 10.0 * tol
    };
    let straight =
        |(edge, ..): &&(&Edge, bool, (Point3, Point3))| matches!(edge.curve(), EdgeCurve::Line);
    let out = edges.iter().take_while(straight).count();
    let home = edges.iter().rev().take_while(straight).count();
    if !edges.windows(2).all(chained) || out == 0 || home == 0 || out + home >= edges.len() {
        return None;
    }
    let corners = (edges[out - 1].2.1, edges[edges.len() - home].2.0);
    let arm = corners.0 - cone.apex();
    let height = arm.dot(cone.axis());
    let radius = (arm - cone.axis() * height).length();
    let rim = Rim {
        cone,
        height,
        radius,
        tol,
    };
    let (first, last) = (rim.angle(corners.0, 0.0)?, rim.angle(corners.1, 0.0)?);
    // Every corner of a ruling in pieces lies on it, short of the rim.
    let on_ruling = |p: Point3, angle: f64| {
        let (h, from_axis, a) = rim.read(p);
        let h = h * height.signum();
        h > 0.0 && h <= height.abs() + tol && wrapped(a - angle).abs() * from_axis <= tol
    };
    if !(edges[..out].iter().all(|e| on_ruling(e.2.1, first))
        && edges[edges.len() - home..]
            .iter()
            .all(|e| on_ruling(e.2.0, last)))
    {
        return None;
    }
    let (mut turn, mut low, mut high) = (0.0_f64, 0.0_f64, 0.0_f64);
    for (edge, on, _) in &edges[out..edges.len() - home] {
        let (own, least, most) = rim.turn(topo, edge)?;
        let (own, least, most) = if *on {
            (own, least, most)
        } else {
            (-own, least - own, most - own)
        };
        (low, high) = (low.min(turn + least), high.max(turn + most));
        turn += own;
    }
    let slack = rim.slack();
    let closes = wrapped(first + turn - last).abs() <= slack;
    let between = low >= turn.min(0.0) - slack && high <= turn.max(0.0) + slack;
    if !(closes && between && turn.abs() > slack && turn.abs() < TAU - slack) {
        return None;
    }
    let (opens, shuts) = if turn > 0.0 {
        (corners.1, corners.0)
    } else {
        (corners.0, corners.1)
    };
    let own = |p| cone.project_point(p).0;
    Some((own(opens), own(shuts)))
}

/// The stretch that a cone wall with two rulings for its sides leaves out, given
/// the angles `samples` along its outer wire found: of all the gaps between
/// them, the one from the one ruling to the other.
///
/// A rim's samples lie on the wall, so the wall is on the side of the two
/// rulings that holds some, however far apart they are. `None` where both
/// sides or neither do, for a wall with fewer rulings or more, and for one with
/// a seam.
pub fn gap_between_rulings(
    topo: &Topology,
    face: &Face,
    cone: &ConicalSurface,
    samples: &[f64],
) -> Option<(f64, f64)> {
    let tol = Tolerance::default().linear;
    // Each ruling's angle where it is farthest from the axis, and how far off
    // it an angle may be and still be the ruling's.
    let mut rulings: Vec<(f64, f64)> = Vec::new();
    let mut read = Vec::new();
    for oe in topo.wire(face.outer_wire()).ok()?.edges() {
        let edge = topo.edge(oe.edge()).ok()?;
        if !matches!(edge.curve(), EdgeCurve::Line) {
            continue;
        }
        if read.contains(&oe.edge()) {
            return None;
        }
        read.push(oe.edge());
        let mut widest = (0.0, 0.0);
        for vertex in [edge.start(), edge.end()] {
            let p = topo.vertex(vertex).ok()?.point();
            let arm = p - cone.apex();
            let out = (arm - cone.axis() * arm.dot(cone.axis())).length();
            if out > widest.1 {
                widest = (cone.project_point(p).0, out);
            }
        }
        // An edge no longer than the apex is wide has no angle.
        if widest.1 > 10.0 * tol {
            let (angle, slack) = (widest.0, 10.0 * tol / widest.1);
            let met = |&(other, own): &(f64, f64)| wrapped(other - angle).abs() <= own.max(slack);
            if !rulings.iter().any(met) {
                rulings.push((angle, slack));
            }
        }
    }
    let [one, other] = rulings[..] else {
        return None;
    };
    let on = |angle: f64, ruling: (f64, f64)| wrapped(angle - ruling.0).abs() <= ruling.1;
    let mut between = crate::classifier::u_gaps(samples)
        .into_iter()
        .filter(|&(from, to)| on(from, one) && on(to, other) || on(from, other) && on(to, one));
    let gap = between.next()?;
    between
        .next()
        .is_none()
        .then_some((gap.0, gap.1.rem_euclid(TAU)))
}

/// Whether an edge from the apex to the apex is no more than that point.
fn stays_at(edge: &Edge, apex: Point3) -> bool {
    let tol = Tolerance::default().linear;
    match edge.curve() {
        EdgeCurve::Line => true,
        EdgeCurve::Circle(c) => (c.center() - apex).length() + c.radius() <= tol,
        EdgeCurve::NurbsCurve(n) => {
            n.weights().iter().all(|&w| w > 0.0)
                && n.control_points()
                    .iter()
                    .all(|&p| (p - apex).length() <= tol)
        }
        EdgeCurve::Ellipse(_) | EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => false,
    }
}
