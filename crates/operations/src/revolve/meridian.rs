//! Bands of a meridian no ring torus or sphere carries.
//!
//! An arc whose circle reaches the axis (a spindle), an arc on the far side of
//! its circle's centre (a lemon), an ellipse or a spline sweeps an exact
//! rational surface over each stretch of up to a quarter turn: every pole of
//! the meridian turns on its own circle. The meridian must be proven clear of
//! the axis between its ends; an end on the axis stays one point, and the
//! patch closes there.

use std::f64::consts::{FRAC_PI_2, PI};

use remus_math::nurbs::curve::NurbsCurve;
use remus_math::nurbs::decompose::curve_to_bezier_segments;
use remus_math::nurbs::knot_ops::curve_split;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::face::FaceSurface;
use remus_topology::vertex::{Vertex, VertexId};
use remus_topology::wire::OrientedEdge;

use super::{arc_mid_control_point, radial_axial, rotate_point, rotate_vec};
use crate::OperationsError;

/// Halvings after which a meridian not proven clear of the axis is refused.
const CLEARANCE_DEPTH: u32 = 24;

/// Middle weight, the cosine of half its angle, past which an arc is too
/// shallow for its poles to give its circle's plane and centre back.
const SHALLOWEST: f64 = 0.999;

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
/// form, stored towards the axis where it ends there, as its patch runs. A
/// closed edge, or one from the axis back to it, is cut at least once.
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

    // Each piece's stored curve and trim, running the wire's way, with its
    // rational form.
    let mut cuts: Vec<(EdgeCurve, (f64, f64), NurbsCurve)> = Vec::new();
    let whole = |c: NurbsCurve| {
        let domain = c.domain();
        (EdgeCurve::NurbsCurve(c.clone()), domain, c)
    };
    match edge.curve() {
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
            let form = trimmed(curve, a.min(b), a.max(b))?;
            let form = if a < b { form } else { form.reversed() };
            if least == 1 {
                cuts.push(whole(form));
            } else {
                let (low, high) = form.domain();
                let (first, second) = curve_split(&form, f64::midpoint(low, high))?;
                cuts.extend([whole(first), whole(second)]);
            }
        }
        EdgeCurve::Hyperbola(_) | EdgeCurve::Parabola(_) => {
            let (low, high) = (a.min(b), a.max(b));
            let form = match edge.curve() {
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
        if !clear_of_axis(&form, poles, origin, axis)? {
            return Err(refusal(
                "a curved meridian is not proven clear of the axis between its ends",
            ));
        }
        // The patch's corners are the vertices themselves where it closes, and
        // where the edge is these same poles.
        let free = matches!(curve, EdgeCurve::NurbsCurve(_));
        let form = held(
            &form,
            (free || poles.0, free || poles.1),
            topo.vertex(from)?.point(),
            topo.vertex(to)?.point(),
        )?;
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

/// The part of `curve` over `[a, b]` as a clamped curve of its own.
fn trimmed(curve: &NurbsCurve, a: f64, b: f64) -> Result<NurbsCurve, OperationsError> {
    curve.validate()?;
    let (low, high) = curve.domain();
    let mut part = curve.clone();
    if a > low {
        part = curve_split(&part, a)?.1;
    }
    if b < high {
        part = curve_split(&part, b)?.0;
    }
    let (p, knots) = (part.degree(), part.knots());
    let same = |run: &[f64]| run.windows(2).all(|w| w[0].to_bits() == w[1].to_bits());
    if !same(&knots[..=p]) || !same(&knots[knots.len() - p - 1..]) {
        return Err(refusal("an unclamped spline meridian is not carried"));
    }
    Ok(part)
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
    let segments = curve_to_bezier_segments(curve)?;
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
        let (a, b) = piece.domain();
        let (first, second) = curve_split(&piece, f64::midpoint(a, b))?;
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

impl Piece {
    pub(super) fn poles(&self) -> [bool; 2] {
        [self.poles.0, self.poles.1]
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
