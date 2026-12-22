//! The stretch of an extruded surface that a face uses.
//!
//! ISO 10303-42 parameterizes a `SURFACE_OF_LINEAR_EXTRUSION` as
//! `P(u, v) = C(u) + v · V` and leaves `v` unbounded: the `VECTOR`'s
//! magnitude scales `v`, it does not end the surface. Writers commonly state
//! a unit vector whatever the height of the wall, and may place the swept
//! curve anywhere along the sweep. The tensor-product carrier is bounded, so
//! it has to be built over the stretch the face's boundary runs along.

use remus_math::curves::{Hyperbola3D, Parabola3D};
use remus_math::nurbs::{NurbsCurve, NurbsSurface};
use remus_math::tolerance::Tolerance;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::wire::WireId;

use super::SWEEP_LENGTH_EPS;
use crate::IoError;

/// `patch`, the sweep `C(u) + v · offset` over `v ∈ [0, 1]`, over the stretch
/// of `v` its face's boundary `wires` run along when that leaves `[0, 1]` by
/// more than the linear tolerance; otherwise `None`, and the patch stands as
/// built. The parameters keep their meaning, so the file's pcurves still
/// apply.
///
/// The stretch is bounded, never sampled. `v` is read along a direction the
/// swept curve is level in ([`level_direction`]): every boundary edge between
/// its ends in closed form (a spline by the control points its trim reaches),
/// less the curve's own reach that way. It is exact for a planar curve, and
/// otherwise at most that reach too long, which the unbounded surface it
/// stands for allows.
pub(super) fn over_boundary(
    topo: &Topology,
    patch: &NurbsSurface,
    offset: Vec3,
    wires: impl IntoIterator<Item = WireId>,
) -> Result<Option<NurbsSurface>, IoError> {
    let direction = level_direction(patch, offset);
    let along = |point: Point3| height(point, direction);
    let mut boundary = Reach::EMPTY;
    for wire in wires {
        for oriented in topo.wire(wire)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            let start = topo.vertex(edge.start())?.point();
            let end = topo.vertex(edge.end())?.point();
            boundary.include(along(start));
            boundary.include(along(end));
            // Without the stretch an edge runs along there is no bound.
            let Ok((first, last)) = edge.strict_domain() else {
                return Ok(None);
            };
            let trim = (first.min(last), first.max(last));
            include_interior(&mut boundary, edge.curve(), trim, direction, |t| {
                edge.curve().evaluate_with_endpoints(t, start, end)
            });
        }
    }
    let profile = profile_reach(patch, direction);
    let (low, high) = (boundary.low - profile.high, boundary.high - profile.low);
    let length = offset.length();
    let slack = Tolerance::new().linear / length;
    // Also leaves the patch alone when there is no boundary to read.
    let reaches_past = low < -slack || high > 1.0 + slack;
    if !reaches_past || (high - low) * length <= SWEEP_LENGTH_EPS {
        return Ok(None);
    }

    let grid = patch
        .control_points()
        .iter()
        .map(|column| vec![column[0] + offset * low, column[0] + offset * high])
        .collect();
    NurbsSurface::new(
        patch.degree_u(),
        patch.degree_v(),
        patch.knots_u().to_vec(),
        vec![low, low, high, high],
        grid,
        patch.weights().to_vec(),
    )
    .map(Some)
    .map_err(|e| IoError::ParseError {
        reason: format!("SURFACE_OF_LINEAR_EXTRUSION over v = [{low}, {high}]: {e}"),
    })
}

fn height(point: Point3, direction: Vec3) -> f64 {
    Vec3::new(point.x(), point.y(), point.z()).dot(direction)
}

/// How far the swept curve reaches along `direction`, by its control points.
fn profile_reach(patch: &NurbsSurface, direction: Vec3) -> Reach {
    let mut reach = Reach::EMPTY;
    for column in patch.control_points() {
        reach.include(height(column[0], direction));
    }
    reach
}

/// A direction `w` with `w · offset = 1`, so that `v = w · P - w · C(u)` for a
/// point `P` of the surface, along which the swept curve `C` reaches as little
/// as the candidates allow: square to the curve's plane, square to the curve
/// where it is straight, or the sweep itself. Any of them bounds `v`; the
/// choice only decides how tightly.
fn level_direction(patch: &NurbsSurface, offset: Vec3) -> Vec3 {
    let poles = || patch.control_points().iter().map(|column| column[0]);
    let origin = patch.control_points()[0][0];
    let farthest = |measure: &dyn Fn(Vec3) -> Vec3| {
        poles()
            .map(|pole| measure(pole - origin))
            .max_by(|a, b| a.dot(*a).total_cmp(&b.dot(*b)))
            .unwrap_or(offset)
    };
    let chord = farthest(&|arm| arm);
    let normal = farthest(&|arm| chord.cross(arm));
    let across = offset - chord * (offset.dot(chord) / chord.dot(chord));
    let mut best = offset * (1.0 / offset.dot(offset));
    let mut least = profile_reach(patch, best).length();
    for candidate in [across, normal] {
        // The curve may be a point, straight, or lie along the sweep.
        let scale = 1.0 / candidate.dot(offset);
        if !scale.is_finite() {
            continue;
        }
        let reach = profile_reach(patch, candidate * scale).length();
        if reach < least {
            (best, least) = (candidate * scale, reach);
        }
    }
    best
}

/// The range a set of values spans.
struct Reach {
    low: f64,
    high: f64,
}

impl Reach {
    const EMPTY: Self = Self {
        low: f64::INFINITY,
        high: f64::NEG_INFINITY,
    };

    fn include(&mut self, value: f64) {
        self.low = self.low.min(value);
        self.high = self.high.max(value);
    }

    fn length(&self) -> f64 {
        self.high - self.low
    }
}

/// Includes where `curve` turns back along `direction` inside its trim.
fn include_interior(
    reach: &mut Reach,
    curve: &EdgeCurve,
    (first, last): (f64, f64),
    direction: Vec3,
    evaluate: impl Fn(f64) -> Point3,
) {
    let mut turn = |t: f64| {
        if t > first && t < last {
            reach.include(height(evaluate(t), direction));
        }
    };
    let mut round = |cos: f64, sin: f64| {
        // The first turn past the trim's start, then every half turn.
        let half = std::f64::consts::PI;
        let turn_angle = sin.atan2(cos);
        let base = turn_angle + ((first - turn_angle) / half).floor() * half;
        for step in 1..=3 {
            turn(f64::from(step).mul_add(half, base));
        }
    };
    match curve {
        EdgeCurve::Line => {}
        EdgeCurve::Circle(circle) => {
            round(
                circle.u_axis().dot(direction),
                circle.v_axis().dot(direction),
            );
        }
        EdgeCurve::Ellipse(ellipse) => round(
            ellipse.semi_major() * ellipse.u_axis().dot(direction),
            ellipse.semi_minor() * ellipse.v_axis().dot(direction),
        ),
        EdgeCurve::Parabola(parabola) => {
            if let Some(t) = parabola_turn(parabola, direction) {
                turn(t);
            }
        }
        EdgeCurve::Hyperbola(hyperbola) => {
            if let Some(t) = hyperbola_turn(hyperbola, direction) {
                turn(t);
            }
        }
        EdgeCurve::NurbsCurve(curve) => {
            for point in reached_control_points(curve, first, last) {
                reach.include(height(point, direction));
            }
        }
    }
}

/// Where a parabola runs square to `direction`: `t / (2f) (a · w) + u · w = 0`.
fn parabola_turn(parabola: &Parabola3D, direction: Vec3) -> Option<f64> {
    let t = -2.0 * parabola.focal_length() * parabola.u_axis().dot(direction)
        / parabola.axis_dir().dot(direction);
    t.is_finite().then_some(t)
}

/// Where a hyperbola runs square to `direction`:
/// `a (u · w) sinh t + b (v · w) cosh t = 0`.
fn hyperbola_turn(hyperbola: &Hyperbola3D, direction: Vec3) -> Option<f64> {
    let t = (-hyperbola.semi_minor() * hyperbola.v_axis().dot(direction)
        / (hyperbola.semi_major() * hyperbola.u_axis().dot(direction)))
    .atanh();
    t.is_finite().then_some(t)
}

/// The control points whose basis functions reach `[first, last]`. Their hull
/// holds the curve there, the weights being positive.
fn reached_control_points(
    curve: &NurbsCurve,
    first: f64,
    last: f64,
) -> impl Iterator<Item = Point3> + '_ {
    let (knots, span) = (curve.knots(), curve.degree() + 1);
    curve
        .control_points()
        .iter()
        .enumerate()
        .filter(move |&(i, _)| knots[i] <= last && knots[i + span] >= first)
        .map(|(_, &point)| point)
}
