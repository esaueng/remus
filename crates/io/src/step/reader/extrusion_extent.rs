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
///
/// A patch is rebuilt only where its rounding stays inside the linear
/// tolerance. Past that (a wall or an unused part of its curve some 3e7 mm
/// off) it could carry its face no better than the one built.
pub(super) fn over_boundary(
    topo: &Topology,
    patch: &NurbsSurface,
    offset: Vec3,
    wires: impl IntoIterator<Item = WireId>,
) -> Result<Option<NurbsSurface>, IoError> {
    let origin = patch.control_points()[0][0];
    let direction = level_direction(patch, offset);
    let mut boundary = Reach::EMPTY;
    for wire in wires {
        for oriented in topo.wire(wire)?.edges() {
            let edge = topo.edge(oriented.edge())?;
            let start = topo.vertex(edge.start())?.point();
            let end = topo.vertex(edge.end())?.point();
            boundary.include(start - origin, direction);
            boundary.include(end - origin, direction);
            // Without the stretch an edge runs along there is no bound.
            let Ok((first, last)) = edge.strict_domain() else {
                return Ok(None);
            };
            let trim = (first.min(last), first.max(last));
            include_interior(&mut boundary, edge.curve(), trim, origin, direction, |t| {
                edge.curve().evaluate_with_endpoints(t, start, end)
            });
        }
    }
    let profile = profile_reach(patch, direction);
    let (low, high) = (boundary.low - profile.high, boundary.high - profile.low);
    let length = offset.length();
    let tolerance = Tolerance::new().linear;
    // The largest number the stretch is read from or the patch evaluated at.
    // Reading a height and evaluating a point there take some 16 roundings of
    // it, and a direction leaning off the sweep magnifies them by its lean.
    let size = origin
        .0
        .iter()
        .fold(boundary.farthest.max(profile.farthest), |most, x| {
            most.max(x.abs())
        })
        .max(low.abs().max(high.abs()) * length);
    let lean = direction.length() * length;
    let resolved = 16.0 * f64::EPSILON * size * lean <= tolerance;
    if !resolved {
        return Ok(None);
    }
    let slack = tolerance / length;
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

/// How far the swept curve reaches along `direction` from its first control
/// point, by all of them.
fn profile_reach(patch: &NurbsSurface, direction: Vec3) -> Reach {
    let origin = patch.control_points()[0][0];
    let mut reach = Reach::EMPTY;
    for column in patch.control_points() {
        reach.include(column[0] - origin, direction);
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

/// The range a set of points spans along a direction, and how far they lie
/// from the origin they are read from.
struct Reach {
    low: f64,
    high: f64,
    farthest: f64,
}

impl Reach {
    const EMPTY: Self = Self {
        low: f64::INFINITY,
        high: f64::NEG_INFINITY,
        farthest: 0.0,
    };

    fn include(&mut self, arm: Vec3, direction: Vec3) {
        let height = arm.dot(direction);
        self.low = self.low.min(height);
        self.high = self.high.max(height);
        self.farthest = self.farthest.max(arm.length());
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
    origin: Point3,
    direction: Vec3,
    evaluate: impl Fn(f64) -> Point3,
) {
    let mut turn = |t: f64| {
        if t > first && t < last {
            reach.include(evaluate(t) - origin, direction);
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
                reach.include(point - origin, direction);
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

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use remus_topology::builder::make_polygon_wire;

    use super::*;

    /// The sweep by `offset` of the polyline through `poles` over `v` in
    /// `[0, 1]`, and what its rectangle from `low` to `high` along the first
    /// 4 mm of it is rebuilt to.
    fn rebuilt(poles: &[Point3], offset: Vec3, [low, high]: [f64; 2]) -> Option<NurbsSurface> {
        let count = poles.len();
        let mut knots = vec![0.0];
        knots.extend((0..count).map(|i| i as f64));
        knots.push((count - 1) as f64);
        let patch = NurbsSurface::new(
            1,
            1,
            knots,
            vec![0.0, 0.0, 1.0, 1.0],
            poles
                .iter()
                .map(|&pole| vec![pole, pole + offset])
                .collect(),
            vec![vec![1.0; 2]; count],
        )
        .unwrap();
        let corners =
            [(0.0, low), (4.0, low), (4.0, high), (0.0, high)].map(|(x, z)| Point3::new(x, 0.0, z));
        let mut topo = Topology::new();
        let wire = make_polygon_wire(&mut topo, &corners, 1e-7).unwrap();
        over_boundary(&topo, &patch, offset, [wire]).unwrap()
    }

    fn segment(z: f64) -> [Point3; 2] {
        [Point3::new(0.0, 0.0, z), Point3::new(4.0, 0.0, z)]
    }

    #[test]
    fn a_wall_far_along_its_sweep_is_read_from_its_curve() {
        for level in [0.0, 1e3, -1e6, 5e6, 1e7, -2.7e7] {
            for step in [0.09375, 1.0] {
                let patch =
                    rebuilt(&segment(level), Vec3::new(0.0, 0.0, step), [0.0, 5.0]).unwrap();
                for z in [0.0, 1.25, 5.0] {
                    let got = patch.evaluate(0.5, (z - level) / step);
                    let off = (got - Point3::new(2.0, 0.0, z)).length();
                    assert!(off < 1e-7 / 4.0, "level {level}, z {z}: {off:e} off");
                }
            }
        }
    }

    /// Walls whose sweep leans up to 60 degrees off their curve's normal, at
    /// every size up to the largest that is rebuilt.
    #[test]
    fn a_rebuilt_leaning_wall_ends_on_its_rims() {
        let (mut state, mut built, mut left) = (0x9e37_79b9_7f4a_7c15_u64, 0, 0);
        let mut unit = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1_u64 << 53) as f64
        };
        for _ in 0..4000 {
            let level = 10_f64.powf(4.0 + 4.0 * unit());
            let step = 10_f64.powf(2.0 * unit() - 1.0);
            let lean = (2.0 * unit() - 1.0) * std::f64::consts::FRAC_PI_3;
            let offset = Vec3::new(lean.sin(), 0.0, lean.cos()) * step;
            let Some(patch) = rebuilt(&segment(level), offset, [0.0, 5.0]) else {
                // A lean of 60 degrees doubles both the rounding and how far
                // along the sweep the wall lies.
                assert!(level > 7e6, "a wall {level:e} from its curve is left");
                left += 1;
                continue;
            };
            built += 1;
            let (low, high) = patch.domain_v();
            for (v, z) in [(low, 0.0), (high, 5.0)] {
                let off = (patch.evaluate(0.5, v).z() - z).abs();
                assert!(off < 1e-7, "level {level:e}, lean {lean}: {off:e} off");
            }
        }
        assert!(built > 2000 && left > 200, "{built} built, {left} left");
    }

    /// At 1e10 mm one rounding of a coordinate is 2e-6 mm. Knots 1e308 apart
    /// overflow when the patch is evaluated between them.
    #[test]
    fn a_stretch_past_the_tolerance_leaves_the_patch_as_built() {
        let step = Vec3::new(0.0, 0.0, 0.09375);
        assert!(rebuilt(&segment(1e10), step, [0.0, 1.0]).is_none());
        for far in [1e10, 1.2e299] {
            let step = Vec3::new(0.0, 0.0, 1.1e-9);
            assert!(rebuilt(&segment(0.0), step, [-far, far]).is_none());
        }
    }

    /// The face uses the first segment alone. The rest only bounds how much
    /// longer than its wall the patch may be.
    #[test]
    fn an_unused_part_of_the_curve_never_costs_the_wall_its_accuracy() {
        let step = Vec3::new(0.0, 0.0, 1.0);
        for (far, moved) in [(1e3, true), (1e6, true), (1e9, false), (1e18, false)] {
            let mut poles = segment(0.0).to_vec();
            poles.extend([
                Point3::new(4.0, 2.0, far),
                Point3::new(0.0, 2.0, -far),
                Point3::new(0.0, 0.0, far),
            ]);
            let patch = rebuilt(&poles, step, [0.0, 1.0]);
            assert_eq!(patch.is_some(), moved, "{far:e}");
            if let Some(patch) = patch {
                let off = (patch.evaluate(0.5, 1.0) - Point3::new(2.0, 0.0, 1.0)).length();
                assert!(off < 1e-9, "{far:e}: {off:e} off");
            }
        }
    }
}
