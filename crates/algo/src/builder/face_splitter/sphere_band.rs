//! A point inside a ball face that has holes, for the classifier to ask about.

use remus_math::compact_sort::CompactSort;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point3, Vec3};
use remus_topology::edge::EdgeCurve;
use remus_topology::face::FaceSurface;

use super::super::pcurve_compute::evaluate_edge_at_t;
use super::super::split_types::{OrientedPCurveEdge, SplitSubFace};

/// How many places of the outer loop are walked from.
const WALKS: usize = 16;

/// A point of a ball face with holes, or `None` where none is found that every
/// loop has on the face's side of it.
///
/// The start of a hole's rim does not tell where the hole lies: a rim leaning
/// round the ball's pole starts anywhere between its lowest and its highest
/// latitude. The face is walked across instead, from places spread along its
/// outer loop straight in along a great circle to the first loop in the way.
/// All of that way is in the face, however narrow the face is there. The point
/// is halfway along the walk that leaves it the most room.
///
/// The outer loop has the face on its left. `None` too where a hole is not
/// there: a cap keeps the rim of a wider one of the same ball as a hole, which
/// is no hole of it.
pub(super) fn sphere_band_interior(sub_face: &SplitSubFace) -> Option<Point3> {
    let FaceSurface::Sphere(ball) = &sub_face.surface else {
        return None;
    };
    if sub_face.inner_wires.is_empty() {
        return None;
    }
    let wires = std::iter::once(&sub_face.outer_wire).chain(&sub_face.inner_wires);
    let rims: Vec<Rim<'_>> = wires
        .map(|wire| Rim::follow(ball, wire))
        .collect::<Option<_>>()?;
    let (outer, holes) = rims.split_first()?;

    // The side of each loop the face is on. A speck has none.
    let mut sides = vec![Some(true)];
    for hole in holes {
        if !outer.has_on_its_left(outer.farthest_of(hole)?)? {
            return None;
        }
        sides.push(if hole.is_a_speck() {
            None
        } else {
            Some(hole.has_on_its_left(hole.farthest_of(outer)?)?)
        });
    }

    let mut found: Vec<(f64, Vec3)> = outer
        .spread(WALKS)
        .filter_map(|stretch| {
            let from = outer.at(stretch, 0.5)?;
            let along = outer.nodes[stretch + 1] - outer.nodes[stretch];
            let walk = Walk::new(from, from.cross(along))?;
            let numbered = rims.iter().enumerate();
            let ends = numbered.filter_map(|(k, rim)| {
                let skip = (k == 0).then_some(stretch);
                walk.first_hit(rim, skip).map(|hit| hit.angle)
            });
            let halfway = 0.5 * ends.min_by(f64::total_cmp)?;
            let point = walk.at(halfway);
            let near = rims.iter().map(|rim| rim.distance(point));
            Some((near.fold(halfway, f64::min), point))
        })
        .filter(|&(room, _)| room * ball.radius() > 5e-7)
        .collect();
    found.compact_sort_by(|a, b| b.0.total_cmp(&a.0));
    let is_in = |point: Vec3| {
        let mut loops = rims.iter().zip(&sides);
        loops.all(|(rim, side)| side.is_none() || rim.has_on_its_left(point) == *side)
    };
    let (_, inside) = found.into_iter().find(|&(_, point)| is_in(point))?;
    Some(ball.center() + inside * ball.radius())
}

/// A loop on a ball, as directions from its centre.
struct Rim<'a> {
    ball: &'a SphericalSurface,
    wire: &'a [OrientedPCurveEdge],
    /// Points along the loop, the first again at the end.
    nodes: Vec<Vec3>,
    /// The edge between each node and the next, and the shares of its way at
    /// both.
    stretches: Vec<(usize, f64, f64)>,
}

impl<'a> Rim<'a> {
    /// The loop cut into stretches that each turn by less than a 64th of a
    /// turn; `None` where it cannot be followed.
    ///
    /// Edges are halved by how they turn, not by their parameter: a spline may
    /// run most of the way round within a sliver of that.
    fn follow(ball: &'a SphericalSurface, wire: &'a [OrientedPCurveEdge]) -> Option<Self> {
        // Two chords of an arc that turns by `x` are longer than the one
        // across them by `x²/32` of it.
        const MOST: f64 =
            1.1 * (std::f64::consts::TAU / 64.0) * (std::f64::consts::TAU / 64.0) / 32.0;

        let mut rim = Self {
            ball,
            wire,
            nodes: Vec::with_capacity(wire.len() + 1),
            stretches: Vec::with_capacity(wire.len()),
        };
        let mut left: Vec<(f64, f64, Vec3)> = Vec::new();
        for (index, edge) in wire.iter().enumerate() {
            let mut start = rim.direction(index, 0.0)?;
            for ends in stops(edge).windows(2) {
                left.push((ends[0], ends[1], rim.direction(index, ends[1])?));
                while let Some((from, to, end)) = left.pop() {
                    let half = 0.5 * (from + to);
                    let middle = rim.direction(index, half)?;
                    let across = (end - start).length();
                    let (first, second) = ((middle - start).length(), (end - middle).length());
                    let straight = first + second <= (1.0 + MOST) * across
                        && first.max(second) <= 0.75 * across;
                    if straight || first + second <= 1e-6 {
                        rim.nodes.push(start);
                        rim.stretches.push((index, from, to));
                        start = end;
                    } else if half > from && half < to && left.len() < 64 {
                        left.push((half, to, end));
                        left.push((from, half, middle));
                    } else {
                        return None;
                    }
                }
            }
        }
        let first = *rim.nodes.first()?;
        rim.nodes.push(first);
        Some(rim)
    }

    /// The direction a share of the way along an edge.
    fn direction(&self, edge: usize, share: f64) -> Option<Vec3> {
        let edge = &self.wire[edge];
        let ends = (edge.start_3d, edge.end_3d);
        let domain = edge.traversal_domain();
        let point = evaluate_edge_at_t(&edge.curve_3d, ends.0, ends.1, domain, share);
        (point - self.ball.center()).normalize().ok()
    }

    /// The direction a share of the way along a stretch.
    fn at(&self, stretch: usize, share: f64) -> Option<Vec3> {
        let (edge, from, to) = self.stretches[stretch];
        self.direction(edge, (to - from).mul_add(share, from))
    }

    /// At most `count` of the stretches, spread along the loop.
    fn spread(&self, count: usize) -> impl Iterator<Item = usize> + use<> {
        let every = self.stretches.len().div_ceil(count).max(1);
        (0..self.stretches.len()).step_by(every)
    }

    /// The distance from `d` to the nearest node.
    fn distance(&self, d: Vec3) -> f64 {
        let near = self.nodes.iter().map(|node| node.dot(d));
        (2.0 - 2.0 * near.fold(-1.0, f64::max)).max(0.0).sqrt()
    }

    /// Whether the loop is too small for its sides to tell anything.
    fn is_a_speck(&self) -> bool {
        let first = self.nodes[0];
        let mut steps = self.nodes.iter().map(|&node| (node - first).length());
        steps.all(|step| step < 1e-5)
    }

    /// The point of `other` farthest from this loop, of a few.
    fn farthest_of(&self, other: &Self) -> Option<Vec3> {
        let some = other.spread(WALKS).map(|k| other.nodes[k]);
        some.max_by(|&a, &b| self.distance(a).total_cmp(&self.distance(b)))
    }

    /// Whether `d` lies on the loop's left, by the side from which walks from
    /// there first come to it; the one that meets it most squarely tells.
    fn has_on_its_left(&self, d: Vec3) -> Option<bool> {
        let told = self.spread(5).filter_map(|k| {
            let to = self.nodes[k] + self.nodes[k + 1];
            let walk = Walk::new(d, to - d * d.dot(to))?;
            let hit = walk.first_hit(self, None)?;
            let along = self.nodes[hit.stretch + 1] - self.nodes[hit.stretch];
            let left = walk.at(hit.angle).cross(along.normalize().ok()?);
            Some(-walk.heading(hit.angle).dot(left))
        });
        let told = told.max_by(|a, b| a.abs().total_cmp(&b.abs()))?;
        Some(told > 0.0)
    }
}

/// Shares of an edge's way to begin halving it from.
///
/// A spline has them where its poles have come another 64th of their way, at
/// the knots there, so a sliver of its parameter that holds much of the curve
/// is not stepped over and thousands of short spans are not all looked at.
fn stops(edge: &OrientedPCurveEdge) -> Vec<f64> {
    let mut stops = vec![0.0];
    if let EdgeCurve::NurbsCurve(curve) = &edge.curve_3d {
        let (t0, t1) = edge.traversal_domain();
        let knots = passed_knots(curve, t0.min(t1), t0.max(t1));
        let shares = knots.map(|knot| (knot - t0) / (t1 - t0));
        stops.extend(shares.filter(|&share| share > 0.0 && share < 1.0));
        stops.compact_sort_unstable_by(f64::total_cmp);
        stops.dedup();
    }
    stops.push(1.0);
    stops
}

/// Knots between which the poles that bear on a part of a spline come a 64th
/// of their way.
fn passed_knots(curve: &NurbsCurve, low: f64, high: f64) -> impl Iterator<Item = f64> + '_ {
    let (poles, knots, degree) = (curve.control_points(), curve.knots(), curve.degree());
    let first = knots[1..poles.len()].partition_point(|&knot| knot <= low);
    let last = knots[..poles.len()].partition_point(|&knot| knot < high);
    let on = first.saturating_sub(degree)..last.saturating_sub(1);
    let step = |k: usize| (poles[k + 1] - poles[k]).length();
    let whole: f64 = on.clone().map(step).sum();
    let mut since = 0.0;
    let turned = on.filter(move |&k| {
        since += step(k);
        let far = since * 64.0 >= whole;
        if far {
            since = 0.0;
        }
        far
    });
    turned.map(move |k| knots[k + 1 + degree / 2])
}

/// A great circle walked from a point of the ball.
struct Walk {
    from: Vec3,
    ahead: Vec3,
    /// Square to both.
    across: Vec3,
}

/// Where a walk comes to a loop.
struct Hit {
    angle: f64,
    stretch: usize,
}

impl Walk {
    fn new(from: Vec3, ahead: Vec3) -> Option<Self> {
        let across = from.cross(ahead).normalize().ok()?;
        Some(Self {
            from,
            ahead: across.cross(from),
            across,
        })
    }

    fn at(&self, angle: f64) -> Vec3 {
        let (sin, cos) = angle.sin_cos();
        self.from * cos + self.ahead * sin
    }

    fn heading(&self, angle: f64) -> Vec3 {
        let (sin, cos) = angle.sin_cos();
        self.ahead * cos - self.from * sin
    }

    /// The first crossing with `rim` but for the one on the stretch `skip`.
    fn first_hit(&self, rim: &Rim<'_>, skip: Option<usize>) -> Option<Hit> {
        let side = |node: &Vec3| node.dot(self.across);
        let mut before = side(rim.nodes.first()?);
        let mut first: Option<Hit> = None;
        for (stretch, node) in rim.nodes[1..].iter().enumerate() {
            let after = side(node);
            let crossed = (before >= 0.0) != (after >= 0.0);
            if crossed && skip != Some(stretch) {
                let on = self.crossing(rim, stretch, before, after);
                let angle = on.dot(self.ahead).atan2(on.dot(self.from));
                let angle = angle.rem_euclid(std::f64::consts::TAU);
                if first.as_ref().is_none_or(|hit| angle < hit.angle) {
                    first = Some(Hit { angle, stretch });
                }
            }
            before = after;
        }
        first
    }

    /// Where the great circle crosses a stretch whose ends lie `before` and
    /// `after` off it, on the loop's own curve.
    fn crossing(&self, rim: &Rim<'_>, stretch: usize, before: f64, after: f64) -> Vec3 {
        let (mut low, mut high) = ((0.0_f64, before), (1.0_f64, after));
        let (start, end) = (rim.nodes[stretch], rim.nodes[stretch + 1]);
        let mut on = start + (end - start) * (before / (before - after));
        for _ in 0..24 {
            let share = (high.0 - low.0).mul_add(low.1 / (low.1 - high.1), low.0);
            let Some(next) = rim.at(stretch, share) else {
                break;
            };
            on = next;
            let off = next.dot(self.across);
            if off.abs() <= 1e-15 || !(share > low.0 && share < high.0) {
                break;
            }
            // The end that stays counts half (the Illinois rule), so both
            // close in on the crossing.
            if (off >= 0.0) == (low.1 >= 0.0) {
                low = (share, off);
                high.1 *= 0.5;
            } else {
                high = (share, off);
                low.1 *= 0.5;
            }
        }
        on
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::f64::consts::{FRAC_PI_2, TAU};

    use remus_math::curves::Circle3D;
    use remus_math::curves2d::{Curve2D, Line2D};
    use remus_math::nurbs::curve::NurbsCurve;
    use remus_math::vec::{Point2, Vec2};
    use remus_topology::Topology;

    use super::*;
    use crate::ds::Rank;

    const RADIUS: f64 = 5.0;

    /// The rim of the cap within `reach` of the direction `polar` off the
    /// ball's axis, begun `begin` round it and cut into `pieces`.
    fn rim(polar: f64, reach: f64, begin: f64, pieces: u32, on: bool) -> Vec<OrientedPCurveEdge> {
        let axis = Vec3::new(polar.sin(), 0.0, polar.cos());
        let middle = Point3::new(1.0, 2.0, 3.0) + axis * (RADIUS * reach.cos());
        let circle = Circle3D::new(middle, axis, RADIUS * reach.sin()).unwrap();
        let at = |k: u32| TAU.mul_add(f64::from(k) / f64::from(pieces), begin);
        let nowhere = Point2::new(0.0, 0.0);
        let mut wire: Vec<_> = (0..pieces)
            .map(|k| OrientedPCurveEdge {
                curve_3d: EdgeCurve::Circle(circle.clone()),
                trim: Some((at(k), at(k + 1))),
                pcurve: Curve2D::Line(Line2D::new(nowhere, Vec2::new(1.0, 0.0)).unwrap()),
                start_uv: nowhere,
                end_uv: nowhere,
                start_3d: circle.evaluate(at(k)),
                end_3d: circle.evaluate(at((k + 1) % pieces)),
                forward: true,
                source_edge_idx: None,
                pave_block_id: None,
                source_topo_edge: None,
            })
            .collect();
        if !on {
            wire.reverse();
            for edge in &mut wire {
                std::mem::swap(&mut edge.start_3d, &mut edge.end_3d);
                edge.forward = false;
            }
        }
        wire
    }

    fn ball() -> SphericalSurface {
        SphericalSurface::new(Point3::new(1.0, 2.0, 3.0), RADIUS).unwrap()
    }

    fn band(outer: Vec<OrientedPCurveEdge>, holes: Vec<Vec<OrientedPCurveEdge>>) -> SplitSubFace {
        SplitSubFace {
            surface: FaceSurface::Sphere(ball()),
            outer_wire: outer,
            inner_wires: holes,
            reversed: false,
            parent: remus_topology::test_utils::make_unit_square_face(&mut Topology::new()),
            rank: Rank::A,
            precomputed_interior: None,
        }
    }

    /// How far off the direction `polar` off the ball's axis a point lies.
    fn off(p: Point3, polar: f64) -> f64 {
        let d = (p - Point3::new(1.0, 2.0, 3.0)) * (1.0 / RADIUS);
        assert!((d.length() - 1.0).abs() < 1e-12);
        d.dot(Vec3::new(polar.sin(), 0.0, polar.cos())).acos()
    }

    /// Half a ball less a cap that leans round its pole, beside it or thinly
    /// along its edge: the point lies between the two rims, wherever they begin
    /// and whichever way the hole runs. An outer rim run the other way leaves
    /// the hole outside the face, and nothing is told.
    #[test]
    fn a_point_between_two_rims_is_on_neither_side_piece() {
        for (polar, reach) in [
            (0.0, 0.9),
            (0.4, 0.9),
            (0.6, 0.95),
            (0.9, 0.3),
            (0.02, 1.54),
            (0.0, 1.55),
        ] {
            for k in 0..8_u32 {
                let begin = 0.7 * f64::from(k);
                let pieces = [1, 4, 32][k as usize % 3];
                let half = |on| rim(0.0, FRAC_PI_2, begin, pieces, on);
                let cap = |on| rim(polar, reach, 1.0 - begin, 1 + k % 4, on);
                let way = k % 2 == 0;
                for (outer, hole, outside) in [
                    (half(true), cap(way), half(false)),
                    (cap(false), half(way), cap(true)),
                ] {
                    assert!(sphere_band_interior(&band(outside, vec![hole.clone()])).is_none());
                    let face = band(outer, vec![hole]);
                    let point = sphere_band_interior(&face).unwrap();
                    let least = 0.3 * (FRAC_PI_2 - polar - reach);
                    let (high, out) = (FRAC_PI_2 - off(point, 0.0), off(point, polar) - reach);
                    assert!(
                        high > least && out > least,
                        "{polar} {reach} {k}: {high} {out}"
                    );
                }
            }
        }
    }

    /// Three holes round a ball's equator, on a face of more than half of it.
    #[test]
    fn a_point_beside_several_holes_is_in_none() {
        let holes = [0.3, 1.5, 2.6];
        let face = band(
            rim(4.2, 0.5, 0.0, 3, false),
            holes
                .map(|polar| rim(polar, 0.45, polar, 2, false))
                .to_vec(),
        );
        let point = sphere_band_interior(&face).unwrap();
        assert!(off(point, 4.2) > 0.6);
        assert!(holes.iter().all(|&polar| off(point, polar) > 0.55));
    }

    /// The same rim as one spline of four quarters, all but the first of them
    /// within a sliver of its parameter, or each quarter crowded into one end of
    /// its own by its weights. The spline may run on for a long way past it.
    fn spline_rim(
        height: f64,
        knots: [f64; 3],
        heavy: f64,
        (back, on): (bool, bool),
    ) -> Vec<OrientedPCurveEdge> {
        let out = RADIUS.mul_add(RADIUS, -(height * height)).sqrt();
        let corners = [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (-1.0, 1.0)];
        let poles = (0..9_usize).map(|k| {
            let (x, y) = corners[k % 4];
            let out = if k % 8 < 4 { out } else { -out };
            Point3::new(1.0 + out * x, 2.0 + out * y, 3.0 + height)
        });
        let weights = (0..9_usize).map(|k| match k % 4 {
            0 => 1.0,
            2 => heavy,
            _ => (0.5 * heavy).sqrt(),
        });
        let (mut poles, mut weights): (Vec<_>, Vec<_>) = (poles.collect(), weights.collect());
        let mut knots = [vec![0.0; 3], knots.map(|t| [t; 2]).concat(), vec![1.0; 2]].concat();
        if on {
            poles.extend([1e3, 1e4].map(|far| Point3::new(1.0 + out, 2.0 + far, 3.0 + height)));
            weights.extend([1.0; 2]);
            knots.extend([2.0; 3]);
        } else {
            knots.push(1.0);
        }
        let curve = NurbsCurve::new(2, knots, poles, weights).unwrap();
        let mut wire = rim(0.0, (height / RADIUS).acos(), 0.0, 1, !back);
        wire[0].curve_3d = EdgeCurve::NurbsCurve(curve);
        wire[0].trim = Some((0.0, 1.0));
        wire
    }

    /// Points evenly spread in a spline's parameter miss most of such a rim.
    #[test]
    fn a_point_is_found_beside_a_rim_crowded_into_a_sliver_of_its_spline() {
        for knots in [
            [0.25, 0.5, 0.75],
            [0.999, 0.9993, 0.9996],
            [1e-9, 2e-9, 3e-9],
        ] {
            for heavy in [1.0, 1e8, 1e-8] {
                for back_and_on in [(false, false), (true, false), (false, true), (true, true)] {
                    let hole = spline_rim(3.0, knots, heavy, back_and_on);
                    let sphere = ball();
                    let ring = Rim::follow(&sphere, &hole).unwrap();
                    let steps = ring.nodes.windows(2).map(|w| (w[1] - w[0]).length());
                    assert!(steps.fold(0.0, f64::max) < 0.11 && ring.nodes.len() <= 129);
                    let face = band(rim(0.0, FRAC_PI_2, 0.3, 1, true), vec![hole]);
                    let point = sphere_band_interior(&face).unwrap();
                    let height = point.z() - 3.0;
                    assert!(height > 0.9 && height < 2.1, "{knots:?} {heavy}: {height}");
                }
            }
        }
    }

    /// A rim of thousands of edges is read by a stretch an edge, one of
    /// thousands of spline spans by how it turns, and as many walks are made.
    #[test]
    fn scaling_a_rim_is_followed_by_its_edges_and_its_turns() {
        let sphere = ball();
        for pieces in [1, 512, 4096] {
            let wire = rim(0.0, 0.9, 0.0, pieces, false);
            let ring = Rim::follow(&sphere, &wire).unwrap();
            assert!(ring.stretches.len() <= pieces.max(64) as usize);
            assert!(ring.spread(WALKS).count() <= WALKS);
        }
        for spans in [64, 2048, 8192] {
            let wire = dense_rim(0.86, spans);
            assert!(stops(&wire[0]).len() <= 66);
            let ring = Rim::follow(&sphere, &wire).unwrap();
            assert!(ring.stretches.len() <= 256, "{}", ring.stretches.len());
            let face = band(rim(0.0, FRAC_PI_2, 0.3, 1, true), vec![wire]);
            let point = sphere_band_interior(&face).unwrap();
            let beside = off(point, 0.0) - 0.5 * (0.86 + FRAC_PI_2);
            assert!(beside.abs() < 1e-9, "{spans}: {beside:e}");
        }
    }

    /// The rim of the cap within `reach` of the pole as one spline of `spans`
    /// equal arcs.
    fn dense_rim(reach: f64, spans: u32) -> Vec<OrientedPCurveEdge> {
        let half = 0.5 * TAU / f64::from(spans);
        let (out, height) = (RADIUS * reach.sin(), RADIUS * reach.cos());
        let (mut poles, mut weights, mut knots) = (Vec::new(), Vec::new(), vec![0.0; 3]);
        for k in 0..=2 * spans {
            let between = k % 2 == 1;
            let (sin, cos) = (half * f64::from(k)).sin_cos();
            let out = if between { out / half.cos() } else { out };
            poles.push(Point3::new(1.0 + out * cos, 2.0 + out * sin, 3.0 + height));
            weights.push(if between { half.cos() } else { 1.0 });
            if k > 0 && !between {
                knots.extend([f64::from(k); 2]);
            }
        }
        knots.push(f64::from(2 * spans));
        let curve = NurbsCurve::new(2, knots, poles, weights).unwrap();
        let mut wire = rim(0.0, reach, 0.0, 1, true);
        wire[0].curve_3d = EdgeCurve::NurbsCurve(curve);
        wire[0].trim = Some((0.0, f64::from(2 * spans)));
        wire
    }

    /// Bands as thin as a few hundredths of a degree, wherever their rims begin:
    /// a search over places spread on the ball found none of them, or read a
    /// point past a rim as one before it.
    #[test]
    fn a_point_is_found_in_a_thin_leaning_band() {
        // The outer cap's reach, where its rim begins and its pieces, and the
        // same of the hole and how far it leans.
        for (cap, hole) in [
            (
                (1.18, 0.034_385_570_725_405_05, 1),
                (0.002, 1.138, 3.143_896_673_375_565, 17),
            ),
            (
                (FRAC_PI_2, 4.141_950_592_267_456, 3),
                (0.002, 1.558_796_326_794_896_6, 0.472_842_043_038_781_4, 1),
            ),
            ((1.0, 0.2, 1), (1e-5, 0.999_98, 2.0, 5)),
        ] {
            let outer = rim(0.0, cap.0, cap.1, cap.2, true);
            let inner = rim(hole.0, hole.1, hole.2, hole.3, false);
            let point = sphere_band_interior(&band(outer, vec![inner])).unwrap();
            let (inside, outside) = (cap.0 - off(point, 0.0), off(point, hole.0) - hole.1);
            let widest = cap.0 + hole.0 - hole.1;
            assert!(
                inside.min(outside) > 0.4 * widest,
                "{inside} {outside} of {widest}"
            );
        }
    }

    /// A pinhole beside a wide hole is a point to keep clear of, no more.
    #[test]
    fn a_pinhole_does_not_hide_the_other_hole() {
        for reach in [2e-7, 1e-9, 3e-6, 1e-4] {
            let face = band(
                rim(0.0, FRAC_PI_2, 0.0, 1, true),
                vec![
                    rim(0.02, 1.54, 0.4, 1, false),
                    rim(-1.5, reach, 0.0, 1, false),
                ],
            );
            let point = sphere_band_interior(&face).unwrap();
            assert!(off(point, 0.02) > 1.54 + 0.02 && off(point, 0.0) < FRAC_PI_2 - 0.02);
        }
    }

    /// Random caps out of a random cap: every point told lies on the face, with
    /// at least a share of the room there is.
    #[test]
    fn points_of_random_bands_lie_on_them() {
        let mut seed = 5_u64;
        let mut next = |lo: f64, hi: f64| {
            seed = seed
                .wrapping_mul(0x5851_f42d_4c95_7f2d)
                .wrapping_add(0x1405_7b7e_f767_814f);
            let unit = f64::from(u32::try_from(seed >> 32).unwrap()) / f64::from(u32::MAX);
            (hi - lo).mul_add(unit, lo)
        };
        let mut bands = 0;
        for _ in 0..4000 {
            let reach = next(0.05, 3.0);
            // Holes one after the other along a meridian, a gap between each
            // and the next, first and last from the rim.
            let count = 1 + next(0.0, 3.0) as usize;
            let mut from = -reach;
            let mut holes = Vec::new();
            for _ in 0..count {
                let gap = 10.0_f64.powf(next(-5.0, -0.5));
                let wide = next(0.02, 1.2);
                if from + gap + 2.0 * wide > reach - 1e-5 {
                    break;
                }
                holes.push((from + gap + wide, wide));
                from += gap + 2.0 * wide;
            }
            // The outermost holes must not meet round the back either.
            if holes.is_empty() || 2.0 * reach + 0.3 > TAU {
                continue;
            }
            bands += 1;
            let pieces = [1, 2, 7][next(0.0, 2.999) as usize];
            let way = next(0.0, 1.0) > 0.5;
            let wires = holes
                .iter()
                .map(|&(polar, wide)| rim(polar, wide, next(0.0, TAU), pieces, way))
                .collect();
            let face = band(rim(0.0, reach, next(0.0, TAU), pieces, true), wires);
            let point = sphere_band_interior(&face).unwrap();
            let room = holes
                .iter()
                .map(|&(polar, wide)| off(point, polar) - wide)
                .fold(reach - off(point, 0.0), f64::min);
            assert!(room > 1e-6, "{room:e} of room: {reach} {holes:?}");
        }
        assert!(bands > 1500, "{bands}");
    }

    /// Rims that touch, a face with no hole, and one of no ball.
    #[test]
    fn a_face_with_no_room_or_no_hole_is_declined() {
        let half = rim(0.0, FRAC_PI_2, 0.0, 1, true);
        let same = band(half.clone(), vec![rim(0.0, FRAC_PI_2, 1.0, 1, false)]);
        assert!(sphere_band_interior(&same).is_none());
        assert!(sphere_band_interior(&band(half.clone(), vec![])).is_none());
        let mut flat = band(half, vec![rim(0.0, 0.5, 0.0, 1, false)]);
        flat.surface = FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        };
        assert!(sphere_band_interior(&flat).is_none());
    }
}
