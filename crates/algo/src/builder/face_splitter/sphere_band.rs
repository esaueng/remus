//! A point inside a ball face that has holes, for the classifier to ask about.

use remus_math::compact_sort::CompactSort;
use remus_math::surfaces::SphericalSurface;
use remus_math::vec::{Point2, Point3, Vec3};
use remus_topology::edge::EdgeCurve;
use remus_topology::face::FaceSurface;

use super::super::classify_2d::point_in_polygon_2d;
use super::super::pcurve_compute::evaluate_edge_at_t;
use super::super::plane_frame::PlaneFrame;
use super::super::split_types::{OrientedPCurveEdge, SplitSubFace};

/// A point of a ball face with holes, as far from its loops as a search over
/// the ball finds, or `None` where no point tried is clear of them. As many
/// points are tried however many edges the loops have.
///
/// The start of a hole's rim does not tell where the hole lies: a rim leaning
/// round the ball's pole starts anywhere between its lowest and its highest
/// latitude. Each loop is seen from a point of another one instead. From there
/// it goes round the side the face is not on, whichever way a hole runs.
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
    // A loop is read by more points where the face is too narrow for a few.
    [64, 512].into_iter().find_map(|points| {
        let wires = std::iter::once(&sub_face.outer_wire).chain(&sub_face.inner_wires);
        let rings: Vec<BallRing> = wires
            .map(|wire| BallRing::new(ball, wire, points))
            .collect::<Option<_>>()?;
        let outlines: Vec<_> = rings
            .iter()
            .enumerate()
            .map(|(i, ring)| ring.outline_from(&rings[usize::from(i == 0)]))
            .collect::<Option<_>>()?;
        let outer: &BallOutline = outlines.first()?;
        if !outer.has_the_viewer_on_its_left()
            || rings[2..].iter().any(|ring| outer.holds(ring.points[0]))
        {
            return None;
        }
        let mut best: Option<(f64, Vec3)> = None;
        for d in points_to_try(ball, &rings) {
            let Some(clear) = clearance(&rings, d) else {
                continue;
            };
            if best.is_none_or(|(most, _)| clear > most)
                && !outlines.iter().any(|outline| outline.holds(d))
            {
                best = Some((clear, d));
            }
        }
        best.map(|(_, d)| ball.center() + d * ball.radius())
    })
}

/// A loop on a ball as directions from its centre.
struct BallRing {
    points: Vec<Vec3>,
    /// The longest step from one point to the next.
    step: f64,
}

impl BallRing {
    /// Points along the loop with less than one part in `points` of a turn from
    /// each to the next.
    fn new(ball: &SphericalSurface, wire: &[OrientedPCurveEdge], points: u32) -> Option<Self> {
        let mut ring = Vec::with_capacity(wire.len());
        for edge in wire {
            follow(ball, edge, points, &mut ring)?;
        }
        let next = ring.iter().cycle().skip(1);
        let step = ring.iter().zip(next).map(|(a, b)| (*b - *a).length());
        let step = step.fold(0.0, f64::max);
        (step > 0.0 && step.is_finite()).then_some(Self { points: ring, step })
    }

    /// At most `count` of its points, spread along it.
    fn some(&self, count: usize) -> impl Iterator<Item = Vec3> + '_ {
        let every = self.points.len().div_ceil(count).max(1);
        self.points.iter().copied().step_by(every)
    }

    /// The distance from `d` to the nearest point.
    fn distance(&self, d: Vec3) -> f64 {
        let near = self.points.iter().map(|p| p.dot(d));
        (2.0 - 2.0 * near.fold(-1.0, f64::max)).max(0.0).sqrt()
    }

    /// Whether `d` is far enough from the loop to tell on which side of the
    /// curve between two of its points it lies.
    fn clears(&self, d: Vec3) -> bool {
        self.distance(d) > 0.6 * self.step
    }

    /// The loop as seen from the point of `other` farthest from it among a few,
    /// or `None` where even that one is too near it.
    fn outline_from(&self, other: &Self) -> Option<BallOutline> {
        let far = other.some(32).map(|p| (self.distance(p), p));
        let (_, from) = far.max_by(|a, b| a.0.total_cmp(&b.0))?;
        if !self.clears(from) {
            return None;
        }
        let frame = PlaneFrame::from_normal_and_point(from, Point3::new(0.0, 0.0, 0.0));
        let mut outline = BallOutline {
            from,
            across: (frame.u_axis(), from.cross(frame.u_axis())),
            polygon: Vec::with_capacity(self.points.len()),
        };
        for &p in &self.points {
            let at = outline.project(p)?;
            outline.polygon.push(at);
        }
        Some(outline)
    }
}

/// The directions along `edge` from the ball's centre, all but the last, close
/// enough together that the curve turns by less than one part in `points` of a
/// turn from each to the next; `None` where it cannot be followed.
///
/// It is halved by how it turns, not by its parameter: a spline may run most of
/// the way round within a sliver of that. No arc between two knots comes back
/// to where it began.
fn follow(
    ball: &SphericalSurface,
    edge: &OrientedPCurveEdge,
    points: u32,
    ring: &mut Vec<Vec3>,
) -> Option<()> {
    let (t0, t1) = edge.traversal_domain();
    let at = |t: f64| {
        let ends = (edge.start_3d, edge.end_3d);
        let point = evaluate_edge_at_t(&edge.curve_3d, ends.0, ends.1, (t0, t1), t);
        (point - ball.center()).normalize().ok()
    };
    let mut stops = vec![0.0];
    if let EdgeCurve::NurbsCurve(curve) = &edge.curve_3d {
        let inside = curve.knots().iter().map(|knot| (knot - t0) / (t1 - t0));
        stops.extend(inside.filter(|&t| t > 0.0 && t < 1.0));
        stops.compact_sort_unstable_by(f64::total_cmp);
        stops.dedup();
    }
    stops.push(1.0);
    // Two chords of an arc that turns by `x` are longer than the one across
    // them by `x²/32` of it.
    let most = (std::f64::consts::TAU / f64::from(points)).powi(2) / 32.0;
    let mut start = at(0.0)?;
    let mut left: Vec<(f64, f64, Vec3)> = Vec::new();
    for ends in stops.windows(2) {
        left.push((ends[0], ends[1], at(ends[1])?));
        while let Some((from, to, end)) = left.pop() {
            let half = 0.5 * (from + to);
            let middle = at(half)?;
            let (across, first, second) = (
                (end - start).length(),
                (middle - start).length(),
                (end - middle).length(),
            );
            let straight =
                first + second <= (1.0 + 1.1 * most) * across && first.max(second) <= 0.75 * across;
            if straight || first + second <= 1e-6 {
                ring.push(start);
                start = end;
            } else if half > from && half < to && left.len() < 64 {
                left.push((half, to, end));
                left.push((from, half, middle));
            } else {
                return None;
            }
        }
    }
    Some(())
}

/// Directions to look for a point of the face in: spread over the ball, and for
/// a narrow face halfway from some points of its outer loop to its holes.
fn points_to_try<'a>(
    ball: &SphericalSurface,
    rings: &'a [BallRing],
) -> impl Iterator<Item = Vec3> + 'a {
    let halfway = rings[0].some(64).filter_map(|p| {
        let all = rings[1..].iter().flat_map(|ring| &ring.points);
        let near = all.max_by(|a, b| a.dot(p).total_cmp(&b.dot(p)))?;
        (p + *near).normalize().ok()
    });
    ball_lattice(ball).chain(halfway)
}

/// A loop projected from a point of the ball onto the plane square to it: it
/// goes round the side that point is not on.
struct BallOutline {
    from: Vec3,
    across: (Vec3, Vec3),
    polygon: Vec<Point2>,
}

impl BallOutline {
    fn project(&self, d: Vec3) -> Option<Point2> {
        let height = 1.0 - d.dot(self.from);
        (height > 1e-12)
            .then(|| Point2::new(d.dot(self.across.0) / height, d.dot(self.across.1) / height))
    }

    /// Whether the loop has the point it is seen from on its left: it runs
    /// counter-clockwise from there.
    fn has_the_viewer_on_its_left(&self) -> bool {
        let next = self.polygon.iter().cycle().skip(1);
        let twice = |(a, b): (&Point2, &Point2)| a.x().mul_add(b.y(), -(a.y() * b.x()));
        self.polygon.iter().zip(next).map(twice).sum::<f64>() > 0.0
    }

    fn holds(&self, d: Vec3) -> bool {
        self.project(d)
            .is_some_and(|at| point_in_polygon_2d(at, &self.polygon))
    }
}

/// How far `d` is from the nearest point of the loops, or `None` where it is
/// too near one to tell on which side of the curve between two points it lies.
fn clearance(rings: &[BallRing], d: Vec3) -> Option<f64> {
    rings.iter().try_fold(f64::INFINITY, |least, ring| {
        ring.clears(d).then(|| least.min(ring.distance(d)))
    })
}

/// Directions spread evenly over a ball.
fn ball_lattice(ball: &SphericalSurface) -> impl Iterator<Item = Vec3> + use<> {
    const POINTS: u32 = 128;
    let golden = std::f64::consts::PI * (3.0 - 5.0_f64.sqrt());
    let (x, y, z) = (ball.x_axis(), ball.y_axis(), ball.z_axis());
    (0..POINTS).map(move |k| {
        let height = 1.0 - (2.0 * f64::from(k) + 1.0) / f64::from(POINTS);
        let (sin, cos) = (golden * f64::from(k)).sin_cos();
        let out = (1.0 - height * height).sqrt();
        x * (out * cos) + y * (out * sin) + z * height
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::f64::consts::{FRAC_PI_2, TAU};

    use remus_math::curves::Circle3D;
    use remus_math::curves2d::{Curve2D, Line2D};
    use remus_math::nurbs::curve::NurbsCurve;
    use remus_math::vec::Vec2;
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
    /// its own by its weights.
    fn spline_rim(height: f64, knots: [f64; 3], heavy: f64, back: bool) -> Vec<OrientedPCurveEdge> {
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
        let inner = knots.map(|t| [t; 2]).concat();
        let knots = [vec![0.0; 3], inner, vec![1.0; 3]].concat();
        let curve = NurbsCurve::new(2, knots, poles.collect(), weights.collect()).unwrap();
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
                for back in [false, true] {
                    let hole = spline_rim(3.0, knots, heavy, back);
                    let ring = BallRing::new(&ball(), &hole, 64).unwrap();
                    assert!(ring.step < 0.11 && ring.points.len() <= 128);
                    let face = band(rim(0.0, FRAC_PI_2, 0.3, 1, true), vec![hole]);
                    let point = sphere_band_interior(&face).unwrap();
                    let height = point.z() - 3.0;
                    assert!(height > 0.9 && height < 2.1, "{knots:?} {heavy}: {height}");
                }
            }
        }
    }

    /// A rim of thousands of edges is read by a point an edge, and no more
    /// places are tried for it.
    #[test]
    fn scaling_the_search_tries_as_many_points_for_a_rim_of_many_edges() {
        for pieces in [1, 512, 4096] {
            let rims = [
                rim(0.0, FRAC_PI_2, 0.0, pieces, true),
                rim(0.0, 0.9, 0.0, pieces, false),
            ];
            let rings = rims.map(|rim| BallRing::new(&ball(), &rim, 64).unwrap());
            assert!(rings[0].points.len() <= pieces.max(64) as usize);
            assert!(points_to_try(&ball(), &rings).count() <= 192);
            assert!(rings[0].some(32).count() <= 32);
        }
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
