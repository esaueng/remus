//! Soundness and adversarial tests of the chart certificate.
//!
//! The enclosure tests sample spans densely and require every sample inside
//! the span's enclosure; the adversarial tests build exact curves whose
//! contacts fall between any fixed sampling (a near-tangent double crossing,
//! a seam excursion between samples, a rim touch) and require a decline,
//! next to near misses that must still certify.
#![allow(
    clippy::unwrap_used,
    clippy::cast_precision_loss,
    clippy::many_single_char_names
)]

use std::f64::consts::{FRAC_PI_2, FRAC_PI_6};

use remus_math::curves::{Circle3D, Ellipse3D};
use remus_math::nurbs::{NurbsCurve, interpolate};
use remus_math::surfaces::ToroidalSurface;

use super::super::chart_arrangement::{Authority, Piece};
use super::*;

const R: f64 = 10.0;
const MINOR: f64 = 2.0;

#[test]
fn long_knot_span_trimming_preserves_the_original_curve_endpoints() {
    let half = 0.1_f64;
    let end = 0.2_f64;
    let mu = 1e-12;
    let curve = NurbsCurve::new(
        2,
        vec![-1e12, -1e12, -1e12, 1.0, 1.0, 1.0],
        vec![
            Point3::new(12.0, 0.0, 0.0),
            Point3::new(12.0, 12.0 * half.tan(), 0.0),
            Point3::new(12.0 * end.cos(), 12.0 * end.sin(), 0.0),
        ],
        vec![1.0, half.cos() * mu, mu * mu],
    )
    .unwrap();
    let midpoint = Point3::new(12.0 * half.cos(), 12.0 * half.sin(), 0.0);
    assert!((curve.evaluate(0.0) - midpoint).length() < 1e-9);
    let map = plane_map();
    for (lo, hi) in [(0.0, 1.0), (0.0, 0.5), (0.5, 0.0)] {
        let mut nodes = Vec::new();
        let arc = edge(
            &mut nodes,
            &map,
            EdgeCurve::NurbsCurve(curve.clone()),
            lo,
            hi,
        );
        let pieces = piece_geoms(&map, &mut BezierCache::default(), &arc).unwrap();
        for (got, parameter) in [(pieces[0].start(), lo), (pieces.last().unwrap().end(), hi)] {
            let expected = map.local(curve.evaluate(parameter));
            let distance = got
                .into_iter()
                .zip(expected)
                .fold(0.0_f64, |d, (a, b)| d.hypot(a - b));
            assert!(
                distance < 1e-10,
                "trim ({lo},{hi}) endpoint moved by {distance:e}"
            );
        }
    }
}

#[test]
fn coincident_meridians_decline_within_the_pair_check_budget() {
    let map = torus_map();
    let mut nodes = Vec::new();
    let (curve, t0, t1) = meridian(0.1, 1.2);
    let (_, s0, s1) = meridian(0.3, 1.0);
    let a = edge(&mut nodes, &map, curve.clone(), t0, t1);
    let b = edge(&mut nodes, &map, curve, s0, s1);
    let mut pairs_left = 128;
    assert!(certify_with_pair_budget(&map, &[a, b], &nodes, &cfg(), &mut pairs_left).is_none());
    assert_eq!(
        pairs_left, 0,
        "the conflict scan must stop at its work limit"
    );
}

#[test]
fn homogeneous_trimming_preserves_a_low_weight_endpoint() {
    let weight = 1e8;
    let cps = vec![
        [100.0, 0.0, 0.0, 1.0],
        [100.0 * weight, 100.0 * weight, 0.0, weight],
        [0.0, 100.0, 0.0, 1.0],
    ];
    let t = 1.0 - 1e-9;
    // Independent positive Bernstein sum, rather than recursive de Casteljau.
    let basis = [(1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t), t * t];
    let expected_hom: [f64; 4] =
        std::array::from_fn(|k| basis.iter().zip(&cps).map(|(b, p)| b * p[k]).sum());
    let expected = dehom(expected_hom);
    let (left, right) = bez_split(&cps, t);
    for got in [
        dehom(*left.last().unwrap()),
        dehom(right[0]),
        bez_eval(&cps, t),
    ] {
        let distance = got
            .into_iter()
            .zip(expected)
            .fold(0.0_f64, |d, (a, b)| d.hypot(a - b));
        assert!(distance < 1e-10, "trim endpoint moved by {distance:e}");
    }
}

#[test]
fn compressed_knot_decomposition_cannot_certify_an_unchecked_curve_tail() {
    let curve = NurbsCurve::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1e-16, 6e-16, 1.0, 1.0, 1.0, 1.0],
        vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(5.0, 0.0, 0.0),
            Point3::new(5.0, 8.0, 0.0),
            Point3::new(5.0, 0.0, 0.0),
        ],
        vec![1.0; 6],
    )
    .unwrap();
    // Locate the real curve's transversal crossing independently of the
    // decomposition used by certification.
    let (mut lo, mut hi) = (0.4, 0.5);
    assert!(curve.evaluate(lo).x() < 4.5 && curve.evaluate(hi).x() > 4.5);
    for _ in 0..40 {
        let mid = 0.5 * (lo + hi);
        if curve.evaluate(mid).x() < 4.5 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    assert!((1.0..3.0).contains(&curve.evaluate(0.5 * (lo + hi)).y()));
    let map = plane_map();
    let mut nodes = Vec::new();
    let arc = edge(&mut nodes, &map, EdgeCurve::NurbsCurve(curve), 0.0, 1.0);
    let crossing = edge_between(
        &mut nodes,
        &map,
        EdgeCurve::Line,
        0.0,
        1.0,
        Point3::new(4.5, 1.0, 0.0),
        Point3::new(4.5, 3.0, 0.0),
    );
    assert!(certify(&map, &[arc, crossing], &nodes, &cfg()).is_none());
}

#[test]
fn a_tiny_parameter_tail_with_a_large_excursion_cannot_be_skipped() {
    // Positive rational weights compress a 2.9-unit excursion into the
    // final 1e-15 of the first span. Its start is within 3e-16 of the node;
    // endpoint agreement cannot replace an enclosure of the whole trim.
    let curve = NurbsCurve::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0],
        vec![
            Point3::new(0.0, -10.0, 0.0),
            Point3::new(-9.999_999_999_999_99, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(-1.0, 3.0, 0.0),
            Point3::new(-1.0, 6.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
        ],
        vec![
            1.0,
            1.001_600_474_254_403_4e30,
            1_000_799_917_193_443.5,
            1.0,
            1.0,
            1.0,
            1.0,
        ],
    )
    .unwrap();
    let map = plane_map();
    let mut nodes = Vec::new();
    let arc = edge_between(
        &mut nodes,
        &map,
        EdgeCurve::NurbsCurve(curve),
        1.0 - 1e-15,
        2.0,
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.0, 10.0, 0.0),
    );
    let crossing = edge_between(
        &mut nodes,
        &map,
        EdgeCurve::Line,
        0.0,
        1.0,
        Point3::new(1.0, -1.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
    );
    assert!(certify(&map, &[arc, crossing], &nodes, &cfg()).is_none());
}

/// A section that crosses a seam at its curve's own midpoint knot ends
/// there up to rounding: the crossing parameter can land one step past the
/// knot (0.5000000000000004 against a knot at 0.5000000000000003 on the
/// tool wall of the hole at x = 35 in #1739). The piece then reaches about
/// 1e-16 into the next span. With equal weights that sliver is the knot's
/// point to 1e-13 of the span, so the piece is its spans up to the knot and
/// the arrangement certifies.
#[test]
fn a_piece_ending_a_rounding_step_past_a_knot_ends_at_the_knot() {
    let knot = 0.5_f64;
    let curve = NurbsCurve::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, knot, 1.0, 1.0, 1.0, 1.0],
        vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 2.0, 0.0),
            Point3::new(3.0, 3.0, 0.0),
            Point3::new(5.0, 2.0, 0.0),
            Point3::new(6.0, 0.0, 0.0),
        ],
        vec![1.0; 5],
    )
    .unwrap();
    let after = f64::from_bits(knot.to_bits() + 1);
    let before = f64::from_bits(knot.to_bits() - 1);
    let map = plane_map();
    let at_knot = map.local(curve.evaluate(knot));
    let distance = |a: [f64; 3], b: [f64; 3]| {
        a.into_iter()
            .zip(b)
            .fold(0.0_f64, |d, (x, y)| d.hypot(x - y))
    };

    // Ending past the knot, starting short of it, and the first reversed.
    for (ta, tb, knot_is_end) in [
        (0.0, after, true),
        (before, 1.0, false),
        (after, 0.0, false),
    ] {
        let mut nodes = Vec::new();
        let piece = edge(
            &mut nodes,
            &map,
            EdgeCurve::NurbsCurve(curve.clone()),
            ta,
            tb,
        );
        let geoms = piece_geoms(&map, &mut BezierCache::default(), &piece);
        assert!(geoms.is_some(), "piece ({ta:e}, {tb:e}) must be covered");
        let geoms = geoms.unwrap();
        assert_eq!(geoms.len(), 1, "piece ({ta:e}, {tb:e}) is one span");
        let got = if knot_is_end {
            geoms[0].end()
        } else {
            geoms[0].start()
        };
        assert!(
            distance(got, at_knot) < 1e-12,
            "piece ({ta:e}, {tb:e}) must end at the knot's point"
        );
    }

    // Both halves of the curve, meeting at the computed parameter.
    let mut nodes = Vec::new();
    let first = edge(
        &mut nodes,
        &map,
        EdgeCurve::NurbsCurve(curve.clone()),
        0.0,
        after,
    );
    let second = edge(&mut nodes, &map, EdgeCurve::NurbsCurve(curve), after, 1.0);
    let second = GraphEdge {
        node_a: first.node_b,
        ..second
    };
    assert!(
        certify(&map, &[first, second], &nodes, &cfg()).is_some(),
        "two pieces meeting a rounding step past a knot must certify"
    );
}

/// On a curve of many short spans one rounding step past a knot is a larger
/// part of the next span, and still only rounding: the rim of a slotted hole,
/// 130 spans over a unit range, ended at `0.5000000000000001`.
#[test]
fn a_piece_of_many_spans_ending_a_rounding_step_past_a_knot_ends_at_the_knot() {
    let spans = 130;
    let mut knots = vec![0.0; 4];
    knots.extend((1..spans).map(|k| f64::from(k) / f64::from(spans)));
    knots.extend([1.0; 4]);
    let points = (0..spans + 3)
        .map(|k| {
            let x = f64::from(k) / f64::from(spans + 2);
            Point3::new(3.0 * x, x * (1.0 - x), 0.0)
        })
        .collect::<Vec<_>>();
    let weights = vec![1.0; points.len()];
    let curve = NurbsCurve::new(3, knots, points, weights).unwrap();
    let map = plane_map();
    let after = f64::from_bits(0.5_f64.to_bits() + 1);
    assert!((after - 0.5) * f64::from(spans) > SLIVER_FRACTION);
    let covered = |tb: f64| {
        let mut nodes = Vec::new();
        let piece = edge(
            &mut nodes,
            &map,
            EdgeCurve::NurbsCurve(curve.clone()),
            0.0,
            tb,
        );
        piece_geoms(&map, &mut BezierCache::default(), &piece).map(|g| g.len())
    };
    assert_eq!(covered(0.5), Some(65));
    assert_eq!(covered(after), Some(65));
    // A stretch longer than rounding is a piece of its own.
    assert_eq!(covered(0.5 + 1e-9), Some(66));
}

/// The floor of a slot met the rim of a hole at a knot of the rim, and the
/// crossing was placed 1.4e-11 past it: the rim's piece ends in a sliver from
/// the knot to the node, and the floor's ends at the knot. No refinement tells
/// the floor's end from the rim's last two spans. The sliver is part of the
/// miss between the rim and its node; a curve that runs on through it is not.
#[test]
fn a_sliver_past_a_knot_where_another_piece_ends_is_left_out() {
    let knot = 0.5_f64;
    let points = [(0.0, 0.0), (1.0, 2.0), (3.0, 3.0), (5.0, 2.0), (6.0, 0.0)];
    let curve = NurbsCurve::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, knot, 1.0, 1.0, 1.0, 1.0],
        points.map(|(x, y)| Point3::new(x, y, 0.0)).to_vec(),
        vec![1.0; 5],
    )
    .unwrap();
    let map = plane_map();
    let at_knot = curve.evaluate(knot);
    let up = Vec3::new(0.3, 1.0, 0.0);
    // The rest of the curve on either side of the knot, run either way.
    for (whole, past) in [(0.0, 2.5e-12), (1.0, -2.5e-12)] {
        let node = curve.evaluate(knot + past);
        let sliver = (node - at_knot).length();
        assert!(sliver > 1e-11 && sliver < 2e-11, "{sliver:e}");
        for (outward, stops) in [(true, true), (true, false), (false, true), (false, false)] {
            let mut nodes = Vec::new();
            let (ta, tb) = if outward {
                (knot + past, whole)
            } else {
                (whole, knot + past)
            };
            let rim = EdgeCurve::NurbsCurve(curve.clone());
            let rim = edge(&mut nodes, &map, rim, ta, tb);
            let end = if stops { at_knot } else { at_knot - up };
            let line = EdgeCurve::Line;
            let floor = edge_between(&mut nodes, &map, line, 0.0, 1.0, at_knot + up, end);
            let floor = GraphEdge {
                node_b: match (stops, outward) {
                    (true, true) => rim.node_a,
                    (true, false) => rim.node_b,
                    (false, _) => floor.node_b,
                },
                ..floor
            };
            assert_eq!(
                certify(&map, &[rim, floor], &nodes, &cfg()).is_some(),
                stops,
                "past {past:e}, outward {outward}"
            );
        }
    }
}

/// What a piece leaves out at its end is measured on the body. On a cylinder
/// the chart counts angles, and the stretch in which a curve turned back to
/// cross its neighbour a second time was once left out as a tenth of a
/// millionth of a turn, 0.00015 round a cylinder of radius 1000.
#[test]
fn a_second_crossing_near_a_node_is_left_out_by_its_distance_on_the_body() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let (x, up) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let axes = [x, Vec3::new(0.0, 1.0, 0.0), up];
    let map = ChartMap::Cylinder { origin, axes };
    // As the face charts set it for a tolerance of 1e-7.
    let merge = 1e-6;
    let mismatch_cap = 1e-9 + 2.0 * merge / std::f64::consts::FRAC_2_PI;
    let cfg = CertConfig {
        mismatch_cap,
        ball_cap: 100.0 * mismatch_cap,
        merge,
    };
    for radius in [1.0, 1000.0] {
        let ring = Circle3D::new_with_ref(origin, up, radius, x).unwrap();
        // Round the wide cylinder even the nearest is refused: the angle that
        // allows for it would hold a crossing 0.000002 from the node.
        let near = (1e-9, radius < 10.0);
        for (away, left_out) in [near, (1e-7, false), (1.5e-4, false)] {
            // Out of the node, back across the ring `away` from it, and down.
            let angle: f64 = away / radius;
            let at = |z: f64| Point3::new(radius * angle.cos(), radius * angle.sin(), z);
            let points = [ring.evaluate(0.0), at(away), at(-away), at(-2.0)];
            let knots = vec![0.0, 0.0, 0.25, 0.5, 1.0, 1.0];
            let rim = NurbsCurve::new(1, knots, points.to_vec(), vec![1.0; 4]).unwrap();
            let mut nodes = Vec::new();
            let rim = edge(&mut nodes, &map, EdgeCurve::NurbsCurve(rim), 0.0, 1.0);
            let ring = edge(&mut nodes, &map, EdgeCurve::Circle(ring.clone()), 0.0, 1.0);
            let ring = GraphEdge {
                node_a: rim.node_a,
                ..ring
            };
            assert_eq!(
                certify(&map, &[rim, ring], &nodes, &cfg).is_some(),
                left_out,
                "radius {radius}, {away:e} away"
            );
        }
    }
}

/// A curve that rises 3e-8 out of its node and then falls back across its
/// neighbour is let pass where that crossing is one point with the node. Round
/// a cylinder of radius 1000 it lies 0.00015 further on, however near the node
/// both curves start.
#[test]
fn a_left_out_stretch_hides_no_crossing_away_from_its_node() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let (x, up) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let axes = [x, Vec3::new(0.0, 1.0, 0.0), up];
    let map = ChartMap::Cylinder { origin, axes };
    let merge = 1e-6;
    let mismatch_cap = 1e-9 + 2.0 * merge / std::f64::consts::FRAC_2_PI;
    let cfg = CertConfig {
        mismatch_cap,
        ball_cap: 100.0 * mismatch_cap,
        merge,
    };
    for (radius, aside, passes) in [
        (1.0, 0.0, true),
        (1000.0, 0.0, false),
        // The node is a corner of the face that near their common start.
        (1000.0, 4e-7, false),
        (1000.0, 6e-7, false),
        (1000.0, 8e-7, false),
    ] {
        let ring = Circle3D::new_with_ref(origin, up, radius, x).unwrap();
        let at = |u: f64, z: f64| Point3::new(radius * u.cos(), radius * u.sin(), z);
        let points = vec![at(0.0, 0.0), at(0.0, 3e-8), at(1e-4, -2e-5)];
        let rim = NurbsCurve::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0], points, vec![1.0; 3]).unwrap();
        let mut nodes = Vec::new();
        let rim = edge(&mut nodes, &map, EdgeCurve::NurbsCurve(rim), 0.0, 1.0);
        let ring = edge(&mut nodes, &map, EdgeCurve::Circle(ring), 0.0, 0.1);
        let ring = GraphEdge {
            node_a: rim.node_a,
            ..ring
        };
        nodes[rim.node_a].uv = Point2::new(0.0, aside);
        nodes[rim.node_a].p3 = at(0.0, aside);
        assert_eq!(
            certify(&map, &[rim, ring], &nodes, &cfg).is_some(),
            passes,
            "radius {radius}, node {aside:e} aside"
        );
    }
}

/// A rim leaves its node 1e-8 round the wall before a knot, two thousandths of
/// a radian off a ring. Without that start it misses the node by more than two
/// curves so close together can bear; with it they are told apart.
#[test]
fn a_short_first_span_beside_a_neighbour_is_kept() {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let (x, up) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let axes = [x, Vec3::new(0.0, 1.0, 0.0), up];
    let map = ChartMap::Cylinder { origin, axes };
    let merge = 1e-6;
    let mismatch_cap = 1e-9 + 2.0 * merge / std::f64::consts::FRAC_2_PI;
    let cfg = CertConfig {
        mismatch_cap,
        ball_cap: 100.0 * mismatch_cap,
        merge,
    };
    // The wall's ellipse at z = 0.002 y, parted at y = 0.
    let (half, lean) = (0.05_f64, 0.002);
    let at = |u: f64, r: f64| Point3::new(r * u.cos(), r * u.sin(), lean * r * u.sin());
    let pole = 1.0 / half.cos();
    let points = vec![
        at(-2.0 * half, 1.0),
        at(-half, pole),
        at(0.0, 1.0),
        at(half, pole),
        at(2.0 * half, 1.0),
    ];
    let knots = vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
    let weights = vec![1.0, half.cos(), 1.0, half.cos(), 1.0];
    let rim = NurbsCurve::new(2, knots, points, weights).unwrap();
    let before = 0.5 - 5.002_083_6e-8;
    let start = rim.evaluate(before);
    assert!(start.y() < -9e-9 && start.y() > -1.1e-8, "{start:?}");
    let ring = Circle3D::new_with_ref(Point3::new(0.0, 0.0, start.z()), up, 1.0, x).unwrap();
    let [from, to] = [start.y().asin(), 2.0 * half];
    for from_node in [true, false] {
        let mut nodes = Vec::new();
        let run = |a: f64, b: f64| if from_node { (a, b) } else { (b, a) };
        let (ta, tb) = run(before, 1.0);
        let rim = edge(&mut nodes, &map, EdgeCurve::NurbsCurve(rim.clone()), ta, tb);
        let ring = edge(&mut nodes, &map, EdgeCurve::Circle(ring.clone()), from, to);
        let (corner, far) = if from_node {
            (rim.node_a, rim.node_b)
        } else {
            (rim.node_b, rim.node_a)
        };
        let ring = GraphEdge {
            node_a: corner,
            ..ring
        };
        let [low, high] = [ring.node_b, far].map(|n| nodes[n].p3);
        let wall = edge_between(&mut nodes, &map, EdgeCurve::Line, 0.0, 1.0, low, high);
        let wall = GraphEdge {
            node_a: ring.node_b,
            node_b: far,
            ..wall
        };
        assert!(
            certify(&map, &[rim, ring, wall], &nodes, &cfg).is_some(),
            "from the node: {from_node}"
        );
    }
}

/// The sliver rule bounds the weights as well as the fraction: a light end
/// beside a heavy control point can leave it within any fraction, and that
/// sliver is still refused.
#[test]
fn a_sliver_beside_a_heavy_control_point_is_not_skipped() {
    let fraction = 1e-16;
    let even = [[0.0, 0.0, 0.0, 1.0]; 4];
    assert!(sliver_stays_at_end(&even, 0, fraction));
    assert!(sliver_stays_at_end(&even, 3, fraction));
    let mut heavy = even;
    heavy[1][3] = 1e6;
    assert!(!sliver_stays_at_end(&heavy, 0, fraction));
    // Relative to the heaviest weight: scaling all of them changes nothing.
    let scaled = even.map(|c| [c[0], c[1], c[2], 1e-9]);
    assert!(sliver_stays_at_end(&scaled, 0, fraction));
    // A wide fraction never passes, whatever the caller's own bound.
    assert!(!sliver_stays_at_end(&even, 0, 1e-6));
}

fn torus() -> ToroidalSurface {
    ToroidalSurface::new(Point3::new(0.0, 0.0, 0.0), R, MINOR).unwrap()
}

fn torus_map() -> ChartMap {
    ChartMap::of_carrier(&ChartCarrier::Torus(torus()))
}

fn plane_map() -> ChartMap {
    ChartMap::Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        axes: [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ],
    }
}

fn cfg() -> CertConfig {
    CertConfig {
        mismatch_cap: 1e-9,
        ball_cap: 1e-7,
        merge: 1e-9,
    }
}

fn uv(map: &ChartMap, p: Point3) -> Point2 {
    let (u, v) = map.chart_raw(map.local(p)).unwrap();
    Point2::new(u, v)
}

/// A graph edge for `curve` over `[ta, tb]`, with a node at each end.
fn edge(nodes: &mut Vec<Node>, map: &ChartMap, curve: EdgeCurve, ta: f64, tb: f64) -> GraphEdge {
    let o = Point3::new(0.0, 0.0, 0.0);
    let pa = curve.evaluate_with_endpoints(ta, o, o);
    let pb = curve.evaluate_with_endpoints(tb, o, o);
    edge_between(nodes, map, curve, ta, tb, pa, pb)
}

fn edge_between(
    nodes: &mut Vec<Node>,
    map: &ChartMap,
    curve: EdgeCurve,
    ta: f64,
    tb: f64,
    pa: Point3,
    pb: Point3,
) -> GraphEdge {
    let mut add = |p: Point3| {
        nodes.push(Node {
            uv: uv(map, p),
            p3: p,
            authority: Authority::SectionEnd,
        });
        nodes.len() - 1
    };
    let (a, b) = (add(pa), add(pb));
    GraphEdge {
        piece: Piece {
            curve,
            t_a: ta,
            t_b: tb,
            p3_a: pa,
            p3_b: pb,
            auth_a: Authority::SectionEnd,
            auth_b: Authority::SectionEnd,
            poly: vec![nodes[a].uv, nodes[b].uv],
            pave_block_id: None,
            source_topo_edge: None,
            boundary: false,
        },
        node_a: a,
        node_b: b,
    }
}

/// The parallel circle of the torus at minor angle `v`.
fn parallel(v: f64) -> EdgeCurve {
    EdgeCurve::Circle(
        Circle3D::new_with_ref(
            Point3::new(0.0, 0.0, MINOR * v.sin()),
            Vec3::new(0.0, 0.0, 1.0),
            R + MINOR * v.cos(),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    )
}

/// The meridian circle of the torus at major angle 0, and its parameters at
/// minor angles `v0`, `v1`.
fn meridian(v0: f64, v1: f64) -> (EdgeCurve, f64, f64) {
    let c = Circle3D::new_with_ref(
        Point3::new(R, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        MINOR,
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let t0 = c.project(torus().evaluate(0.0, v0));
    let mut t1 = c.project(torus().evaluate(0.0, v1));
    // The short way round.
    t1 += TAU * ((t0 - t1) / TAU).round();
    (EdgeCurve::Circle(c), t0, t1)
}

/// A cubic NURBS through torus points `(u(s), v(s))` at the given `s`.
fn torus_section(f: impl Fn(f64) -> (f64, f64), ss: &[f64]) -> EdgeCurve {
    let t = torus();
    let pts: Vec<Point3> = ss
        .iter()
        .map(|&s| {
            let (u, v) = f(s);
            t.evaluate(u, v)
        })
        .collect();
    EdgeCurve::NurbsCurve(interpolate(&pts, 3).unwrap())
}

fn uniform(n: usize) -> Vec<f64> {
    (0..=n).map(|k| k as f64 / n as f64).collect()
}

// ---------------------------------------------------------------------------
// Enclosure soundness
// ---------------------------------------------------------------------------

/// Every dense sample of every certified span lies in its enclosure.
fn assert_enclosures_hold(map: &ChartMap, e: &GraphEdge) {
    let mut cache = BezierCache::default();
    let mut geoms = Vec::new();
    for g in piece_geoms(map, &mut cache, e).unwrap() {
        usable(map, g, 0, &mut geoms).unwrap();
    }
    // Refine further so narrow enclosures are exercised too.
    for _ in 0..3 {
        let mut next = Vec::new();
        for (g, d, _) in geoms {
            let (l, r) = g.split();
            usable(map, l, d + 1, &mut next).unwrap();
            usable(map, r, d + 1, &mut next).unwrap();
        }
        geoms = next;
    }
    let mut cur = map.unwrap_near(
        map.chart_raw(geoms[0].0.start()).unwrap(),
        Point2::new(0.0, 0.0),
    );
    for (g, _, cone) in &geoms {
        let end = map.unwrap_near(map.chart_raw(g.end()).unwrap(), cur);
        let poly = convex_hull(quad(cur, end, *cone).unwrap());
        for j in 0..=200 {
            let p = map.unwrap_near(map.chart_raw(g.at(f64::from(j) / 200.0)).unwrap(), cur);
            let d = polygon_distance(p, &poly);
            assert!(
                d <= 1e-12,
                "sample {j} of a span lies {d:e} outside its enclosure"
            );
        }
        cur = end;
    }
}

#[test]
fn enclosures_contain_conic_and_rational_spans_in_every_chart() {
    let cyl = remus_math::surfaces::CylindricalSurface::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        3.0,
    )
    .unwrap();
    let maps = [
        torus_map(),
        ChartMap::of_carrier(&ChartCarrier::Cylinder(cyl)),
        plane_map(),
    ];
    let tilted = Ellipse3D::new_with_ref(
        Point3::new(8.0, 1.0, 2.5),
        Vec3::new(0.3, 0.2, 1.0),
        2.0,
        1.2,
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let circle = Circle3D::new_with_ref(
        Point3::new(10.0, 0.0, 2.0),
        Vec3::new(0.1, 1.0, 0.2),
        0.8,
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    // A rational quadratic with strongly uneven positive weights.
    let rational = NurbsCurve::new(
        2,
        vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
        vec![
            Point3::new(11.0, -1.0, 2.7),
            Point3::new(12.0, 0.0, 4.0),
            Point3::new(11.0, 1.5, 2.9),
            Point3::new(10.0, 2.5, 2.0),
        ],
        vec![1.0, 40.0, 0.05, 1.0],
    )
    .unwrap();
    for map in &maps {
        let mut nodes = Vec::new();
        let curves = [
            (EdgeCurve::Ellipse(tilted.clone()), 0.3, 2.9),
            (EdgeCurve::Circle(circle.clone()), 2.0, -1.0),
            (EdgeCurve::NurbsCurve(rational.clone()), 0.05, 0.97),
            (EdgeCurve::NurbsCurve(rational.clone()), 0.9, 0.1),
        ];
        for (c, ta, tb) in curves {
            let e = edge(&mut nodes, map, c, ta, tb);
            assert_enclosures_hold(map, &e);
        }
    }
}

// ---------------------------------------------------------------------------
// Adversarial arrangements
// ---------------------------------------------------------------------------

/// The plane `z = 1 + (x − x*)` cuts the torus near the parallel
/// `v = π/6` (`z = 1`): for `x*` just under the parallel's radius it crosses
/// that parallel twice, `±0.004` rad apart around `u = 0`, in a lens
/// `7·10⁻⁵` mm deep. A 96-segment polyline of the section misses both
/// crossings in about a third of its sample phases; the certificate must
/// decline whatever the sampling.
fn near_tangent_pair(offset: f64) -> (ChartMap, Vec<Node>, Vec<GraphEdge>) {
    let map = torus_map();
    let rho = R + MINOR * FRAC_PI_6.cos();
    let x_star = rho + offset;
    let v_of = |u: f64| {
        let mut v = FRAC_PI_6;
        for _ in 0..80 {
            let g = MINOR * v.sin() - 1.0 - ((R + MINOR * v.cos()) * u.cos() - x_star);
            let dg = MINOR * v.cos() + MINOR * v.sin() * u.cos();
            v -= g / dg;
        }
        v
    };
    let mut nodes = Vec::new();
    let a = edge(&mut nodes, &map, parallel(FRAC_PI_6), -0.6, 0.6);
    let b = edge(
        &mut nodes,
        &map,
        torus_section(|s| (-0.6 + 1.2 * s, v_of(-0.6 + 1.2 * s)), &uniform(240)),
        0.0,
        1.0,
    );
    (map, nodes, vec![a, b])
}

#[test]
fn near_tangent_double_crossing_declines() {
    let (map, nodes, edges) = near_tangent_pair(-1e-4);
    // The exact section really crosses the parallel twice.
    let EdgeCurve::NurbsCurve(n) = &edges[1].piece.curve else {
        unreachable!()
    };
    let mut signs = Vec::new();
    for k in 0..=20_000 {
        let v = uv(&map, n.evaluate(f64::from(k) / 20_000.0)).y();
        let s = v > FRAC_PI_6;
        if signs.last() != Some(&s) {
            signs.push(s);
        }
    }
    assert_eq!(
        signs.len(),
        3,
        "the section dips across the parallel and back"
    );
    assert!(certify(&map, &edges, &nodes, &cfg()).is_none());
}

#[test]
fn near_tangent_clear_miss_certifies() {
    let (map, nodes, edges) = near_tangent_pair(1e-3);
    assert!(certify(&map, &edges, &nodes, &cfg()).is_some());
}

/// A seam meridian `u = 0` from `v = 0` to `v = π/2`, and a section at
/// `u ≈ 0.05` with a narrow bump towards the seam reaching `u = depth`.
/// The bump sits between the samples of a 512-sample sweep of the section.
fn seam_bump(depth: f64) -> (ChartMap, Vec<Node>, Vec<GraphEdge>) {
    let map = torus_map();
    let mut nodes = Vec::new();
    let (seam, t0, t1) = meridian(0.0, FRAC_PI_2);
    let seam = edge(&mut nodes, &map, seam, t0, t1);
    let centre = 255.5 / 512.0;
    let width = 2.5e-4;
    let u = move |s: f64| 0.05 - (0.05 - depth) * (-((s - centre) / width).powi(2)).exp();
    let mut ss = uniform(400);
    ss.extend((1..400).map(|k| centre - 8.0 * width + 16.0 * width * f64::from(k) / 400.0));
    ss.sort_by(f64::total_cmp);
    ss.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    let section = edge(
        &mut nodes,
        &map,
        torus_section(|s| (u(s), 0.2 + 1.0 * s), &ss),
        0.0,
        1.0,
    );
    (map, nodes, vec![seam, section])
}

#[test]
fn seam_excursion_between_samples_declines() {
    let (map, nodes, edges) = seam_bump(-2e-5);
    let EdgeCurve::NurbsCurve(n) = &edges[1].piece.curve else {
        unreachable!()
    };
    let u_at = |t: f64| uv(&map, n.evaluate(t)).x();
    // A 512-sample sweep sees no excursion; a dense one does.
    assert!((0..=512).all(|k| u_at(f64::from(k) / 512.0) > 0.0));
    assert!((0..=200_000).any(|k| u_at(f64::from(k) / 200_000.0) < 0.0));
    assert!(certify(&map, &edges, &nodes, &cfg()).is_none());
}

#[test]
fn seam_graze_declines_and_a_near_miss_certifies() {
    // Crossing the seam by 1e-8 rad: two crossings a few 1e-6 apart.
    let (map, nodes, edges) = seam_bump(-1e-8);
    let EdgeCurve::NurbsCurve(n) = &edges[1].piece.curve else {
        unreachable!()
    };
    assert!((0..=400_000).any(|k| uv(&map, n.evaluate(f64::from(k) / 400_000.0)).x() < 0.0));
    assert!(certify(&map, &edges, &nodes, &cfg()).is_none());
    let (map, nodes, edges) = seam_bump(2e-3);
    assert!(certify(&map, &edges, &nodes, &cfg()).is_some());
}

#[test]
fn rim_graze_without_a_node_declines() {
    // A rim parallel at v = 1.0 and a section rising to graze it: it pokes
    // 1e-6 rad over the rim for 3e-3 rad of u, between any coarse samples.
    let map = torus_map();
    let mut nodes = Vec::new();
    let rim = edge(&mut nodes, &map, parallel(1.0), -0.5, 0.5);
    let section = |gap: f64, nodes: &mut Vec<Node>| {
        edge(
            nodes,
            &map,
            torus_section(
                |s| {
                    let u = -0.4 + 0.8 * s;
                    (u, 1.0 - gap - 0.5 * u * u)
                },
                &uniform(200),
            ),
            0.0,
            1.0,
        )
    };
    let grazing = section(-1e-6, &mut nodes);
    let EdgeCurve::NurbsCurve(n) = &grazing.piece.curve else {
        unreachable!()
    };
    assert!((0..=100_000).any(|k| uv(&map, n.evaluate(f64::from(k) / 100_000.0)).y() > 1.0));
    assert!(certify(&map, &[rim.clone(), grazing], &nodes, &cfg()).is_none());
    let clear = section(1e-3, &mut nodes);
    assert!(certify(&map, &[rim, clear], &nodes, &cfg()).is_some());
}

/// A rational quadratic with a heavy middle weight: almost all of its
/// parameter range is spent near its ends, and its apex region is crossed in
/// a sliver of parameter. The certificate does not depend on the
/// parameterisation.
fn compressed(weight: f64) -> EdgeCurve {
    EdgeCurve::NurbsCurve(
        NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
            ],
            vec![1.0, weight, 1.0],
        )
        .unwrap(),
    )
}

#[test]
fn compressed_rational_spans_are_certified_exactly() {
    // Apex height w / (1 + w) = 0.98039 for w = 50.
    let map = plane_map();
    let bar = |y: f64, nodes: &mut Vec<Node>| {
        edge_between(
            nodes,
            &map,
            EdgeCurve::Line,
            0.0,
            1.0,
            Point3::new(0.9, y, 0.0),
            Point3::new(1.1, y, 0.0),
        )
    };
    let mut nodes = Vec::new();
    let arc = edge(&mut nodes, &map, compressed(50.0), 0.0, 1.0);
    let crossing = bar(0.975, &mut nodes);
    assert!(certify(&map, &[arc.clone(), crossing], &nodes, &cfg()).is_none());
    let above = bar(0.985, &mut nodes);
    assert!(certify(&map, &[arc, above], &nodes, &cfg()).is_some());
}

#[test]
fn non_positive_weights_are_outside_the_family() {
    let map = plane_map();
    for w in [0.0, -0.5] {
        let curve = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
            ],
            vec![1.0, w, 1.0],
        );
        let Ok(curve) = curve else {
            continue;
        };
        let mut nodes = Vec::new();
        let e = edge_between(
            &mut nodes,
            &map,
            EdgeCurve::NurbsCurve(curve),
            0.0,
            1.0,
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
        );
        assert!(certify(&map, &[e], &nodes, &cfg()).is_none());
    }
}

#[test]
fn pieces_leaving_a_node_tangentially_decline() {
    // Two arcs leaving both their nodes in the same directions: no sector
    // separates them, so their contact is not confined to the nodes.
    let map = plane_map();
    let mut nodes = Vec::new();
    let a = edge(&mut nodes, &map, compressed(1.0), 0.0, 1.0);
    let b = edge(&mut nodes, &map, compressed(2.0), 0.0, 1.0);
    let mut edges = vec![a, b];
    edges[1].node_a = edges[0].node_a;
    edges[1].node_b = edges[0].node_b;
    assert!(certify(&map, &edges, &nodes, &cfg()).is_none());
    // Different tangents at both ends: a certified lens.
    let mut nodes = Vec::new();
    let a = edge(&mut nodes, &map, compressed(1.0), 0.0, 1.0);
    let flat = edge_between(
        &mut nodes,
        &map,
        EdgeCurve::Line,
        0.0,
        1.0,
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
    );
    let mut edges = vec![a, flat];
    edges[1].node_a = edges[0].node_a;
    edges[1].node_b = edges[0].node_b;
    let cert = certify(&map, &edges, &nodes, &cfg()).unwrap();
    // The arc leaves its first node at 45°, the line at 0°.
    assert!((cert.edges[0].leave_a - std::f64::consts::FRAC_PI_4).abs() < 0.2);
    assert!(cert.edges[1].leave_a.abs() < 1e-6);
}
