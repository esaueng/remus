//! A rim band against a wall boundary read on its NURBS trim (#2129 recheck):
//! a trim ending a few roundings short of a knot and a carrier running on
//! past the trim over a span far narrower than the trim's own reading.
//!
//! The wall is an R8 cylinder with its rim at `z = 45`, and its cutout a
//! quadratic NURBS whose parameter has a cluster of three spans `λ` wide
//! about `t = 1`. The middle span reaches `z = 41.4667` at four fifths of
//! the way along it, the cutout's highest point, while every other span,
//! and the trim's ends, stay lower. The trim starts (or, mirrored, ends)
//! `0.3715 λ` short of that span's end, so it holds the peak: a band
//! `3.65` deep reaches the cutout `3.5333` below the rim at every `λ`,
//! down to `λ = 2e-15`, where that gap is `7.42e-16` (a few units in the
//! last place of `t = 1`).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use super::*;
use remus_math::curves::Circle3D;
use remus_math::surfaces::CylindricalSurface;

/// Span widths: multiples of the spacing of `f64` at `t = 1`, so the three
/// spans are exactly equal and the peak is the closed form's. The first is
/// `1.998e-15`, with the trim's end `7.42e-16` from the knot.
const LAMBDAS: [f64; 6] = [
    9.0 * f64::EPSILON,
    18.0 * f64::EPSILON,
    4503.0 * f64::EPSILON,
    1.0 / 1_073_741_824.0,
    1.0 / 1024.0,
    0.25,
];

/// The rim's level.
const RIM: f64 = 45.0;
/// The band's depth below the rim.
const BAND: f64 = 3.65;
/// The cutout's highest point: the middle span's Bézier levels are
/// `34, 130/3, 41`, highest at `s = 0.8`.
const PEAK: f64 = 0.04 * 34.0 + 0.32 * (130.0 / 3.0) + 0.64 * 41.0;

/// The cutout's levels at its control points, the three tight spans'
/// Bézier levels being `(24⅔ + 130/3)/2`, `34 → 130/3 → 41` and `41 → 36`.
fn levels() -> [f64; 7] {
    [20.0, 20.0, 74.0 / 3.0, 130.0 / 3.0, 116.0 / 3.0, 36.0, 30.0]
}

/// The cutout's carrier with its spans `λ` wide about `t = 1`, mirrored
/// (`t → 2 − t`) when `mirrored`, and with a span `tail` wide appended at
/// its end when `tail > 0`, climbing `rise / 2` above it at its middle and
/// back down.
fn cutout(lambda: f64, mirrored: bool, tail: f64, rise: f64) -> NurbsCurve {
    lifted_cutout(lambda, mirrored, tail, rise, 0.0)
}

/// [`cutout`] raised by `lift`.
fn lifted_cutout(lambda: f64, mirrored: bool, tail: f64, rise: f64, lift: f64) -> NurbsCurve {
    let mut knots = vec![
        0.0,
        0.0,
        0.0,
        1.0,
        1.0 + lambda,
        1.0 + 2.0 * lambda,
        1.0 + 3.0 * lambda,
        2.0,
        2.0,
        2.0,
    ];
    let mut z = levels().to_vec();
    if mirrored {
        knots = knots.iter().rev().map(|&t| 2.0 - t).collect();
        z.reverse();
    }
    let mut points: Vec<Point3> = z
        .iter()
        .enumerate()
        .map(|(i, &z)| Point3::new(8.0, i as f64, z + lift))
        .collect();
    if tail > 0.0 {
        let end = knots[knots.len() - 1];
        knots.pop();
        knots.extend([end + tail; 3]);
        let last = points[points.len() - 1];
        points.extend([last + Vec3::new(0.0, 0.0, rise), last]);
    }
    let weights = vec![1.0; points.len()];
    NurbsCurve::new(2, knots, points, weights).unwrap()
}

/// The trim holding the peak: from `0.3715 λ` before the middle span's end
/// to the carrier's (original) end, or mirrored, from its start to
/// `0.3715 λ` after the middle span's start.
fn trim(lambda: f64, mirrored: bool) -> (f64, f64) {
    if mirrored {
        (0.0, (1.0 - 2.0 * lambda) + 0.3715 * lambda)
    } else {
        ((1.0 + 2.0 * lambda) - 0.3715 * lambda, 2.0)
    }
}

/// An R8 wall with its rim at `RIM` and one cutout of `curve` over `trim`,
/// closed by a line, as an inner wire. Returns the wall and its rim edge.
fn wall_with_cutout(topo: &mut Topology, curve: NurbsCurve, trim: (f64, f64)) -> (FaceId, EdgeId) {
    let circle = Circle3D::new_with_ref(
        Point3::new(0.0, 0.0, RIM),
        Vec3::new(0.0, 0.0, 1.0),
        8.0,
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let seam = topo.add_vertex(Vertex::new(Point3::new(8.0, 0.0, RIM), 1e-7));
    let rim = topo.add_edge(Edge::new(seam, seam, EdgeCurve::Circle(circle)));
    let outer = topo.add_wire(Wire::new(vec![OrientedEdge::new(rim, true)], true).unwrap());
    let start = topo.add_vertex(Vertex::new(curve.evaluate(trim.0), 1e-7));
    let end = topo.add_vertex(Vertex::new(curve.evaluate(trim.1), 1e-7));
    let mut spline = Edge::new(start, end, EdgeCurve::NurbsCurve(curve));
    spline.set_trim(Some(trim));
    let spline = topo.add_edge(spline);
    let line = topo.add_edge(Edge::new(end, start, EdgeCurve::Line));
    let inner = topo.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(spline, true),
                OrientedEdge::new(line, true),
            ],
            true,
        )
        .unwrap(),
    );
    let surface =
        CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 8.0).unwrap();
    let wall = topo.add_face(Face::new(
        outer,
        vec![inner],
        FaceSurface::Cylinder(surface),
    ));
    (wall, rim)
}

/// The depth below the rim at which the band meets the wall's cutout.
fn obstruction(curve: NurbsCurve, trim: (f64, f64)) -> Option<f64> {
    obstruction_within(curve, trim, BAND)
}

/// [`obstruction`] for a band `band` deep.
fn obstruction_within(curve: NurbsCurve, trim: (f64, f64), band: f64) -> Option<f64> {
    let mut topo = Topology::new();
    let (wall, rim) = wall_with_cutout(&mut topo, curve, trim);
    wall_band_obstruction(
        &topo,
        wall,
        &[rim],
        Point3::new(0.0, 0.0, RIM),
        Vec3::new(0.0, 0.0, 1.0),
        -band,
    )
    .unwrap()
}

/// The band meets the cutout at its peak, never deeper (an overstated
/// depth would let a round reach it), within the refinement's reading.
fn assert_peak(depth: Option<f64>, what: &str) {
    let depth = depth.unwrap_or_else(|| panic!("{what}: the band reads clear"));
    let truth = RIM - PEAK;
    assert!(
        depth <= truth + 1e-12 && depth > truth - 1e-6,
        "{what}: depth {depth}, the peak's {truth}"
    );
}

#[test]
fn a_trim_ending_a_few_roundings_short_of_a_knot_keeps_its_peak() {
    // The trim's ends stay clear of the band: only the peak reaches it.
    for lambda in LAMBDAS {
        for mirrored in [false, true] {
            let curve = cutout(lambda, mirrored, 0.0, 0.0);
            let trim = trim(lambda, mirrored);
            for t in [trim.0, trim.1] {
                assert!(
                    RIM - curve.evaluate(t).z() > BAND,
                    "λ {lambda}, mirrored {mirrored}: the trim's end at {t} is clear"
                );
            }
            assert_peak(
                obstruction(curve, trim),
                &format!("λ {lambda}, mirrored {mirrored}"),
            );
        }
    }
}

#[test]
fn the_reviewed_depth_inside_an_r1_45_band_and_its_clear_control() {
    // The recheck's numbers, reconstructed (not the reviewer's own input):
    // an R8 wall whose cutout peaks 1.34075 below the rim, met by a band
    // 1.45 deep, its trim starting about 7.43e-16 before the knot ending
    // the peak's span. The trim from the knot itself, past the peak, is
    // clear, as is the trim from a twentieth of a wide span before it.
    let depth = 1.34075;
    let lift = (RIM - PEAK) - depth;
    for lambda in [LAMBDAS[0], 0.25] {
        let curve = lifted_cutout(lambda, false, 0.0, 0.0, lift);
        let knot = 1.0 + 2.0 * lambda;
        let start = if lambda < 1e-9 {
            knot - 7.43e-16
        } else {
            knot - 0.3715 * lambda
        };
        if lambda < 1e-9 {
            let gap = knot - start;
            assert!((6e-16..8e-16).contains(&gap), "the stored gap {gap}");
        }
        for t in [start, 2.0] {
            assert!(RIM - curve.evaluate(t).z() > 1.45, "λ {lambda}: {t} clear");
        }
        let found = obstruction_within(curve.clone(), (start, 2.0), 1.45)
            .unwrap_or_else(|| panic!("λ {lambda}: the band reads clear"));
        assert!(
            found <= depth + 1e-12 && found > depth - 1e-6,
            "λ {lambda}: depth {found}"
        );
        for clear in [knot, knot - 0.05 * lambda] {
            assert_eq!(
                obstruction_within(curve.clone(), (clear, 2.0), 1.45),
                None,
                "λ {lambda}: the trim from {clear} misses the peak"
            );
        }
    }
}

#[test]
fn a_tiny_unused_span_past_the_trim_is_not_read() {
    // The carrier climbs 20 past the trim's end, over the rim, in a span
    // far shorter than the trim's rounding cut used to be.
    for tail in [5e-13, 1e-15, 1e-6, 1.0] {
        for lambda in [LAMBDAS[0], 0.25] {
            let curve = cutout(lambda, false, tail, 40.0);
            assert!(curve.evaluate(2.0 + 0.5 * tail).z() > RIM);
            assert_peak(
                obstruction(curve, trim(lambda, false)),
                &format!("tail {tail}, λ {lambda}"),
            );
        }
    }
}

#[test]
fn a_trim_reaching_into_the_unused_span_reads_what_it_holds() {
    // A trim running nine tenths of the tail span past the old end holds
    // the tail's peak over the rim, though both its ends stay clear: the
    // band is met at the rim.
    let tail = 5e-13;
    let curve = cutout(0.25, false, tail, 40.0);
    let trim = (trim(0.25, false).0, 2.0 + 0.9 * tail);
    assert!(RIM - curve.evaluate(trim.1).z() > BAND);
    let reach = obstruction(curve, trim).expect("the tail's climb reaches the band");
    assert!(reach.abs() < 1e-12, "{reach}");
}

/// A seeded generator for the differential check below.
struct Lcg(u64);

impl Lcg {
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }

    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.unit()
    }

    fn below(&mut self, n: usize) -> usize {
        ((self.unit() * n as f64) as usize).min(n - 1)
    }
}

#[test]
fn trimmed_bounds_hold_every_sample_and_stay_close() {
    // Rational curves of degree 1 to 4 with repeated knots and trims cut
    // anywhere, at a knot or a few units in the last place either side of
    // one: every sampled point of the trim lies within the bound, and the
    // bound is no looser than the refinement's reading plus the samples'
    // spacing.
    let mut rng = Lcg(0x2129_0000_7fa0_5d44);
    let axis = Vec3::new(0.3, -0.5, 0.8).normalize().unwrap();
    let origin = Point3::new(1.0, 2.0, -3.0);
    let level = |q: Point3| axis.dot(q - origin);
    let mut checked = 0;
    let mut near_knot = 0;
    for case in 0..400 {
        let p = 1 + rng.below(4);
        let n = p + 1 + rng.below(6);
        let mut interior: Vec<f64> = (0..n - p - 1).map(|_| rng.range(0.05, 0.95)).collect();
        interior.compact_sort_by(f64::total_cmp);
        // Repeat some knots, up to the degree.
        for k in 1..interior.len() {
            let previous = interior[k - 1];
            let run = interior[..k]
                .iter()
                .rev()
                .take_while(|t| t.total_cmp(&previous).is_eq())
                .count();
            if rng.unit() < 0.25 && run < p {
                interior[k] = previous;
            }
        }
        let mut knots = vec![0.0; p + 1];
        knots.extend(&interior);
        knots.extend(vec![1.0; p + 1]);
        let points: Vec<Point3> = (0..n)
            .map(|_| {
                Point3::new(
                    rng.range(-10.0, 10.0),
                    rng.range(-10.0, 10.0),
                    rng.range(-10.0, 10.0),
                )
            })
            .collect();
        let weights: Vec<f64> = (0..n).map(|_| rng.range(0.25, 4.0)).collect();
        let Ok(curve) = NurbsCurve::new(p, knots.clone(), points, weights) else {
            continue;
        };
        let end = |rng: &mut Lcg| {
            if rng.unit() < 0.5 {
                rng.unit()
            } else {
                let knot = knots[rng.below(knots.len())];
                let ulps = rng.below(9) as f64 - 4.0;
                (knot + ulps * f64::EPSILON).clamp(0.0, 1.0)
            }
        };
        let (a, b) = (end(&mut rng), end(&mut rng));
        let (a, b) = (a.min(b), a.max(b));
        if a >= b {
            continue;
        }
        let gap = |t: f64| {
            knots
                .iter()
                .map(|k| (k - t).abs())
                .filter(|&d| d > 0.0)
                .fold(f64::INFINITY, f64::min)
        };
        if gap(a).min(gap(b)) <= 4.0 * f64::EPSILON {
            near_knot += 1;
        }
        let (lo, hi) = nurbs_axial_bounds(&curve, (a, b), origin, axis, 1e-9)
            .unwrap_or_else(|| panic!("case {case}: no bound"));
        let mut samples: Vec<f64> = (0..=2000)
            .map(|k| a + (b - a) * f64::from(k) / 2000.0)
            .collect();
        samples.extend(knots.iter().filter(|&&t| a < t && t < b));
        samples.push(b);
        let (mut least, mut most) = (f64::INFINITY, f64::NEG_INFINITY);
        for t in samples {
            let value = level(curve.evaluate(t));
            least = least.min(value);
            most = most.max(value);
        }
        assert!(
            lo <= least && most <= hi,
            "case {case}: samples [{least}, {most}] outside the bound [{lo}, {hi}]"
        );
        assert!(
            least - lo < 1e-3 && hi - most < 1e-3,
            "case {case}: bound [{lo}, {hi}] loose about samples [{least}, {most}]"
        );
        checked += 1;
    }
    assert!(
        checked > 300 && near_knot > 50,
        "{checked} checked, {near_knot} near a knot"
    );
}

/// The blossom `f(lo^(p − m), hi^m)` of one span, point by point: one full
/// de Boor triangle per point, `p³/2` blends, the reading [`span_piece`]'s
/// two triangles replace.
fn span_piece_by_blossoms(curve: &NurbsCurve, j: usize, lo: f64, hi: f64) -> HomogeneousPiece {
    let p = curve.degree();
    let knots = curve.knots();
    let local: Vec<[f64; 4]> = (j - p..=j)
        .map(|i| {
            let (q, w) = (curve.control_points()[i], curve.weights()[i]);
            [w * q.x(), w * q.y(), w * q.z(), w]
        })
        .collect();
    (0..=p)
        .map(|m| {
            let mut d = local.clone();
            for r in 1..=p {
                let u = if r <= m { hi } else { lo };
                for l in (r..=p).rev() {
                    let (t0, t1) = (knots[j - p + l], knots[j + 1 + l - r]);
                    let alpha = ((u - t0) / (t1 - t0)).clamp(0.0, 1.0);
                    d[l] = mix(d[l - 1], d[l], alpha);
                }
            }
            d[p]
        })
        .collect()
}

#[test]
fn two_triangles_cut_the_span_the_blossoms_do() {
    // Every piece's points against the point-by-point blossoms, and its
    // ends on the curve, for degrees 1 to 7 and sub-intervals anywhere in
    // a span, a few units in the last place wide included.
    let mut rng = Lcg(0x2129_0000_0002);
    let mut pieces = 0;
    for _ in 0..300 {
        let p = 1 + rng.below(7);
        let n = p + 1 + rng.below(5);
        let mut interior: Vec<f64> = (0..n - p - 1).map(|_| rng.range(0.05, 0.95)).collect();
        interior.compact_sort_by(f64::total_cmp);
        let mut knots = vec![0.0; p + 1];
        knots.extend(&interior);
        knots.extend(vec![1.0; p + 1]);
        let points: Vec<Point3> = (0..n)
            .map(|_| {
                Point3::new(
                    rng.range(-5.0, 5.0),
                    rng.range(-5.0, 5.0),
                    rng.range(-5.0, 5.0),
                )
            })
            .collect();
        let weights: Vec<f64> = (0..n).map(|_| rng.range(0.25, 4.0)).collect();
        let curve = NurbsCurve::new(p, knots.clone(), points, weights).unwrap();
        for j in p..n {
            let (k0, k1) = (knots[j], knots[j + 1]);
            if k0 >= k1 {
                continue;
            }
            let (x, y) = (rng.range(k0, k1), rng.range(k0, k1));
            let (lo, hi) = if rng.unit() < 0.3 {
                (x, x + 4.0 * f64::EPSILON)
            } else {
                (x.min(y), x.max(y))
            };
            let (lo, hi) = (lo.max(k0), hi.min(k1));
            if lo >= hi {
                continue;
            }
            let fast = span_piece(&curve, j, lo, hi);
            let slow = span_piece_by_blossoms(&curve, j, lo, hi);
            for (f, g) in fast.iter().zip(&slow) {
                for k in 0..4 {
                    assert!(
                        (f[k] - g[k]).abs() <= 1e-11 * (1.0 + g[k].abs()),
                        "degree {p}, span {j}: {f:?} against {g:?}"
                    );
                }
            }
            for (q, t) in [(fast[0], lo), (fast[p], hi)] {
                let point = Point3::new(q[0] / q[3], q[1] / q[3], q[2] / q[3]);
                assert!((point - curve.evaluate(t)).length() < 1e-9);
            }
            pieces += 1;
        }
    }
    assert!(pieces > 500, "{pieces}");
}

/// A degree-`p` curve of `spans` equal spans over `[0, 1]`, its control
/// points on a slow helix about the `z` axis climbing from 0 to 1, one of
/// them raised to `peak`.
fn high_degree(p: usize, spans: usize, peak: f64) -> NurbsCurve {
    let n = p + spans;
    let mut knots = vec![0.0; p + 1];
    knots.extend((1..spans).map(|k| k as f64 / spans as f64));
    knots.extend(vec![1.0; p + 1]);
    let points: Vec<Point3> = (0..n)
        .map(|i| {
            let t = i as f64 / (n - 1) as f64;
            let z = if i == n / 2 { peak } else { t };
            Point3::new(8.0 * (3.0 * t).cos(), 8.0 * (3.0 * t).sin(), z)
        })
        .collect();
    NurbsCurve::new(p, knots, points, vec![1.0; n]).unwrap()
}

#[test]
fn a_degree_1024_curve_is_read_within_the_work_limit() {
    // One Bézier of degree 1024 (1025 points): cut out in two triangles
    // (about a million blends) and halved only while the limit lasts, its
    // samples within the bound. Five such spans would cost past the limit
    // to cut out: none is cut, and the caller reads the whole hull.
    let axis = Vec3::new(0.0, 0.0, 1.0);
    let origin = Point3::new(0.0, 0.0, 0.0);
    let curve = high_degree(1024, 1, 0.5);
    let (lo, hi) = nurbs_axial_bounds(&curve, (0.1, 0.9), origin, axis, 1e-9).unwrap();
    let spent = NURBS_REACH_SPENT.with(std::cell::Cell::get);
    assert!(spent <= NURBS_REACH_WORK, "{spent}");
    assert!(spent > 1024 * 1025, "the piece was cut out: {spent}");
    for k in 0..=32 {
        let z = curve.evaluate(0.1 + 0.8 * f64::from(k) / 32.0).z();
        assert!(lo <= z && z <= hi, "{z} outside [{lo}, {hi}]");
    }

    let curve = high_degree(1024, 5, 0.5);
    assert_eq!(
        nurbs_axial_bounds(&curve, (0.1, 0.9), origin, axis, 1e-9),
        None
    );
    let spent = NURBS_REACH_SPENT.with(std::cell::Cell::get);
    assert_eq!(spent, NURBS_REACH_WORK + 1, "refused before any blend");
}

#[test]
fn a_degree_1024_cutout_past_the_limit_is_read_by_its_hull() {
    // Through the wall: a cutout of five degree-1024 spans, its control
    // points on the wall well below the band but for one 2 below the rim,
    // is read by its whole control hull, so the band, 3.65 deep, meets it
    // there, never deeper. Within the limit (one span), its trimmed
    // reading is the curve's own: the raised point's pull on a curve of
    // degree 1024 is far below the band, which is clear.
    let curve = high_degree(1024, 5, RIM - 2.0);
    let depth = obstruction(curve, (0.1, 0.9)).expect("the hull reaches the band");
    assert!((depth - 2.0).abs() < 1e-9, "{depth}");
    let curve = high_degree(1024, 1, RIM - 2.0);
    assert_eq!(obstruction(curve, (0.1, 0.9)), None);
}
