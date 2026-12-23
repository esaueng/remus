//! The circle a rational spline edge runs along.
//!
//! A partial revolve stores its arcs as rational quadratics of one span. A
//! flat face bounded by one was read by the chords between a few samples of
//! it, so a ray through the sliver between chord and arc crossed the face
//! where there is none, or missed it. Read as the circle it is, the edge gets
//! the same exact correction as a native arc.

use remus_math::curves::Circle3D;
use remus_math::nurbs::curve::NurbsCurve;
use remus_math::tolerance::Tolerance;
use remus_math::vec::Vec3;

/// The least weight read, as a share of the largest: an arc's middle one is
/// the cosine of half its turn, the outer ones being alike.
const LEAST_WEIGHT: f64 = 1e-6;

/// The circle `curve` stays on to the linear tolerance, over its whole span,
/// in the plane square to the unit `normal`; `None` for a curve of another
/// degree or of several spans, for any other conic, and for one that leaves
/// that plane by more than the tolerance. The arc turns less than half way
/// round.
///
/// The plane is the face's own. An arc that hardly bends tells its plane only
/// to what its numbers round by over its bend, however well it lies in the
/// face it bounds.
pub(super) fn circle_of_span(curve: &NurbsCurve, normal: Vec3) -> Option<Circle3D> {
    let (&[p0, p1, p2], &[w0, w1, w2]) = (curve.control_points(), curve.weights()) else {
        return None;
    };
    let knots = curve.knots();
    let clamped = knots.len() == 6 && knots[2] <= knots[0] && knots[5] <= knots[3];
    // A common factor of the weights changes nothing, but their squares may
    // vanish with it.
    let most = w0.max(w1).max(w2);
    let [w0, w1, w2] = [w0, w1, w2].map(|weight| weight / most);
    let least = w0.min(w1).min(w2);
    if curve.degree() != 2 || !clamped || least.is_nan() || least <= LEAST_WEIGHT {
        return None;
    }
    // Run at another speed, any quadratic has two ends of weight one. Its
    // weight is then nowhere less than at an end or half way.
    let middle = w1 / (w0 * w2).sqrt();
    let least = middle.midpoint(1.0).min(1.0);
    // Everything is read from the first pole: a point between two poles rounds
    // by the arc's place, not by its size. How far the poles stand off a plane
    // of this normal, the middle one by its weight, as it lies far away from
    // an arc of nearly half a turn, bounds how far the curve does.
    let (corner, end) = (p1 - p0, p2 - p0);
    let (up, over) = (middle * corner.dot(normal), end.dot(normal));
    let spread = 0.0f64.max(up).max(over) - 0.0f64.min(up).min(over);
    // Seen along the normal, both ends are tangent to the circle, so its centre
    // lies across the middle of the chord from where the tangents meet. Taken
    // square to the chord, as the way there from the tangents' corner turns
    // with the least rounding, and levelled again, as the bend may be so small
    // that what is left of rounding would tip it.
    let level = |v: Vec3| v - normal * v.dot(normal);
    let (corner, end) = (level(corner), level(end));
    let half = end * 0.5;
    let rise = level((corner - half) - half * ((corner - half).dot(half) / half.dot(half)));
    let from_start = half - rise * (half.dot(half) / rise.dot(rise));
    let (a, b, c) = (-from_start, corner - from_start, end - from_start);
    let square = a.dot(a).midpoint(c.dot(c));
    let radius = square.sqrt();
    let centre = p0 + from_start;
    // The tolerance, less what the numbers read here round by: an arc that
    // hardly bends has a circle too large to tell.
    let size = [(centre, 1.0), (p0, 1.0), (p1, middle), (p2, 1.0)]
        .iter()
        .flat_map(|(p, share)| [p.x(), p.y(), p.z()].map(|x| (x * share).abs()))
        .fold(radius, f64::max);
    let linear = Tolerance::default().linear;
    let within = 64.0f64.mul_add(-(f64::EPSILON * size), linear);
    // A face states its normal to about 1e-9.
    if spread.is_nan() || spread > 2.0f64.mul_add(linear, 1e-9 * end.length()) {
        return None;
    }
    // `(|curve - centre|² - radius²) · weight²` in Bernstein form: nowhere
    // larger than its largest coefficient.
    let off = [
        a.dot(a) - square,
        middle * (a.dot(b) - square),
        (2.0 * middle * middle * (b.dot(b) - square) + (a.dot(c) - square)) / 3.0,
        middle * (b.dot(c) - square),
        c.dot(c) - square,
    ];
    let bound = within * radius * least * least;
    if off.iter().all(|value| value.abs() <= bound) {
        Circle3D::new(centre, normal, radius).ok()
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use remus_math::vec::Point3;

    const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

    /// A quadratic over `turn` radians about `centre`, half as high as wide by
    /// `squash`, with its middle weight and its outer weights scaled.
    fn arc(centre: Point3, radius: f64, turn: f64, squash: f64, middle: f64) -> NurbsCurve {
        let at = |angle: f64, radius: f64| {
            let (sin, cos) = angle.sin_cos();
            Point3::new(
                radius.mul_add(cos, centre.x()),
                (radius * squash).mul_add(sin, centre.y()),
                centre.z(),
            )
        };
        let half = (turn / 2.0).cos();
        NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![
                at(0.3, radius),
                at(0.3 + turn / 2.0, radius / half),
                at(0.3 + turn, radius),
            ],
            vec![1.0, half * middle, 1.0],
        )
        .unwrap()
    }

    #[test]
    fn an_arc_is_read_as_its_circle() {
        for (centre, radius) in [
            (Point3::new(0.0, 0.0, 0.0), 2.0),
            (Point3::new(40.0, -70.0, 25.0), 0.02),
            (Point3::new(-3e4, 2e4, 1e3), 600.0),
        ] {
            for turn in [0.05, 0.8, 1.6, 2.6] {
                let circle = circle_of_span(&arc(centre, radius, turn, 1.0, 1.0), Z).unwrap();
                assert!(
                    (circle.center() - centre).length() < 1e-7,
                    "{centre:?} {turn}"
                );
                assert!((circle.radius() - radius).abs() < 1e-7, "{centre:?} {turn}");
            }
        }
    }

    #[test]
    fn no_other_curve_is_read_as_a_circle() {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let round = arc(origin, 2.0, 1.2, 1.0, 1.0);
        assert!(circle_of_span(&round, Z).is_some());
        // An ellipse, and an arc whose middle is pulled in by 1e-5.
        assert!(circle_of_span(&arc(origin, 2.0, 1.2, 0.999, 1.0), Z).is_none());
        assert!(circle_of_span(&arc(origin, 2.0, 1.2, 1.0, 0.999_98), Z).is_none());
        let (poles, weights) = (round.control_points().to_vec(), round.weights().to_vec());
        // The same poles over a span that does not start at the first, and a
        // straight run.
        let open = vec![0.0, 0.5, 1.0, 2.0, 3.0, 4.0];
        let open = NurbsCurve::new(2, open, poles.clone(), weights.clone()).unwrap();
        assert!(circle_of_span(&open, Z).is_none());
        let middle = poles[0] + (poles[2] - poles[0]) * 0.5;
        let straight = vec![poles[0], middle, poles[2]];
        let straight = NurbsCurve::new(2, round.knots().to_vec(), straight, weights).unwrap();
        assert!(circle_of_span(&straight, Z).is_none());
        // Nor is one that leaves the plane by more than the tolerance.
        for (tilt, held) in [(5e-8, true), (3e-7, false)] {
            let normal = Vec3::new(tilt, 0.0, 1.0).normalize().unwrap();
            assert_eq!(circle_of_span(&round, normal).is_some(), held, "{tilt}");
        }
    }

    /// An arc that hardly bends is read as a circle it lies on, or not at all.
    #[test]
    fn a_shallow_arc_is_on_the_circle_it_is_read_as() {
        let knots = || vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let far = Point3::new(185.4, 0.0, 0.0);
        let poles = vec![
            Point3::new(-185.4, 0.0, 0.0),
            Point3::new(0.0, 2e-6, 0.0),
            far,
        ];
        let weights = vec![1.3, 1.275_161_425_531_408_5, 1.3];
        let curve = NurbsCurve::new(2, knots(), poles, weights).unwrap();
        assert!(circle_of_span(&curve, Z).is_none());

        let mut read = 0;
        for k in 0..240_u32 {
            let radius = 10.0_f64.powf(f64::from(k % 40) / 4.0 + 1.0);
            let chord = [0.01_f64, 1.0, 40.0][(k / 40 % 3) as usize].min(radius);
            let place = [0.0, 3e4][(k / 120) as usize];
            // Any plane, and the middle of the arc at the place.
            let turn = 0.7 * f64::from(k);
            let up = Vec3::new(turn.cos(), 0.6, turn.sin()).normalize().unwrap();
            let out = up.cross(Vec3::new(0.3, -0.5, 0.8)).normalize().unwrap();
            let along = up.cross(out);
            let half = (0.5 * chord / radius).asin();
            let middle = Point3::new(place, -place, 0.5 * place);
            let sink = 2.0 * (0.5 * half).sin().powi(2) * radius;
            let rise = (half.tan() * half.sin()).mul_add(radius, -sink);
            let end = |side: f64| middle + along * (side * 0.5 * chord) - out * sink;
            let poles = vec![end(-1.0), middle + out * rise, end(1.0)];
            let curve = NurbsCurve::new(2, knots(), poles, vec![1.0, half.cos(), 1.0]).unwrap();
            let Some(circle) = circle_of_span(&curve, up) else {
                // One that bends by less than the tolerance is a chord.
                let what = format!("radius {radius}, chord {chord}, at {place}");
                assert!(radius > 1e4 || sink < 1e-7, "{what}");
                continue;
            };
            read += 1;
            // Beside the arc's own middle, as numbers the size of the radius
            // would hide what they round by.
            for i in 0..=20 {
                let from = curve.evaluate(f64::from(i) / 20.0) - circle.center();
                let over = from.dot(circle.normal());
                let level = (from - circle.normal() * over).length();
                let off = over.hypot(level - circle.radius());
                assert!(
                    off <= 1.1e-7,
                    "radius {radius}, chord {chord}, at {place}: {off}"
                );
            }
        }
        assert!(read > 80, "{read}");

        // Bent by 1.2e-4 over 14 across, on a circle of 1e5, in any plane.
        let slant = Vec3::new(1.0, 1.0, 1.0).normalize().unwrap();
        let poles = vec![
            Point3::new(
                -5.626_883_212_235_043,
                1.951_344_231_141_433_7,
                3.675_538_981_093_609_4,
            ),
            Point3::new(
                0.001_326_394_691_545_83,
                -0.001_109_514_521_999_7,
                -0.000_216_880_169_546_13,
            ),
            Point3::new(
                5.629_675_239_312_917,
                -1.954_315_271_624_409_4,
                -3.675_359_967_688_507_4,
            ),
        ];
        let weights = vec![1.0, 0.999_999_997_55, 1.0];
        let curve = NurbsCurve::new(2, knots(), poles, weights).unwrap();
        let circle = circle_of_span(&curve, slant).unwrap();
        assert!((circle.radius() - 1e5).abs() < 1e-3);
        // One so large that what its numbers round by all but fills the
        // tolerance.
        let poles = vec![
            Point3::new(
                -127_612.735_693_253_58,
                274_274.812_918_602_5,
                -146_662.077_225_348_9,
            ),
            Point3::new(
                31_250.868_043_829_687,
                599.241_367_135_196_9,
                -31_850.109_410_964_884,
            ),
            Point3::new(
                167_610.735_693_253_58,
                -274_252.812_918_602_5,
                106_642.077_225_348_91,
            ),
        ];
        let weights = vec![1.0, 0.998_820_589_108_97, 1.0];
        let curve = NurbsCurve::new(2, knots(), poles, weights).unwrap();
        assert!(circle_of_span(&curve, slant).is_some());
        for k in 0..400_u32 {
            let turn = 0.7 * f64::from(k);
            let up = Vec3::new(turn.cos(), 0.6 * (0.3 * turn).cos(), turn.sin());
            let up = up.normalize().unwrap();
            let out = up.cross(Vec3::new(0.3, -0.5, 0.8)).normalize().unwrap();
            let along = up.cross(out);
            let half = 7e-5_f64.asin();
            let end = |side: f64| Point3::new(0.0, 0.0, 0.0) + along * (side * 7.0);
            let corner = Point3::new(0.0, 0.0, 0.0) + out * (7.0 * half.tan());
            let poles = vec![end(-1.0), corner, end(1.0)];
            let curve = NurbsCurve::new(2, knots(), poles, vec![1.0, half.cos(), 1.0]).unwrap();
            let circle = circle_of_span(&curve, up);
            let radius = circle.map(|circle| circle.radius());
            assert!(
                radius.is_some_and(|r| (r - 1e5).abs() < 1e-3),
                "{k}: {radius:?}"
            );
        }
    }

    /// An arc close to half a turn has a middle pole far away and of little
    /// weight, and stays a circle's.
    #[test]
    fn an_arc_of_nearly_half_a_turn_is_read_as_its_circle() {
        let knots = || vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let poles = vec![
            Point3::new(999.800_000_1, 1000.0002, 0.0),
            Point3::new(1000.0, 1200.0, 0.0),
            Point3::new(1_000.199_999_9, 1000.0002, 0.0),
        ];
        let curve = NurbsCurve::new(2, knots(), poles, vec![1.0, 0.001, 1.0]).unwrap();
        let circle = circle_of_span(&curve, Z).unwrap();
        assert!((circle.center() - Point3::new(1000.0, 1000.0, 0.0)).length() < 1e-7);
        assert!((circle.radius() - 0.2).abs() < 1e-7);

        for weight in [0.3_f64, 1e-2, 1e-3, 1e-4, 2e-6] {
            for radius in [0.2, 5.0, 300.0] {
                for place in [0.0, 1e3, -4e4] {
                    // The same arc run evenly, and ever faster to one end.
                    for lean in [1.0, 0.05, 30.0] {
                        let what = format!("weight {weight}, radius {radius}, {place}, {lean}");
                        let centre = Point3::new(place, 0.5 * place, -place);
                        let half = weight.acos();
                        let (sin, cos) = 0.4_f64.sin_cos();
                        let along = Vec3::new(cos, sin, 0.0);
                        let up = Vec3::new(-0.6 * sin, 0.6 * cos, 0.8);
                        let end = along * (radius * half.sin());
                        let foot = centre + up * (radius * weight);
                        let poles = vec![foot - end, centre + up * (radius / weight), foot + end];
                        let weights = vec![1.0, weight * lean, lean * lean];
                        let curve = NurbsCurve::new(2, knots(), poles, weights).unwrap();
                        let least = weight * lean / 1.0_f64.max(lean * lean);
                        let normal = up.cross(along);
                        let Some(circle) = circle_of_span(&curve, normal) else {
                            assert!(least <= LEAST_WEIGHT, "{what}");
                            continue;
                        };
                        assert!((circle.center() - centre).length() < 1e-7, "{what}");
                        assert!((circle.radius() - radius).abs() < 1e-7, "{what}");
                    }
                }
            }
        }
        // Pulled off its circle by 3e-6 in the middle, it is no circle's.
        let poles = vec![
            Point3::new(-0.2, 0.0002, 0.0),
            Point3::new(0.0, 200.0, 0.0),
            Point3::new(0.2, 0.0002, 0.0),
        ];
        let curve = NurbsCurve::new(2, knots(), poles, vec![1.0, 0.001_015, 1.0]).unwrap();
        assert!(circle_of_span(&curve, Z).is_none());
    }

    /// A small arc far out is read in the plane its poles lie in.
    #[test]
    fn a_small_arc_far_out_is_read_in_the_plane_of_its_poles() {
        let knots = || vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let out = Vec3::new(1.0, 1.0, 1.0).normalize().unwrap();
        let poles = vec![
            Point3::new(10_000.0, 10_000.0, 10_000.0),
            Point3::new(
                10_000.001_501_575_754,
                10_000.001_226_908_353,
                9_999.997_271_515_893,
            ),
            Point3::new(
                10_000.002_728_484_107,
                10_000.002_728_484_107,
                9_999.994_543_031_786,
            ),
        ];
        let weights = vec![1.0, 0.998_315_303_901_526_3, 1.0];
        let curve = NurbsCurve::new(2, knots(), poles, weights).unwrap();
        assert!(circle_of_span(&curve, out).is_some());

        // Poles exactly in the plane `x + y + z = 3 place`, on a grid the
        // numbers there hold.
        let across = Vec3::new(1.0, -1.0, 0.0).normalize().unwrap();
        let up = out.cross(across);
        for place in [0.0, 1e4, -3e5] {
            let grid = if place == 0.0 {
                2.0_f64.powi(-44)
            } else {
                2.0_f64.powi(-34)
            };
            for chord in [0.007, 0.3, 40.0] {
                for half in [0.03_f64, 0.2, 0.9, 1.4] {
                    for k in 0..12 {
                        let (sin, cos) = (0.5 * f64::from(k)).sin_cos();
                        let along = (across * cos + up * sin) * chord;
                        let rise = (up * cos - across * sin) * (0.5 * chord * half.tan());
                        let at = |v: Vec3| {
                            let (x, y) =
                                ((v.x() / grid).round() * grid, (v.y() / grid).round() * grid);
                            Point3::new(place + x, place + y, place - (x + y))
                        };
                        let poles = vec![at(along * -0.5), at(rise), at(along * 0.5)];
                        let curve =
                            NurbsCurve::new(2, knots(), poles, vec![1.0, half.cos(), 1.0]).unwrap();
                        let circle = circle_of_span(&curve, out).unwrap();
                        let radius = 0.5 * chord / half.sin();
                        // The grid moves a pole by half a step, and the radius
                        // by that over the bend.
                        let slack = 8.0 * (grid + 1e-15 * radius) / half.sin().powi(2);
                        assert!(
                            (circle.radius() - radius).abs() < slack,
                            "{place} {chord} {half} {k}: {}",
                            circle.radius()
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn a_common_factor_of_the_weights_tells_nothing() {
        let origin = Point3::new(0.0, 0.0, 0.0);
        for factor in [1e-300, 1e-170, 1e-80, 1.0, 1e80, 1e170, 1e300] {
            for (squash, round) in [(1.0, true), (0.5, false)] {
                let curve = arc(origin, 2.0, 1.2, squash, 1.0);
                let weights = curve.weights().iter().map(|w| w * factor).collect();
                let (knots, poles) = (curve.knots().to_vec(), curve.control_points().to_vec());
                let curve = NurbsCurve::new(2, knots, poles, weights).unwrap();
                assert_eq!(circle_of_span(&curve, Z).is_some(), round, "{factor:e}");
            }
        }
    }
}
