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

/// The least weight read, as a share of the largest: an arc's middle one is
/// the cosine of half its turn, the outer ones being alike.
const LEAST_WEIGHT: f64 = 1e-6;

/// The circle `curve` stays on to the linear tolerance, over its whole span;
/// `None` for a curve of another degree or of several spans, and for any
/// other conic. The arc turns less than half way round.
pub(super) fn circle_of_span(curve: &NurbsCurve) -> Option<Circle3D> {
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
    // Both ends are tangent to the circle, so its centre lies past the middle
    // of the chord as seen from where the tangents meet.
    let (first, second) = (p1 - p0, p2 - p1);
    let middle = p0 + (p2 - p0) * 0.5 - p1;
    let side = first.dot(first).midpoint(second.dot(second));
    let centre = p1 + middle * (side / middle.dot(middle));
    let (a, b, c) = (p0 - centre, p1 - centre, p2 - centre);
    let square = a.dot(a).midpoint(c.dot(c));
    let radius = square.sqrt();
    // `(|curve - centre|² - radius²) · weight²` in Bernstein form: nowhere
    // larger than its largest coefficient, while the weight is nowhere less
    // than the least of the three.
    let off = [
        w0 * w0 * (a.dot(a) - square),
        w0 * w1 * (a.dot(b) - square),
        (2.0 * w1 * w1 * (b.dot(b) - square) + w0 * w2 * (a.dot(c) - square)) / 3.0,
        w1 * w2 * (b.dot(c) - square),
        w2 * w2 * (c.dot(c) - square),
    ];
    let bound = Tolerance::default().linear * radius * least * least;
    if off.iter().all(|value| value.abs() <= bound) {
        Circle3D::new(centre, first.cross(second), radius).ok()
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use remus_math::vec::Point3;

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
                let circle = circle_of_span(&arc(centre, radius, turn, 1.0, 1.0)).unwrap();
                assert!(
                    (circle.center() - centre).length() < 1e-7,
                    "{centre:?} {turn}"
                );
                assert!((circle.radius() - radius).abs() < 1e-7, "{centre:?} {turn}");
                assert!(circle.normal().z() > 1.0 - 1e-9, "{centre:?} {turn}");
            }
        }
    }

    #[test]
    fn no_other_curve_is_read_as_a_circle() {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let round = arc(origin, 2.0, 1.2, 1.0, 1.0);
        assert!(circle_of_span(&round).is_some());
        // An ellipse, and an arc whose middle is pulled in by 1e-5.
        assert!(circle_of_span(&arc(origin, 2.0, 1.2, 0.999, 1.0)).is_none());
        assert!(circle_of_span(&arc(origin, 2.0, 1.2, 1.0, 0.999_98)).is_none());
        let (poles, weights) = (round.control_points().to_vec(), round.weights().to_vec());
        // The same poles over a span that does not start at the first, and a
        // straight run.
        let open = vec![0.0, 0.5, 1.0, 2.0, 3.0, 4.0];
        let open = NurbsCurve::new(2, open, poles.clone(), weights.clone()).unwrap();
        assert!(circle_of_span(&open).is_none());
        let middle = poles[0] + (poles[2] - poles[0]) * 0.5;
        let straight = vec![poles[0], middle, poles[2]];
        let straight = NurbsCurve::new(2, round.knots().to_vec(), straight, weights).unwrap();
        assert!(circle_of_span(&straight).is_none());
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
                assert_eq!(circle_of_span(&curve).is_some(), round, "{factor:e}");
            }
        }
    }
}
