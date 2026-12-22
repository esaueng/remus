//! How far a stored edge reaches along a direction.
//!
//! A carrier that leans is told from a straight one by how far the lean
//! carries it over the faces it holds. An angle alone says nothing: 5e-11 is
//! rounding across a pin and a micron along a wall 2e4 long. Nor does the
//! distance to a stored origin, which may lie anywhere along an axis.

use std::f64::consts::PI;

use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};

/// The largest `|(p - on) . along|` over the points `p` of an edge: exact for
/// a line and a circular arc, `None` for any other curve.
pub(super) fn edge_reach(topo: &Topology, id: EdgeId, on: Point3, along: Vec3) -> Option<f64> {
    let edge = topo.edge(id).ok()?;
    let height = |p: Point3| (p - on).dot(along);
    let ends = [edge.start(), edge.end()].map(|v| topo.vertex(v).map(|v| height(v.point())));
    let [Ok(start), Ok(end)] = ends else {
        return None;
    };
    let reach = start.abs().max(end.abs());
    match edge.curve() {
        EdgeCurve::Line => Some(reach),
        EdgeCurve::Circle(circle) => {
            let (t0, t1) = edge.strict_domain().ok()?;
            let (low, high) = (t0.min(t1), t0.max(t1));
            // `height(centre) + swing cos(t - phase)`.
            let (a, b) = (circle.u_axis().dot(along), circle.v_axis().dot(along));
            let (middle, swing) = (height(circle.center()), circle.radius() * a.hypot(b));
            let phase = b.atan2(a);
            let mut turning = ((low - phase) / PI).ceil();
            let mut reach = reach;
            for t in [low, high] {
                reach = reach.max(swing.mul_add((t - phase).cos(), middle).abs());
            }
            // The first two turning points are its highest and its lowest.
            for _ in 0..2 {
                if phase + turning * PI <= high {
                    let side = if turning.rem_euclid(2.0) < 0.5 {
                        1.0
                    } else {
                        -1.0
                    };
                    reach = reach.max((middle + side * swing).abs());
                }
                turning += 1.0;
            }
            Some(reach)
        }
        EdgeCurve::NurbsCurve(_)
        | EdgeCurve::Ellipse(_)
        | EdgeCurve::Hyperbola(_)
        | EdgeCurve::Parabola(_) => None,
    }
}

/// How far the line through `on` along `direction` is from the one through
/// `origin` along the unit vector `e3`, at a height `z` over `origin`.
pub(super) fn drift(origin: Point3, e3: Vec3, on: Point3, direction: Vec3, z: f64) -> f64 {
    let from = on - origin;
    let run = (z - from.dot(e3)) / direction.dot(e3);
    let at = from + direction * run;
    (at - e3 * z).length()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::f64::consts::{FRAC_PI_2, TAU};

    use remus_math::curves::Circle3D;
    use remus_topology::edge::Edge;
    use remus_topology::vertex::Vertex;

    use super::*;

    #[test]
    fn an_arc_reaches_as_far_as_its_samples() {
        let circle = Circle3D::new(
            Point3::new(1.0, -2.0, 0.5),
            Vec3::new(0.3, -0.4, 1.0).normalize().unwrap(),
            3.0,
        )
        .unwrap();
        let on = Point3::new(0.2, 0.1, -0.3);
        for along in [Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.7, -0.2, 0.1)] {
            for start in [-4.0, -1.0, 0.0, 0.7, 2.0, 5.0] {
                for sweep in [0.01, 1.0, FRAC_PI_2, 3.0, 4.5, TAU, -0.8, -5.0] {
                    let mut topo = Topology::new();
                    let trim = (start, start + sweep);
                    let [a, b] = [trim.0, trim.1]
                        .map(|t| topo.add_vertex(Vertex::new(circle.evaluate(t), 1e-7)));
                    let mut edge = Edge::new(a, b, EdgeCurve::Circle(circle.clone()));
                    edge.set_trim(Some(trim));
                    let id = topo.add_edge(edge);
                    let reach = edge_reach(&topo, id, on, along).unwrap();
                    let sampled = (0..=4000)
                        .map(|i| {
                            let t = start + sweep * f64::from(i) / 4000.0;
                            (circle.evaluate(t) - on).dot(along).abs()
                        })
                        .fold(0.0, f64::max);
                    assert!(
                        (reach - sampled).abs() < 1e-5 && reach > sampled - 1e-12,
                        "{start} {sweep}: {reach}, sampled {sampled}"
                    );
                }
            }
        }
    }

    #[test]
    fn an_axis_is_read_at_the_height_asked_for() {
        let e3 = Vec3::new(0.0, 0.0, 1.0);
        let origin = Point3::new(1.0, 2.0, 3.0);
        let leaning = Vec3::new(2e-8, 0.0, 1.0).normalize().unwrap();
        // The stored point is 2e4 along the axis, 4e-4 off at its own height.
        let on = origin + leaning * 2e4;
        assert!(drift(origin, e3, on, leaning, 0.0) < 1e-11);
        assert!((drift(origin, e3, on, leaning, 4.0) - 8e-8).abs() < 1e-11);
        assert!((drift(origin, e3, on, leaning, 2e4) - 4e-4).abs() < 1e-11);
    }
}
