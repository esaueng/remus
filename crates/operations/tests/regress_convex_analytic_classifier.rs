//! Regression: the convex analytic classifier on a cylinder under an
//! oblique cap, steep enough that the cylinder classifier does not read it
//! as a cap, built through the public plane split.
//!
//! The model is accepted only once the solid is proven inside every one of
//! its constraints, read on every edge. The oblique rim, an ellipse on the
//! cylinder, was once bounded by its centre's offset from the axis plus its
//! major semi-axis, which exceeds the radius, so the model was declined
//! although the rim lies on the cylinder. It is now read on the conic
//! itself. Cones between oblique planes, which neither the boolean engine
//! nor the split can cut yet, are covered from exact topology in
//! `remus-algo` (`classifier/analytic.rs`, `oblique_cone_tests`).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_algo::FaceClass;
use remus_algo::classifier::{
    AnalyticClassifier, classify_analytic, classify_point, try_build_analytic_classifier,
};
use remus_math::vec::{Point3, Vec3};
use remus_operations::primitives::make_cylinder;

const SCALES: [f64; 3] = [1e-3, 1.0, 1e3];

/// A cylinder of radius 2 standing on `z = 0`, cut by the plane
/// `z − 2x = 10`: its top rim is an ellipse of semi-axes `2√5` and 2.
#[test]
fn cylinder_under_an_oblique_cap() {
    for s in SCALES {
        let mut topo = remus_topology::Topology::new();
        let cylinder = make_cylinder(&mut topo, 2.0 * s, 20.0 * s).unwrap();
        let body = remus_operations::split::split(
            &mut topo,
            cylinder,
            Point3::new(0.0, 0.0, 10.0 * s),
            Vec3::new(-2.0, 0.0, 1.0),
        )
        .unwrap()
        .negative;
        assert!(
            matches!(
                try_build_analytic_classifier(&topo, body),
                Some(AnalyticClassifier::ConvexAnalytic { .. })
            ),
            "scale {s}: the convex model must be built"
        );
        for (p, want) in [
            ([0.0, 0.0, 5.0], FaceClass::Inside),
            ([1.5, 0.0, 12.0], FaceClass::Inside),
            ([-1.5, 0.0, 6.5], FaceClass::Inside),
            ([0.0, 0.0, 11.0], FaceClass::Outside),
            ([2.5, 0.0, 5.0], FaceClass::Outside),
            ([-1.5, 0.0, 7.5], FaceClass::Outside),
        ] {
            let point = Point3::new(p[0] * s, p[1] * s, p[2] * s);
            assert_eq!(
                classify_analytic(&topo, body, point),
                Some(want),
                "scale {s}: analytic {p:?}"
            );
            assert_eq!(
                classify_point(&topo, body, point).unwrap(),
                want,
                "scale {s}: {p:?}"
            );
        }
    }
}
