//! Two equal ring tori, 8.5 apart. The shared section lies in their
//! midplane. On either torus the part beyond that plane is inside the
//! other one. In particular a point inside both must be outside both
//! cuts, even if a ray exits through the narrow strip between the fitted
//! section and a chord of the sampled trim.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_check::classify::{
    ClassifyOptions, PointClassification, PreparedFaceTrim, PreparedSolid, classify_point,
    surface_point_in_face,
};
use remus_math::{
    context::{FallbackPolicy, OperationContext},
    mat::Mat4,
    vec::Point3,
};
use remus_operations::{
    boolean::{BooleanOp, boolean_with_context},
    primitives::make_torus,
    transform::transform_solid,
};
use remus_topology::{Topology, explorer::solid_faces, face::FaceSurface};

#[test]
fn torus_cut_disc_and_hole_across_the_seams() {
    let mut ctx = OperationContext::new().with_touching_results(true);
    ctx.fallback = FallbackPolicy::ExactOnly;
    for (scale, theta, shift) in [
        (1.0, 0.0_f64, 0.),
        (1., 0.7, 50.),
        (0.25, 0., 100.),
        (2., -1., 10.),
    ] {
        let (sin, cos) = theta.sin_cos();
        let place = |x: f64, y: f64, z: f64| {
            Point3::new(
                shift + scale * (cos * x - sin * y),
                scale * (cos * y + sin * x),
                scale * z,
            )
        };
        for swap in [false, true] {
            let mut topo = Topology::new();
            let [a, b] = [0., 8.5].map(|x| {
                let id = make_torus(&mut topo, scale * 4., scale, 32).unwrap();
                let d = place(x, 0., 0.);
                let m = Mat4([
                    [cos, -sin, 0., d.x()],
                    [sin, cos, 0., d.y()],
                    [0., 0., 1., 0.],
                    [0., 0., 0., 1.],
                ]);
                transform_solid(&mut topo, id, &m).unwrap();
                id
            });
            let (a, b) = if swap { (b, a) } else { (a, b) };
            let solid = boolean_with_context(&mut topo, BooleanOp::Cut, a, b, &ctx)
                .unwrap()
                .solid;
            let prepared = PreparedSolid::prepare(&topo, solid).unwrap();
            let opts = ClassifyOptions::default();
            for (x, y, z) in [
                (4.25, 2.6, -0.1_f64),
                (4., 0., 0.),
                (3.3, 0., 0.),
                (5.2, 0., 0.),
                (4.25, 3., 0.),
            ] {
                let inside = |dx: f64| (dx.hypot(y) - 4.).hypot(z) < 1.;
                let want = if inside(x) != swap && inside(x - 8.5) == swap {
                    PointClassification::Inside
                } else {
                    PointClassification::Outside
                };
                let q = place(x, y, z);
                assert_eq!(
                    classify_point(&topo, solid, q, &opts).unwrap(),
                    want,
                    "one shot at {q:?}"
                );
                assert_eq!(
                    prepared.classify_point(q, &opts).unwrap(),
                    want,
                    "prepared at {q:?}"
                );
            }
            let faces = solid_faces(&topo, solid).unwrap();
            assert_eq!(faces.len(), 2);
            let mut reversed = 0;
            for id in faces {
                let face = topo.face(id).unwrap();
                assert!(matches!(face.surface(), FaceSurface::Torus(_)));
                let cutter = face.is_reversed();
                reversed += usize::from(cutter);
                let right = cutter != swap;
                let trim = PreparedFaceTrim::new(&topo, id).unwrap();
                // At fixed z the outer circle has this radius. Straddle
                // the section on the circle, on either side of v = 0.
                for z in [-0.5_f64, 0., 0.5] {
                    let r = 4. + (1. - z * z).sqrt();
                    for d in [-0.25, -0.0001, 0.0001, 0.25] {
                        let x = 4.25 + d;
                        let y = (r * r - x * x).sqrt();
                        for y in [-y, y] {
                            let q = place(if right { 8.5 - x } else { x }, y, z);
                            let want = (d > 0.) == cutter;
                            assert_eq!(trim.contains(q).unwrap(), want, "prepared at {q:?}");
                            assert_eq!(
                                surface_point_in_face(&topo, id, q).unwrap(),
                                want,
                                "one shot at {q:?}"
                            );
                        }
                    }
                }
            }
            assert_eq!(reversed, 1);
        }
    }
}

#[test]
fn section_points_and_normal_offsets() {
    use remus_check::classify::{ClassificationCache, is_point_on_boundary};
    use remus_check::distance::{DistanceScratch, PreparedDistanceSolid, point_to_solid};
    use remus_operations::{classify, distance};
    use remus_topology::{edge::EdgeCurve, explorer::solid_edges};

    let mut ctx = OperationContext::new().with_touching_results(true);
    ctx.fallback = FallbackPolicy::ExactOnly;
    for swap in [false, true] {
        let mut topo = Topology::new();
        let a = make_torus(&mut topo, 4., 1., 32).unwrap();
        let b = make_torus(&mut topo, 4., 1., 32).unwrap();
        let shift = Mat4([
            [1., 0., 0., 8.5],
            [0., 1., 0., 0.],
            [0., 0., 1., 0.],
            [0., 0., 0., 1.],
        ]);
        transform_solid(&mut topo, b, &shift).unwrap();
        let (a, b, x) = if swap { (b, a, 8.5) } else { (a, b, 0.) };
        let solid = boolean_with_context(&mut topo, BooleanOp::Cut, a, b, &ctx)
            .unwrap()
            .solid;
        let mut cache = ClassificationCache::default();
        let prepared = PreparedSolid::prepare(&topo, solid).unwrap();
        let distances = PreparedDistanceSolid::prepare(&topo, solid).unwrap();
        let mut scratch = DistanceScratch::new();
        let opts = ClassifyOptions {
            tolerance: 1e-7,
            ..ClassifyOptions::default()
        };
        let mut sections = 0;
        for id in solid_edges(&topo, solid).unwrap() {
            let edge = topo.edge(id).unwrap();
            let EdgeCurve::NurbsCurve(curve) = edge.curve() else {
                continue;
            };
            sections += 1;
            let vertex = topo.vertex(edge.start()).unwrap().point();
            let (lo, hi) = curve.domain();
            for p in std::iter::once(vertex).chain(
                (0..8).map(|i| curve.evaluate(lo + (hi - lo) * ((f64::from(i) + 0.37) / 8.))),
            ) {
                assert!(is_point_on_boundary(&topo, solid, p, opts.tolerance).unwrap());
                assert!(prepared.is_point_on_boundary(p, opts.tolerance).unwrap());
                for result in [
                    classify_point(&topo, solid, p, &opts),
                    prepared.classify_point(p, &opts),
                    cache.classify_point(&topo, solid, p, &opts),
                ] {
                    assert_eq!(result.unwrap(), PointClassification::OnBoundary);
                }
                assert_eq!(
                    classify::classify_point_robust(&topo, solid, p, 0.05, opts.tolerance).unwrap(),
                    classify::PointClassification::OnBoundary
                );

                // The outward tube normal has its foot on the section.
                // Every point of the cut is in the first torus, so the
                // distance to that torus is also a lower bound.
                let k = 4. / (p.x() - x).hypot(p.y());
                let centre = Point3::new(x + k * (p.x() - x), k * p.y(), 0.);
                let q = centre + (p - centre) * 1.5;
                assert!(!prepared.is_point_on_boundary(q, opts.tolerance).unwrap());
                for (query, want) in [(p, 0.), (q, 0.5)] {
                    for value in [
                        point_to_solid(&topo, query, solid).unwrap().distance,
                        distances.query(query, &mut scratch).unwrap().distance,
                        distance::point_to_solid_distance(&topo, query, solid)
                            .unwrap()
                            .distance,
                    ] {
                        assert!((value - want).abs() < 1e-6, "at {query:?}: {value}");
                    }
                }
            }
        }
        assert_eq!(sections, 1);
    }
}
