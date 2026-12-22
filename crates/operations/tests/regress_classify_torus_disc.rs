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
