#![allow(clippy::unwrap_used)]

use super::*;
use crate::boolean::{BooleanQuality, boolean_with_context};
use crate::measure::{solid_surface_area, solid_volume};
use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::context::FallbackPolicy;
use remus_math::mat::Mat4;
use remus_math::vec::Position;
use remus_topology::explorer::{solid_edges, solid_entity_counts, solid_vertices};

fn pair(boxes: [Aabb3; 2]) -> (Topology, [SolidId; 2]) {
    let mut topo = Topology::new();
    let ids = boxes.map(|b| {
        let [x, y, z] = (b.max - b.min).0;
        let s = crate::primitives::make_box(&mut topo, x, y, z).unwrap();
        let [x, y, z] = b.min.0;
        crate::transform::transform_solid(&mut topo, s, &Mat4::translation(x, y, z)).unwrap();
        s
    });
    (topo, ids)
}

fn volume(bounds: Aabb3) -> f64 {
    (bounds.max - bounds.min).0.into_iter().product()
}

#[test]
fn scaling_box_union_skips_gfa_for_every_strict_overlap_order() {
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    // Each axis can cross either way or be nested either way, independently.
    // This covers corner notches, holes, vanished faces and split faces.
    let levels = [
        [-7., -4., 2., 12.],
        [3., 7., 10., 15.],
        [-20., -11., -5., -3.],
    ];
    let common = Aabb3 {
        min: Position(levels.map(|l| l[1])),
        max: Position(levels.map(|l| l[2])),
    };
    for order in 0..64 {
        let bounds = |other: bool| {
            let corner = |hi: bool| {
                Position(std::array::from_fn(|k| {
                    let bit = 2 * k + usize::from(hi);
                    let second = (order & (1 << bit) != 0) ^ other;
                    levels[k][2 * usize::from(hi) + usize::from(second)]
                }))
            };
            Aabb3 {
                min: corner(false),
                max: corner(true),
            }
        };
        let boxes = [bounds(false), bounds(true)];
        let [a, b] = boxes;
        let (mut topo, ids) = pair(boxes);
        // The public call alone would also pass if every pair declined.
        assert!(
            try_fuse(&mut topo.clone(), ids, boxes, &context, |_, s| Ok(s)).is_some(),
            "{order}"
        );
        #[cfg(feature = "perf-counters")]
        let _ = crate::performance::take_boolean_routes();
        let result =
            boolean_with_context(&mut topo, BooleanOp::Fuse, ids[0], ids[1], &context).unwrap();
        #[cfg(feature = "perf-counters")]
        assert_eq!(
            crate::performance::take_boolean_routes().general_gfa_calls,
            0,
            "{order}"
        );
        assert_eq!(result.quality, BooleanQuality::Exact);
        let s = result.solid;
        let (f, e, v) = solid_entity_counts(&topo, s).unwrap();
        let holes = super::super::solid_inner_wire_count(&topo, s).unwrap();
        assert_eq!(f + v, e + 2 + usize::try_from(holes).unwrap());
        assert!(super::super::is_closed_manifold(&topo, s).unwrap());
        assert!(
            crate::validate::validate_solid(&topo, s)
                .unwrap()
                .is_valid(),
            "{order}"
        );
        let want_volume = volume(a) + volume(b) - volume(common);
        let want_area = a.surface_area() + b.surface_area() - common.surface_area();
        assert!(
            (solid_volume(&topo, s, 0.01).unwrap() - want_volume).abs() < 1e-8,
            "{order}"
        );
        assert!(
            (solid_surface_area(&topo, s, 0.01).unwrap() - want_area).abs() < 1e-8,
            "{order}"
        );
        // Read material independently in every open cell of the plane arrangement.
        for cell in 0..27 {
            let mut index = cell;
            let p = Position(levels.map(|l| {
                let i = index % 3;
                index /= 3;
                (l[i] + l[i + 1]) * 0.5
            }));
            let expected = if a.contains_point(p) || b.contains_point(p) {
                PointClassification::Inside
            } else {
                PointClassification::Outside
            };
            assert_eq!(
                classify_point(&topo, s, p, &ClassifyOptions::default()).unwrap(),
                expected,
                "{order}: {p:?}"
            );
        }
    }
}

#[test]
fn uncertain_inputs_decline_without_allocating_topology() {
    let a = Aabb3 {
        min: Point3::new(0., 0., 0.),
        max: Point3::new(8., 7., 6.),
    };
    let other = |x| Aabb3 {
        min: Point3::new(x, 1., 2.),
        max: Point3::new(x + 6., 12., 10.),
    };
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let counts = |t: &Topology| {
        (
            t.num_vertices(),
            t.num_edges(),
            t.num_faces(),
            t.num_solids(),
        )
    };
    let decline = |t: &mut Topology, ids, b, ctx: &OperationContext| {
        let before = counts(t);
        assert!(
            try_fuse(t, ids, [a, b], ctx, |_, s| Ok(s)).is_none(),
            "{b:?}"
        );
        assert_eq!(before, counts(t));
    };
    for x in [0., 5e-8, 8. - 5e-8, 8., 8. + 5e-8, 9.] {
        let b = other(x);
        let (mut topo, ids) = pair([a, b]);
        decline(&mut topo, ids, b, &context);
    }
    let b = other(8. - 2e-5);
    let (mut topo, ids) = pair([a, b]);
    assert!(try_fuse(&mut topo.clone(), ids, [a, b], &context, |_, s| Ok(s)).is_some());
    let mut loose = context.clone();
    loose.tolerance.linear = 3e-5;
    decline(&mut topo, ids, b, &loose);
    let limited = context
        .clone()
        .with_budgets(WorkBudgets::new().with_vertex_pairs(0));
    decline(&mut topo, ids, b, &limited);
    let edge = solid_edges(&topo, ids[0]).unwrap()[0];
    topo.edge_mut(edge)
        .unwrap()
        .set_tolerance(Some(1e-4))
        .unwrap();
    decline(&mut topo, ids, b, &context);
    topo.edge_mut(edge).unwrap().set_tolerance(None).unwrap();
    topo.edge_mut(edge).unwrap().set_trim(Some((0.1, 0.9)));
    decline(&mut topo, ids, b, &context);
    topo.edge_mut(edge).unwrap().set_trim(None);
    // The six planes alone would still classify this damaged box.
    let v = solid_vertices(&topo, ids[0]).unwrap()[0];
    topo.vertex_mut(v)
        .unwrap()
        .set_point(Point3::new(1., 1., 1.));
    decline(&mut topo, ids, b, &context);
}

#[test]
fn rejected_clip_rolls_back_before_general_exact_union() {
    let boxes = [
        Aabb3 {
            min: Point3::new(0., 0., 0.),
            max: Point3::new(8., 7., 6.),
        },
        Aabb3 {
            min: Point3::new(2., 1., 2.),
            max: Point3::new(9., 12., 10.),
        },
    ];
    for ctx in [
        OperationContext::new(),
        OperationContext::new().with_fallback(FallbackPolicy::ExactOnly),
    ] {
        let (mut topo, ids) = pair(boxes);
        let counts = |t: &Topology| {
            (
                t.num_vertices(),
                t.num_edges(),
                t.num_faces(),
                t.num_solids(),
            )
        };
        let before = counts(&topo);
        let mut rejected = false;
        let mut fallback = false;
        let opts = super::super::boolean_options_from_context(&ctx);
        let result = attempt(&mut topo, ids, boxes, &ctx, |t, clipped| {
            if let Some(solid) = clipped {
                assert!(t.solid(solid).is_ok());
                assert!(!rejected);
                rejected = true;
                return Err(crate::OperationsError::NonManifoldResult);
            }
            assert!(rejected);
            assert_eq!(counts(t), before);
            super::super::finish_boolean(t, BooleanOp::Fuse, ids, &ctx, &opts, &mut fallback, None)
        })
        .unwrap();
        assert!(rejected && !fallback);
        let expected = 8. * 7. * 6. + 7. * 11. * 8. - 6. * 6. * 4.;
        assert!((solid_volume(&topo, result, 0.01).unwrap() - expected).abs() < 1e-8);
    }
}
