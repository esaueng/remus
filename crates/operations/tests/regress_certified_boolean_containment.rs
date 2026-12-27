//! Copy/empty shortcuts require whole-geometry containment certificates.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::disallowed_methods
)]
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_torus};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;

fn live_counts(t: &Topology) -> [usize; 6] {
    [
        t.num_vertices(),
        t.num_edges(),
        t.num_wires(),
        t.num_faces(),
        t.num_shells(),
        t.num_solids(),
    ]
}

fn operand_geometry(topo: &Topology, solid: remus_topology::solid::SolidId) -> String {
    use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
    let root = topo.solid(solid).unwrap();
    let mut entities = vec![
        format!("{root:?}"),
        format!("{:?}", topo.shell(root.outer_shell()).unwrap()),
    ];
    for face in solid_faces(topo, solid).unwrap() {
        let face = topo.face(face).unwrap();
        entities.push(format!("{face:?}"));
        for wire in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            entities.push(format!("{:?}", topo.wire(wire).unwrap()));
        }
    }
    for edge in solid_edges(topo, solid).unwrap() {
        entities.push(format!("{:?}", topo.edge(edge).unwrap()));
    }
    for vertex in solid_vertices(topo, solid).unwrap() {
        entities.push(format!("{:?}", topo.vertex(vertex).unwrap()));
    }
    entities.join("\n")
}

fn assert_complete_sphere_cavity(
    topo: &Topology,
    solid: remus_topology::solid::SolidId,
    placement: Mat4,
    center: Point3,
) {
    use remus_topology::explorer::solid_faces;
    use remus_topology::face::FaceSurface;
    let root = topo.solid(solid).unwrap();
    assert_eq!(root.inner_shells().len(), 1);
    assert_eq!(topo.shell(root.outer_shell()).unwrap().faces().len(), 3);
    let cavity = topo.shell(root.inner_shells()[0]).unwrap();
    assert_eq!(cavity.faces().len(), 2);
    for &face in cavity.faces() {
        let face = topo.face(face).unwrap();
        assert!(face.is_reversed());
        assert!(matches!(face.surface(), FaceSurface::Sphere(_)));
    }
    assert_eq!(solid_faces(topo, solid).unwrap().len(), 5);
    assert!(
        remus_operations::validate::validate_solid(topo, solid)
            .unwrap()
            .is_valid()
    );
    // Independent support geometry: cylinder volume minus the whole ball.
    // Use trimmed quadrature, rather than chord-based volume, for this oracle.
    let expected = std::f64::consts::PI * (10.0_f64.powi(2) * 20.0 - 4.0 * 8.0_f64.powi(3) / 3.0);
    let props = remus_operations::measure::mass_properties_with_options(
        topo,
        solid,
        &remus_check::properties::PropertiesOptions {
            adaptive_eps: 1e-10,
            gauss_order: 8,
            max_depth: 12,
        },
    )
    .unwrap();
    assert!(
        (props.mass - expected).abs() < expected * 1e-8,
        "{} vs {expected}",
        props.mass
    );
    for (point, in_cylinder) in [
        (center, true),
        (center + Vec3::new(0.0, 7.0, 0.0), true),
        (Point3::new(-9.0, 0.0, 10.0), true),
        (Point3::new(0.0, 0.0, 1.0), true),
        (Point3::new(7.0, 0.0, 0.5), true),
        (Point3::new(0.0, 0.0, 19.0), true),
        (Point3::new(11.0, 0.0, 10.0), false),
    ] {
        let expected = if in_cylinder && (point - center).length() > 8.0 {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        };
        assert_eq!(
            classify_point(topo, solid, placement.mul_point(point), 0.01, 1e-7).unwrap(),
            expected
        );
    }
}

#[test]
fn whole_sphere_in_finite_cylinder_restores_exact_cavity_and_face_evolution() {
    use remus_operations::boolean::{boolean, boolean_with_evolution};
    use remus_operations::primitives::{make_cylinder, make_sphere};
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for (translation, angle, center_x) in [
        (0.0, 0.0, 0.0),
        (100.0, 0.7, 1.0),
        (-100.0, std::f64::consts::PI, 0.0),
    ] {
        let mut topo = Topology::new();
        let cylinder = make_cylinder(&mut topo, 10.0, 20.0).unwrap();
        let sphere = make_sphere(&mut topo, 8.0, 32).unwrap();
        shift(&mut topo, sphere, center_x, 0.0, 10.0);
        let center = Point3::new(center_x, 0.0, 10.0);
        let placement =
            Mat4::translation(translation, -translation, translation) * Mat4::rotation_x(angle);
        for operand in [cylinder, sphere] {
            transform_solid(&mut topo, operand, &placement).unwrap();
            assert!(
                remus_operations::validate::validate_solid(&topo, operand)
                    .unwrap()
                    .is_valid()
            );
        }
        let operands = [
            operand_geometry(&topo, cylinder),
            operand_geometry(&topo, sphere),
        ];
        let journal_before = topo.journal().snapshot();
        let plain = boolean(&mut topo, BooleanOp::Cut, cylinder, sphere).unwrap();
        assert_complete_sphere_cavity(&topo, plain, placement, center);
        let qualified =
            boolean_with_context(&mut topo, BooleanOp::Cut, cylinder, sphere, &context).unwrap();
        assert_eq!(qualified.quality, BooleanQuality::Exact);
        assert_complete_sphere_cavity(&topo, qualified.solid, placement, center);
        let (evolved, history) =
            boolean_with_evolution(&mut topo, BooleanOp::Cut, cylinder, sphere).unwrap();
        assert_complete_sphere_cavity(&topo, evolved, placement, center);
        assert_eq!(
            history.origin,
            remus_operations::evolution::EvolutionOrigin::Geometry
        );
        let outputs: std::collections::BTreeSet<_> =
            remus_topology::explorer::solid_faces(&topo, evolved)
                .unwrap()
                .into_iter()
                .map(remus_topology::arena::Id::index)
                .collect();
        // The legacy geometric face map attributes the copied outer faces;
        // reversing the cavity faces prevents its normal-based attribution.
        // Keep that established, explicitly inferred scope, never inventing
        // construction-derived cavity lineage.
        let attributed = history.attributed_outputs();
        assert!(attributed.is_subset(&outputs));
        assert_eq!(attributed.len(), 3);
        assert_eq!(
            [
                operand_geometry(&topo, cylinder),
                operand_geometry(&topo, sphere)
            ],
            operands
        );
        assert_eq!(topo.journal().snapshot(), journal_before);
    }
}

#[test]
fn far_cartesian_sphere_cylinder_cuts_preserve_the_actual_cavity() {
    use remus_operations::boolean::{boolean, boolean_with_evolution};
    use remus_operations::primitives::{make_cylinder, make_sphere};
    use remus_topology::explorer::solid_faces;
    use remus_topology::face::FaceSurface;
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for translation in [1e13, -1e13] {
        let mut topo = Topology::new();
        let cylinder = make_cylinder(&mut topo, 10.0, 20.0).unwrap();
        let sphere = make_sphere(&mut topo, 8.0, 32).unwrap();
        shift(&mut topo, sphere, 0.0, 0.0, 10.0);
        let placement = Mat4::translation(translation, -translation, translation);
        for operand in [cylinder, sphere] {
            transform_solid(&mut topo, operand, &placement).unwrap();
            assert!(
                remus_operations::validate::validate_solid(&topo, operand)
                    .unwrap()
                    .is_valid()
            );
        }
        let operands = [
            operand_geometry(&topo, cylinder),
            operand_geometry(&topo, sphere),
        ];
        let pending = topo.journal_begin("far_operand_boundary");
        remus_operations::journal_ops::record_barrier_over_solid(&mut topo, pending, cylinder)
            .unwrap();
        let journal_before = topo.journal().snapshot();
        let plain = boolean(&mut topo, BooleanOp::Cut, cylinder, sphere).unwrap();
        let qualified =
            boolean_with_context(&mut topo, BooleanOp::Cut, cylinder, sphere, &context).unwrap();
        assert_eq!(qualified.quality, BooleanQuality::Exact);
        let (evolved, _) =
            boolean_with_evolution(&mut topo, BooleanOp::Cut, cylinder, sphere).unwrap();
        for result in [plain, qualified.solid, evolved] {
            let root = topo.solid(result).unwrap();
            assert_eq!(root.inner_shells().len(), 1);
            assert_eq!(topo.shell(root.outer_shell()).unwrap().faces().len(), 3);
            let cavity = topo.shell(root.inner_shells()[0]).unwrap();
            assert_eq!(cavity.faces().len(), 2);
            for &fid in cavity.faces() {
                let face = topo.face(fid).unwrap();
                assert!(face.is_reversed() && matches!(face.surface(), FaceSurface::Sphere(_)));
            }
            assert_eq!(solid_faces(&topo, result).unwrap().len(), 5);
            assert!(
                remus_operations::validate::validate_solid(&topo, result)
                    .unwrap()
                    .is_valid()
            );
            let expected = std::f64::consts::PI * (2000.0 - 4.0 * 512.0 / 3.0);
            let props = remus_operations::measure::mass_properties_with_options(
                &topo,
                result,
                &remus_check::properties::PropertiesOptions {
                    adaptive_eps: 1e-3,
                    gauss_order: 5,
                    max_depth: 8,
                },
            )
            .unwrap();
            // At 1e13, stored coordinates have 0.001953125 spacing. The
            // volume integration already incurs about 2.7e-5 relative error
            // for this correct cavity in 1.33; keep this far-only bound and
            // independently require the exact inner shell and true material.
            assert!(
                (props.mass - expected).abs() < expected * 1e-4,
                "{} vs {expected}",
                props.mass
            );
            for (point, expected) in [
                (Point3::new(0.0, 0.0, 10.0), PointClassification::Outside),
                (Point3::new(9.0, 0.0, 10.0), PointClassification::Inside),
                (Point3::new(0.0, 0.0, 1.0), PointClassification::Inside),
                (Point3::new(0.0, 0.0, 19.0), PointClassification::Inside),
                (Point3::new(11.0, 0.0, 10.0), PointClassification::Outside),
            ] {
                assert_eq!(
                    classify_point(&topo, result, placement.mul_point(point), 0.01, 1e-7).unwrap(),
                    expected
                );
            }
        }
        assert_eq!(
            [
                operand_geometry(&topo, cylinder),
                operand_geometry(&topo, sphere)
            ],
            operands
        );
        assert_eq!(topo.journal().snapshot(), journal_before);
    }
}

#[test]
fn axially_touching_sphere_cylinder_fuse_preserves_supported_exact_union() {
    use remus_operations::boolean::boolean;
    use remus_operations::primitives::{make_cylinder, make_sphere};
    use remus_topology::explorer::solid_faces;
    use remus_topology::face::FaceSurface;
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for swapped in [false, true] {
        for plain in [false, true] {
            let mut topo = Topology::new();
            let cylinder = make_cylinder(&mut topo, 10.0, 20.0).unwrap();
            let sphere = make_sphere(&mut topo, 8.0, 32).unwrap();
            shift(&mut topo, sphere, 0.0, 0.0, 8.0);
            let operands = [
                operand_geometry(&topo, cylinder),
                operand_geometry(&topo, sphere),
            ];
            let pending = topo.journal_begin("touching_operand_boundary");
            remus_operations::journal_ops::record_barrier_over_solid(&mut topo, pending, cylinder)
                .unwrap();
            let journal = topo.journal().snapshot();
            let (a, b) = if swapped {
                (sphere, cylinder)
            } else {
                (cylinder, sphere)
            };
            let result = if plain {
                boolean(&mut topo, BooleanOp::Fuse, a, b).unwrap()
            } else {
                let outcome =
                    boolean_with_context(&mut topo, BooleanOp::Fuse, a, b, &context).unwrap();
                assert_eq!(outcome.quality, BooleanQuality::Exact);
                outcome.solid
            };
            let root = topo.solid(result).unwrap();
            assert!(root.inner_shells().is_empty());
            let faces = solid_faces(&topo, result).unwrap();
            assert_eq!(faces.len(), 3);
            assert_eq!(
                faces
                    .iter()
                    .filter(|&&fid| matches!(
                        topo.face(fid).unwrap().surface(),
                        FaceSurface::Cylinder(_)
                    ))
                    .count(),
                1
            );
            assert_eq!(
                faces
                    .iter()
                    .filter(|&&fid| matches!(
                        topo.face(fid).unwrap().surface(),
                        FaceSurface::Plane { .. }
                    ))
                    .count(),
                2
            );
            assert!(
                remus_operations::validate::validate_solid(&topo, result)
                    .unwrap()
                    .is_valid()
            );
            // The ball is within the cylinder and touches only its lower cap.
            // Its union is exactly the cylinder, not a cavity or an empty body.
            let expected = 2000.0 * std::f64::consts::PI;
            let props = remus_operations::measure::mass_properties_with_options(
                &topo,
                result,
                &remus_check::properties::PropertiesOptions {
                    adaptive_eps: 1e-10,
                    gauss_order: 8,
                    max_depth: 12,
                },
            )
            .unwrap();
            assert!(
                (props.mass - expected).abs() < expected * 1e-8,
                "{} vs {expected}",
                props.mass
            );
            for (point, expected) in [
                (Point3::new(0.0, 0.0, 8.0), PointClassification::Inside),
                (Point3::new(9.0, 0.0, 8.0), PointClassification::Inside),
                (Point3::new(0.0, 0.0, 19.0), PointClassification::Inside),
                (Point3::new(0.0, 0.0, -1.0), PointClassification::Outside),
                (Point3::new(11.0, 0.0, 8.0), PointClassification::Outside),
            ] {
                assert_eq!(
                    classify_point(&topo, result, point, 0.01, 1e-7).unwrap(),
                    expected
                );
            }
            assert_eq!(
                [
                    operand_geometry(&topo, cylinder),
                    operand_geometry(&topo, sphere)
                ],
                operands
            );
            assert_eq!(topo.journal().snapshot(), journal);
        }
    }
}

#[test]
fn uncertain_sphere_cylinder_enclosures_refuse_without_mutation() {
    use remus_operations::boolean::{
        boolean, boolean_with_entity_evolution, boolean_with_evolution,
    };
    use remus_operations::primitives::{make_cylinder, make_sphere};
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for (translation, angle, x, z) in [(0.0, 0.0, 2.0, 10.0), (0.0, 0.0, 2.0 - 1e-9, 10.0)] {
        let mut topo = Topology::new();
        let cylinder = make_cylinder(&mut topo, 10.0, 20.0).unwrap();
        let sphere = make_sphere(&mut topo, 8.0, 32).unwrap();
        shift(&mut topo, sphere, x, 0.0, z);
        let placement =
            Mat4::translation(translation, -translation, translation) * Mat4::rotation_x(angle);
        for operand in [cylinder, sphere] {
            transform_solid(&mut topo, operand, &placement).unwrap();
        }
        let pending = topo.journal_begin("uncertain_operand_boundary");
        remus_operations::journal_ops::record_barrier_over_solid(&mut topo, pending, cylinder)
            .unwrap();
        let operands = [
            operand_geometry(&topo, cylinder),
            operand_geometry(&topo, sphere),
        ];
        let counts = live_counts(&topo);
        let slots = topo.allocated_slot_count();
        let journal = topo.journal().snapshot();
        for route in 0..5 {
            let error = match route {
                0 => boolean(&mut topo, BooleanOp::Cut, cylinder, sphere).unwrap_err(),
                1 => boolean_with_context(&mut topo, BooleanOp::Cut, cylinder, sphere, &context)
                    .unwrap_err(),
                2 => {
                    boolean_with_evolution(&mut topo, BooleanOp::Cut, cylinder, sphere).unwrap_err()
                }
                3 => boolean_with_entity_evolution(&mut topo, BooleanOp::Cut, cylinder, sphere)
                    .unwrap_err(),
                _ => remus_operations::journal_ops::boolean_journaled_with_operation(
                    &mut topo,
                    BooleanOp::Cut,
                    cylinder,
                    sphere,
                )
                .unwrap_err(),
            };
            // Contact uses the existing GFA pipeline, not the strict
            // enclosure guard. Preserve its route-specific typed refusals.
            let expected_refusal = if route < 3 {
                matches!(
                    error,
                    remus_operations::OperationsError::ExactOnlyUnattainable { .. }
                )
            } else {
                matches!(
                    error,
                    remus_operations::OperationsError::Algo(remus_algo::error::AlgoError::Math(
                        remus_math::MathError::ConvergenceFailure { .. }
                    ))
                )
            };
            assert!(
                expected_refusal,
                "{translation}/{angle}/{x}/{z}/route{route}: {error:?}"
            );
            assert_eq!(live_counts(&topo), counts);
            assert!(topo.allocated_slot_count() >= slots);
            assert_eq!(topo.journal().snapshot(), journal);
            assert_eq!(
                [
                    operand_geometry(&topo, cylinder),
                    operand_geometry(&topo, sphere)
                ],
                operands
            );
        }
    }
}

#[test]
fn sphere_cylinder_containment_copy_and_empty_results_use_complete_geometry() {
    use remus_operations::primitives::{make_cylinder, make_sphere};
    let mut topo = Topology::new();
    let cylinder = make_cylinder(&mut topo, 10.0, 20.0).unwrap();
    let sphere = make_sphere(&mut topo, 8.0, 32).unwrap();
    shift(&mut topo, sphere, 1.0, 1.0, 10.0);
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for (op, expected) in [
        (BooleanOp::Fuse, std::f64::consts::PI * 2000.0),
        (
            BooleanOp::Intersect,
            std::f64::consts::PI * 4.0 * 512.0 / 3.0,
        ),
    ] {
        for (a, b) in [(cylinder, sphere), (sphere, cylinder)] {
            let result = boolean_with_context(&mut topo, op, a, b, &context).unwrap();
            assert_eq!(result.quality, BooleanQuality::Exact);
            let volume = remus_check::properties::solid_volume(
                &topo,
                result.solid,
                &remus_check::properties::PropertiesOptions::default(),
            )
            .unwrap();
            assert!((volume - expected).abs() < expected * 1e-6);
        }
    }
    let before = live_counts(&topo);
    assert!(matches!(
        boolean_with_context(&mut topo, BooleanOp::Cut, sphere, cylinder, &context),
        Err(remus_operations::OperationsError::EmptyResult { .. })
    ));
    assert_eq!(live_counts(&topo), before);
}

/// A ball inside a cylinder, clear of its walls or touching a cap at one point,
/// is cut out by every route, the ones that keep construction history included.
/// Those read the ball's cavity as lying outside the cylinder and refused it.
#[test]
fn every_route_cuts_a_ball_out_of_the_cylinder_around_it() {
    use remus_operations::boolean::{
        boolean, boolean_with_entity_evolution, boolean_with_evolution,
    };
    use remus_operations::journal_ops::{
        boolean_journaled_with_operation, record_barrier_over_solid,
    };
    use remus_operations::primitives::{make_cylinder, make_sphere};
    use remus_topology::explorer::solid_faces;
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for (x, z) in [(0.0, 10.0), (0.0, 8.0), (1.0, 8.0), (0.0, 12.0)] {
        for route in 0..5 {
            let mut topo = Topology::new();
            let cylinder = make_cylinder(&mut topo, 10.0, 20.0).unwrap();
            let sphere = make_sphere(&mut topo, 8.0, 32).unwrap();
            shift(&mut topo, sphere, x, 0.0, z);
            let pending = topo.journal_begin("operand_boundary");
            record_barrier_over_solid(&mut topo, pending, cylinder).unwrap();
            let journal = topo.journal().entries().len();
            let operands = [
                operand_geometry(&topo, cylinder),
                operand_geometry(&topo, sphere),
            ];
            let result = match route {
                0 => boolean(&mut topo, BooleanOp::Cut, cylinder, sphere).unwrap(),
                1 => {
                    boolean_with_context(&mut topo, BooleanOp::Cut, cylinder, sphere, &context)
                        .unwrap()
                        .solid
                }
                2 => {
                    boolean_with_evolution(&mut topo, BooleanOp::Cut, cylinder, sphere)
                        .unwrap()
                        .0
                }
                3 => {
                    let (result, history) =
                        boolean_with_entity_evolution(&mut topo, BooleanOp::Cut, cylinder, sphere)
                            .unwrap();
                    // Each of the operands' faces comes through once.
                    let mut sources: Vec<_> = history
                        .faces
                        .iter()
                        .map(|&(_, from)| from.unwrap())
                        .collect();
                    sources.sort_unstable();
                    let mut faces: Vec<_> = [cylinder, sphere]
                        .into_iter()
                        .flat_map(|solid| solid_faces(&topo, solid).unwrap())
                        .map(remus_topology::arena::Id::index)
                        .collect();
                    faces.sort_unstable();
                    assert_eq!(sources, faces);
                    result
                }
                _ => {
                    boolean_journaled_with_operation(&mut topo, BooleanOp::Cut, cylinder, sphere)
                        .unwrap()
                        .solid
                }
            };
            let center = Point3::new(x, 0.0, z);
            assert_complete_sphere_cavity(&topo, result, Mat4::identity(), center);
            let entries = topo.journal().entries().len();
            assert_eq!(entries, journal + usize::from(route == 4));
            let after = [
                operand_geometry(&topo, cylinder),
                operand_geometry(&topo, sphere),
            ];
            assert_eq!(after, operands, "({x}, {z}), route {route}");
        }
    }
}

#[test]
fn box_crossing_torus_hole_never_uses_vertex_containment() {
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for translation in [0.0, 10.0, 100.0] {
        for op in [BooleanOp::Fuse, BooleanOp::Intersect, BooleanOp::Cut] {
            let mut topo = Topology::new();
            let torus = make_torus(&mut topo, 4.0, 3.0, 16).unwrap();
            transform_solid(
                &mut topo,
                torus,
                &Mat4::translation(translation, translation, translation),
            )
            .unwrap();
            let blank = make_box(&mut topo, 3.5, 3.0, 0.2).unwrap();
            transform_solid(
                &mut topo,
                blank,
                &Mat4::translation(translation + 0.5, translation - 1.5, translation - 0.1),
            )
            .unwrap();
            for input in [blank, torus] {
                assert!(
                    remus_operations::validate::validate_solid(&topo, input)
                        .unwrap()
                        .is_valid()
                );
            }
            let point = Point3::new(translation + 0.75, translation, translation);
            assert_eq!(
                classify_point(&topo, blank, point, 0.01, 1e-7).unwrap(),
                PointClassification::Inside
            );
            assert_eq!(
                classify_point(&topo, torus, point, 0.01, 1e-7).unwrap(),
                PointClassification::Outside
            );
            let before = live_counts(&topo);
            match boolean_with_context(&mut topo, op, blank, torus, &context) {
                Ok(outcome) => {
                    assert_eq!(outcome.quality, BooleanQuality::Exact);
                    // Independently integrated circle-segment area through
                    // the torus hole: q(z)=4-sqrt(9-z²), x>=0.5, |z|<=0.1.
                    let cut_volume = 0.123_069_899_796_805_94;
                    let expected = match op {
                        BooleanOp::Cut => cut_volume,
                        BooleanOp::Intersect => 2.1 - cut_volume,
                        BooleanOp::Fuse => 72.0 * std::f64::consts::PI.powi(2) + cut_volume,
                    };
                    let actual = solid_volume(&topo, outcome.solid, 0.001).unwrap();
                    assert!(
                        (actual - expected).abs() < 1e-4,
                        "{op:?} at {translation}: expected {expected}, got {actual}"
                    );
                    assert_eq!(
                        classify_point(&topo, outcome.solid, point, 0.001, 1e-7).unwrap(),
                        if op == BooleanOp::Intersect {
                            PointClassification::Outside
                        } else {
                            PointClassification::Inside
                        }
                    );
                }
                Err(error) => {
                    assert!(
                        matches!(
                            error,
                            remus_operations::OperationsError::ExactOnlyUnattainable { .. }
                        ),
                        "{error:?}"
                    );
                    assert_eq!(
                        live_counts(&topo),
                        before,
                        "refusal must roll back live entities"
                    );
                    assert!((solid_volume(&topo, blank, 0.01).unwrap() - 2.1).abs() < 1e-10);
                }
            }
        }
    }
}

fn shift(topo: &mut Topology, solid: remus_topology::SolidId, x: f64, y: f64, z: f64) {
    transform_solid(topo, solid, &Mat4::translation(x, y, z)).unwrap();
}

#[test]
fn convex_box_contains_complete_curved_and_planar_tools() {
    use remus_operations::primitives::{make_cone, make_cylinder, make_sphere};
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for placement in [0.0, 10.0, 100.0] {
        for family in 0..5 {
            let mut topo = Topology::new();
            let blank = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
            shift(&mut topo, blank, placement, placement, placement);
            let (tool, expected) = match family {
                0 => (make_box(&mut topo, 2.0, 2.0, 2.0).unwrap(), 8.0),
                1 => (
                    make_cylinder(&mut topo, 1.0, 2.0).unwrap(),
                    2.0 * std::f64::consts::PI,
                ),
                2 => (
                    make_cone(&mut topo, 1.0, 0.5, 2.0).unwrap(),
                    2.0 * std::f64::consts::PI * 1.75 / 3.0,
                ),
                3 => (
                    make_sphere(&mut topo, 1.0, 16).unwrap(),
                    4.0 * std::f64::consts::PI / 3.0,
                ),
                _ => (
                    make_torus(&mut topo, 1.5, 0.5, 16).unwrap(),
                    0.75 * std::f64::consts::PI.powi(2),
                ),
            };
            shift(
                &mut topo,
                tool,
                placement + 4.0,
                placement + 4.0,
                placement + 4.0,
            );
            if placement == 10.0 {
                let rotation = Mat4::rotation_z(0.4) * Mat4::rotation_x(0.3);
                for solid in [blank, tool] {
                    transform_solid(&mut topo, solid, &rotation).unwrap();
                }
            }

            for (op, expected_volume) in [
                (BooleanOp::Fuse, 1000.0),
                (BooleanOp::Intersect, expected),
                (BooleanOp::Cut, 1000.0 - expected),
            ] {
                let outcome = boolean_with_context(&mut topo, op, blank, tool, &context)
                    .unwrap_or_else(|error| {
                        panic!("family {family}, {op:?}, at {placement}: {error:?}")
                    });
                assert_eq!(outcome.quality, BooleanQuality::Exact);
                let actual = solid_volume(&topo, outcome.solid, 0.01).unwrap();
                // Curved cavity properties use numerical integration at
                // deflection 0.01; this tolerance concerns the measurement,
                // while the boolean geometry must retain Exact quality.
                let limit = if op == BooleanOp::Cut && family >= 2 {
                    0.01 * expected
                } else {
                    1e-7
                };
                assert!(
                    (actual - expected_volume).abs() < limit,
                    "family {family}, {op:?}, at {placement}: {actual} vs {expected_volume}"
                );
                assert!(
                    remus_operations::validate::validate_solid(&topo, outcome.solid)
                        .unwrap()
                        .is_valid()
                );
            }
        }
    }
}

#[test]
fn sphere_and_coaxial_cylinder_containment_preserve_exact_results() {
    use remus_operations::primitives::{make_cylinder, make_sphere};
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for placement in [0.0, 10.0, 100.0] {
        for family in 0..2 {
            let mut topo = Topology::new();
            let (blank, tool, big_volume, small_volume) = if family == 0 {
                let a = make_sphere(&mut topo, 4.0, 16).unwrap();
                let b = make_sphere(&mut topo, 3.5, 16).unwrap();

                (
                    a,
                    b,
                    4.0 * std::f64::consts::PI * 64.0 / 3.0,
                    4.0 * std::f64::consts::PI * 3.5_f64.powi(3) / 3.0,
                )
            } else {
                let a = make_cylinder(&mut topo, 3.0, 6.0).unwrap();
                let b = make_cylinder(&mut topo, 2.8, 2.0).unwrap();
                shift(&mut topo, b, 0.0, 0.0, 2.0);
                (
                    a,
                    b,
                    54.0 * std::f64::consts::PI,
                    2.0 * 2.8_f64.powi(2) * std::f64::consts::PI,
                )
            };
            for solid in [blank, tool] {
                shift(&mut topo, solid, placement, placement, placement);
            }
            for (op, expected) in [
                (BooleanOp::Fuse, big_volume),
                (BooleanOp::Intersect, small_volume),
            ] {
                let outcome = boolean_with_context(&mut topo, op, blank, tool, &context)
                    .unwrap_or_else(|error| {
                        panic!("family {family}, {op:?}, at {placement}: {error:?}")
                    });
                assert_eq!(outcome.quality, BooleanQuality::Exact);
                let actual = solid_volume(&topo, outcome.solid, 0.01).unwrap();
                assert!(
                    (actual - expected).abs() < 1e-7,
                    "family {family}, {op:?}, at {placement}: {actual} vs {expected}"
                );
            }
            let before = live_counts(&topo);
            assert!(matches!(
                boolean_with_context(&mut topo, BooleanOp::Cut, tool, blank, &context),
                Err(remus_operations::OperationsError::EmptyResult { .. })
            ));
            assert_eq!(live_counts(&topo), before);
        }
    }
}

#[test]
fn independent_identical_primitive_copies_keep_identity_shortcut() {
    use remus_operations::copy::copy_solid;
    use remus_operations::primitives::{make_cone, make_cylinder, make_sphere};
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for placement in [0.0, 10.0, 100.0] {
        for family in 0..5 {
            let mut topo = Topology::new();
            let original = match family {
                0 => make_box(&mut topo, 2.0, 2.0, 2.0).unwrap(),
                1 => make_cylinder(&mut topo, 1.0, 2.0).unwrap(),
                2 => make_cone(&mut topo, 1.0, 0.5, 2.0).unwrap(),
                3 => make_sphere(&mut topo, 1.0, 16).unwrap(),
                _ => make_torus(&mut topo, 4.0, 3.0, 16).unwrap(),
            };
            shift(&mut topo, original, placement, placement, placement);
            let copied = copy_solid(&mut topo, original).unwrap();
            let expected = solid_volume(&topo, original, 0.01).unwrap();
            for op in [BooleanOp::Fuse, BooleanOp::Intersect] {
                let outcome =
                    boolean_with_context(&mut topo, op, original, copied, &context).unwrap();
                assert_eq!(outcome.quality, BooleanQuality::Exact);
                assert!(
                    (solid_volume(&topo, outcome.solid, 0.01).unwrap() - expected).abs() < 1e-9
                );
            }
            let before = live_counts(&topo);
            assert!(matches!(
                boolean_with_context(&mut topo, BooleanOp::Cut, original, copied, &context),
                Err(remus_operations::OperationsError::EmptyResult { .. })
            ));
            assert_eq!(live_counts(&topo), before);
        }
    }
}

#[test]
fn full_coaxial_torus_radius_algebra_remains_exact() {
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for placement in [0.0, 10.0, 100.0] {
        let mut topo = Topology::new();
        let blank = make_torus(&mut topo, 4.0, 3.0, 16).unwrap();
        let tool = make_torus(&mut topo, 4.0, 2.0, 16).unwrap();
        for solid in [blank, tool] {
            shift(&mut topo, solid, placement, placement, placement);
        }
        for (op, expected) in [
            (BooleanOp::Fuse, 72.0 * std::f64::consts::PI.powi(2)),
            (BooleanOp::Intersect, 32.0 * std::f64::consts::PI.powi(2)),
        ] {
            let outcome = boolean_with_context(&mut topo, op, blank, tool, &context).unwrap();
            assert_eq!(outcome.quality, BooleanQuality::Exact);
            assert!((solid_volume(&topo, outcome.solid, 0.01).unwrap() - expected).abs() < 1e-7);
        }
        let before = live_counts(&topo);
        assert!(matches!(
            boolean_with_context(&mut topo, BooleanOp::Cut, tool, blank, &context),
            Err(remus_operations::OperationsError::EmptyResult { .. })
        ));
        assert_eq!(live_counts(&topo), before);
    }
}

#[test]
fn uncertain_torus_enclosure_honors_approximation_policy() {
    let context =
        OperationContext::new().with_fallback(FallbackPolicy::AllowApproximate { budget: 0.1 });
    for op in [BooleanOp::Fuse, BooleanOp::Intersect, BooleanOp::Cut] {
        let mut topo = Topology::new();
        let torus = make_torus(&mut topo, 4.0, 3.0, 16).unwrap();
        let blank = make_box(&mut topo, 3.5, 3.0, 0.2).unwrap();
        shift(&mut topo, blank, 0.5, -1.5, -0.1);
        let before = live_counts(&topo);
        match boolean_with_context(&mut topo, op, blank, torus, &context) {
            Ok(outcome) => {
                assert_eq!(
                    outcome.quality,
                    BooleanQuality::Approximate { deflection: 0.1 }
                );
                let cut_volume = 0.123_069_899_796_805_94;
                let expected = match op {
                    BooleanOp::Cut => cut_volume,
                    BooleanOp::Intersect => 2.1 - cut_volume,
                    BooleanOp::Fuse => 72.0 * std::f64::consts::PI.powi(2) + cut_volume,
                };
                // Coarse fixture bounds at deflection 0.1; these are volume
                // regression limits, not a certified geometric error bound.
                let volume_limit = if op == BooleanOp::Fuse { 10.0 } else { 0.02 };
                let actual = solid_volume(&topo, outcome.solid, 0.01).unwrap();
                assert!((actual - expected).abs() < volume_limit, "{op:?}: {actual}");
            }
            Err(error) => {
                assert!(
                    !matches!(error, remus_operations::OperationsError::EmptyResult { .. }),
                    "the requested material is nonempty: {error:?}"
                );
                assert_eq!(live_counts(&topo), before);
            }
        }
    }
}

#[test]
fn cropped_cylinder_copy_cannot_expand_to_complete_carrier() {
    use remus_operations::boolean::{
        boolean_regions, boolean_with_entity_evolution, boolean_with_evolution,
    };
    use remus_operations::copy::copy_solid;
    use remus_operations::primitives::make_cylinder;
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for placement in [0.0, 10.0, 100.0] {
        let mut topo = Topology::new();
        let cylinder = make_cylinder(&mut topo, 2.0, 2.0).unwrap();
        let clip = make_box(&mut topo, 2.0, 4.0, 2.0).unwrap();
        shift(&mut topo, cylinder, placement, placement, placement);
        shift(&mut topo, clip, placement, placement - 2.0, placement);
        let half = boolean_with_context(&mut topo, BooleanOp::Intersect, cylinder, clip, &context)
            .unwrap();
        assert_eq!(half.quality, BooleanQuality::Exact);
        assert!(
            remus_operations::validate::validate_solid(&topo, half.solid)
                .unwrap()
                .is_valid()
        );
        let expected = 4.0 * std::f64::consts::PI;
        assert!((solid_volume(&topo, half.solid, 0.01).unwrap() - expected).abs() < 1e-7);
        let copied = copy_solid(&mut topo, half.solid).unwrap();
        assert!(
            remus_operations::validate::validate_solid(&topo, copied)
                .unwrap()
                .is_valid()
        );
        let material = Point3::new(placement + 1.0, placement, placement + 1.0);
        let absent = Point3::new(placement - 1.0, placement, placement + 1.0);
        assert_eq!(
            classify_point(&topo, half.solid, material, 0.01, 1e-7).unwrap(),
            PointClassification::Inside
        );
        assert_eq!(
            classify_point(&topo, half.solid, absent, 0.01, 1e-7).unwrap(),
            PointClassification::Outside
        );
        // The half cylinder once took the pipe model, which would have
        // rebuilt the complete carrier, so these pairs were refused. It now
        // takes the convex model (#2056) and every route returns the half
        // itself, never the complete cylinder.
        let check_half = |topo: &Topology, solid: remus_topology::SolidId, label: &str| {
            assert!(
                remus_operations::validate::validate_solid(topo, solid)
                    .unwrap()
                    .is_valid(),
                "{label}"
            );
            let volume = solid_volume(topo, solid, 0.01).unwrap();
            assert!((volume - expected).abs() < 1e-7, "{label}: {volume}");
            assert_eq!(
                classify_point(topo, solid, material, 0.01, 1e-7).unwrap(),
                PointClassification::Inside,
                "{label}"
            );
            assert_eq!(
                classify_point(topo, solid, absent, 0.01, 1e-7).unwrap(),
                PointClassification::Outside,
                "{label}"
            );
        };
        for op in [BooleanOp::Fuse, BooleanOp::Intersect] {
            let outcome =
                boolean_with_context(&mut topo, op, half.solid, copied, &context).unwrap();
            assert_eq!(outcome.quality, BooleanQuality::Exact);
            check_half(&topo, outcome.solid, &format!("{op:?} context"));
            let (solid, _) = boolean_with_evolution(&mut topo, op, half.solid, copied).unwrap();
            check_half(&topo, solid, &format!("{op:?} evolution"));
            let (solid, _) =
                boolean_with_entity_evolution(&mut topo, op, half.solid, copied).unwrap();
            check_half(&topo, solid, &format!("{op:?} entity evolution"));
            let regions = boolean_regions(&mut topo, op, half.solid, copied).unwrap();
            assert_eq!(regions.regions.len(), 1);
            check_half(&topo, regions.regions[0].solid, &format!("{op:?} regions"));
            let outcome = remus_operations::journal_ops::boolean_journaled_with_operation(
                &mut topo, op, half.solid, copied,
            )
            .unwrap();
            check_half(&topo, outcome.solid, &format!("{op:?} journaled"));
        }
    }
}

fn noncanonical_cylinder(topo: &mut Topology, split_lateral: bool) -> remus_topology::SolidId {
    use remus_math::curves::Circle3D;
    use remus_math::vec::Vec3;
    use remus_operations::primitives::make_cylinder;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::{Face, FaceSurface};
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let cylinder = make_cylinder(topo, 2.0, 2.0).unwrap();
    if !split_lateral {
        let clip = make_box(topo, 2.0, 4.0, 2.0).unwrap();
        shift(topo, clip, 0.0, -2.0, 0.0);
        return boolean_with_context(
            topo,
            BooleanOp::Intersect,
            cylinder,
            clip,
            &OperationContext::new().with_fallback(FallbackPolicy::ExactOnly),
        )
        .unwrap()
        .solid;
    }

    // Partition the complete cylinder's lateral face at z=1. The two bands
    // share one exact full-circle edge; the original planar caps are reused.
    let shell = topo.solid(cylinder).unwrap().outer_shell();
    let faces = topo.shell(shell).unwrap().faces().to_vec();
    let lateral = topo.face(faces[0]).unwrap();
    let surface = lateral.surface().clone();
    let edges = topo.wire(lateral.outer_wire()).unwrap().edges();
    let bottom = edges[0].edge();
    let top = edges[2].edge();
    let bottom_vertex = topo.edge(bottom).unwrap().start();
    let top_vertex = topo.edge(top).unwrap().start();
    let point = Point3::new(2.0, 0.0, 1.0);
    let middle_vertex = topo.add_vertex(Vertex::new(point, 1e-7));
    let circle = Circle3D::new(Point3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 0.0, 1.0), 2.0).unwrap();
    let start = circle.project(point);
    let mut edge = Edge::new(middle_vertex, middle_vertex, EdgeCurve::Circle(circle));
    edge.set_trim(Some((start, start + std::f64::consts::TAU)));
    let middle = topo.add_edge(edge);
    let lower_seam = topo.add_edge(Edge::new(bottom_vertex, middle_vertex, EdgeCurve::Line));
    let upper_seam = topo.add_edge(Edge::new(middle_vertex, top_vertex, EdgeCurve::Line));
    let mut result_faces = vec![faces[1], faces[2]];
    for (lo, hi, seam) in [(bottom, middle, lower_seam), (middle, top, upper_seam)] {
        let wire = topo.add_wire(
            Wire::new(
                vec![
                    OrientedEdge::new(lo, true),
                    OrientedEdge::new(seam, true),
                    OrientedEdge::new(hi, false),
                    OrientedEdge::new(seam, false),
                ],
                true,
            )
            .unwrap(),
        );
        assert!(matches!(surface, FaceSurface::Cylinder(_)));
        result_faces.push(topo.add_face(Face::new(wire, vec![], surface.clone())));
    }
    let shell = topo.add_shell(Shell::new(result_faces).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

#[test]
fn separated_noncanonical_coaxial_cylinders_preserve_exact_material_in_both_orders() {
    use remus_operations::boolean::{
        boolean, boolean_with_entity_evolution, boolean_with_evolution,
    };
    use remus_operations::copy::copy_solid;
    use remus_operations::journal_ops::boolean_journaled_with_operation;
    use remus_topology::explorer::solid_faces;
    use remus_topology::journal::EntityKind;
    use remus_topology::naming::{PersistentRef, Resolution, resolve};

    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for split_lateral in [false, true] {
        let mut original = Topology::new();
        let a = noncanonical_cylinder(&mut original, split_lateral);
        let b = copy_solid(&mut original, a).unwrap();
        shift(&mut original, b, 0.0, 0.0, 4.0);
        for input in [a, b] {
            assert!(
                remus_operations::validate::validate_solid(&original, input)
                    .unwrap()
                    .is_valid()
            );
            // The complete cylinder with a split wall keeps the pipe model;
            // the half cylinder is not a pipe and takes the convex model
            // (#2056).
            let model = remus_algo::classifier::try_build_analytic_classifier(&original, input);
            if split_lateral {
                assert!(matches!(
                    model,
                    Some(remus_algo::classifier::AnalyticClassifier::Cylinder { .. })
                ));
            } else {
                assert!(matches!(
                    model,
                    Some(remus_algo::classifier::AnalyticClassifier::ConvexAnalytic { .. })
                ));
            }
        }
        let expected = if split_lateral { 8.0 } else { 4.0 } * std::f64::consts::PI;
        for (blank, tool, blank_z) in [(a, b, 1.0), (b, a, 5.0)] {
            for op in [BooleanOp::Fuse, BooleanOp::Cut, BooleanOp::Intersect] {
                for route in 0..5 {
                    let mut topo = original.clone();
                    let input_faces: Vec<_> = solid_faces(&topo, a)
                        .unwrap()
                        .into_iter()
                        .chain(solid_faces(&topo, b).unwrap())
                        .collect();
                    if op == BooleanOp::Intersect && route >= 3 {
                        // The GFA history APIs retain their existing typed
                        // empty-result convention rather than the context
                        // API's faceless-solid sentinel. The carrier precheck
                        // must admit the proven gap before that decision.
                        let before = live_counts(&topo);
                        let journal = topo.journal().snapshot();
                        let outcome = if route == 3 {
                            boolean_with_entity_evolution(&mut topo, op, blank, tool)
                                .map(|(solid, _)| solid)
                        } else {
                            boolean_journaled_with_operation(&mut topo, op, blank, tool)
                                .map(|outcome| outcome.solid)
                        };
                        match outcome {
                            Ok(result) => {
                                assert!(solid_faces(&topo, result).unwrap().is_empty());
                                assert_eq!(solid_volume(&topo, result, 0.01).unwrap(), 0.0);
                            }
                            Err(remus_operations::OperationsError::EmptyResult { .. }) => {
                                assert_eq!(live_counts(&topo), before);
                                assert_eq!(topo.journal().snapshot(), journal);
                            }
                            Err(remus_operations::OperationsError::Algo(
                                remus_algo::error::AlgoError::AssemblyFailed(reason),
                            )) if reason == "no faces selected" => {
                                assert_eq!(live_counts(&topo), before);
                                assert_eq!(topo.journal().snapshot(), journal);
                            }
                            Err(error) => panic!("disjoint history intersection: {error:?}"),
                        }
                        continue;
                    }
                    let result = match route {
                        0 => boolean(&mut topo, op, blank, tool).unwrap(),
                        1 => {
                            let outcome =
                                boolean_with_context(&mut topo, op, blank, tool, &context).unwrap();
                            assert_eq!(outcome.quality, BooleanQuality::Exact);
                            outcome.solid
                        }
                        2 => {
                            boolean_with_evolution(&mut topo, op, blank, tool)
                                .unwrap()
                                .0
                        }
                        3 => {
                            let (solid, evolution) =
                                boolean_with_entity_evolution(&mut topo, op, blank, tool).unwrap();
                            let result_faces = solid_faces(&topo, solid).unwrap();
                            assert!(!result_faces.is_empty());
                            assert_eq!(evolution.faces.len(), result_faces.len());
                            for face in result_faces {
                                assert!(evolution.faces.iter().any(|(result, source)| {
                                    *result == face.index()
                                        && source.is_some_and(|source| {
                                            input_faces.iter().any(|input| input.index() == source)
                                        })
                                }));
                            }
                            solid
                        }
                        4 => {
                            let outcome =
                                boolean_journaled_with_operation(&mut topo, op, blank, tool)
                                    .unwrap();
                            if op != BooleanOp::Intersect {
                                let reference = PersistentRef::operation_output(
                                    outcome.op,
                                    EntityKind::Face,
                                    0,
                                );
                                let Resolution::Bound { entity, .. } = resolve(&topo, &reference)
                                else {
                                    panic!("disjoint journal result must have a bound face output");
                                };
                                assert!(
                                    solid_faces(&topo, outcome.solid)
                                        .unwrap()
                                        .iter()
                                        .any(|face| face.index() == entity.index)
                                );
                            }
                            outcome.solid
                        }
                        _ => unreachable!(),
                    };
                    let volume = solid_volume(&topo, result, 0.01).unwrap();
                    let wanted = match op {
                        BooleanOp::Fuse => 2.0 * expected,
                        BooleanOp::Cut => expected,
                        BooleanOp::Intersect => 0.0,
                    };
                    assert!(
                        (volume - wanted).abs() < 1e-7,
                        "split={split_lateral}/{op:?}/route={route}: {volume} vs {wanted}"
                    );
                    assert!(
                        solid_faces(&topo, result)
                            .unwrap()
                            .iter()
                            .all(|face| !input_faces.contains(face))
                    );
                    for input in [a, b] {
                        assert!(
                            (solid_volume(&topo, input, 0.01).unwrap() - expected).abs() < 1e-7
                        );
                    }
                    if op == BooleanOp::Intersect {
                        assert!(solid_faces(&topo, result).unwrap().is_empty());
                        continue;
                    }
                    assert!(
                        remus_operations::validate::validate_solid(&topo, result)
                            .unwrap()
                            .is_valid()
                    );
                    assert_eq!(
                        classify_point(&topo, result, Point3::new(1.0, 0.0, blank_z), 0.01, 1e-7)
                            .unwrap(),
                        PointClassification::Inside
                    );
                    assert_eq!(
                        classify_point(&topo, result, Point3::new(-1.0, 0.0, blank_z), 0.01, 1e-7)
                            .unwrap(),
                        if split_lateral {
                            PointClassification::Inside
                        } else {
                            PointClassification::Outside
                        }
                    );
                    assert_eq!(
                        classify_point(&topo, result, Point3::new(1.0, 0.0, 3.0), 0.01, 1e-7)
                            .unwrap(),
                        PointClassification::Outside
                    );
                }
            }
        }
    }
}

/// Checks a boolean of two half cylinders (radius 2, height 2, section
/// `2π`) on one axis, the second `offset` higher, against its closed form:
/// the fuse spans `2 + offset`, the cut `min(offset, 2)` and the common
/// `2 − offset`. A gap no wider than the tolerance may be closed (the fuse
/// then spans the gap too) or refused; returns whether it was refused, so
/// the caller checks the refusal left the arena untouched.
fn half_cylinder_outcome(
    topo: &Topology,
    op: BooleanOp,
    offset: f64,
    linear: f64,
    outcome: Result<remus_operations::boolean::BooleanOutcome, remus_operations::OperationsError>,
) -> bool {
    let section = 2.0 * std::f64::consts::PI;
    let overlap = (2.0 - offset).max(0.0);
    let expected = section
        * match op {
            BooleanOp::Fuse => 4.0 - overlap,
            BooleanOp::Cut => 2.0 - overlap,
            BooleanOp::Intersect => overlap,
        };
    let gap = (offset - 2.0).max(0.0);
    match outcome {
        Ok(outcome) => {
            assert_eq!(outcome.quality, BooleanQuality::Exact);
            let volume = solid_volume(topo, outcome.solid, 0.01).unwrap();
            assert!(
                (volume - expected).abs() <= section * gap + 1e-7,
                "{op:?} at offset {offset}: {volume} vs {expected}"
            );
            if op != BooleanOp::Intersect || overlap > 0.0 {
                assert!(
                    remus_operations::validate::validate_solid(topo, outcome.solid)
                        .unwrap()
                        .is_valid()
                );
            }
            false
        }
        Err(remus_operations::OperationsError::ExactOnlyUnattainable { .. }) => {
            assert!(
                gap > 0.0 && gap <= linear,
                "{op:?} at offset {offset} refused"
            );
            true
        }
        Err(error) => panic!("{op:?} at offset {offset}: {error:?}"),
    }
}

#[test]
fn noncanonical_carrier_overlap_touch_and_nonclear_gaps_still_refuse_atomically() {
    use remus_math::tolerance::Tolerance;
    use remus_operations::OperationsError;
    use remus_operations::boolean::boolean_with_entity_evolution;
    use remus_operations::copy::copy_solid;
    use remus_operations::journal_ops::boolean_journaled_with_operation;

    for split_lateral in [false, true] {
        for (offset, linear) in [
            (1.0, 1e-7),        // overlapping axial ranges
            (2.0, 1e-7),        // touching caps
            (2.0 + 5e-8, 1e-7), // less than the default clear-gap margin
            (2.0 + 5e-5, 1e-4), // less than the caller's custom margin
        ] {
            let mut original = Topology::new();
            let a = noncanonical_cylinder(&mut original, split_lateral);
            let b = copy_solid(&mut original, a).unwrap();
            shift(&mut original, b, 0.0, 0.0, offset);
            let context = OperationContext::new()
                .with_fallback(FallbackPolicy::ExactOnly)
                .with_tolerance(Tolerance {
                    linear,
                    ..Tolerance::new()
                });
            for (blank, tool) in [(a, b), (b, a)] {
                for op in [BooleanOp::Fuse, BooleanOp::Cut, BooleanOp::Intersect] {
                    let mut topo = original.clone();
                    let before = live_counts(&topo);
                    let slots = topo.allocated_slot_count();
                    let ticks = topo.mutation_ticks();
                    let cache = topo.cache_identity();
                    let journal = topo.journal().snapshot();
                    let outcome = boolean_with_context(&mut topo, op, blank, tool, &context);
                    if split_lateral {
                        assert!(
                            matches!(outcome, Err(OperationsError::ExactOnlyUnattainable { .. })),
                            "split={split_lateral}, offset={offset}, tol={linear}, {op:?}"
                        );
                    } else if !half_cylinder_outcome(&topo, op, offset, linear, outcome) {
                        // The half cylinder takes the convex model (#2056),
                        // not the pipe model the carrier guard refuses, and
                        // the GFA builds it exactly: a fuse, cut or common
                        // of two half cylinders of section 2π along one
                        // axis, `offset` apart. A gap below the tolerance
                        // is closed or refused, never a wrong result; a
                        // refusal is checked atomic below, as for the
                        // split wall.
                        continue;
                    }
                    if split_lateral && linear == Tolerance::new().linear {
                        assert!(matches!(
                            boolean_with_entity_evolution(&mut topo, op, blank, tool),
                            Err(OperationsError::ExactOnlyUnattainable { .. })
                        ));
                        assert!(matches!(
                            boolean_journaled_with_operation(&mut topo, op, blank, tool),
                            Err(OperationsError::ExactOnlyUnattainable { .. })
                        ));
                    }
                    assert_eq!(live_counts(&topo), before);
                    assert_eq!(topo.allocated_slot_count(), slots);
                    assert_eq!(topo.mutation_ticks(), ticks);
                    // Rollback invalidates spatial preparations while retaining
                    // this document's identity; generations never rewind.
                    assert_eq!(topo.cache_identity().lineage, cache.lineage);
                    assert!(topo.cache_identity().generation > cache.generation);
                    assert_eq!(topo.journal().snapshot(), journal);
                }
            }
        }
    }
}

#[test]
fn separated_cropped_cylinders_keep_translated_exact_context_and_region_results() {
    use remus_operations::boolean::boolean_regions;
    use remus_operations::copy::copy_solid;

    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for placement in [0.0, 10.0, 100.0] {
        let mut original = Topology::new();
        let a = noncanonical_cylinder(&mut original, false);
        shift(&mut original, a, placement, placement, placement);
        let b = copy_solid(&mut original, a).unwrap();
        shift(&mut original, b, 0.0, 0.0, 4.0);
        for (blank, tool, blank_z) in [(a, b, placement + 1.0), (b, a, placement + 5.0)] {
            for op in [BooleanOp::Fuse, BooleanOp::Cut, BooleanOp::Intersect] {
                let mut topo = original.clone();
                let outcome = boolean_with_context(&mut topo, op, blank, tool, &context).unwrap();
                assert_eq!(outcome.quality, BooleanQuality::Exact);
                let expected = match op {
                    BooleanOp::Fuse => 8.0 * std::f64::consts::PI,
                    BooleanOp::Cut => 4.0 * std::f64::consts::PI,
                    BooleanOp::Intersect => 0.0,
                };
                assert!(
                    (solid_volume(&topo, outcome.solid, 0.01).unwrap() - expected).abs() < 1e-7
                );
                let before = live_counts(&topo);
                let slots = topo.allocated_slot_count();
                let journal = topo.journal().snapshot();
                if op == BooleanOp::Intersect {
                    let error = boolean_regions(&mut topo, op, blank, tool).unwrap_err();
                    match error {
                        remus_operations::OperationsError::EmptyResult { .. } => {}
                        remus_operations::OperationsError::Algo(
                            remus_algo::error::AlgoError::AssemblyFailed(reason),
                        ) if reason == "no faces selected" => {}
                        error => panic!("disjoint region intersection: {error:?}"),
                    }
                    assert_eq!(live_counts(&topo), before);
                    assert_eq!(topo.allocated_slot_count(), slots);
                    assert_eq!(topo.journal().snapshot(), journal);
                    continue;
                }
                let result = boolean_regions(&mut topo, op, blank, tool).unwrap();
                assert_eq!(
                    result.regions.len(),
                    if op == BooleanOp::Fuse { 2 } else { 1 }
                );
                assert_eq!(
                    topo.compound(result.compound).unwrap().solids().len(),
                    result.regions.len()
                );
                let volume: f64 = result
                    .regions
                    .iter()
                    .map(|region| {
                        assert!(
                            remus_operations::validate::validate_solid(&topo, region.solid)
                                .unwrap()
                                .is_valid()
                        );
                        assert!(!region.evolution.faces.is_empty());
                        solid_volume(&topo, region.solid, 0.01).unwrap()
                    })
                    .sum();
                assert!((volume - expected).abs() < 1e-7);
                assert!(result.regions.iter().any(|region| {
                    classify_point(
                        &topo,
                        region.solid,
                        Point3::new(placement + 1.0, placement, blank_z),
                        0.01,
                        1e-7,
                    )
                    .unwrap()
                        == PointClassification::Inside
                }));
                for region in &result.regions {
                    assert_eq!(
                        classify_point(
                            &topo,
                            region.solid,
                            Point3::new(placement - 1.0, placement, blank_z),
                            0.01,
                            1e-7
                        )
                        .unwrap(),
                        PointClassification::Outside
                    );
                }
                for input in [a, b] {
                    assert!(
                        (solid_volume(&topo, input, 0.01).unwrap() - 4.0 * std::f64::consts::PI)
                            .abs()
                            < 1e-7
                    );
                }
            }
        }
    }
}

#[test]
fn separated_carriers_with_unknown_boundary_authority_still_refuse_before_mutation() {
    use remus_operations::boolean::{boolean_regions, boolean_with_entity_evolution};
    use remus_operations::copy::copy_solid;
    use remus_operations::journal_ops::boolean_journaled_with_operation;
    use remus_topology::edge::EdgeCurve;

    // The complete cylinder with a split wall takes the pipe model, whose
    // carrier relation must be certified clear; the half cylinder takes the
    // convex model (#2056) and reaches the GFA, which refuses the trim
    // itself. Either way nothing changes.
    for split_lateral in [true, false] {
        let mut original = Topology::new();
        let a = noncanonical_cylinder(&mut original, split_lateral);
        let b = copy_solid(&mut original, a).unwrap();
        shift(&mut original, b, 0.0, 0.0, 4.0);
        // Stored vertices still imply the separated slabs, but an invalid stored
        // NURBS trim has no authoritative whole-span bound. No sampled box or
        // classifier may turn that uncertainty into a new disjoint certificate.
        let edge = remus_topology::explorer::solid_edges(&original, a)
            .unwrap()
            .into_iter()
            .find(|&id| matches!(original.edge(id).unwrap().curve(), EdgeCurve::Circle(_)))
            .unwrap();
        let stored = original.edge(edge).unwrap();
        let (lo, hi) = stored.trim().unwrap();
        let EdgeCurve::Circle(circle) = stored.curve() else {
            unreachable!()
        };
        let curve =
            remus_geometry::convert::curve_to_nurbs::circle_to_nurbs(circle, lo, hi).unwrap();
        let (lo, hi) = curve.domain();
        let stored = original.edge_mut(edge).unwrap();
        stored.set_curve(EdgeCurve::NurbsCurve(curve));
        stored.set_trim(Some((lo, hi + 1.0)));
        assert!(
            !remus_check::distance::face_bounds::edge_span_bound(&original, edge)
                .unwrap()
                .is_prunable()
        );
        let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
        for (blank, tool) in [(a, b), (b, a)] {
            for op in [BooleanOp::Fuse, BooleanOp::Cut, BooleanOp::Intersect] {
                for route in 0..4 {
                    let mut topo = original.clone();
                    let counts = live_counts(&topo);
                    let slots = topo.allocated_slot_count();
                    let ticks = topo.mutation_ticks();
                    let journal = topo.journal().snapshot();
                    let error = match route {
                        0 => {
                            boolean_with_context(&mut topo, op, blank, tool, &context).unwrap_err()
                        }
                        1 => boolean_with_entity_evolution(&mut topo, op, blank, tool).unwrap_err(),
                        2 => boolean_regions(&mut topo, op, blank, tool).unwrap_err(),
                        3 => boolean_journaled_with_operation(&mut topo, op, blank, tool)
                            .unwrap_err(),
                        _ => unreachable!(),
                    };
                    let trim_refused = matches!(
                        &error,
                        remus_operations::OperationsError::Algo(
                            remus_algo::error::AlgoError::IntersectionFailed(reason),
                        ) if reason.contains("lacks authoritative parameter range")
                    );
                    assert!(
                        matches!(
                            error,
                            remus_operations::OperationsError::ExactOnlyUnattainable { .. }
                        ) || (!split_lateral && trim_refused),
                        "split={split_lateral}, {op:?}/{route}: {error:?}"
                    );
                    assert_eq!(live_counts(&topo), counts);
                    assert_eq!(topo.allocated_slot_count(), slots);
                    assert_eq!(topo.mutation_ticks(), ticks);
                    assert_eq!(topo.journal().snapshot(), journal);
                }
            }
        }
    }
}

#[test]
fn carrier_disjoint_certificate_covers_narrow_nurbs_trim_spans() {
    use remus_math::nurbs::curve::NurbsCurve;
    use remus_operations::copy::copy_solid;
    use remus_topology::edge::EdgeCurve;

    // The complete cylinder with a split wall: it takes the pipe model, so
    // the boolean consults the carrier-disjoint certificate. (The half
    // cylinder takes the convex model since #2056 and never reaches it.)
    let mut topo = Topology::new();
    let a = noncanonical_cylinder(&mut topo, true);
    let b = copy_solid(&mut topo, a).unwrap();
    shift(&mut topo, b, 0.0, 0.0, 4.0);
    let edge = remus_topology::explorer::solid_edges(&topo, a)
        .unwrap()
        .into_iter()
        .find(|&id| {
            let edge = topo.edge(id).unwrap();
            matches!(edge.curve(), EdgeCurve::Line)
                && topo.vertex(edge.start()).unwrap().point().z() == 0.0
                && topo.vertex(edge.end()).unwrap().point().z() == 1.0
        })
        .unwrap();
    let start = topo
        .vertex(topo.edge(edge).unwrap().start())
        .unwrap()
        .point();
    let delta = topo.vertex(topo.edge(edge).unwrap().end()).unwrap().point() - start;
    // Deliberately fold the shared planar/cylinder seam in a narrow knot span.
    // This defensive fixture is not asserted to be a valid model: it proves
    // the new certificate cannot rely on measured trim samples or endpoints.
    let curve = NurbsCurve::new(
        1,
        vec![0.0, 0.0, 0.002, 0.003, 0.004, 1.0, 1.0],
        vec![
            start,
            start + delta * 0.002,
            start + delta * 6.0,
            start + delta * 0.004,
            start + delta,
        ],
        vec![1.0; 5],
    )
    .unwrap();
    assert_eq!(curve.evaluate(0.003).z(), 6.0);
    let stored = topo.edge_mut(edge).unwrap();
    stored.set_curve(EdgeCurve::NurbsCurve(curve));
    stored.set_trim(Some((0.0, 1.0)));
    let bound = remus_check::distance::face_bounds::edge_span_bound(&topo, edge).unwrap();
    assert!(bound.is_prunable());
    assert_eq!(bound.aabb().max.z(), 6.0);
    assert_eq!(
        remus_operations::measure::solid_bounding_box(&topo, a)
            .unwrap()
            .max
            .z(),
        2.0
    );
    let counts = live_counts(&topo);
    let slots = topo.allocated_slot_count();
    let journal = topo.journal().snapshot();
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for op in [BooleanOp::Fuse, BooleanOp::Cut, BooleanOp::Intersect] {
        assert!(matches!(
            boolean_with_context(&mut topo, op, a, b, &context),
            Err(remus_operations::OperationsError::ExactOnlyUnattainable { .. })
        ));
        assert_eq!(live_counts(&topo), counts);
        assert_eq!(topo.allocated_slot_count(), slots);
        assert_eq!(topo.journal().snapshot(), journal);
    }
}

#[test]
fn separated_cropped_carriers_preserve_approximate_only_policy() {
    use remus_operations::copy::copy_solid;
    let mut topo = Topology::new();
    let a = noncanonical_cylinder(&mut topo, false);
    let b = copy_solid(&mut topo, a).unwrap();
    shift(&mut topo, b, 0.0, 0.0, 4.0);
    let context =
        OperationContext::new().with_fallback(FallbackPolicy::ApproximateOnly { budget: 0.1 });
    let operands = [operand_geometry(&topo, a), operand_geometry(&topo, b)];
    // The disjoint exact certificate must not bypass an ApproximateOnly
    // request: the fuse takes the mesh route and says so.
    let outcome = boolean_with_context(&mut topo, BooleanOp::Fuse, a, b, &context).unwrap();
    assert_eq!(
        outcome.quality,
        BooleanQuality::Approximate { deflection: 0.1 }
    );
    // Two half cylinders r 2, h 2, within the mesh's accuracy.
    let volume = remus_operations::measure::solid_volume(&topo, outcome.solid, 0.1).unwrap();
    let expected = 2.0 * std::f64::consts::PI * 4.0;
    assert!(
        (volume - expected).abs() / expected < 1e-2,
        "{volume} vs {expected}"
    );
    assert_eq!(
        [operand_geometry(&topo, a), operand_geometry(&topo, b)],
        operands
    );
}

#[test]
fn canonical_pointed_cone_identity_preserves_exact_results() {
    use remus_operations::copy::copy_solid;
    use remus_operations::primitives::make_cone;
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for placement in [0.0, 10.0, 100.0] {
        for radii in [(1.0, 0.0), (0.0, 1.0)] {
            for copied in [false, true] {
                let mut topo = Topology::new();
                let first = make_cone(&mut topo, radii.0, radii.1, 2.0).unwrap();
                let second = if copied {
                    copy_solid(&mut topo, first).unwrap()
                } else {
                    make_cone(&mut topo, radii.0, radii.1, 2.0).unwrap()
                };
                for solid in [first, second] {
                    shift(&mut topo, solid, placement, placement, placement);
                    if placement == 10.0 {
                        transform_solid(
                            &mut topo,
                            solid,
                            &(Mat4::rotation_z(0.4) * Mat4::rotation_x(0.3)),
                        )
                        .unwrap();
                    }
                }
                for op in [BooleanOp::Fuse, BooleanOp::Intersect] {
                    let outcome = boolean_with_context(&mut topo, op, first, second, &context)
                        .unwrap_or_else(|error| {
                            panic!("{radii:?}, {placement}, copy={copied}, {op:?}: {error:?}")
                        });
                    assert_eq!(outcome.quality, BooleanQuality::Exact);
                    let expected = 2.0 * std::f64::consts::PI / 3.0;
                    assert!(
                        (solid_volume(&topo, outcome.solid, 0.001).unwrap() - expected).abs()
                            < 1e-7
                    );
                }
                let before = live_counts(&topo);
                assert!(matches!(
                    boolean_with_context(&mut topo, BooleanOp::Cut, first, second, &context),
                    Err(remus_operations::OperationsError::EmptyResult { .. })
                ));
                assert_eq!(live_counts(&topo), before);
            }
        }
    }
}

#[test]
fn journaled_torus_enclosure_refuses_before_publishing_history() {
    for placement in [0.0, 10.0, 100.0] {
        for op in [BooleanOp::Fuse, BooleanOp::Intersect, BooleanOp::Cut] {
            let mut topo = Topology::new();
            let torus = make_torus(&mut topo, 4.0, 3.0, 16).unwrap();
            let blank = make_box(&mut topo, 3.5, 3.0, 0.2).unwrap();
            shift(&mut topo, torus, placement, placement, placement);
            shift(
                &mut topo,
                blank,
                placement + 0.5,
                placement - 1.5,
                placement - 0.1,
            );
            let counts_before = live_counts(&topo);
            let journal_before = topo.journal().snapshot();
            assert!(matches!(
                remus_operations::journal_ops::boolean_journaled_with_operation(
                    &mut topo, op, blank, torus
                ),
                Err(remus_operations::OperationsError::ExactOnlyUnattainable { .. })
            ));
            assert_eq!(live_counts(&topo), counts_before);
            assert_eq!(topo.journal().snapshot(), journal_before);
        }
    }
}

#[test]
fn canonical_opposite_axis_carriers_keep_exact_identity() {
    use remus_operations::primitives::make_cylinder;
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for placement in [0.0, 10.0, 100.0] {
        for family in 0..2 {
            let mut topo = Topology::new();
            let (first, second, expected) = if family == 0 {
                let a = make_cylinder(&mut topo, 1.0, 2.0).unwrap();
                let b = make_cylinder(&mut topo, 1.0, 2.0).unwrap();
                transform_solid(
                    &mut topo,
                    b,
                    &(Mat4::translation(0.0, 0.0, 2.0) * Mat4::rotation_x(std::f64::consts::PI)),
                )
                .unwrap();
                (a, b, 2.0 * std::f64::consts::PI)
            } else {
                let a = make_torus(&mut topo, 3.0, 0.5, 16).unwrap();
                let b = make_torus(&mut topo, 3.0, 0.5, 16).unwrap();
                transform_solid(&mut topo, b, &Mat4::rotation_x(std::f64::consts::PI)).unwrap();
                (a, b, 1.5 * std::f64::consts::PI.powi(2))
            };
            for solid in [first, second] {
                shift(&mut topo, solid, placement, placement, placement);
            }
            for op in [BooleanOp::Fuse, BooleanOp::Intersect] {
                let outcome = boolean_with_context(&mut topo, op, first, second, &context).unwrap();
                assert_eq!(outcome.quality, BooleanQuality::Exact);
                assert!(
                    (solid_volume(&topo, outcome.solid, 0.001).unwrap() - expected).abs() < 1e-7
                );
            }
            let before = live_counts(&topo);
            assert!(matches!(
                boolean_with_context(&mut topo, BooleanOp::Cut, first, second, &context),
                Err(remus_operations::OperationsError::EmptyResult { .. })
            ));
            assert_eq!(live_counts(&topo), before);
        }
    }
}

/// A box standing `δ` out of a far cylinder's top cap (review of #2062): the
/// cylinder `r = 10, h = 20` moved to `x = X`, the box `4 × 4 × (2 + δ)`
/// from `z = 18`. The containment certificate took the box's top corners,
/// which the pipe model leaves undecided within its rounding (`5.7e-5` at
/// `1e9`), as contained: the fuse returned the bare cylinder, the common the
/// whole box, and the cut of the box refused as fully contained. Each case's
/// outcome is pinned. The translation is along `x` only, so the results'
/// heights are exact: the fuse reaches the box's top, the common stops at
/// the cap, the cut is the slab above it. (At `1e13` the boolean reaches the
/// EE bucketing overflow of #2065, so the far case is checked at `1e9`.)
#[test]
fn box_out_of_a_far_cylinder_cap_is_not_certified_contained() {
    use remus_operations::measure::solid_bounding_box;
    use remus_operations::primitives::make_cylinder;
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    // `true`: every boolean builds exactly. `false`: every boolean refuses
    // with `ExactOnlyUnattainable`, which is right 1e9 out: the certificate
    // no longer stands in for the exact pipeline, and that pipeline cannot
    // build a step this thin against coordinates that far out.
    for (x, delta, builds) in [(0.0, 3e-3, true), (1e9, 3e-5, false), (1e9, 3e-3, false)] {
        let mut topo = Topology::new();
        let cylinder = make_cylinder(&mut topo, 10.0, 20.0).unwrap();
        shift(&mut topo, cylinder, x, 0.0, 0.0);
        let tool = make_box(&mut topo, 4.0, 4.0, 2.0 + delta).unwrap();
        shift(&mut topo, tool, x - 2.0, -2.0, 18.0);
        let top = 20.0 + delta;
        let label = format!("x = {x}, δ = {delta}");
        for (op, blank, other) in [
            (BooleanOp::Fuse, cylinder, tool),
            (BooleanOp::Intersect, cylinder, tool),
            (BooleanOp::Cut, tool, cylinder),
        ] {
            let mut scratch = topo.clone();
            let outcome = boolean_with_context(&mut scratch, op, blank, other, &context);
            if !builds {
                assert!(
                    matches!(
                        outcome,
                        Err(remus_operations::OperationsError::ExactOnlyUnattainable { .. })
                    ),
                    "{label}, {op:?}: {outcome:?}"
                );
                continue;
            }
            let outcome = outcome.unwrap_or_else(|error| panic!("{label}, {op:?}: {error:?}"));
            assert_eq!(outcome.quality, BooleanQuality::Exact, "{label}, {op:?}");
            let bbox = solid_bounding_box(&scratch, outcome.solid).unwrap();
            let (low, high) = (bbox.min.z(), bbox.max.z());
            let (want_low, want_high) = match op {
                BooleanOp::Fuse => (0.0, top),
                BooleanOp::Intersect => (18.0, 20.0),
                BooleanOp::Cut => (20.0, top),
            };
            assert!(
                (low - want_low).abs() < 1e-9 && (high - want_high).abs() < 1e-9,
                "{label}, {op:?}: heights {low}..{high}, expected {want_low}..{want_high}"
            );
        }
    }
}

/// A box standing `10⁻⁶` out of the top face of a box `10` on a side, both
/// turned `0.4` about `x` and `π/6` about `y` and moved to
/// `(10¹⁰, 3·10⁹, 0)` (review of #2062): the inner box must not be certified
/// contained, so cutting it from the outer box is never refused as empty.
/// (`10⁻⁶` is below a coordinate's spacing there, so the exact pipeline
/// refuses the cut.) This holds before the distance gate's rounding
/// allowance too, as the planar outer box reads these corners itself; the
/// allowance guards the far points it leaves undecided.
#[test]
fn tilted_far_box_is_not_certified_contained() {
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let mut topo = Topology::new();
    let outer = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let inner = make_box(&mut topo, 4.0, 4.0, 2.0 + 1e-6).unwrap();
    shift(&mut topo, inner, 3.0, 3.0, 8.0);
    let placement = Mat4::translation(1e10, 3e9, 0.0)
        * Mat4::rotation_y(std::f64::consts::FRAC_PI_6)
        * Mat4::rotation_x(0.4);
    for solid in [outer, inner] {
        transform_solid(&mut topo, solid, &placement).unwrap();
    }
    let outcome = boolean_with_context(&mut topo, BooleanOp::Cut, inner, outer, &context);
    assert!(
        matches!(
            outcome,
            Err(remus_operations::OperationsError::ExactOnlyUnattainable { .. })
        ),
        "{outcome:?}"
    );
}

mod bicubic_roofs {
    //! A section that cuts just a corner off a bicubic roof. Dropping it
    //! returned all of A as the intersection and all of B as the union.
    use remus_math::{mat::Mat4, vec::Point3};
    use remus_operations::{
        OperationsError,
        boolean::{BooleanOp, boolean},
        classify::{PointClassification, classify_point},
        measure::solid_volume,
        primitives::make_height_field,
        transform::transform_solid,
    };
    use remus_topology::{Topology, solid::SolidId, topology::live_state};

    fn roofs(high: f64, turn: bool) -> (Topology, SolidId, SolidId) {
        const K: [f64; 8] = [0., 0., 0., 0., 1., 1., 1., 1.];
        let mut t = Topology::new();
        let mut small = vec![vec![4.; 4]; 4];
        small[0][0] = high;
        let a = make_height_field(&mut t, [4., 4.], &K, &K, &small).unwrap();
        let mut large = vec![vec![6.; 4]; 4];
        large[2][2] = 7.;
        let b = make_height_field(&mut t, [8., 8.], &K, &K, &large).unwrap();
        let place = if turn {
            Mat4::translation(6., -2., -1.) * Mat4::rotation_z(std::f64::consts::FRAC_PI_2)
        } else {
            Mat4::translation(-2., -2., -1.)
        };
        transform_solid(&mut t, b, &place).unwrap();
        (t, a, b)
    }

    #[test]
    fn a_missing_corner_section_cannot_pass_as_containment() {
        // The lower crossing fits between the probes of a corner grid.
        // At (x,x) A's height is 4 + (high - 4)(1 - x/4)^6. For the
        // unturned B it is 5 + (3t²(1 - t))², t = (x + 2)/8. Even
        // turned, B's height is at most 5 + (4/9)².
        for (turn, high, xy, z) in [
            (false, 5.06, 0.01, 5.03),
            (false, 6., 0.05, 5.5),
            (true, 6., 0.05, 5.5),
        ] {
            let (mut t, a, b) = roofs(high, turn);
            let point = Point3::new(xy, xy, z);
            assert_eq!(
                classify_point(&t, a, point, 0.01, 1e-7).unwrap(),
                PointClassification::Inside
            );
            assert_eq!(
                classify_point(&t, b, point, 0.01, 1e-7).unwrap(),
                PointClassification::Outside
            );
            let before = live_state(&t);
            for (first, second) in [(a, b), (b, a)] {
                for op in [BooleanOp::Intersect, BooleanOp::Fuse] {
                    let result = boolean(&mut t, op, first, second);
                    assert!(
                        matches!(result, Err(OperationsError::ExactOnlyUnattainable { .. })),
                        "{op:?} turn={turn} first={first:?}: {result:?}"
                    );
                    assert_eq!(live_state(&t), before);
                }
            }
        }
    }

    #[test]
    fn strictly_nested_bicubic_roofs_still_succeed() {
        // The 5.01 roof overlaps B's control box but never reaches B:
        // on A's footprint both of B's parameters lie in [1/4, 3/4],
        // so its minimum height is at least 5 + (9/64)².
        // Each bicubic Bernstein basis integrates to 1/16 on the unit square.
        for (turn, high) in [(false, 4.5), (true, 4.5), (false, 5.01), (true, 5.01)] {
            let (mut t, a, b) = roofs(high, turn);
            for (first, second) in [(a, b), (b, a)] {
                for (op, expected) in [
                    (BooleanOp::Intersect, 64. + high - 4.),
                    (BooleanOp::Fuse, 388.),
                ] {
                    let r = boolean(&mut t, op, first, second).unwrap();
                    let volume = solid_volume(&t, r, 0.01).unwrap();
                    assert!(
                        (volume - expected).abs() < 1e-10,
                        "{op:?} turn={turn} first={first:?}: {volume}"
                    );
                }
            }
        }
    }
}
