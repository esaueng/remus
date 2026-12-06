//! OpSeq 8.1 campaign seeds `3445327923265845438`, `8285370106379019900` and
//! `12882733980404029808`: offsets of exact boolean results whose faces are
//! bounded by trimmed curved edges.
//!
//! The intersection-joint offset keeps every offset section whole (a plane
//! across a cylinder gives the closed circle, a plane across a sphere or
//! torus the whole section) and trims only straight sections and closed rims
//! into loops. A curved edge between two distinct vertices has no
//! construction, so these legal offsets used to build the whole result and
//! then fail untyped in loop assembly (`AssemblyFailed`: "offset face 9 has
//! no reconstructed wire loops", "wire loop walk: no unvisited edge"). They
//! now refuse typed, `Unsupported`, before any construction, on every route,
//! leaving the live model byte for byte as it was.
//!
//! Each source is checked first against an independent closed-form volume
//! or hand-derived material probes, so the fixture is the geometry the
//! campaign generated.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_io::arena_io::serialize_solids;
use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_offset::{OffsetError, OffsetOptions, RefusalKind};
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::measure::solid_volume;
use remus_operations::offset_v2::{
    offset_solid_v2, offset_solid_v2_with_entity_evolution, offset_solid_v2_with_evolution,
    shell_v2,
};
use remus_operations::primitives::{make_box, make_cylinder, make_sphere, make_torus};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::solid::SolidId;

fn live_state(t: &Topology) -> String {
    format!(
        "{:?}{:?}{:?}{:?}{:?}{:?}{:?}{:?}{:?}{:?}{}",
        t.vertices().iter().collect::<Vec<_>>(),
        t.edges().iter().collect::<Vec<_>>(),
        t.wires().iter().collect::<Vec<_>>(),
        t.faces().iter().collect::<Vec<_>>(),
        t.shells().iter().collect::<Vec<_>>(),
        t.solids().iter().collect::<Vec<_>>(),
        t.compounds().iter().collect::<Vec<_>>(),
        t.compsolids().iter().collect::<Vec<_>>(),
        (t.num_loops(), t.num_coedges(), t.num_pcurves()),
        t.journal().snapshot(),
        t.mutation_ticks()
    )
}

fn exact_cut(t: &mut Topology, blank: SolidId, tool: SolidId) -> SolidId {
    let outcome = boolean_with_context(
        t,
        BooleanOp::Cut,
        blank,
        tool,
        &OperationContext::new().with_fallback(FallbackPolicy::ExactOnly),
    )
    .unwrap();
    assert_eq!(outcome.quality, BooleanQuality::Exact);
    outcome.solid
}

/// Area of the lens two radius-`r` discs `d` apart share.
fn lens_area(r: f64, d: f64) -> f64 {
    2.0 * r * r * (d / (2.0 * r)).acos() - 0.5 * d * (4.0 * r * r - d * d).sqrt()
}

/// The 90° turn about z the campaign wrote as a matrix (cos = 6.12e-17).
fn campaign_turn(tx: f64, ty: f64, tz: f64, scale: f64) -> Mat4 {
    let c = 6.123_233_995_736_766e-17;
    Mat4([
        [c, -1.0, 0.0, tx * scale],
        [1.0, c, 0.0, ty * scale],
        [0.0, 0.0, 1.0, tz * scale],
        [0.0, 0.0, 0.0, 1.0],
    ])
}

/// Seed `3445327923265845438`: a radius-6.5 cylinder (axis at (5.5, 1), z
/// −0.5..7.5, reached by two campaign turns) less a radius-6.5 cylinder at
/// the origin, z 0..3.5. The tool pierces the blank's wall, so the window's
/// floor and roof are planes bounded by arcs of both circles.
fn crossing_cylinders(t: &mut Topology, scale: f64) -> (SolidId, f64) {
    let tool = make_cylinder(t, 6.5 * scale, 3.5 * scale).unwrap();
    let blank = make_cylinder(t, 6.5 * scale, 8.0 * scale).unwrap();
    transform_solid(t, blank, &campaign_turn(-0.5, -3.5, 2.5, scale)).unwrap();
    transform_solid(t, blank, &campaign_turn(2.0, 1.5, -3.0, scale)).unwrap();
    let solid = exact_cut(t, blank, tool);
    let r = 6.5;
    let volume = PI * r * r * 8.0 - lens_area(r, 5.5_f64.hypot(1.0)) * 3.5;
    (solid, volume * scale.powi(3))
}

/// Seed `8285370106379019900`: a 7 × 4.5 × 3 box less a radius-2.5 sphere at
/// its corner. Three planes carry quarter-circle notches and the spherical
/// octant is bounded by three arcs.
fn box_corner_sphere(t: &mut Topology, scale: f64) -> (SolidId, f64) {
    let tool = make_sphere(t, 2.5 * scale, 16).unwrap();
    let blank = make_box(t, 7.0 * scale, 4.5 * scale, 3.0 * scale).unwrap();
    let solid = exact_cut(t, blank, tool);
    let volume = 7.0 * 4.5 * 3.0 - PI * 2.5_f64.powi(3) / 6.0;
    (solid, volume * scale.powi(3))
}

/// Seed `12882733980404029808`: an R8/r4 torus less a 1 × 5 × 7.5 box at the
/// origin. The slot's floor and walls are planes bounded by spline sections
/// of the torus.
///
/// Its source is judged by material, not volume: the cut's measured volume
/// converges slowly on the trimmed torus face (the removed overlap reads
/// 2.153 at deflection 1e-2 and 2.078 at 1e-3, against 1.917871 integrated
/// independently), a measurement limit outside this refusal.
fn torus_slot(t: &mut Topology, scale: f64) -> (SolidId, f64) {
    let tool = make_box(t, 1.0 * scale, 5.0 * scale, 7.5 * scale).unwrap();
    let blank = make_torus(t, 8.0 * scale, 4.0 * scale, 16).unwrap();
    (exact_cut(t, blank, tool), f64::NAN)
}

/// Material of the torus slot by hand: inside the torus is
/// `(ρ − 8)² + z² < 16`, and the slot removes `0 < x < 1, 0 < y < 5, z > 0`.
const TORUS_SLOT_PROBES: [((f64, f64, f64), PointClassification); 8] = [
    ((0.5, 4.5, 1.0), PointClassification::Outside),
    ((0.5, 4.2, 0.2), PointClassification::Outside),
    ((0.5, 4.9, 1.5), PointClassification::Outside),
    ((0.5, 4.5, 3.0), PointClassification::Outside),
    ((1.2, 4.5, 1.0), PointClassification::Inside),
    ((-0.2, 4.5, 1.0), PointClassification::Inside),
    ((0.5, 5.2, 1.0), PointClassification::Inside),
    ((0.5, 4.5, -1.0), PointClassification::Inside),
];

type Fixture = fn(&mut Topology, f64) -> (SolidId, f64);

const FIXTURES: [(&str, Fixture); 3] = [
    (
        "crossing cylinders (seed 3445327923265845438)",
        crossing_cylinders,
    ),
    (
        "box corner sphere (seed 8285370106379019900)",
        box_corner_sphere,
    ),
    ("torus slot (seed 12882733980404029808)", torus_slot),
];

/// Every public route; the native ones return the engine error.
fn run_route(
    topo: &mut Topology,
    route: usize,
    solid: SolidId,
    distance: f64,
) -> Result<(), RouteError> {
    let native = |r: Result<(), OffsetError>| r.map_err(RouteError::Native);
    let ops = |r: Result<(), OperationsError>| r.map_err(RouteError::Ops);
    match route {
        0 => native(
            remus_offset::offset_solid(topo, solid, distance, OffsetOptions::default()).map(|_| ()),
        ),
        1 => native(
            remus_offset::thick_solid(topo, solid, distance, &[], OffsetOptions::default())
                .map(|_| ()),
        ),
        2 => native(
            remus_offset::offset_solid_with_face_map(
                topo,
                solid,
                distance,
                OffsetOptions::default(),
            )
            .map(|_| ()),
        ),
        3 => ops(offset_solid_v2(topo, solid, distance).map(|_| ())),
        4 => ops(offset_solid_v2_with_evolution(topo, solid, distance).map(|_| ())),
        5 => ops(offset_solid_v2_with_entity_evolution(topo, solid, distance).map(|_| ())),
        _ => {
            // A shell opened at the first face: the same wall builder.
            let open = solid_faces(topo, solid).unwrap()[0];
            ops(shell_v2(topo, solid, distance, &[open]).map(|_| ()))
        }
    }
}

#[derive(Debug)]
enum RouteError {
    Native(OffsetError),
    Ops(OperationsError),
}

const ROUTES: usize = 7;

#[test]
fn trimmed_curved_edge_offsets_refuse_typed_and_atomically() {
    for (name, fixture) in FIXTURES {
        for scale in [1e-3, 1.0, 1e3] {
            for placed in [false, true] {
                // The campaign's outward 0.25, a smaller outward step and an
                // inward one. Inward −0.25 is excluded: the crossing
                // cylinders' floor slab is 0.5 thick, so it is the typed
                // collapse refusal, which runs first and stays covered by
                // `regress_opseq_offset_collapse.rs`.
                for distance in [0.25, 0.1, -0.1] {
                    for route in 0..ROUTES {
                        let label = format!(
                            "{name} scale={scale} placed={placed} d={distance} route={route}"
                        );
                        let mut topo = Topology::new();
                        let (solid, expected) = fixture(&mut topo, scale);
                        // The fixture is the generated geometry: judged in
                        // its construction frame, before the rigid placement.
                        if expected.is_nan() {
                            for ((x, y, z), want) in TORUS_SLOT_PROBES {
                                let p = Point3::new(x * scale, y * scale, z * scale);
                                let got =
                                    classify_point(&topo, solid, p, &ClassifyOptions::default())
                                        .unwrap();
                                assert_eq!(got, want, "{label}: probe {p:?}");
                            }
                        } else {
                            let volume = solid_volume(&topo, solid, 1e-4 * scale)
                                .unwrap_or_else(|e| panic!("{label}: {e:?}"));
                            assert!(
                                (volume - expected).abs() <= 2e-6 * expected,
                                "{label}: source volume {volume} vs independent {expected}"
                            );
                        }
                        if placed {
                            let m = Mat4::translation(11.0 * scale, -7.0 * scale, 5.0 * scale)
                                * Mat4::rotation_z(0.7)
                                * Mat4::rotation_x(0.3);
                            transform_solid(&mut topo, solid, &m).unwrap();
                        }

                        let before = live_state(&topo);
                        let bytes = serialize_solids(&topo, &[solid]).unwrap();
                        let slots = topo.allocated_slot_count();
                        let error =
                            run_route(&mut topo, route, solid, distance * scale).expect_err(&label);
                        match &error {
                            RouteError::Native(
                                native @ OffsetError::UnsupportedTrimmedCurvedEdge { curve, .. },
                            ) => {
                                assert_eq!(native.refusal_kind(), RefusalKind::Unsupported);
                                assert!(
                                    matches!(*curve, "circle" | "nurbs_curve"),
                                    "{label}: {curve}"
                                );
                            }
                            RouteError::Ops(OperationsError::Unsupported { operation, reason }) => {
                                let want = if route == ROUTES - 1 {
                                    "shell"
                                } else {
                                    "offset"
                                };
                                assert_eq!(*operation, want, "{label}");
                                assert!(reason.contains("trimmed"), "{label}: {reason}");
                            }
                            other => panic!("{label}: mistyped refusal {other:?}"),
                        }
                        assert_eq!(live_state(&topo), before, "{label}: live model changed");
                        assert_eq!(serialize_solids(&topo, &[solid]).unwrap(), bytes, "{label}");
                        assert_eq!(
                            topo.allocated_slot_count(),
                            slots,
                            "{label}: refused before construction, so no slot is spent"
                        );
                    }
                }
            }
        }
    }
}

/// The class is the boundary, not the boolean: the primitives these seeds
/// start from, whose curved edges are whole closed rims, still offset.
#[test]
fn whole_rim_primitives_of_the_same_seeds_still_offset() {
    let mut topo = Topology::new();
    for (solid, expected) in [
        (
            make_cylinder(&mut topo, 6.5, 3.5).unwrap(),
            PI * 6.75 * 6.75 * 4.0,
        ),
        (make_box(&mut topo, 7.0, 4.5, 3.0).unwrap(), 7.5 * 5.0 * 3.5),
    ] {
        let result = offset_solid_v2(&mut topo, solid, 0.25).unwrap();
        let volume = solid_volume(&topo, result, 1e-4).unwrap();
        assert!(
            (volume - expected).abs() <= 1e-3 * expected,
            "{volume} vs {expected}"
        );
    }
    for solid in [
        make_sphere(&mut topo, 2.5, 16).unwrap(),
        make_torus(&mut topo, 8.0, 4.0, 16).unwrap(),
    ] {
        let before = solid_volume(&topo, solid, 1e-4).unwrap();
        let result = offset_solid_v2(&mut topo, solid, 0.25).unwrap();
        assert!(solid_volume(&topo, result, 1e-4).unwrap() > before);
    }
}

/// A straight box edge stored as the first span of a spline that turns away
/// after its trim is still a straight edge: the offset builds, exactly the
/// `1.5³` cube. Review finding on #2212 (the check once read the whole net).
#[test]
fn a_spline_edge_bending_only_past_its_trim_still_offsets() {
    use remus_math::nurbs::curve::NurbsCurve;
    use remus_topology::edge::EdgeCurve;
    use remus_topology::explorer::solid_edges;

    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    let origin = Point3::new(0.0, 0.0, 0.0);
    let x = Point3::new(1.0, 0.0, 0.0);
    let (edge_id, forward) = solid_edges(&topo, solid)
        .unwrap()
        .into_iter()
        .find_map(|id| {
            let edge = topo.edge(id).unwrap();
            let a = topo.vertex(edge.start()).unwrap().point();
            let b = topo.vertex(edge.end()).unwrap().point();
            if (a - origin).length() < 1e-12 && (b - x).length() < 1e-12 {
                Some((id, true))
            } else if (a - x).length() < 1e-12 && (b - origin).length() < 1e-12 {
                Some((id, false))
            } else {
                None
            }
        })
        .expect("the box has an edge from the origin along x");
    let spline = NurbsCurve::new(
        1,
        vec![0.0, 0.0, 1.0, 2.0, 2.0],
        vec![origin, x, Point3::new(1.0, 1.0, 1.0)],
        vec![1.0; 3],
    )
    .unwrap();
    let edge = topo.edge_mut(edge_id).unwrap();
    edge.set_curve(EdgeCurve::NurbsCurve(spline));
    edge.set_trim(Some(if forward { (0.0, 1.0) } else { (1.0, 0.0) }));

    let result = offset_solid_v2(&mut topo, solid, 0.25).unwrap();
    let volume = solid_volume(&topo, result, 1e-4).unwrap();
    assert!((volume - 3.375).abs() <= 1e-9, "{volume}");
}
