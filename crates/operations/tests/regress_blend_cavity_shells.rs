//! Blends and shell on a solid with a cavity.
//!
//! The rolling-ball fillet, the flat chamfer, the variable and v1 fillets and
//! `shell` rebuild the outer shell alone. On a hollow solid they used to return
//! the rebuilt outer shell with the cavity deleted: the result validated and
//! its volume was off only by the cavity's 8 mm³. Those engines now refuse a
//! solid with cavity shells; the v2 fillet routes it to the walking builder,
//! which carries the cavity through when the band stays clear of it and
//! refuses otherwise. The cascade's section round, tried last, certifies the
//! clearance about a whole rim, which the walking builder cannot.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, missing_docs)]
#![allow(deprecated)]

use std::f64::consts::PI;

use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::blend_ops::{chamfer_distance_angle, chamfer_v2, fillet_cascade, fillet_v2};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::fillet::{FilletRadiusLaw, fillet_rolling_ball, fillet_variable};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::transform::transform_solid;
use remus_operations::validate;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::solid_edges;
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

const R: f64 = 2.0;
const CAVITY: f64 = 8.0;

/// A 20³ box with a sealed 2³ cavity at `corner`.
fn hollow_box(topo: &mut Topology, corner: f64) -> SolidId {
    hollow_box_at(topo, [corner; 3])
}

/// A 20³ box with a sealed 2³ cavity whose minimum corner is `corner`.
fn hollow_box_at(topo: &mut Topology, corner: [f64; 3]) -> SolidId {
    hollow_box_with_size(topo, corner, 2.0)
}

fn hollow_box_with_size(topo: &mut Topology, corner: [f64; 3], size: f64) -> SolidId {
    let blank = make_box(topo, 20.0, 20.0, 20.0).unwrap();
    let tool = make_box(topo, size, size, size).unwrap();
    transform_solid(
        topo,
        tool,
        &Mat4::translation(corner[0], corner[1], corner[2]),
    )
    .unwrap();
    let solid = boolean(topo, BooleanOp::Cut, blank, tool).unwrap();
    assert_eq!(
        topo.solid(solid).unwrap().inner_shells().len(),
        1,
        "premise: hollow"
    );
    solid
}

fn near(p: Point3, q: [f64; 3]) -> bool {
    (p.x() - q[0]).abs() < 1e-9 && (p.y() - q[1]).abs() < 1e-9 && (p.z() - q[2]).abs() < 1e-9
}

/// The edge from (0, 0, 20) to (20, 0, 20).
fn top_front_edge(topo: &Topology, solid: SolidId) -> EdgeId {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&e| {
            let edge = topo.edge(e).unwrap();
            let a = topo.vertex(edge.start()).unwrap().point();
            let b = topo.vertex(edge.end()).unwrap().point();
            (near(a, [0.0, 0.0, 20.0]) && near(b, [20.0, 0.0, 20.0]))
                || (near(b, [0.0, 0.0, 20.0]) && near(a, [20.0, 0.0, 20.0]))
        })
        .expect("top front edge")
}

/// The z = 20 face.
fn top_face(topo: &Topology, solid: SolidId) -> FaceId {
    remus_topology::explorer::solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&f| {
            let face = topo.face(f).unwrap();
            face.effective_plane_normal().is_some_and(|n| n.z() > 0.9)
                && topo
                    .wire(face.outer_wire())
                    .unwrap()
                    .edges()
                    .iter()
                    .all(|oe| {
                        let edge = topo.edge(oe.edge()).unwrap();
                        (topo.vertex(edge.start()).unwrap().point().z() - 20.0).abs() < 1e-9
                    })
        })
        .expect("top face")
}

fn fillet_volume() -> f64 {
    8000.0 - CAVITY - (R * R - PI * R * R / 4.0) * 20.0
}

/// The result keeps its cavity shell, validates, and measures `expected`.
fn assert_keeps_cavity(topo: &Topology, label: &str, solid: SolidId, expected: f64) {
    assert_eq!(
        topo.solid(solid).unwrap().inner_shells().len(),
        1,
        "{label}: cavity shell dropped"
    );
    let report = validate::validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {:#?}", report.issues);
    let volume = solid_volume(topo, solid, 1e-4).unwrap();
    assert!(
        (volume - expected).abs() < 1e-3,
        "{label}: volume {volume}, expected {expected}"
    );
}

/// The engine refuses with a typed `Unsupported` and leaves the arena as it was.
fn assert_refuses_unchanged(
    label: &str,
    run: impl FnOnce(&mut Topology, SolidId) -> Result<(), OperationsError>,
) {
    let mut topo = Topology::new();
    let solid = hollow_box(&mut topo, 9.0);
    let before = (
        topo.num_faces(),
        topo.num_loops(),
        topo.num_coedges(),
        topo.num_pcurves(),
    );
    let error = run(&mut topo, solid).expect_err(label);
    assert!(
        matches!(error, OperationsError::Unsupported { .. }),
        "{label}: expected Unsupported, got {error}"
    );
    let after = (
        topo.num_faces(),
        topo.num_loops(),
        topo.num_coedges(),
        topo.num_pcurves(),
    );
    assert_eq!(before, after, "{label}: refusal left entities behind");
}

#[test]
fn fillet_cascade_keeps_a_cavity() {
    let mut topo = Topology::new();
    let solid = hollow_box(&mut topo, 9.0);
    let edge = top_front_edge(&topo, solid);
    let result = fillet_cascade(&mut topo, solid, &[edge], R).unwrap();
    assert_keeps_cavity(&topo, "fillet_cascade", result.solid, fillet_volume());
}

#[test]
fn fillet_v2_keeps_a_cavity() {
    let mut topo = Topology::new();
    let solid = hollow_box(&mut topo, 9.0);
    let edge = top_front_edge(&topo, solid);
    let result = fillet_v2(&mut topo, solid, &[edge], R).unwrap();
    assert_keeps_cavity(&topo, "fillet_v2", result.solid, fillet_volume());
}

fn live_counts(topo: &Topology) -> [usize; 9] {
    [
        topo.num_vertices(),
        topo.num_edges(),
        topo.num_wires(),
        topo.num_faces(),
        topo.num_shells(),
        topo.num_solids(),
        topo.num_loops(),
        topo.num_coedges(),
        topo.num_pcurves(),
    ]
}

fn assert_cavity_refusal(
    topo: &mut Topology,
    solid: SolidId,
    run: impl FnOnce(&mut Topology) -> Result<(), OperationsError>,
) {
    let before = remus_io::arena_io::serialize_solid(topo, solid).unwrap();
    let counts = live_counts(topo);
    let error = run(topo).expect_err("uncertified cavity clearance must refuse");
    assert!(
        matches!(error, OperationsError::Unsupported { .. }),
        "{error}"
    );
    assert_eq!(live_counts(topo), counts, "refusal leaked live entities");
    assert_eq!(
        remus_io::arena_io::serialize_solid(topo, solid).unwrap(),
        before,
        "refusal changed the input geometry or topology"
    );
}

#[test]
fn walking_fillet_refuses_consumed_and_opened_cavities_without_mutation() {
    for (corner, size) in [([9.0, 0.1, 19.7], 0.2), ([9.0, 0.1, 17.9], 2.0)] {
        for cascade in [false, true] {
            let mut topo = Topology::new();
            let solid = hollow_box_with_size(&mut topo, corner, size);
            let edge = top_front_edge(&topo, solid);
            assert_cavity_refusal(&mut topo, solid, |topo| {
                if cascade {
                    fillet_cascade(topo, solid, &[edge], R).map(drop)
                } else {
                    fillet_v2(topo, solid, &[edge], R).map(drop)
                }
            });
        }
    }
}

/// Split one shared line without changing either support face or the solid.
fn split_top_front_edge(topo: &mut Topology, solid: SolidId) -> EdgeId {
    let original = top_front_edge(topo, solid);
    let edge = topo.edge(original).unwrap();
    let (start, end) = (edge.start(), edge.end());
    let middle = topo.add_vertex(Vertex::new(Point3::new(5.0, 0.0, 20.0), 1e-7));
    let first = topo.add_edge(Edge::new(start, middle, EdgeCurve::Line));
    let second = topo.add_edge(Edge::new(middle, end, EdgeCurve::Line));
    let faces = topo
        .shell(topo.solid(solid).unwrap().outer_shell())
        .unwrap()
        .faces()
        .to_vec();
    for face in faces {
        let wire_id = topo.face(face).unwrap().outer_wire();
        let wire = topo.wire(wire_id).unwrap();
        if !wire.edges().iter().any(|edge| edge.edge() == original) {
            continue;
        }
        let mut replacement = Vec::new();
        for &oriented in wire.edges() {
            if oriented.edge() != original {
                replacement.push(oriented);
            } else if oriented.is_forward() {
                replacement.extend([
                    OrientedEdge::new(first, true),
                    OrientedEdge::new(second, true),
                ]);
            } else {
                replacement.extend([
                    OrientedEdge::new(second, false),
                    OrientedEdge::new(first, false),
                ]);
            }
        }
        topo.replace_boundary_wire(wire_id, Wire::new(replacement, true).unwrap())
            .unwrap();
    }
    if topo.vertex(start).unwrap().point().x() < 5.0 {
        first
    } else {
        second
    }
}

#[test]
fn walking_fillet_checks_cavities_along_the_full_propagated_spine() {
    let mut topo = Topology::new();
    let solid = hollow_box_with_size(&mut topo, [15.0, 0.1, 19.7], 0.2);
    let seed = split_top_front_edge(&mut topo, solid);
    assert!(validate::validate_solid(&topo, solid).unwrap().is_valid());
    let chain = remus_blend::g1_chain::expand_g1_chain(
        &topo,
        solid,
        &[seed],
        remus_math::tolerance::Tolerance::new(),
    )
    .unwrap();
    assert_eq!(
        chain.len(),
        2,
        "premise: selected x=0..5 propagates to x=20"
    );
    assert_cavity_refusal(&mut topo, solid, |topo| {
        fillet_v2(topo, solid, &[seed], R).map(drop)
    });
}

#[test]
fn walking_blends_refuse_uncertified_curved_support_clearance() {
    for operation in ["fillet", "chamfer", "chamfer-angle"] {
        let mut topo = Topology::new();
        let blank = make_cylinder(&mut topo, 10.0, 20.0).unwrap();
        let tool = make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();
        transform_solid(&mut topo, tool, &Mat4::translation(0.0, 0.0, 9.0)).unwrap();
        let solid = boolean(&mut topo, BooleanOp::Cut, blank, tool).unwrap();
        assert_eq!(topo.solid(solid).unwrap().inner_shells().len(), 1);
        let rim = solid_edges(&topo, solid)
            .unwrap()
            .into_iter()
            .find(|&id| {
                let edge = topo.edge(id).unwrap();
                matches!(edge.curve(), EdgeCurve::Circle(_))
                    && (topo.vertex(edge.start()).unwrap().point().z() - 20.0).abs() < 1e-9
            })
            .unwrap();
        assert_cavity_refusal(&mut topo, solid, |topo| match operation {
            "fillet" => fillet_v2(topo, solid, &[rim], R).map(drop),
            "chamfer" => chamfer_v2(topo, solid, &[rim], R, R).map(drop),
            _ => chamfer_distance_angle(topo, solid, &[rim], R, PI / 4.0).map(drop),
        });
        if operation != "fillet" {
            continue;
        }
        // The cascade goes on to read the rim's section, where the cavity is
        // certified clear: the corner's spandrel turned about the axis.
        let result = fillet_cascade(&mut topo, solid, &[rim], R).unwrap();
        let area = R * R * (1.0 - PI / 4.0);
        let centroid = R * 3.0_f64.mul_add(-PI, 10.0) / (3.0 * (4.0 - PI));
        let expected = PI * 2000.0 - CAVITY - 2.0 * PI * (10.0 - centroid) * area;
        assert_keeps_cavity(&topo, "rim round", result.solid, expected);
    }
}

#[test]
fn cavity_fillet_refuses_vertex_blends_and_slanted_end_caps() {
    for slanted_cap in [false, true] {
        let mut topo = Topology::new();
        let solid = hollow_box(&mut topo, 9.0);
        let seed = top_front_edge(&topo, solid);
        let mut selection = vec![seed];
        if slanted_cap {
            // Shear x by z: the support pair stays perpendicular, while both
            // terminal caps tilt away from the spine's cross-section plane.
            transform_solid(
                &mut topo,
                solid,
                &Mat4([
                    [1.0, 0.0, 0.5, 0.0],
                    [0.0, 1.0, 0.0, 0.0],
                    [0.0, 0.0, 1.0, 0.0],
                    [0.0, 0.0, 0.0, 1.0],
                ]),
            )
            .unwrap();
        } else {
            let end = topo.edge(seed).unwrap().start();
            selection.push(
                solid_edges(&topo, solid)
                    .unwrap()
                    .into_iter()
                    .find(|&id| {
                        let edge = topo.edge(id).unwrap();
                        id != seed && (edge.start() == end || edge.end() == end)
                    })
                    .unwrap(),
            );
        }
        assert_cavity_refusal(&mut topo, solid, |topo| {
            fillet_v2(topo, solid, &selection, R).map(drop)
        });
    }
}

/// A cavity one unit under both faces of the filleted edge: an r = 4 band
/// removes material down to 4 - 4/sqrt(2) = 1.17 from each face along the
/// bisector, through the cavity's corner. The walking builder would carry the
/// cavity shell through unchanged, so the result would overlap it.
#[test]
fn walking_fillet_refuses_a_cavity_within_reach() {
    for (label, run) in [
        (
            "fillet_v2",
            (|topo, solid, edge| fillet_v2(topo, solid, &[edge], 4.0).map(drop))
                as fn(&mut Topology, SolidId, EdgeId) -> Result<(), OperationsError>,
        ),
        ("fillet_cascade", |topo, solid, edge| {
            fillet_cascade(topo, solid, &[edge], 4.0).map(drop)
        }),
    ] {
        let mut topo = Topology::new();
        let solid = hollow_box_at(&mut topo, [9.0, 1.0, 17.0]);
        let edge = top_front_edge(&topo, solid);
        let before = (topo.num_faces(), topo.num_loops(), topo.num_coedges());
        let error = run(&mut topo, solid, edge).expect_err(label);
        assert!(
            matches!(error, OperationsError::Unsupported { .. }),
            "{label}: expected Unsupported, got {error}"
        );
        assert_eq!(
            (topo.num_faces(), topo.num_loops(), topo.num_coedges()),
            before,
            "{label}: refusal left entities behind"
        );
    }
}

#[test]
fn outer_shell_engines_refuse_a_cavity() {
    assert_refuses_unchanged("fillet_rolling_ball", |topo, solid| {
        let edge = top_front_edge(topo, solid);
        fillet_rolling_ball(topo, solid, &[edge], R).map(drop)
    });
    assert_refuses_unchanged("fillet_variable", |topo, solid| {
        let edge = top_front_edge(topo, solid);
        fillet_variable(topo, solid, &[(edge, FilletRadiusLaw::Constant(R))]).map(drop)
    });
    assert_refuses_unchanged("fillet (v1)", |topo, solid| {
        let edge = top_front_edge(topo, solid);
        remus_operations::fillet::fillet(topo, solid, &[edge], R).map(drop)
    });
}

/// The planar rebuild and the walking chamfer refuse a hollow planar line;
/// the section cut behind them carries the cavity along.
#[test]
fn a_chamfered_hollow_box_keeps_its_cavity() {
    type Engine = fn(&mut Topology, SolidId, EdgeId) -> Result<SolidId, OperationsError>;
    let engines: [(&str, Engine); 2] = [
        ("chamfer", |topo, solid, edge| {
            remus_operations::chamfer::chamfer(topo, solid, &[edge], R)
        }),
        ("chamfer_v2", |topo, solid, edge| {
            chamfer_v2(topo, solid, &[edge], R, R).map(|result| result.solid)
        }),
    ];
    for (label, engine) in engines {
        let mut topo = Topology::new();
        let solid = hollow_box(&mut topo, 9.0);
        let edge = top_front_edge(&topo, solid);
        let result = engine(&mut topo, solid, edge).unwrap();
        let expected = 8000.0 - CAVITY - R * R / 2.0 * 20.0;
        assert_keeps_cavity(&topo, label, result, expected);
    }
}

#[test]
fn shell_refuses_a_cavity() {
    // The cavity at [1, 3]³ lies inside the 4-thick wall the shell would build.
    let mut topo = Topology::new();
    let solid = hollow_box(&mut topo, 1.0);
    let top = top_face(&topo, solid);
    let before = (
        topo.num_faces(),
        topo.num_loops(),
        topo.num_coedges(),
        topo.num_pcurves(),
    );
    let error = remus_operations::shell_op::shell(&mut topo, solid, 4.0, &[top]).unwrap_err();
    assert!(
        matches!(error, OperationsError::Unsupported { .. }),
        "expected Unsupported, got {error}"
    );
    let after = (
        topo.num_faces(),
        topo.num_loops(),
        topo.num_coedges(),
        topo.num_pcurves(),
    );
    assert_eq!(before, after);
}

#[test]
fn solid_without_a_cavity_keeps_the_planar_engines() {
    // Control: the refusal is cavity-gated, not a change to the planar routes.
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();
    let edge = top_front_edge(&topo, solid);
    let result = fillet_v2(&mut topo, solid, &[edge], R).unwrap();
    assert_eq!(
        result.engine,
        remus_operations::blend_ops::BlendEngine::RollingBall
    );
    let volume = solid_volume(&topo, result.solid, 1e-4).unwrap();
    assert!(
        (volume - (fillet_volume() + CAVITY)).abs() < 1e-3,
        "{volume}"
    );
}

#[test]
fn translating_a_hollow_fillet_preserves_every_source_vertex() {
    let mut topo = Topology::new();
    let solid = hollow_box(&mut topo, 9.);
    let edge = top_front_edge(&topo, solid);
    let vertices = |t: &Topology, s| {
        remus_topology::explorer::solid_vertices(t, s)
            .unwrap()
            .into_iter()
            .map(|v| (v, t.vertex(v).unwrap().point()))
            .collect::<Vec<_>>()
    };
    let source = vertices(&topo, solid);
    assert_eq!(source.len(), 16);
    let result = fillet_cascade(&mut topo, solid, &[edge], 0.35).unwrap();
    let before = vertices(&topo, result.solid);
    transform_solid(&mut topo, result.solid, &Mat4::translation(30., 0., 0.)).unwrap();
    assert_eq!(source, vertices(&topo, solid));
    for (v, p) in before {
        assert!(
            (topo.vertex(v).unwrap().point() - p - remus_math::vec::Vec3::new(30., 0., 0.))
                .length()
                < 1e-10
        );
    }
}
