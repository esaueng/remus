//! Remus #1831: round-trip the curved cut through the arena and STEP.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use remus_algo::bop::BooleanOp as GfaOp;
use remus_algo::error::AlgoError;
use remus_algo::gfa::boolean_with_context;
use remus_io::arena_io::{deserialize_solid, serialize_solid};
use remus_io::step::{reader::read_step, writer::write_step};
use remus_math::context::OperationContext;
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::make_cylinder;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::solid_edges;
use remus_topology::solid::SolidId;

const TARGET: &str = include_str!("data/issue_1242_swept_tube_target.step");
const TOOL: &str = include_str!("data/issue_1242_annular_tool.step");

fn read_one(topo: &mut Topology, step: &str) -> SolidId {
    let solids = read_step(step, topo).expect("read one STEP solid");
    assert_eq!(solids.len(), 1);
    solids[0]
}

#[test]
fn curved_cut_serializes_and_round_trips_through_step() {
    let mut operands = Topology::new();
    let target = read_one(&mut operands, TARGET);
    let tool = read_one(&mut operands, TOOL);
    let cut = boolean(&mut operands, BooleanOp::Cut, target, tool).expect("curved cut");

    let arena = serialize_solid(&operands, cut).expect("serialize curved cut");
    let mut decoded = Topology::new();
    let cut = deserialize_solid(&arena, &mut decoded).expect("decode curved cut");

    let step = write_step(&decoded, &[cut]).expect("export STEP");
    let mut imported = Topology::new();
    let cut = read_one(&mut imported, &step);
    let volume = solid_volume(&imported, cut, 0.005).expect("read cut volume");
    assert!((volume - 175.430_430).abs() < 0.005, "cut volume: {volume}");

    let removed = Point3::new(6.175_785_17, 1.031_013_2, 4.870_290_36);
    let kept = Point3::new(2.0, 1.0, 4.14);
    assert_eq!(
        classify_point(&imported, cut, removed, 0.01, 1e-7).unwrap(),
        PointClassification::Outside
    );
    assert_eq!(
        classify_point(&imported, cut, kept, 0.01, 1e-7).unwrap(),
        PointClassification::Inside
    );
}

/// A cap between the operation's tolerance and what a loose fit needs.
const TIGHT_CAP: f64 = 2e-7;

/// The curved cut once left a fitted section 4.9e-7 from its vertices and
/// was refused under this cap. The section of the tube is now fitted onto
/// the torus, so the same cut needs no loosened edge.
#[test]
fn curved_cut_ends_its_fitted_edges_on_their_vertices_under_a_tight_cap() {
    let mut topo = Topology::new();
    let target = read_one(&mut topo, TARGET);
    let tool = read_one(&mut topo, TOOL);
    let context = OperationContext::new().with_max_entity_tolerance(TIGHT_CAP);

    let cut = boolean_with_context(&mut topo, GfaOp::Cut, target, tool, &context)
        .expect("every fitted edge ends within the cap");

    let mut fitted = 0;
    for id in solid_edges(&topo, cut).unwrap() {
        let edge = topo.edge(id).unwrap();
        let EdgeCurve::NurbsCurve(curve) = edge.curve() else {
            continue;
        };
        fitted += 1;
        let (from, to) = edge.strict_domain().unwrap();
        for (t, vertex) in [(from, edge.start()), (to, edge.end())] {
            let gap = (curve.evaluate(t) - topo.vertex(vertex).unwrap().point()).length();
            assert!(gap < 1e-9, "{id:?} ends {gap:e} from its vertex");
        }
        assert!(
            edge.tolerance().is_none_or(|stated| stated <= 1e-7),
            "{id:?} was loosened"
        );
    }
    assert!(fitted > 0, "the cut has no fitted section");
}

/// Two crossing cylinders whose fitted section ends 1.6e-6 from a vertex.
/// The default cap admits that edge. The tight one refuses the cut and
/// leaves the document as it was.
#[test]
fn crossing_cylinders_refuse_when_a_fitted_edge_exceeds_the_entity_tolerance_cap() {
    let mut topo = Topology::new();
    let blank = make_cylinder(&mut topo, 6.0, 20.0).unwrap();
    let tool = make_cylinder(&mut topo, 5.0, 20.0).unwrap();
    let placement = Mat4::translation(3.0, 0.0, -4.0) * Mat4::rotation_x(1.2);
    transform_solid(&mut topo, tool, &placement).unwrap();
    let counts = |topo: &Topology| {
        (
            topo.num_vertices(),
            topo.num_edges(),
            topo.num_faces(),
            topo.num_solids(),
        )
    };
    let before = counts(&topo);

    let context = OperationContext::new().with_max_entity_tolerance(TIGHT_CAP);
    let error = boolean_with_context(&mut topo, GfaOp::Cut, blank, tool, &context)
        .expect_err("the measured edge deviation exceeds this operation's cap");
    assert!(
        matches!(&error, AlgoError::FaceSplitFailed(reason)
            if reason.contains("above the entity tolerance cap")),
        "unexpected refusal: {error}"
    );
    assert_eq!(counts(&topo), before);

    boolean_with_context(&mut topo, GfaOp::Cut, blank, tool, &OperationContext::new())
        .expect("the default cap admits the measured edge");
}
