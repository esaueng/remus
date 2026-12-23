//! The merged-boss retry ([`super::fillet_on_merged_boss`]) on its own,
//! with the arena counted immediately before and after it: a retry that
//! stands down leaves the arena exactly as it found it, and one that stands
//! leaves its result and nothing else behind (no scratch solid, no holder
//! of displaced cycles, no wire without a face).
//!
//! The fixture is a 30 x 18 x 24 block fused with an R12 boss on its corner
//! edge, the boss turned about its axis so its side comes out of the fuse
//! in pieces; the selection is the convex top edge along y = 0, the concave
//! ruling below its end and the concave top arc.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve, EdgeId};
use remus_topology::explorer::solid_edges;
use remus_topology::solid::SolidId;
use remus_topology::transaction::RollbackSnapshot;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

use super::fillet_on_merged_boss;
use crate::boolean::{BooleanOp, boolean};
use crate::primitives::{make_box, make_cylinder};
use crate::transform::transform_solid;

const BOSS: f64 = 12.0;
const TOP: f64 = 24.0;

fn body(topo: &mut Topology, seam_deg: f64) -> SolidId {
    let boss = make_cylinder(topo, BOSS, 40.0).unwrap();
    transform_solid(topo, boss, &Mat4::rotation_z(seam_deg.to_radians())).unwrap();
    let block = make_box(topo, 30.0, 18.0, TOP).unwrap();
    boolean(topo, BooleanOp::Fuse, block, boss).unwrap()
}

fn ends(topo: &Topology, edge: EdgeId) -> (Point3, Point3) {
    let data = topo.edge(edge).unwrap();
    (
        topo.vertex(data.start()).unwrap().point(),
        topo.vertex(data.end()).unwrap().point(),
    )
}

fn edge_between(topo: &Topology, solid: SolidId, a: Point3, b: Point3) -> EdgeId {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&edge| {
            let (p, q) = ends(topo, edge);
            ((p - a).length() < 1e-6 && (q - b).length() < 1e-6)
                || ((p - b).length() < 1e-6 && (q - a).length() < 1e-6)
        })
        .unwrap_or_else(|| panic!("no edge {a:?}-{b:?}"))
}

/// The convex top edge, the concave ruling and the arc pieces `keep` takes
/// by the angles (degrees from +X) of their ends, lower first.
fn selection(topo: &Topology, solid: SolidId, keep: impl Fn(f64, f64) -> bool) -> Vec<EdgeId> {
    let p = Point3::new;
    let on_arc = |q: Point3| {
        (q.z() - TOP).abs() < 1e-6
            && (q.x().hypot(q.y()) - BOSS).abs() < 1e-6
            && q.x() > -1e-6
            && q.y() > -1e-6
    };
    let angle = |q: Point3| q.y().atan2(q.x()).to_degrees();
    let mut edges = vec![
        edge_between(topo, solid, p(BOSS, 0.0, TOP), p(30.0, 0.0, TOP)),
        edge_between(topo, solid, p(BOSS, 0.0, TOP), p(BOSS, 0.0, 0.0)),
    ];
    edges.extend(
        solid_edges(topo, solid)
            .unwrap()
            .into_iter()
            .filter(|&edge| {
                let (a, b) = ends(topo, edge);
                matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(_))
                    && on_arc(a)
                    && on_arc(b)
                    && keep(angle(a).min(angle(b)), angle(a).max(angle(b)))
            }),
    );
    edges
}

/// Live solids, shells, faces, wires, edges and vertices.
fn census(topo: &Topology) -> [usize; 6] {
    [
        topo.solids().len(),
        topo.shells().len(),
        topo.faces().len(),
        topo.wires().len(),
        topo.edges().len(),
        topo.vertices().len(),
    ]
}

/// The indices of the live solids.
fn live_solid_ids(topo: &Topology) -> std::collections::BTreeSet<usize> {
    topo.solids().iter().map(|(id, _)| id.index()).collect()
}

/// Live wires no live face holds as a boundary.
fn standalone_wires(topo: &Topology) -> usize {
    let held: std::collections::BTreeSet<usize> = topo
        .faces()
        .iter()
        .flat_map(|(_, face)| {
            std::iter::once(face.outer_wire())
                .chain(face.inner_wires().iter().copied())
                .map(remus_topology::wire::WireId::index)
        })
        .collect();
    topo.wires()
        .iter()
        .filter(|(wire, _)| !held.contains(&wire.index()))
        .count()
}

/// Live solids of one face: a holder of displaced cycles.
fn one_face_solids(topo: &Topology) -> usize {
    topo.solids()
        .iter()
        .filter(|(_, solid)| {
            topo.shell(solid.outer_shell())
                .is_ok_and(|shell| shell.faces().len() == 1)
        })
        .count()
}

/// An unrelated standalone wire over a retired edge: solid deletion walks
/// standalone wires as roots and refuses over it.
fn add_wire_over_a_retired_edge(topo: &mut Topology) {
    let a = topo.add_vertex(Vertex::new(Point3::new(100.0, 0.0, 0.0), 1e-7));
    let b = topo.add_vertex(Vertex::new(Point3::new(101.0, 0.0, 0.0), 1e-7));
    let snapshot = RollbackSnapshot::capture(topo);
    let retired = topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
    snapshot.restore(topo);
    assert!(topo.edge(retired).is_err(), "the edge is retired");
    topo.add_wire(Wire::new(vec![OrientedEdge::new(retired, true)], false).unwrap());
}

/// With the seam on the corner the stepped route itself can finish. Its
/// transaction must keep the complete blend, including its face record.
#[test]
fn a_complete_stepped_fillet_commits() {
    let mut topo = Topology::new();
    let input = body(&mut topo, 0.0);
    let edges = selection(&topo, input, |_, _| true);
    let result = super::transactional(&mut topo, |t| {
        super::fillet_touching_features_in_steps(t, input, &edges, 1.0)
    })
    .unwrap()
    .expect("the complete selection builds in steps");
    assert_ne!(result.solid, input);
    assert_eq!(result.succeeded, edges);
    assert!(result.face_origins.is_some());
    for solid in [input, result.solid] {
        assert!(
            crate::validate::validate_solid(&topo, solid)
                .unwrap()
                .is_valid()
        );
    }
}

/// A retry that stands down, whatever stops it, leaves every arena as it
/// found it: stopping partway along the cut arc (before the merge's cycles
/// are spliced), a blend that keeps no face record (after they are), and a
/// scratch solid that cannot be retired (after the result is built).
#[test]
fn a_withdrawn_retry_leaves_the_arena_as_it_found_it() {
    let p = Point3::new;
    // Seam angle, the arc selected up to this angle, whether the distant
    // block edge is added, whether the arena holds a wire over a retired edge.
    let cases: [(&str, f64, f64, bool, bool); 3] = [
        ("30°, arc through 60°", 30.0, 60.0, false, false),
        ("180°, with the block edge", 180.0, 90.0, true, false),
        ("180°, scratch not retirable", 180.0, 90.0, false, true),
    ];
    for (label, seam, arc_to, block_edge, poisoned) in cases {
        let mut topo = Topology::new();
        let input = body(&mut topo, seam);
        let mut edges = selection(&topo, input, |_, hi| hi < arc_to + 1e-6);
        if block_edge {
            edges.push(edge_between(
                &topo,
                input,
                p(30.0, 18.0, 0.0),
                p(30.0, 18.0, TOP),
            ));
        }
        if poisoned {
            add_wire_over_a_retired_edge(&mut topo);
        }
        let before = census(&topo);
        let standalone = standalone_wires(&topo);
        let outcome = fillet_on_merged_boss(&mut topo, input, &edges, 1.0);
        assert!(!matches!(outcome, Ok(Some(_))), "{label}: the retry stood");
        assert_eq!(census(&topo), before, "{label}: arena after the retry");
        assert_eq!(
            standalone_wires(&topo),
            standalone,
            "{label}: standalone wires"
        );
    }
}

/// A retry that stands leaves its result and nothing else: the live solids
/// are the caller's and the result, with no holder of the cycles the splice
/// displaced and no wire without a face.
#[test]
fn a_standing_retry_leaves_only_its_result() {
    for seam in [180.0, -135.0, 30.0] {
        let mut topo = Topology::new();
        let input = body(&mut topo, seam);
        let edges = selection(&topo, input, |_, _| true);
        let solids = live_solid_ids(&topo);
        assert_eq!(standalone_wires(&topo), 0, "{seam}°: input");
        let result = fillet_on_merged_boss(&mut topo, input, &edges, 1.0)
            .unwrap()
            .unwrap_or_else(|| panic!("{seam}°: the retry stood down"));
        assert!(
            !solids.contains(&result.solid.index()),
            "{seam}°: a new result"
        );
        let mut expected = solids;
        expected.insert(result.solid.index());
        // Exactly the caller's solids and the result: no caller-owned solid
        // retired, no scratch body left live.
        assert_eq!(live_solid_ids(&topo), expected, "{seam}°: live solids");
        assert_eq!(one_face_solids(&topo), 0, "{seam}°: holder left live");
        assert_eq!(standalone_wires(&topo), 0, "{seam}°: standalone wires");
    }
}
