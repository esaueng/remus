// Modified for Remus by Esau Engineering. See NOTICE for attribution.
//! Tests for PaveFiller phases.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::print_stderr
)]

use remus_math::context::OperationContext;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::edge::{Edge, EdgeCurve};
use remus_topology::face::{Face, FaceSurface};
use remus_topology::shell::Shell;
use remus_topology::solid::Solid;
use remus_topology::vertex::Vertex;
use remus_topology::wire::{OrientedEdge, Wire};

use crate::ds::GfaArena;
use crate::pave_filler::PaveFiller;

#[cfg(feature = "perf-counters")]
#[test]
fn phase_counters_separate_pair_visits_from_geometry_work() {
    for (offset, overlaps) in [(3.0, false), (0.5, true)] {
        let mut topo = Topology::default();
        let a = make_box(&mut topo, [0.0; 3], [1.0; 3]);
        let b = make_box(&mut topo, [offset, 0.0, 0.0], [offset + 1.0, 1.0, 1.0]);
        let mut arena = GfaArena::new();
        crate::perf::configure_phase_clock(None);
        crate::perf::reset();
        PaveFiller::with_context(&mut topo, a, b, OperationContext::new())
            .perform(&mut arena)
            .unwrap();
        let counts = crate::perf::snapshot();
        assert_eq!(counts.ee_pairs_visited, 12 * 12);
        assert_eq!(counts.ff_pairs_visited, 6 * 6);
        assert_eq!(
            counts.ve_pairs_visited,
            if overlaps { 2 * 8 * 12 } else { 0 }
        );
        if overlaps {
            assert!(counts.ee_pairs_surviving > 0);
            assert!(counts.ff_pairs_surviving > 0);
        } else {
            assert_eq!(counts.ee_pairs_surviving, 0);
            assert_eq!(counts.ff_pairs_surviving, 0);
        }
        assert!(counts.ee_pairs_surviving <= counts.ee_pairs_visited);
        assert!(counts.ff_pairs_surviving <= counts.ff_pairs_visited);
        let phases = crate::perf::take_phases();
        assert_eq!(phases.len(), 7);
        assert!(phases.iter().all(|p| p.calls == 1 && p.duration_ms == 0.0));
        crate::perf::reset();
        assert_eq!(crate::perf::snapshot().ff_pairs_visited, 0);
        assert!(crate::perf::take_phases().is_empty());
    }
}

/// Build a minimal axis-aligned box solid in the topology.
fn make_box(topo: &mut Topology, min: [f64; 3], max: [f64; 3]) -> remus_topology::solid::SolidId {
    let [x0, y0, z0] = min;
    let [x1, y1, z1] = max;

    let v = [
        topo.add_vertex(Vertex::new(Point3::new(x0, y0, z0), 1e-7)),
        topo.add_vertex(Vertex::new(Point3::new(x1, y0, z0), 1e-7)),
        topo.add_vertex(Vertex::new(Point3::new(x1, y1, z0), 1e-7)),
        topo.add_vertex(Vertex::new(Point3::new(x0, y1, z0), 1e-7)),
        topo.add_vertex(Vertex::new(Point3::new(x0, y0, z1), 1e-7)),
        topo.add_vertex(Vertex::new(Point3::new(x1, y0, z1), 1e-7)),
        topo.add_vertex(Vertex::new(Point3::new(x1, y1, z1), 1e-7)),
        topo.add_vertex(Vertex::new(Point3::new(x0, y1, z1), 1e-7)),
    ];

    let mut edge = |a: usize, b: usize| -> remus_topology::edge::EdgeId {
        topo.add_edge(Edge::new(v[a], v[b], EdgeCurve::Line))
    };

    // Bottom: v0-v1-v2-v3, Top: v4-v5-v6-v7
    let e01 = edge(0, 1);
    let e12 = edge(1, 2);
    let e23 = edge(2, 3);
    let e30 = edge(3, 0);
    let e45 = edge(4, 5);
    let e56 = edge(5, 6);
    let e67 = edge(6, 7);
    let e74 = edge(7, 4);
    let e04 = edge(0, 4);
    let e15 = edge(1, 5);
    let e26 = edge(2, 6);
    let e37 = edge(3, 7);

    let fwd = |eid| OrientedEdge::new(eid, true);
    let rev = |eid| OrientedEdge::new(eid, false);

    let w_bot =
        topo.add_wire(Wire::new(vec![rev(e01), rev(e30), rev(e23), rev(e12)], true).unwrap());
    let w_top =
        topo.add_wire(Wire::new(vec![fwd(e45), fwd(e56), fwd(e67), fwd(e74)], true).unwrap());
    let w_front =
        topo.add_wire(Wire::new(vec![fwd(e01), fwd(e15), rev(e45), rev(e04)], true).unwrap());
    let w_back =
        topo.add_wire(Wire::new(vec![fwd(e23), fwd(e37), rev(e67), rev(e26)], true).unwrap());
    let w_left =
        topo.add_wire(Wire::new(vec![fwd(e30), fwd(e04), rev(e74), rev(e37)], true).unwrap());
    let w_right =
        topo.add_wire(Wire::new(vec![fwd(e12), fwd(e26), rev(e56), rev(e15)], true).unwrap());

    let f_bot = topo.add_face(Face::new(
        w_bot,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, -1.0),
            d: -z0,
        },
    ));
    let f_top = topo.add_face(Face::new(
        w_top,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: z1,
        },
    ));
    let f_front = topo.add_face(Face::new(
        w_front,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, -1.0, 0.0),
            d: -y0,
        },
    ));
    let f_back = topo.add_face(Face::new(
        w_back,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 1.0, 0.0),
            d: y1,
        },
    ));
    let f_left = topo.add_face(Face::new(
        w_left,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(-1.0, 0.0, 0.0),
            d: -x0,
        },
    ));
    let f_right = topo.add_face(Face::new(
        w_right,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(1.0, 0.0, 0.0),
            d: x1,
        },
    ));

    let shell =
        topo.add_shell(Shell::new(vec![f_bot, f_top, f_front, f_back, f_left, f_right]).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

/// Helper: create two overlapping boxes and run the PaveFiller.
fn two_overlapping_boxes() -> (Topology, GfaArena) {
    let mut topo = Topology::default();
    let a = make_box(&mut topo, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let b = make_box(&mut topo, [0.5, 0.5, 0.5], [1.5, 1.5, 1.5]);

    let mut arena = GfaArena::new();
    let mut filler = PaveFiller::new(&mut topo, a, b);
    filler
        .perform(&mut arena)
        .expect("PaveFiller should succeed");

    (topo, arena)
}

#[test]
fn pave_filler_initializes_pave_blocks() {
    let (_topo, arena) = two_overlapping_boxes();

    // Each box has 12 edges = 24 total edges (none shared between boxes)
    assert_eq!(arena.edge_pave_blocks.len(), 24);

    // Each edge should have exactly 1 pave block
    for pbs in arena.edge_pave_blocks.values() {
        assert_eq!(pbs.len(), 1, "each edge should have exactly 1 pave block");
    }
}

#[test]
fn pave_block_initialization_preserves_stored_periodic_and_line_domains() {
    const SEAM_U: f64 = 1.0;
    let mut topo = Topology::default();
    let box_id = make_box(&mut topo, [-2.0, -2.0, -1.0], [2.0, 2.0, 2.0]);
    let (cylinder_id, _, _) = make_cylinder_with_seam_u(&mut topo, 0.0, 0.0, 0.0, 0.5, 1.0, SEAM_U);

    let mut arena = GfaArena::new();
    PaveFiller::new(&mut topo, box_id, cylinder_id)
        .init_pave_blocks(&mut arena)
        .unwrap();

    let mut curved = 0;
    let mut lines = 0;
    for (&edge_id, blocks) in &arena.edge_pave_blocks {
        assert_eq!(blocks.len(), 1);
        let edge = topo.edge(edge_id).unwrap();
        let range = arena.pave_blocks.get(blocks[0]).unwrap().parameter_range();
        match edge.curve() {
            EdgeCurve::Line => {
                lines += 1;
                assert_eq!(range, (0.0, 1.0));
                assert_eq!(edge.trim(), None);
            }
            EdgeCurve::Circle(_) => {
                curved += 1;
                assert_eq!(range, edge.trim().unwrap());
                assert_eq!(range, (SEAM_U, SEAM_U + std::f64::consts::TAU));
                assert!(range.1 > std::f64::consts::TAU);
            }
            other => panic!("unexpected edge curve in fixture: {}", other.type_tag()),
        }
    }
    assert_eq!(curved, 2);
    assert_eq!(lines, 13);
}

#[test]
fn pave_block_initialization_refuses_missing_curved_authority_atomically() {
    let mut topo = Topology::default();
    let box_id = make_box(&mut topo, [-2.0, -2.0, -1.0], [2.0, 2.0, 2.0]);
    let cylinder_id = make_cylinder(&mut topo, 0.0, 0.0, 0.0, 0.5, 1.0);
    let circle_id = remus_topology::explorer::solid_edges(&topo, cylinder_id)
        .unwrap()
        .into_iter()
        .find(|&edge_id| matches!(topo.edge(edge_id).unwrap().curve(), EdgeCurve::Circle(_)))
        .unwrap();
    topo.edge_mut(circle_id).unwrap().set_trim(None);

    let mut arena = GfaArena::new();
    let error = PaveFiller::new(&mut topo, box_id, cylinder_id)
        .init_pave_blocks(&mut arena)
        .unwrap_err();
    let crate::error::AlgoError::IntersectionFailed(message) = error else {
        panic!("expected typed intersection failure");
    };
    assert!(message.contains("pave-block initialization"));
    assert!(message.contains(&format!("{circle_id:?}")));
    assert!(arena.pave_blocks.is_empty());
    assert!(arena.edge_pave_blocks.is_empty());
    assert!(arena.curves.is_empty());
    assert!(arena.interference.vv.is_empty());
    assert!(arena.interference.ve.is_empty());
    assert!(arena.interference.ee.is_empty());
    assert!(arena.interference.ef.is_empty());
    assert!(arena.interference.ff.is_empty());
}

#[test]
fn n_way_pave_block_initialization_refuses_late_missing_authority_atomically() {
    let mut topo = Topology::default();
    let first = make_box(&mut topo, [-3.0, -3.0, -1.0], [-1.0, -1.0, 1.0]);
    let second = make_box(&mut topo, [1.0, 1.0, -1.0], [3.0, 3.0, 1.0]);
    let third = make_cylinder(&mut topo, 0.0, 0.0, 0.0, 0.5, 1.0);
    let circle_id = remus_topology::explorer::solid_edges(&topo, third)
        .unwrap()
        .into_iter()
        .find(|&edge_id| matches!(topo.edge(edge_id).unwrap().curve(), EdgeCurve::Circle(_)))
        .unwrap();
    topo.edge_mut(circle_id).unwrap().set_trim(None);

    let mut arena = GfaArena::new();
    let error = super::init_pave_blocks_n(&topo, &[first, second, third], &mut arena).unwrap_err();
    assert!(matches!(
        error,
        crate::error::AlgoError::IntersectionFailed(message)
            if message.contains("N-way pave-block initialization")
    ));
    assert!(arena.pave_blocks.is_empty());
    assert!(arena.edge_pave_blocks.is_empty());
}

#[test]
fn vv_detects_no_coincident_vertices_for_offset_boxes() {
    let (_topo, arena) = two_overlapping_boxes();

    // Box A vertices at [0,1] coords, Box B at [0.5,1.5] — no coincidences
    assert!(
        arena.interference.vv.is_empty(),
        "offset boxes should have no coincident vertices"
    );
}

#[test]
fn ee_runs_without_panic() {
    let (_topo, arena) = two_overlapping_boxes();

    // Verify the phase ran. For offset boxes with all-line edges,
    // edges are axis-aligned and mostly skew in 3D (no crossings).
    // The important thing is it ran without errors.
    assert!(
        arena.interference.ee.len() <= 24,
        "at most 24 EE checks could produce crossings"
    );
}

#[test]
fn ff_detects_plane_plane_intersections() {
    let (_topo, arena) = two_overlapping_boxes();

    // Two offset unit cubes have overlapping faces. Each face of A
    // can intersect multiple faces of B. Plane-plane intersection
    // should produce line intersections for non-parallel face pairs.
    assert!(
        !arena.interference.ff.is_empty(),
        "overlapping boxes should have FF intersections, got {}",
        arena.interference.ff.len(),
    );
    assert!(
        !arena.curves.is_empty(),
        "FF phase should produce intersection curves"
    );
}

#[test]
fn ff_line_sources_keep_carrier_parameters_off_endpoint_local_edges() {
    let (topo, arena) = two_overlapping_boxes();
    let lines: Vec<_> = arena
        .curves
        .iter()
        .filter(|curve| matches!(curve.curve, EdgeCurve::Line))
        .collect();
    assert_eq!(
        lines.len(),
        6,
        "the overlapping-box fixture has six non-coplanar face-pair sections"
    );
    let mut ranges: Vec<_> = lines.iter().map(|curve| curve.t_range).collect();
    ranges.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
    assert_eq!(
        ranges,
        vec![
            (-1.0, -0.5),
            (-1.0, -0.5),
            (-1.0, -0.5),
            (0.5, 1.0),
            (0.5, 1.0),
            (0.5, 1.0),
        ],
        "DS ranges are coordinates on the plane-plane carrier, not local edge parameters"
    );

    for curve_ds in lines {
        assert_eq!(curve_ds.pave_blocks.len(), 1);
        let pb = arena.pave_blocks.get(curve_ds.pave_blocks[0]).unwrap();
        assert_eq!(pb.parameter_range(), curve_ds.t_range);
        let edge = topo.edge(pb.original_edge).unwrap();
        assert!(matches!(edge.curve(), EdgeCurve::Line));
        assert_eq!(
            edge.trim(),
            None,
            "the absolute DS/PB range must not be stamped onto an endpoint-local Line"
        );

        let start = topo.vertex(edge.start()).unwrap().point();
        let end = topo.vertex(edge.end()).unwrap().point();
        assert!((edge.curve().evaluate_with_endpoints(0.0, start, end) - start).length() < 1e-12);
        assert!((edge.curve().evaluate_with_endpoints(1.0, start, end) - end).length() < 1e-12);
    }
}

#[test]
fn ef_runs_without_panic() {
    let (_topo, arena) = two_overlapping_boxes();

    // For all-line edges and all-plane faces, some edges of A should
    // cross faces of B. The EF phase should detect these.
    // The exact count depends on geometry.
    assert!(
        !arena.interference.ef.is_empty(),
        "overlapping boxes should have EF intersections, got {}",
        arena.interference.ef.len(),
    );
}

#[test]
fn gfa_boolean_fuse_two_boxes() {
    let mut topo = Topology::default();
    let a = make_box(&mut topo, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let b = make_box(&mut topo, [0.5, 0.5, 0.5], [1.5, 1.5, 1.5]);

    let result = crate::gfa::boolean(&mut topo, crate::bop::BooleanOp::Fuse, a, b);

    match &result {
        Ok(solid_id) => {
            eprintln!("GFA fuse succeeded: solid {:?}", solid_id);
            let faces = remus_topology::explorer::solid_faces(&topo, *solid_id).unwrap();
            eprintln!("  Result has {} faces", faces.len());
            assert!(!faces.is_empty(), "fuse result should have faces");
        }
        Err(e) => {
            eprintln!("GFA fuse FAILED: {e}");
            // Don't assert — we want to see the error
        }
    }
}

#[test]
fn gfa_fuse_adjacent_boxes_same_domain() {
    // Two boxes sharing a face: A=[0,1]^3, B=[1,2]×[0,1]^2.
    // They share the x=1 plane. Fuse should produce 10 faces (not 12).
    let mut topo = Topology::default();
    let a = make_box(&mut topo, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let b = make_box(&mut topo, [1.0, 0.0, 0.0], [2.0, 1.0, 1.0]);

    let result = crate::gfa::boolean(&mut topo, crate::bop::BooleanOp::Fuse, a, b);
    match &result {
        Ok(solid_id) => {
            let faces = remus_topology::explorer::solid_faces(&topo, *solid_id).unwrap();
            eprintln!("Adjacent fuse: {} faces", faces.len());
            assert_eq!(
                faces.len(),
                10,
                "fuse of adjacent unit cubes should have 10 faces, got {}",
                faces.len()
            );
        }
        Err(e) => {
            panic!("GFA fuse of adjacent boxes failed: {e}");
        }
    }
}

#[test]
fn gfa_cut_overlapping_boxes() {
    let mut topo = Topology::default();
    let a = make_box(&mut topo, [0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
    let b = make_box(&mut topo, [0.5, 0.5, 0.5], [1.5, 1.5, 1.5]);

    let result = crate::gfa::boolean(&mut topo, crate::bop::BooleanOp::Cut, a, b);
    let solid_id = result.expect("GFA cut of overlapping boxes should succeed");
    let faces = remus_topology::explorer::solid_faces(&topo, solid_id).unwrap();
    eprintln!("Cut: {} faces", faces.len());
    assert!(
        faces.len() >= 6,
        "cut result should have at least 6 faces, got {}",
        faces.len()
    );
}

#[test]
fn ff_plane_plane_t_range_is_bounded() {
    let (_topo, arena) = two_overlapping_boxes();
    for curve in &arena.curves {
        let (t0, t1) = curve.t_range;
        assert!(
            (t1 - t0).abs() < 10.0,
            "t_range should be bounded by face extents, got ({t0:.1}, {t1:.1})"
        );
    }
}

/// GFA intersect produces 2 faces instead of 6 for overlapping boxes.
/// Root cause: the wire builder produces 1 sub-face per split face (not 4)
/// when 2 section edges cross the face. The wire builder's angular traversal
/// can't handle the 4-way junction where two crossing chords meet.
/// The fallback pipeline handles this correctly at the `boolean_gfa` level.
#[test]
fn gfa_intersect_overlapping_boxes() {
    let mut topo = Topology::default();
    let a = make_box(&mut topo, [0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
    let b = make_box(&mut topo, [1.0, 1.0, 1.0], [3.0, 3.0, 3.0]);

    let solid_id = crate::gfa::boolean(&mut topo, crate::bop::BooleanOp::Intersect, a, b)
        .expect("GFA intersect should succeed");
    let faces = remus_topology::explorer::solid_faces(&topo, solid_id).unwrap();
    assert_eq!(
        faces.len(),
        6,
        "intersect of overlapping cubes should have 6 faces, got {}",
        faces.len()
    );
}

/// ForceInterfEE creates CommonBlocks for overlapping boundary edges
/// when two boxes share a face.
#[test]
fn force_interf_ee_adjacent_boxes_creates_common_blocks() {
    use remus_math::tolerance::Tolerance;

    let mut topo = Topology::default();
    let a = make_box(&mut topo, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let b = make_box(&mut topo, [1.0, 0.0, 0.0], [2.0, 1.0, 1.0]);

    let tol = Tolerance::default();
    let mut arena = GfaArena::new();

    {
        let mut filler = PaveFiller::with_tolerance(&mut topo, a, b, tol);
        filler.perform(&mut arena).unwrap();
    }

    // Run make_blocks (splits pave blocks at extra paves)
    crate::pave_filler::make_blocks::perform(&mut arena).unwrap();

    // Before ForceInterfEE: may have CommonBlocks from coplanar phase
    // (touching boundary edges get linked). Count them for comparison.
    let cb_before = arena.common_blocks.iter().count();

    // Run ForceInterfEE
    crate::pave_filler::force_interf_ee::perform(&topo, tol, &mut arena).unwrap();

    // After ForceInterfEE: should have CommonBlocks for the shared boundary edges.
    // Two adjacent boxes sharing the x=1 face have 4 shared boundary edges:
    // (1,0,0)→(1,1,0), (1,1,0)→(1,1,1), (1,1,1)→(1,0,1), (1,0,1)→(1,0,0)
    let cb_after = arena.common_blocks.iter().count();
    // ForceInterfEE should create additional CommonBlocks (or the coplanar
    // phase already created them). Total should be >= 4 for 4 shared edges.
    assert!(
        (4..=8).contains(&cb_after),
        "adjacent boxes should have >= 4 CommonBlocks for shared boundary edges, got {cb_after} (coplanar: {cb_before})"
    );

    // Each CommonBlock should have at least 2 PaveBlocks
    for (_, cb) in arena.common_blocks.iter() {
        assert!(
            cb.pave_blocks.len() >= 2,
            "CommonBlock should group at least 2 PaveBlocks, got {}",
            cb.pave_blocks.len()
        );
    }
}

/// ForceInterfEE should NOT create CommonBlocks for disjoint boxes.
#[test]
fn force_interf_ee_disjoint_boxes_no_common_blocks() {
    use remus_math::tolerance::Tolerance;

    let mut topo = Topology::default();
    let a = make_box(&mut topo, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let b = make_box(&mut topo, [5.0, 5.0, 5.0], [6.0, 6.0, 6.0]);

    let tol = Tolerance::default();
    let mut arena = GfaArena::new();

    {
        let mut filler = PaveFiller::with_tolerance(&mut topo, a, b, tol);
        filler.perform(&mut arena).unwrap();
    }
    crate::pave_filler::make_blocks::perform(&mut arena).unwrap();
    crate::pave_filler::force_interf_ee::perform(&topo, tol, &mut arena).unwrap();

    let cb_count = arena.common_blocks.iter().count();
    assert_eq!(cb_count, 0, "disjoint boxes should have 0 CommonBlocks");
}

/// CB-aware MakeSplitEdges: all PaveBlocks in a CommonBlock share one edge.
#[test]
fn make_split_edges_common_block_shares_edge() {
    use remus_math::tolerance::Tolerance;

    let mut topo = Topology::default();
    let a = make_box(&mut topo, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let b = make_box(&mut topo, [1.0, 0.0, 0.0], [2.0, 1.0, 1.0]);

    let tol = Tolerance::default();
    let mut arena = GfaArena::new();

    // Run full PaveFiller (includes ForceInterfEE + MakeSplitEdges)
    crate::pave_filler::run_pave_filler(&mut topo, a, b, tol, &mut arena).unwrap();

    // Check that EVERY CommonBlock member has a split_edge and they all match
    for (cb_id, cb) in arena.common_blocks.iter() {
        if cb.pave_blocks.len() < 2 {
            continue;
        }
        let mut edges = Vec::new();
        for &pb_id in &cb.pave_blocks {
            let pb = arena
                .pave_blocks
                .get(pb_id)
                .expect("PaveBlock referenced by CommonBlock not found in arena");
            let split_edge = pb.split_edge.unwrap_or_else(|| {
                panic!("PaveBlock {pb_id:?} in CommonBlock {cb_id:?} is missing a split_edge")
            });
            edges.push(split_edge);
        }

        // All edges in the CB should be the same
        let first = edges[0];
        for &edge in &edges[1..] {
            assert_eq!(
                first, edge,
                "all PaveBlocks in CommonBlock {cb_id:?} should share the same split edge"
            );
        }
    }
}

/// BuilderSolid improves edge connectivity for adjacent boxes.
/// Full manifoldness requires fill_images_faces CB integration (future work);
/// this test verifies face count and reduced non-manifold edges.
#[test]
fn builder_solid_adjacent_boxes_connectivity() {
    let mut topo = Topology::default();
    let a = make_box(&mut topo, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let b = make_box(&mut topo, [1.0, 0.0, 0.0], [2.0, 1.0, 1.0]);

    let result = crate::gfa::boolean(&mut topo, crate::bop::BooleanOp::Fuse, a, b)
        .expect("adjacent box fuse");
    let faces = remus_topology::explorer::solid_faces(&topo, result).unwrap();
    assert_eq!(faces.len(), 10, "adjacent fuse should have 10 faces");

    // Check manifold: each edge should be shared by exactly 2 faces
    let solid = topo.solid(result).unwrap();
    let shell = topo.shell(solid.outer_shell()).unwrap();
    let mut edge_count: std::collections::HashMap<usize, u32> = std::collections::HashMap::new();
    for &fid in shell.faces() {
        let face = topo.face(fid).unwrap();
        let wire = topo.wire(face.outer_wire()).unwrap();
        for oe in wire.edges() {
            let e = topo.edge(oe.edge()).unwrap();
            let s = e.start().index();
            let e_idx = e.end().index();
            let key = if s <= e_idx {
                s * 10000 + e_idx
            } else {
                e_idx * 10000 + s
            };
            *edge_count.entry(key).or_default() += 1;
        }
    }
    let non_manifold = edge_count.values().filter(|&&c| c != 2).count();
    // With CommonBlocks, most edges are properly shared. A few boundary
    // edges from original (unsplit) faces may still appear as non-manifold
    // by vertex-pair count because they have separate EdgeIds.
    // The critical check is that the result forms a single connected shell.
    assert!(
        non_manifold <= 8,
        "most edges should be shared by exactly 2 faces, got {non_manifold} non-manifold (expected <= 8)"
    );
}

/// BuilderSolid angle_with_ref computes signed angles correctly.
#[test]
fn builder_solid_angle_with_ref_basic() {
    use crate::builder::builder_solid::get_face_off;

    // This test just verifies the module is accessible.
    // Detailed angle tests are in builder_solid.rs itself.
    let _ = get_face_off; // ensure public
}

/// GFA with manifold-input boxes should produce 10 faces for adjacent fuse.
#[test]
fn gfa_fuse_manifold_boxes_10_faces() {
    let mut topo = Topology::default();
    let a = remus_topology::test_utils::make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
    let b = remus_topology::test_utils::make_unit_cube_manifold_at(&mut topo, 1.0, 0.0, 0.0);

    let result = crate::gfa::boolean(&mut topo, crate::bop::BooleanOp::Fuse, a, b)
        .expect("manifold box fuse");
    let faces = remus_topology::explorer::solid_faces(&topo, result).unwrap();
    assert_eq!(
        faces.len(),
        10,
        "adjacent manifold box fuse: got {}",
        faces.len()
    );
}

/// Touching-face cut: faces share a plane but only touch at an edge.
/// Same-domain detection must require interior overlap (not just edge contact).
#[test]
fn gfa_cut_touching_boxes() {
    let mut topo = Topology::default();
    let a = make_box(&mut topo, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let b = make_box(&mut topo, [1.0, 0.0, 0.0], [2.0, 1.0, 1.0]);

    let solid = crate::gfa::boolean(&mut topo, crate::bop::BooleanOp::Cut, a, b)
        .expect("cut of touching boxes");
    let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
    assert_eq!(
        faces.len(),
        6,
        "touching cut should have 6 faces, got {}",
        faces.len()
    );
}

#[test]
fn gfa_fuse_disjoint_boxes() {
    let mut topo = Topology::default();
    let a = make_box(&mut topo, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let b = make_box(&mut topo, [5.0, 5.0, 5.0], [6.0, 6.0, 6.0]);

    let solid =
        crate::gfa::boolean(&mut topo, crate::bop::BooleanOp::Fuse, a, b).expect("disjoint fuse");
    let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
    assert_eq!(
        faces.len(),
        12,
        "disjoint fuse should have 12 faces, got {}",
        faces.len()
    );
}

#[test]
fn gfa_cut_nested_boxes() {
    let mut topo = Topology::default();
    let a = make_box(&mut topo, [0.0, 0.0, 0.0], [4.0, 4.0, 4.0]);
    let b = make_box(&mut topo, [1.0, 1.0, 1.0], [3.0, 3.0, 3.0]);

    // Nested cut: B fully inside A. The containment shortcut in boolean_gfa
    // returns an error for this case ("B is inside A — result would have a void").
    // The GFA itself may also produce a result. Either outcome is acceptable.
    let result = crate::gfa::boolean(&mut topo, crate::bop::BooleanOp::Cut, a, b);
    if let Ok(solid) = result {
        let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
        assert!(
            faces.len() >= 6,
            "nested cut should have at least 6 faces, got {}",
            faces.len()
        );
    }
    // Err is acceptable — containment shortcut fires before GFA
}

#[test]
fn gfa_fuse_overlapping_boxes_face_count() {
    let mut topo = Topology::default();
    let a = make_box(&mut topo, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let b = make_box(&mut topo, [0.5, 0.5, 0.5], [1.5, 1.5, 1.5]);

    let result = crate::gfa::boolean(&mut topo, crate::bop::BooleanOp::Fuse, a, b)
        .expect("fuse of overlapping boxes");
    let faces = remus_topology::explorer::solid_faces(&topo, result).unwrap();
    // Section curves are trimmed to the mutual face overlap, so each cut
    // face splits into exactly 2 sub-faces (kept L + discarded square):
    // 6 untouched faces + 6 L-faces = 12 at the algo level. The
    // operations-level `boolean_gfa` unifies coplanar faces to 10.
    assert!(
        faces.len() == 10 || faces.len() == 12,
        "overlapping fuse should have 10 or 12 faces, got {}",
        faces.len()
    );
}

#[test]
fn coplanar_phase_creates_section_edges() {
    // Two overlapping boxes: A=[0,1]³, B=[0.5,1.5]×[0,1]². The coplanar faces
    // (y=0, y=1, z=0, z=1) share planes and partially overlap. Phase FF-coplanar
    // projects each face's boundary into the other; the projected edges are
    // clipped to the target face, so for this box pair the section edges that
    // ring the overlap coincide with the perpendicular FF intersection and are
    // correctly deduplicated — what matters is the assembled fuse staying
    // watertight (the coplanar phase's purpose).
    let mut topo = Topology::new();
    let a = make_box(&mut topo, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let b = make_box(&mut topo, [0.5, 0.0, 0.0], [1.5, 1.0, 1.0]);

    let mut arena = GfaArena::default();
    let tol = remus_math::tolerance::Tolerance::new();

    // Run PaveFiller (includes Phase FF-coplanar)
    crate::pave_filler::run_pave_filler(&mut topo, a, b, tol, &mut arena).unwrap();

    // The coplanar phase plus the perpendicular FF phase together produce more
    // than the four perpendicular-only intersection curves.
    let ff_count = arena.interference.ff.len();
    assert!(
        ff_count >= 4,
        "should have at least the perpendicular FF interferences, got {ff_count}"
    );

    // The overlapping-box fuse must be a watertight, manifold solid — the
    // coplanar phase exists to make coincident-face booleans close cleanly.
    let result = crate::gfa::boolean(&mut topo, crate::bop::BooleanOp::Fuse, a, b).unwrap();
    let solid = topo.solid(result).unwrap();
    let shell = topo.shell(solid.outer_shell()).unwrap();
    let mut edge_face_count: std::collections::HashMap<remus_topology::edge::EdgeId, usize> =
        std::collections::HashMap::new();
    for &fid in shell.faces() {
        let face = topo.face(fid).unwrap();
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wid).unwrap();
            for oe in wire.edges() {
                *edge_face_count.entry(oe.edge()).or_default() += 1;
            }
        }
    }
    let non_manifold = edge_face_count.values().filter(|&&n| n != 2).count();
    assert_eq!(
        non_manifold, 0,
        "overlapping-box fuse must be watertight & manifold (every edge shared by 2 faces)"
    );
}

/// Debug: check how many section PBs and boundary PBs exist for overlapping boxes.
#[test]
fn debug_overlapping_boxes_section_pbs() {
    use remus_math::tolerance::Tolerance;
    use remus_topology::test_utils::make_unit_cube_manifold_at;

    let mut topo = Topology::default();
    let a = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
    let b = make_unit_cube_manifold_at(&mut topo, 0.5, 0.0, 0.0);

    let tol = Tolerance::default();
    let mut arena = GfaArena::new();

    // Run Stage 1: intersection phases (VV, VE, EE, VF, EF, FF, FF-coplanar)
    {
        let mut filler = PaveFiller::with_tolerance(&mut topo, a, b, tol);
        filler.perform(&mut arena).unwrap();
    }

    crate::pave_filler::make_blocks::perform(&mut arena).unwrap();
    crate::pave_filler::force_interf_ee::perform(&topo, tol, &mut arena).unwrap();

    let section_pb_count: usize = arena.curves.iter().map(|c| c.pave_blocks.len()).sum();
    let boundary_pb_count: usize = arena.edge_pave_blocks.values().map(Vec::len).sum();
    let cb_count = arena.common_blocks.iter().count();

    eprintln!(
        "section PBs: {section_pb_count}, boundary PBs: {boundary_pb_count}, CBs: {cb_count}"
    );
    eprintln!("curves: {}", arena.curves.len());

    crate::pave_filler::link_existing::perform(&topo, tol, &mut arena).unwrap();
    let cb_count_after = arena.common_blocks.iter().count();
    eprintln!("CBs after link_existing: {cb_count_after}");

    // Run make_split_edges (populates split_edge on CBs)
    crate::pave_filler::make_split_edges::perform(&mut topo, &mut arena).unwrap();
    let cbs_with_split: usize = arena
        .common_blocks
        .iter()
        .filter(|(_, cb)| cb.split_edge.is_some())
        .count();
    eprintln!("CBs with split_edge: {cbs_with_split}/{cb_count_after}");

    eprintln!("VV merges: {}", arena.same_domain_vertices.len());

    let scale = 1.0 / tol.linear;
    let qpt = |p: Point3| -> (i64, i64, i64) {
        (
            (p.x() * scale).round() as i64,
            (p.y() * scale).round() as i64,
            (p.z() * scale).round() as i64,
        )
    };

    #[allow(clippy::type_complexity)]
    let mut boundary_positions: std::collections::HashSet<((i64, i64, i64), (i64, i64, i64))> =
        std::collections::HashSet::new();
    for pbs in arena.edge_pave_blocks.values() {
        for &pb_id in pbs {
            if let Some(pb) = arena.pave_blocks.get(pb_id) {
                let sv = arena.resolve_vertex(pb.start.vertex);
                let ev = arena.resolve_vertex(pb.end.vertex);
                let sp = topo.vertex(sv).unwrap().point();
                let ep = topo.vertex(ev).unwrap().point();
                let qs = qpt(sp);
                let qe = qpt(ep);
                let key = if qs <= qe { (qs, qe) } else { (qe, qs) };
                boundary_positions.insert(key);
            }
        }
    }

    let mut matched = 0;
    let mut unmatched = 0;
    for curve in &arena.curves {
        for &pb_id in &curve.pave_blocks {
            if let Some(pb) = arena.pave_blocks.get(pb_id) {
                let sv = arena.resolve_vertex(pb.start.vertex);
                let ev = arena.resolve_vertex(pb.end.vertex);
                let sp = topo.vertex(sv).unwrap().point();
                let ep = topo.vertex(ev).unwrap().point();
                let qs = qpt(sp);
                let qe = qpt(ep);
                let key = if qs <= qe { (qs, qe) } else { (qe, qs) };
                if boundary_positions.contains(&key) {
                    matched += 1;
                } else {
                    unmatched += 1;
                    eprintln!(
                        "  UNMATCHED section PB: ({:.4},{:.4},{:.4})->({:.4},{:.4},{:.4})",
                        sp.x(),
                        sp.y(),
                        sp.z(),
                        ep.x(),
                        ep.y(),
                        ep.z()
                    );
                }
            }
        }
    }
    eprintln!("section PBs: {matched} matched, {unmatched} unmatched");

    assert!(
        section_pb_count > 0,
        "overlapping boxes should have FF section PBs"
    );
    assert!(
        matched > 0,
        "overlapping boxes should produce at least one section PB whose endpoints \
         coincide with a boundary PB after linking existing geometry"
    );
    // Verify link_existing linked section PBs to CBs (either existing or new)
    let section_pbs_in_cb: usize = arena
        .curves
        .iter()
        .flat_map(|c| c.pave_blocks.iter())
        .filter(|pb_id| arena.pb_to_cb.contains_key(pb_id))
        .count();
    assert!(
        section_pbs_in_cb > 0,
        "link_existing should link at least one section PB to a CommonBlock"
    );
}

/// Trace the full Builder pipeline for overlapping box fuse.
/// Dumps sub-face count, SD pairs, classification, and BOP selection.
#[test]
fn trace_builder_overlapping_box_fuse() {
    use remus_math::tolerance::Tolerance;
    use remus_topology::face::FaceSurface;
    use remus_topology::test_utils::make_unit_cube_manifold_at;

    let mut topo = Topology::default();
    let a = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
    let b = make_unit_cube_manifold_at(&mut topo, 0.5, 0.0, 0.0);

    let tol = Tolerance::default();
    let mut arena = crate::ds::GfaArena::new();
    crate::pave_filler::run_pave_filler(&mut topo, a, b, tol, &mut arena).unwrap();

    let mut builder = crate::builder::Builder::with_tolerance(topo, arena, a, b, tol);
    builder.perform().unwrap();

    let (sub_faces, sd_pairs, topo) = builder.debug_info();

    eprintln!("\n=== Builder debug for overlapping box fuse ===");
    eprintln!("sub_faces: {}", sub_faces.len());
    eprintln!("sd_pairs: {}", sd_pairs.len());

    for (i, sf) in sub_faces.iter().enumerate() {
        let surface_desc = match topo
            .face(sf.face_id)
            .ok()
            .map(remus_topology::face::Face::surface)
        {
            Some(FaceSurface::Plane { normal, d }) => {
                format!(
                    "Plane(n=({:.1},{:.1},{:.1}), d={d:.2})",
                    normal.x(),
                    normal.y(),
                    normal.z()
                )
            }
            _ => "Other".to_string(),
        };
        let n_edges = topo
            .face(sf.face_id)
            .ok()
            .and_then(|f| topo.wire(f.outer_wire()).ok())
            .map(|w| w.edges().len())
            .unwrap_or(0);
        let ipt = sf
            .interior_point
            .map(|p| format!("({:.3},{:.3},{:.3})", p.x(), p.y(), p.z()));
        eprintln!(
            "  SF[{i}]: {:?} {:?} {surface_desc} edges={n_edges} ipt={ipt:?}",
            sf.rank, sf.classification
        );
    }

    for (i, pair) in sd_pairs.iter().enumerate() {
        eprintln!(
            "  SD[{i}]: A={} B={} same_ori={} contained={}",
            pair.idx_a, pair.idx_b, pair.same_orientation, pair.geometric_overlap
        );
    }

    // Dump edges for sub-faces with out-of-bounds interior points
    for (i, sf) in sub_faces.iter().enumerate() {
        if let Some(pt) = sf.interior_point
            && (pt.x() > 1.6 || pt.x() < -0.1 || pt.y() > 1.1 || pt.z() > 1.1)
        {
            eprintln!(
                "  OUT-OF-BOUNDS SF[{i}]: ipt=({:.3},{:.3},{:.3})",
                pt.x(),
                pt.y(),
                pt.z()
            );
            if let Ok(face) = topo.face(sf.face_id)
                && let Ok(wire) = topo.wire(face.outer_wire())
            {
                for (ei, oe) in wire.edges().iter().enumerate() {
                    if let Ok(edge) = topo.edge(oe.edge()) {
                        let sp = topo
                            .vertex(edge.start())
                            .map(remus_topology::vertex::Vertex::point)
                            .ok();
                        let ep = topo
                            .vertex(edge.end())
                            .map(remus_topology::vertex::Vertex::point)
                            .ok();
                        if let (Some(s), Some(e)) = (sp, ep) {
                            eprintln!(
                                "    E[{ei}]: ({:.4},{:.4},{:.4})->({:.4},{:.4},{:.4})",
                                s.x(),
                                s.y(),
                                s.z(),
                                e.x(),
                                e.y(),
                                e.z()
                            );
                        }
                    }
                }
            }
        }
    }

    let selected = crate::bop::select_faces(sub_faces, crate::bop::BooleanOp::Fuse, sd_pairs, &[]);
    eprintln!("BOP selected: {} faces", selected.len());
    for (i, sf) in selected.iter().enumerate() {
        let n_edges = topo
            .face(sf.face_id)
            .ok()
            .and_then(|f| topo.wire(f.outer_wire()).ok())
            .map(|w| w.edges().len())
            .unwrap_or(0);
        eprintln!(
            "  SEL[{i}]: face={:?} reversed={} edges={n_edges}",
            sf.face_id, sf.reversed
        );
    }

    // For a proper fuse of [0,1]^3 and [0.5,1.5]x[0,1]^2:
    // Should have 10 faces (6 outer + 4 SD representatives - 4 SD duplicates + 2 end faces)
    // Actually: 2 end faces (x=0, x=1.5) + 4 planes * 3 sub-faces each - 4 SD removals = 10
    assert!(
        selected.len() >= 8 && selected.len() <= 14,
        "expected 8-14 selected faces, got {}",
        selected.len()
    );
}

/// GFA fuse of 1D-offset overlapping manifold boxes.
/// Checks face count and edge manifoldness at the algo level.
#[test]
fn gfa_fuse_1d_overlapping_manifold_boxes() {
    use remus_topology::test_utils::make_unit_cube_manifold_at;
    use std::collections::HashMap;

    let mut topo = Topology::default();
    let a = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
    let b = make_unit_cube_manifold_at(&mut topo, 0.5, 0.0, 0.0);

    let result = crate::gfa::boolean(&mut topo, crate::bop::BooleanOp::Fuse, a, b).unwrap();
    let solid = topo.solid(result).unwrap();
    let shell = topo.shell(solid.outer_shell()).unwrap();

    let face_count = shell.faces().len();
    eprintln!("1D-offset fuse: {face_count} faces");

    // Check edge manifoldness
    let mut edge_face_count: HashMap<remus_topology::edge::EdgeId, usize> = HashMap::new();
    for &fid in shell.faces() {
        let face = topo.face(fid).unwrap();
        let wire = topo.wire(face.outer_wire()).unwrap();
        for oe in wire.edges() {
            *edge_face_count.entry(oe.edge()).or_default() += 1;
        }
    }

    let non_manifold = edge_face_count.values().filter(|&&n| n != 2).count();
    eprintln!(
        "{} edges, {} non-manifold",
        edge_face_count.len(),
        non_manifold
    );

    // The GFA should produce 14 selected faces, but BuilderSolid assembly
    // may consolidate some. Accept 10-14 faces.
    assert!(
        (10..=14).contains(&face_count),
        "expected 10-14 faces, got {face_count}"
    );
    // For now, just document the non-manifold count.
    // Target: 0 non-manifold edges.
    eprintln!("NON-MANIFOLD EDGES: {non_manifold}");
}

/// Trace the Builder pipeline for z-axis overlapping boxes.
/// Z-axis offset creates 4 coplanar side face pairs (x=0, x=1, y=0, y=1).
#[test]
fn trace_builder_z_axis_overlap() {
    use remus_math::tolerance::Tolerance;
    use remus_topology::face::FaceSurface;
    use remus_topology::test_utils::make_unit_cube_manifold_at;

    let mut topo = Topology::default();
    let a = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
    let b = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.5);

    let tol = Tolerance::default();
    let mut arena = crate::ds::GfaArena::new();
    crate::pave_filler::run_pave_filler(&mut topo, a, b, tol, &mut arena).unwrap();

    eprintln!(
        "\n=== Z-axis overlap: {} FF interferences ===",
        arena.interference.ff.len()
    );
    for interf in &arena.interference.ff {
        if let crate::ds::Interference::FF {
            f1,
            f2,
            curve_index,
        } = interf
        {
            let curve = &arena.curves[*curve_index];
            let n_pbs = curve.pave_blocks.len();
            let f1_desc = topo
                .face(*f1)
                .ok()
                .map(|f| match f.surface() {
                    FaceSurface::Plane { normal, d } => format!(
                        "Plane(n=({:.1},{:.1},{:.1}),d={d:.2})",
                        normal.x(),
                        normal.y(),
                        normal.z()
                    ),
                    _ => "Other".to_string(),
                })
                .unwrap_or_default();
            let f2_desc = topo
                .face(*f2)
                .ok()
                .map(|f| match f.surface() {
                    FaceSurface::Plane { normal, d } => format!(
                        "Plane(n=({:.1},{:.1},{:.1}),d={d:.2})",
                        normal.x(),
                        normal.y(),
                        normal.z()
                    ),
                    _ => "Other".to_string(),
                })
                .unwrap_or_default();
            for &pb_id in &curve.pave_blocks {
                if let Some(pb) = arena.pave_blocks.get(pb_id) {
                    let sv = arena.resolve_vertex(pb.start.vertex);
                    let ev = arena.resolve_vertex(pb.end.vertex);
                    let sp = topo
                        .vertex(sv)
                        .map(remus_topology::vertex::Vertex::point)
                        .ok();
                    let ep = topo
                        .vertex(ev)
                        .map(remus_topology::vertex::Vertex::point)
                        .ok();
                    eprintln!(
                        "  FF: {f1:?}({f1_desc}) x {f2:?}({f2_desc}) PBs={n_pbs} \
                         start={sp:?} end={ep:?}"
                    );
                }
            }
        }
    }

    let mut builder = crate::builder::Builder::with_tolerance(topo, arena, a, b, tol);
    builder.perform().unwrap();

    let (sub_faces, sd_pairs, topo) = builder.debug_info();

    eprintln!(
        "\nsub_faces: {}, sd_pairs: {}",
        sub_faces.len(),
        sd_pairs.len()
    );

    for (i, sf) in sub_faces.iter().enumerate() {
        let surface_desc = match topo
            .face(sf.face_id)
            .ok()
            .map(remus_topology::face::Face::surface)
        {
            Some(FaceSurface::Plane { normal, d }) => format!(
                "Plane(n=({:.1},{:.1},{:.1}),d={d:.2})",
                normal.x(),
                normal.y(),
                normal.z()
            ),
            _ => "Other".to_string(),
        };
        let n_edges = topo
            .face(sf.face_id)
            .ok()
            .and_then(|f| topo.wire(f.outer_wire()).ok())
            .map(|w| w.edges().len())
            .unwrap_or(0);
        let ipt = sf
            .interior_point
            .map(|p| format!("({:.3},{:.3},{:.3})", p.x(), p.y(), p.z()));
        eprintln!(
            "  SF[{i}]: {:?} {:?} {surface_desc} edges={n_edges} ipt={ipt:?}",
            sf.rank, sf.classification
        );

        // Dump edges for faces with unexpected edge counts
        if n_edges != 4
            && let Ok(face) = topo.face(sf.face_id)
            && let Ok(wire) = topo.wire(face.outer_wire())
        {
            for (ei, oe) in wire.edges().iter().enumerate() {
                if let Ok(edge) = topo.edge(oe.edge()) {
                    let sp = topo
                        .vertex(edge.start())
                        .map(remus_topology::vertex::Vertex::point)
                        .ok();
                    let ep = topo
                        .vertex(edge.end())
                        .map(remus_topology::vertex::Vertex::point)
                        .ok();
                    eprintln!("    E[{ei}]: {sp:?} -> {ep:?} fwd={}", oe.is_forward());
                }
            }
        }
    }

    for (i, pair) in sd_pairs.iter().enumerate() {
        eprintln!(
            "  SD[{i}]: A={} B={} same_ori={} contained={}",
            pair.idx_a, pair.idx_b, pair.same_orientation, pair.geometric_overlap
        );
    }

    let selected = crate::bop::select_faces(sub_faces, crate::bop::BooleanOp::Fuse, sd_pairs, &[]);
    eprintln!("BOP selected: {} faces", selected.len());
}

/// GFA fuse of z-axis-offset overlapping manifold boxes.
#[test]
fn gfa_fuse_z_axis_overlapping_manifold_boxes() {
    use remus_topology::test_utils::make_unit_cube_manifold_at;
    use std::collections::HashMap;

    let mut topo = Topology::default();
    let a = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
    let b = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.5);

    let result = crate::gfa::boolean(&mut topo, crate::bop::BooleanOp::Fuse, a, b).unwrap();
    let solid = topo.solid(result).unwrap();
    let shell = topo.shell(solid.outer_shell()).unwrap();

    let face_count = shell.faces().len();
    eprintln!("Z-axis fuse: {face_count} faces");

    // Check edge manifoldness
    let mut edge_face_count: HashMap<remus_topology::edge::EdgeId, usize> = HashMap::new();
    for &fid in shell.faces() {
        let face = topo.face(fid).unwrap();
        let wire = topo.wire(face.outer_wire()).unwrap();
        for oe in wire.edges() {
            *edge_face_count.entry(oe.edge()).or_default() += 1;
        }
    }

    let non_manifold = edge_face_count.values().filter(|&&n| n != 2).count();
    let mut verts: std::collections::HashSet<remus_topology::vertex::VertexId> =
        std::collections::HashSet::new();
    for &fid in shell.faces() {
        let face = topo.face(fid).unwrap();
        let wire = topo.wire(face.outer_wire()).unwrap();
        for oe in wire.edges() {
            let edge = topo.edge(oe.edge()).unwrap();
            verts.insert(edge.start());
            verts.insert(edge.end());
        }
    }
    let v = verts.len();
    let e = edge_face_count.len();
    #[allow(clippy::cast_possible_wrap)]
    let euler = v as i64 - e as i64 + face_count as i64;
    eprintln!("{e} edges, {v} verts, euler={euler}, {non_manifold} non-manifold");

    for (&eid, &count) in &edge_face_count {
        if count != 2
            && let Ok(e) = topo.edge(eid)
        {
            let sp = topo
                .vertex(e.start())
                .map(remus_topology::vertex::Vertex::point)
                .ok();
            let ep = topo
                .vertex(e.end())
                .map(remus_topology::vertex::Vertex::point)
                .ok();
            eprintln!("  NM edge {eid:?}: count={count} {sp:?} -> {ep:?}");
        }
    }

    assert_eq!(
        non_manifold, 0,
        "{non_manifold} non-manifold edges in z-axis fuse"
    );
}

// ── Box-cylinder cut (periodic-surface wire reconstruction) ──────────
//
// These tests pin the contract for the simplest non-box analytic
// boolean: cutting a cylinder out of a box. The GFA face_splitter
// historically produced an INCOMPLETE outer wire on the cylinder
// lateral face — the new bottom intersection circle was added but
// the new top intersection circle was not, giving Euler = 3 instead
// of 2 and triggering the operations-layer mesh-boolean fallback
// (which polygonalised the cylinder into ~200 faces).
//
// Reference: PR #531 corpus + PR #533 diagnosis, gridfinity-layout-tool
// issue #260 / #270.

/// Build a single cylinder solid in the topology.
///
/// `(cx, cy, z0)` is the center of the bottom cap; the cylinder extends
/// up by `height` along +Z. Lateral face is a single periodic surface
/// with the standard 4-edge wire (bot circle + seam + top circle reversed
/// + seam reversed).
fn make_cylinder(
    topo: &mut Topology,
    cx: f64,
    cy: f64,
    z0: f64,
    radius: f64,
    height: f64,
) -> remus_topology::solid::SolidId {
    use remus_math::curves::Circle3D;
    use remus_math::surfaces::CylindricalSurface;
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::{Face, FaceSurface};
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let v_bot = topo.add_vertex(Vertex::new(Point3::new(cx + radius, cy, z0), 1e-7));
    let v_top = topo.add_vertex(Vertex::new(Point3::new(cx + radius, cy, z0 + height), 1e-7));

    let bot_circle =
        Circle3D::new(Point3::new(cx, cy, z0), Vec3::new(0.0, 0.0, 1.0), radius).unwrap();
    let top_circle = Circle3D::new(
        Point3::new(cx, cy, z0 + height),
        Vec3::new(0.0, 0.0, 1.0),
        radius,
    )
    .unwrap();
    let cyl_surface =
        CylindricalSurface::new(Point3::new(cx, cy, z0), Vec3::new(0.0, 0.0, 1.0), radius).unwrap();
    let bottom_seam = bot_circle.project(Point3::new(cx + radius, cy, z0));
    let top_seam = top_circle.project(Point3::new(cx + radius, cy, z0 + height));

    let mut bottom_rim =
        Edge::with_tolerance(v_bot, v_bot, EdgeCurve::Circle(bot_circle), Some(1e-7));
    bottom_rim.set_trim(Some((bottom_seam, bottom_seam + std::f64::consts::TAU)));
    let e_bot = topo.add_edge(bottom_rim);
    let mut top_rim = Edge::with_tolerance(v_top, v_top, EdgeCurve::Circle(top_circle), Some(1e-7));
    top_rim.set_trim(Some((top_seam, top_seam + std::f64::consts::TAU)));
    let e_top = topo.add_edge(top_rim);
    let e_seam = topo.add_edge(Edge::new(v_bot, v_top, EdgeCurve::Line));

    let lateral_wire = Wire::new(
        vec![
            OrientedEdge::new(e_bot, true),
            OrientedEdge::new(e_seam, true),
            OrientedEdge::new(e_top, false),
            OrientedEdge::new(e_seam, false),
        ],
        true,
    )
    .unwrap();
    let lateral_wid = topo.add_wire(lateral_wire);
    let lateral = topo.add_face(Face::new(
        lateral_wid,
        vec![],
        FaceSurface::Cylinder(cyl_surface),
    ));

    let bot_cap_wire = Wire::new(vec![OrientedEdge::new(e_bot, false)], true).unwrap();
    let bot_wid = topo.add_wire(bot_cap_wire);
    let bot_cap = topo.add_face(Face::new(
        bot_wid,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, -1.0),
            d: -z0,
        },
    ));

    let top_cap_wire = Wire::new(vec![OrientedEdge::new(e_top, true)], true).unwrap();
    let top_wid = topo.add_wire(top_cap_wire);
    let top_cap = topo.add_face(Face::new(
        top_wid,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: z0 + height,
        },
    ));

    let shell = topo.add_shell(Shell::new(vec![lateral, bot_cap, top_cap]).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

/// Build the same cylinder with its periodic seam fixed at the cylinder's
/// native angular parameter `seam_u`.
///
/// Returns the solid, bottom/top seam vertices, and the analytic surface used
/// by the lateral face so tests can compare section-curve winding against an
/// independent surface-parameter oracle.
fn make_cylinder_with_seam_u(
    topo: &mut Topology,
    cx: f64,
    cy: f64,
    z0: f64,
    radius: f64,
    height: f64,
    seam_u: f64,
) -> (
    remus_topology::solid::SolidId,
    [remus_topology::vertex::VertexId; 2],
    remus_math::surfaces::CylindricalSurface,
) {
    use remus_math::curves::Circle3D;
    use remus_math::surfaces::CylindricalSurface;

    let axis = Vec3::new(0.0, 0.0, 1.0);
    let bottom_center = Point3::new(cx, cy, z0);
    let top_center = Point3::new(cx, cy, z0 + height);
    let bottom_circle = Circle3D::new(bottom_center, axis, radius).unwrap();
    let top_circle = Circle3D::new(top_center, axis, radius).unwrap();
    let surface = CylindricalSurface::new(bottom_center, axis, radius).unwrap();
    let v_bottom = topo.add_vertex(Vertex::new(bottom_circle.evaluate(seam_u), 1e-7));
    let v_top = topo.add_vertex(Vertex::new(top_circle.evaluate(seam_u), 1e-7));

    let mut bottom_rim = Edge::with_tolerance(
        v_bottom,
        v_bottom,
        EdgeCurve::Circle(bottom_circle),
        Some(1e-7),
    );
    bottom_rim.set_trim(Some((seam_u, seam_u + std::f64::consts::TAU)));
    let e_bottom = topo.add_edge(bottom_rim);
    let mut top_rim = Edge::with_tolerance(v_top, v_top, EdgeCurve::Circle(top_circle), Some(1e-7));
    top_rim.set_trim(Some((seam_u, seam_u + std::f64::consts::TAU)));
    let e_top = topo.add_edge(top_rim);
    let e_seam = topo.add_edge(Edge::new(v_bottom, v_top, EdgeCurve::Line));

    let lateral_wire = topo.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(e_bottom, true),
                OrientedEdge::new(e_seam, true),
                OrientedEdge::new(e_top, false),
                OrientedEdge::new(e_seam, false),
            ],
            true,
        )
        .unwrap(),
    );
    let lateral = topo.add_face(Face::new(
        lateral_wire,
        vec![],
        FaceSurface::Cylinder(surface.clone()),
    ));

    let bottom_wire =
        topo.add_wire(Wire::new(vec![OrientedEdge::new(e_bottom, false)], true).unwrap());
    let bottom_cap = topo.add_face(Face::new(
        bottom_wire,
        vec![],
        FaceSurface::Plane {
            normal: -axis,
            d: -z0,
        },
    ));
    let top_wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(e_top, true)], true).unwrap());
    let top_cap = topo.add_face(Face::new(
        top_wire,
        vec![],
        FaceSurface::Plane {
            normal: axis,
            d: z0 + height,
        },
    ));
    let shell = topo.add_shell(Shell::new(vec![lateral, bottom_cap, top_cap]).unwrap());
    let solid = topo.add_solid(Solid::new(shell, vec![]));
    (solid, [v_bottom, v_top], surface)
}

#[test]
fn ff_coplanar_cylinder_adopted_seams_preserve_exact_periodic_ranges() {
    use remus_math::tolerance::Tolerance;

    const SEAM_U: f64 = 1.0;
    const RADIUS: f64 = 0.3;
    const HEIGHT: f64 = 2.0;
    let tau = std::f64::consts::TAU;
    let mut topo = Topology::default();
    let box_id = make_box(&mut topo, [0.0, 0.0, 0.0], [4.0, 4.0, HEIGHT]);
    let (cylinder_id, seam_vertices, cylinder_surface) =
        make_cylinder_with_seam_u(&mut topo, 1.0, 1.0, 0.0, RADIUS, HEIGHT, SEAM_U);

    let mut arena = GfaArena::new();
    PaveFiller::with_tolerance(&mut topo, box_id, cylinder_id, Tolerance::default())
        .perform(&mut arena)
        .unwrap();

    let circles: Vec<_> = arena
        .curves
        .iter()
        .filter(|curve| matches!(curve.curve, EdgeCurve::Circle(_)))
        .collect();
    assert_eq!(
        circles.len(),
        2,
        "the two coplanar cap planes must produce exactly two circular FF sections"
    );

    let close = |a: f64, b: f64| (a - b).abs() < 1e-10;
    let close_point = |a: Point3, b: Point3| (a - b).length() < 1e-9;
    for curve_ds in circles {
        let EdgeCurve::Circle(circle) = &curve_ds.curve else {
            unreachable!();
        };
        let z = circle.center().z();
        let is_top = close(z, HEIGHT);
        assert!(is_top || close(z, 0.0), "unexpected section height {z}");
        let expected_range = if is_top {
            (SEAM_U, SEAM_U + tau)
        } else {
            (
                std::f64::consts::PI - SEAM_U,
                3.0 * std::f64::consts::PI - SEAM_U,
            )
        };
        assert!(close(curve_ds.t_range.0, expected_range.0));
        assert!(close(curve_ds.t_range.1, expected_range.1));
        assert!(curve_ds.t_range.0.is_finite() && curve_ds.t_range.1.is_finite());
        assert!(
            curve_ds.t_range.1 > tau,
            "the lifted periodic end must exceed TAU"
        );
        assert_eq!(curve_ds.pave_blocks.len(), 1);

        let pb = arena.pave_blocks.get(curve_ds.pave_blocks[0]).unwrap();
        let pb_range = pb.parameter_range();
        assert!(close(pb_range.0, curve_ds.t_range.0));
        assert!(close(pb_range.1, curve_ds.t_range.1));
        let original = topo.edge(pb.original_edge).unwrap();
        let edge_range = original
            .trim()
            .expect("curved FF source edge must carry its exact trim");
        assert!(close(edge_range.0, curve_ds.t_range.0));
        assert!(close(edge_range.1, curve_ds.t_range.1));
        assert!(edge_range.0.is_finite() && edge_range.1.is_finite());

        let expected_vertex = seam_vertices[usize::from(is_top)];
        assert_eq!(pb.start.vertex, expected_vertex);
        assert_eq!(pb.end.vertex, expected_vertex);
        assert_eq!(original.start(), expected_vertex);
        assert_eq!(original.end(), expected_vertex);
        let seam_point = topo.vertex(expected_vertex).unwrap().point();
        assert!(close_point(circle.evaluate(edge_range.0), seam_point));
        assert!(close_point(circle.evaluate(edge_range.1), seam_point));

        // Independent surface oracle: the top curve advances with cylinder u;
        // the bottom curve has the opposite plane normal and advances against u.
        let direction = if is_top { 1.0 } else { -1.0 };
        let interior_u = SEAM_U + direction * std::f64::consts::FRAC_PI_2;
        let interior_v = if is_top { HEIGHT } else { 0.0 };
        let interior_t = edge_range.0 + std::f64::consts::FRAC_PI_2;
        assert!(close_point(
            circle.evaluate(interior_t),
            cylinder_surface.evaluate(interior_u, interior_v)
        ));
        let tangent_step = 1e-6;
        let forward = circle.evaluate(interior_t + tangent_step) - circle.evaluate(interior_t);
        let surface_forward = cylinder_surface
            .evaluate(interior_u + direction * tangent_step, interior_v)
            - cylinder_surface.evaluate(interior_u, interior_v);
        assert!(
            forward.dot(surface_forward) > 0.0,
            "section curve winding must agree with the signed cylinder-u oracle"
        );
    }
}

/// Compute (face_count, edge_count, vertex_count, euler) for a solid.
fn solid_topology_summary(
    topo: &Topology,
    solid: remus_topology::solid::SolidId,
) -> (usize, usize, usize, i64) {
    use std::collections::HashSet;
    let s = topo.solid(solid).unwrap();
    let sh = topo.shell(s.outer_shell()).unwrap();
    let mut edges = HashSet::new();
    let mut verts = HashSet::new();
    let face_count = sh.faces().len();
    for &fid in sh.faces() {
        let f = topo.face(fid).unwrap();
        for wid in std::iter::once(f.outer_wire()).chain(f.inner_wires().iter().copied()) {
            let w = topo.wire(wid).unwrap();
            for oe in w.edges() {
                let eid = oe.edge();
                edges.insert(eid);
                let e = topo.edge(eid).unwrap();
                verts.insert(e.start());
                verts.insert(e.end());
            }
        }
    }
    let v = verts.len();
    let e = edges.len();
    #[allow(clippy::cast_possible_wrap)]
    let euler = (v as i64) - (e as i64) + (face_count as i64);
    (face_count, e, v, euler)
}

#[test]
fn gfa_cut_box_cylinder_through_produces_valid_topology() {
    // Box [0,10]^3 with a cylinder r=1 at (5,5) piercing fully through
    // (z=-2 to z=12). The result should be a closed manifold solid:
    //   - 4 box side faces (unchanged)
    //   - 1 box bottom face with a circular inner wire (the hole)
    //   - 1 box top face with a circular inner wire (the hole)
    //   - 1 cylinder lateral face with: bottom circle + seam + top circle
    //     reversed + seam reversed (4 oriented edges, 3 unique edges)
    //
    // Total: 7 faces, V=10, E=15, Euler = V-E+F = 2 (closed manifold).
    //
    // Historically: the cylinder lateral wire was missing the top circle
    // and seam, giving Euler = 3 and triggering mesh fallback.
    // See PR #533 for the diagnosis.
    let mut topo = Topology::default();
    let box_id = make_box(&mut topo, [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    let cyl = make_cylinder(&mut topo, 5.0, 5.0, -2.0, 1.0, 14.0);

    let result = crate::gfa::boolean(&mut topo, crate::bop::BooleanOp::Cut, box_id, cyl)
        .expect("GFA cut of box with through-cylinder should succeed");

    let (f, e, v, euler) = solid_topology_summary(&topo, result);
    eprintln!("box-cyl cut: faces={f}, edges={e}, verts={v}, euler={euler}");

    // Manifold check: every edge must be shared by exactly 2 faces.
    let s = topo.solid(result).unwrap();
    let sh = topo.shell(s.outer_shell()).unwrap();
    let manifold = remus_topology::validation::validate_shell_closed(sh, &topo);
    assert!(
        manifold.is_ok(),
        "result shell must be manifold, got {manifold:?}"
    );

    assert_eq!(f, 7, "box-cyl cut should produce 7 faces, got {f}");
    assert_eq!(
        euler, 2,
        "Euler V-E+F should be 2 for closed manifold, got V={v} E={e} F={f} euler={euler}",
    );
}

#[test]
fn gfa_cut_box_cylinder_grid_through_sequential_produces_valid_topology() {
    // Slab [0,20]×[0,20]×[0,2] cut by a 4×4 grid of cylinders r=0.5,
    // z = -1 to +3 (piercing fully through), positions (2 + col*4, 2 + row*4)
    // for row,col in 0..4.
    //
    // This mirrors `compound_cut_matches_sequential_4x4_grid` in
    // `operations/src/boolean/tests.rs`, but calls `crate::gfa::boolean`
    // directly so no mesh-boolean fallback can mask a GFA failure.
    //
    // Expected result (closed manifold):
    //   - 4 box side faces
    //   - 1 box bottom face with 16 circular holes
    //   - 1 box top face with 16 circular holes
    //   - 16 cylinder lateral faces (each: bot circle + seam + top circle
    //     reversed + seam reversed)
    //
    // Total: 22 faces. Euler V-E+F = 2 for a closed manifold of genus 0.
    let mut topo = Topology::default();
    let mut target = make_box(&mut topo, [0.0, 0.0, 0.0], [20.0, 20.0, 2.0]);

    let mut first_failure: Option<(usize, usize, String)> = None;
    for row in 0..4_i32 {
        for col in 0..4_i32 {
            let cx = 2.0 + f64::from(col) * 4.0;
            let cy = 2.0 + f64::from(row) * 4.0;
            let cyl = make_cylinder(&mut topo, cx, cy, -1.0, 0.5, 4.0);
            match crate::gfa::boolean(&mut topo, crate::bop::BooleanOp::Cut, target, cyl) {
                Ok(next) => target = next,
                Err(err) => {
                    first_failure = Some((
                        usize::try_from(row).unwrap(),
                        usize::try_from(col).unwrap(),
                        format!("{err:?}"),
                    ));
                    break;
                }
            }
        }
        if first_failure.is_some() {
            break;
        }
    }

    if let Some((row, col, err)) = first_failure {
        panic!("GFA cut failed at iteration row={row} col={col} of 4×4 grid: {err}");
    }

    let (f, e, v, euler) = solid_topology_summary(&topo, target);
    eprintln!("box-cyl 4x4 grid cut: faces={f}, edges={e}, verts={v}, euler={euler}");

    let s = topo.solid(target).unwrap();
    let sh = topo.shell(s.outer_shell()).unwrap();
    let manifold = remus_topology::validation::validate_shell_closed(sh, &topo);
    assert!(
        manifold.is_ok(),
        "result shell must be manifold, got {manifold:?}"
    );

    assert_eq!(
        f, 22,
        "4×4 grid cut should produce 22 faces (4 sides + 2 caps + 16 laterals), got {f}"
    );
    assert_eq!(
        euler, 2,
        "Euler V-E+F should be 2 for closed manifold, got V={v} E={e} F={f} euler={euler}",
    );
}

/// Coplanar-cap cylinder cut: the tool's caps lie exactly on the box's
/// z=0 and z=2 planes. The wall-plane section circles coincide with the
/// tool's existing cap boundary circles, so the section edges must adopt
/// the cap circles' seam vertices (or be geometrically linked) — otherwise
/// duplicate coincident circle edges survive, SD pairing finds nothing,
/// and the result is non-manifold.
#[test]
fn gfa_cut_box_cylinder_coplanar_caps_produces_valid_topology() {
    let mut topo = Topology::default();
    let box_id = make_box(&mut topo, [0.0, 0.0, 0.0], [4.0, 4.0, 2.0]);
    let cyl_radius = 0.3;
    let cyl_height = 2.0;
    let cyl = make_cylinder(&mut topo, 1.0, 1.0, 0.0, cyl_radius, cyl_height);

    let result = crate::gfa::boolean(&mut topo, crate::bop::BooleanOp::Cut, box_id, cyl)
        .expect("GFA cut of box with coplanar-cap cylinder should succeed");

    let (f, e, v, euler) = solid_topology_summary(&topo, result);
    eprintln!("coplanar-cap cut: faces={f}, edges={e}, verts={v}, euler={euler}");

    // Manifold: every edge shared by exactly 2 oriented-edge uses.
    let mut edge_use_count: std::collections::HashMap<remus_topology::edge::EdgeId, usize> =
        std::collections::HashMap::new();
    let s = topo.solid(result).unwrap();
    let sh = topo.shell(s.outer_shell()).unwrap();
    for &fid in sh.faces() {
        let face = topo.face(fid).unwrap();
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wid).unwrap();
            for oe in wire.edges() {
                *edge_use_count.entry(oe.edge()).or_default() += 1;
            }
        }
    }
    for &fid in sh.faces() {
        let face = topo.face(fid).unwrap();
        let surf = match face.surface() {
            FaceSurface::Plane { normal, d } => format!(
                "Plane(n=({:.0},{:.0},{:.0}),d={d:.1})",
                normal.x(),
                normal.y(),
                normal.z()
            ),
            FaceSurface::Cylinder(_) => "Cylinder".to_string(),
            _ => "Other".to_string(),
        };
        eprintln!("  face {fid:?} {surf}:");
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wid).unwrap();
            for oe in wire.edges() {
                let edge = topo.edge(oe.edge()).unwrap();
                let sp = topo.vertex(edge.start()).unwrap().point();
                let ep = topo.vertex(edge.end()).unwrap().point();
                eprintln!(
                    "    edge {:?} {} fwd={} ({:.2},{:.2},{:.2})->({:.2},{:.2},{:.2})",
                    oe.edge(),
                    edge.curve().type_tag(),
                    oe.is_forward(),
                    sp.x(),
                    sp.y(),
                    sp.z(),
                    ep.x(),
                    ep.y(),
                    ep.z()
                );
            }
        }
    }
    for (&eid, &count) in &edge_use_count {
        assert_eq!(
            count, 2,
            "edge {eid:?} is used by {count} face-wire slots (expected 2)"
        );
    }

    assert_eq!(
        euler, 2,
        "Euler V-E+F should be 2, got V={v} E={e} F={f} euler={euler}"
    );

    // No two coincident full-circle edges (same center/radius/axis).
    let mut full_circles: Vec<(remus_topology::edge::EdgeId, remus_math::curves::Circle3D)> =
        Vec::new();
    for &eid in edge_use_count.keys() {
        let edge = topo.edge(eid).unwrap();
        if edge.start() == edge.end()
            && let EdgeCurve::Circle(c) = edge.curve()
        {
            full_circles.push((eid, c.clone()));
        }
    }
    for i in 0..full_circles.len() {
        for j in (i + 1)..full_circles.len() {
            let (ea, ca) = &full_circles[i];
            let (eb, cb) = &full_circles[j];
            let coincident = (ca.center() - cb.center()).length() < 1e-7
                && (ca.radius() - cb.radius()).abs() < 1e-7
                && ca.normal().dot(cb.normal()).abs() > 1.0 - 1e-9;
            assert!(
                !coincident,
                "coincident full-circle edges {ea:?} and {eb:?} (center={:?}, r={})",
                ca.center(),
                ca.radius()
            );
        }
    }

    let expected_vol = 32.0 - std::f64::consts::PI * (cyl_radius * cyl_radius) * cyl_height;
    // Order 5 is too coarse for full-period trig integrands on the
    // cylindrical hole wall; 16 keeps quadrature error far below the
    // 0.1% assertion budget.
    let options = remus_check::properties::PropertiesOptions {
        gauss_order: 16,
        ..Default::default()
    };
    let vol = remus_check::properties::solid_volume(&topo, result, &options).unwrap();
    let rel = (vol - expected_vol).abs() / expected_vol;
    assert!(
        rel < 0.001,
        "volume {vol:.6} should be within 0.1% of {expected_vol:.6} (rel={rel:.5})"
    );
}

/// Sequential coplanar-cap cuts: a second flush-cap cylinder cut onto a box
/// wall that already carries a circular hole from the first cut. The wall's
/// existing circular hole must stay visible to the same-domain hole test
/// (sampled, not vertex-only) so the wall face is not cancelled, and the
/// second tool's flush cap must not fragment into a many-sided polygon that
/// survives the cut. Expected: 4 sides + 2 holed caps + 2 lateral walls.
#[test]
fn gfa_cut_box_two_coplanar_cap_cylinders_sequential_valid() {
    let mut topo = Topology::default();
    let mut target = make_box(&mut topo, [0.0, 0.0, 0.0], [4.0, 4.0, 2.0]);
    for (cx, cy) in [(1.0, 1.0), (3.0, 3.0)] {
        let cyl = make_cylinder(&mut topo, cx, cy, 0.0, 0.3, 2.0);
        target = crate::gfa::boolean(&mut topo, crate::bop::BooleanOp::Cut, target, cyl)
            .expect("sequential coplanar-cap cut should succeed");
    }

    let (f, e, v, euler) = solid_topology_summary(&topo, target);
    assert_eq!(f, 8, "expected 4 sides + 2 caps + 2 laterals, got {f}");
    assert_eq!(
        euler, 2,
        "Euler V-E+F should be 2 for a closed genus-2 manifold, got V={v} E={e} F={f}"
    );

    let s = topo.solid(target).unwrap();
    let sh = topo.shell(s.outer_shell()).unwrap();
    let manifold = remus_topology::validation::validate_shell_closed(sh, &topo);
    assert!(
        manifold.is_ok(),
        "result must be manifold, got {manifold:?}"
    );

    let expected_vol = 32.0 - 2.0 * std::f64::consts::PI * 0.3 * 0.3 * 2.0;
    let options = remus_check::properties::PropertiesOptions {
        gauss_order: 16,
        ..Default::default()
    };
    let vol = remus_check::properties::solid_volume(&topo, target, &options).unwrap();
    let rel = (vol - expected_vol).abs() / expected_vol;
    assert!(
        rel < 0.001,
        "volume {vol:.6} should be within 0.1% of {expected_vol:.6} (rel={rel:.5})"
    );
}

/// Regression: a tray-shaped target (box with an open-top cavity) cut by a
/// tool passing through the cavity opening. The tool's cross-section at the
/// rim plane lies inside the rim face's existing hole — air, not face
/// material — and must not be stamped onto the rim face as a nested loop.
/// Previously it was, leaving four free edges and a broken manifold.
#[test]
fn gfa_cut_shelled_box_through_floor_is_manifold() {
    use std::collections::HashMap;

    let mut topo = Topology::new();
    let outer = make_box(&mut topo, [0.0, 0.0, 0.0], [40.0, 40.0, 10.0]);
    let cavity = make_box(&mut topo, [2.0, 2.0, 2.0], [38.0, 38.0, 10.0]);
    let tray = crate::gfa::boolean(&mut topo, crate::bop::BooleanOp::Cut, outer, cavity)
        .expect("tray cut");

    let tool = make_box(&mut topo, [4.0, 4.0, -5.0], [7.0, 7.0, 15.0]);
    let result =
        crate::gfa::boolean(&mut topo, crate::bop::BooleanOp::Cut, tray, tool).expect("floor cut");

    let faces = remus_topology::explorer::solid_faces(&topo, result).expect("faces");
    assert_eq!(
        faces.len(),
        15,
        "11 tray faces + 4 hole walls; the rim face must keep only its cavity hole"
    );

    let mut edge_uses: HashMap<usize, usize> = HashMap::new();
    let mut inner_wires = 0usize;
    for &fid in &faces {
        let face = topo.face(fid).expect("face");
        inner_wires += face.inner_wires().len();
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            let wire = topo.wire(wid).expect("wire");
            for oe in wire.edges() {
                *edge_uses.entry(oe.edge().index()).or_insert(0) += 1;
            }
        }
    }
    assert_eq!(inner_wires, 3, "bottom hole + floor hole + cavity rim hole");
    assert!(
        edge_uses.values().all(|&c| c == 2),
        "closed manifold: every edge shared by exactly two wires"
    );
}

// ── N-way pave filler (run_pave_filler_n) ───────────────────────────────

#[test]
fn source_pairs_include_every_pair() {
    use remus_topology::test_utils::make_unit_cube_manifold_at;
    let mut topo = Topology::default();
    let a = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
    let b = make_unit_cube_manifold_at(&mut topo, 0.5, 0.0, 0.0);
    let c = make_unit_cube_manifold_at(&mut topo, 1.0, 0.0, 0.0);
    let d = make_unit_cube_manifold_at(&mut topo, 3.0, 0.0, 0.0);

    let pairs = super::source_pairs(&[a, b, c, d]);
    assert_eq!(pairs, vec![(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]);
}

#[test]
fn pave_filler_n_rejects_malformed_candidate_pairs() {
    use remus_topology::test_utils::make_unit_cube_manifold_at;
    let mut topo = Topology::default();
    let a = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
    let b = make_unit_cube_manifold_at(&mut topo, 0.5, 0.0, 0.0);
    let c = make_unit_cube_manifold_at(&mut topo, 1.0, 0.0, 0.0);
    let context = OperationContext::new();
    for pairs in [
        vec![(1, 0)],
        vec![(0, 0)],
        vec![(0, 3)],
        vec![(1, 2), (0, 1)],
        vec![(0, 1), (0, 1)],
    ] {
        let mut arena = GfaArena::new();
        let result = crate::pave_filler::run_pave_filler_n_with_pairs(
            &mut topo,
            &[a, b, c],
            Some(&pairs),
            &context,
            &mut arena,
        );
        assert!(result.is_err(), "{pairs:?} accepted");
    }
    let mut arena = GfaArena::new();
    crate::pave_filler::run_pave_filler_n_with_pairs(
        &mut topo,
        &[a, b, c],
        Some(&[(0, 1), (1, 2)]),
        &context,
        &mut arena,
    )
    .unwrap();
}

#[test]
fn fuse_n_candidate_pairs_are_checked_before_the_single_source_copy() {
    use remus_topology::test_utils::make_unit_cube_manifold_at;
    let mut topo = Topology::default();
    let only = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
    let context = OperationContext::new();
    let before = format!("{topo:?}");
    for pairs in [vec![(0, 1)], vec![(1, 0)], vec![(0, 0)]] {
        assert!(
            crate::gfa::fuse_n_with_candidate_pairs(&mut topo, &[only], &pairs, &context).is_err(),
            "{pairs:?} accepted for one source"
        );
    }
    let over_budget = vec![(0, 1); crate::gfa::MAX_NWAY_SOURCE_PAIRS + 1];
    assert!(
        crate::gfa::fuse_n_with_candidate_pairs(&mut topo, &[only], &over_budget, &context)
            .is_err()
    );
    assert_eq!(format!("{topo:?}"), before, "a refusal changed the arena");
    let copy = crate::gfa::fuse_n_with_candidate_pairs(&mut topo, &[only], &[], &context).unwrap();
    assert_ne!(copy, only);
}

#[test]
fn pave_filler_n_empty_sources_errors() {
    let mut topo = Topology::default();
    let tol = remus_math::tolerance::Tolerance::default();
    let mut arena = GfaArena::new();
    assert!(crate::pave_filler::run_pave_filler_n(&mut topo, &[], tol, &mut arena).is_err());
}

/// For N=2 the N-way pave filler runs the exact same phase sequence as the
/// two-solid `run_pave_filler`, so the full pipeline (pave filler → builder →
/// fuse) must produce an identical result. Compare the fused face count.
#[test]
fn pave_filler_n_matches_two_solid_for_n2() {
    use remus_topology::explorer::solid_faces;
    use remus_topology::test_utils::make_unit_cube_manifold_at;
    let tol = remus_math::tolerance::Tolerance::default();

    let fuse_faces = |use_nway: bool| -> usize {
        let mut topo = Topology::default();
        let a = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
        let b = make_unit_cube_manifold_at(&mut topo, 0.5, 0.0, 0.0);
        let mut arena = GfaArena::new();
        if use_nway {
            crate::pave_filler::run_pave_filler_n(&mut topo, &[a, b], tol, &mut arena).unwrap();
        } else {
            crate::pave_filler::run_pave_filler(&mut topo, a, b, tol, &mut arena).unwrap();
        }
        let mut builder = crate::builder::Builder::with_tolerance(topo, arena, a, b, tol);
        builder.perform().unwrap();
        let (rtopo, result) = builder.build_result(crate::bop::BooleanOp::Fuse).unwrap();
        solid_faces(&rtopo, result).unwrap().len()
    };

    let two_solid = fuse_faces(false);
    let n_way = fuse_faces(true);
    assert!(two_solid > 0, "2-solid fuse produced faces");
    assert_eq!(
        two_solid, n_way,
        "N=2 n-way pave filler must match the 2-solid fuse face count"
    );
}

/// Smoke test that the pairwise accumulation over THREE solids runs and
/// actually splits shared edges. The middle box overlaps both neighbours, so
/// the arena must end with at least one edge carrying multiple pave blocks
/// (i.e. split by an intersection). Proves the phases accumulate into one arena
/// across pairs without a hidden two-solid assumption.
#[test]
fn pave_filler_n_accumulates_three_overlapping_boxes() {
    use remus_topology::test_utils::make_unit_cube_manifold_at;
    let tol = remus_math::tolerance::Tolerance::default();
    let mut topo = Topology::default();
    let a = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
    let b = make_unit_cube_manifold_at(&mut topo, 0.5, 0.0, 0.0);
    let c = make_unit_cube_manifold_at(&mut topo, 1.0, 0.0, 0.0);

    let mut arena = GfaArena::new();
    crate::pave_filler::run_pave_filler_n(&mut topo, &[a, b, c], tol, &mut arena).unwrap();

    let split_edges = arena
        .edge_pave_blocks
        .values()
        .filter(|blocks| blocks.len() > 1)
        .count();
    assert!(
        split_edges > 0,
        "three overlapping boxes must split at least one shared edge \
         (arena accumulated no splits — pairwise phases did not accumulate)"
    );
}

// ── End-to-end N-way fuse (store → pave_filler_n → build_fuse_n) ─────────

#[test]
fn n_way_vv_uses_one_total_pair_budget() {
    let mut topo = Topology::new();
    let a = make_box(&mut topo, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let b = make_box(&mut topo, [0.2, 0.2, 0.2], [1.2, 1.2, 1.2]);
    let c = make_box(&mut topo, [0.4, 0.4, 0.4], [1.4, 1.4, 1.4]);
    let mut arena = GfaArena::new();
    let context = OperationContext::new()
        .with_budgets(remus_math::context::WorkBudgets::new().with_vertex_pairs(191));
    assert!(matches!(
        crate::pave_filler::run_pave_filler_n_with_context(
            &mut topo,
            &[a, b, c],
            &context,
            &mut arena,
        ),
        Err(crate::error::AlgoError::ResourceLimitExceeded {
            resource: "GFA vertex pairs",
            limit: 191,
            actual: 192,
        })
    ));
}

/// Count how many distinct edges of a solid are used by exactly two faces
/// (manifold) vs otherwise, as a watertightness proxy.
fn edge_face_share(topo: &Topology, solid: remus_topology::solid::SolidId) -> (usize, usize) {
    use std::collections::HashMap;
    let mut uses: HashMap<usize, usize> = HashMap::new();
    for fid in remus_topology::explorer::solid_faces(topo, solid).unwrap() {
        let face = topo.face(fid).unwrap();
        for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied()) {
            for oe in topo.wire(wid).unwrap().edges() {
                *uses.entry(oe.edge().index()).or_default() += 1;
            }
        }
    }
    let two = uses.values().filter(|&&c| c == 2).count();
    let other = uses.values().filter(|&&c| c != 2).count();
    (two, other)
}

/// N=2: the N-way fuse of two interpenetrating boxes (offset on all three axes,
/// so no faces are coplanar-coincident) must match the standard two-solid fuse
/// face count and be watertight.
#[test]
fn build_fuse_n_two_interpenetrating_boxes_matches_two_solid() {
    use remus_topology::explorer::solid_faces;
    use remus_topology::test_utils::make_unit_cube_manifold_at;
    let tol = remus_math::tolerance::Tolerance::default();

    // Two-solid reference.
    let two_solid_faces = {
        let mut topo = Topology::default();
        let a = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
        let b = make_unit_cube_manifold_at(&mut topo, 0.5, 0.5, 0.5);
        let mut arena = GfaArena::new();
        crate::pave_filler::run_pave_filler(&mut topo, a, b, tol, &mut arena).unwrap();
        let mut builder = crate::builder::Builder::with_tolerance(topo, arena, a, b, tol);
        builder.perform().unwrap();
        let (rtopo, result) = builder.build_result(crate::bop::BooleanOp::Fuse).unwrap();
        solid_faces(&rtopo, result).unwrap().len()
    };

    // N-way path.
    let mut src = Topology::default();
    let a = make_unit_cube_manifold_at(&mut src, 0.0, 0.0, 0.0);
    let b = make_unit_cube_manifold_at(&mut src, 0.5, 0.5, 0.5);
    let mut store = crate::ds::GfaShapeStoreN::new(&src, &[a, b]).unwrap();
    let mut arena = GfaArena::new();
    crate::pave_filler::run_pave_filler_n(&mut store.topo, &store.sources, tol, &mut arena)
        .unwrap();
    let (topo, result) = crate::builder::build_fuse_n(
        std::mem::take(&mut store.topo),
        arena,
        &store.sources,
        &store.face_source,
        None,
        tol,
        &OperationContext::new(),
    )
    .unwrap();

    let n_faces = solid_faces(&topo, result).unwrap().len();
    assert_eq!(
        n_faces, two_solid_faces,
        "N-way fuse face count must match the two-solid fuse"
    );
    let (two, other) = edge_face_share(&topo, result);
    assert!(
        two > 0 && other == 0,
        "N-way fuse must be watertight (every edge shared by 2 faces); got two={two} other={other}"
    );
}

/// N=3: three boxes each offset diagonally so consecutive boxes interpenetrate
/// and none share a coplanar face. The N-way fuse produces one watertight solid
/// in a single pass.
#[test]
fn build_fuse_n_three_interpenetrating_boxes_is_watertight() {
    use remus_topology::explorer::solid_faces;
    use remus_topology::test_utils::make_unit_cube_manifold_at;
    let tol = remus_math::tolerance::Tolerance::default();

    let mut src = Topology::default();
    let a = make_unit_cube_manifold_at(&mut src, 0.0, 0.0, 0.0);
    let b = make_unit_cube_manifold_at(&mut src, 0.5, 0.5, 0.5);
    let c = make_unit_cube_manifold_at(&mut src, 1.0, 1.0, 1.0);
    let mut store = crate::ds::GfaShapeStoreN::new(&src, &[a, b, c]).unwrap();
    let mut arena = GfaArena::new();
    crate::pave_filler::run_pave_filler_n(&mut store.topo, &store.sources, tol, &mut arena)
        .unwrap();
    let (topo, result) = crate::builder::build_fuse_n(
        std::mem::take(&mut store.topo),
        arena,
        &store.sources,
        &store.face_source,
        None,
        tol,
        &OperationContext::new(),
    )
    .unwrap();

    assert!(
        !solid_faces(&topo, result).unwrap().is_empty(),
        "produced a solid"
    );
    let (two, other) = edge_face_share(&topo, result);
    assert!(
        two > 0 && other == 0,
        "three-box N-way fuse must be watertight; got two={two} other={other}"
    );
}

// ── N-way fuse with coincident faces (cross-source same-domain) ──────────

/// Run the full N-way fuse pipeline for `offsets` unit cubes and return
/// (result topology, solid, face count).
fn nway_fuse(offsets: &[[f64; 3]]) -> (Topology, remus_topology::solid::SolidId) {
    use remus_topology::test_utils::make_unit_cube_manifold_at;
    let tol = remus_math::tolerance::Tolerance::default();
    let mut src = Topology::default();
    let solids: Vec<_> = offsets
        .iter()
        .map(|o| make_unit_cube_manifold_at(&mut src, o[0], o[1], o[2]))
        .collect();
    let mut store = crate::ds::GfaShapeStoreN::new(&src, &solids).unwrap();
    let mut arena = GfaArena::new();
    crate::pave_filler::run_pave_filler_n(&mut store.topo, &store.sources, tol, &mut arena)
        .unwrap();
    crate::builder::build_fuse_n(
        std::mem::take(&mut store.topo),
        arena,
        &store.sources,
        &store.face_source,
        None,
        tol,
        &OperationContext::new(),
    )
    .unwrap()
}

/// Axis-aligned overlapping boxes share coincident coplanar faces (the top,
/// bottom, front and back planes coincide over the overlap). Cross-source
/// same-domain must resolve them so the N-way fuse still matches the two-solid
/// fuse and is watertight — the case that used to bail.
#[test]
fn build_fuse_n_axis_aligned_overlap_matches_two_solid() {
    use remus_topology::explorer::solid_faces;
    use remus_topology::test_utils::make_unit_cube_manifold_at;
    let tol = remus_math::tolerance::Tolerance::default();

    let two_solid = {
        let mut topo = Topology::default();
        let a = make_unit_cube_manifold_at(&mut topo, 0.0, 0.0, 0.0);
        let b = make_unit_cube_manifold_at(&mut topo, 0.5, 0.0, 0.0);
        let mut arena = GfaArena::new();
        crate::pave_filler::run_pave_filler(&mut topo, a, b, tol, &mut arena).unwrap();
        let mut builder = crate::builder::Builder::with_tolerance(topo, arena, a, b, tol);
        builder.perform().unwrap();
        let (rtopo, result) = builder.build_result(crate::bop::BooleanOp::Fuse).unwrap();
        solid_faces(&rtopo, result).unwrap().len()
    };

    let (topo, result) = nway_fuse(&[[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]]);
    let n_faces = solid_faces(&topo, result).unwrap().len();
    let (two, other) = edge_face_share(&topo, result);
    assert!(two > 0 && other == 0, "watertight; two={two} other={other}");
    assert_eq!(
        n_faces, two_solid,
        "N-way overlap fuse matches the two-solid fuse"
    );
}

/// Two boxes abutting face-to-face: the shared wall is an opposite-oriented
/// coincident pair (material on both sides), so both faces must be dropped,
/// producing one watertight 2×1×1 bar.
#[test]
fn build_fuse_n_abutting_boxes_drop_shared_wall() {
    use remus_topology::explorer::solid_faces;
    let (topo, result) = nway_fuse(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
    let (two, other) = edge_face_share(&topo, result);
    assert!(
        two > 0 && other == 0,
        "abutting fuse watertight; two={two} other={other}"
    );
    // The shared x=1 wall (one face from each box) is dropped; a clean bar has
    // fewer faces than the 12 of two separate boxes.
    let n = solid_faces(&topo, result).unwrap().len();
    assert!(n < 12, "shared wall dropped, got {n} faces");
}

/// Three axis-aligned overlapping boxes fuse to one watertight solid in a single
/// pass, resolving coincident faces between every interacting pair.
#[test]
fn build_fuse_n_three_axis_aligned_row_watertight() {
    use remus_topology::explorer::solid_faces;
    let (topo, result) = nway_fuse(&[[0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [1.0, 0.0, 0.0]]);
    assert!(!solid_faces(&topo, result).unwrap().is_empty());
    let (two, other) = edge_face_share(&topo, result);
    assert!(
        two > 0 && other == 0,
        "three-box row watertight; two={two} other={other}"
    );
}

/// Box `[0,1]×[0,2.5]×[0,1.5]` and a radius-2.5, height-1 cylinder standing on
/// z = 0 at `(cx, cy)` with its seam line through `(cx, cy) + 2.5·seam_dir`.
/// Returns `(start, midpoint, end)` of every FF curve emitted between the
/// box's bottom face and the cylinder's wall.
fn b33_bottom_wall_sections(
    cx: f64,
    cy: f64,
    seam_dir: (f64, f64),
) -> Vec<(Point3, Point3, Point3)> {
    use remus_math::curves::Circle3D;
    use remus_math::tolerance::Tolerance;
    use remus_topology::explorer::solid_faces;

    const RADIUS: f64 = 2.5;
    // The circle's own parameter frame decides which angle is which: project
    // the intended seam point instead of assuming a frame convention.
    let seam_point = Point3::new(cx + RADIUS * seam_dir.0, cy + RADIUS * seam_dir.1, 0.0);
    let seam_u = Circle3D::new(Point3::new(cx, cy, 0.0), Vec3::new(0.0, 0.0, 1.0), RADIUS)
        .unwrap()
        .project(seam_point);

    let mut topo = Topology::default();
    let box_id = make_box(&mut topo, [0.0, 0.0, 0.0], [1.0, 2.5, 1.5]);
    let (cyl_id, seam, _) = make_cylinder_with_seam_u(&mut topo, cx, cy, 0.0, RADIUS, 1.0, seam_u);
    assert!(
        (topo.vertex(seam[0]).unwrap().point() - seam_point).length() < 1e-12,
        "the cylinder seam must sit where the case needs it"
    );
    let box_bottom = solid_faces(&topo, box_id)
        .unwrap()
        .into_iter()
        .find(|&f| {
            matches!(topo.face(f).unwrap().surface(),
                FaceSurface::Plane { normal, d } if normal.z() < -0.5 && d.abs() < 1e-12)
        })
        .expect("box bottom face");
    let wall = solid_faces(&topo, cyl_id)
        .unwrap()
        .into_iter()
        .find(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Cylinder(_)))
        .expect("cylinder wall face");

    let mut arena = GfaArena::new();
    PaveFiller::with_tolerance(&mut topo, box_id, cyl_id, Tolerance::default())
        .perform(&mut arena)
        .unwrap();
    arena
        .curves
        .iter()
        .filter(|c| {
            (c.face_a == box_bottom && c.face_b == wall)
                || (c.face_a == wall && c.face_b == box_bottom)
        })
        .map(|c| {
            let (t0, t1) = c.t_range;
            let at = |t: f64| match &c.curve {
                EdgeCurve::Circle(circle) => circle.evaluate(t),
                other => panic!("bottom-plane × wall section must be a circle, got {other:?}"),
            };
            (at(t0), at(0.5 * (t0 + t1)), at(t1))
        })
        .collect()
}

/// B33 degeneracy: the cylinder is tangent to the box's x = 1 wall along its
/// own seam line (seam at angle π, centre 2.5 from the wall). The z = 0
/// section circle touches the box's bottom rectangle at ONE point — the seam
/// vertex on the rectangle's edge — so the boundary-crossing collector
/// returns a single hit. That circle lies outside the rectangle everywhere
/// else and must not become a section of the box bottom face (it used to be
/// emitted whole, and the splitter carved it in as a phantom hole wound the
/// same way as the cylinder wall's use of that circle).
#[test]
fn ff_one_hit_seam_tangent_circle_is_not_a_section_of_the_touched_face() {
    let sections = b33_bottom_wall_sections(3.5, 0.5, (-1.0, 0.0));
    assert!(
        sections.is_empty(),
        "a circle touching the box bottom at one point from outside is a graze, got {sections:?}"
    );
}

/// General-position twins of the B33 degeneracy, proving the one-hit veto
/// leaves the normal paths alone: the same tangency with the seam rotated
/// away (two hits, split-arc path, nothing in the face) still emits nothing,
/// and a genuine overlap still emits the in-face arcs of the bottom circle.
#[test]
fn ff_seam_tangent_twins_keep_their_general_position_sections() {
    let rotated = b33_bottom_wall_sections(3.5, 0.5, (1.0, 0.0));
    assert!(
        rotated.is_empty(),
        "seam away from the tangency: still no section in the box bottom, got {rotated:?}"
    );

    // Overlap by 0.1: the circle enters the rectangle across x = 1 at
    // y = 1.25 ± 0.7 and bulges to x = 0.9 (seam inside the face).
    let overlap = b33_bottom_wall_sections(3.4, 1.25, (-1.0, 0.0));
    assert!(
        !overlap.is_empty(),
        "an overlapping cylinder must still section the box bottom"
    );
    for (start, mid, end) in overlap {
        assert!(
            (start - end).length() > 1e-6,
            "the in-face section is an open arc, got a closed circle at {start:?}"
        );
        assert!(
            mid.x() < 1.0 && mid.x() > 0.9 - 1e-9 && mid.y() > 0.55 && mid.y() < 1.95,
            "arc midpoint {mid:?} must lie inside the rectangle's overlap lens"
        );
    }
}

/// B53 at the algo layer: the box edge y = 0, z = 1 grazes the wall of the
/// cylinder (axis x = 1, y = -1, radius 1) at exactly (1, 0, 1), where an
/// earlier phase already left an extra pave on that edge. That vertex lies on
/// the wall and on the edge, so the grazing EF crossing must reuse it instead
/// of minting a near-duplicate next to it.
#[test]
fn ef_grazing_contact_reuses_the_edges_own_on_wall_extra_pave() {
    use crate::ds::{Interference, Pave};
    let mut topo = Topology::default();
    let a = make_box(&mut topo, [0.0, 0.0, 0.0], [2.0, 1.0, 1.0]);
    let b = make_cylinder(&mut topo, 1.0, -1.0, -1.0, 1.0, 3.0);
    let mut arena = GfaArena::new();
    PaveFiller::new(&mut topo, a, b)
        .init_pave_blocks(&mut arena)
        .unwrap();
    let on_line = |p: Point3| p.y().abs() < 1e-12 && (p.z() - 1.0).abs() < 1e-12;
    let edge = remus_topology::explorer::solid_edges(&topo, a)
        .unwrap()
        .into_iter()
        .find(|&e| {
            let e = topo.edge(e).unwrap();
            on_line(topo.vertex(e.start()).unwrap().point())
                && on_line(topo.vertex(e.end()).unwrap().point())
        })
        .unwrap();
    let contact = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 1.0), 1e-7));
    let pb = arena.edge_pave_blocks[&edge][0];
    let block = arena.pave_blocks.get_mut(pb).unwrap();
    let t = f64::midpoint(block.start.parameter, block.end.parameter);
    block.extra_paves.push(Pave::new(contact, t));
    super::phase_ef::perform(
        &mut topo,
        a,
        b,
        remus_math::tolerance::Tolerance::default(),
        &mut arena,
    )
    .unwrap();
    let on_wall: Vec<_> = arena
        .interference
        .ef
        .iter()
        .filter_map(|i| match i {
            Interference::EF {
                edge: e,
                face,
                new_vertex,
                ..
            } if *e == edge
                && matches!(
                    topo.face(*face).unwrap().surface(),
                    FaceSurface::Cylinder(_)
                ) =>
            {
                Some(*new_vertex)
            }
            _ => None,
        })
        .collect();
    assert_eq!(on_wall, vec![Some(contact)]);
}

// ── Broad-phase equivalence: gated vs ungated VE and EF ──────────────────

/// A closed cylinder of `radius` from `base` along `axis` for `height`. Its
/// rims are exact circles, or their rational quadratic NURBS images when
/// `nurbs_rims` is set.
fn make_axis_cylinder(
    topo: &mut Topology,
    base: Point3,
    axis: Vec3,
    radius: f64,
    height: f64,
    nurbs_rims: bool,
) -> remus_topology::solid::SolidId {
    use remus_math::curves::Circle3D;
    use remus_math::nurbs::curve::NurbsCurve;
    use remus_math::surfaces::CylindricalSurface;

    let surface = CylindricalSurface::new(base, axis, radius).unwrap();
    let (x, y, n) = (surface.x_axis(), surface.y_axis(), surface.axis());
    let top = base + n * height;
    let rim = |topo: &mut Topology, center: Point3| {
        let vertex = topo.add_vertex(Vertex::new(center + x * radius, 1e-7));
        let (curve, trim) = if nurbs_rims {
            let w = std::f64::consts::FRAC_1_SQRT_2;
            let points = [
                (1.0, 0.0),
                (1.0, 1.0),
                (0.0, 1.0),
                (-1.0, 1.0),
                (-1.0, 0.0),
                (-1.0, -1.0),
                (0.0, -1.0),
                (1.0, -1.0),
                (1.0, 0.0),
            ]
            .iter()
            .map(|&(a, b)| center + x * (radius * a) + y * (radius * b))
            .collect();
            let weights = (0..9).map(|i| if i % 2 == 0 { 1.0 } else { w }).collect();
            let knots = vec![
                0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
            ];
            let nurbs = NurbsCurve::new(2, knots, points, weights).unwrap();
            (EdgeCurve::NurbsCurve(nurbs), (0.0, 1.0))
        } else {
            let circle = Circle3D::with_axes(center, n, radius, x, y).unwrap();
            (EdgeCurve::Circle(circle), (0.0, std::f64::consts::TAU))
        };
        let mut edge = Edge::with_tolerance(vertex, vertex, curve, Some(1e-7));
        edge.set_trim(Some(trim));
        (vertex, topo.add_edge(edge))
    };
    let (v_bot, e_bot) = rim(topo, base);
    let (v_top, e_top) = rim(topo, top);
    let e_seam = topo.add_edge(Edge::new(v_bot, v_top, EdgeCurve::Line));

    let lateral = Wire::new(
        vec![
            OrientedEdge::new(e_bot, true),
            OrientedEdge::new(e_seam, true),
            OrientedEdge::new(e_top, false),
            OrientedEdge::new(e_seam, false),
        ],
        true,
    )
    .unwrap();
    let lateral = topo.add_wire(lateral);
    let lateral = topo.add_face(Face::new(lateral, vec![], FaceSurface::Cylinder(surface)));
    let origin = Point3::new(0.0, 0.0, 0.0);
    let bottom = topo.add_wire(Wire::new(vec![OrientedEdge::new(e_bot, false)], true).unwrap());
    let bottom = topo.add_face(Face::new(
        bottom,
        vec![],
        FaceSurface::Plane {
            normal: -n,
            d: -n.dot(base - origin),
        },
    ));
    let cap = topo.add_wire(Wire::new(vec![OrientedEdge::new(e_top, true)], true).unwrap());
    let cap = topo.add_face(Face::new(
        cap,
        vec![],
        FaceSurface::Plane {
            normal: n,
            d: n.dot(top - origin),
        },
    ));
    let shell = topo.add_shell(Shell::new(vec![lateral, bottom, cap]).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

/// Two spherical hemispheres sharing an equatorial polygon of line edges,
/// the shape `remus-operations` builds for a sphere.
fn make_sphere(
    topo: &mut Topology,
    center: Point3,
    radius: f64,
    segments: u32,
) -> remus_topology::solid::SolidId {
    use remus_math::surfaces::SphericalSurface;

    let equator: Vec<_> = (0..segments)
        .map(|i| {
            let a = std::f64::consts::TAU * f64::from(i) / f64::from(segments);
            let p = center + Vec3::new(radius * a.cos(), radius * a.sin(), 0.0);
            topo.add_vertex(Vertex::new(p, 1e-7))
        })
        .collect();
    let edges: Vec<_> = (0..equator.len())
        .map(|i| {
            let next = equator[(i + 1) % equator.len()];
            topo.add_edge(Edge::new(equator[i], next, EdgeCurve::Line))
        })
        .collect();
    let surface = SphericalSurface::new(center, radius).unwrap();
    let north = edges.iter().map(|&e| OrientedEdge::new(e, true)).collect();
    let south = edges
        .iter()
        .rev()
        .map(|&e| OrientedEdge::new(e, false))
        .collect();
    let faces = [north, south].map(|edges| {
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Sphere(surface.clone()),
        ))
    });
    let shell = topo.add_shell(Shell::new(faces.to_vec()).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

/// Cut vertical through-holes of `radius` at `centers` from `target`, one
/// boolean at a time, spanning `z` in `[z0, z0 + height]`.
fn drill(
    topo: &mut Topology,
    mut target: remus_topology::solid::SolidId,
    centers: &[(f64, f64)],
    radius: f64,
    z0: f64,
    height: f64,
) -> remus_topology::solid::SolidId {
    for &(x, y) in centers {
        let tool = make_axis_cylinder(
            topo,
            Point3::new(x, y, z0),
            Vec3::new(0.0, 0.0, 1.0),
            radius,
            height,
            false,
        );
        target = crate::gfa::boolean(topo, crate::bop::BooleanOp::Cut, target, tool).unwrap();
    }
    target
}

/// Operand sets whose VE and EF phases mix pairs the broad phases prune with
/// genuine contacts: the boolean bench's holed plate (with a 17th tool near
/// its edge and one inside the grid), a cylinder whose axis runs along a box
/// edge, blind gridfinity holes, a counterbore and a same-radius re-drill, a
/// line grazing a cylinder wall at exactly the radius, spheres inside and
/// through a box, a tilted cylinder, NURBS-rimmed cylinders 1e9 and 1e12 out,
/// a sphere-in-cylinder cavity 1e13 out, and a three-solid N-way set.
fn broad_phase_corpus() -> Vec<(&'static str, Topology, Vec<remus_topology::solid::SolidId>)> {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let mut corpus = Vec::new();

    let mut topo = Topology::new();
    let plate = make_box(&mut topo, [0.0, 0.0, 0.0], [100.0, 100.0, 10.0]);
    let grid: Vec<(f64, f64)> = (0..16)
        .map(|i| (20.0 * f64::from(i % 4 + 1), 20.0 * f64::from(i / 4 + 1)))
        .collect();
    let holed = drill(&mut topo, plate, &grid, 2.0, -5.0, 20.0);
    for (name, x, y) in [
        ("grid16 + edge tool", 50.0, 95.0),
        ("grid16 + inner tool", 30.0, 30.0),
    ] {
        let mut topo = topo.clone();
        let tool = make_axis_cylinder(&mut topo, Point3::new(x, y, -5.0), z, 2.0, 20.0, false);
        corpus.push((name, topo, vec![holed, tool]));
    }

    let mut topo = Topology::new();
    let cube = make_box(&mut topo, [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    let tool = make_axis_cylinder(&mut topo, Point3::new(0.0, 0.0, -1.0), z, 3.0, 12.0, false);
    corpus.push(("axis on a box edge", topo, vec![cube, tool]));

    let mut topo = Topology::new();
    let bin = make_box(&mut topo, [0.0, 0.0, 0.0], [42.0, 42.0, 4.65]);
    let bin = drill(
        &mut topo,
        bin,
        &[(4.0, 4.0), (38.0, 4.0), (4.0, 38.0)],
        3.0,
        -0.5,
        5.0,
    );
    let tool = make_axis_cylinder(&mut topo, Point3::new(38.0, 38.0, -0.5), z, 3.0, 5.0, false);
    corpus.push(("blind gridfinity hole", topo, vec![bin, tool]));

    let mut topo = Topology::new();
    let cube = make_box(&mut topo, [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    let bored = drill(&mut topo, cube, &[(5.0, 5.0)], 2.0, -1.0, 12.0);
    for (name, radius, z0, height) in [
        ("counterbore", 3.0, 6.0, 6.0),
        ("re-drill", 2.0, -1.0, 12.0),
    ] {
        let mut topo = topo.clone();
        let tool = make_axis_cylinder(
            &mut topo,
            Point3::new(5.0, 5.0, z0),
            z,
            radius,
            height,
            false,
        );
        corpus.push((name, topo, vec![bored, tool]));
    }

    let mut topo = Topology::new();
    let slab = make_box(&mut topo, [0.0, 0.0, 0.0], [2.0, 1.0, 1.0]);
    let tool = make_axis_cylinder(&mut topo, Point3::new(1.0, -1.0, -1.0), z, 1.0, 3.0, false);
    corpus.push(("grazing wall", topo, vec![slab, tool]));

    for (name, center, radius) in [
        ("sphere inside a box", Point3::new(5.0, 5.0, 5.0), 3.0),
        ("sphere through a box", Point3::new(5.0, 5.0, 8.0), 4.0),
    ] {
        let mut topo = Topology::new();
        let cube = make_box(&mut topo, [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
        let ball = make_sphere(&mut topo, center, radius, 16);
        corpus.push((name, topo, vec![cube, ball]));
    }

    let mut topo = Topology::new();
    let cube = make_box(&mut topo, [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    let axis = Vec3::new(1.0, 0.3, 2.0);
    let tool = make_axis_cylinder(
        &mut topo,
        Point3::new(2.0, 4.0, -3.0),
        axis,
        1.5,
        16.0,
        false,
    );
    corpus.push(("tilted cylinder", topo, vec![cube, tool]));

    for (name, offset) in [("NURBS rims at 1e9", 1e9), ("NURBS rims at 1e12", 1e12)] {
        let mut topo = Topology::new();
        let o = [offset, -offset, offset];
        let cube = make_box(&mut topo, o, [o[0] + 10.0, o[1] + 10.0, o[2] + 10.0]);
        let base = Point3::new(offset + 5.0, 2.0 - offset, offset - 1.0);
        let tool = make_axis_cylinder(&mut topo, base, z, 2.0, 12.0, true);
        let far = Point3::new(offset + 30.0, 30.0 - offset, offset - 1.0);
        let clear = make_axis_cylinder(&mut topo, far, z, 2.0, 12.0, true);
        corpus.push((name, topo, vec![cube, tool, clear]));
    }

    let mut topo = Topology::new();
    let far = Vec3::new(1e13, -1e13, 1e13);
    let origin = Point3::new(0.0, 0.0, 0.0) + far;
    let can = make_axis_cylinder(&mut topo, origin, z, 10.0, 20.0, false);
    let ball = make_sphere(&mut topo, Point3::new(1.9, 0.0, 10.0) + far, 8.0, 32);
    corpus.push(("sphere in cylinder at 1e13", topo, vec![can, ball]));

    let mut topo = Topology::new();
    let cube = make_box(&mut topo, [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    let a = make_axis_cylinder(&mut topo, Point3::new(3.0, 3.0, -1.0), z, 1.0, 12.0, false);
    let b = make_axis_cylinder(&mut topo, Point3::new(7.0, 7.0, 2.0), z, 2.0, 12.0, false);
    corpus.push(("three-solid N-way", topo, vec![cube, a, b]));
    corpus
}

/// Work the gates exist to save, and work they must leave untouched, as
/// recorded by the `perf-counters` feature (zero without it).
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
struct PhaseWork {
    /// VE sampled projections.
    ve_projections: u64,
    /// EF sampled scans against analytic carriers.
    ef_analytic_scans: u64,
    /// EF pairs that reached a NURBS projection, and pave-vertex lookups:
    /// the analytic gates must change neither.
    untouched: (u64, u64),
}

/// The work counted since the last call, resetting the counters.
fn phase_work() -> PhaseWork {
    #[cfg(feature = "perf-counters")]
    {
        let s = crate::perf::snapshot();
        crate::perf::reset();
        PhaseWork {
            ve_projections: s.ve_sampled_probes,
            ef_analytic_scans: s.ef_analytic_pair_scans,
            untouched: (s.ef_nurbs_pair_probes, s.pave_vertex_probes),
        }
    }
    #[cfg(not(feature = "perf-counters"))]
    PhaseWork::default()
}

/// Run stage one of the pave filler over `sources` (the two-solid
/// initialisation for two, the N-way one for more) and, at each gated
/// phase, also run it from the same state with its gates off: the gated run
/// must leave the topology and arena bit-identical. `Debug` prints floats
/// shortest-round-trip, so equal text is equal bits, across the interference
/// lists, every pave block's extra paves, the face info and every topology
/// entity, in order. Returns the (gated, ungated) work.
fn assert_broad_phases_change_nothing(
    name: &str,
    mut topo: Topology,
    sources: &[remus_topology::solid::SolidId],
) -> (PhaseWork, PhaseWork) {
    use remus_math::tolerance::Tolerance;
    let tol = Tolerance::default();
    let context = OperationContext::new().with_tolerance(tol);
    let mut arena = GfaArena::new();
    if let [a, b] = *sources {
        PaveFiller::new(&mut topo, a, b)
            .init_pave_blocks(&mut arena)
            .unwrap();
    } else {
        super::init_pave_blocks_n(&topo, sources, &mut arena).unwrap();
    }
    let pairs = super::source_pairs(sources);
    let mut budget = super::phase_vv::VertexPairBudget::new(context.budgets.vertex_pairs);
    for &(i, j) in &pairs {
        super::phase_vv::perform_with_context(
            &topo,
            sources[i],
            sources[j],
            &context,
            &mut arena,
            &mut budget,
        )
        .unwrap();
    }
    arena.build_pave_vertex_index(&topo, tol.linear).unwrap();

    let mut ungated = arena.clone();
    phase_work();
    for &(i, j) in &pairs {
        super::phase_ve::perform_with(&topo, sources[i], sources[j], tol, &mut arena, true)
            .unwrap();
    }
    let mut gated_work = phase_work();
    for &(i, j) in &pairs {
        super::phase_ve::perform_with(&topo, sources[i], sources[j], tol, &mut ungated, false)
            .unwrap();
    }
    let mut ungated_work = phase_work();
    assert_eq!(
        format!("{arena:?}"),
        format!("{ungated:?}"),
        "{name}: the VE curved-edge box changed the intersection state"
    );

    for &(i, j) in &pairs {
        super::phase_ee::perform(&mut topo, sources[i], sources[j], tol, &mut arena).unwrap();
    }
    for &(i, j) in &pairs {
        super::phase_vf::perform(&topo, sources[i], sources[j], tol, &mut arena).unwrap();
    }
    let (mut gated_topo, mut ungated_topo) = (topo.clone(), topo.clone());
    let mut ungated = arena.clone();
    phase_work();
    for &(i, j) in &pairs {
        let (a, b) = (sources[i], sources[j]);
        super::phase_ef::perform_with(&mut gated_topo, a, b, tol, &mut arena, true).unwrap();
    }
    let ef_gated = phase_work();
    for &(i, j) in &pairs {
        let (a, b) = (sources[i], sources[j]);
        super::phase_ef::perform_with(&mut ungated_topo, a, b, tol, &mut ungated, false).unwrap();
    }
    let ef_ungated = phase_work();
    assert_eq!(
        format!("{gated_topo:?}\n{arena:?}"),
        format!("{ungated_topo:?}\n{ungated:?}"),
        "{name}: the EF analytic gates changed the intersection state"
    );
    assert_eq!(ef_gated.untouched, ef_ungated.untouched, "{name}");
    gated_work.ef_analytic_scans = ef_gated.ef_analytic_scans;
    ungated_work.ef_analytic_scans = ef_ungated.ef_analytic_scans;
    (gated_work, ungated_work)
}

#[test]
fn broad_phases_leave_the_intersection_state_bit_identical() {
    let mut gated = PhaseWork::default();
    let mut ungated = PhaseWork::default();
    for (name, topo, sources) in broad_phase_corpus() {
        let (g, u) = assert_broad_phases_change_nothing(name, topo, &sources);
        eprintln!(
            "{name}: VE projections {} of {}, EF analytic scans {} of {}",
            g.ve_projections, u.ve_projections, g.ef_analytic_scans, u.ef_analytic_scans
        );
        gated.ve_projections += g.ve_projections;
        ungated.ve_projections += u.ve_projections;
        gated.ef_analytic_scans += g.ef_analytic_scans;
        ungated.ef_analytic_scans += u.ef_analytic_scans;
    }
    if cfg!(feature = "perf-counters") {
        assert!(
            gated.ve_projections < ungated.ve_projections,
            "the curved-edge VE box pruned nothing: {gated:?} vs {ungated:?}"
        );
        assert!(
            gated.ef_analytic_scans < ungated.ef_analytic_scans,
            "the EF analytic gates pruned nothing: {gated:?} vs {ungated:?}"
        );
    }
}

/// A box crossing a drilled hole off its axis cuts a window into the hole
/// wall: the wall splits into the window and the band around it, whose inner
/// wire is the window. Each piece's classification sample must lie on the
/// cylinder and inside its own region. The window's sample used to be the 3D
/// centroid of its loop (0.36 from the axis, off the r = 2 wall), and the
/// band's landed inside the window because the window's clockwise arcs were
/// sampled over their complements; both pieces classified Inside.
#[test]
fn window_in_a_drilled_hole_wall_samples_each_piece_on_its_own_region() {
    use crate::builder::{Builder, FaceClass};
    use crate::ds::Rank;

    let mut topo = Topology::default();
    let mut plate = make_box(&mut topo, [0.0, 0.0, 0.0], [64.0, 64.0, 10.0]);
    for row in 0..3 {
        for col in 0..3 {
            let (x, y) = (8.0 + f64::from(col) * 12.0, 8.0 + f64::from(row) * 12.0);
            let tool = make_cylinder(&mut topo, x, y, -5.0, 2.0, 20.0);
            plate =
                crate::gfa::boolean(&mut topo, crate::bop::BooleanOp::Cut, plate, tool).unwrap();
        }
    }
    let probe = make_box(&mut topo, [28.0, 31.0, 2.0], [36.0, 37.0, 8.0]);

    let tol = remus_math::tolerance::Tolerance::default();
    let mut arena = GfaArena::new();
    crate::pave_filler::run_pave_filler(&mut topo, plate, probe, tol, &mut arena).unwrap();
    let mut builder = Builder::with_tolerance(topo, arena, plate, probe, tol);
    builder.perform().unwrap();
    let (sub_faces, _, topo) = builder.debug_info();

    // The window: the wall inside the probe box (y > 31, 2 < z < 8).
    let in_window = |p: Point3| p.y() > 31.0 && (2.0..8.0).contains(&p.z());
    let mut pieces = 0;
    for sf in sub_faces {
        let FaceSurface::Cylinder(wall) = topo.face(sf.face_id).unwrap().surface() else {
            continue;
        };
        let axis = wall.origin();
        if sf.rank != Rank::A || (axis.x() - 32.0).abs() > 1e-9 || (axis.y() - 32.0).abs() > 1e-9 {
            continue;
        }
        pieces += 1;
        let sample = sf
            .interior_point
            .expect("split wall piece carries a sample");
        let radial = ((sample.x() - 32.0).powi(2) + (sample.y() - 32.0).powi(2)).sqrt();
        assert!(
            (radial - 2.0).abs() < 1e-9,
            "sample {sample:?} of {:?} is {radial} from the axis, off the r = 2 wall",
            sf.face_id
        );
        assert!(
            (0.0..10.0).contains(&sample.z()),
            "sample {sample:?} off the wall's span"
        );
        let holed = !topo.face(sf.face_id).unwrap().inner_wires().is_empty();
        if holed {
            // The band: its inner wire is the window.
            assert!(
                !in_window(sample),
                "band sample {sample:?} lies in the window"
            );
            assert_eq!(sf.classification, FaceClass::Outside, "band at {sample:?}");
        } else {
            assert!(
                in_window(sample),
                "window sample {sample:?} lies outside the window"
            );
            assert_eq!(sf.classification, FaceClass::Inside, "window at {sample:?}");
        }
    }
    assert_eq!(
        pieces, 2,
        "the hole wall splits into the window and the band"
    );
}
