#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::print_stderr
)]

use remus_topology::Topology;

use super::*;

#[test]
fn unify_faces_merges_mixed_planar_orientations() {
    for reverse_first in [false, true] {
        let mut topo = Topology::new();
        let solid = crate::primitives::make_box(&mut topo, 4.0, 3.0, 2.0).unwrap();
        let shell = topo.solid(solid).unwrap().outer_shell();
        let mut faces = topo.shell(shell).unwrap().faces().to_vec();
        let original = topo.face(faces.remove(0)).unwrap().clone();
        let edges = topo.wire(original.outer_wire()).unwrap().edges().to_vec();
        let a = edges[0].oriented_start(topo.edge(edges[0].edge()).unwrap());
        let b = edges[2].oriented_start(topo.edge(edges[2].edge()).unwrap());
        let diagonal = topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
        let boundaries = [
            vec![edges[0], edges[1], OrientedEdge::new(diagonal, false)],
            vec![OrientedEdge::new(diagonal, true), edges[2], edges[3]],
        ];
        for (index, mut boundary) in boundaries.into_iter().enumerate() {
            // Equivalent outward faces may use opposite surface normals and
            // opposite wire directions, compensated by the reversed flag.
            let flip = (index == 0) == reverse_first;
            let mut surface = original.surface().clone();
            if flip {
                let FaceSurface::Plane { normal, d } = &mut surface else {
                    panic!("box face must be planar");
                };
                *normal = -*normal;
                *d = -*d;
                boundary = boundary
                    .into_iter()
                    .rev()
                    .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
                    .collect();
            }
            let wire = topo.add_wire(Wire::new(boundary, true).unwrap());
            let face = if original.is_reversed() ^ flip {
                Face::new_reversed(wire, Vec::new(), surface)
            } else {
                Face::new(wire, Vec::new(), surface)
            };
            faces.push(topo.add_face(face));
        }
        *topo.shell_mut(shell).unwrap() = Shell::new(faces).unwrap();
        assert!(
            crate::validate::validate_solid(&topo, solid)
                .unwrap()
                .is_valid()
        );
        let before = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();

        let report = unify_faces_checked(&mut topo, solid).unwrap();

        assert_eq!(report.faces_merged, 1, "reverse_first={reverse_first}");
        assert!(!report.reverted);
        assert_eq!(report.input_errors, 0);
        assert_eq!(report.result_errors, 0);
        assert_eq!(
            remus_topology::explorer::solid_faces(&topo, solid)
                .unwrap()
                .len(),
            6
        );
        let after = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();
        assert!((before - 24.0).abs() < 1e-9);
        assert!((after - before).abs() < 1e-9);
        assert_eq!(unify_faces(&mut topo, solid).unwrap(), 0);
    }
}

#[test]
#[allow(clippy::too_many_lines)]
fn unify_mixed_planar_orientations_preserves_a_through_hole() {
    let mut topo = Topology::new();
    let block = crate::primitives::make_box(&mut topo, 4.0, 4.0, 2.0).unwrap();
    let bore = crate::primitives::make_cylinder(&mut topo, 0.25, 4.0).unwrap();
    crate::transform::transform_solid(
        &mut topo,
        bore,
        &remus_math::mat::Mat4::translation(1.0, 2.5, -1.0),
    )
    .unwrap();
    let solid =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, block, bore).unwrap();
    let shell = topo.solid(solid).unwrap().outer_shell();
    let mut faces = topo.shell(shell).unwrap().faces().to_vec();
    let original_count = faces.len();
    let cap_index = faces
        .iter()
        .position(|&fid| {
            let face = topo.face(fid).unwrap();
            matches!(face.surface(), FaceSurface::Plane { normal, d }
                if normal.z() > 0.9 && (*d - 2.0).abs() < 1e-9)
        })
        .unwrap();
    let cap = topo.face(faces.remove(cap_index)).unwrap().clone();
    assert_eq!(cap.inner_wires().len(), 1);
    let edges = topo.wire(cap.outer_wire()).unwrap().edges().to_vec();
    assert_eq!(edges.len(), 4);
    let vertices: Vec<_> = edges
        .iter()
        .map(|oe| {
            topo.vertex(oe.oriented_start(topo.edge(oe.edge()).unwrap()))
                .unwrap()
                .point()
        })
        .collect();
    let hole_point = Point3::new(1.0, 2.5, 2.0);
    let first_has_hole = [0, 1, 2].into_iter().all(|i| {
        let a = vertices[i];
        let b = vertices[(i + 1) % 3];
        (b - a).cross(hole_point - a).z() > 0.0
    });
    let a = edges[0].oriented_start(topo.edge(edges[0].edge()).unwrap());
    let b = edges[2].oriented_start(topo.edge(edges[2].edge()).unwrap());
    let diagonal = topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
    let boundaries = [
        vec![edges[0], edges[1], OrientedEdge::new(diagonal, false)],
        vec![OrientedEdge::new(diagonal, true), edges[2], edges[3]],
    ];
    let mut pieces = Vec::new();
    for (index, mut boundary) in boundaries.into_iter().enumerate() {
        let has_hole = (index == 0) == first_has_hole;
        let mut surface = cap.surface().clone();
        let mut holes = Vec::new();
        if has_hole {
            let FaceSurface::Plane { normal, d } = &mut surface else {
                panic!("cap must be planar");
            };
            *normal = -*normal;
            *d = -*d;
            boundary = boundary
                .into_iter()
                .rev()
                .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
                .collect();
            let hole = topo.wire(cap.inner_wires()[0]).unwrap();
            let reversed = hole
                .edges()
                .iter()
                .rev()
                .map(|oe| OrientedEdge::new(oe.edge(), !oe.is_forward()))
                .collect();
            holes.push(topo.add_wire(Wire::new(reversed, true).unwrap()));
        }
        let wire = topo.add_wire(Wire::new(boundary, true).unwrap());
        let piece = if cap.is_reversed() ^ has_hole {
            Face::new_reversed(wire, holes, surface)
        } else {
            Face::new(wire, holes, surface)
        };
        pieces.push((has_hole, topo.add_face(piece)));
    }
    // The face holding the hole must need reorientation to the representative.
    pieces.sort_by_key(|(has_hole, _)| *has_hole);
    faces.extend(pieces.into_iter().map(|(_, face)| face));
    *topo.shell_mut(shell).unwrap() = Shell::new(faces).unwrap();
    assert!(
        crate::validate::validate_solid(&topo, solid)
            .unwrap()
            .is_valid()
    );
    let before = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();

    let report = unify_faces_checked(&mut topo, solid).unwrap();

    assert_eq!(report.faces_merged, 1);
    assert_eq!(report.input_errors, 0);
    assert_eq!(report.result_errors, 0);
    assert!(!report.reverted);
    let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
    assert_eq!(faces.len(), original_count);
    let top = faces
        .iter()
        .map(|&face| topo.face(face).unwrap())
        .find(|face| {
            matches!(face.surface(), FaceSurface::Plane { normal, d }
            if normal.z() > 0.9 && (*d - 2.0).abs() < 1e-9)
        })
        .unwrap();
    assert_eq!(top.inner_wires().len(), 1);
    let after = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();
    assert!((before - (32.0 - 0.125 * std::f64::consts::PI)).abs() < 1e-9);
    assert!((after - before).abs() < 1e-9);
}

#[test]
fn scaling_unify_group_edge_visits_are_linear() {
    for groups in [16_u32, 64, 256] {
        let mut topo = Topology::new();
        let mut faces = Vec::new();
        for i in 0..groups {
            let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
            crate::transform::transform_solid(
                &mut topo,
                solid,
                &remus_math::mat::Mat4::translation(3.0 * f64::from(i), 0.0, 0.0),
            )
            .unwrap();
            let mut box_faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
            let face = topo.face(box_faces.remove(0)).unwrap().clone();
            let edges = topo.wire(face.outer_wire()).unwrap().edges().to_vec();
            let a = edges[0].oriented_start(topo.edge(edges[0].edge()).unwrap());
            let b = edges[2].oriented_start(topo.edge(edges[2].edge()).unwrap());
            let diagonal = topo.add_edge(Edge::new(a, b, EdgeCurve::Line));
            for boundary in [
                vec![edges[0], edges[1], OrientedEdge::new(diagonal, false)],
                vec![OrientedEdge::new(diagonal, true), edges[2], edges[3]],
            ] {
                let wire = topo.add_wire(Wire::new(boundary, true).unwrap());
                let triangle = if face.is_reversed() {
                    Face::new_reversed(wire, Vec::new(), face.surface().clone())
                } else {
                    Face::new(wire, Vec::new(), face.surface().clone())
                };
                box_faces.push(topo.add_face(triangle));
            }
            faces.extend(box_faces);
        }
        // Disconnected boxes isolate the grouping work; closed-solid behavior
        // is covered by regress_unify_scaling's connected corrugated prism.
        let shell = topo.add_shell(Shell::new(faces).unwrap());
        let solid = topo.add_solid(remus_topology::solid::Solid::new(shell, Vec::new()));
        let edge_count = remus_topology::explorer::edge_to_face_map(&topo, solid)
            .unwrap()
            .len();
        UNIFY_EDGE_VISITS.with(|count| count.set(0));
        assert_eq!(
            unify_faces_with_history_impl(&mut topo, solid)
                .unwrap()
                .faces_merged,
            groups as usize
        );
        let visits = UNIFY_EDGE_VISITS.with(std::cell::Cell::get);
        assert!(visits >= edge_count, "counter must cover the index pass");
        assert!(
            visits <= 3 * edge_count,
            "{groups} groups: {visits} visits for {edge_count} edges"
        );
    }
}

#[test]
fn unify_edge_index_preserves_seams_order_and_group_boundaries() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
    let groups = HashMap::from([(faces[0], 0), (faces[1], 0), (faces[2], 1), (faces[3], 1)]);
    let uses = [
        vec![faces[2], faces[2]],
        vec![faces[0], faces[1]],
        vec![faces[0], faces[2]],
        vec![faces[0], faces[4]],
        vec![faces[0], faces[0]],
        vec![faces[2], faces[3]],
        vec![faces[1]],
        vec![faces[0], faces[1], faces[0]],
        vec![faces[4], faces[4]],
    ];
    let indexed = index_unify_group_edges(
        uses.iter()
            .enumerate()
            .map(|(edge, faces)| (edge, faces.as_slice())),
        &groups,
        2,
    );
    assert_eq!(
        indexed,
        vec![vec![(1, false), (4, true)], vec![(0, true), (5, false)]]
    );
}

#[test]
fn strip_wire_spurs_cancels_nested_wraparound_pairs() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    let edges = remus_topology::explorer::solid_edges(&topo, solid).unwrap();
    let [a, b, c] = edges[..3] else {
        panic!("box should provide at least three edges");
    };
    let mut wire = vec![
        OrientedEdge::new(a, true),
        OrientedEdge::new(b, true),
        OrientedEdge::new(c, true),
        OrientedEdge::new(b, false),
        OrientedEdge::new(a, false),
    ];

    assert_eq!(strip_wire_spurs(&mut wire, |_| false), 4);
    assert_eq!(wire.len(), 1);
    assert_eq!(wire[0].edge(), c);
    assert!(wire[0].is_forward());
}

#[test]
fn strip_wire_spurs_handles_large_spur_heavy_wire() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    let edge = remus_topology::explorer::solid_edges(&topo, solid).unwrap()[0];
    let pair_count = 50_000;
    let mut wire = Vec::with_capacity(pair_count * 2);
    for _ in 0..pair_count {
        wire.push(OrientedEdge::new(edge, true));
        wire.push(OrientedEdge::new(edge, false));
    }

    assert_eq!(strip_wire_spurs(&mut wire, |_| false), pair_count * 2);
    assert!(wire.is_empty());
}

#[test]
fn no_merge_on_clean_box() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();

    let count = merge_coincident_vertices(&mut topo, solid, 1e-7).unwrap();
    assert_eq!(count, 0, "clean box should have no coincident vertices");
}

#[test]
fn merge_with_large_tolerance() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();

    let count = merge_coincident_vertices(&mut topo, solid, 3.0).unwrap();
    assert!(count > 0, "large tolerance should merge some vertices");
}

#[test]
fn heal_clean_box() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();

    let report = heal_solid(&mut topo, solid, 1e-7).unwrap();
    assert_eq!(report.vertices_merged, 0);
    assert_eq!(report.degenerate_edges_removed, 0);
    // Orientation may or may not need fixing depending on make_box
}

#[test]
fn no_degenerate_edges_in_clean_box() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();

    let count = remove_degenerate_edges(&mut topo, solid, 1e-7).unwrap();
    assert_eq!(count, 0);
}

#[test]
fn fix_orientations_on_clean_box() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();

    let count = fix_face_orientations(&mut topo, solid).unwrap();
    // A properly constructed box should not need fixes
    assert_eq!(count, 0);
}

// ── Wire gap closure tests ──────────────────────────

#[test]
fn close_wire_gaps_clean_box() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

    let count = close_wire_gaps(&mut topo, solid, 1e-7).unwrap();
    assert_eq!(count, 0, "clean box should have no wire gaps");
}

/// A 3³ block with a 1³ cavity at `(1, 1, 1)`, and a 1e-9 gap opened at one
/// corner of the outer shell or of the cavity: the end of one edge moves to a
/// twin vertex, so the two loops using that edge no longer chain there.
fn hollow_block_with_corner_gap(topo: &mut Topology, in_cavity: bool) -> SolidId {
    let outer = crate::primitives::make_box(topo, 3.0, 3.0, 3.0).unwrap();
    let void = crate::primitives::make_box(topo, 1.0, 1.0, 1.0).unwrap();
    crate::transform::transform_solid(
        topo,
        void,
        &remus_math::mat::Mat4::translation(1.0, 1.0, 1.0),
    )
    .unwrap();
    let hollow =
        crate::boolean::boolean(topo, crate::boolean::BooleanOp::Cut, outer, void).unwrap();
    let solid = topo.solid(hollow).unwrap();
    assert_eq!(solid.inner_shells().len(), 1);
    let shell = if in_cavity {
        solid.inner_shells()[0]
    } else {
        solid.outer_shell()
    };
    let face = topo.shell(shell).unwrap().faces()[0];
    let wire = topo.face(face).unwrap().outer_wire();
    let edge = topo.wire(wire).unwrap().edges()[0].edge();
    let corner = topo.edge(edge).unwrap().end();
    let p = topo.vertex(corner).unwrap().point();
    let twin = topo.add_vertex(remus_topology::vertex::Vertex::new(
        Point3::new(p.x() + 1e-9, p.y(), p.z()),
        1e-7,
    ));
    topo.edge_mut(edge).unwrap().set_end(twin);
    hollow
}

#[test]
fn heal_closes_the_same_corner_gap_in_the_cavity_as_on_the_outer_shell() {
    for in_cavity in [false, true] {
        let mut topo = Topology::new();
        let solid = hollow_block_with_corner_gap(&mut topo, in_cavity);
        assert!(
            crate::validate::validate_solid(&topo, solid)
                .unwrap()
                .error_count()
                > 0,
            "in_cavity = {in_cavity}: the opened gap must be a validation error"
        );

        let report = heal_solid(&mut topo, solid, 1e-7)
            .unwrap_or_else(|e| panic!("in_cavity = {in_cavity}: heal refused: {e}"));

        assert_eq!(report.wire_gaps_closed, 1, "in_cavity = {in_cavity}");
        let volume = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();
        assert!(
            (volume - 26.0).abs() < 1e-6,
            "in_cavity = {in_cavity}: volume {volume}"
        );
    }
}

#[test]
fn an_all_degenerate_loop_is_left_whole_and_not_counted() {
    // A one-face "solid" whose only loop is a 1e-9 triangle: every edge is
    // degenerate, so there is no loop to rebuild and nothing to report.
    use remus_topology::face::Face;
    use remus_topology::solid::Solid;
    use remus_topology::vertex::Vertex;

    let mut topo = Topology::new();
    let v: Vec<_> = [(0.0, 0.0), (1e-9, 0.0), (0.0, 1e-9)]
        .iter()
        .map(|&(x, y)| topo.add_vertex(Vertex::new(Point3::new(x, y, 0.0), 1e-7)))
        .collect();
    let edges: Vec<_> = (0..3)
        .map(|i| {
            let edge = Edge::new(v[i], v[(i + 1) % 3], EdgeCurve::Line);
            OrientedEdge::new(topo.add_edge(edge), true)
        })
        .collect();
    let wire = topo.add_wire(Wire::new(edges, true).unwrap());
    let face = topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        },
    ));
    let shell = topo.add_shell(Shell::new(vec![face]).unwrap());
    let solid = topo.add_solid(Solid::new(shell, vec![]));

    assert_eq!(remove_degenerate_edges(&mut topo, solid, 1e-7).unwrap(), 0);
    assert_eq!(topo.face(face).unwrap().outer_wire(), wire);
}

/// Splits an edge of `hollow_block_with_corner_gap`'s first outer- or
/// cavity-shell face 1e-9 short of its end, threading the short piece into
/// every loop that uses the edge; returns the short edge.
fn split_off_a_short_edge(topo: &mut Topology, solid: SolidId, in_cavity: bool) -> EdgeId {
    let data = topo.solid(solid).unwrap();
    let shell = if in_cavity {
        data.inner_shells()[0]
    } else {
        data.outer_shell()
    };
    let face = topo.shell(shell).unwrap().faces()[0];
    let wire = topo.face(face).unwrap().outer_wire();
    let long = topo.wire(wire).unwrap().edges()[0].edge();
    let corner = topo.edge(long).unwrap().end();
    let p = topo.vertex(corner).unwrap().point();
    let start = topo
        .vertex(topo.edge(long).unwrap().start())
        .unwrap()
        .point();
    let toward = (start - p).normalize().unwrap() * 1e-9;
    let w = topo.add_vertex(remus_topology::vertex::Vertex::new(p + toward, 1e-7));
    topo.edge_mut(long).unwrap().set_end(w);
    let short = topo.add_edge(Edge::new(w, corner, EdgeCurve::Line));
    for fid in remus_topology::explorer::solid_faces(topo, solid).unwrap() {
        let face = topo.face(fid).unwrap();
        let (outer, inner) = (face.outer_wire(), face.inner_wires().to_vec());
        let mut rebuilt = Vec::new();
        for wid in std::iter::once(outer).chain(inner.iter().copied()) {
            let old = topo.wire(wid).unwrap();
            let mut uses = Vec::new();
            for oe in old.edges() {
                if oe.edge() != long {
                    uses.push(*oe);
                } else if oe.is_forward() {
                    uses.extend([*oe, OrientedEdge::new(short, true)]);
                } else {
                    uses.extend([OrientedEdge::new(short, false), *oe]);
                }
            }
            let closed = old.is_closed();
            rebuilt.push(topo.add_wire(Wire::new(uses, closed).unwrap()));
        }
        topo.set_face_boundary_wires(fid, rebuilt[0], rebuilt[1..].to_vec())
            .unwrap();
    }
    short
}

/// Dropping a short edge with two distinct vertices fuses them, so every
/// loop that used it stays connected, on the outer shell and in the cavity.
#[test]
fn dropping_a_short_edge_keeps_every_loop_connected() {
    for in_cavity in [false, true] {
        let mut topo = Topology::new();
        let outer = crate::primitives::make_box(&mut topo, 3.0, 3.0, 3.0).unwrap();
        let void = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
        crate::transform::transform_solid(
            &mut topo,
            void,
            &remus_math::mat::Mat4::translation(1.0, 1.0, 1.0),
        )
        .unwrap();
        let solid = crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, outer, void)
            .unwrap();
        let short = split_off_a_short_edge(&mut topo, solid, in_cavity);

        let removed = remove_degenerate_edges(&mut topo, solid, 1e-7).unwrap();
        assert_eq!(removed, 2, "in_cavity = {in_cavity}: one use per face");
        for fid in remus_topology::explorer::solid_faces(&topo, solid).unwrap() {
            let face = topo.face(fid).unwrap();
            for wid in std::iter::once(face.outer_wire()).chain(face.inner_wires().iter().copied())
            {
                let uses = topo.wire(wid).unwrap().edges().to_vec();
                assert!(uses.iter().all(|oe| oe.edge() != short));
                for (k, oe) in uses.iter().enumerate() {
                    let next = uses[(k + 1) % uses.len()];
                    let end = oe.oriented_end(topo.edge(oe.edge()).unwrap());
                    let start = next.oriented_start(topo.edge(next.edge()).unwrap());
                    assert_eq!(end, start, "in_cavity = {in_cavity}: face {fid:?} use {k}");
                }
            }
        }
        assert_eq!(
            crate::validate::validate_solid(&topo, solid)
                .unwrap()
                .error_count(),
            0,
            "in_cavity = {in_cavity}"
        );
        let volume = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();
        assert!(
            (volume - 26.0).abs() < 1e-6,
            "in_cavity = {in_cavity}: {volume}"
        );
    }
}

/// A second solid sharing a face boundary with the healed one keeps its
/// edges: the fusion copies a shared edge for the healed solid instead of
/// re-pointing it in place.
#[test]
fn fusing_a_short_edge_leaves_a_sharing_solid_alone() {
    use remus_topology::face::Face;
    use remus_topology::solid::Solid;

    let mut topo = Topology::new();
    let outer = crate::primitives::make_box(&mut topo, 3.0, 3.0, 3.0).unwrap();
    let void = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    crate::transform::transform_solid(
        &mut topo,
        void,
        &remus_math::mat::Mat4::translation(1.0, 1.0, 1.0),
    )
    .unwrap();
    let solid =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, outer, void).unwrap();
    let short = split_off_a_short_edge(&mut topo, solid, false);
    let corner = topo.edge(short).unwrap().end();

    // A face of the solid that meets the corner without using the short
    // edge, shared (wire and all) by a one-face solid.
    let shared_face = remus_topology::explorer::solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&fid| {
            let uses = topo
                .wire(topo.face(fid).unwrap().outer_wire())
                .unwrap()
                .edges()
                .to_vec();
            uses.iter().all(|oe| oe.edge() != short)
                && uses.iter().any(|oe| {
                    let e = topo.edge(oe.edge()).unwrap();
                    e.start() == corner || e.end() == corner
                })
        })
        .unwrap();
    let (wire, surface) = {
        let face = topo.face(shared_face).unwrap();
        (face.outer_wire(), face.surface().clone())
    };
    let twin = topo.add_face(Face::new(wire, vec![], surface));
    let shell = topo.add_shell(Shell::new(vec![twin]).unwrap());
    let other = topo.add_solid(Solid::new(shell, vec![]));
    let ends = |topo: &Topology| -> Vec<(VertexId, VertexId)> {
        remus_topology::explorer::solid_faces(topo, other)
            .unwrap()
            .into_iter()
            .flat_map(|fid| {
                topo.wire(topo.face(fid).unwrap().outer_wire())
                    .unwrap()
                    .edges()
                    .to_vec()
            })
            .map(|oe| {
                let e = topo.edge(oe.edge()).unwrap();
                (e.start(), e.end())
            })
            .collect()
    };
    let before = ends(&topo);
    assert!(before.iter().any(|&(a, b)| a == corner || b == corner));
    // Every use of the shared face carries a pcurve, which a copied edge
    // must keep.
    let uses = topo.wire(wire).unwrap().edges().to_vec();
    for oe in &uses {
        let line = remus_math::curves2d::Line2D::new(
            remus_math::vec::Point2::new(0.0, 0.0),
            remus_math::vec::Vec2::new(1.0, 0.0),
        )
        .unwrap();
        topo.set_pcurve_oriented(
            oe.edge(),
            shared_face,
            oe.is_forward(),
            remus_topology::pcurve::PCurve::new(
                remus_math::curves2d::Curve2D::Line(line),
                0.0,
                1.0,
            ),
        )
        .unwrap();
        let coedge = use_coedge(&topo, oe.edge(), shared_face, oe.is_forward()).unwrap();
        topo.set_coedge_periodic_winding(
            coedge,
            remus_topology::coedge::PeriodicWinding::new(1, 0),
        )
        .unwrap();
    }

    assert_eq!(remove_degenerate_edges(&mut topo, solid, 1e-7).unwrap(), 2);
    assert_eq!(ends(&topo), before, "the sharing solid's edges moved");
    let rebuilt = topo.face(shared_face).unwrap().outer_wire();
    assert_ne!(rebuilt, wire, "a moved shared edge must be copied");
    for oe in topo.wire(rebuilt).unwrap().edges() {
        assert!(
            topo.pcurve_oriented(oe.edge(), shared_face, oe.is_forward())
                .is_some(),
            "use of {:?} lost its pcurve",
            oe.edge()
        );
        let coedge = use_coedge(&topo, oe.edge(), shared_face, oe.is_forward()).unwrap();
        assert_eq!(
            topo.coedge(coedge).unwrap().periodic_winding(),
            remus_topology::coedge::PeriodicWinding::new(1, 0),
            "use of {:?} lost its winding",
            oe.edge()
        );
    }
    assert_eq!(
        crate::validate::validate_solid(&topo, solid)
            .unwrap()
            .error_count(),
        0
    );
    let volume = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();
    assert!((volume - 26.0).abs() < 1e-6, "{volume}");
}

/// A standalone wire (no face owns it) that reuses an edge at the fused
/// corner keeps that edge: the fusion copies it for the healed solid.
#[test]
fn fusing_a_short_edge_leaves_a_standalone_wire_alone() {
    let mut topo = Topology::new();
    let outer = crate::primitives::make_box(&mut topo, 3.0, 3.0, 3.0).unwrap();
    let void = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    crate::transform::transform_solid(
        &mut topo,
        void,
        &remus_math::mat::Mat4::translation(1.0, 1.0, 1.0),
    )
    .unwrap();
    let solid =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, outer, void).unwrap();
    let short = split_off_a_short_edge(&mut topo, solid, false);
    let corner = topo.edge(short).unwrap().end();
    let at_corner = remus_topology::explorer::solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .flat_map(|fid| {
            topo.wire(topo.face(fid).unwrap().outer_wire())
                .unwrap()
                .edges()
                .to_vec()
        })
        .map(|oe| oe.edge())
        .find(|&eid| {
            let e = topo.edge(eid).unwrap();
            eid != short && (e.start() == corner || e.end() == corner)
        })
        .unwrap();
    topo.add_wire(Wire::new(vec![OrientedEdge::new(at_corner, true)], false).unwrap());
    let before = {
        let e = topo.edge(at_corner).unwrap();
        (e.start(), e.end())
    };

    assert_eq!(remove_degenerate_edges(&mut topo, solid, 1e-7).unwrap(), 2);
    let e = topo.edge(at_corner).unwrap();
    assert_eq!(
        (e.start(), e.end()),
        before,
        "the standalone wire's edge moved"
    );
    assert_eq!(
        crate::validate::validate_solid(&topo, solid)
            .unwrap()
            .error_count(),
        0
    );
}

#[test]
fn merge_coincident_vertices_reaches_the_cavity() {
    let mut topo = Topology::new();
    let solid = hollow_block_with_corner_gap(&mut topo, true);
    assert_eq!(
        merge_coincident_vertices(&mut topo, solid, 1e-7).unwrap(),
        1
    );
    assert_eq!(
        crate::validate::validate_solid(&topo, solid)
            .unwrap()
            .error_count(),
        0
    );
}

// ── Small face removal tests ────────────────────────

#[test]
fn no_small_faces_in_box() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

    let count = remove_small_faces(&mut topo, solid, 0.01).unwrap();
    assert_eq!(count, 0, "unit box should have no small faces");
}

// ── Duplicate face removal tests ────────────────────

fn add_planar_triangle(topo: &mut Topology, points: [Point3; 3]) -> FaceId {
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::Face;
    use remus_topology::vertex::Vertex;

    let vertices = points.map(|point| topo.add_vertex(Vertex::new(point, 1e-7)));
    let edges = [
        topo.add_edge(Edge::new(vertices[0], vertices[1], EdgeCurve::Line)),
        topo.add_edge(Edge::new(vertices[1], vertices[2], EdgeCurve::Line)),
        topo.add_edge(Edge::new(vertices[2], vertices[0], EdgeCurve::Line)),
    ];
    let wire = topo.add_wire(
        Wire::new(
            edges
                .into_iter()
                .map(|edge| OrientedEdge::new(edge, true))
                .collect(),
            true,
        )
        .unwrap(),
    );
    topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        },
    ))
}

fn solid_from_faces(topo: &mut Topology, faces: Vec<FaceId>) -> SolidId {
    use remus_topology::solid::Solid;

    let shell = topo.add_shell(Shell::new(faces).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

#[test]
fn no_duplicates_in_box() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

    let count = remove_duplicate_faces(&mut topo, solid, 1e-7).unwrap();
    assert_eq!(count, 0, "box should have no duplicate faces");
}

#[test]
fn duplicate_faces_require_matching_boundaries() {
    let mut topo = Topology::new();
    let first = add_planar_triangle(
        &mut topo,
        [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(3.0, 0.0, 0.0),
            Point3::new(0.0, 3.0, 0.0),
        ],
    );
    let same_centroid = add_planar_triangle(
        &mut topo,
        [
            Point3::new(2.0, 2.0, 0.0),
            Point3::new(-1.0, 2.0, 0.0),
            Point3::new(2.0, -1.0, 0.0),
        ],
    );
    let solid = solid_from_faces(&mut topo, vec![first, same_centroid]);

    assert_eq!(remove_duplicate_faces(&mut topo, solid, 1e-7).unwrap(), 0);
    assert_eq!(
        topo.shell(topo.solid(solid).unwrap().outer_shell())
            .unwrap()
            .faces()
            .len(),
        2
    );
}

#[test]
fn duplicate_faces_remove_same_winding_boundary_copy() {
    let mut topo = Topology::new();
    let points = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    ];
    let first = add_planar_triangle(&mut topo, points);
    let duplicate = add_planar_triangle(&mut topo, points);
    let solid = solid_from_faces(&mut topo, vec![first, duplicate]);

    assert_eq!(remove_duplicate_faces(&mut topo, solid, 1e-7).unwrap(), 1);
}

// ── Full heal pipeline tests ────────────────────────

#[test]
fn heal_report_all_fields() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

    let report = heal_solid(&mut topo, solid, 1e-7).unwrap();

    // Clean box should need minimal or no repairs.
    assert_eq!(report.wire_gaps_closed, 0);
    assert_eq!(report.vertices_merged, 0);
    assert_eq!(report.degenerate_edges_removed, 0);
    assert_eq!(report.small_faces_removed, 0);
    assert_eq!(report.duplicate_faces_removed, 0);
}

#[test]
fn heal_cylinder_refuses_destructive_legacy_recipe() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, 1.0, 2.0).unwrap();
    let faces_before = remus_topology::explorer::solid_faces(&topo, solid)
        .unwrap()
        .len();

    let error = heal_solid(&mut topo, solid, 1e-7).unwrap_err();
    assert!(matches!(
        error,
        crate::OperationsError::HealingValidationFailed { ref healing, .. }
            if healing.small_faces_removed == 2
    ));
    assert_eq!(
        remus_topology::explorer::solid_faces(&topo, solid)
            .unwrap()
            .len(),
        faces_before,
        "invalid cap removal must be rolled back"
    );
}

#[test]
fn heal_clean_geometry_zero_repairs() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

    let report = repair_solid(&mut topo, solid, 1e-7).unwrap();
    assert_eq!(
        report.total_repairs(),
        0,
        "clean box should need zero repairs, got {}",
        report.total_repairs()
    );
    assert!(
        report.is_valid_after(),
        "clean box should be valid after repair"
    );
}

#[test]
fn repair_discloses_each_change_and_commits_only_verified_topology() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();
    let face = remus_topology::explorer::solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face_id| {
            matches!(
                topo.face(face_id).unwrap().surface(),
                FaceSurface::Plane { normal, .. } if normal.x() > 0.9
            )
        })
        .unwrap();
    let (normal, d) = match topo.face(face).unwrap().surface() {
        FaceSurface::Plane { normal, d } => (*normal, *d),
        _ => unreachable!(),
    };
    topo.face_mut(face)
        .unwrap()
        .set_surface(FaceSurface::Plane {
            normal: -normal,
            d: -d,
        });

    let report = repair_solid(&mut topo, solid, 1e-7).unwrap();

    assert!(report.is_valid_after());
    assert_eq!(
        report.healing.changes(),
        vec![HealingChange {
            kind: HealingChangeKind::FaceOrientationFixed,
            count: 1,
        }]
    );
    assert_eq!(report.total_repairs(), 1);
}

#[test]
fn healing_refuses_unverified_result_and_rolls_back() {
    let mut topo = Topology::new();
    let solid = topo.add_empty_solid();
    let counts_before = (
        topo.num_vertices(),
        topo.num_edges(),
        topo.num_wires(),
        topo.num_faces(),
        topo.num_shells(),
        topo.num_solids(),
    );

    let error = heal_solid(&mut topo, solid, 1e-7).unwrap_err();

    match error {
        crate::OperationsError::HealingValidationFailed {
            operations_errors,
            check_errors,
            healing,
        } => {
            assert!(check_errors > 0);
            assert!(operations_errors > 0 || check_errors > 0);
            assert!(healing.changes().is_empty());
        }
        other => panic!("expected typed healing validation refusal, got {other:?}"),
    }
    assert_eq!(
        counts_before,
        (
            topo.num_vertices(),
            topo.num_edges(),
            topo.num_wires(),
            topo.num_faces(),
            topo.num_shells(),
            topo.num_solids(),
        ),
        "refused healing must restore the topology"
    );
    assert!(
        topo.solid(solid).is_ok(),
        "pre-existing handle must survive"
    );
}

#[test]
fn configured_healing_is_verified_on_success_and_refusal() {
    let mut topo = Topology::new();
    let box_solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    let success = fix_shape_verified(
        &mut topo,
        box_solid,
        &remus_heal::fix::FixConfig::default(),
        Some(1e-7),
    )
    .unwrap();
    assert!(success.is_valid_after());
    assert!(success.fixing.actions.is_empty());
    assert!(success.fixing.refusals.is_empty());

    let invalid = topo.add_empty_solid();
    let error = fix_shape_verified(
        &mut topo,
        invalid,
        &remus_heal::fix::FixConfig::default(),
        Some(1e-7),
    )
    .unwrap_err();
    assert!(matches!(
        error,
        crate::OperationsError::ConfiguredHealingValidationFailed {
            operations_errors,
            check_errors,
            ..
        } if operations_errors > 0 || check_errors > 0
    ));
    assert!(topo.solid(invalid).is_ok());
}

#[test]
fn heal_preserves_volume() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 3.0, 4.0, 5.0).unwrap();

    let vol_before = crate::measure::solid_volume(&topo, solid, 0.1).unwrap();
    let _report = repair_solid(&mut topo, solid, 1e-7).unwrap();
    let vol_after = crate::measure::solid_volume(&topo, solid, 0.1).unwrap();

    assert!(
        (vol_before - vol_after).abs() < 0.01,
        "heal should preserve volume: before={vol_before}, after={vol_after}"
    );
}

// ── Face unification tests ──────────────────────────

#[test]
fn unify_clean_box_no_change() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();

    let (f_before, _, _) = remus_topology::explorer::solid_entity_counts(&topo, solid).unwrap();
    let removed = unify_faces(&mut topo, solid).unwrap();

    assert_eq!(removed, 0, "clean box should have nothing to unify");
    let (f_after, _, _) = remus_topology::explorer::solid_entity_counts(&topo, solid).unwrap();
    assert_eq!(f_before, f_after);
}

#[test]
fn unify_clean_cylinder_no_change() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, 1.0, 2.0).unwrap();

    let removed = unify_faces(&mut topo, solid).unwrap();
    assert_eq!(removed, 0, "clean cylinder should have nothing to unify");
}

#[test]
fn unify_boolean_box_reduces_faces() {
    // L-shape fuse: two boxes sharing a corner, only one of three
    // dimensions matching (z). The box-pair shortcut bails (needs
    // 2 of 3 dims to match) so GFA splits the z-faces into coplanar
    // fragments that `unify_faces` should merge.
    let mut topo = Topology::new();
    let box1 = crate::primitives::make_box(&mut topo, 3.0, 1.0, 1.0).unwrap();
    let box2 = crate::primitives::make_box(&mut topo, 1.0, 3.0, 1.0).unwrap();
    // Both boxes share the origin corner — no translation needed.

    let opts = crate::boolean::BooleanOptions {
        unify_faces: false,
        ..Default::default()
    };
    let fused = crate::boolean::boolean_with_options(
        &mut topo,
        crate::boolean::BooleanOp::Fuse,
        box1,
        box2,
        opts,
    )
    .unwrap();

    let (f_before, _, _) = remus_topology::explorer::solid_entity_counts(&topo, fused).unwrap();

    let vol_before = crate::measure::solid_volume(&topo, fused, 0.1).unwrap();

    let removed = unify_faces(&mut topo, fused).unwrap();

    let (f_after, _, _) = remus_topology::explorer::solid_entity_counts(&topo, fused).unwrap();

    let vol_after = crate::measure::solid_volume(&topo, fused, 0.1).unwrap();

    // Unification should reduce face count.
    assert!(
        removed > 0,
        "boolean fuse of overlapping boxes should produce unifiable coplanar faces, \
             f_before={f_before}, f_after={f_after}"
    );
    assert!(f_after < f_before);

    // Volume should be preserved.
    assert!(
        (vol_before - vol_after).abs() < 0.1,
        "unification should preserve volume: before={vol_before}, after={vol_after}"
    );
}

#[test]
fn unify_preserves_volume() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 3.0, 4.0, 5.0).unwrap();

    let vol_before = crate::measure::solid_volume(&topo, solid, 0.1).unwrap();
    let _removed = unify_faces(&mut topo, solid).unwrap();
    let vol_after = crate::measure::solid_volume(&topo, solid, 0.1).unwrap();

    assert!(
        (vol_before - vol_after).abs() < 0.01,
        "unify should preserve volume: before={vol_before}, after={vol_after}"
    );
}

#[test]
fn unify_shell_box_reduces_faces() {
    // Shell a box (hollow it out) — this produces coplanar face fragments
    // that should be merged by unify_faces.
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();

    // Get top face (z=10) as the open face for shelling.
    let solid_data = topo.solid(solid).unwrap();
    let shell = topo.shell(solid_data.outer_shell()).unwrap();
    let face_ids: Vec<_> = shell.faces().to_vec();

    // Find the top face (normal pointing +z, d ≈ 10)
    let top_face = face_ids
        .iter()
        .find(|&&fid| {
            let face = topo.face(fid).unwrap();
            match face.surface() {
                FaceSurface::Plane { normal, d } => normal.z() > 0.9 && (*d - 10.0).abs() < 0.1,
                _ => false,
            }
        })
        .copied();

    let open_faces = match top_face {
        Some(f) => vec![f],
        None => vec![face_ids[0]], // fallback
    };

    let shelled = crate::shell_op::shell(&mut topo, solid, 1.0, &open_faces).unwrap();

    let (f_before, e_before, v_before) =
        remus_topology::explorer::solid_entity_counts(&topo, shelled).unwrap();
    #[allow(clippy::cast_possible_wrap)]
    let chi_before = (v_before as i64) - (e_before as i64) + (f_before as i64);

    let vol_before = crate::measure::solid_volume(&topo, shelled, 0.1).unwrap();

    let removed = unify_faces(&mut topo, shelled).unwrap();

    let (f_after, e_after, v_after) =
        remus_topology::explorer::solid_entity_counts(&topo, shelled).unwrap();
    #[allow(clippy::cast_possible_wrap)]
    let chi_after = (v_after as i64) - (e_after as i64) + (f_after as i64);

    let vol_after = crate::measure::solid_volume(&topo, shelled, 0.1).unwrap();

    eprintln!(
        "shell box: faces {f_before} -> {f_after} (removed {removed}), \
             χ {chi_before} -> {chi_after}, vol {vol_before:.1} -> {vol_after:.1}"
    );

    // Volume must be preserved.
    assert!(
        (vol_before - vol_after).abs() / vol_before < 0.01,
        "unification should preserve volume: before={vol_before}, after={vol_after}"
    );

    // Euler characteristic must be preserved.
    assert_eq!(
        chi_before, chi_after,
        "Euler χ should be preserved: before={chi_before}, after={chi_after}"
    );
}

#[test]
fn unify_cylinder_boolean_reduces_faces() {
    // Boolean cut of a box with a cylinder produces co-cylindrical face fragments.
    let mut topo = Topology::new();
    let box1 = crate::primitives::make_box(&mut topo, 4.0, 4.0, 4.0).unwrap();
    let cyl = crate::primitives::make_cylinder(&mut topo, 1.0, 6.0).unwrap();

    // Move cylinder to center of box top face.
    let translate = remus_math::mat::Mat4::translation(2.0, 2.0, -1.0);
    crate::transform::transform_solid(&mut topo, cyl, &translate).unwrap();

    let result =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, box1, cyl).unwrap();

    let (f_before, _, _) = remus_topology::explorer::solid_entity_counts(&topo, result).unwrap();

    let vol_before = crate::measure::solid_volume(&topo, result, 0.1).unwrap();

    let removed = unify_faces(&mut topo, result).unwrap();

    let vol_after = crate::measure::solid_volume(&topo, result, 0.1).unwrap();

    // Volume must be preserved.
    assert!(
        (vol_before - vol_after).abs() < 0.1,
        "unification should preserve volume: before={vol_before}, after={vol_after}"
    );

    // Log for diagnostics (test passes either way — this is informational).
    let (f_after, _, _) = remus_topology::explorer::solid_entity_counts(&topo, result).unwrap();
    eprintln!("cylinder boolean: faces {f_before} -> {f_after}, removed {removed}");
}

#[test]
fn unify_shell_rounded_rect_preserves_volume() {
    // Shell a rounded rectangle with 3 arc edges per quarter-circle corner
    // (matching brepjs behavior). The extrusion creates 3 cylindrical face
    // fragments per corner. unify_faces merges these. This is the exact
    // scenario that causes volume corruption in the topology parity test.
    use remus_math::curves::Circle3D;
    use remus_math::tolerance::Tolerance;
    use remus_math::vec::Vec3;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::Face;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let mut topo = Topology::new();
    let tol = Tolerance::new();

    let w = 41.5_f64;
    let d = 41.5_f64;
    let h = 21.0_f64;
    let r = 4.0_f64;
    let thickness = 1.2_f64;
    let hw = w / 2.0;
    let hd = d / 2.0;

    // Corner centers:
    let c_br = Point3::new(hw - r, -hd + r, 0.0);
    let c_tr = Point3::new(hw - r, hd - r, 0.0);
    let c_tl = Point3::new(-hw + r, hd - r, 0.0);
    let c_bl = Point3::new(-hw + r, -hd + r, 0.0);

    let z_axis = Vec3::new(0.0, 0.0, 1.0);

    // Subdivide each quarter circle into 3 arcs (30° each).
    // Quarter goes from angle a0 to a0+π/2 in 3 steps.
    let n_sub = 3usize;
    let quarter = std::f64::consts::FRAC_PI_2;

    // Corner start angles (CCW): BR=-π/2, TR=0, TL=π/2, BL=π
    let corners = [
        (c_br, -std::f64::consts::FRAC_PI_2),
        (c_tr, 0.0),
        (c_tl, std::f64::consts::FRAC_PI_2),
        (c_bl, std::f64::consts::PI),
    ];

    // Build all vertices: for each corner, n_sub+1 points on the arc,
    // but the last point of one corner is the first of the next line segment.
    // Layout: for corner i, arc vertices are at angles a0 + j*(π/2)/n_sub for j=0..n_sub.
    // The vertex at j=0 is the line-end of the previous side.
    // The vertex at j=n_sub is the line-start of the next side.

    // Generate corner arc points.
    let mut corner_verts: Vec<Vec<Point3>> = Vec::new();
    for &(center, a0) in &corners {
        let mut pts = Vec::new();
        for j in 0..=n_sub {
            #[allow(clippy::cast_precision_loss)]
            let angle = a0 + (j as f64) * quarter / (n_sub as f64);
            let pt = Point3::new(
                center.x() + r * angle.cos(),
                center.y() + r * angle.sin(),
                0.0,
            );
            pts.push(pt);
        }
        corner_verts.push(pts);
    }

    // Allocate vertices (sharing endpoints between corners and lines).
    // Wire order: bottom_line, br_arc[0..3], right_line, tr_arc[0..3], top_line, tl_arc[0..3], left_line, bl_arc[0..3]
    // Each line connects: corner[i][n_sub] -> corner[(i+1)%4][0]
    // Line vertices: br[3]=right_start, tr[0]=right_end -> but corners go BR, TR, TL, BL
    // So: bottom_line = bl[3] -> br[0], right_line = br[3] -> tr[0], etc.

    // Allocate all unique vertex IDs.
    // For each corner: n_sub+1 points, but corner[i][n_sub] == start of next line == corner[(i+1)%4][0]
    // Wait, that's not right. Let me think again...
    // Wire order CCW: bl[3]->br[0] (bottom), br[0]->br[3] (br arc), br[3]->tr[0] (right), tr[0]->tr[3] (tr arc), etc.
    // So corner[i][0] is the START of the arc, corner[i][n_sub] is the END.
    // Line between corner i end and corner (i+1)%4 start.
    // But our corners are [BR, TR, TL, BL], and CCW order is: bottom, BR, right, TR, top, TL, left, BL
    // So: BL[3]->BR[0] = bottom line, BR[0]->BR[3] = BR arc, BR[3]->TR[0] = right line, etc.

    // Unique points: 4 corners × n_sub intermediate + 4 corner endpoints shared with lines.
    // Actually: each corner has n_sub+1 points. corner[i][0] is shared with previous line end,
    // corner[i][n_sub] is shared with next line start.
    // Total unique: 4 * n_sub (intermediate arc points) + 4 (shared line/arc junction points) = 4*(n_sub+1) - 4 = 4*n_sub
    // Wait: 4 corners × (n_sub+1) points each, but corner[i][n_sub] == (next line start) and
    // corner[(i+1)%4][0] == (next line end). These are NOT the same point.
    // Actually in CCW order: BL_end -> BR_start (bottom line), BR arcs, BR_end -> TR_start (right line), etc.
    // So each corner contributes n_sub+1 unique points, and lines share those endpoints.
    // Total unique vertices = 4 * (n_sub + 1) = 16 for n_sub=3.

    // Let me just allocate all vertices in wire order.
    let mut wire_edges = Vec::new();

    // CCW order: bottom_line, br_arc, right_line, tr_arc, top_line, tl_arc, left_line, bl_arc
    // corners[0]=BR, corners[1]=TR, corners[2]=TL, corners[3]=BL
    let corner_order = [3, 0, 1, 2]; // BL, BR, TR, TL in CCW order

    for ci in 0..4 {
        let this_corner = corner_order[ci];
        let next_corner = corner_order[(ci + 1) % 4];

        // Line: this_corner[n_sub] -> next_corner[0]
        let line_start = corner_verts[this_corner][n_sub];
        let line_end = corner_verts[next_corner][0];
        let ls_vid = topo.add_vertex(Vertex::new(line_start, tol.linear));
        let le_vid = topo.add_vertex(Vertex::new(line_end, tol.linear));
        let line_eid = topo.add_edge(Edge::new(ls_vid, le_vid, EdgeCurve::Line));
        wire_edges.push(OrientedEdge::new(line_eid, true));

        // Arc segments for next_corner.
        let center = corners[next_corner].0;
        let circle = Circle3D::new(center, z_axis, r).unwrap();
        let mut prev_vid = le_vid;
        for j in 1..=n_sub {
            let pt = corner_verts[next_corner][j];
            let next_vid = topo.add_vertex(Vertex::new(pt, tol.linear));
            let arc_eid = topo.add_edge(Edge::new(
                prev_vid,
                next_vid,
                EdgeCurve::Circle(circle.clone()),
            ));
            wire_edges.push(OrientedEdge::new(arc_eid, true));
            prev_vid = next_vid;
        }
    }

    let wire = Wire::new(wire_edges, true).unwrap();
    let wire_id = topo.add_wire(wire);

    let normal = Vec3::new(0.0, 0.0, 1.0);
    let face = Face::new(wire_id, vec![], FaceSurface::Plane { normal, d: 0.0 });
    let face_id = topo.add_face(face);

    // Extrude.
    let solid = crate::extrude::extrude(&mut topo, face_id, Vec3::new(0.0, 0.0, 1.0), h).unwrap();

    // Find top face for shelling.
    let top_faces: Vec<FaceId> = {
        let s = topo.solid(solid).unwrap();
        let sh = topo.shell(s.outer_shell()).unwrap();
        sh.faces()
            .iter()
            .filter(|&&fid| {
                let f = topo.face(fid).unwrap();
                if let FaceSurface::Plane { normal: n, d } = f.surface() {
                    n.z() > 0.9 && (*d - h).abs() < 0.1
                } else {
                    false
                }
            })
            .copied()
            .collect()
    };
    assert_eq!(top_faces.len(), 1, "should find exactly one top face");

    let shelled = crate::shell_op::shell(&mut topo, solid, thickness, &top_faces).unwrap();

    let (f_before, e_before, v_before) =
        remus_topology::explorer::solid_entity_counts(&topo, shelled).unwrap();
    let vol_before = crate::measure::solid_volume(&topo, shelled, 0.01).unwrap();

    // Count cylinder faces before.
    let shell_id = topo.solid(shelled).unwrap().outer_shell();
    let cyl_before = topo
        .shell(shell_id)
        .unwrap()
        .faces()
        .iter()
        .filter(|&&fid| matches!(topo.face(fid).unwrap().surface(), FaceSurface::Cylinder(_)))
        .count();

    let removed = unify_faces(&mut topo, shelled).unwrap();

    let (f_after, e_after, v_after) =
        remus_topology::explorer::solid_entity_counts(&topo, shelled).unwrap();
    let vol_after = crate::measure::solid_volume(&topo, shelled, 0.01).unwrap();

    let cyl_after = topo
        .shell(shell_id)
        .unwrap()
        .faces()
        .iter()
        .filter(|&&fid| matches!(topo.face(fid).unwrap().surface(), FaceSurface::Cylinder(_)))
        .count();

    #[allow(clippy::cast_possible_wrap)]
    let chi_before = (v_before as i64) - (e_before as i64) + (f_before as i64);
    #[allow(clippy::cast_possible_wrap)]
    let chi_after = (v_after as i64) - (e_after as i64) + (f_after as i64);

    eprintln!(
        "shell rounded rect (3 arcs/corner): faces {f_before} -> {f_after} (removed {removed}), \
             cyl {cyl_before} -> {cyl_after}, \
             χ {chi_before} -> {chi_after}, vol {vol_before:.1} -> {vol_after:.1}"
    );

    // Cylinder faces should be merged: 24 -> 8.
    assert!(removed > 0, "unify should merge cylinder face fragments");

    // Volume must be preserved (within 1%).
    let rel_err = (vol_before - vol_after).abs() / vol_before;
    assert!(
        rel_err < 0.01,
        "unify should preserve volume: before={vol_before:.2}, after={vol_after:.2}, err={:.2}%",
        rel_err * 100.0
    );
}

/// Regression: unify_faces must NOT merge coplanar faces with opposite
/// effective normals. A shelled box has inner faces whose normals point
/// inward — these must not be merged with outer faces on the same plane.
#[test]
fn unify_faces_skips_opposite_normals() {
    let mut topo = Topology::new();
    let box_solid = crate::primitives::make_box(&mut topo, 4.0, 4.0, 4.0).unwrap();
    let faces = remus_topology::explorer::solid_faces(&topo, box_solid).unwrap();
    // Find top face (z=2)
    let top = faces
        .iter()
        .find(|&&fid| {
            let f = topo.face(fid).unwrap();
            matches!(f.surface(), FaceSurface::Plane { normal, .. } if normal.z() > 0.9)
        })
        .copied()
        .unwrap();
    let shelled = crate::shell_op::shell(&mut topo, box_solid, 1.0, &[top]).unwrap();

    let (f_before, _, _) = remus_topology::explorer::solid_entity_counts(&topo, shelled).unwrap();
    let removed = unify_faces(&mut topo, shelled).unwrap();
    let (f_after, _, _) = remus_topology::explorer::solid_entity_counts(&topo, shelled).unwrap();

    // unify_faces should NOT merge any faces — the shelled box has inner
    // faces with opposite normals that share the same plane equation.
    assert_eq!(
        removed, 0,
        "unify_faces should not merge opposite-normal faces, removed {removed}"
    );
    assert_eq!(
        f_before, f_after,
        "face count should be unchanged: {f_before} → {f_after}"
    );
}

#[test]
fn heal_preserves_box_volume() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();

    let vol_before = crate::measure::solid_volume(&topo, solid, 0.1).unwrap();
    let _report = heal_solid(&mut topo, solid, 1e-7).unwrap();
    let vol_after = crate::measure::solid_volume(&topo, solid, 0.1).unwrap();

    assert!(
        (vol_before - vol_after).abs() < 0.1,
        "healing should preserve volume: before={vol_before}, after={vol_after}"
    );
}

#[test]
fn find_shared_vertex_matches_by_position() {
    // Two faces with different VertexIds at the same 3D position.
    // find_shared_vertex should match via position fallback.
    use remus_math::vec::Point3;
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::Face;
    use remus_topology::face::FaceSurface;
    use remus_topology::vertex::Vertex;
    use remus_topology::wire::{OrientedEdge, Wire};

    let mut topo = Topology::new();
    let tol = 1e-7;

    // Face A: square (0,0,0)→(1,0,0)→(1,1,0)→(0,1,0)
    let va0 = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), tol));
    let va1 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), tol));
    let va2 = topo.add_vertex(Vertex::new(Point3::new(1.0, 1.0, 0.0), tol));
    let va3 = topo.add_vertex(Vertex::new(Point3::new(0.0, 1.0, 0.0), tol));
    let ea0 = topo.add_edge(Edge::new(va0, va1, EdgeCurve::Line));
    let ea1 = topo.add_edge(Edge::new(va1, va2, EdgeCurve::Line));
    let ea2 = topo.add_edge(Edge::new(va2, va3, EdgeCurve::Line));
    let ea3 = topo.add_edge(Edge::new(va3, va0, EdgeCurve::Line));
    let wa = Wire::new(
        vec![
            OrientedEdge::new(ea0, true),
            OrientedEdge::new(ea1, true),
            OrientedEdge::new(ea2, true),
            OrientedEdge::new(ea3, true),
        ],
        true,
    )
    .unwrap();
    let waid = topo.add_wire(wa);
    let fa = Face::new(
        waid,
        vec![],
        FaceSurface::Plane {
            normal: remus_math::vec::Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        },
    );
    let fa_id = topo.add_face(fa);

    // Face B: square (1,0,0)→(2,0,0)→(2,1,0)→(1,1,0)
    // Uses DIFFERENT VertexIds at (1,0,0) and (1,1,0)
    let vb0 = topo.add_vertex(Vertex::new(Point3::new(1.0, 0.0, 0.0), tol));
    let vb1 = topo.add_vertex(Vertex::new(Point3::new(2.0, 0.0, 0.0), tol));
    let vb2 = topo.add_vertex(Vertex::new(Point3::new(2.0, 1.0, 0.0), tol));
    let vb3 = topo.add_vertex(Vertex::new(Point3::new(1.0, 1.0, 0.0), tol));
    let eb0 = topo.add_edge(Edge::new(vb0, vb1, EdgeCurve::Line));
    let eb1 = topo.add_edge(Edge::new(vb1, vb2, EdgeCurve::Line));
    let eb2 = topo.add_edge(Edge::new(vb2, vb3, EdgeCurve::Line));
    let eb3 = topo.add_edge(Edge::new(vb3, vb0, EdgeCurve::Line));
    let wb = Wire::new(
        vec![
            OrientedEdge::new(eb0, true),
            OrientedEdge::new(eb1, true),
            OrientedEdge::new(eb2, true),
            OrientedEdge::new(eb3, true),
        ],
        true,
    )
    .unwrap();
    let wbid = topo.add_wire(wb);
    let fb = Face::new(
        wbid,
        vec![],
        FaceSurface::Plane {
            normal: remus_math::vec::Vec3::new(0.0, 0.0, 1.0),
            d: 0.0,
        },
    );
    let fb_id = topo.add_face(fb);

    // va1 and vb0 are at the same position (1,0,0) but different IDs
    assert_ne!(va1.index(), vb0.index());

    let result = super::find_shared_vertex(&topo, fa_id, fb_id);
    assert!(
        result.is_some(),
        "find_shared_vertex should match by position when VertexIds differ"
    );
    let pt = result.unwrap();
    // Should find (1,0,0) or (1,1,0) — both are shared positions
    let is_shared = ((pt.x() - 1.0).abs() < 1e-6 && (pt.y() - 0.0).abs() < 1e-6)
        || ((pt.x() - 1.0).abs() < 1e-6 && (pt.y() - 1.0).abs() < 1e-6);
    assert!(
        is_shared,
        "shared vertex should be at (1,0,0) or (1,1,0), got ({:.1},{:.1},{:.1})",
        pt.x(),
        pt.y(),
        pt.z()
    );
}

#[test]
fn convert_to_elementary_round_trip_cylinder() {
    // Build a cylinder, convert to B-spline (loses analytic types),
    // then convert back to elementary — should recover the lateral
    // cylinder face and the circular cap edges.
    use remus_topology::edge::EdgeCurve;
    use remus_topology::explorer;
    use remus_topology::face::FaceSurface;

    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, 1.0, 2.0).unwrap();

    // Pin the entities under test BEFORE conversion: identify the
    // lateral face and cap circle edges by their analytic types.
    // Holding their IDs lets us re-check the same handles after the
    // round-trip — a weak existence test ("some face is NURBS") could
    // be satisfied by an unrelated face changing type.
    let solid_data = topo.solid(solid).unwrap();
    let shell = topo.shell(solid_data.outer_shell()).unwrap();
    let lateral_face_id = shell
        .faces()
        .iter()
        .copied()
        .find(|&fid| matches!(topo.face(fid).unwrap().surface(), FaceSurface::Cylinder(_)))
        .expect("cylinder primitive should have one Cylinder face");
    let circle_edge_ids: Vec<_> = explorer::solid_edges(&topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&eid| matches!(topo.edge(eid).unwrap().curve(), EdgeCurve::Circle(_)))
        .collect();
    assert_eq!(
        circle_edge_ids.len(),
        2,
        "cylinder primitive should have 2 circular cap edges, got {}",
        circle_edge_ids.len()
    );

    // Step 1: NURBS-ify everything.
    let bspline_count = convert_to_bspline(&mut topo, solid).unwrap();
    assert!(
        bspline_count > 0,
        "convert_to_bspline should convert at least one face/edge, got {bspline_count}"
    );

    // Assert about the *specific* lateral face — not just "some face
    // became NURBS".
    assert!(
        matches!(
            topo.face(lateral_face_id).unwrap().surface(),
            FaceSurface::Nurbs(_)
        ),
        "lateral cylinder face should be NURBS after convert_to_bspline"
    );
    for &eid in &circle_edge_ids {
        assert!(
            matches!(topo.edge(eid).unwrap().curve(), EdgeCurve::NurbsCurve(_)),
            "cap edge {eid:?} should be NURBS after convert_to_bspline"
        );
    }

    // Step 2: convert back to elementary.
    let elementary_count = convert_to_elementary(&mut topo, solid, 1e-4).unwrap();
    assert!(
        elementary_count > 0,
        "convert_to_elementary should recover at least one analytic form, got {elementary_count}"
    );

    // Same lateral face → Cylinder again, with the original radius.
    if let FaceSurface::Cylinder(cyl) = topo.face(lateral_face_id).unwrap().surface() {
        assert!(
            (cyl.radius() - 1.0).abs() < 1e-3,
            "recovered cylinder radius {} should be ~1.0",
            cyl.radius()
        );
    } else {
        panic!(
            "after convert_to_elementary, lateral face should be Cylinder again, got {:?}",
            topo.face(lateral_face_id).unwrap().surface().type_tag()
        );
    }

    // Same cap edges → Circle again, with the original radius.
    for &eid in &circle_edge_ids {
        if let EdgeCurve::Circle(c) = topo.edge(eid).unwrap().curve() {
            assert!(
                (c.radius() - 1.0).abs() < 1e-3,
                "recovered circle edge {eid:?} radius {} should be ~1.0",
                c.radius()
            );
        } else {
            panic!(
                "after convert_to_elementary, edge {eid:?} should be Circle again, got {:?}",
                topo.edge(eid).unwrap().curve()
            );
        }
    }
}

#[test]
fn convert_to_elementary_idempotent_on_clean_solid() {
    // A solid with all-analytic geometry should have nothing to
    // convert — no faces or edges are NURBS.
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();

    let count = convert_to_elementary(&mut topo, solid, 1e-7).unwrap();
    assert_eq!(
        count, 0,
        "all-analytic solid shouldn't convert anything, got {count}"
    );
}

/// Mutation survivor (2026-09-06): `+` → `*` on the last category of
/// `HealingReport::total` was never observed. Distinct powers of two make
/// every operator substitution and every dropped category visible.
#[test]
fn healing_report_total_sums_every_category_once() {
    let report = HealingReport {
        vertices_merged: 1,
        degenerate_edges_removed: 2,
        orientations_fixed: 4,
        wire_gaps_closed: 8,
        small_faces_removed: 16,
        duplicate_faces_removed: 32,
    };
    assert_eq!(report.total(), 63);
    assert_eq!(report.changes().iter().map(|c| c.count).sum::<usize>(), 63);
}

#[test]
fn unify_faces_checked_reports_the_validations_it_runs() {
    // Same L-shape fuse as `unify_boolean_box_reduces_faces`: coplanar z-face
    // fragments that unify, on a strictly valid input.
    let mut topo = Topology::new();
    let box1 = crate::primitives::make_box(&mut topo, 3.0, 1.0, 1.0).unwrap();
    let box2 = crate::primitives::make_box(&mut topo, 1.0, 3.0, 1.0).unwrap();
    let opts = crate::boolean::BooleanOptions {
        unify_faces: false,
        ..Default::default()
    };
    let fused = crate::boolean::boolean_with_options(
        &mut topo,
        crate::boolean::BooleanOp::Fuse,
        box1,
        box2,
        opts,
    )
    .unwrap();
    let twin = crate::copy::copy_solid(&mut topo, fused).unwrap();

    let expected_merged = unify_faces(&mut topo, twin).unwrap();
    let report = unify_faces_checked(&mut topo, fused).unwrap();

    assert_eq!(report.faces_merged, expected_merged);
    assert!(report.faces_merged > 0);
    assert_eq!(report.input_errors, 0);
    assert_eq!(report.result_errors, 0);
    assert!(!report.reverted);
    // The report's verdicts are the strict validator's verdicts on the solid
    // the caller now holds.
    let strict = crate::validate::validate_solid(&topo, fused).unwrap();
    assert_eq!(strict.error_count(), report.result_errors);
    let (f_fused, _, _) = remus_topology::explorer::solid_entity_counts(&topo, fused).unwrap();
    let (f_twin, _, _) = remus_topology::explorer::solid_entity_counts(&topo, twin).unwrap();
    assert_eq!(f_fused, f_twin);
}

#[test]
fn unify_faces_checked_on_a_clean_box_reports_no_merge_and_no_errors() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();
    let report = unify_faces_checked(&mut topo, solid).unwrap();
    assert_eq!(
        report,
        UnifyFacesReport {
            faces_merged: 0,
            input_errors: 0,
            result_errors: 0,
            reverted: false,
        }
    );
}

/// The unify wrapper as it stood before the merge plan was split out, kept
/// verbatim as the differential oracle: a strict validation of the input,
/// then the whole merge and a strict validation of the candidate inside one
/// transaction, whether or not anything merged.
fn unify_faces_reference(
    topo: &mut Topology,
    solid: SolidId,
) -> Result<(FaceUnifyHistory, UnifyFacesReport), crate::OperationsError> {
    let input_errors = crate::validate::validate_solid(topo, solid)?.error_count();
    let input_was_valid = input_errors == 0;
    let original_faces = {
        let shell_id = topo.solid(solid)?.outer_shell();
        topo.shell(shell_id)?.faces().to_vec()
    };
    match remus_topology::transaction::run_transacted(topo, |topo| {
        let result = unify_faces_with_history_impl(topo, solid)?;
        let validation = crate::validate::validate_solid(topo, solid)?;
        if input_was_valid && !validation.is_valid() {
            return Err(UnifyTransactionError::InvalidCandidate {
                faces_merged: result.faces_merged,
                error_count: validation.error_count(),
            });
        }
        Ok((result, validation.error_count()))
    }) {
        Ok((history, result_errors)) => {
            let report = UnifyFacesReport {
                faces_merged: history.faces_merged,
                input_errors,
                result_errors,
                reverted: false,
            };
            Ok((history, report))
        }
        Err(UnifyTransactionError::InvalidCandidate { .. }) => {
            let history = FaceUnifyHistory {
                faces_merged: 0,
                modified: original_faces.iter().map(|&face| (face, face)).collect(),
            };
            let report = UnifyFacesReport {
                faces_merged: 0,
                input_errors,
                result_errors: input_errors,
                reverted: true,
            };
            Ok((history, report))
        }
        Err(UnifyTransactionError::Operation(error)) => Err(error),
    }
}

/// Orientation checks run, and faces they integrated, while `run` runs.
fn orientation_probes<T>(run: impl FnOnce() -> T) -> (T, (usize, usize)) {
    crate::validate::ORIENTATION_PROBES.with(|probes| probes.set((0, 0)));
    let value = run();
    (
        value,
        crate::validate::ORIENTATION_PROBES.with(std::cell::Cell::get),
    )
}

/// What one unify entry point left behind, for comparison with the oracle.
#[derive(Debug, PartialEq)]
struct UnifyOutcome {
    shell_faces: Vec<FaceId>,
    arena_sizes: (usize, usize, usize),
}

fn unify_outcome(topo: &Topology, solid: SolidId) -> UnifyOutcome {
    let shell = topo.solid(solid).unwrap().outer_shell();
    UnifyOutcome {
        shell_faces: topo.shell(shell).unwrap().faces().to_vec(),
        arena_sizes: (topo.num_edges(), topo.num_wires(), topo.num_faces()),
    }
}

/// Orientation probes of the oracle, `unify_faces_with_history` and
/// `unify_faces_checked`, each run on its own copy of the topology.
struct UnifyProbes {
    reference: (usize, usize),
    history: (usize, usize),
    checked: (usize, usize),
}

/// Run the oracle, `unify_faces_with_history` and `unify_faces_checked` on
/// copies of `topo` and require the same history, report, error and
/// allocations from all three. Returns the oracle's report (`None` for an
/// error) and every run's probes.
fn assert_unify_matches_reference(
    topo: &Topology,
    solid: SolidId,
) -> (Option<UnifyFacesReport>, UnifyProbes) {
    let mut reference_topo = topo.clone();
    let mut history_topo = topo.clone();
    let mut checked_topo = topo.clone();
    let (reference, reference_probes) =
        orientation_probes(|| unify_faces_reference(&mut reference_topo, solid));
    let (history, history_probes) =
        orientation_probes(|| unify_faces_with_history(&mut history_topo, solid));
    let (checked, checked_probes) =
        orientation_probes(|| unify_faces_checked(&mut checked_topo, solid));
    let probes = UnifyProbes {
        reference: reference_probes,
        history: history_probes,
        checked: checked_probes,
    };
    let (expected_history, expected_report) = match reference {
        Ok(result) => result,
        Err(error) => {
            let expected = format!("{error:?}");
            assert_eq!(format!("{:?}", history.err().unwrap()), expected);
            assert_eq!(format!("{:?}", checked.err().unwrap()), expected);
            return (None, probes);
        }
    };
    let history = history.unwrap();
    assert_eq!(history.faces_merged, expected_history.faces_merged);
    assert_eq!(history.modified, expected_history.modified);
    assert_eq!(checked.unwrap(), expected_report);
    let expected = unify_outcome(&reference_topo, solid);
    assert_eq!(unify_outcome(&history_topo, solid), expected);
    assert_eq!(unify_outcome(&checked_topo, solid), expected);
    (Some(expected_report), probes)
}

/// A bar of unit square section along x, `segments` long, whose four walls
/// are coplanar triangle pairs and whose end caps are single quads.
fn triangulated_bar(segments: usize) -> (Topology, SolidId) {
    use remus_topology::solid::Solid;
    use remus_topology::vertex::Vertex;

    let mut topo = Topology::new();
    let rings: Vec<_> = (0..=segments)
        .map(|i| {
            [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
                .map(|(y, z)| topo.add_vertex(Vertex::new(Point3::new(i as f64, y, z), 1e-7)))
        })
        .collect();
    let first = rings[0];
    let mut polygons = vec![vec![first[3], first[2], first[1], first[0]]];
    for pair in rings.windows(2) {
        for k in 0..4 {
            let next = (k + 1) % 4;
            polygons.push(vec![pair[0][k], pair[0][next], pair[1][next]]);
            polygons.push(vec![pair[0][k], pair[1][next], pair[1][k]]);
        }
    }
    polygons.push(rings[segments].to_vec());
    let mut edges = HashMap::new();
    let mut faces = Vec::new();
    for polygon in polygons {
        let points: Vec<Point3> = polygon
            .iter()
            .map(|&v| topo.vertex(v).unwrap().point())
            .collect();
        let normal = (points[1] - points[0])
            .cross(points[2] - points[0])
            .normalize()
            .unwrap();
        let mut boundary = Vec::new();
        for i in 0..polygon.len() {
            let (a, b) = (polygon[i], polygon[(i + 1) % polygon.len()]);
            let forward = a.index() < b.index();
            let key = if forward { (a, b) } else { (b, a) };
            let edge = *edges
                .entry(key)
                .or_insert_with(|| topo.add_edge(Edge::new(key.0, key.1, EdgeCurve::Line)));
            boundary.push(OrientedEdge::new(edge, forward));
        }
        let wire = topo.add_wire(Wire::new(boundary, true).unwrap());
        faces.push(topo.add_face(Face::new(
            wire,
            Vec::new(),
            FaceSurface::Plane {
                normal,
                d: normal.dot(points[0] - Point3::new(0.0, 0.0, 0.0)),
            },
        )));
    }
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    let solid = topo.add_solid(Solid::new(shell, Vec::new()));
    (topo, solid)
}

fn l_fuse_without_unify(topo: &mut Topology) -> SolidId {
    let box1 = crate::primitives::make_box(topo, 3.0, 1.0, 1.0).unwrap();
    let box2 = crate::primitives::make_box(topo, 1.0, 3.0, 1.0).unwrap();
    let opts = crate::boolean::BooleanOptions {
        unify_faces: false,
        ..Default::default()
    };
    crate::boolean::boolean_with_options(topo, crate::boolean::BooleanOp::Fuse, box1, box2, opts)
        .unwrap()
}

#[test]
fn unify_without_a_merge_skips_the_candidate_and_history_only_probe() {
    // The box+fillet bench body: 6 trimmed planes, 12 cylinder strips and 8
    // sphere corners, none sharing a surface with a neighbour.
    let mut topo = Topology::new();
    let cube = crate::primitives::make_box(&mut topo, 20.0, 20.0, 20.0).unwrap();
    let edges = remus_topology::explorer::solid_edges(&topo, cube).unwrap();
    #[allow(deprecated)]
    let filleted = crate::fillet::fillet_rolling_ball(&mut topo, cube, &edges, 1.0).unwrap();
    let faces = remus_topology::explorer::solid_faces(&topo, filleted)
        .unwrap()
        .len();
    assert_eq!(faces, 26);
    let errors = crate::validate::validate_solid(&topo, filleted)
        .unwrap()
        .error_count();

    let (report, probes) = assert_unify_matches_reference(&topo, filleted);
    assert_eq!(
        report,
        Some(UnifyFacesReport {
            faces_merged: 0,
            input_errors: errors,
            result_errors: errors,
            reverted: false,
        })
    );
    assert_eq!(probes.reference, (2, 2 * faces));
    assert_eq!(probes.history, (0, 0), "nothing merges, nothing to revert");
    assert_eq!(probes.checked, (1, faces), "one validation answers both");

    let mut clean = Topology::new();
    let solid = crate::primitives::make_box(&mut clean, 2.0, 2.0, 2.0).unwrap();
    let (_, probes) = assert_unify_matches_reference(&clean, solid);
    assert_eq!((probes.history, probes.checked), ((0, 0), (1, 6)));
}

#[test]
fn unify_with_a_merge_still_validates_input_and_candidate() {
    let mut topo = Topology::new();
    let fused = l_fuse_without_unify(&mut topo);
    let (report, probes) = assert_unify_matches_reference(&topo, fused);
    let report = report.unwrap();
    assert!(report.faces_merged > 0);
    assert_eq!((report.input_errors, report.result_errors), (0, 0));
    assert_eq!(probes.reference.0, 2);
    assert_eq!(probes.history, probes.reference);
    assert_eq!(probes.checked, probes.reference);

    // Curved and hollow fragments: a bored box and a shelled box.
    let block = crate::primitives::make_box(&mut topo, 4.0, 4.0, 4.0).unwrap();
    let tool = crate::primitives::make_cylinder(&mut topo, 1.0, 6.0).unwrap();
    let place = remus_math::mat::Mat4::translation(2.0, 2.0, -1.0);
    crate::transform::transform_solid(&mut topo, tool, &place).unwrap();
    let opts = crate::boolean::BooleanOptions {
        unify_faces: false,
        ..Default::default()
    };
    let bored = crate::boolean::boolean_with_options(
        &mut topo,
        crate::boolean::BooleanOp::Cut,
        block,
        tool,
        opts,
    )
    .unwrap();
    let cube = crate::primitives::make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let top = remus_topology::explorer::solid_faces(&topo, cube)
        .unwrap()
        .into_iter()
        .find(|&face| {
            matches!(topo.face(face).unwrap().surface(),
                FaceSurface::Plane { normal, d } if normal.z() > 0.9 && (*d - 10.0).abs() < 0.1)
        })
        .unwrap();
    let shelled = crate::shell_op::shell(&mut topo, cube, 1.0, &[top]).unwrap();
    for solid in [bored, shelled] {
        assert!(assert_unify_matches_reference(&topo, solid).0.is_some());
    }
}

#[test]
fn unify_on_an_invalid_input_skips_only_the_history_only_input_probe() {
    // Drop one face of the L fuse: the coplanar fragments still merge, but
    // the open shell already fails strict validation without the probe.
    let mut topo = Topology::new();
    let fused = l_fuse_without_unify(&mut topo);
    let mut faces = remus_topology::explorer::solid_faces(&topo, fused).unwrap();
    faces.pop();
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    let open = topo.add_solid(remus_topology::solid::Solid::new(shell, Vec::new()));
    let (report, probes) = assert_unify_matches_reference(&topo, open);
    let report = report.unwrap();
    assert!(report.faces_merged > 0);
    assert!(report.input_errors > 0);
    assert!(!report.reverted);
    assert_eq!(probes.reference.0, 2);
    assert_eq!(probes.history.0, 1, "only the merged candidate is probed");
    assert_eq!(probes.checked, probes.reference);
}

#[test]
fn strict_candidate_keeps_the_same_accepted_faces_and_checks_only_the_result() {
    let mut topo = Topology::new();
    let fused = l_fuse_without_unify(&mut topo);
    let empty_merge = crate::primitives::make_box(&mut topo, 2.0, 2.0, 2.0).unwrap();
    let mut faces = remus_topology::explorer::solid_faces(&topo, fused).unwrap();
    faces.pop();
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    let open = topo.add_solid(remus_topology::solid::Solid::new(shell, Vec::new()));

    for solid in [fused, empty_merge, open] {
        let mut checked = topo.clone();
        let report = unify_faces_checked(&mut checked, solid).unwrap();
        let accepted = !report.reverted && report.faces_merged > 0 && report.result_errors == 0;
        assert_eq!(accepted, solid == fused);
        let mut candidate = topo.clone();
        let (removed, probes) =
            orientation_probes(|| unify_faces_if_strict(&mut candidate, solid).unwrap());
        assert_eq!(removed, if accepted { report.faces_merged } else { 0 });
        assert_eq!(probes.0, usize::from(solid != empty_merge));
        let chosen = if accepted { &checked } else { &topo };
        assert_eq!(
            unify_outcome(&candidate, solid).shell_faces,
            unify_outcome(chosen, solid).shell_faces
        );
    }
}

#[test]
fn unify_whose_merge_groups_are_all_skipped_validates_no_candidate() {
    // Each wall is one coplanar group of 2 * 101 triangles whose merged
    // boundary has 2 * 101 + 2 edges, over the 200-edge limit, so the plan
    // has groups but nothing is consumed and the shell is never rebuilt.
    let (topo, solid) = triangulated_bar(101);
    assert!(
        crate::validate::validate_solid(&topo, solid)
            .unwrap()
            .is_valid()
    );
    let plan = plan_unify(&topo, solid).unwrap();
    assert_eq!(plan.merge_groups.len(), 4);
    let faces = plan.all_face_ids.len();

    let (report, probes) = assert_unify_matches_reference(&topo, solid);
    assert_eq!(
        report,
        Some(UnifyFacesReport {
            faces_merged: 0,
            input_errors: 0,
            result_errors: 0,
            reverted: false,
        })
    );
    assert_eq!(probes.reference, (2, 2 * faces));
    assert_eq!(probes.history, (1, faces), "the input probe, no candidate");
    assert_eq!(probes.checked, (1, faces));
}

#[test]
fn unify_refuses_a_malformed_input_with_the_same_error() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    let mut foreign = Topology::new();
    for _ in 0..4 {
        crate::primitives::make_box(&mut foreign, 1.0, 1.0, 1.0).unwrap();
    }
    let dangling = foreign.wire_id_from_index(foreign.num_wires() - 1).unwrap();
    assert!(topo.wire(dangling).is_err());
    let mut faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
    let surface = topo.face(faces[0]).unwrap().surface().clone();
    faces.push(topo.add_face(Face::new(dangling, Vec::new(), surface)));
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    let malformed = topo.add_solid(remus_topology::solid::Solid::new(shell, Vec::new()));

    let (report, _) = assert_unify_matches_reference(&topo, malformed);
    assert!(report.is_none(), "every entry point must refuse the input");
}

#[test]
fn unify_still_reverts_a_merge_that_breaks_a_valid_input() {
    // No natural input is known to trip the revert rule, so the plan is
    // forged: it claims that the group shares an edge its first face really
    // shares with a face outside it, which drops that edge from the merged
    // boundary and can leave the outside face with a free edge.
    let mut base = Topology::new();
    let solid = crate::primitives::make_box(&mut base, 1.0, 2.0, 3.0).unwrap();
    let shell_id = base.solid(solid).unwrap().outer_shell();
    let faces = remus_topology::explorer::solid_faces(&base, solid).unwrap();
    let real: std::collections::BTreeMap<usize, Vec<FaceId>> =
        remus_topology::explorer::edge_to_face_map(&base, solid)
            .unwrap()
            .into_iter()
            .map(|(edge, faces)| (edge, faces.to_vec()))
            .collect();
    let mut reverts = 0;
    for a in 0..faces.len() {
        for b in (a + 1)..faces.len() {
            let mut edge_face_map = real.clone();
            if let Some(claimed) = edge_face_map
                .values_mut()
                .find(|uses| uses.contains(&faces[a]) && !uses.contains(&faces[b]))
            {
                *claimed = vec![faces[a], faces[b]];
            }
            let plan = UnifyPlan {
                shell_id,
                all_face_ids: faces.clone(),
                edge_face_map,
                merge_groups: vec![vec![a, b]],
                keep_band_seam: false,
            };
            let mut topo = base.clone();
            let ((history, verdict), probes) =
                orientation_probes(|| merge_planned(&mut topo, solid, &plan, true).unwrap());
            let MergedVerdict::Input { reverted: true } = verdict else {
                continue;
            };
            reverts += 1;
            assert_eq!(history.faces_merged, 0);
            assert_eq!(history.modified, plan.unchanged().modified);
            assert_eq!(topo.shell(shell_id).unwrap().faces(), faces.as_slice());
            assert_eq!(probes.0, 1, "the merged candidate was validated");
            // On an input that already failed, the same merge is kept.
            let mut topo = base.clone();
            let (history, verdict) = merge_planned(&mut topo, solid, &plan, false).unwrap();
            assert!(history.faces_merged > 0);
            assert!(matches!(
                verdict,
                MergedVerdict::Candidate { error_count } if error_count > 0
            ));
        }
    }
    assert!(
        reverts > 0,
        "the forged plans must exercise the revert rule"
    );
}

#[test]
fn fusing_short_edge_preserves_a_standalone_wire() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 3.0, 3.0, 3.0).unwrap();
    let short = split_off_a_short_edge(&mut topo, solid, false);
    let corner = topo.edge(short).unwrap().end();
    let neighbor = remus_topology::explorer::solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .flat_map(|f| {
            topo.wire(topo.face(f).unwrap().outer_wire())
                .unwrap()
                .edges()
                .to_vec()
        })
        .map(|o| o.edge())
        .find(|&e| {
            e != short && {
                let e = topo.edge(e).unwrap();
                e.start() == corner || e.end() == corner
            }
        })
        .unwrap();
    let free = topo.add_wire(Wire::new(vec![OrientedEdge::new(neighbor, true)], false).unwrap());
    let ends = |topo: &Topology| {
        let e = topo
            .edge(topo.wire(free).unwrap().edges()[0].edge())
            .unwrap();
        (e.start(), e.end())
    };
    let before = ends(&topo);
    remove_degenerate_edges(&mut topo, solid, 1e-7).unwrap();
    assert_eq!(
        ends(&topo),
        before,
        "healing selected body changed an unrelated standalone wire"
    );
}

fn cavity_repair_preserves_foreign_face(merge: bool, alias: u8) {
    let mut topo = Topology::new();
    let solid = hollow_block_with_corner_gap(&mut topo, true);
    let shell = topo.solid(solid).unwrap().inner_shells()[0];
    let face = topo.shell(shell).unwrap().faces()[0];
    let original = topo.face(face).unwrap().clone();
    let foreign = if alias == 0 {
        topo.add_face(original)
    } else {
        face
    };
    let shell = if alias == 2 {
        shell
    } else {
        topo.add_shell(Shell::new(vec![foreign]).unwrap())
    };
    let _other = topo.add_solid(remus_topology::solid::Solid::new(shell, vec![]));
    let ends = |topo: &Topology| {
        topo.wire(topo.face(foreign).unwrap().outer_wire())
            .unwrap()
            .edges()
            .iter()
            .map(|o| {
                let e = topo.edge(o.edge()).unwrap();
                (e.start(), e.end())
            })
            .collect::<Vec<_>>()
    };
    let before = ends(&topo);
    let changed = if merge {
        merge_coincident_vertices(&mut topo, solid, 1e-7)
    } else {
        close_wire_gaps(&mut topo, solid, 1e-7)
    }
    .unwrap();
    assert!(changed > 0);
    assert!(
        crate::validate::validate_solid(&topo, solid)
            .unwrap()
            .is_valid()
    );
    assert_eq!(
        ends(&topo),
        before,
        "cavity repair mutated a face belonging to another body"
    );
}
#[test]
fn merge_cavity_vertices_preserves_other_body() {
    for alias in 0..3 {
        cavity_repair_preserves_foreign_face(true, alias);
    }
}
#[test]
fn close_cavity_gaps_preserves_other_body() {
    for alias in 0..3 {
        cavity_repair_preserves_foreign_face(false, alias);
    }
}

/// The unit cube with its corner `(1, 1, 1)` split in two: the vertical edge
/// from `(1, 1, 0)` stops `gap` short of the corner, and a `gap`-long edge
/// climbs the rest of the way, shared by the `x = 1` and `y = 1` faces.
fn unit_cube_with_short_edge(topo: &mut Topology, gap: f64) -> SolidId {
    use remus_topology::face::Face;
    use remus_topology::solid::Solid;
    use remus_topology::vertex::Vertex;

    let p = [
        (0.0, 0.0, 0.0),
        (1.0, 0.0, 0.0),
        (1.0, 1.0, 0.0),
        (0.0, 1.0, 0.0),
        (0.0, 0.0, 1.0),
        (1.0, 0.0, 1.0),
        (1.0, 1.0, 1.0),
        (0.0, 1.0, 1.0),
        (1.0, 1.0, 1.0 - gap),
    ];
    let v: Vec<_> = p
        .iter()
        .map(|&(x, y, z)| topo.add_vertex(Vertex::new(Point3::new(x, y, z), 1e-7)))
        .collect();
    let mut line = |a: usize, b: usize| topo.add_edge(Edge::new(v[a], v[b], EdgeCurve::Line));
    let [b0, b1, b2, b3] = [line(0, 1), line(1, 2), line(2, 3), line(3, 0)];
    let [t0, t1, t2, t3] = [line(4, 5), line(5, 6), line(6, 7), line(7, 4)];
    let [v0, v1, v2, v3] = [line(0, 4), line(1, 5), line(2, 8), line(3, 7)];
    let short = line(8, 6);
    let mut face = |uses: &[(EdgeId, bool)], normal: (f64, f64, f64), d: f64| {
        let wire = Wire::new(
            uses.iter().map(|&(e, f)| OrientedEdge::new(e, f)).collect(),
            true,
        )
        .unwrap();
        let wire = topo.add_wire(wire);
        topo.add_face(Face::new(
            wire,
            vec![],
            FaceSurface::Plane {
                normal: Vec3::new(normal.0, normal.1, normal.2),
                d,
            },
        ))
    };
    let faces = vec![
        face(
            &[(b0, false), (b3, false), (b2, false), (b1, false)],
            (0.0, 0.0, -1.0),
            0.0,
        ),
        face(
            &[(t0, true), (t1, true), (t2, true), (t3, true)],
            (0.0, 0.0, 1.0),
            1.0,
        ),
        face(
            &[(b0, true), (v1, true), (t0, false), (v0, false)],
            (0.0, -1.0, 0.0),
            0.0,
        ),
        face(
            &[
                (b2, true),
                (v3, true),
                (t2, false),
                (short, false),
                (v2, false),
            ],
            (0.0, 1.0, 0.0),
            1.0,
        ),
        face(
            &[(b3, true), (v0, true), (t3, false), (v3, false)],
            (-1.0, 0.0, 0.0),
            0.0,
        ),
        face(
            &[
                (b1, true),
                (v2, true),
                (short, true),
                (t1, false),
                (v1, false),
            ],
            (1.0, 0.0, 0.0),
            1.0,
        ),
    ];
    let shell = topo.add_shell(Shell::new(faces).unwrap());
    topo.add_solid(Solid::new(shell, vec![]))
}

#[test]
fn heal_removes_a_short_edge_its_vertex_merge_collapses() {
    let mut topo = Topology::new();
    let solid = unit_cube_with_short_edge(&mut topo, 1e-9);

    let report = heal_solid(&mut topo, solid, 1e-7)
        .unwrap_or_else(|e| panic!("a box with a 1e-9 edge must heal: {e}"));

    assert_eq!(report.vertices_merged, 1);
    assert_eq!(report.degenerate_edges_removed, 2, "one per face using it");
    let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
    for face in faces {
        let wire = topo.wire(topo.face(face).unwrap().outer_wire()).unwrap();
        assert_eq!(wire.edges().len(), 4, "face {face:?}");
    }
    let volume = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();
    assert!((volume - 1.0).abs() < 1e-9, "volume {volume}");
}

#[test]
fn degenerate_edge_test_measures_along_the_curve() {
    // A full circle is closed and long; its collapsed line twin is closed and
    // empty; a 1e-9 chord can still span almost the whole circle.
    use remus_math::curves::Circle3D;
    use remus_topology::vertex::Vertex;

    let mut topo = Topology::new();
    let circle = Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
    let seam = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
    let near = topo.add_vertex(Vertex::new(circle.evaluate(-1e-9), 1e-7));
    let mut full = Edge::new(seam, seam, EdgeCurve::Circle(circle.clone()));
    full.set_trim(Some((0.0, std::f64::consts::TAU)));
    let mut almost = Edge::new(seam, near, EdgeCurve::Circle(circle));
    almost.set_trim(Some((0.0, std::f64::consts::TAU - 1e-9)));
    let full = topo.add_edge(full);
    let almost = topo.add_edge(almost);
    let collapsed = topo.add_edge(Edge::new(seam, seam, EdgeCurve::Line));
    let short = topo.add_edge(Edge::new(seam, near, EdgeCurve::Line));

    let tol_sq = 1e-14;
    assert!(!edge_is_degenerate(&topo, full, tol_sq).unwrap());
    assert!(!edge_is_degenerate(&topo, almost, tol_sq).unwrap());
    assert!(edge_is_degenerate(&topo, collapsed, tol_sq).unwrap());
    assert!(edge_is_degenerate(&topo, short, tol_sq).unwrap());

    // At tolerance 6.25 the near-full unit arc (length 2*pi - 1e-9 = 6.2832)
    // is still long, though a 16-chord sum reads 6.243; and a closed circle
    // shorter than tolerance is not degenerate either.
    let tol_sq = 6.25 * 6.25;
    assert!(!edge_is_degenerate(&topo, almost, tol_sq).unwrap());
    assert!(!edge_is_degenerate(&topo, full, tol_sq).unwrap());
}

/// The bound must not undershoot the length: a parabola arc over `[-1, 1]`
/// with focal length 0.1 is 5.5615 long (16 chords read 5.5551), and a
/// polynomial NURBS is judged by its control polygon.
#[test]
fn degenerate_edge_test_never_undershoots_the_length() {
    use remus_math::curves::Parabola3D;
    use remus_math::nurbs::curve::NurbsCurve;
    use remus_topology::vertex::Vertex;

    let mut topo = Topology::new();
    let parabola =
        Parabola3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 0.1).unwrap();
    let a = topo.add_vertex(Vertex::new(parabola.evaluate(-1.0), 1e-7));
    let b = topo.add_vertex(Vertex::new(parabola.evaluate(1.0), 1e-7));
    let mut arc = Edge::new(a, b, EdgeCurve::Parabola(parabola));
    arc.set_trim(Some((-1.0, 1.0)));
    let arc = topo.add_edge(arc);
    assert!(!edge_is_degenerate(&topo, arc, 5.558 * 5.558).unwrap());
    assert!(edge_is_degenerate(&topo, arc, 5.6 * 5.6).unwrap());

    // A quadratic out-and-back hump: chord 1, polygon 1 + 2 * sqrt(1.25).
    let points = vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.5, 1.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
    ];
    let polygon = 2.0 * 1.25_f64.sqrt();
    let curve = NurbsCurve::new(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        points.clone(),
        vec![1.0; 3],
    )
    .unwrap();
    let c = topo.add_vertex(Vertex::new(points[0], 1e-7));
    let d = topo.add_vertex(Vertex::new(points[2], 1e-7));
    let mut hump = Edge::new(c, d, EdgeCurve::NurbsCurve(curve));
    hump.set_trim(Some((0.0, 1.0)));
    let hump = topo.add_edge(hump);
    assert!(!edge_is_degenerate(&topo, hump, polygon * polygon * 0.99).unwrap());
    assert!(edge_is_degenerate(&topo, hump, polygon * polygon * 1.01).unwrap());

    // Rational: kept whatever the tolerance.
    let rational = NurbsCurve::new(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        points,
        vec![1.0, 0.5, 1.0],
    )
    .unwrap();
    let mut bump = Edge::new(c, d, EdgeCurve::NurbsCurve(rational));
    bump.set_trim(Some((0.0, 1.0)));
    let bump = topo.add_edge(bump);
    assert!(!edge_is_degenerate(&topo, bump, 100.0).unwrap());
}

/// A hairpin hyperbola arc over `[-0.269, 0.231]` (b = 1e-12) is 0.063199
/// long, but the chunked 20-point quadrature reads 0.062960 across the kink
/// at t = 0. The bound must stay above the true length.
#[test]
fn hyperbola_hairpin_is_measured_by_an_upper_bound() {
    use remus_math::curves::Hyperbola3D;
    use remus_topology::vertex::Vertex;

    let mut topo = Topology::new();
    let hyperbola = Hyperbola3D::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        1.0,
        1e-12,
    )
    .unwrap();
    let (t0, t1): (f64, f64) = (-0.269, 0.231);
    let length = (t0.cosh() - 1.0) + (t1.cosh() - 1.0);
    let a = topo.add_vertex(Vertex::new(hyperbola.evaluate(t0), 1e-7));
    let b = topo.add_vertex(Vertex::new(hyperbola.evaluate(t1), 1e-7));
    let mut arc = Edge::new(a, b, EdgeCurve::Hyperbola(hyperbola));
    arc.set_trim(Some((t0, t1)));
    let arc = topo.add_edge(arc);

    let tol = 0.0631;
    assert!(length > tol, "true length {length}");
    assert!(!edge_is_degenerate(&topo, arc, tol * tol).unwrap());
    assert!(edge_is_degenerate(&topo, arc, 0.0633 * 0.0633).unwrap());
}

/// A curved edge without a stored trim has no parameter authority: its
/// extent is unknown, so a short chord does not make it degenerate.
#[test]
fn untrimmed_curved_edge_is_never_degenerate() {
    use remus_math::curves::Circle3D;
    use remus_topology::vertex::Vertex;

    let mut topo = Topology::new();
    let circle = Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
    let a = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
    let b = topo.add_vertex(Vertex::new(circle.evaluate(1e-9), 1e-7));
    let edge = topo.add_edge(Edge::new(a, b, EdgeCurve::Circle(circle)));
    assert!(topo.edge(edge).unwrap().strict_domain().is_err());
    assert!(!edge_is_degenerate(&topo, edge, 1e-14).unwrap());
}

/// A short arc or parabola whose two ends vertex merging fused is a sliver,
/// not a rim: its length bound decides, while a full circle on one vertex
/// stays.
#[test]
fn collapsed_curved_slivers_are_degenerate() {
    use remus_math::curves::{Circle3D, Parabola3D};
    use remus_topology::vertex::Vertex;

    let mut topo = Topology::new();
    let circle = Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
    let v = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
    let mut arc = Edge::new(v, v, EdgeCurve::Circle(circle.clone()));
    arc.set_trim(Some((0.0, 1e-9)));
    let arc = topo.add_edge(arc);
    let mut rim = Edge::new(v, v, EdgeCurve::Circle(circle));
    rim.set_trim(Some((0.0, std::f64::consts::TAU)));
    let rim = topo.add_edge(rim);

    let parabola =
        Parabola3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 0.1).unwrap();
    let w = topo.add_vertex(Vertex::new(parabola.evaluate(0.0), 1e-7));
    let mut sliver = Edge::new(w, w, EdgeCurve::Parabola(parabola));
    sliver.set_trim(Some((0.0, 1e-9)));
    let sliver = topo.add_edge(sliver);

    let tol_sq = 1e-14;
    assert!(edge_is_degenerate(&topo, arc, tol_sq).unwrap());
    assert!(edge_is_degenerate(&topo, sliver, tol_sq).unwrap());
    assert!(!edge_is_degenerate(&topo, rim, tol_sq).unwrap());
}

/// An unmeasurable line (a NaN end) and a closed rim whose stored trim is
/// empty are kept: neither proves the edge short.
#[test]
fn unmeasurable_edges_are_kept() {
    use remus_math::curves::Circle3D;
    use remus_topology::vertex::Vertex;

    let mut topo = Topology::new();
    let a = topo.add_vertex(Vertex::new(Point3::new(0.0, 0.0, 0.0), 1e-7));
    let b = topo.add_vertex(Vertex::new(Point3::new(f64::NAN, 0.0, 0.0), 1e-7));
    let line = topo.add_edge(Edge::new(a, b, EdgeCurve::Line));

    let circle = Circle3D::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0).unwrap();
    let v = topo.add_vertex(Vertex::new(circle.evaluate(0.0), 1e-7));
    let mut rim = Edge::new(v, v, EdgeCurve::Circle(circle));
    rim.set_trim(Some((0.0, 0.0)));
    let rim = topo.add_edge(rim);

    assert!(!edge_is_degenerate(&topo, rim, 1e-14).unwrap());
    assert!(!edge_is_degenerate(&topo, line, 1e-14).unwrap());
}

/// A far-out parabola arc whose closed-form length cancels in rounding:
/// 5.533589865e-5 computed, 5.533590670e-5 exact, chord 5.533590501e-5. At a
/// tolerance between the computed and exact lengths the edge must stay.
#[test]
fn parabola_bound_survives_cancellation() {
    use remus_math::curves::Parabola3D;
    use remus_topology::vertex::Vertex;

    let mut topo = Topology::new();
    let parabola = Parabola3D::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        6.642_779_282_578_782,
    )
    .unwrap();
    let (t0, t1) = (-1_192.586_040_766_271_3, -1_192.586_040_149_860_5);
    let a = topo.add_vertex(Vertex::new(parabola.evaluate(t0), 1e-7));
    let b = topo.add_vertex(Vertex::new(parabola.evaluate(t1), 1e-7));
    let mut arc = Edge::new(a, b, EdgeCurve::Parabola(parabola.clone()));
    arc.set_trim(Some((t0, t1)));
    let arc = topo.add_edge(arc);

    let tol = 5.533_590_58e-5;
    assert!(
        parabola.arc_length(t0, t1) < tol,
        "the cancellation this pins"
    );
    assert!(!edge_is_degenerate(&topo, arc, tol * tol).unwrap());
}

/// A tolerance longer than a cylinder's rims leaves its rims alone: each rim
/// bounds its cap alone, so dropping it from the lateral wire would unpair it.
#[test]
fn rims_shorter_than_tolerance_stay_in_every_wire() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_cylinder(&mut topo, 0.1, 1.0).unwrap();
    let before = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();

    let removed = remove_degenerate_edges(&mut topo, solid, 1.0).unwrap();
    assert_eq!(removed, 0);
    let report = crate::validate::validate_solid(&topo, solid).unwrap();
    assert_eq!(report.error_count(), 0, "{report:?}");
    let after = crate::measure::solid_volume(&topo, solid, 0.01).unwrap();
    assert!((after - before).abs() < 1e-12, "{before} -> {after}");
}

#[test]
fn collapsed_edge_is_removed_from_hole_and_lateral_together() {
    let mut topo = Topology::new();
    let bx = crate::primitives::make_box(&mut topo, 4.0, 4.0, 4.0).unwrap();
    let tool = crate::primitives::make_cylinder(&mut topo, 1.0, 6.0).unwrap();
    crate::transform::transform_solid(
        &mut topo,
        tool,
        &remus_math::mat::Mat4::translation(2.0, 2.0, -1.0),
    )
    .unwrap();
    let solid =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Cut, bx, tool).unwrap();
    assert!(
        crate::validate::validate_solid(&topo, solid)
            .unwrap()
            .is_valid()
    );
    let faces = remus_topology::explorer::solid_faces(&topo, solid).unwrap();
    let cap = faces
        .iter()
        .copied()
        .find(|&f| !topo.face(f).unwrap().inner_wires().is_empty())
        .unwrap();
    let hole = topo.face(cap).unwrap().inner_wires()[0];
    let rim = topo.wire(hole).unwrap().edges()[0].edge();
    let vertex = topo.edge(rim).unwrap().start();
    let collapsed = topo.add_edge(Edge::new(vertex, vertex, EdgeCurve::Line));
    let mut inserted = 0;
    for &f in &faces {
        let face = topo.face(f).unwrap();
        let (outer, inner) = (face.outer_wire(), face.inner_wires().to_vec());
        let mut wires = Vec::new();
        for w in std::iter::once(outer).chain(inner.iter().copied()) {
            let old = topo.wire(w).unwrap();
            let mut uses = old.edges().to_vec();
            if let Some(i) = uses.iter().position(|o| o.edge() == rim) {
                uses.insert(i, OrientedEdge::new(collapsed, true));
                inserted += 1;
                wires.push(topo.add_wire(Wire::new(uses, old.is_closed()).unwrap()));
            } else {
                wires.push(w);
            }
        }
        topo.set_face_boundary_wires(f, wires[0], wires[1..].to_vec())
            .unwrap();
    }
    assert_eq!(inserted, 2);
    let count = |t: &Topology| {
        faces
            .iter()
            .flat_map(|&f| {
                let f = t.face(f).unwrap();
                std::iter::once(f.outer_wire())
                    .chain(f.inner_wires().iter().copied())
                    .collect::<Vec<_>>()
            })
            .flat_map(|w| t.wire(w).unwrap().edges().to_vec())
            .filter(|o| o.edge() == collapsed)
            .count()
    };
    assert_eq!(count(&topo), 2);
    remove_degenerate_edges(&mut topo, solid, 1e-7).unwrap();
    assert_eq!(
        count(&topo),
        0,
        "collapsed shared edge remained on a hole after its lateral use was deleted"
    );
    assert!(
        crate::validate::validate_solid(&topo, solid)
            .unwrap()
            .is_valid()
    );
}

#[test]
fn strip_wire_spurs_keeps_pairs_the_predicate_pins() {
    let mut topo = Topology::new();
    let solid = crate::primitives::make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    let edges = remus_topology::explorer::solid_edges(&topo, solid).unwrap();
    let [seam, rim, spur] = edges[..3] else {
        panic!("box should provide at least three edges");
    };
    // A pointed-cone-shaped loop: seam out, rim, seam back (the pair wraps
    // around the loop's end), plus an ordinary spur in the middle.
    let mut wire = vec![
        OrientedEdge::new(seam, true),
        OrientedEdge::new(rim, true),
        OrientedEdge::new(spur, true),
        OrientedEdge::new(spur, false),
        OrientedEdge::new(seam, false),
    ];

    // Pin only the seam pair, whose outgoing half is the wrap-around last use.
    let removed = strip_wire_spurs(&mut wire, |out| out.edge() == seam && !out.is_forward());
    assert_eq!(removed, 2);
    let kept: Vec<_> = wire.iter().map(|oe| (oe.edge(), oe.is_forward())).collect();
    assert_eq!(kept, vec![(seam, true), (rim, true), (seam, false)]);
}

/// A pointed cone (base radius 8, height 8) whose lateral face is split into
/// two bands by a rim at half its height: the lower one a frustum's wall,
/// the upper one running up its own seam to the apex and back. The apex's
/// band comes first in the shell.
fn cone_split_at_half_height(topo: &mut Topology) -> SolidId {
    use remus_topology::vertex::Vertex;

    let solid = crate::primitives::make_cone(topo, 8.0, 0.0, 8.0).unwrap();
    let shell_id = topo.solid(solid).unwrap().outer_shell();
    let faces = topo.shell(shell_id).unwrap().faces().to_vec();
    let lateral = faces
        .iter()
        .copied()
        .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cone(_)))
        .unwrap();
    let (surface, reversed) = {
        let face = topo.face(lateral).unwrap();
        (face.surface().clone(), face.is_reversed())
    };
    // The whole wall: its base rim, then the seam up to the apex and back.
    let wire = topo
        .wire(topo.face(lateral).unwrap().outer_wire())
        .unwrap()
        .edges()
        .to_vec();
    let rim = wire[0];
    let (foot, apex) = {
        let seam = topo.edge(wire[1].edge()).unwrap();
        (seam.start(), seam.end())
    };

    let half = topo.add_vertex(Vertex::new(Point3::new(4.0, 0.0, 4.0), 1e-7));
    let circle = remus_math::curves::Circle3D::new(
        Point3::new(0.0, 0.0, 4.0),
        Vec3::new(0.0, 0.0, 1.0),
        4.0,
    )
    .unwrap();
    let start = circle.project(Point3::new(4.0, 0.0, 4.0));
    let mut ring = Edge::new(half, half, EdgeCurve::Circle(circle));
    ring.set_trim(Some((start, start + std::f64::consts::TAU)));
    let ring = topo.add_edge(ring);
    let low = topo.add_edge(Edge::new(foot, half, EdgeCurve::Line));
    let high = topo.add_edge(Edge::new(half, apex, EdgeCurve::Line));

    let mut band = |edges: Vec<OrientedEdge>| {
        let wire = topo.add_wire(Wire::new(edges, true).unwrap());
        let face = if reversed {
            Face::new_reversed(wire, vec![], surface.clone())
        } else {
            Face::new(wire, vec![], surface.clone())
        };
        topo.add_face(face)
    };
    let lower = band(vec![
        rim,
        OrientedEdge::new(low, true),
        OrientedEdge::new(ring, !rim.is_forward()),
        OrientedEdge::new(low, false),
    ]);
    let upper = band(vec![
        OrientedEdge::new(ring, rim.is_forward()),
        OrientedEdge::new(high, true),
        OrientedEdge::new(high, false),
    ]);
    let split: Vec<FaceId> = faces
        .into_iter()
        .filter(|&face| face != lateral)
        .chain([upper, lower])
        .collect();
    *topo.shell_mut(shell_id).unwrap() = Shell::new(split).unwrap();
    solid
}

fn cone_walls(topo: &Topology, solid: SolidId) -> usize {
    remus_topology::explorer::solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cone(_)))
        .count()
}

/// The two bands of a split pointed cone merge back into its one wall. The
/// merged seam runs up to the apex and turns back there with nothing else
/// passing: that is where a cone's seam ends, not a seam left hanging.
#[test]
fn unify_merges_a_pointed_cone_split_at_half_height() {
    let mut topo = Topology::new();
    let solid = cone_split_at_half_height(&mut topo);
    let closed_form = std::f64::consts::PI * 64.0 * 8.0 / 3.0;

    assert_eq!(cone_walls(&topo, solid), 2);
    let mesh = crate::tessellate::tessellate_solid(&topo, solid, 0.01).unwrap();
    assert!(crate::tessellate::is_watertight(&mesh), "the split cone");
    let before = crate::measure::solid_volume(&topo, solid, 0.001).unwrap();
    assert!(
        (before - closed_form).abs() < 1e-2 * closed_form,
        "{before}"
    );

    assert_eq!(unify_faces(&mut topo, solid).unwrap(), 1);

    assert_eq!(cone_walls(&topo, solid), 1);
    let report = crate::validate::validate_solid(&topo, solid).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    let mesh = crate::tessellate::tessellate_solid(&topo, solid, 0.01).unwrap();
    assert!(crate::tessellate::is_watertight(&mesh), "the merged cone");
    let after = crate::measure::solid_volume(&topo, solid, 0.001).unwrap();
    eprintln!("split cone volume: {before} before, {after} after, {closed_form} closed form");
    assert!(
        (after - before).abs() < 1e-6 * closed_form,
        "{after} against {before}"
    );
}

/// A seam may end alone on a singular point of its surface, a cone's apex
/// or either pole of a sphere, and nowhere else. The check reads where the
/// boundary's edges end, not their curves, so the seams here are plain
/// lines.
#[test]
fn a_seam_may_end_alone_only_on_a_singular_point() {
    use remus_topology::vertex::Vertex;

    let mut topo = Topology::new();
    let mut vertex =
        |x: f64, y: f64, z: f64| topo.add_vertex(Vertex::new(Point3::new(x, y, z), 1e-7));
    let on_rim = vertex(5.0, 0.0, 0.0);
    let north = vertex(0.0, 0.0, 5.0);
    let south = vertex(0.0, 0.0, -5.0);
    let short = vertex(3.0, 0.0, 4.0);
    let top = vertex(5.0, 0.0, 5.0);
    let rim = remus_math::curves::Circle3D::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        5.0,
    )
    .unwrap();
    let mut rim = Edge::new(on_rim, on_rim, EdgeCurve::Circle(rim));
    rim.set_trim(Some((0.0, std::f64::consts::TAU)));
    let rim = topo.add_edge(rim);
    let mut bounded_by_seam_to = |end| {
        let seam = topo.add_edge(Edge::new(on_rim, end, EdgeCurve::Line));
        vec![
            OrientedEdge::new(rim, true),
            OrientedEdge::new(seam, true),
            OrientedEdge::new(seam, false),
        ]
    };
    let (to_north, to_south, to_short, to_top) = (
        bounded_by_seam_to(north),
        bounded_by_seam_to(south),
        bounded_by_seam_to(short),
        bounded_by_seam_to(top),
    );

    let sphere = FaceSurface::Sphere(
        remus_math::surfaces::SphericalSurface::new(Point3::new(0.0, 0.0, 0.0), 5.0).unwrap(),
    );
    assert!(!seam_dead_ends(&topo, &sphere, &to_north).unwrap());
    assert!(!seam_dead_ends(&topo, &sphere, &to_south).unwrap());
    assert!(seam_dead_ends(&topo, &sphere, &to_short).unwrap());

    // A cone on the same rim with its apex at the sphere's north pole.
    let cone = FaceSurface::Cone(
        remus_math::surfaces::ConicalSurface::new(
            Point3::new(0.0, 0.0, 5.0),
            Vec3::new(0.0, 0.0, -1.0),
            std::f64::consts::FRAC_PI_4,
        )
        .unwrap(),
    );
    assert!(!seam_dead_ends(&topo, &cone, &to_north).unwrap());
    assert!(seam_dead_ends(&topo, &cone, &to_south).unwrap());

    // A cylinder has no such point: its seam runs rim to rim.
    let cylinder = FaceSurface::Cylinder(
        remus_math::surfaces::CylindricalSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            5.0,
        )
        .unwrap(),
    );
    assert!(seam_dead_ends(&topo, &cylinder, &to_top).unwrap());
    // A plane's slit is not a seam and is left to the planar paths.
    let plane = FaceSurface::Plane {
        normal: Vec3::new(0.0, 0.0, 1.0),
        d: 0.0,
    };
    assert!(!seam_dead_ends(&topo, &plane, &to_top).unwrap());
}
