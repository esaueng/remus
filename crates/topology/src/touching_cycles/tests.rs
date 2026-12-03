#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::float_cmp
)]

use super::*;
use crate::edge::{Edge, EdgeCurve, EdgeId};
use crate::face::FaceSurface;
use crate::vertex::Vertex;
use crate::wire::{Wire, WireId};
use remus_math::vec::{Point3, Vec3};

fn vertex(topo: &mut Topology, x: f64, y: f64) -> VertexId {
    topo.add_vertex(Vertex::new(Point3::new(x, y, 0.0), 1e-7))
}

fn line(topo: &mut Topology, a: VertexId, b: VertexId) -> EdgeId {
    topo.add_edge(Edge::new(a, b, EdgeCurve::Line))
}

fn wire(topo: &mut Topology, edges: &[(EdgeId, bool)]) -> WireId {
    let edges = edges
        .iter()
        .map(|&(edge, forward)| OrientedEdge::new(edge, forward))
        .collect();
    topo.add_wire(Wire::new(edges, true).unwrap())
}

fn plane() -> FaceSurface {
    FaceSurface::Plane {
        normal: Vec3::new(0.0, 0.0, 1.0),
        d: 0.0,
    }
}

fn keys(walk: &[OrientedEdge]) -> Vec<(usize, bool)> {
    walk.iter()
        .map(|o| (o.edge().index(), o.is_forward()))
        .collect()
}

/// The chain property every walk must keep: each edge starts where the
/// previous one ends, and the last ends where the first starts.
fn assert_chained(topo: &Topology, walk: &[OrientedEdge]) {
    for (index, oriented) in walk.iter().enumerate() {
        let next = walk[(index + 1) % walk.len()];
        let end = oriented.oriented_end(topo.edge(oriented.edge()).unwrap());
        let start = next.oriented_start(topo.edge(next.edge()).unwrap());
        assert_eq!(end, start, "walk breaks after edge {index}");
    }
}

fn assert_stored(topo: &Topology, face: &Face, walks: &ChartWalks, what: &str) {
    let stored = stored_walks(topo, face).unwrap();
    assert!(!walks.spliced, "{what}: spliced");
    assert_eq!(keys(&walks.outer), keys(&stored.outer), "{what}: outer");
    assert_eq!(walks.holes.len(), stored.holes.len(), "{what}: holes");
    for (hole, stored) in walks.holes.iter().zip(&stored.holes) {
        assert_eq!(keys(hole), keys(stored), "{what}: hole");
    }
}

/// A square outer loop, a slit (one edge both ways) hanging off its corner
/// `b`, and a triangle hanging off the slit's far end `s`. The torus splice
/// joins the three cycles into one walk over the same oriented edges; on a
/// plane nothing is spliced.
#[test]
fn first_visit_splice_joins_touching_cycles_into_one_chained_walk() {
    let mut topo = Topology::new();
    let a = vertex(&mut topo, 0.0, 0.0);
    let b = vertex(&mut topo, 4.0, 0.0);
    let c = vertex(&mut topo, 4.0, 4.0);
    let d = vertex(&mut topo, 0.0, 4.0);
    let s = vertex(&mut topo, 2.0, 1.0);
    let t = vertex(&mut topo, 3.0, 2.0);
    let ab = line(&mut topo, a, b);
    let bc = line(&mut topo, b, c);
    let cd = line(&mut topo, c, d);
    let da = line(&mut topo, d, a);
    let bs = line(&mut topo, b, s);
    let st = line(&mut topo, s, t);
    let tb = line(&mut topo, t, s);
    let outer = wire(&mut topo, &[(ab, true), (bc, true), (cd, true), (da, true)]);
    let slit = wire(&mut topo, &[(bs, false), (bs, true)]);
    let triangle = wire(&mut topo, &[(st, true), (tb, true)]);
    let face = topo.add_face(Face::new(outer, vec![slit, triangle], plane()));
    let face = topo.face(face).unwrap().clone();

    let stored = chart_walks(&topo, &face, false).unwrap();
    assert_stored(&topo, &face, &stored, "unspliced");
    assert_stored(
        &topo,
        &face,
        &chart_walks(&topo, &face, true).unwrap(),
        "plane",
    );

    let walks = splice_at_first_visit(&topo, stored.clone()).unwrap();
    assert!(walks.spliced);
    assert!(walks.holes.is_empty());
    assert_eq!(walks.outer.len(), 8);
    assert_chained(&topo, &walks.outer);
    // Every stored oriented edge appears exactly as often as before.
    let mut stored_edges: Vec<_> = keys(&stored.outer)
        .into_iter()
        .chain(stored.holes.iter().flat_map(|hole| keys(hole)))
        .collect();
    let mut walk_edges = keys(&walks.outer);
    stored_edges.sort_unstable();
    walk_edges.sort_unstable();
    assert_eq!(stored_edges, walk_edges);
}

/// A hole that touches nothing stays a hole.
#[test]
fn disjoint_hole_is_kept() {
    let mut topo = Topology::new();
    let a = vertex(&mut topo, 0.0, 0.0);
    let b = vertex(&mut topo, 4.0, 0.0);
    let c = vertex(&mut topo, 0.0, 4.0);
    let p = vertex(&mut topo, 1.0, 1.0);
    let q = vertex(&mut topo, 2.0, 1.0);
    let r = vertex(&mut topo, 1.0, 2.0);
    let ab = line(&mut topo, a, b);
    let bc = line(&mut topo, b, c);
    let ca = line(&mut topo, c, a);
    let pr = line(&mut topo, p, r);
    let rq = line(&mut topo, r, q);
    let qp = line(&mut topo, q, p);
    let outer = wire(&mut topo, &[(ab, true), (bc, true), (ca, true)]);
    let hole = wire(&mut topo, &[(pr, true), (rq, true), (qp, true)]);
    let face = topo.add_face(Face::new(outer, vec![hole], plane()));
    let face = topo.face(face).unwrap().clone();
    let stored = stored_walks(&topo, &face).unwrap();
    let walks = splice_at_first_visit(&topo, stored).unwrap();
    assert_stored(&topo, &face, &walks, "first visit");
}

#[cfg(feature = "test-utils")]
fn ringed_specs() -> Vec<crate::test_utils::RingedCylinderSpec> {
    let mut specs = Vec::new();
    for outer_arcs in 1..=3 {
        for ring_arcs in 1..=3 {
            for tail in [false, true] {
                for descending_rims in [false, true] {
                    for ring_first in [false, true] {
                        let ring_len = ring_arcs + if tail { 2 } else { 0 };
                        for outer_start in 0..outer_arcs {
                            for ring_start in 0..ring_len {
                                specs.push(crate::test_utils::RingedCylinderSpec {
                                    outer_arcs,
                                    outer_start,
                                    ring_arcs,
                                    ring_start,
                                    tail,
                                    descending_rims,
                                    ring_winds_with_outer: false,
                                    ring_first,
                                    outer_nurbs: false,
                                    ring_lift: 0.0,
                                    outer_nurbs_descending: false,
                                    second_slit: None,
                                });
                            }
                        }
                    }
                }
            }
        }
    }
    specs
}

/// The boss-wall structure (the outer rim alone, a slit up a ruling, the
/// opposite rim as a ring, reached along a ruling or not) joins into one
/// walk that turns zero times round the axis, for every outer start, ring
/// start, rim split, stored trim direction and inner-wire order. The walk
/// is the same cycle every time: the bottom rim, up the rulings, the top
/// rim backwards, down again.
#[cfg(feature = "test-utils")]
#[test]
fn boss_wall_slit_and_ring_join_for_every_storage() {
    use crate::test_utils::make_ringed_cylinder_face;
    for spec in ringed_specs() {
        let mut topo = Topology::new();
        let fixture = make_ringed_cylinder_face(&mut topo, &spec);
        let face = topo.face(fixture.face).unwrap();
        let walks = chart_walks(&topo, face, true).unwrap();
        assert!(walks.spliced && walks.holes.is_empty(), "{spec:?}");
        assert_chained(&topo, &walks.outer);
        let FaceSurface::Cylinder(cylinder) = face.surface() else {
            unreachable!()
        };
        assert_eq!(
            walk_turns(&topo, cylinder, &walks.outer).unwrap(),
            Some(0),
            "{spec:?}"
        );
        // Read from the slit going up: the rulings up, the top rim at the
        // top, the rulings down, the bottom rim.
        let n = walks.outer.len();
        let up = walks
            .outer
            .iter()
            .position(|o| o.edge() == fixture.slit && o.is_forward())
            .unwrap();
        let height = |o: &OrientedEdge| {
            let edge = topo.edge(o.edge()).unwrap();
            let a = topo.vertex(edge.start()).unwrap().point().z();
            let b = topo.vertex(edge.end()).unwrap().point().z();
            let (a, b) = if o.is_forward() { (a, b) } else { (b, a) };
            (matches!(edge.curve(), EdgeCurve::Line), a, b)
        };
        let rulings = if spec.tail { 2 } else { 1 };
        let mut at = up;
        for _ in 0..rulings {
            let (ruling, a, b) = height(&walks.outer[at % n]);
            assert!(ruling && b > a, "{spec:?}: up");
            at += 1;
        }
        for _ in 0..spec.ring_arcs {
            let (ruling, a, b) = height(&walks.outer[at % n]);
            assert!(!ruling && a == 4.0 && b == 4.0, "{spec:?}: top");
            at += 1;
        }
        for _ in 0..rulings {
            let (ruling, a, b) = height(&walks.outer[at % n]);
            assert!(ruling && b < a, "{spec:?}: down");
            at += 1;
        }
        for _ in 0..spec.outer_arcs {
            let (ruling, a, b) = height(&walks.outer[at % n]);
            assert!(!ruling && a == 0.0 && b == 0.0, "{spec:?}: bottom");
            at += 1;
        }
        assert_eq!(at, up + n, "{spec:?}");
    }
}

/// A ring turning the same way as the outer rim would join into a walk
/// that winds twice round the axis and bounds no chart region: nothing is
/// spliced, for every storage.
#[cfg(feature = "test-utils")]
#[test]
fn a_ring_winding_with_the_outer_wire_is_not_spliced() {
    use crate::test_utils::make_ringed_cylinder_face;
    for mut spec in ringed_specs() {
        spec.ring_winds_with_outer = true;
        let mut topo = Topology::new();
        let fixture = make_ringed_cylinder_face(&mut topo, &spec);
        let face = topo.face(fixture.face).unwrap();
        let walks = chart_walks(&topo, face, true).unwrap();
        assert_stored(&topo, face, &walks, &format!("{spec:?}"));
    }
}

/// Holes pinched to a doubled seam (review of #2114, round 3): a triangle at
/// the seam's bottom vertex, two holes on either side of it (one leaving
/// and arriving along the seam), and a diamond across the seam between two
/// of its split vertices. The outer walk passes every one of those vertices
/// twice, so no hole is spliced: each keeps its stored reading, for every
/// outer start, rim trim direction and hole order.
#[cfg(feature = "test-utils")]
#[test]
fn holes_at_a_doubled_seam_vertex_are_never_spliced() {
    use crate::test_utils::{SeamCylinderSpec, SeamHole, make_seam_cylinder_face};
    let left = [(0.0, 0.0), (-0.4, 1.5), (-0.1, 3.0)];
    let right = [(0.0, 0.0), (0.1, 3.0), (0.4, 1.5)];
    let diamond = [(0.0, 1.0), (-0.4, 2.0), (0.0, 3.0), (0.4, 2.0)];
    let tangent = |corners| SeamHole {
        corners,
        seam_tangent: true,
    };
    let plain = |corners| SeamHole {
        corners,
        seam_tangent: false,
    };
    let cases: Vec<(&[f64], Vec<SeamHole<'_>>)> = vec![
        (&[], vec![plain(&left)]),
        (&[], vec![plain(&right)]),
        (&[], vec![tangent(&left), plain(&right)]),
        (&[], vec![plain(&right), tangent(&left)]),
        (&[1.0, 3.0], vec![plain(&diamond)]),
    ];
    for (splits, holes) in &cases {
        let outer_len = 2 + 2 * (splits.len() + 1);
        for outer_start in 0..outer_len {
            for descending_rims in [false, true] {
                let mut topo = Topology::new();
                let spec = SeamCylinderSpec {
                    seam_splits: splits,
                    holes,
                    outer_start,
                    descending_rims,
                };
                let fixture = make_seam_cylinder_face(&mut topo, &spec);
                let face = topo.face(fixture.face).unwrap();
                let walks = chart_walks(&topo, face, true).unwrap();
                assert_stored(&topo, face, &walks, &format!("{spec:?}"));
            }
        }
    }
}

/// A doubled ruling on a partial wall, whose outer wire winds zero times
/// round the axis (review of #2114, round 4, finding 1), lies on no
/// periodic seam: nothing is spliced, so the pocket beside it keeps its
/// stored reading, for every start of every wire and both inner-wire
/// orders.
#[cfg(feature = "test-utils")]
#[test]
fn a_slit_off_the_seam_is_never_spliced() {
    use crate::test_utils::{OffSeamSlitSpec, make_off_seam_slit_face};
    for outer_start in 0..5 {
        for slit_start in 0..2 {
            for pocket_start in 0..4 {
                for pocket_first in [false, true] {
                    let spec = OffSeamSlitSpec {
                        outer_start,
                        slit_start,
                        pocket_start,
                        pocket_first,
                    };
                    let mut topo = Topology::new();
                    let face = make_off_seam_slit_face(&mut topo, &spec);
                    let face = topo.face(face).unwrap();
                    let walks = chart_walks(&topo, face, true).unwrap();
                    assert_stored(&topo, face, &walks, &format!("{spec:?}"));
                }
            }
        }
    }
}

/// A bottom rim stored as one exact rational NURBS circle whose first
/// three quarter spans lie in `t ∈ [0, 0.006]` (finding 2): the winding is
/// read from the rational spans, not from samples, so the boss-wall
/// structure still joins into one walk turning zero times, for every ring
/// start, rim split and inner-wire order.
#[cfg(feature = "test-utils")]
#[test]
fn a_nurbs_rim_with_short_spans_still_joins() {
    use crate::test_utils::make_ringed_cylinder_face;
    for mut spec in ringed_specs() {
        if spec.outer_arcs != 1 || spec.outer_start != 0 {
            continue;
        }
        spec.outer_nurbs = true;
        let mut topo = Topology::new();
        let fixture = make_ringed_cylinder_face(&mut topo, &spec);
        let face = topo.face(fixture.face).unwrap();
        let walks = chart_walks(&topo, face, true).unwrap();
        assert!(walks.spliced && walks.holes.is_empty(), "{spec:?}");
        assert_chained(&topo, &walks.outer);
        let FaceSurface::Cylinder(cylinder) = face.surface() else {
            unreachable!()
        };
        assert_eq!(
            walk_turns(&topo, cylinder, &walks.outer).unwrap(),
            Some(0),
            "{spec:?}"
        );
    }
}

/// A ring whose arcs drift in height (finding 3): every arc is compared
/// with the whole cycle, the closing pair included, so the answer is the
/// same whichever arc the stored ring starts from. Arcs drifting `0.75 tol`
/// apart (`1.5 tol` end to end) are no ring; arcs `0.4 tol` apart (`0.8
/// tol` end to end) are.
#[cfg(feature = "test-utils")]
#[test]
fn a_drifting_ring_reads_the_same_from_every_start() {
    use crate::test_utils::make_ringed_cylinder_face;
    for (lift, joins) in [(7.5e-8, false), (4e-8, true)] {
        for mut spec in ringed_specs() {
            if spec.ring_arcs != 3 || spec.descending_rims {
                continue;
            }
            spec.ring_lift = lift;
            let mut topo = Topology::new();
            let fixture = make_ringed_cylinder_face(&mut topo, &spec);
            let face = topo.face(fixture.face).unwrap();
            let walks = chart_walks(&topo, face, true).unwrap();
            if joins {
                assert!(walks.spliced && walks.holes.is_empty(), "{spec:?}");
            } else {
                assert_stored(&topo, face, &walks, &format!("{spec:?}"));
            }
        }
    }
}

/// Round 5, finding 1: a second doubled ruling from rim to rim at `u = π/2`
/// beside the boss-wall slit and ring. Only the exact boss-wall layout (at
/// most one slit, at most one ring) is spliced, so two slits keep the stored
/// wires whatever the order of the inner wires, the starts of the wires,
/// the trims' direction or the ring's tail.
#[cfg(feature = "test-utils")]
#[test]
fn two_slits_are_never_spliced_in_any_order() {
    use crate::test_utils::{RingedCylinderSpec, make_ringed_cylinder_face};
    let mut checked = 0;
    for tail in [false, true] {
        for descending_rims in [false, true] {
            for ring_first in [false, true] {
                for position in 0..3 {
                    for outer_start in 0..4 {
                        for ring_start in [0, 3] {
                            let spec = RingedCylinderSpec {
                                outer_arcs: 4,
                                outer_start,
                                ring_arcs: 4,
                                ring_start,
                                tail,
                                descending_rims,
                                ring_winds_with_outer: false,
                                ring_first,
                                outer_nurbs: false,
                                ring_lift: 0.0,
                                outer_nurbs_descending: false,
                                second_slit: Some(position),
                            };
                            let mut topo = Topology::new();
                            let fixture = make_ringed_cylinder_face(&mut topo, &spec);
                            let face = topo.face(fixture.face).unwrap();
                            let walks = chart_walks(&topo, face, true).unwrap();
                            assert_stored(&topo, face, &walks, &format!("{spec:?}"));
                            checked += 1;
                        }
                    }
                }
            }
        }
    }
    assert_eq!(checked, 192);
}

/// Round 5, finding 2: the short-span NURBS rim reversed and stored under
/// the descending trim `(1, 0)` is the same rim, and joins as the
/// ascending encoding does.
#[cfg(feature = "test-utils")]
#[test]
fn a_descending_nurbs_rim_joins_as_the_ascending_one() {
    use crate::test_utils::make_ringed_cylinder_face;
    for mut spec in ringed_specs() {
        if spec.outer_arcs != 1 || spec.outer_start != 0 {
            continue;
        }
        spec.outer_nurbs = true;
        spec.outer_nurbs_descending = true;
        let mut topo = Topology::new();
        let fixture = make_ringed_cylinder_face(&mut topo, &spec);
        let face = topo.face(fixture.face).unwrap();
        let walks = chart_walks(&topo, face, true).unwrap();
        assert!(walks.spliced && walks.holes.is_empty(), "{spec:?}");
        assert_chained(&topo, &walks.outer);
        let FaceSurface::Cylinder(cylinder) = face.surface() else {
            unreachable!()
        };
        assert_eq!(
            walk_turns(&topo, cylinder, &walks.outer).unwrap(),
            Some(0),
            "{spec:?}"
        );
    }
}
