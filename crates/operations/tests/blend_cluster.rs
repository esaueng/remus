//! Blend-cluster recognition on rounded boss/block bodies.
//!
//! The reference is the Gentle-Gecko part: a 30 x 18 x 24 block with an R6
//! boss on its corner, its boss seams, shoulder and two top edges rounded at
//! R4. Two of its fifteen faces are sampled corner patches (rational
//! degree-(2,1) carriers through 513 exact rolling sections), so no
//! exact-only recognizer can close the group. The recognizer must return the
//! whole group from any face that carries or is a blend, measure the corner
//! patches against the rolling-ball closed form, and predict the sharp edges
//! and vertices of the unfilleted part: those are checked edge for edge
//! against the sharp parent STEP, and against the sharp stages of natively
//! built bodies.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::compact_sort::CompactSort;
use remus_math::vec::{Point3, Vec3};
use remus_operations::blend_cluster::{
    BlendCluster, BlendClusterError, BlendMemberForm, BlendMemberKind, Convexity, MemberSharp,
    SharpCarrier, recognize_blend_cluster,
};
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::fillet::{FilletRadiusLaw, fillet_variable};
use remus_operations::heal::convert_to_bspline;
use remus_operations::primitives::{make_box, make_cone, make_cylinder};
use remus_operations::query::edge_is_g1;
use remus_operations::{OperationsError, RefusalKind};
use remus_topology::Topology;
use remus_topology::edge::{EdgeCurve, EdgeId};
use remus_topology::explorer::{
    face_edges, face_vertices, solid_edges, solid_faces, solid_vertices,
};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

fn import(text: &str) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let solid = remus_io::step::reader::read_step(text, &mut topo).unwrap()[0];
    (topo, solid)
}

fn gecko() -> (Topology, SolidId) {
    import(include_str!("data/gentle_gecko_filleted.step"))
}

fn gecko_sharp() -> (Topology, SolidId) {
    import(include_str!("data/gentle_gecko_sharp.step"))
}

fn refusal(result: Result<BlendCluster, OperationsError>) -> BlendClusterError {
    match result {
        Err(OperationsError::BlendCluster(error)) => error,
        Err(other) => panic!("expected a typed blend-cluster refusal, got {other}"),
        Ok(cluster) => panic!("expected a refusal, got {} members", cluster.members.len()),
    }
}

/// Faces whose surface is a plane with outward normal `normal` at offset `d`.
fn plane(topo: &Topology, solid: SolidId, normal: Vec3, d: f64) -> FaceId {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| {
            let data = topo.face(face).unwrap();
            matches!(data.surface(), FaceSurface::Plane { normal: n, d: e }
                if (*n - normal).length() < 1e-9 && (e - d).abs() < 1e-9)
        })
        .unwrap()
}

fn same_carrier(a: &FaceSurface, b: &FaceSurface) -> bool {
    match (a, b) {
        (FaceSurface::Plane { normal: n1, d: d1 }, FaceSurface::Plane { normal: n2, d: d2 }) => {
            (*n1 - *n2).length() < 1e-9 && (d1 - d2).abs() < 1e-9
                || (*n1 + *n2).length() < 1e-9 && (d1 + d2).abs() < 1e-9
        }
        (FaceSurface::Cylinder(c1), FaceSurface::Cylinder(c2)) => {
            let offset = c2.origin() - c1.origin();
            let radial = offset - c1.axis() * offset.dot(c1.axis());
            (c1.radius() - c2.radius()).abs() < 1e-9
                && c1.axis().cross(c2.axis()).length() < 1e-9
                && radial.length() < 1e-9
        }
        _ => false,
    }
}

fn edge_point(topo: &Topology, edge: EdgeId, fraction: f64) -> Point3 {
    let data = topo.edge(edge).unwrap();
    let a = topo.vertex(data.start()).unwrap().point();
    let b = topo.vertex(data.end()).unwrap().point();
    let (lo, hi) = data.strict_domain().expect("edge parameter authority");
    data.curve()
        .evaluate_with_endpoints(lo + (hi - lo) * fraction, a, b)
}

fn on_carrier(carrier: SharpCarrier, point: Point3) -> f64 {
    match carrier {
        SharpCarrier::Line {
            point: base,
            direction,
        } => {
            let offset = point - base;
            (offset - direction * offset.dot(direction)).length()
        }
        SharpCarrier::Circle {
            center,
            axis,
            radius,
        } => {
            let offset = point - center;
            let height = offset.dot(axis);
            let planar = (offset - axis * height).length();
            height.abs().max((planar - radius).abs())
        }
    }
}

/// Every predicted sharp vertex is a vertex of the sharp body, and every
/// predicted sharp edge is one of its edges: same ends, same carrier, same
/// span (the predicted midpoint is the edge's own), between faces on the
/// predicted supports' carriers.
fn assert_sharp_matches(
    cluster: &BlendCluster,
    topo: &Topology,
    sharp_topo: &Topology,
    sharp: SolidId,
) {
    let vertices: Vec<Point3> = solid_vertices(sharp_topo, sharp)
        .unwrap()
        .into_iter()
        .map(|vertex| sharp_topo.vertex(vertex).unwrap().point())
        .collect();
    for vertex in &cluster.sharp_vertices {
        assert!(
            vertices
                .iter()
                .any(|point| (*point - vertex.point).length() < 1e-6),
            "predicted vertex {:?} is not in the sharp body",
            vertex.point
        );
    }
    let adjacency = sharp_topo.build_adjacency(sharp).unwrap();
    let mut matched = Vec::new();
    for edge in &cluster.sharp_edges {
        let found = solid_edges(sharp_topo, sharp)
            .unwrap()
            .into_iter()
            .filter(|&candidate| {
                let data = sharp_topo.edge(candidate).unwrap();
                let a = sharp_topo.vertex(data.start()).unwrap().point();
                let b = sharp_topo.vertex(data.end()).unwrap().point();
                let ends_match = match edge.ends {
                    Some([s, e]) => {
                        let (s, e) = (
                            cluster.sharp_vertices[s].point,
                            cluster.sharp_vertices[e].point,
                        );
                        ((a - s).length() < 1e-6 && (b - e).length() < 1e-6)
                            || ((a - e).length() < 1e-6 && (b - s).length() < 1e-6)
                    }
                    // A closed circle may be split into arcs in the sharp body.
                    None => {
                        on_carrier(edge.carrier, a) < 1e-6 && on_carrier(edge.carrier, b) < 1e-6
                    }
                };
                ends_match
                    && [0.25, 0.5, 0.75].iter().all(|fraction| {
                        on_carrier(edge.carrier, edge_point(sharp_topo, candidate, *fraction))
                            < 1e-6
                    })
                    && (edge.ends.is_none()
                        || (edge_point(sharp_topo, candidate, 0.5) - edge.midpoint).length() < 1e-6)
            })
            .collect::<Vec<_>>();
        if let SharpCarrier::Circle { radius, .. } = edge.carrier
            && edge.ends.is_none()
        {
            // The arcs must close the whole circle.
            let length: f64 = found
                .iter()
                .map(|&arc| {
                    (0..1024)
                        .map(|step| {
                            let a = edge_point(sharp_topo, arc, f64::from(step) / 1024.0);
                            let b = edge_point(sharp_topo, arc, f64::from(step + 1) / 1024.0);
                            (b - a).length()
                        })
                        .sum::<f64>()
                })
                .sum();
            assert!(
                (length - std::f64::consts::TAU * radius).abs() < 1e-3 * radius,
                "closed sharp circle covered to length {length}"
            );
        } else {
            assert_eq!(
                found.len(),
                1,
                "predicted sharp edge {:?} matches {} sharp edges",
                edge.carrier,
                found.len()
            );
        }
        for found in found {
            let faces = adjacency.faces_for_edge(found);
            for support in edge.supports {
                let surface = topo.face(support).unwrap().surface();
                assert!(
                    faces.iter().any(|face| {
                        same_carrier(sharp_topo.face(*face).unwrap().surface(), surface)
                    }),
                    "sharp edge {:?} is not on support {}",
                    edge.carrier,
                    support.index()
                );
            }
            assert!(!matched.contains(&found), "two predictions on one edge");
            matched.push(found);
        }
    }
}

#[test]
fn gecko_group_is_recognized_from_every_face_that_carries_or_is_a_blend() {
    let (topo, solid) = gecko();
    let faces = solid_faces(&topo, solid).unwrap();
    assert_eq!(faces.len(), 15);
    let boss = faces
        .iter()
        .copied()
        .find(|&face| {
            matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(c) if (c.radius() - 6.0).abs() < 1e-9)
        })
        .unwrap();
    let cluster = recognize_blend_cluster(&topo, solid, boss).unwrap();
    assert!(!cluster.seed_is_member);
    assert_eq!(cluster.members.len(), 7);
    assert_eq!(cluster.faces().len(), 7);
    assert!(!cluster.is_exact());

    let count = |kind, form: fn(&BlendMemberForm) -> bool, convexity| {
        cluster
            .members
            .iter()
            .filter(|m| m.kind == kind && form(&m.form) && m.convexity == convexity)
            .count()
    };
    let cylinder = |form: &BlendMemberForm| *form == BlendMemberForm::Cylinder;
    let torus = |form: &BlendMemberForm| *form == BlendMemberForm::Torus;
    let sampled = |form: &BlendMemberForm| matches!(form, BlendMemberForm::SampledSections { .. });
    // Two concave vertical seams, the concave shoulder torus, two convex
    // top edges and the two concave sampled corners between them.
    assert_eq!(
        count(BlendMemberKind::Band, cylinder, Convexity::Concave),
        2
    );
    assert_eq!(count(BlendMemberKind::Band, torus, Convexity::Concave), 1);
    assert_eq!(count(BlendMemberKind::Band, cylinder, Convexity::Convex), 2);
    assert_eq!(
        count(BlendMemberKind::CornerPatch, sampled, Convexity::Concave),
        2
    );
    for member in &cluster.members {
        assert!((member.radius - 4.0).abs() < 1e-9, "{member:?}");
    }

    // Each corner rolls on the boss and on one convex top band; it collapses
    // to the boss/top/wall corner of the sharp part.
    for member in &cluster.members {
        if member.kind != BlendMemberKind::CornerPatch {
            assert_eq!(member.root_supports.len(), 2);
            continue;
        }
        let BlendMemberForm::SampledSections {
            stations,
            deviation,
            angle_tolerance,
        } = member.form
        else {
            unreachable!()
        };
        assert!(stations >= 513);
        assert!(deviation < 1e-4, "measured deviation {deviation}");
        assert!(member.contact_angle < angle_tolerance);
        assert_eq!(member.root_supports, vec![boss]);
        assert_eq!(member.supports.len(), 2);
        let band = member
            .supports
            .iter()
            .find_map(|support| cluster.member_of(*support))
            .unwrap();
        assert_eq!(cluster.members[band].convexity, Convexity::Convex);
        let MemberSharp::Vertex(vertex) = member.sharp else {
            panic!("a corner collapses to a vertex")
        };
        let point = cluster.sharp_vertices[vertex].point;
        assert!(
            (point - Point3::new(6.0, 0.0, 24.0)).length() < 1e-9
                || (point - Point3::new(0.0, 6.0, 24.0)).length() < 1e-9,
            "{point:?}"
        );
        // The sampled cross sections are not G1 to the exact query's 1e-10
        // gate: their tangency was measured against the station spacing.
        let face = member.faces[0];
        let adjacency = topo.build_adjacency(solid).unwrap();
        let rough = face_edges(&topo, face)
            .unwrap()
            .into_iter()
            .filter(|&edge| {
                let other = adjacency
                    .faces_for_edge(edge)
                    .iter()
                    .copied()
                    .find(|f| *f != face)
                    .unwrap();
                !edge_is_g1(&topo, edge, face, other).unwrap()
            })
            .count();
        assert!(rough > 0);
    }
    // The exact per-band recognizer gives a sampled corner no radius, so it
    // can never join an exact removal set: the gap this recognizer closes.
    let corner = cluster
        .members
        .iter()
        .find(|m| m.kind == BlendMemberKind::CornerPatch)
        .unwrap()
        .faces[0];
    assert!(matches!(
        remus_operations::resize_blend::blend_region(&topo, solid, corner),
        Err(OperationsError::ResizeBlend(
            remus_operations::resize_blend::ResizeBlendError::BandNotAnalytic { .. }
        ))
    ));
    assert_eq!(cluster.sharp_edges.len(), 5);
    assert_eq!(cluster.sharp_vertices.len(), 6);

    // Concave runs first, then the convex top edges with the corners they
    // ride into.
    assert_eq!(cluster.reblend_order.len(), 2);
    let [concave, convex] = [&cluster.reblend_order[0], &cluster.reblend_order[1]];
    assert_eq!(concave.convexity, Convexity::Concave);
    assert_eq!(concave.sharp_edges.len(), 3);
    assert_eq!(convex.convexity, Convexity::Convex);
    assert_eq!(convex.sharp_edges.len(), 2);
    assert_eq!(convex.members.len(), 4);

    // Every face that is a blend or that a blend rolls on names the same
    // group; the far end faces, the cap and the bottom name none.
    let mut supported = 0;
    for &seed in &faces {
        match recognize_blend_cluster(&topo, solid, seed) {
            Ok(other) => {
                supported += 1;
                assert_eq!(other.members, cluster.members);
                assert_eq!(other.sharp_edges, cluster.sharp_edges);
                assert_eq!(other.sharp_vertices, cluster.sharp_vertices);
                assert_eq!(other.reblend_order, cluster.reblend_order);
                assert_eq!(other.seed_is_member, cluster.member_of(seed).is_some());
            }
            Err(error) => {
                assert!(matches!(
                    refusal(Err(error)),
                    BlendClusterError::NoDependentBlends { .. }
                ));
            }
        }
    }
    // 7 members + boss + top + the two walls the boss stands out of.
    assert_eq!(supported, 11);
    assert_eq!(cluster.supports.len(), 4);
    assert_eq!(cluster.boundary_faces.len(), 3);
}

#[test]
fn gecko_predicted_sharp_edges_are_the_sharp_parents() {
    let (topo, solid) = gecko();
    let top = plane(&topo, solid, Vec3::new(0.0, 0.0, 1.0), 24.0);
    let cluster = recognize_blend_cluster(&topo, solid, top).unwrap();
    let (sharp_topo, sharp) = gecko_sharp();
    assert_eq!(
        remus_topology::explorer::solid_entity_counts(&sharp_topo, sharp).unwrap(),
        (8, 19, 13)
    );
    assert_sharp_matches(&cluster, &topo, &sharp_topo, sharp);
    // Known radii: the parent's five R4 edges.
    for edge in &cluster.sharp_edges {
        assert!((cluster.members[edge.member].radius - 4.0).abs() < 1e-9);
    }
    // The torus band restores the boss/top quarter circle.
    let circle = cluster
        .sharp_edges
        .iter()
        .find_map(|edge| match edge.carrier {
            SharpCarrier::Circle { radius, center, .. } => Some((radius, center, edge.midpoint)),
            SharpCarrier::Line { .. } => None,
        })
        .unwrap();
    assert!((circle.0 - 6.0).abs() < 1e-12);
    assert!((circle.1 - Point3::new(0.0, 0.0, 24.0)).length() < 1e-12);
    let half = 6.0 * std::f64::consts::FRAC_1_SQRT_2;
    assert!((circle.2 - Point3::new(half, half, 24.0)).length() < 1e-9);
}

fn top_at(topo: &Topology, solid: SolidId, height: f64) -> FaceId {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| {
            topo.face(face)
                .unwrap()
                .effective_plane_normal()
                .is_some_and(|normal| normal.dot(Vec3::new(0.0, 0.0, 1.0)) > 1.0 - 1e-9)
                && face_vertices(topo, face)
                    .unwrap()
                    .into_iter()
                    .all(|vertex| (topo.vertex(vertex).unwrap().point().z() - height).abs() < 1e-7)
        })
        .unwrap()
}

struct Shoulder {
    topo: Topology,
    blank: SolidId,
    rounded: SolidId,
    solid: SolidId,
}

/// The native Gecko twin of `regress_move_face_shoulder_clearance.rs`'s
/// `shoulder_at`: R1.8 cap rim, then the five boss/block edges at `radius`.
fn shoulder_at(height: f64, cap_height: f64, radius: f64) -> Shoulder {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 30.0, 18.0, height).unwrap();
    let boss = make_cylinder(&mut topo, 6.0, cap_height).unwrap();
    let blank = boolean(&mut topo, BooleanOp::Fuse, boss, block).unwrap();
    let cap = top_at(&topo, blank, cap_height);
    let rim = face_edges(&topo, cap).unwrap();
    let rounded = fillet_cascade(&mut topo, blank, &rim, 1.8).unwrap().solid;
    let perimeter: Vec<_> = solid_edges(&topo, rounded)
        .unwrap()
        .into_iter()
        .filter(|&id| {
            let edge = topo.edge(id).unwrap();
            let a = topo.vertex(edge.start()).unwrap().point();
            let b = topo.vertex(edge.end()).unwrap().point();
            let at = |a: f64, b: f64| (a - b).abs() < 1e-7;
            let top = at(a.z(), height) && at(b.z(), height);
            match edge.curve() {
                EdgeCurve::Circle(_) => top,
                EdgeCurve::Line => {
                    (top && ((at(a.x(), 0.0) && at(b.x(), 0.0))
                        || (at(a.y(), 0.0) && at(b.y(), 0.0))))
                        || ((a.z() - b.z()).abs() > height - 0.01
                            && ((at(a.x(), 6.0)
                                && at(b.x(), 6.0)
                                && at(a.y(), 0.0)
                                && at(b.y(), 0.0))
                                || (at(a.y(), 6.0)
                                    && at(b.y(), 6.0)
                                    && at(a.x(), 0.0)
                                    && at(b.x(), 0.0))))
                }
                _ => false,
            }
        })
        .collect();
    assert_eq!(perimeter.len(), 5);
    let solid = fillet_cascade(&mut topo, rounded, &perimeter, radius)
        .unwrap()
        .solid;
    Shoulder {
        topo,
        blank,
        rounded,
        solid,
    }
}

#[test]
fn shoulder_groups_at_r4_and_r5_match_their_sharp_stages() {
    for (height, cap, radius) in [
        (26.0, 35.0, 4.0),
        (26.0, 35.0, 5.0),
        (19.1, 28.5, 4.0),
        (19.1, 28.5, 5.0),
    ] {
        let label = format!("h{height} cap{cap} r{radius}");
        let shoulder = shoulder_at(height, cap, radius);
        let topo = &shoulder.topo;
        let solid = shoulder.solid;
        let top = top_at(topo, solid, height);
        let cap_face = top_at(topo, solid, cap);
        let boss = solid_faces(topo, solid)
            .unwrap()
            .into_iter()
            .find(|&face| {
                matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(c) if (c.radius() - 6.0).abs() < 1e-9)
            })
            .unwrap();

        // The top edit's group: the five rounds and their two corners. The
        // cap rim rests on the boss and cap only, so it is not dependent.
        let group = recognize_blend_cluster(topo, solid, top).unwrap();
        assert_eq!(group.members.len(), 7, "{label}");
        assert!(
            group
                .members
                .iter()
                .all(|m| (m.radius - radius).abs() < 1e-9),
            "{label}"
        );
        assert_eq!(
            group
                .members
                .iter()
                .filter(|m| m.kind == BlendMemberKind::CornerPatch)
                .count(),
            2,
            "{label}"
        );
        assert_sharp_matches(&group, topo, topo, shoulder.rounded);

        // The boss edit's group also carries the cap rim, rebuilt last.
        let boss_group = recognize_blend_cluster(topo, solid, boss).unwrap();
        assert_eq!(boss_group.members.len(), 8, "{label}");
        assert_sharp_matches(&boss_group, topo, topo, shoulder.blank);
        let last = boss_group.reblend_order.last().unwrap();
        assert_eq!(last.convexity, Convexity::Convex);
        assert!((last.radius - 1.8).abs() < 1e-9, "{label}");
        assert_eq!(
            boss_group.reblend_order[0].convexity,
            Convexity::Concave,
            "{label}"
        );

        // The cap edit's group is the rim alone: an exact closed circle.
        let rim = recognize_blend_cluster(topo, solid, cap_face).unwrap();
        assert_eq!(rim.members.len(), 1, "{label}");
        assert!(rim.is_exact());
        assert_eq!(rim.members[0].form, BlendMemberForm::Torus);
        assert_eq!(rim.members[0].convexity, Convexity::Convex);
        assert_eq!(rim.sharp_edges[0].ends, None);
        assert!(rim.sharp_vertices.is_empty());
        assert_sharp_matches(&rim, topo, topo, shoulder.blank);
    }
}

fn find_edge(topo: &Topology, solid: SolidId, a: Point3, b: Point3) -> EdgeId {
    solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&edge_id| {
            let edge = topo.edge(edge_id).unwrap();
            let start = topo.vertex(edge.start()).unwrap().point();
            let end = topo.vertex(edge.end()).unwrap().point();
            ((start - a).length() < 1e-6 && (end - b).length() < 1e-6)
                || ((start - b).length() < 1e-6 && (end - a).length() < 1e-6)
        })
        .unwrap_or_else(|| panic!("edge {a:?} -- {b:?}"))
}

/// `fillet_into_seam_band.rs`'s body: an R2.6 seam round on the boss, then
/// (optionally) the block's top edges rounded into it by the ridge walk.
///
/// The walk's transition into the seam is a circular-section carrier whose
/// sections are not the rolling ball's characteristic circles (its stations'
/// contacts do not share one ball), so it is no sampled corner. It continues
/// its exact top band at the band's radius between the same two supports, so
/// it joins that band: one member, one sharp edge, its measured deviation
/// reported rather than bounded.
#[test]
fn seam_band_is_recognized_and_ridge_walked_bands_join_their_bands() {
    let mut topo = Topology::new();
    let boss = make_cylinder(&mut topo, 6.0, 28.0).unwrap();
    let block = make_box(&mut topo, 30.0, 18.0, 18.0).unwrap();
    let body = boolean(&mut topo, BooleanOp::Fuse, boss, block).unwrap();
    let p = Point3::new;
    let seam = [
        find_edge(&topo, body, p(6.0, 0.0, 0.0), p(6.0, 0.0, 18.0)),
        find_edge(&topo, body, p(6.0, 0.0, 18.0), p(0.0, 6.0, 18.0)),
        find_edge(&topo, body, p(0.0, 6.0, 18.0), p(0.0, 6.0, 0.0)),
    ];
    let filleted = fillet_cascade(&mut topo, body, &seam, 2.6).unwrap().solid;
    let boss_face = solid_faces(&topo, filleted)
        .unwrap()
        .into_iter()
        .find(|&face| {
            matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(c) if (c.radius() - 6.0).abs() < 1e-9)
        })
        .unwrap();
    let group = recognize_blend_cluster(&topo, filleted, boss_face).unwrap();
    assert_eq!(group.members.len(), 3);
    assert!(group.is_exact());
    assert!(
        group
            .members
            .iter()
            .all(|m| m.kind == BlendMemberKind::Band && m.convexity == Convexity::Concave)
    );
    assert_eq!(group.reblend_order.len(), 1);
    // The seam torus overhangs both walls; its sharp arc is still the
    // in-block quarter circle.
    assert_sharp_matches(&group, &topo, &topo, body);

    let front = find_edge(&topo, filleted, p(8.6, 0.0, 18.0), p(30.0, 0.0, 18.0));
    let side = find_edge(&topo, filleted, p(0.0, 8.6, 18.0), p(0.0, 18.0, 18.0));
    for size in [1.0, 2.0] {
        let mut ridge = topo.clone();
        let rounded = fillet_cascade(&mut ridge, filleted, &[front, side], size)
            .unwrap()
            .solid;
        let walked: Vec<FaceId> = solid_faces(&ridge, rounded)
            .unwrap()
            .into_iter()
            .filter(|&f| matches!(ridge.face(f).unwrap().surface(), FaceSurface::Nurbs(_)))
            .collect();
        assert_eq!(walked.len(), 2);
        // The same group from the boss and from either walked face: the
        // three seam faces and the two top bands, each with its transition.
        for seed in [boss_face, walked[0], walked[1]] {
            let group = recognize_blend_cluster(&ridge, rounded, seed).unwrap();
            assert_eq!(group.members.len(), 5, "size {size}");
            assert!(!group.is_exact(), "size {size}");
            for &face in &walked {
                let member = &group.members[group.member_of(face).unwrap()];
                assert_eq!(member.kind, BlendMemberKind::Band, "size {size}");
                assert_eq!(member.convexity, Convexity::Convex, "size {size}");
                assert_eq!(member.faces.len(), 2, "size {size}: band and transition");
                assert!((member.radius - size).abs() < 1e-9, "size {size}");
                let BlendMemberForm::SampledSections { deviation, .. } = member.form else {
                    panic!("size {size}: the walked member reports its sampled form");
                };
                assert!(deviation.is_finite() && deviation > 0.0, "size {size}");
            }
            // Its sharp edges and vertices are the unfilleted body's.
            assert_sharp_matches(&group, &ridge, &ridge, body);
        }
    }
}

#[test]
fn bored_plate_bore_is_not_a_blend_but_its_rim_round_is() {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 40.0, 30.0, 10.0).unwrap();
    let tool = make_cylinder(&mut topo, 5.0, 30.0).unwrap();
    remus_operations::transform::transform_solid(
        &mut topo,
        tool,
        &remus_math::mat::Mat4::translation(20.0, 15.0, -10.0),
    )
    .unwrap();
    let plate = boolean(&mut topo, BooleanOp::Cut, block, tool).unwrap();
    for seed in solid_faces(&topo, plate).unwrap() {
        assert!(matches!(
            refusal(recognize_blend_cluster(&topo, plate, seed)),
            BlendClusterError::NoDependentBlends { .. }
        ));
    }

    let top = plane(&topo, plate, Vec3::new(0.0, 0.0, 1.0), 10.0);
    let rim: Vec<EdgeId> = face_edges(&topo, top)
        .unwrap()
        .into_iter()
        .filter(|&edge| matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(_)))
        .collect();
    assert!(!rim.is_empty());
    let rounded = fillet_cascade(&mut topo, plate, &rim, 1.0).unwrap().solid;
    let bore = solid_faces(&topo, rounded)
        .unwrap()
        .into_iter()
        .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)))
        .unwrap();
    let group = recognize_blend_cluster(&topo, rounded, bore).unwrap();
    assert_eq!(group.members.len(), 1);
    assert_eq!(group.members[0].form, BlendMemberForm::Torus);
    assert_eq!(group.members[0].convexity, Convexity::Convex);
    assert!((group.members[0].radius - 1.0).abs() < 1e-12);
    assert_sharp_matches(&group, &topo, &topo, plate);
    let bottom = plane(&topo, rounded, Vec3::new(0.0, 0.0, -1.0), 0.0);
    assert!(matches!(
        refusal(recognize_blend_cluster(&topo, rounded, bottom)),
        BlendClusterError::NoDependentBlends { .. }
    ));
}

#[test]
fn freeform_faces_are_refused_not_guessed() {
    // A variable-radius round: freeform, tangent to both walls, outside the
    // constant circular-section family.
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let edge = solid_edges(&topo, solid).unwrap()[0];
    let rounded = fillet_variable(
        &mut topo,
        solid,
        &[(
            edge,
            FilletRadiusLaw::Linear {
                start: 1.0,
                end: 1.5,
            },
        )],
    )
    .unwrap();
    let band = solid_faces(&topo, rounded)
        .unwrap()
        .into_iter()
        .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Nurbs(_)))
        .unwrap();
    let mut tangent_refusals = 0;
    for seed in solid_faces(&topo, rounded).unwrap() {
        match refusal(recognize_blend_cluster(&topo, rounded, seed)) {
            BlendClusterError::UnrecognizedMember { face, .. } => {
                assert_eq!(face, band.index());
                tangent_refusals += 1;
            }
            BlendClusterError::NoDependentBlends { .. } => {}
            other => panic!("{other:?}"),
        }
    }
    // The band and the two walls it rounds.
    assert_eq!(tangent_refusals, 3);

    // A generic all-NURBS body: no face has a closed-form support, so no
    // group is ever claimed.
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let edge = solid_edges(&topo, solid).unwrap()[0];
    let rounded = fillet_cascade(&mut topo, solid, &[edge], 2.0)
        .unwrap()
        .solid;
    convert_to_bspline(&mut topo, rounded).unwrap();
    for seed in solid_faces(&topo, rounded).unwrap() {
        assert!(matches!(
            refusal(recognize_blend_cluster(&topo, rounded, seed)),
            BlendClusterError::UnrecognizedMember { .. }
                | BlendClusterError::NoDependentBlends { .. }
        ));
    }
}

#[test]
fn foreign_seed_is_invalid() {
    let (mut topo, solid) = gecko();
    let foreign = make_box(&mut topo, 1.0, 1.0, 1.0).unwrap();
    let face = solid_faces(&topo, foreign).unwrap()[0];
    assert!(matches!(
        refusal(recognize_blend_cluster(&topo, solid, face)),
        BlendClusterError::InvalidSeed { .. }
    ));
}

/// The edit-qualify generator's seed-112 part (a 71.5 × 67 × 34.5 block
/// with an r14.25 boss over its `x_min`/`y_min` corner) with its foot ring
/// bevelled 1.5: the bevel is a cone filling the concave corner where the
/// boss meets the block top, running from the `x_min` side to the `y_min`
/// side.
fn chamfered_corner_boss() -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 71.5, 67.0, 34.5).unwrap();
    remus_operations::transform::transform_solid(
        &mut topo,
        block,
        &remus_math::mat::Mat4::translation(-0.5, 5.5, 0.0),
    )
    .unwrap();
    let boss = make_cylinder(&mut topo, 14.25, 54.5).unwrap();
    remus_operations::transform::transform_solid(
        &mut topo,
        boss,
        &remus_math::mat::Mat4::translation(8.0, 12.25, 0.0),
    )
    .unwrap();
    let body = remus_operations::compound_ops::fuse_solids(&mut topo, &[block, boss]).unwrap();
    remus_operations::heal::unify_faces_checked(&mut topo, body).unwrap();
    let ring: Vec<EdgeId> = solid_edges(&topo, body)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(circle)
                if (circle.center().z() - 34.5).abs() < 1e-9)
        })
        .collect();
    assert!(!ring.is_empty());
    let solid = remus_operations::blend_ops::chamfer_v2(&mut topo, body, &ring, 1.5, 1.5)
        .unwrap()
        .solid;
    (topo, solid)
}

/// A filling cone bevel is a concave chamfer band: one member at the
/// recorded setback, rolling on the block top and the boss wall, ending on
/// the two block sides (boundary faces), restoring the foot circle between
/// two vertices on those sides. The group is the same from the bevel and
/// from either support.
#[test]
fn chamfered_boss_foot_is_a_concave_chamfer_band() {
    let (topo, solid) = chamfered_corner_boss();
    let cone = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cone(_)))
        .unwrap();
    let top = plane(&topo, solid, Vec3::new(0.0, 0.0, 1.0), 34.5);
    let x_min = plane(&topo, solid, Vec3::new(-1.0, 0.0, 0.0), 0.5);
    let y_min = plane(&topo, solid, Vec3::new(0.0, -1.0, 0.0), -5.5);
    let wall = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)))
        .unwrap();
    let cluster = recognize_blend_cluster(&topo, solid, cone).unwrap();
    assert!(cluster.seed_is_member);
    let [member] = cluster.members.as_slice() else {
        panic!("one member, got {}", cluster.members.len());
    };
    assert_eq!(member.kind, BlendMemberKind::ChamferBand);
    assert_eq!(member.form, BlendMemberForm::Cone);
    assert_eq!(member.convexity, Convexity::Concave);
    assert!((member.radius - 1.5).abs() <= 1e-9, "{}", member.radius);
    let mut supports = vec![top, wall];
    supports.compact_sort_unstable_by_key(|face| face.index());
    assert_eq!(member.root_supports, supports);
    let mut boundary = vec![x_min, y_min];
    boundary.compact_sort_unstable_by_key(|face| face.index());
    assert_eq!(cluster.boundary_faces, boundary);

    let [sharp] = cluster.sharp_edges.as_slice() else {
        panic!("one sharp edge");
    };
    let SharpCarrier::Circle {
        center,
        axis,
        radius,
    } = sharp.carrier
    else {
        panic!("the foot is a circle: {:?}", sharp.carrier);
    };
    assert!((center - Point3::new(8.0, 12.25, 34.5)).length() <= 1e-9);
    assert!(axis.cross(Vec3::new(0.0, 0.0, 1.0)).length() <= 1e-12);
    assert!((radius - 14.25).abs() <= 1e-9);
    // The ends are where the foot circle crosses the two sides, over the
    // block: x = -0.5 at y = 12.25 + √(14.25² − 8.5²), and y = 5.5 at
    // x = 8 + √(14.25² − 6.75²).
    let ends = sharp.ends.expect("an arc between the two sides");
    let mut points: Vec<Point3> = ends
        .iter()
        .map(|&index| cluster.sharp_vertices[index].point)
        .collect();
    points.compact_sort_by(|a, b| a.x().total_cmp(&b.x()));
    let expected = [
        Point3::new(-0.5, 12.25 + (14.25_f64 * 14.25 - 8.5 * 8.5).sqrt(), 34.5),
        Point3::new(8.0 + (14.25_f64 * 14.25 - 6.75 * 6.75).sqrt(), 5.5, 34.5),
    ];
    for (point, want) in points.iter().zip(expected) {
        assert!((*point - want).length() <= 1e-9, "{point:?} vs {want:?}");
        assert!(on_carrier(sharp.carrier, *point) <= 1e-9);
    }

    for seed in [top, wall] {
        let from_support = recognize_blend_cluster(&topo, solid, seed).unwrap();
        assert_eq!(
            from_support.members, cluster.members,
            "seeded from a support"
        );
        assert_eq!(from_support.sharp_edges, cluster.sharp_edges);
    }
}

/// A filling bevel along a straight concave edge (a plane between a step's
/// floor and riser) is not read as a chamfer member: only bevels along a
/// concave circle (a boss foot) are, so nothing depends on this plane.
#[test]
fn planar_filling_bevel_is_not_a_chamfer_member() {
    let mut topo = Topology::new();
    let floor = make_box(&mut topo, 40.0, 20.0, 10.0).unwrap();
    let riser = make_box(&mut topo, 20.0, 20.0, 30.0).unwrap();
    let step = remus_operations::compound_ops::fuse_solids(&mut topo, &[floor, riser]).unwrap();
    remus_operations::heal::unify_faces_checked(&mut topo, step).unwrap();
    let corner: Vec<EdgeId> = solid_edges(&topo, step)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let a = edge_point(&topo, edge, 0.0);
            let b = edge_point(&topo, edge, 1.0);
            (a.x() - 20.0).abs() < 1e-9
                && (b.x() - 20.0).abs() < 1e-9
                && (a.z() - 10.0).abs() < 1e-9
                && (b.z() - 10.0).abs() < 1e-9
        })
        .collect();
    assert_eq!(corner.len(), 1, "the step's concave edge");
    let bevelled = remus_operations::blend_ops::chamfer_v2(&mut topo, step, &corner, 2.0, 2.0)
        .unwrap()
        .solid;
    let bevel = solid_faces(&topo, bevelled)
        .unwrap()
        .into_iter()
        .find(|&face| {
            topo.face(face)
                .unwrap()
                .effective_plane_normal()
                .is_some_and(|normal| normal.x().abs() > 0.1 && normal.z().abs() > 0.1)
        })
        .expect("the bevel plane");
    assert!(matches!(
        refusal(recognize_blend_cluster(&topo, bevelled, bevel)),
        BlendClusterError::NoDependentBlends { .. }
    ));
}

/// Review of #2159: a drafted flange is not a filling chamfer. A column of
/// radius 10 rises from a flange whose underside (`z = 0`) runs out to
/// r11 and whose rim tapers back to the column at `z = 1`: the taper is a
/// cone coaxial with the circle r10 at `z = 0` where the underside and the
/// column meet, both its rims 1 from that circle, and that circle lies in
/// the material. But the underside runs past the column there: extended to
/// that circle the two meet in a convex corner, and a re-chamfer of it
/// would cut a different profile. The cone is not a member, so nothing
/// depends on it.
#[test]
fn drafted_flange_is_not_a_chamfer_member() {
    let mut topo = Topology::new();
    let flange = make_cone(&mut topo, 11.0, 10.0, 1.0).unwrap();
    let column = make_cylinder(&mut topo, 10.0, 19.0).unwrap();
    remus_operations::transform::transform_solid(
        &mut topo,
        column,
        &remus_math::mat::Mat4::translation(0.0, 0.0, 1.0),
    )
    .unwrap();
    let body = remus_operations::compound_ops::fuse_solids(&mut topo, &[flange, column]).unwrap();
    remus_operations::heal::unify_faces_checked(&mut topo, body).unwrap();
    let taper = solid_faces(&topo, body)
        .unwrap()
        .into_iter()
        .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cone(_)))
        .expect("the taper");
    // Both rims of the taper lie 1 from the circle r10 at z = 0.
    let mut rims = 0;
    for edge in remus_topology::explorer::face_edges(&topo, taper).unwrap() {
        let EdgeCurve::Circle(circle) = topo.edge(edge).unwrap().curve() else {
            continue;
        };
        let (r, z) = (circle.radius(), circle.center().z());
        assert!(((r - 10.0).hypot(z) - 1.0).abs() <= 1e-12, "rim r{r} z{z}");
        rims += 1;
    }
    assert_eq!(rims, 2, "the taper's two rims");
    for seed in [taper, plane(&topo, body, Vec3::new(0.0, 0.0, -1.0), 0.0)] {
        assert!(matches!(
            refusal(recognize_blend_cluster(&topo, body, seed)),
            BlendClusterError::NoDependentBlends { .. }
        ));
    }
}

/// A 100 × 100 × 40 block with an r20 boss 80 high at its centre, the foot
/// ring bevelled with setbacks `setbacks`, then carried `lift` up the `z`
/// axis.
fn bevelled_foot(setbacks: (f64, f64), lift: f64) -> (Topology, SolidId, FaceId) {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 100.0, 100.0, 40.0).unwrap();
    let boss = make_cylinder(&mut topo, 20.0, 80.0).unwrap();
    remus_operations::transform::transform_solid(
        &mut topo,
        boss,
        &remus_math::mat::Mat4::translation(50.0, 50.0, 0.0),
    )
    .unwrap();
    let body = remus_operations::compound_ops::fuse_solids(&mut topo, &[block, boss]).unwrap();
    remus_operations::heal::unify_faces_checked(&mut topo, body).unwrap();
    let ring: Vec<EdgeId> = solid_edges(&topo, body)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(circle)
                if (circle.center().z() - 40.0).abs() < 1e-9
                    && (circle.radius() - 20.0).abs() < 1e-9)
        })
        .collect();
    assert!(!ring.is_empty());
    let solid =
        remus_operations::blend_ops::chamfer_v2(&mut topo, body, &ring, setbacks.0, setbacks.1)
            .unwrap()
            .solid;
    remus_operations::transform::transform_solid(
        &mut topo,
        solid,
        &remus_math::mat::Mat4::translation(0.0, 0.0, lift),
    )
    .unwrap();
    let cone = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cone(_)))
        .expect("the bevel");
    (topo, solid, cone)
}

/// Review of #2159: the setbacks of a chamfer stripe are compared to a
/// tolerance set by the stripe's size and the linear tolerance, never by
/// its distance from the origin. A foot bevel of setbacks 10 and 10 is a
/// concave chamfer band of setback 10 at the origin, 2e5 and 2e7 up the
/// axis; one of setbacks 10 and 11 is no chamfer anywhere (2e7 up, a
/// tolerance scaled by the coordinates, 2, read it as one setback). Past the
/// placement envelope, 1e8 up, neither is read.
#[test]
fn chamfer_setbacks_are_compared_at_the_stripes_scale() {
    for lift in [0.0, 2e5, 2e7] {
        let (topo, solid, cone) = bevelled_foot((10.0, 10.0), lift);
        let cluster = recognize_blend_cluster(&topo, solid, cone)
            .unwrap_or_else(|error| panic!("lift {lift}: {error:?}"));
        let [member] = cluster.members.as_slice() else {
            panic!("lift {lift}: one member, got {}", cluster.members.len());
        };
        assert_eq!(member.kind, BlendMemberKind::ChamferBand, "lift {lift}");
        assert_eq!(member.convexity, Convexity::Concave, "lift {lift}");
        assert!(
            (member.radius - 10.0).abs() <= 1e-6,
            "lift {lift}: {}",
            member.radius
        );

        let (topo, solid, cone) = bevelled_foot((10.0, 11.0), lift);
        assert!(
            matches!(
                refusal(recognize_blend_cluster(&topo, solid, cone)),
                BlendClusterError::NoDependentBlends { .. }
            ),
            "lift {lift}: an unequal bevel"
        );
    }
    // Past the placement envelope (re-check 5), neither is read.
    for setbacks in [(10.0, 10.0), (10.0, 11.0)] {
        let (topo, solid, cone) = bevelled_foot(setbacks, 1e8);
        let error = refusal(recognize_blend_cluster(&topo, solid, cone));
        assert!(outside_envelope(&error), "{setbacks:?}: {error:?}");
    }
}

/// The part: an r40 block from `z = −50` to `0`, bored r24 down to a
/// cone's foot at `z = 7 − 17√2`, with the frustum standing in the bore and
/// an R25 sphere's cap above `z = 24` on it, fused cap first so the sphere
/// is the lower face handle and the first support read; then carried `shift`
/// along `x`, and, when `wall_first`, the cone's outer wire turned so its
/// first edge is its rim on the bore wall. Returns the part, the cone, and
/// the cone's corners as `(r, z)` about the moved axis.
fn two_branch_cone(shift: f64, wall_first: bool) -> (Topology, SolidId, FaceId, Vec<(f64, f64)>) {
    use remus_math::mat::Mat4;
    use remus_operations::primitives::make_sphere;
    use remus_operations::transform::transform_solid;

    let mut topo = Topology::new();
    let foot = 7.0 - 17.0 * 2f64.sqrt();
    let sphere = make_sphere(&mut topo, 25.0, 16).unwrap();
    let lid = make_box(&mut topo, 60.0, 60.0, 10.0).unwrap();
    transform_solid(&mut topo, lid, &Mat4::translation(-30.0, -30.0, 24.0)).unwrap();
    let cap = boolean(&mut topo, BooleanOp::Intersect, sphere, lid).unwrap();
    let frustum = make_cone(&mut topo, 24.0, 7.0, 24.0 - foot).unwrap();
    transform_solid(&mut topo, frustum, &Mat4::translation(0.0, 0.0, foot)).unwrap();
    let outer = make_cylinder(&mut topo, 40.0, 50.0).unwrap();
    transform_solid(&mut topo, outer, &Mat4::translation(0.0, 0.0, -50.0)).unwrap();
    let bore = make_cylinder(&mut topo, 24.0, 10.0 - foot).unwrap();
    transform_solid(&mut topo, bore, &Mat4::translation(0.0, 0.0, foot)).unwrap();
    let block = boolean(&mut topo, BooleanOp::Cut, outer, bore).unwrap();
    let joined = remus_operations::compound_ops::fuse_solids(&mut topo, &[frustum, block]).unwrap();
    let fused = boolean(&mut topo, BooleanOp::Fuse, cap, joined).unwrap();
    remus_operations::heal::unify_faces_checked(&mut topo, fused).unwrap();
    if shift != 0.0 {
        transform_solid(&mut topo, fused, &Mat4::translation(shift, 0.0, 0.0)).unwrap();
    }
    let of = |topo: &Topology, body: SolidId, kind: &str| -> Vec<FaceId> {
        solid_faces(topo, body)
            .unwrap()
            .into_iter()
            .filter(|&face| topo.face(face).unwrap().surface().type_tag() == kind)
            .collect()
    };
    let mut faces = solid_faces(&topo, fused).unwrap();
    if wall_first {
        let [cone] = of(&topo, fused, "cone")[..] else {
            panic!("one cone");
        };
        let walls: Vec<FaceId> = of(&topo, fused, "cylinder")
            .into_iter()
            .filter(|&face| topo.face(face).unwrap().is_reversed())
            .collect();
        let wall_edges = face_edges(&topo, walls[0]).unwrap();
        let data = topo.face(cone).unwrap().clone();
        let mut edges = topo.wire(data.outer_wire()).unwrap().edges().to_vec();
        let first = edges
            .iter()
            .position(|oriented| wall_edges.contains(&oriented.edge()))
            .expect("the cone's rim on the bore wall");
        edges.rotate_left(first);
        let wire = topo.add_wire(remus_topology::wire::Wire::new(edges, true).unwrap());
        let inner = data.inner_wires().to_vec();
        let surface = data.surface().clone();
        let turned = topo.add_face(if data.is_reversed() {
            remus_topology::face::Face::new_reversed(wire, inner, surface)
        } else {
            remus_topology::face::Face::new(wire, inner, surface)
        });
        for face in &mut faces {
            if *face == cone {
                *face = turned;
            }
        }
    }
    // The boolean lists the sphere last; copy the body from a shell that
    // lists it first, so the copy's sphere is the lower face handle.
    faces.compact_sort_by_key(|&face| topo.face(face).unwrap().surface().type_tag() != "sphere");
    let shell = topo.add_shell(remus_topology::shell::Shell::new(faces).unwrap());
    let listed = topo.add_solid(remus_topology::solid::Solid::new(shell, vec![]));
    let body = remus_operations::copy::copy_solid(&mut topo, listed).unwrap();
    assert!(
        remus_operations::validate::validate_solid(&topo, body)
            .unwrap()
            .is_valid(),
        "shift {shift}, wall first {wall_first}"
    );
    let [sphere] = of(&topo, body, "sphere")[..] else {
        panic!("one sphere cap");
    };
    let [wall] = of(&topo, body, "cylinder")
        .into_iter()
        .filter(|&face| topo.face(face).unwrap().is_reversed())
        .collect::<Vec<_>>()[..]
    else {
        panic!("one bore wall");
    };
    assert!(sphere.index() < wall.index(), "the sphere is read first");
    let [cone] = of(&topo, body, "cone")[..] else {
        panic!("one cone");
    };
    if wall_first {
        let wire = topo.face(cone).unwrap().outer_wire();
        let lead = topo.wire(wire).unwrap().edges()[0].edge();
        assert!(
            face_edges(&topo, wall).unwrap().contains(&lead),
            "the cone's wire starts on the bore wall"
        );
    }
    let corners = face_vertices(&topo, cone)
        .unwrap()
        .into_iter()
        .map(|vertex| {
            let point = topo.vertex(vertex).unwrap().point();
            ((point.x() - shift).hypot(point.y()), point.z())
        })
        .collect();
    (topo, body, cone, corners)
}

/// Re-checks of #2159: a sphere and a coaxial cylinder meet in two circles.
/// A cone between an outward R25 sphere cap and an inward R24 bore wall,
/// with contacts at `(r, z) = (7, 24)` on the sphere and `(24, 7 − 17√2)` on
/// the wall, lies `17√2` from both contacts' circle `z = +7` but `35.36` and
/// `10.04` from `z = −7`, which is the branch nearest the wall contact.
/// Read from the sphere contact it looks like a chamfer of `z = +7`; read
/// from the wall contact (as assembly may), its sharp edge is `z = −7`. The
/// contacts name different branches, so the stripe is not read.
///
/// Second re-check: carried `2e8` along `x`, with the cone's wire starting
/// on the bore wall, the two circles (14 apart) were one section to a
/// comparison within `1e-7` of the coordinates (20 there), so the stripe was
/// read with a setback from `z = +7` and assembled from `z = −7`. Branches
/// are now told apart by index in the stripe's local frame, never by a
/// distance that grows with placement.
#[test]
fn a_cone_between_two_section_branches_is_not_a_chamfer() {
    let foot = 7.0 - 17.0 * 2f64.sqrt();
    for (shift, wall_first) in [
        (0.0, false),
        (2e5, false),
        (2e5, true),
        (2e8, false),
        (2e8, true),
    ] {
        let (topo, body, cone, corners) = two_branch_cone(shift, wall_first);
        // The cone's corners lie on its rims: r7 at z24 on the sphere, r24
        // at the foot on the bore wall.
        let near = if shift == 0.0 { 1e-9 } else { 1e-6 };
        let mut rims = [0, 0];
        for (r, z) in corners {
            if (r - 7.0).abs() < near && (z - 24.0).abs() < near {
                rims[0] += 1;
            } else if (r - 24.0).abs() < near && (z - foot).abs() < near {
                rims[1] += 1;
            } else {
                panic!("a cone corner off its rims: r{r} z{z}");
            }
        }
        assert!(rims[0] > 0 && rims[1] > 0, "{rims:?}");
        match recognize_blend_cluster(&topo, body, cone) {
            Err(OperationsError::BlendCluster(BlendClusterError::NoDependentBlends { .. })) => {}
            // Past the placement envelope (re-check 5) nothing is read.
            Err(OperationsError::BlendCluster(error))
                if shift > 1e6 && outside_envelope(&error) => {}
            Err(other) => panic!("shift {shift}: expected no dependent blends, got {other}"),
            Ok(cluster) => panic!(
                "shift {shift}, wall first {wall_first}: the cone read as a chamfer: {:?}",
                cluster
                    .members
                    .iter()
                    .map(|member| (member.kind, member.convexity, member.radius, &member.sharp))
                    .collect::<Vec<_>>()
            ),
        }
    }
}

/// Re-check 2 of #2159: a foot bevel of setbacks 3 and 3.0078125 is no
/// chamfer, also when the boss wall's carrier stores its origin `2⁴⁰` up its
/// axis (the same carrier; strict validation passes). An allowance for
/// rounding scaled by that origin (0.0156) read it as one setback, and the
/// group resize rebuilt it with two equal setbacks of 3; read in the
/// stripe's local frame the setbacks differ by 2600 tolerances.
#[test]
fn an_unequal_bevel_is_not_read_through_a_far_carrier_origin() {
    use remus_math::surfaces::CylindricalSurface;

    let (mut topo, solid, cone) = bevelled_foot((3.0, 3.007_812_5), 0.0);
    let [wall] = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)))
        .collect::<Vec<_>>()[..]
    else {
        panic!("one boss wall");
    };
    let FaceSurface::Cylinder(carrier) = topo.face(wall).unwrap().surface().clone() else {
        unreachable!()
    };
    let origin = carrier.origin() + Vec3::new(0.0, 0.0, 2f64.powi(40));
    let moved = CylindricalSurface::with_ref_dir(
        origin,
        carrier.axis(),
        carrier.radius(),
        carrier.x_axis(),
    )
    .unwrap();
    topo.face_mut(wall)
        .unwrap()
        .set_surface(FaceSurface::Cylinder(moved));
    assert!(
        remus_operations::validate::validate_solid(&topo, solid)
            .unwrap()
            .is_valid()
    );
    // Since re-check 5 a carrier origin past the placement envelope is not
    // read at all.
    let error = refusal(recognize_blend_cluster(&topo, solid, cone));
    assert!(outside_envelope(&error), "{error:?}");
    if let Ok(Some(edit)) =
        remus_operations::blend_cluster::resize_cylinder_through_group(&mut topo, solid, wall, 21.0)
    {
        panic!("the group route rebuilt an unequal bevel: {:?}", edit.solid);
    }
}

/// An R20 cylinder 30 high with an exact 1 mm convex rim chamfer, placed at
/// `place`, turned so its axis is `(0.6, 0.8, 0)` and its carrier origin
/// then moved `far` along that axis (the same carrier, stored far from the
/// part; strict validation passes). Returns the part, its chamfer, and how
/// far off the turned carrier's axis the moved origin was stored.
fn far_origin_rim_chamfer(place: Vec3, far: f64) -> (Topology, SolidId, FaceId, f64) {
    use remus_math::surfaces::CylindricalSurface;

    let mut topo = Topology::new();
    let body = make_cylinder(&mut topo, 20.0, 30.0).unwrap();
    remus_operations::transform::transform_solid(
        &mut topo,
        body,
        &remus_math::mat::Mat4::translation(place.x(), place.y(), place.z()),
    )
    .unwrap();
    let top = place.z() + 30.0;
    let rim: Vec<EdgeId> = solid_edges(&topo, body)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(circle)
                if (circle.center().z() - top).abs() < 1e-9)
        })
        .collect();
    assert!(!rim.is_empty(), "the top rim");
    let body = remus_operations::blend_ops::chamfer_v2(&mut topo, body, &rim, 1.0, 1.0)
        .unwrap()
        .solid;
    // x → (0.8, −0.6, 0), y → (0, 0, −1), z → (0.6, 0.8, 0): exact.
    let turn = remus_math::mat::Mat4([
        [0.8, 0.0, 0.6, 0.0],
        [-0.6, 0.0, 0.8, 0.0],
        [0.0, -1.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]);
    remus_operations::transform::transform_solid(&mut topo, body, &turn).unwrap();
    let wall = solid_faces(&topo, body)
        .unwrap()
        .into_iter()
        .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)))
        .expect("the wall");
    let FaceSurface::Cylinder(carrier) = topo.face(wall).unwrap().surface().clone() else {
        unreachable!()
    };
    let axis = carrier.axis();
    let shift = axis * far;
    let origin = carrier.origin() + shift;
    // `origin − shift` is exact (Sterbenz), and so is `shift` (a power of
    // two), so this is the stored origin's true distance off the axis.
    let error = (origin - shift) - carrier.origin();
    let off = (error - axis * error.dot(axis)).length();
    let moved = CylindricalSurface::with_ref_dir(origin, axis, 20.0, carrier.x_axis()).unwrap();
    topo.face_mut(wall)
        .unwrap()
        .set_surface(FaceSurface::Cylinder(moved));
    assert!(
        remus_operations::validate::validate_solid(&topo, body)
            .unwrap()
            .is_valid()
    );
    let chamfer = solid_faces(&topo, body)
        .unwrap()
        .into_iter()
        .find(|&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cone(_)))
        .expect("the chamfer");
    (topo, body, chamfer, off)
}

/// Re-checks of #2159: a rim chamfer whose cylinder carrier is stored with
/// its origin far along its axis is read in the chamfer's local frame (the
/// origin slid back along the axis in double-double arithmetic), so no
/// distance cancels the far origin. With the origin `2¹⁷` along the axis
/// (inside the placement envelope) and the part placed at `(0, −0.9, 0)`
/// (turned to `(0, 0, 0.9)`), the moved origin is exactly on the axis and
/// the chamfer is read to the setback within `1e-9`. With the origin `2³³`
/// along it (re-check 5) the carrier lies past the envelope and the part
/// is not read, whether or not the moved origin was rounded off the axis.
#[test]
fn a_rim_chamfer_on_a_cylinder_with_a_far_origin() {
    let (topo, body, chamfer, off) =
        far_origin_rim_chamfer(Vec3::new(0.0, -0.9, 0.0), 2f64.powi(17));
    assert!(off == 0.0, "the moved origin is exact: {off}");
    let cluster = recognize_blend_cluster(&topo, body, chamfer).unwrap();
    let [member] = cluster.members.as_slice() else {
        panic!("one member, got {}", cluster.members.len());
    };
    assert_eq!(member.kind, BlendMemberKind::ChamferBand);
    assert_eq!(member.convexity, Convexity::Convex);
    assert!((member.radius - 1.0).abs() <= 1e-9, "{}", member.radius);

    for place in [Vec3::new(0.0, -0.9, 0.0), Vec3::new(1.3, -2.7, 0.9)] {
        let (topo, body, chamfer, _) = far_origin_rim_chamfer(place, 2f64.powi(33));
        let error = refusal(recognize_blend_cluster(&topo, body, chamfer));
        assert!(outside_envelope(&error), "{place:?}: {error:?}");
    }
}

/// A lens: R20 cylinders 10 high about the `z` axis and about `x = 10`,
/// intersected, its upper convex seam (at `x = 5`, `y = √375`) cut off flat
/// at `y = 19.1`, an equal-setback chamfer of that seam. When `skew`, the
/// second wall's carrier axis is tilted to `(0, −9e−10, 1)` (normalised) about
/// its foot `(10, 0, 0)`: the same wall to 9e-9 over its height (strict
/// validation passes), but no longer parallel to the first. Returns the
/// part and the chamfer.
fn lens_chamfer(skew: bool) -> (Topology, SolidId, FaceId) {
    use remus_math::surfaces::CylindricalSurface;

    let mut topo = Topology::new();
    let first = make_cylinder(&mut topo, 20.0, 10.0).unwrap();
    let second = make_cylinder(&mut topo, 20.0, 10.0).unwrap();
    remus_operations::transform::transform_solid(
        &mut topo,
        second,
        &remus_math::mat::Mat4::translation(10.0, 0.0, 0.0),
    )
    .unwrap();
    let lens = boolean(&mut topo, BooleanOp::Intersect, first, second).unwrap();
    let cutter = make_box(&mut topo, 100.0, 40.0, 12.0).unwrap();
    remus_operations::transform::transform_solid(
        &mut topo,
        cutter,
        &remus_math::mat::Mat4::translation(-50.0, 19.1, -1.0),
    )
    .unwrap();
    let body = boolean(&mut topo, BooleanOp::Cut, lens, cutter).unwrap();
    if skew {
        let wall = solid_faces(&topo, body)
            .unwrap()
            .into_iter()
            .find(|&face| {
                matches!(topo.face(face).unwrap().surface(),
                    FaceSurface::Cylinder(carrier) if (carrier.origin().x() - 10.0).abs() < 1e-9)
            })
            .expect("the second wall");
        let FaceSurface::Cylinder(carrier) = topo.face(wall).unwrap().surface().clone() else {
            unreachable!()
        };
        let tilt = Vec3::new(0.0, -9e-10, 1.0);
        let moved = CylindricalSurface::with_ref_dir(
            carrier.origin(),
            tilt * (1.0 / tilt.length()),
            carrier.radius(),
            carrier.x_axis(),
        )
        .unwrap();
        topo.face_mut(wall)
            .unwrap()
            .set_surface(FaceSurface::Cylinder(moved));
        assert!(
            remus_operations::validate::validate_solid(&topo, body)
                .unwrap()
                .is_valid()
        );
    }
    // The cut face keeps the cutter's carrier, reversed.
    let chamfer = plane(&topo, body, Vec3::new(0.0, -1.0, 0.0), -19.1);
    (topo, body, chamfer)
}

/// Re-check 3 of #2159: the lens's flat cut is a convex chamfer of its
/// seam, read with the setback from the closed-form section of the two
/// walls. With the second wall's axis tilted 9e-10 the walls meet in no
/// line; a `1e-9` parallel test read them as parallel, and a point named
/// different branches of the section in different local frames, so
/// assembly could restore a line 38 off. Only axes parallel to rounding
/// have a certified section: the tilted pair is not read.
#[test]
fn a_chamfer_between_skew_cylinders_is_not_read() {
    let (topo, body, chamfer) = lens_chamfer(false);
    let cluster = recognize_blend_cluster(&topo, body, chamfer).unwrap();
    let [member] = cluster.members.as_slice() else {
        panic!("one member, got {}", cluster.members.len());
    };
    assert_eq!(member.kind, BlendMemberKind::ChamferBand);
    assert_eq!(member.convexity, Convexity::Convex);
    // The seam at (5, √375); the cut meets the walls at x = 5 ± (√(400 − 19.1²) − 5).
    let contact = (400.0 - 19.1f64 * 19.1).sqrt();
    let setback = (contact - 5.0).hypot(375f64.sqrt() - 19.1);
    assert!((member.radius - setback).abs() <= 1e-9, "{}", member.radius);

    let (topo, body, chamfer) = lens_chamfer(true);
    assert!(
        matches!(
            refusal(recognize_blend_cluster(&topo, body, chamfer)),
            BlendClusterError::NoDependentBlends { .. }
        ),
        "a chamfer between skew walls"
    );
}

/// Re-check 3 of #2159: the R20 boss foot bevelled with setbacks 3 and
/// `3 − 2⁻¹³`, carried so the block top lies at `z = −2⁴⁰`, is no chamfer.
/// Stored as `(0, 0, 1)·p = −2⁴⁰` it was refused; stored as the same plane
/// `(0, 0, 1.9)·p = −1.9·2⁴⁰` its normalisation rounded the offset by
/// `2⁻¹³`, exactly the setbacks' difference, and the bevel was read as one
/// setback. The normalisation's rounding is carried in the bound, which
/// then certifies no setback against that plane: refused either way.
#[test]
fn an_unequal_bevel_is_not_read_through_a_normalised_plane() {
    let far = 2f64.powi(40);
    for scale in [1.0, 1.9] {
        let (mut topo, solid, cone) = bevelled_foot((3.0, 3.0 - 2f64.powi(-13)), -far - 40.0);
        let top = plane(&topo, solid, Vec3::new(0.0, 0.0, 1.0), -far);
        topo.face_mut(top).unwrap().set_surface(FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, scale),
            d: -scale * far,
        });
        // Since re-check 5 the part lies past the placement envelope.
        let error = refusal(recognize_blend_cluster(&topo, solid, cone));
        assert!(outside_envelope(&error), "normal scale {scale}: {error:?}");
    }
}

/// A 1 × 10 × 200 box with R0.1 rounds on the two edges along `z` that
/// bound its 1-wide face `y = 0`, carried `shift` along `x`. Returns the
/// part and that face.
fn narrow_face_rounds(shift: f64) -> (Topology, SolidId, FaceId) {
    narrow_face_rounds_at(200.0, Vec3::new(shift, 0.0, 0.0))
}

/// [`narrow_face_rounds`] of a box `height` tall, carried by `offset`.
fn narrow_face_rounds_at(height: f64, offset: Vec3) -> (Topology, SolidId, FaceId) {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 1.0, 10.0, height).unwrap();
    let edges: Vec<EdgeId> = solid_edges(&topo, block)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let (a, b) = (edge_point(&topo, edge, 0.0), edge_point(&topo, edge, 1.0));
            a.y().abs() < 1e-9 && b.y().abs() < 1e-9 && (a.z() - b.z()).abs() > 100.0
        })
        .collect();
    assert_eq!(edges.len(), 2, "the two long edges of the narrow face");
    let solid = fillet_cascade(&mut topo, block, &edges, 0.1).unwrap().solid;
    remus_operations::transform::transform_solid(
        &mut topo,
        solid,
        &remus_math::mat::Mat4::translation(offset.x(), offset.y(), offset.z()),
    )
    .unwrap();
    let face = plane(&topo, solid, Vec3::new(0.0, -1.0, 0.0), -offset.y());
    (topo, solid, face)
}

/// Re-check 4 of #2159: assembly welds predicted sharp vertices within a
/// radius that grows with placement (20 at `x = 2e7`). Two rounds 1 apart
/// on a narrow face then had their sharp ends welded: two distinct sharp
/// edges sharing both end vertices, which a check of the surviving
/// vertices alone (200 apart) could not see. A weld now joins only
/// predictions within the linear tolerance and their rounding; nearer than
/// the weld radius but farther than that, assembly refuses.
///
/// #2164: the weld radius is set by the rounds, never the placement,
/// so the same part reads the same four distinct corners at the origin and
/// carried 1e3, 1e6 and 2e7 along `x` (before, 2e7 out it was refused).
#[test]
fn sharp_vertices_of_one_face_are_never_welded() {
    let corners = |shift: f64| {
        [
            Point3::new(shift, 0.0, 0.0),
            Point3::new(shift + 1.0, 0.0, 0.0),
            Point3::new(shift, 0.0, 200.0),
            Point3::new(shift + 1.0, 0.0, 200.0),
        ]
    };
    for shift in [0.0, 1e3, 1e6, 2e7] {
        let (topo, solid, face) = narrow_face_rounds(shift);
        match recognize_blend_cluster(&topo, solid, face) {
            Ok(cluster) => {
                assert_eq!(cluster.members.len(), 2, "shift {shift}");
                assert_eq!(
                    cluster.sharp_vertices.len(),
                    4,
                    "shift {shift}: vertices welded"
                );
                for corner in corners(shift) {
                    assert!(
                        cluster
                            .sharp_vertices
                            .iter()
                            .any(|vertex| (vertex.point - corner).length() <= 1e-6),
                        "shift {shift}: no sharp vertex at {corner:?}"
                    );
                }
                for edge in &cluster.sharp_edges {
                    let [a, b] = edge.ends.expect("a line has two ends");
                    assert_ne!(a, b, "shift {shift}");
                }
                let mut ends: Vec<[usize; 2]> = cluster
                    .sharp_edges
                    .iter()
                    .map(|edge| {
                        let [a, b] = edge.ends.unwrap();
                        [a.min(b), a.max(b)]
                    })
                    .collect();
                ends.compact_sort_unstable();
                ends.dedup();
                assert_eq!(
                    ends.len(),
                    2,
                    "shift {shift}: two sharp edges share their ends"
                );
            }
            Err(error) => panic!("shift {shift}: refused {error:?}"),
        }
    }
}

/// Whether `error` is the placement envelope's refusal (re-check 5 of
/// #2159): a solid storing a coordinate, offset or radius past it, or a
/// normal or axis not of a length in `[0.5, 2]`, is not read.
fn outside_envelope(error: &BlendClusterError) -> bool {
    matches!(error, BlendClusterError::NoSharpForm { kind: RefusalKind::Unsupported, reason, .. }
        if reason.contains("placement envelope"))
}

/// A 1e6 × 1e6 × 2²⁴ block whose vertical edge at `x = 1e6, y = 0` is
/// chamfered 128, carried `2⁴⁰` down `z`, its bottom plane stored as
/// `(0, 0, −1.9)·p = 1.9·2⁴⁰`. Returns the part and the chamfer.
fn far_chamfered_block() -> (Topology, SolidId, FaceId) {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 1e6, 1e6, 2f64.powi(24)).unwrap();
    let edge = solid_edges(&topo, block)
        .unwrap()
        .into_iter()
        .find(|&edge| {
            let (a, b) = (edge_point(&topo, edge, 0.0), edge_point(&topo, edge, 1.0));
            [a, b]
                .iter()
                .all(|p| (p.x() - 1e6).abs() < 1e-6 && p.y().abs() < 1e-6)
        })
        .expect("the vertical edge at x = 1e6, y = 0");
    let solid = remus_operations::blend_ops::chamfer_v2(&mut topo, block, &[edge], 128.0, 128.0)
        .unwrap()
        .solid;
    let far = 2f64.powi(40);
    remus_operations::transform::transform_solid(
        &mut topo,
        solid,
        &remus_math::mat::Mat4::translation(0.0, 0.0, -far),
    )
    .unwrap();
    let bottom = plane(&topo, solid, Vec3::new(0.0, 0.0, -1.0), far);
    topo.face_mut(bottom)
        .unwrap()
        .set_surface(FaceSurface::Plane {
            normal: Vec3::new(0.0, 0.0, -1.9),
            d: 1.9 * far,
        });
    let chamfer = solid_faces(&topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| {
            matches!(topo.face(face).unwrap().surface(), FaceSurface::Plane { normal, .. }
                if normal.x().abs() > 0.1 && normal.y().abs() > 0.1)
        })
        .expect("the chamfer");
    (topo, solid, chamfer)
}

/// Re-check 5 of #2159, finding 1: assembly met the chamfer's sharp edge
/// with the bottom plane through its world-frame carrier, whose
/// normalisation (`1.9` stored, `2⁴⁰` out) rounds by `2⁻¹²`, with no bound
/// on it. Removal validated and restored the corner `2⁻¹²` below the
/// exact bottom plane. The part lies outside the placement envelope and is
/// refused before anything is read; were it read, the restored corner
/// would have to lie on the bottom plane.
#[test]
fn a_far_chamfer_is_refused_by_the_envelope() {
    let (mut topo, solid, chamfer) = far_chamfered_block();
    match recognize_blend_cluster(&topo, solid, chamfer) {
        Err(OperationsError::BlendCluster(error)) => {
            assert!(outside_envelope(&error), "{error:?}");
        }
        Err(other) => panic!("expected the envelope's refusal, got {other}"),
        Ok(cluster) => {
            let far = 2f64.powi(40);
            let restored =
                remus_operations::blend_cluster::remove_blend_cluster(&mut topo, solid, &cluster)
                    .unwrap();
            let below = solid_vertices(&topo, restored.solid)
                .unwrap()
                .into_iter()
                .map(|vertex| topo.vertex(vertex).unwrap().point().z() + far)
                .filter(|offset| offset.abs() < 1.0)
                .map(f64::abs)
                .fold(0.0, f64::max);
            panic!(
                "read outside the envelope; the restored bottom corners are {below} off the bottom plane"
            );
        }
    }
}

/// Re-check 5 of #2159, finding 2: the narrow face's rounds on a box 2³⁰
/// tall carried `2⁴⁷` up `z`. The join allowance there (64 roundings of
/// the coordinates) passed 2, so the sharp ends 1 apart were joined and
/// the two sharp edges shared both end vertices. The part lies outside the
/// placement envelope and is refused.
#[test]
fn far_narrow_face_rounds_are_refused_by_the_envelope() {
    let (topo, solid, face) =
        narrow_face_rounds_at(2f64.powi(30), Vec3::new(0.0, 0.0, 2f64.powi(47)));
    match recognize_blend_cluster(&topo, solid, face) {
        Err(OperationsError::BlendCluster(error)) => {
            assert!(outside_envelope(&error), "{error:?}");
        }
        Err(other) => panic!("expected the envelope's refusal, got {other}"),
        Ok(cluster) => {
            let shared = cluster.sharp_edges.windows(2).any(|pair| {
                let ends = |edge: &remus_operations::blend_cluster::SharpEdge| {
                    let [a, b] = edge.ends.unwrap();
                    [a.min(b), a.max(b)]
                };
                ends(&pair[0]) == ends(&pair[1])
            });
            panic!(
                "read outside the envelope with {} sharp vertices (edges sharing both ends: {shared})",
                cluster.sharp_vertices.len()
            );
        }
    }
}

/// A 40 x 36 x 12 block with an R9.25 boss as tall as it standing `out`
/// past its `x = 0` side, both seams rounded at `round`: the sharp body, the
/// rounded one, the boss wall left outside the block and the two rounds.
///
/// That wall is one cylinder strip under a half turn, tangent along both
/// its rulings to the rounds, exactly as a band is tangent to its supports.
fn boss_through_a_side(out: f64, round: f64) -> (Topology, SolidId, SolidId, FaceId, Vec<FaceId>) {
    let radius = 9.25;
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 40.0, 36.0, 12.0).unwrap();
    let boss = make_cylinder(&mut topo, radius, 12.0).unwrap();
    remus_operations::transform::transform_solid(
        &mut topo,
        boss,
        &remus_math::mat::Mat4::translation(radius - out, 18.0, 0.0),
    )
    .unwrap();
    let body = boolean(&mut topo, BooleanOp::Fuse, block, boss).unwrap();
    let half = radius.mul_add(radius, -(radius - out).powi(2)).sqrt();
    let p = Point3::new;
    let seams =
        [18.0 - half, 18.0 + half].map(|y| find_edge(&topo, body, p(0.0, y, 0.0), p(0.0, y, 12.0)));
    let rounded = fillet_cascade(&mut topo, body, &seams, round)
        .unwrap()
        .solid;
    let cylinders = |wanted: f64| -> Vec<FaceId> {
        solid_faces(&topo, rounded)
            .unwrap()
            .into_iter()
            .filter(|&face| {
                matches!(topo.face(face).unwrap().surface(),
                    FaceSurface::Cylinder(c) if (c.radius() - wanted).abs() < 1e-9)
            })
            .collect()
    };
    let (walls, rounds) = (cylinders(radius), cylinders(round));
    assert_eq!((walls.len(), rounds.len()), (1, 2), "one strip, two rounds");
    (topo, body, rounded, walls[0], rounds)
}

/// A boss wall between two seam rounds is a support, not a band.
///
/// The strip reads as rolling on both rounds (each is tangent to it along a
/// ruling, at the wall's own radius from its axis), and the rounds read as
/// rolling on the strip, so recognition took the strip for a third band
/// with no support of its own and refused the group: "no band ends at the
/// corner, so its sharp vertex is unknown". The two rounds' carriers never
/// meet, so the strip rounded no edge of theirs.
#[test]
fn a_boss_wall_between_two_seam_rounds_is_a_support() {
    let (topo, body, rounded, strip, rounds) = boss_through_a_side(4.0, 1.5);
    for &seed in &rounds {
        let group = recognize_blend_cluster(&topo, rounded, seed).unwrap();
        assert!(group.seed_is_member);
        assert_eq!(group.members.len(), 1);
        assert_eq!(group.members[0].faces, vec![seed]);
        assert_eq!(group.members[0].convexity, Convexity::Concave);
        assert!(group.supports.contains(&strip), "the wall is a support");
        assert_sharp_matches(&group, &topo, &topo, body);
    }
    // From the wall, both rounds: it carries them, and is not one of them.
    let group = recognize_blend_cluster(&topo, rounded, strip).unwrap();
    assert!(!group.seed_is_member);
    assert_eq!(group.members.len(), 2);
    assert!(group.member_of(strip).is_none());
    assert_sharp_matches(&group, &topo, &topo, body);
}

/// The same strip with the rounds' carriers stored far along their axes is
/// still read where the strip is.
#[test]
fn a_boss_wall_between_rounds_stored_far_along_their_axes_is_a_support() {
    let (mut topo, body, rounded, strip, rounds) = boss_through_a_side(4.0, 1.5);
    for &round in &rounds {
        let FaceSurface::Cylinder(stored) = topo.face(round).unwrap().surface().clone() else {
            panic!("a round is a cylinder");
        };
        let moved = remus_math::surfaces::CylindricalSurface::new(
            stored.origin() + stored.axis() * 1.0e6,
            stored.axis(),
            stored.radius(),
        )
        .unwrap();
        topo.face_mut(round)
            .unwrap()
            .set_surface(FaceSurface::Cylinder(moved));
    }
    let group = recognize_blend_cluster(&topo, rounded, strip).unwrap();
    assert_eq!(group.members.len(), 2);
    assert!(group.member_of(strip).is_none());
    assert_sharp_matches(&group, &topo, &topo, body);
}

/// A strip narrow enough that its rounds' carriers cross keeps its old
/// reading: it could be the round of the edge they cross in, so the group
/// is refused as before rather than guessed.
#[test]
fn a_strip_whose_rounds_cross_is_not_called_a_support() {
    let (topo, _, rounded, strip, rounds) = boss_through_a_side(0.08, 1.5);
    for seed in rounds.into_iter().chain([strip]) {
        let error = refusal(recognize_blend_cluster(&topo, rounded, seed));
        assert!(
            matches!(error, BlendClusterError::NoSharpForm { .. }),
            "{error}"
        );
    }
}

/// How far the boss of [`boss_through_a_side`] must stand out for its two
/// rounds' cylinders to be `gap` apart (crossing when negative).
fn out_for_round_gap(gap: f64, round: f64) -> f64 {
    let reach = 9.25 + round;
    let half = round + 0.5 * gap;
    reach - reach.mul_add(reach, -half * half).sqrt()
}

/// Measured gap between the two rounds' stored cylinders.
fn round_gap(topo: &Topology, rounds: &[FaceId]) -> f64 {
    let [a, b] = [rounds[0], rounds[1]].map(|face| {
        let FaceSurface::Cylinder(cylinder) = topo.face(face).unwrap().surface().clone() else {
            panic!("a round is a cylinder");
        };
        cylinder
    });
    let between = b.origin() - a.origin();
    (between - a.axis() * between.dot(a.axis())).length() - a.radius() - b.radius()
}

fn strip_is_a_support(topo: &Topology, rounded: SolidId, strip: FaceId) -> bool {
    match recognize_blend_cluster(topo, rounded, strip) {
        Ok(group) => {
            assert_eq!(group.members.len(), 2);
            assert!(group.member_of(strip).is_none());
            true
        }
        Err(OperationsError::BlendCluster(BlendClusterError::NoSharpForm { .. })) => false,
        Err(other) => panic!("unexpected refusal: {other}"),
    }
}

/// The strip is a support only when its rounds are certainly clear of each
/// other. Each round is proven tangent to the strip only to the strip's
/// exact-form tolerance, so rounds a few tenths of a micron apart as stored
/// may cross as built: a strip between them keeps its refusal, and so does
/// one whose rounds cross as built and are stored a little apart. Review
/// of the first version found both read as supports (the margin was the
/// rounds' own tolerance alone), and the answer changing with the part's
/// place.
#[test]
fn a_strip_whose_rounds_are_not_certainly_clear_keeps_its_refusal() {
    for gap in [1.7e-7, 1.0e-6] {
        let (topo, _, rounded, strip, rounds) =
            boss_through_a_side(out_for_round_gap(gap, 1.5), 1.5);
        let measured = round_gap(&topo, &rounds);
        assert!(
            (measured - gap).abs() < 1e-9,
            "built {measured:e} for {gap:e}"
        );
        assert!(!strip_is_a_support(&topo, rounded, strip), "gap {gap:e}");
    }

    // Rounds that cross by 1e-8 as built, each stored 9e-8 farther out: the
    // trims are the same, and the stored cylinders are 1.7e-7 apart.
    let (mut topo, _, rounded, strip, rounds) =
        boss_through_a_side(out_for_round_gap(-1.0e-8, 1.5), 1.5);
    assert!(round_gap(&topo, &rounds) < 0.0);
    assert!(!strip_is_a_support(&topo, rounded, strip), "crossing");
    for &round in &rounds {
        let FaceSurface::Cylinder(stored) = topo.face(round).unwrap().surface().clone() else {
            panic!("a round is a cylinder");
        };
        let outward = if stored.origin().y() > 18.0 {
            9.0e-8
        } else {
            -9.0e-8
        };
        let moved = remus_math::surfaces::CylindricalSurface::new(
            stored.origin() + Vec3::new(0.0, outward, 0.0),
            stored.axis(),
            stored.radius(),
        )
        .unwrap();
        topo.face_mut(round)
            .unwrap()
            .set_surface(FaceSurface::Cylinder(moved));
    }
    let stored = round_gap(&topo, &rounds);
    assert!((stored - 1.7e-7).abs() < 1e-9, "stored {stored:e}");
    assert!(!strip_is_a_support(&topo, rounded, strip), "stored apart");
}

/// The strip reads the same wherever the part lies: refused beside rounds
/// 1.51e-7 apart, a support beside rounds a tenth of a millimetre apart, at
/// the origin and 2e7 out along the block.
#[test]
fn a_strip_reads_the_same_wherever_the_part_lies() {
    for (gap, support) in [(1.51e-7, false), (1.0e-4, true)] {
        let (mut topo, _, rounded, strip, _) =
            boss_through_a_side(out_for_round_gap(gap, 1.5), 1.5);
        assert_eq!(
            strip_is_a_support(&topo, rounded, strip),
            support,
            "gap {gap:e} at the origin"
        );
        remus_operations::transform::transform_solid(
            &mut topo,
            rounded,
            &remus_math::mat::Mat4::translation(2.0e7, 0.0, 0.0),
        )
        .unwrap();
        assert_eq!(
            strip_is_a_support(&topo, rounded, strip),
            support,
            "gap {gap:e} 2e7 out"
        );
    }
}
