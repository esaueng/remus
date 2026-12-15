//! A moving shoulder blend must not pass through the fixed boss rim.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::compact_sort::CompactSort;
use remus_math::vec::Vec3;
use remus_operations::blend_ops::fillet_cascade;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::face_move_quality::{
    FaceMoveApproximation, FaceMoveQuality, move_faces_with_quality,
};
use remus_operations::measure::{face_area, solid_volume};
use remus_operations::prepared_move::PreparedFaceMove;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::push_pull::move_faces;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::edge::EdgeCurve;
use remus_topology::explorer::{
    face_edges, face_vertices, solid_edges, solid_entity_counts, solid_faces,
};
use remus_topology::face::FaceId;
use remus_topology::solid::SolidId;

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
        .expect("planar top at requested height")
}

#[test]
fn cap_permission_preserves_unrelated_exact_refusals_and_rollback() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let face = top_at(&topo, solid, 10.0);
    let expected = move_faces(&mut topo, solid, &[face], -11.0)
        .unwrap_err()
        .to_string();
    let counts = solid_entity_counts(&topo, solid).unwrap();
    let faces = solid_faces(&topo, solid).unwrap();
    let entries = topo.journal().entries().len();
    let permission = Some(FaceMoveApproximation { stations: 256 });
    let mut prepared = PreparedFaceMove::prepare(&topo, solid, &[face]).unwrap();
    let ordinary =
        move_faces_with_quality(&mut topo, solid, &[face], -11.0, permission).unwrap_err();
    let journaled = remus_operations::journal_ops::move_faces_journaled_with_quality(
        &mut topo,
        solid,
        &[face],
        -11.0,
        permission,
    )
    .unwrap_err();
    let preview = prepared
        .move_faces_with_quality(&mut topo, -11.0, permission)
        .unwrap_err();
    let journaled_preview = prepared
        .move_faces_journaled_with_quality(&mut topo, -11.0, permission)
        .unwrap_err();
    for error in [ordinary, journaled, preview, journaled_preview] {
        assert_eq!(error.to_string(), expected);
    }
    assert_eq!(solid_entity_counts(&topo, solid).unwrap(), counts);
    assert_eq!(solid_faces(&topo, solid).unwrap(), faces);
    assert_eq!(topo.journal().entries().len(), entries);
    assert!(validate_solid(&topo, solid).unwrap().is_valid());
}

fn shoulder() -> (Topology, SolidId, FaceId) {
    shoulder_at(26.0, 35.0)
}

fn shoulder_at(height: f64, cap_height: f64) -> (Topology, SolidId, FaceId) {
    shoulder_with(height, cap_height, 1.8, 5.0)
}

/// An R6 boss on a 30x18 block of `height`, its cap rounded by `rim`, then
/// the boss/block perimeter rounded by `radius`. The shoulder wraps only the
/// quarter of the boss inside the block.
fn shoulder_with(
    height: f64,
    cap_height: f64,
    rim: f64,
    radius: f64,
) -> (Topology, SolidId, FaceId) {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, 30.0, 18.0, height).unwrap();
    let boss = make_cylinder(&mut topo, 6.0, cap_height).unwrap();
    let blank = boolean(&mut topo, BooleanOp::Fuse, boss, block).unwrap();
    let cap = top_at(&topo, blank, cap_height);
    let cap_edges = face_edges(&topo, cap).unwrap();
    let rounded = fillet_cascade(&mut topo, blank, &cap_edges, rim)
        .unwrap()
        .solid;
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
    let top = top_at(&topo, solid, height);
    assert!(validate_solid(&topo, solid).unwrap().is_valid());
    // Rectangle [r,W] x [r,D], less the circular bite of the R+r
    // shoulder between its two exact tangent points. This distinguishes
    // the support-first corner from a convex ridge walked over a seam.
    let r = radius;
    let rail = 6.0_f64 + r;
    let tangent = (rail * rail - r * r).sqrt();
    let bite = 0.5 * rail * rail * (std::f64::consts::FRAC_PI_2 - 2.0 * (r / rail).asin())
        - r * (tangent - r);
    let expected = (30.0 - r) * (18.0 - r) - bite;
    assert!((face_area(&topo, top, 0.01).unwrap() - expected).abs() < 1e-5);
    (topo, solid, top)
}

#[test]
fn equal_radius_corner_keeps_the_boss_as_its_rolling_rail() {
    use remus_topology::face::FaceSurface;

    let (topo, solid, _) = shoulder_at(19.1, 28.5);
    let faces = solid_faces(&topo, solid).unwrap();
    assert_eq!(faces.len(), 16);
    assert_eq!(
        faces
            .iter()
            .filter(|&&face| matches!(topo.face(face).unwrap().surface(), FaceSurface::Cylinder(_)))
            .count(),
        5
    );
    let tangent = 96.0_f64.sqrt();
    for &face in &faces {
        let FaceSurface::Cylinder(cylinder) = topo.face(face).unwrap().surface() else {
            continue;
        };
        if (cylinder.radius() - 5.0).abs() < 1e-7 && cylinder.axis().z().abs() > 0.99 {
            assert!(
                face_vertices(&topo, face)
                    .unwrap()
                    .iter()
                    .all(|&vertex| topo.vertex(vertex).unwrap().point().z() <= 14.1 + 1e-7)
            );
        }
        if (cylinder.radius() - 5.0).abs() < 1e-7 && cylinder.axis().z().abs() < 1e-7 {
            assert!(face_vertices(&topo, face).unwrap().iter().any(|&vertex| {
                let p = topo.vertex(vertex).unwrap().point();
                (p.x() - tangent).abs() < 1e-7 || (p.y() - tangent).abs() < 1e-7
            }));
        }
    }
}

#[test]
fn shoulder_reconstructs_a_tangent_transition_into_the_lowered_rim() {
    use remus_topology::face::FaceSurface;

    let (mut topo, solid, top) = shoulder_at(19.1, 28.5);
    let source_faces = solid_faces(&topo, solid).unwrap();
    let source_volume = solid_volume(&topo, solid, 0.01).unwrap();
    let counts = solid_entity_counts(&topo, solid).unwrap();
    move_faces_with_quality(&mut topo, solid, &[top], 5.0, None)
        .expect_err("exact-only calls must refuse sampled corner reconstruction");
    assert_eq!(solid_entity_counts(&topo, solid).unwrap(), counts);
    let moved = move_faces_with_quality(
        &mut topo,
        solid,
        &[top],
        5.0,
        Some(FaceMoveApproximation { stations: 256 }),
    )
    .expect("the shoulder must reconstruct its valid junction with the rim");
    assert_eq!(
        moved.quality,
        FaceMoveQuality::SampledCapJoin { stations: 256 }
    );
    let moved = moved.result.solid;
    assert!(validate_solid(&topo, moved).unwrap().is_valid());
    top_at(&topo, moved, 24.1);
    top_at(&topo, moved, 28.5);
    assert!(
        remus_operations::measure::solid_bounding_box(&topo, moved)
            .unwrap()
            .min
            .z()
            .abs()
            < 1e-7
    );
    // The new R1.8 torus is tangent to the R5 shoulder and to the fixed
    // cap plane. In their axial section their circle centres are R5+R1.8
    // apart, with an axial separation of (24.1+5)-(28.5-1.8) = 2.4 mm.
    let ring = 11.0_f64 - (6.8_f64.powi(2) - 2.4_f64.powi(2)).sqrt();
    assert!(solid_faces(&topo, moved).unwrap().iter().any(|&face| {
        let FaceSurface::Torus(torus) = topo.face(face).unwrap().surface() else {
            return false;
        };
        (torus.major_radius() - ring).abs() < 1e-6 && (torus.minor_radius() - 1.8).abs() < 1e-7
    }));
    let mut prepared = PreparedFaceMove::prepare(&topo, solid, &[top]).unwrap();
    let permission = Some(FaceMoveApproximation { stations: 256 });
    let (journaled, quality) = remus_operations::journal_ops::move_faces_journaled_with_quality(
        &mut topo,
        solid,
        &[top],
        5.0,
        permission,
    )
    .expect("journaled reconstruction must share the positive geometry path");
    assert_eq!(quality, FaceMoveQuality::SampledCapJoin { stations: 256 });
    let (preview, preview_quality) = prepared
        .move_faces_journaled_with_quality(&mut topo, 5.0, permission)
        .expect("prepared reconstruction must share the positive geometry path");
    assert_eq!(preview_quality, quality);
    for result in [&journaled, &preview] {
        assert_eq!(
            solid_entity_counts(&topo, result.solid).unwrap(),
            solid_entity_counts(&topo, moved).unwrap()
        );
        assert!(result.map.unresolved.is_empty());
        top_at(&topo, result.solid, 24.1);
        top_at(&topo, result.solid, 28.5);
        let output_keys =
            remus_operations::journal_ops::solid_entity_keys(&topo, result.solid).unwrap();
        let entry = topo
            .journal()
            .entries()
            .iter()
            .find(|entry| entry.op() == result.op)
            .unwrap();
        let remus_topology::journal::EntryPayload::Evolution { scope, events, .. } =
            entry.payload()
        else {
            panic!("face move must publish evolution");
        };
        assert!(output_keys.iter().all(|key| {
            topo.journal()
                .ordinal_of(*key)
                .is_some_and(|ordinal| scope.contains(&ordinal))
        }));
        assert!(events.len() >= output_keys.len());
    }
    assert_eq!(solid_faces(&topo, solid).unwrap(), source_faces);
    assert_eq!(
        solid_volume(&topo, solid, 0.01).unwrap().to_bits(),
        source_volume.to_bits()
    );
}

#[test]
fn shoulder_cannot_cross_the_fixed_cap_blend() {
    // The shoulder's R5 spring reaches z=31. The fixed R1.8 boss rim
    // starts at z=33.2, leaving 2.2 mm of travel before they meet.
    let (mut topo, solid, top) = shoulder();
    let counts = solid_entity_counts(&topo, solid).unwrap();
    let faces = solid_faces(&topo, solid).unwrap();
    let volume = solid_volume(&topo, solid, 0.01).unwrap();
    let mut prepared = PreparedFaceMove::prepare(&topo, solid, &[top]).unwrap();
    for distance in [2.3, 3.3, 5.0] {
        let refusal = move_faces(&mut topo, solid, &[top], distance)
            .expect_err("the moving blend must not cross the fixed rim");
        assert!(
            refusal
                .to_string()
                .contains("moving blend reaches fixed rim face"),
            "{refusal}"
        );
        let refusal = prepared
            .move_faces(&mut topo, distance)
            .expect_err("prepared moves must enforce the same clearance");
        assert!(
            refusal
                .to_string()
                .contains("moving blend reaches fixed rim face"),
            "{refusal}"
        );
        assert_eq!(solid_entity_counts(&topo, solid).unwrap(), counts);
        assert_eq!(solid_faces(&topo, solid).unwrap(), faces);
        assert_eq!(
            solid_volume(&topo, solid, 0.01).unwrap().to_bits(),
            volume.to_bits()
        );
    }
    for distance in [-7.0, -1.51, 1.0, 2.0] {
        let moved = move_faces(&mut topo, solid, &[top], distance)
            .unwrap_or_else(|error| panic!("distance {distance}: {error}"));
        assert!(validate_solid(&topo, moved).unwrap().is_valid());
        let moved_top = top_at(&topo, moved, 26.0 + distance);
        assert!(
            (face_area(&topo, moved_top, 0.01).unwrap() - face_area(&topo, top, 0.01).unwrap())
                .abs()
                < 1e-5
        );
        assert_eq!(solid_entity_counts(&topo, moved).unwrap(), counts);
        top_at(&topo, moved, 35.0);
    }
}

#[test]
fn joined_shoulder_accepts_further_moves_and_reverses_the_topology_transition() {
    let (mut topo, source, top) = shoulder_at(19.1, 28.5);
    let permission = Some(FaceMoveApproximation { stations: 256 });
    let first = move_faces_with_quality(&mut topo, source, &[top], 5.0, permission).unwrap();
    let mut solid = first.result.solid;
    let mut height = 24.1;
    for distance in [0.5, -1.5, -3.1, 4.1] {
        let face = top_at(&topo, solid, height);
        let before = remus_io::arena_io::serialize_solid(&topo, solid).unwrap();
        let moved = move_faces_with_quality(&mut topo, solid, &[face], distance, permission)
            .unwrap_or_else(|error| panic!("joined shoulder {height} + {distance}: {error}"));
        assert_eq!(
            remus_io::arena_io::serialize_solid(&topo, solid).unwrap(),
            before
        );
        height += distance;
        solid = moved.result.solid;
        assert!(validate_solid(&topo, solid).unwrap().is_valid());
        top_at(&topo, solid, height);
        top_at(&topo, solid, 28.5);
        assert_eq!(
            solid_faces(&topo, solid).unwrap().len(),
            if height > 21.7 { 19 } else { 16 }
        );
    }
}

#[test]
fn shoulder_keeps_the_periodic_boss_boundary_when_contact_begins() {
    let (mut topo, source, top) = shoulder_at(19.1, 28.5);
    remus_operations::measure::enable_thread_volume_memo();
    let permission = Some(FaceMoveApproximation { stations: 256 });
    let before = remus_io::arena_io::serialize_solid(&topo, source).unwrap();
    for (distance, face_count) in [
        (2.6, 16),
        (2.61, 19),
        (2.75, 19),
        (3.5, 19),
        (4.0, 19),
        (5.0, 19),
    ] {
        let result = move_faces_with_quality(&mut topo, source, &[top], distance, permission)
            .unwrap_or_else(|error| panic!("onset offset {distance}: {error}"));
        assert_eq!(
            solid_faces(&topo, result.result.solid).unwrap().len(),
            face_count
        );
        assert!(
            validate_solid(&topo, result.result.solid)
                .unwrap()
                .is_valid()
        );
        top_at(&topo, result.result.solid, 19.1 + distance);
        top_at(&topo, result.result.solid, 28.5);
        assert_eq!(
            remus_io::arena_io::serialize_solid(&topo, source).unwrap(),
            before
        );
    }
}

#[test]
fn touching_shoulder_can_move_in_either_direction() {
    let (mut topo, source, top) = shoulder_at(19.1, 28.5);
    remus_operations::measure::enable_thread_volume_memo();
    let permission = Some(FaceMoveApproximation { stations: 256 });
    let touching = move_faces_with_quality(&mut topo, source, &[top], 2.6, permission)
        .unwrap()
        .result
        .solid;
    let before = remus_io::arena_io::serialize_solid(&topo, touching).unwrap();
    let top = top_at(&topo, touching, 21.7);
    for (distance, face_count) in [(0.1, 19), (-0.1, 16), (2.4, 19)] {
        let result = move_faces_with_quality(&mut topo, touching, &[top], distance, permission)
            .unwrap_or_else(|error| panic!("move from touching by {distance}: {error}"));
        assert_eq!(
            solid_faces(&topo, result.result.solid).unwrap().len(),
            face_count
        );
        assert!(
            validate_solid(&topo, result.result.solid)
                .unwrap()
                .is_valid()
        );
        top_at(&topo, result.result.solid, 21.7 + distance);
        top_at(&topo, result.result.solid, 28.5);
        assert_eq!(
            remus_io::arena_io::serialize_solid(&topo, touching).unwrap(),
            before
        );
    }
}

#[test]
fn cap_join_respects_rigid_placement_and_uniform_scale() {
    use remus_math::mat::Mat4;
    use remus_math::vec::Point3;
    let (source_topo, source, _) = shoulder_at(19.1, 28.5);
    let bytes = remus_io::arena_io::serialize_solid(&source_topo, source).unwrap();
    for (scale, angle) in [(0.25, 0.71), (1.0, std::f64::consts::PI), (4.0, -0.41)] {
        let mut topo = Topology::new();
        let source = remus_io::arena_io::deserialize_solid(&bytes, &mut topo).unwrap();
        let selected = top_at(&topo, source, 19.1);
        let matrix = Mat4::translation(137.0, -41.0, 73.0)
            * Mat4::rotation_y(-0.36)
            * Mat4::rotation_x(angle)
            * Mat4::scale(scale, scale, scale);
        remus_operations::transform::transform_solid(&mut topo, source, &matrix).unwrap();
        let normal = topo
            .face(selected)
            .unwrap()
            .effective_plane_normal()
            .unwrap();
        let before = remus_io::arena_io::serialize_solid(&topo, source).unwrap();
        for (distance, count) in [(2.6, 16), (5.0, 19)] {
            let moved = move_faces_with_quality(
                &mut topo,
                source,
                &[selected],
                distance * scale,
                Some(FaceMoveApproximation { stations: 256 }),
            )
            .unwrap_or_else(|error| {
                panic!("scale {scale}, angle {angle}, offset {distance}: {error}")
            });
            assert!(
                validate_solid(&topo, moved.result.solid)
                    .unwrap()
                    .is_valid()
            );
            let faces = solid_faces(&topo, moved.result.solid).unwrap();
            assert_eq!(faces.len(), count);
            for height in [19.1 + distance, 28.5] {
                let expected = matrix.mul_point(Point3::new(18.0, 12.0, height));
                assert!(faces.iter().any(|&face| {
                    topo.face(face)
                        .unwrap()
                        .effective_plane_normal()
                        .is_some_and(|n| n.dot(normal) > 1.0 - 1e-10)
                        && face_vertices(&topo, face).unwrap().into_iter().all(|v| {
                            (topo.vertex(v).unwrap().point() - expected)
                                .dot(normal)
                                .abs()
                                < 1e-7
                        })
                }));
            }
            assert_eq!(
                remus_io::arena_io::serialize_solid(&topo, source).unwrap(),
                before
            );
        }
    }
}

/// The faces of `solid` whose carrier keeps its generating record.
fn recorded_faces(topo: &Topology, solid: SolidId) -> Vec<FaceId> {
    use remus_topology::face::FaceSurface;
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&face| match topo.face(face).unwrap().surface() {
            FaceSurface::Nurbs(nurbs) => nurbs.generator().is_some(),
            FaceSurface::Plane { .. }
            | FaceSurface::Cylinder(_)
            | FaceSurface::Cone(_)
            | FaceSurface::Sphere(_)
            | FaceSurface::Torus(_) => false,
        })
        .collect()
}

/// The largest distance from a corner pole of `faces`' carriers (the ends
/// of both contact rows) to the nearest of the face's vertices: where the
/// carrier meets its shared edges.
fn contact_gap(topo: &Topology, faces: &[FaceId]) -> f64 {
    use remus_topology::face::FaceSurface;
    let mut worst = 0.0f64;
    for &face in faces {
        let FaceSurface::Nurbs(nurbs) = topo.face(face).unwrap().surface() else {
            panic!("a corner is a NURBS face")
        };
        let rows = nurbs.control_points();
        let vertices: Vec<_> = face_vertices(topo, face)
            .unwrap()
            .into_iter()
            .map(|vertex| topo.vertex(vertex).unwrap().point())
            .collect();
        for row in [&rows[0], &rows[2]] {
            for end in [row[0], row[row.len() - 1]] {
                let nearest = vertices
                    .iter()
                    .map(|&vertex| (vertex - end).length())
                    .fold(f64::INFINITY, f64::min);
                worst = worst.max(nearest);
            }
        }
    }
    worst
}

/// Corners carried out to (2e5, 2e5, 2e5) and back keep their records and
/// still meet their edges (a placement keeps the transformed net, so the
/// face moves exactly as its edges do), and the cap edits after the round
/// trip. A corner whose record
/// stands 1e-9 off its net is refused where it is, so moving it out, where
/// 1e-9 is within the coordinates' rounding, drops the record and keeps
/// the transformed net, again meeting its edges.
#[test]
fn corner_records_travel_far_and_back_meeting_their_edges() {
    use remus_math::mat::Mat4;
    use remus_math::nurbs::generator::SurfaceGenerator;
    use remus_topology::face::FaceSurface;
    let (source_topo, source, _) = shoulder_at(19.1, 28.5);
    let bytes = remus_io::arena_io::serialize_solid(&source_topo, source).unwrap();
    let mut topo = Topology::new();
    let solid = remus_io::arena_io::deserialize_solid(&bytes, &mut topo).unwrap();
    let corners = recorded_faces(&topo, solid);
    assert_eq!(corners.len(), 2);
    let at_rest = contact_gap(&topo, &corners);
    assert!(at_rest <= 1e-12, "{at_rest:e}");
    let selected = top_at(&topo, solid, 19.1);
    for shift in [2e5, -2e5] {
        remus_operations::transform::transform_solid(
            &mut topo,
            solid,
            &Mat4::translation(shift, shift, shift),
        )
        .unwrap();
        assert_eq!(recorded_faces(&topo, solid), corners, "shift {shift}");
        let gap = contact_gap(&topo, &corners);
        assert!(gap <= 1e-9, "shift {shift}: {gap:e}");
        assert!(validate_solid(&topo, solid).unwrap().is_valid());
    }
    let moved = move_faces_with_quality(
        &mut topo,
        solid,
        &[selected],
        2.6,
        Some(FaceMoveApproximation { stations: 256 }),
    )
    .unwrap();
    assert!(
        validate_solid(&topo, moved.result.solid)
            .unwrap()
            .is_valid()
    );

    let mut topo = Topology::new();
    let solid = remus_io::arena_io::deserialize_solid(&bytes, &mut topo).unwrap();
    let corners = recorded_faces(&topo, solid);
    let FaceSurface::Nurbs(nurbs) = topo.face(corners[0]).unwrap().surface() else {
        panic!("a recorded corner is a NURBS face")
    };
    let Some(SurfaceGenerator::BossCornerBall(ball)) = nurbs.generator() else {
        panic!("a boss corner record")
    };
    let mut stale = ball.clone();
    stale.origin = stale.origin + Vec3::new(0.0, 0.0, 1e-9);
    let stale = nurbs
        .clone()
        .with_generator(SurfaceGenerator::BossCornerBall(stale));
    topo.face_mut(corners[0])
        .unwrap()
        .set_surface(FaceSurface::Nurbs(stale));
    remus_operations::transform::transform_solid(
        &mut topo,
        solid,
        &Mat4::translation(2e5, 2e5, 2e5),
    )
    .unwrap();
    assert_eq!(recorded_faces(&topo, solid), vec![corners[1]]);
    let gap = contact_gap(&topo, &corners);
    assert!(gap <= 1e-9, "{gap:e}");
    assert!(validate_solid(&topo, solid).unwrap().is_valid());
}

/// Long chains of placements leave the corners meeting their edges whether
/// or not their records survive: a round trip to (2e5, 2e5, 2e5) followed
/// by a scale of 65536 (where storing regenerated nets left a 9.19e-7 gap
/// at a contact row's end), and 3,100 cycles of a 3e-12 rad turn about z
/// with a trip to (2e6, 2e6, 2e6) and back (1.02e-7 there). The solid stays
/// valid; a record that survives was checked at every step.
#[test]
fn corner_chains_keep_meeting_their_edges() {
    use remus_math::mat::Mat4;
    let (source_topo, source, _) = shoulder_at(19.1, 28.5);
    let bytes = remus_io::arena_io::serialize_solid(&source_topo, source).unwrap();

    let mut topo = Topology::new();
    let solid = remus_io::arena_io::deserialize_solid(&bytes, &mut topo).unwrap();
    let corners = recorded_faces(&topo, solid);
    let scale = 65_536.0;
    for matrix in [
        Mat4::translation(2e5, 2e5, 2e5),
        Mat4::translation(-2e5, -2e5, -2e5),
        Mat4::scale(scale, scale, scale),
    ] {
        remus_operations::transform::transform_solid(&mut topo, solid, &matrix).unwrap();
    }
    let gap = contact_gap(&topo, &corners);
    assert!(gap <= 1e-7, "scaled: {gap:e}");
    assert!(validate_solid(&topo, solid).unwrap().is_valid());

    let mut topo = Topology::new();
    let solid = remus_io::arena_io::deserialize_solid(&bytes, &mut topo).unwrap();
    let (turn, out, back) = (
        Mat4::rotation_z(3e-12),
        Mat4::translation(2e6, 2e6, 2e6),
        Mat4::translation(-2e6, -2e6, -2e6),
    );
    for _ in 0..3_100 {
        for matrix in [&turn, &out, &back] {
            remus_operations::transform::transform_solid(&mut topo, solid, matrix).unwrap();
        }
    }
    let gap = contact_gap(&topo, &corners);
    assert!(gap <= 1e-7, "cycled: {gap:e}");
    assert!(validate_solid(&topo, solid).unwrap().is_valid());
}

#[test]
fn corner_records_follow_mirrors_and_drop_with_their_shape() {
    use remus_math::mat::Mat4;
    use remus_topology::face::FaceSurface;
    let (source_topo, source, _) = shoulder_at(19.1, 28.5);
    // Both corners where the shoulder meets the block's edges are recorded.
    assert_eq!(recorded_faces(&source_topo, source).len(), 2);
    let bytes = remus_io::arena_io::serialize_solid(&source_topo, source).unwrap();
    let permission = Some(FaceMoveApproximation { stations: 256 });

    // A reflection, alone and scaled, keeps the record; the cap edits as
    // the unmirrored one does.
    for (matrix, scale) in [
        (Mat4::scale(-1.0, 1.0, 1.0), 1.0),
        (
            Mat4::translation(5.0, -3.0, 2.0) * Mat4::scale(2.0, 2.0, -2.0),
            2.0,
        ),
    ] {
        let mut topo = Topology::new();
        let source = remus_io::arena_io::deserialize_solid(&bytes, &mut topo).unwrap();
        let selected = top_at(&topo, source, 19.1);
        remus_operations::transform::transform_solid(&mut topo, source, &matrix).unwrap();
        assert_eq!(recorded_faces(&topo, source).len(), 2);
        for (distance, count) in [(2.6, 16), (5.0, 19)] {
            let moved = move_faces_with_quality(
                &mut topo,
                source,
                &[selected],
                distance * scale,
                permission,
            )
            .unwrap_or_else(|error| panic!("scale {scale}, offset {distance}: {error}"));
            assert!(
                validate_solid(&topo, moved.result.solid)
                    .unwrap()
                    .is_valid()
            );
            assert_eq!(solid_faces(&topo, moved.result.solid).unwrap().len(), count);
        }
    }

    // A stretch leaves no rolling ball, so no record.
    let mut topo = Topology::new();
    let stretched = remus_io::arena_io::deserialize_solid(&bytes, &mut topo).unwrap();
    remus_operations::transform::transform_solid(&mut topo, stretched, &Mat4::scale(1.0, 1.0, 1.5))
        .unwrap();
    assert!(recorded_faces(&topo, stretched).is_empty());

    // A corner rebuilt in place, even onto the same net, loses its record,
    // and the cap edit that needs it refuses rather than guessing.
    let mut topo = Topology::new();
    let source = remus_io::arena_io::deserialize_solid(&bytes, &mut topo).unwrap();
    let selected = top_at(&topo, source, 19.1);
    for corner in recorded_faces(&topo, source) {
        let FaceSurface::Nurbs(nurbs) = topo.face(corner).unwrap().surface() else {
            panic!("a recorded corner is a NURBS face")
        };
        let rebuilt = nurbs
            .with_control_points(nurbs.control_points().to_vec())
            .unwrap();
        topo.face_mut(corner)
            .unwrap()
            .set_surface(FaceSurface::Nurbs(rebuilt));
    }
    assert!(recorded_faces(&topo, source).is_empty());
    let before = remus_io::arena_io::serialize_solid(&topo, source).unwrap();
    // The 5.0 move is the one whose cap joins the corners.
    let error = move_faces_with_quality(&mut topo, source, &[selected], 5.0, permission)
        .expect_err("an unrecorded corner refuses the cap edit");
    assert!(
        error.to_string().contains("generating record"),
        "unexpected refusal: {error}"
    );
    assert_eq!(
        remus_io::arena_io::serialize_solid(&topo, source).unwrap(),
        before
    );
}

/// A loaded record is checked to a tenth of the linear tolerance beyond
/// its coordinates' rounding, whichever way it was stored: a corner whose
/// record's origin alone stands 5e-7 along the boss axis (five times the
/// linear tolerance, with no move to account for it), saved and loaded
/// through the arena codec and through a session snapshot, refuses the cap
/// edit through it and leaves the solid as it was. Its reader allowance
/// had been 1e-6 of the corner's size, which accepted the shift.
#[test]
fn a_loaded_corner_record_off_its_net_refuses_the_cap_edit() {
    use remus_io::ImportLimits;
    use remus_io::snapshot::{read_snapshot, write_snapshot};
    use remus_math::nurbs::generator::SurfaceGenerator;
    use remus_topology::face::FaceSurface;
    const BUILD: &str = "remus-test";
    let (source_topo, source, _) = shoulder_at(19.1, 28.5);
    let bytes = remus_io::arena_io::serialize_solid(&source_topo, source).unwrap();
    let mut topo = Topology::new();
    let solid = remus_io::arena_io::deserialize_solid(&bytes, &mut topo).unwrap();
    let corners = recorded_faces(&topo, solid);
    assert_eq!(corners.len(), 2);
    let FaceSurface::Nurbs(nurbs) = topo.face(corners[0]).unwrap().surface() else {
        panic!("a recorded corner is a NURBS face")
    };
    let Some(SurfaceGenerator::BossCornerBall(ball)) = nurbs.generator() else {
        panic!("a boss corner record")
    };
    let mut shifted = ball.clone();
    shifted.origin = shifted.origin + shifted.z * 5e-7;
    let shifted = SurfaceGenerator::BossCornerBall(shifted);
    let surface = nurbs.clone().with_generator(shifted.clone());
    topo.face_mut(corners[0])
        .unwrap()
        .set_surface(FaceSurface::Nurbs(surface));

    let refuses = |topo: &mut Topology, solid: SolidId, path: &str| {
        let restored = recorded_faces(topo, solid);
        assert_eq!(restored.len(), 2, "{path}");
        assert!(
            restored.iter().any(|&face| matches!(
                topo.face(face).unwrap().surface(),
                FaceSurface::Nurbs(nurbs) if nurbs.generator() == Some(&shifted)
            )),
            "{path}: the shifted record is restored"
        );
        let selected = top_at(topo, solid, 19.1);
        let before = remus_io::arena_io::serialize_solid(topo, solid).unwrap();
        let error = move_faces_with_quality(
            topo,
            solid,
            &[selected],
            5.0,
            Some(FaceMoveApproximation { stations: 256 }),
        )
        .expect_err(path);
        assert!(
            error.to_string().contains("generating record"),
            "{path}: unexpected refusal: {error}"
        );
        assert_eq!(
            remus_io::arena_io::serialize_solid(topo, solid).unwrap(),
            before,
            "{path}"
        );
    };

    let arena = remus_io::arena_io::serialize_solid(&topo, solid).unwrap();
    let mut loaded = Topology::new();
    let restored = remus_io::arena_io::deserialize_solid(&arena, &mut loaded).unwrap();
    refuses(&mut loaded, restored, "arena");

    let image = write_snapshot(&topo, BUILD, &[1], ImportLimits::default()).unwrap();
    let mut session = read_snapshot(&image, BUILD, ImportLimits::default()).unwrap();
    refuses(&mut session.topology, solid, "snapshot");
}

/// Volume of `solid`'s mesh at `deflection`, refusing an open or
/// non-manifold mesh.
fn closed_mesh_volume(topo: &Topology, solid: SolidId, deflection: f64) -> f64 {
    let mesh = remus_operations::tessellate::tessellate_solid(topo, solid, deflection).unwrap();
    let quality = remus_operations::tessellate::welded_mesh_quality(&mesh);
    assert!(quality.is_watertight(), "mesh at {deflection}: {quality:?}");
    let origin = mesh.positions[0];
    mesh.indices
        .chunks_exact(3)
        .map(|ix| {
            let a = mesh.positions[ix[0] as usize] - origin;
            let b = mesh.positions[ix[1] as usize] - origin;
            let c = mesh.positions[ix[2] as usize] - origin;
            a.dot(b.cross(c)) / 6.0
        })
        .sum()
}

/// The verification bar for an accepted move: closed at two deflections no
/// coarser than the volume clamp, API and mesh volumes agreeing, and the
/// moved cap bounding material exactly where it now sits.
fn assert_closed_solid(topo: &Topology, solid: SolidId, cap_height: f64) {
    use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
    use remus_math::vec::Point3;
    assert!(validate_solid(topo, solid).unwrap().is_valid());
    let bbox = remus_operations::measure::solid_bounding_box(topo, solid).unwrap();
    let diag = (bbox.max - bbox.min).length();
    let api = solid_volume(topo, solid, diag * 5e-5).unwrap();
    for deflection in [diag * 5e-5, diag * 2.5e-5] {
        let mesh = closed_mesh_volume(topo, solid, deflection);
        assert!(
            (mesh - api).abs() <= api * 1e-4,
            "API volume {api} against mesh volume {mesh} at {deflection}"
        );
    }
    let options = ClassifyOptions::default();
    for (point, expected) in [
        (
            Point3::new(0.0, 0.0, cap_height - 0.5),
            PointClassification::Inside,
        ),
        (
            Point3::new(0.0, 0.0, cap_height + 0.5),
            PointClassification::Outside,
        ),
        (
            Point3::new(-5.5, 0.0, cap_height - 1.5),
            PointClassification::Inside,
        ),
        (Point3::new(20.0, 9.0, 12.0), PointClassification::Inside),
        (
            Point3::new(-5.5, 0.0, cap_height + 0.2),
            PointClassification::Outside,
        ),
    ] {
        assert_eq!(
            classify_point(topo, solid, point, &options).unwrap(),
            expected,
            "{point:?} with the cap at {cap_height}"
        );
    }
}

#[test]
fn cap_cannot_cross_the_fixed_shoulder() {
    // The Gentle-Gecko boss: an R4 shoulder wraps the quarter of the R6 boss
    // inside the 30x18x24 block, meeting the boss on an arc at z=28. The R1
    // cap rim meets the boss on a full circle at z=35, so the cap can come
    // down 7 mm before the rim reaches the shoulder. Past that the rigid
    // translation once returned a body both validators accepted, with an
    // open mesh and a 2.4% API/mesh volume disagreement.
    let (mut topo, solid, _) = shoulder_with(24.0, 36.0, 1.0, 4.0);
    let cap = top_at(&topo, solid, 36.0);
    let before = remus_io::arena_io::serialize_solid(&topo, solid).unwrap();
    let counts = solid_entity_counts(&topo, solid).unwrap();
    let faces = solid_faces(&topo, solid).unwrap();
    let entries = topo.journal().entries().len();
    let mut prepared = PreparedFaceMove::prepare(&topo, solid, &[cap]).unwrap();
    let unchanged = |topo: &Topology| {
        assert_eq!(
            remus_io::arena_io::serialize_solid(topo, solid).unwrap(),
            before
        );
        assert_eq!(solid_entity_counts(topo, solid).unwrap(), counts);
        assert_eq!(solid_faces(topo, solid).unwrap(), faces);
        assert_eq!(topo.journal().entries().len(), entries);
    };
    for distance in [-7.0, -7.5, -8.0, -9.0, -10.0, -11.5] {
        let refusal = move_faces(&mut topo, solid, &[cap], distance)
            .expect_err("the moving rim must not cross the fixed shoulder");
        assert!(
            refusal
                .to_string()
                .contains("moving blend reaches fixed rim face"),
            "{distance}: {refusal}"
        );
        unchanged(&topo);
        let refusal = prepared
            .move_faces(&mut topo, distance)
            .expect_err("prepared moves must enforce the same clearance");
        assert!(
            refusal
                .to_string()
                .contains("moving blend reaches fixed rim face"),
            "{distance}: {refusal}"
        );
        unchanged(&topo);
    }
    // Shortening short of the shoulder, and lengthening (A1 taller), keep
    // moving the rim rigidly and stay closed.
    let source_volume = solid_volume(&topo, solid, 0.01).unwrap();
    for distance in [-6.0, -3.0, 2.0, 25.2] {
        let moved = move_faces(&mut topo, solid, &[cap], distance)
            .unwrap_or_else(|error| panic!("distance {distance}: {error}"));
        assert_eq!(solid_entity_counts(&topo, moved).unwrap(), counts);
        top_at(&topo, moved, 36.0 + distance);
        assert_closed_solid(&topo, moved, 36.0 + distance);
        let volume = solid_volume(&topo, moved, 0.01).unwrap();
        assert!((volume - source_volume).signum() == distance.signum());
        unchanged(&topo);
        let previewed = prepared
            .move_faces(&mut topo, distance)
            .unwrap_or_else(|error| panic!("prepared distance {distance}: {error}"));
        assert_eq!(
            solid_volume(&topo, previewed.solid, 0.01)
                .unwrap()
                .to_bits(),
            volume.to_bits()
        );
        unchanged(&topo);
    }
}

const SAMPLED: Option<FaceMoveApproximation> = Some(FaceMoveApproximation { stations: 256 });

/// Volume of the body one sampled move of the fresh Gecko cap to
/// `cap_height` builds.
fn fresh_descended_volume(cap_height: f64) -> f64 {
    let (mut topo, solid, _) = shoulder_with(24.0, 36.0, 1.0, 4.0);
    let cap = top_at(&topo, solid, 36.0);
    let moved = move_faces_with_quality(&mut topo, solid, &[cap], cap_height - 36.0, SAMPLED)
        .unwrap_or_else(|error| panic!("fresh cap at {cap_height}: {error}"));
    solid_volume(&topo, moved.result.solid, 0.002).unwrap()
}

/// Faces of `solid` by carrier: planes, cylinders, tori, sampled NURBS.
fn carrier_census(topo: &Topology, solid: SolidId) -> [usize; 4] {
    use remus_topology::face::FaceSurface;
    let mut census = [0; 4];
    for face in solid_faces(topo, solid).unwrap() {
        census[match topo.face(face).unwrap().surface() {
            FaceSurface::Plane { .. } => 0,
            FaceSurface::Cylinder(_) => 1,
            FaceSurface::Torus(_) => 2,
            FaceSurface::Nurbs(_) => 3,
            surface => panic!("unexpected {} carrier", surface.type_tag()),
        }] += 1;
    }
    census
}

/// The verification bar for the Gecko cap lowered to `cap_height` into the
/// retained R4 shoulder: the R1 rim re-rolls on the boss and on the
/// shoulder torus as exact tori with exact circular contacts, the cap plane
/// trims the sampled corner patches with sampled bands, and the shoulder is
/// cut back by the cap plane while staying where it was below it.
fn assert_descended_into_shoulder(topo: &Topology, solid: SolidId, cap_height: f64) {
    use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
    use remus_math::vec::Point3;
    use remus_topology::face::FaceSurface;
    let level = cap_height - 1.0;
    assert_eq!(
        solid_entity_counts(topo, solid).unwrap().0,
        19,
        "cap at {cap_height}"
    );
    // Planes, cylinders and tori stay analytic; only the two retained corner
    // patches and their two new rim bands are sampled.
    assert_eq!(
        carrier_census(topo, solid),
        [7, 5, 3, 4],
        "cap at {cap_height}"
    );
    let cap = top_at(topo, solid, cap_height);
    // The ball rolling under the cap meets the R4 shoulder tube (ring R10 at
    // z=28) at the R4+R1 offset: its centres circle the axis at this radius.
    let shoulder_ring = 10.0 - (25.0 - (level - 28.0).powi(2)).sqrt();
    let mut rims = Vec::new();
    for face in solid_faces(topo, solid).unwrap() {
        let FaceSurface::Torus(torus) = topo.face(face).unwrap().surface() else {
            continue;
        };
        if (torus.minor_radius() - 1.0).abs() > 1e-9 {
            continue;
        }
        assert!((torus.center().z() - level).abs() < 1e-9);
        assert!(torus.z_axis().z().abs() > 1.0 - 1e-12);
        rims.push(torus.major_radius());
        for edge in face_edges(topo, face).unwrap() {
            assert!(
                matches!(topo.edge(edge).unwrap().curve(), EdgeCurve::Circle(_)),
                "exact rim band {} has a sampled boundary",
                face.index()
            );
        }
    }
    rims.compact_sort_by(f64::total_cmp);
    assert_eq!(rims.len(), 2, "cap at {cap_height}: {rims:?}");
    assert!((rims[0] - 5.0).abs() < 1e-9, "{rims:?}");
    assert!((rims[1] - shoulder_ring).abs() < 1e-9, "{rims:?}");
    // The cap outline grows toward the block where it rides the shoulder.
    let reach = face_vertices(topo, cap)
        .unwrap()
        .into_iter()
        .map(|vertex| {
            let p = topo.vertex(vertex).unwrap().point();
            p.x().hypot(p.y())
        })
        .fold(0.0, f64::max);
    assert!(
        (reach - shoulder_ring).abs() < 1e-6,
        "{reach} {shoulder_ring}"
    );
    assert!(face_area(topo, cap, 0.001).unwrap() > 25.0 * std::f64::consts::PI);
    assert_closed_solid(topo, solid, cap_height);
    let options = ClassifyOptions::default();
    let diagonal = Vec3::new(1.0, 1.0, 0.0).normalize().unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let at = |radial: Vec3, radius: f64, z: f64| Point3::new(0.0, 0.0, z) + radial * radius;
    // The new shoulder band: inside and just outside its rolling ball.
    let centre = at(diagonal, shoulder_ring, level);
    let toward_shoulder = (at(diagonal, 10.0, 28.0) - centre).normalize().unwrap();
    let band = (toward_shoulder + up).normalize().unwrap();
    // The boss band on the far side of the boss.
    let outward = -diagonal;
    let boss_centre = at(outward, 5.0, level);
    let boss_band = (outward + up).normalize().unwrap();
    // R8 on the block diagonal: the shoulder's height there, cut back by the
    // cap plane wherever the cap now lies below it.
    let shoulder_top = (28.0 - 12.0_f64.sqrt()).min(cap_height);
    for (point, expected) in [
        (centre + band * 0.8, PointClassification::Inside),
        (centre + band * 1.2, PointClassification::Outside),
        (boss_centre + boss_band * 0.8, PointClassification::Inside),
        (boss_centre + boss_band * 1.2, PointClassification::Outside),
        (
            at(diagonal, 8.0, cap_height + 0.1),
            PointClassification::Outside,
        ),
        (
            at(diagonal, 8.0, shoulder_top - 0.1),
            PointClassification::Inside,
        ),
        (
            at(diagonal, 6.05, cap_height + 0.1),
            PointClassification::Outside,
        ),
    ] {
        assert_eq!(
            classify_point(topo, solid, point, &options).unwrap(),
            expected,
            "{point:?} with the cap at {cap_height}"
        );
    }
}

#[test]
fn cap_descends_into_the_retained_shoulder_with_sampled_permission() {
    // A1 "shorten" on the Gentle-Gecko boss: the cap with its R1 rim comes
    // down past z=29, where the rim's contact at z=28 reaches the fixed R4
    // shoulder arc and the exact move refuses. With sampled permission the
    // shoulder is kept and trimmed by the cap plane. z=26 is the reference
    // recording's shortened cap; z=24.1 leaves 0.1 mm above the block.
    let (mut topo, solid, _) = shoulder_with(24.0, 36.0, 1.0, 4.0);
    let cap = top_at(&topo, solid, 36.0);
    let before = remus_io::arena_io::serialize_solid(&topo, solid).unwrap();
    let mut prepared = PreparedFaceMove::prepare(&topo, solid, &[cap]).unwrap();
    let source_volume = solid_volume(&topo, solid, 0.002).unwrap();
    let mut previous = source_volume;
    for cap_height in [28.99, 28.5, 27.0, 26.0, 25.0, 24.1] {
        let distance = cap_height - 36.0;
        let refusal = move_faces_with_quality(&mut topo, solid, &[cap], distance, None)
            .expect_err("exact-only moves keep refusing to reach the shoulder");
        assert!(
            refusal
                .to_string()
                .contains("moving blend reaches fixed rim face"),
            "{cap_height}: {refusal}"
        );
        let moved = move_faces_with_quality(&mut topo, solid, &[cap], distance, SAMPLED)
            .unwrap_or_else(|error| panic!("cap at {cap_height}: {error}"));
        assert_eq!(
            moved.quality,
            FaceMoveQuality::SampledCapJoin { stations: 256 }
        );
        assert_descended_into_shoulder(&topo, moved.result.solid, cap_height);
        let volume = solid_volume(&topo, moved.result.solid, 0.002).unwrap();
        assert!(volume < previous, "{cap_height}: {volume} after {previous}");
        previous = volume;
        let preview = prepared
            .move_faces_with_quality(&mut topo, distance, SAMPLED)
            .unwrap_or_else(|error| panic!("preview at {cap_height}: {error}"));
        assert_eq!(preview.quality, moved.quality);
        assert_eq!(
            solid_volume(&topo, preview.result.solid, 0.002)
                .unwrap()
                .to_bits(),
            volume.to_bits()
        );
        assert_eq!(
            remus_io::arena_io::serialize_solid(&topo, solid).unwrap(),
            before
        );
    }
    // Journaled, the same move records its history and leaves the source.
    let faces = solid_faces(&topo, solid).unwrap();
    let (journaled, quality) = remus_operations::journal_ops::move_faces_journaled_with_quality(
        &mut topo,
        solid,
        &[cap],
        -10.0,
        SAMPLED,
    )
    .unwrap();
    assert_eq!(quality, FaceMoveQuality::SampledCapJoin { stations: 256 });
    assert!(journaled.map.unresolved.is_empty());
    assert_descended_into_shoulder(&topo, journaled.solid, 26.0);
    assert_eq!(solid_faces(&topo, solid).unwrap(), faces);
    assert_eq!(
        solid_volume(&topo, solid, 0.002).unwrap().to_bits(),
        source_volume.to_bits()
    );
}

#[test]
fn descending_cap_refuses_unbuildable_depths_atomically() {
    // At z=29 the rim's spring meets the shoulder's boss arc exactly: that
    // contact onset shares the spring, as it does when a shoulder rises to
    // its rim. Within 10 um below it a corner contour cannot span its patch;
    // from z=24 down the cap would meet the block top.
    let (mut topo, solid, _) = shoulder_with(24.0, 36.0, 1.0, 4.0);
    let cap = top_at(&topo, solid, 36.0);
    let before = remus_io::arena_io::serialize_solid(&topo, solid).unwrap();
    let counts = solid_entity_counts(&topo, solid).unwrap();
    let mut prepared = PreparedFaceMove::prepare(&topo, solid, &[cap]).unwrap();
    let onset = move_faces_with_quality(&mut topo, solid, &[cap], -7.0, SAMPLED)
        .unwrap_or_else(|error| panic!("contact onset: {error}"));
    assert_eq!(
        onset.quality,
        FaceMoveQuality::SampledCapJoin { stations: 256 }
    );
    assert_closed_solid(&topo, onset.result.solid, 29.0);
    assert_eq!(
        remus_io::arena_io::serialize_solid(&topo, solid).unwrap(),
        before
    );
    let source_faces = solid_faces(&topo, solid).unwrap();
    let (previewed, quality) = prepared
        .move_faces_journaled_with_quality(&mut topo, -7.0, SAMPLED)
        .unwrap_or_else(|error| panic!("prepared contact onset: {error}"));
    assert_eq!(quality, onset.quality);
    assert_eq!(
        solid_entity_counts(&topo, previewed.solid).unwrap(),
        solid_entity_counts(&topo, onset.result.solid).unwrap()
    );
    // A journaled move records history against the source; its faces and
    // counts stay put.
    assert_eq!(solid_faces(&topo, solid).unwrap(), source_faces);
    assert_eq!(solid_entity_counts(&topo, solid).unwrap(), counts);
    let mut prepared = PreparedFaceMove::prepare(&topo, solid, &[cap]).unwrap();
    let before = remus_io::arena_io::serialize_solid(&topo, solid).unwrap();
    let entries = topo.journal().entries().len();
    for distance in [-7.000_01, -12.0, -12.5, -20.0] {
        let direct = move_faces_with_quality(&mut topo, solid, &[cap], distance, SAMPLED)
            .expect_err("an unbuildable depth must refuse");
        let preview = prepared
            .move_faces_with_quality(&mut topo, distance, SAMPLED)
            .expect_err("prepared moves must refuse the same depth");
        let journaled = remus_operations::journal_ops::move_faces_journaled_with_quality(
            &mut topo,
            solid,
            &[cap],
            distance,
            SAMPLED,
        )
        .expect_err("journaled moves must refuse the same depth");
        assert_eq!(preview.to_string(), direct.to_string(), "{distance}");
        assert_eq!(journaled.to_string(), direct.to_string(), "{distance}");
        assert_eq!(
            remus_io::arena_io::serialize_solid(&topo, solid).unwrap(),
            before,
            "{distance}: {direct}"
        );
        assert_eq!(solid_entity_counts(&topo, solid).unwrap(), counts);
        assert_eq!(topo.journal().entries().len(), entries);
    }
}

#[test]
fn joined_cap_moves_again_and_climbs_back_out_of_the_shoulder() {
    // From the recording's shortened z=26, further moves of the joined cap
    // build the same body as one move from the original: deeper, back up
    // while still joined, and out of the shoulder. At z=29.5 the rim is one
    // full circle above the restored shoulder again, and the recording's
    // lengthened z=61.2 follows.
    let (mut topo, solid, _) = shoulder_with(24.0, 36.0, 1.0, 4.0);
    let cap = top_at(&topo, solid, 36.0);
    let joined = move_faces_with_quality(&mut topo, solid, &[cap], -10.0, SAMPLED)
        .unwrap()
        .result
        .solid;
    let joined_cap = top_at(&topo, joined, 26.0);
    let before = remus_io::arena_io::serialize_solid(&topo, joined).unwrap();
    for (cap_height, faces) in [(25.5, 19), (27.0, 19), (28.5, 19), (29.5, 16), (61.2, 16)] {
        let moved =
            move_faces_with_quality(&mut topo, joined, &[joined_cap], cap_height - 26.0, SAMPLED)
                .unwrap_or_else(|error| panic!("joined cap to {cap_height}: {error}"));
        assert_eq!(
            moved.quality,
            FaceMoveQuality::SampledCapJoin { stations: 256 }
        );
        let result = moved.result.solid;
        assert_eq!(solid_entity_counts(&topo, result).unwrap().0, faces);
        if faces == 19 {
            assert_descended_into_shoulder(&topo, result, cap_height);
        } else {
            assert_eq!(carrier_census(&topo, result), [7, 5, 2, 2]);
            assert_closed_solid(&topo, result, cap_height);
        }
        let volume = solid_volume(&topo, result, 0.002).unwrap();
        let fresh = fresh_descended_volume(cap_height);
        assert!(
            (volume - fresh).abs() <= fresh * 1e-6,
            "{cap_height}: {volume} against a single move's {fresh}"
        );
        assert_eq!(
            remus_io::arena_io::serialize_solid(&topo, joined).unwrap(),
            before
        );
    }
    // The joined cap cannot reach the block top either.
    for cap_height in [24.0, 23.5] {
        move_faces_with_quality(&mut topo, joined, &[joined_cap], cap_height - 26.0, SAMPLED)
            .expect_err("the joined cap must not reach the block top");
        assert_eq!(
            remus_io::arena_io::serialize_solid(&topo, joined).unwrap(),
            before
        );
    }
}

#[test]
fn block_top_rises_into_an_equal_radius_rim() {
    // An R2 shoulder and an R2 boss rim on the R6 boss, the block top 6 mm
    // below the cap: lowering the cap into the shoulder already joined the
    // blends, but raising the block top the same way was refused at every
    // rise past 2 mm. The top's bounding box covers the boss corner, so the
    // swept-region check took the rim torus for an obstacle, although the
    // whole top lies outside the R8 shoulder circle and the rim inside R6.
    let (mut topo, solid, top) = shoulder_with(29.0, 35.0, 2.0, 2.0);
    let source = remus_io::arena_io::serialize_solid(&topo, solid).unwrap();
    let source_volume = solid_volume(&topo, solid, 0.01).unwrap();
    let permission = Some(FaceMoveApproximation { stations: 256 });
    for distance in [3.0, 4.0] {
        let refusal = move_faces(&mut topo, solid, &[top], distance)
            .expect_err("an exact-only rise must stop at the fixed rim");
        assert!(
            refusal
                .to_string()
                .contains("moving blend reaches fixed rim face"),
            "{distance}: {refusal}"
        );
        let moved = move_faces_with_quality(&mut topo, solid, &[top], distance, permission)
            .unwrap_or_else(|error| panic!("rise by {distance}: {error}"));
        assert_eq!(
            moved.quality,
            FaceMoveQuality::SampledCapJoin { stations: 256 }
        );
        let moved = moved.result.solid;
        assert!(validate_solid(&topo, moved).unwrap().is_valid());
        top_at(&topo, moved, 29.0 + distance);
        top_at(&topo, moved, 35.0);
        assert!(solid_volume(&topo, moved, 0.01).unwrap() > source_volume);
        closed_mesh_volume(&topo, moved, 0.05);
        assert_eq!(
            remus_io::arena_io::serialize_solid(&topo, solid).unwrap(),
            source
        );
    }
}

/// Volumes of one face of a fresh equal-radius shoulder moved to each of
/// `distances`, every result a valid closed solid with both tops in place.
fn equal_radius_moves(cap: bool, distances: [f64; 3]) -> Vec<(f64, usize, FaceMoveQuality)> {
    let (mut topo, solid, top) = shoulder_with(29.0, 35.0, 2.0, 2.0);
    let face = if cap { top_at(&topo, solid, 35.0) } else { top };
    let source = remus_io::arena_io::serialize_solid(&topo, solid).unwrap();
    let permission = Some(FaceMoveApproximation { stations: 256 });
    distances
        .into_iter()
        .map(|distance| {
            let moved = move_faces_with_quality(&mut topo, solid, &[face], distance, permission)
                .unwrap_or_else(|error| panic!("move by {distance}: {error}"));
            let result = moved.result.solid;
            assert!(validate_solid(&topo, result).unwrap().is_valid());
            let (block, boss) = if cap {
                (29.0, 35.0 + distance)
            } else {
                (29.0 + distance, 35.0)
            };
            top_at(&topo, result, block);
            top_at(&topo, result, boss);
            closed_mesh_volume(&topo, result, 0.05);
            assert_eq!(
                remus_io::arena_io::serialize_solid(&topo, solid).unwrap(),
                source
            );
            (
                solid_volume(&topo, result, 0.01).unwrap(),
                solid_faces(&topo, result).unwrap().len(),
                moved.quality,
            )
        })
        .collect()
}

#[test]
fn equal_radius_shoulder_and_rim_share_their_spring_at_contact_onset() {
    // The R2 shoulder's spring on the R6 boss sits at the block top plus 2,
    // the R2 rim's at the cap less 2. Where they coincide the boss strip
    // between them closes to a curve: the shoulder hands over to the rim on
    // the existing spring, a tangent S-bend, from either side. The onset
    // builder took this incidence only for a shoulder wider than the rim,
    // so an equal pair fell to the corner-band contour, which refuses a
    // contour lying along an existing edge.
    for cap in [false, true] {
        let sense = if cap { -1.0 } else { 1.0 };
        let moves = equal_radius_moves(cap, [1.9 * sense, 2.0 * sense, 2.1 * sense]);
        let [
            (before, before_faces, _),
            (onset, onset_faces, quality),
            (after, after_faces, _),
        ] = moves[..]
        else {
            unreachable!()
        };
        assert_eq!(quality, FaceMoveQuality::SampledCapJoin { stations: 256 });
        // The onset keeps the separated topology: the closed strip's place
        // is taken by the shared spring, not by new corner bands.
        assert_eq!((before_faces, onset_faces, after_faces), (16, 16, 19));
        // Material grows with the block top and shrinks with the cap.
        let ordered = if cap {
            before > onset && onset > after
        } else {
            before < onset && onset < after
        };
        assert!(ordered, "cap={cap}: {before} {onset} {after}");
    }
}

#[test]
fn equal_radius_contact_onset_moves_again_from_either_face() {
    // A body left at contact onset carries the concave shoulder and the
    // convex rim tangent on one spring with one radius. Both faces move on
    // from there, apart or into the join: the shoulder as a joined shoulder
    // whose cap group may share its radius, the cap as a joined cap moving
    // its plane alone.
    let permission = Some(FaceMoveApproximation { stations: 256 });
    for cap in [false, true] {
        let (mut topo, source, top) = shoulder_with(29.0, 35.0, 2.0, 2.0);
        let (face, onset, level) = if cap {
            (top_at(&topo, source, 35.0), -2.0, 33.0)
        } else {
            (top, 2.0, 31.0)
        };
        let solid = move_faces_with_quality(&mut topo, source, &[face], onset, permission)
            .unwrap()
            .result
            .solid;
        let moved = top_at(&topo, solid, level);
        let before = remus_io::arena_io::serialize_solid(&topo, solid).unwrap();
        // Positive steps part a rising block top from the rim and lower
        // cap from the shoulder into a join; negative ones the converse.
        for (step, joined) in [(0.5, !cap), (-0.5, cap)] {
            let result = move_faces_with_quality(&mut topo, solid, &[moved], step, permission)
                .unwrap_or_else(|error| panic!("cap={cap} from onset by {step}: {error}"))
                .result
                .solid;
            assert!(validate_solid(&topo, result).unwrap().is_valid());
            top_at(&topo, result, level + step);
            assert_eq!(
                solid_faces(&topo, result).unwrap().len(),
                if joined { 19 } else { 16 },
                "cap={cap} by {step}"
            );
            closed_mesh_volume(&topo, result, 0.05);
            assert_eq!(
                remus_io::arena_io::serialize_solid(&topo, solid).unwrap(),
                before
            );
        }
    }
}

#[test]
fn joined_shoulder_ignores_an_equal_rim_on_another_boss() {
    use remus_math::mat::Mat4;
    use remus_operations::transform::transform_solid;

    // An R2 shoulder joined to its R1.8 rim, beside a second boss whose cap
    // carries an R2 rim: equal to the shoulder, so it qualifies by radius,
    // but it rounds another boss. Retreating the joined shoulder must pick
    // its own cap group, not refuse the two as ambiguous.
    let (mut topo, source, top) = shoulder_with(19.1, 28.5, 1.8, 2.0);
    let permission = Some(FaceMoveApproximation { stations: 256 });
    let post = make_cylinder(&mut topo, 3.0, 40.0).unwrap();
    let post_cap = top_at(&topo, post, 40.0);
    let rim_edges = face_edges(&topo, post_cap).unwrap();
    let post = fillet_cascade(&mut topo, post, &rim_edges, 2.0)
        .unwrap()
        .solid;
    transform_solid(&mut topo, post, &Mat4::translation(22.0, 10.0, 0.0)).unwrap();
    let body = boolean(&mut topo, BooleanOp::Fuse, source, post).unwrap();
    let top = {
        let _ = top;
        top_at(&topo, body, 19.1)
    };
    let joined = move_faces_with_quality(&mut topo, body, &[top], 6.0, permission)
        .unwrap_or_else(|error| panic!("join: {error}"));
    assert_eq!(
        joined.quality,
        FaceMoveQuality::SampledCapJoin { stations: 256 }
    );
    let joined = joined.result.solid;
    let shoulder = top_at(&topo, joined, 25.1);
    let retreat = move_faces_with_quality(&mut topo, joined, &[shoulder], -1.0, permission)
        .unwrap_or_else(|error| panic!("retreat: {error}"))
        .result
        .solid;
    assert!(validate_solid(&topo, retreat).unwrap().is_valid());
    top_at(&topo, retreat, 24.1);
    top_at(&topo, retreat, 28.5);
    top_at(&topo, retreat, 40.0);
}

/// The OpenZCAD body the user dragged, serialized from the session: a
/// 30 x 34 x 29 block fused with an R6 x 35 boss at its corner, the seam,
/// shoulder and block edges rounded R2 in one selection (approximate NURBS
/// mitres where they meet), the boss rim R2 and the remaining block top
/// edges R2 with sphere corners.
fn openzcad_boss_block(topo: &mut Topology) -> SolidId {
    remus_io::arena_io::deserialize_solids(
        include_bytes!("data/equal_radius_boss_block.arena.json"),
        topo,
    )
    .unwrap()[0]
}

#[test]
fn openzcad_boss_block_joins_from_either_top_and_moves_on() {
    // Dragging the cap down 4 mm joined the blends; dragging the block top
    // up 4 mm was refused, and so was any second drag of a joined top. The
    // block top's own R2 edge rounds and their sphere corners ride with it,
    // and the seam corners are approximate NURBS mitres.
    let permission = Some(FaceMoveApproximation { stations: 256 });
    let mut topo = Topology::new();
    let solid = openzcad_boss_block(&mut topo);
    let source = remus_io::arena_io::serialize_solid(&topo, solid).unwrap();
    for (height, distance) in [(29.0, 2.0), (29.0, 4.0), (35.0, -2.0), (35.0, -4.0)] {
        let face = top_at(&topo, solid, height);
        let moved = move_faces_with_quality(&mut topo, solid, &[face], distance, permission)
            .unwrap_or_else(|error| panic!("{height} by {distance}: {error}"));
        assert_eq!(
            moved.quality,
            FaceMoveQuality::SampledCapJoin { stations: 256 }
        );
        let moved = moved.result.solid;
        assert!(validate_solid(&topo, moved).unwrap().is_valid());
        let level = height + distance;
        top_at(&topo, moved, level);
        top_at(&topo, moved, if height < 30.0 { 35.0 } else { 29.0 });
        if distance.abs() > 3.0 {
            let again = top_at(&topo, moved, level);
            for step in [0.5, -0.5] {
                let result = move_faces_with_quality(&mut topo, moved, &[again], step, permission)
                    .unwrap_or_else(|error| panic!("{height} by {distance} then {step}: {error}"))
                    .result
                    .solid;
                assert!(validate_solid(&topo, result).unwrap().is_valid());
                top_at(&topo, result, level + step);
            }
        }
        assert_eq!(
            remus_io::arena_io::serialize_solid(&topo, solid).unwrap(),
            source
        );
    }
}

/// The flush boss block built from scratch: an R6 boss on the corner of a
/// 30 x 34 block, both `height` tall, its two seams rounded first and then
/// every convex top and far vertical edge, all R2. Each fillet's coplanar
/// leftovers are unified first, as a modeller merges them.
fn flush_boss_block(topo: &mut Topology, height: f64) -> SolidId {
    let boss = make_cylinder(topo, 6.0, height).unwrap();
    let block = make_box(topo, 30.0, 34.0, height).unwrap();
    let solid = boolean(topo, BooleanOp::Fuse, boss, block).unwrap();
    remus_operations::heal::unify_faces(topo, solid).unwrap();
    let ends = |topo: &Topology, edge| {
        let edge = topo.edge(edge).unwrap();
        (
            topo.vertex(edge.start()).unwrap().point(),
            topo.vertex(edge.end()).unwrap().point(),
        )
    };
    let vertical_at = |topo: &Topology, solid, x: f64, y: f64| {
        solid_edges(topo, solid)
            .unwrap()
            .into_iter()
            .filter(|&edge| {
                let (a, b) = ends(topo, edge);
                (a.z() - b.z()).abs() > 1.0
                    && [a, b]
                        .iter()
                        .all(|p| (p.x() - x).abs() < 1e-6 && (p.y() - y).abs() < 1e-6)
            })
            .collect::<Vec<_>>()
    };
    let mut seams = vertical_at(topo, solid, 6.0, 0.0);
    seams.extend(vertical_at(topo, solid, 0.0, 6.0));
    let solid = fillet_cascade(topo, solid, &seams, 2.0).unwrap().solid;
    remus_operations::heal::unify_faces(topo, solid).unwrap();
    let mut convex: Vec<_> = solid_edges(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&edge| {
            let (a, b) = ends(topo, edge);
            (a.z() - height).abs() < 1e-6 && (b.z() - height).abs() < 1e-6
        })
        .collect();
    for (x, y) in [(30.0, 0.0), (30.0, 34.0), (0.0, 34.0)] {
        convex.extend(vertical_at(topo, solid, x, y));
    }
    let rounded = fillet_cascade(topo, solid, &convex, 2.0).unwrap();
    assert!(rounded.failed.is_empty());
    rounded.solid
}

fn assert_same_body(topo: &Topology, actual: SolidId, expected: SolidId, label: &str) {
    assert!(validate_solid(topo, actual).unwrap().is_valid(), "{label}");
    let volume = |solid| solid_volume(topo, solid, 0.001).unwrap();
    let area = |solid| -> f64 {
        solid_faces(topo, solid)
            .unwrap()
            .into_iter()
            .map(|face| face_area(topo, face, 0.001).unwrap())
            .sum()
    };
    let (v, w) = (volume(actual), volume(expected));
    let (a, b) = (area(actual), area(expected));
    assert!((v - w).abs() < 1e-6 * w, "{label}: volume {v} vs {w}");
    assert!((a - b).abs() < 1e-6 * b, "{label}: area {a} vs {b}");
    let kinds = |solid| {
        let mut kinds: Vec<_> = solid_faces(topo, solid)
            .unwrap()
            .into_iter()
            .map(|face| std::mem::discriminant(topo.face(face).unwrap().surface()))
            .map(|kind| format!("{kind:?}"))
            .collect();
        kinds.compact_sort_unstable();
        kinds
    };
    assert_eq!(kinds(actual), kinds(expected), "{label}: face carriers");
}

#[test]
fn openzcad_boss_block_moves_flush_from_either_top() {
    // Raising the block top 6 mm, or lowering the cap 6 mm, brings the two
    // tops into one plane. The boss wall between them, the joined shoulder
    // and rim and the approximate seam mitres vanish; what is left is the
    // part a modeller would round from scratch, exact throughout.
    let permission = Some(FaceMoveApproximation { stations: 256 });
    let mut topo = Topology::new();
    let solid = openzcad_boss_block(&mut topo);
    let source = remus_io::arena_io::serialize_solid(&topo, solid).unwrap();
    let expected: [(f64, SolidId); 2] = [
        (35.0, flush_boss_block(&mut topo, 35.0)),
        (29.0, flush_boss_block(&mut topo, 29.0)),
    ];
    for (height, distance, level) in [(29.0, 6.0, 35.0), (35.0, -6.0, 29.0)] {
        let face = top_at(&topo, solid, height);
        let moved = move_faces_with_quality(&mut topo, solid, &[face], distance, permission)
            .unwrap_or_else(|error| panic!("{height} by {distance}: {error}"));
        // Every carrier is exact, so the move reports no sampled corner.
        assert_eq!(moved.quality, FaceMoveQuality::Exact);
        let moved = moved.result.solid;
        let reference = expected
            .iter()
            .find(|(h, _)| (*h - level).abs() < 1e-9)
            .unwrap()
            .1;
        assert_same_body(&topo, moved, reference, &format!("{height} by {distance}"));
        // One top remains, and it moves on exactly either way.
        let top = top_at(&topo, moved, level);
        for step in [0.5, -0.5] {
            let again = move_faces_with_quality(&mut topo, moved, &[top], step, permission)
                .unwrap_or_else(|error| panic!("{height} by {distance} then {step}: {error}"));
            assert_eq!(again.quality, FaceMoveQuality::Exact);
            assert!(
                validate_solid(&topo, again.result.solid)
                    .unwrap()
                    .is_valid()
            );
        }
    }
    assert_eq!(
        remus_io::arena_io::serialize_solid(&topo, solid).unwrap(),
        source
    );
}

#[test]
fn openzcad_boss_block_reaches_flush_from_a_joined_top() {
    // A top already joined to the boss's rounds goes flush on a second drag
    // from either side, and the result is the same as in one drag.
    let permission = Some(FaceMoveApproximation { stations: 256 });
    let mut topo = Topology::new();
    let expected: [(f64, SolidId); 2] = [
        (35.0, flush_boss_block(&mut topo, 35.0)),
        (29.0, flush_boss_block(&mut topo, 29.0)),
    ];
    for (height, steps) in [
        (29.0, [4.0, 2.0]),
        (29.0, [5.5, 0.5]),
        (35.0, [-4.0, -2.0]),
        (35.0, [-5.0, -1.0]),
    ] {
        let mut solid = openzcad_boss_block(&mut topo);
        let mut level = height;
        for distance in steps {
            let face = top_at(&topo, solid, level);
            solid = move_faces_with_quality(&mut topo, solid, &[face], distance, permission)
                .unwrap_or_else(|error| panic!("{height} by {steps:?}: {error}"))
                .result
                .solid;
            level += distance;
        }
        let reference = expected
            .iter()
            .find(|(h, _)| (*h - level).abs() < 1e-9)
            .unwrap()
            .1;
        assert_same_body(&topo, solid, reference, &format!("{height} by {steps:?}"));
    }
}

#[test]
fn openzcad_boss_block_still_refuses_past_flush() {
    // Past flush the boss would step down from the block, a shape the cap
    // reconstruction does not build. The refusal leaves the source intact.
    let permission = Some(FaceMoveApproximation { stations: 256 });
    let mut topo = Topology::new();
    let solid = openzcad_boss_block(&mut topo);
    let source = remus_io::arena_io::serialize_solid(&topo, solid).unwrap();
    for (height, distance) in [(29.0, 6.5), (35.0, -6.5)] {
        let face = top_at(&topo, solid, height);
        assert!(
            move_faces_with_quality(&mut topo, solid, &[face], distance, permission).is_err(),
            "{height} by {distance}"
        );
    }
    assert_eq!(
        remus_io::arena_io::serialize_solid(&topo, solid).unwrap(),
        source
    );
    let face = top_at(&topo, solid, 29.0);
    let joined = move_faces_with_quality(&mut topo, solid, &[face], 4.0, permission)
        .unwrap()
        .result
        .solid;
    let joined_source = remus_io::arena_io::serialize_solid(&topo, joined).unwrap();
    let face = top_at(&topo, joined, 33.0);
    assert!(move_faces_with_quality(&mut topo, joined, &[face], 2.5, permission).is_err());
    assert_eq!(
        remus_io::arena_io::serialize_solid(&topo, joined).unwrap(),
        joined_source
    );
}

#[test]
fn flush_boss_block_keeps_a_sealed_cavity() {
    // A void deep in the block is untouched by the boss's tops going flush
    // and stays the solid's own inner shell.
    let permission = Some(FaceMoveApproximation { stations: 256 });
    let mut topo = Topology::new();
    let solid = openzcad_boss_block(&mut topo);
    let void = make_box(&mut topo, 4.0, 4.0, 4.0).unwrap();
    remus_operations::transform::transform_solid(
        &mut topo,
        void,
        &remus_math::mat::Mat4::translation(18.0, 18.0, 4.0),
    )
    .unwrap();
    let hollow = boolean(&mut topo, BooleanOp::Cut, solid, void).unwrap();
    assert_eq!(topo.solid(hollow).unwrap().inner_shells().len(), 1);
    let expected = flush_boss_block(&mut topo, 35.0);
    let face = top_at(&topo, hollow, 29.0);
    let moved = move_faces_with_quality(&mut topo, hollow, &[face], 6.0, permission)
        .unwrap()
        .result
        .solid;
    assert!(validate_solid(&topo, moved).unwrap().is_valid());
    assert_eq!(topo.solid(moved).unwrap().inner_shells().len(), 1);
    let (v, w) = (
        solid_volume(&topo, moved, 0.001).unwrap(),
        solid_volume(&topo, expected, 0.001).unwrap() - 64.0,
    );
    assert!((v - w).abs() < 1e-6 * w, "volume {v} vs {w}");
}

/// A hollow copy of the user's body: a sealed 4 mm void deep in the block.
fn hollow_boss_block(topo: &mut Topology) -> SolidId {
    let solid = openzcad_boss_block(topo);
    let void = make_box(topo, 4.0, 4.0, 4.0).unwrap();
    remus_operations::transform::transform_solid(
        topo,
        void,
        &remus_math::mat::Mat4::translation(18.0, 18.0, 4.0),
    )
    .unwrap();
    boolean(topo, BooleanOp::Cut, solid, void).unwrap()
}

/// Every face of `result` resolves, and every edge and vertex carries an
/// event of `op`.
fn assert_journal_covers(
    topo: &Topology,
    result: SolidId,
    op: remus_topology::journal::OpId,
    map: &remus_operations::evolution::EvolutionMap,
    label: &str,
) {
    use remus_topology::journal::EntityKey;
    assert!(map.unresolved.is_empty(), "{label}: {:?}", map.unresolved);
    let journal = topo.journal();
    let keys = solid_edges(topo, result)
        .unwrap()
        .into_iter()
        .map(|edge| EntityKey::edge(edge.index()))
        .chain(
            remus_topology::explorer::solid_vertices(topo, result)
                .unwrap()
                .into_iter()
                .map(|vertex| EntityKey::vertex(vertex.index())),
        );
    for key in keys {
        let recorded = journal.ordinal_of(key).is_some_and(|ordinal| {
            journal
                .events_for(ordinal)
                .iter()
                .any(|(event, _)| *event == op)
        });
        assert!(recorded, "{label}: {key:?} has no event of the move");
    }
}

#[test]
fn flush_boss_block_records_complete_history() {
    // A flush rebuild is exact, yet its new boundaries still take the cap
    // builder's construction ancestry, and the untouched cavity's faces
    // survive by name.
    let permission = Some(FaceMoveApproximation { stations: 256 });
    let mut topo = Topology::new();
    let solid = hollow_boss_block(&mut topo);
    let face = top_at(&topo, solid, 29.0);
    let (journaled, quality) = remus_operations::journal_ops::move_faces_journaled_with_quality(
        &mut topo,
        solid,
        &[face],
        6.0,
        permission,
    )
    .unwrap();
    assert_eq!(quality, FaceMoveQuality::Exact);
    assert_journal_covers(
        &topo,
        journaled.solid,
        journaled.op,
        &journaled.map,
        "journaled",
    );
    let mut prepared = PreparedFaceMove::prepare(&topo, solid, &[face]).unwrap();
    let (prepared, quality) = prepared
        .move_faces_journaled_with_quality(&mut topo, 6.0, permission)
        .unwrap();
    assert_eq!(quality, FaceMoveQuality::Exact);
    assert_journal_covers(
        &topo,
        prepared.solid,
        prepared.op,
        &prepared.map,
        "prepared",
    );
}

/// A joined OpenZCAD boss block with its top raised (`distance > 0`) or its
/// cap lowered (`distance < 0`) by `distance`, checked closed at the cap
/// join's closure deflection and at display deflections; the moved body's
/// volume.
fn wedged_boss_block(topo: &mut Topology, solid: SolidId, distance: f64) -> (SolidId, f64) {
    let permission = Some(FaceMoveApproximation { stations: 256 });
    let height = if distance > 0.0 { 29.0 } else { 35.0 };
    let face = top_at(topo, solid, height);
    let moved = move_faces_with_quality(topo, solid, &[face], distance, permission)
        .unwrap_or_else(|error| panic!("{distance}: {error}"));
    assert_eq!(
        moved.quality,
        FaceMoveQuality::SampledCapJoin { stations: 256 },
        "{distance}"
    );
    let moved = moved.result.solid;
    assert!(
        validate_solid(topo, moved).unwrap().is_valid(),
        "{distance}"
    );
    top_at(topo, moved, height + distance);
    for deflection in [0.0029, 0.01, 0.05] {
        closed_mesh_volume(topo, moved, deflection);
    }
    (moved, solid_volume(topo, moved, 0.01).unwrap())
}

#[test]
fn openzcad_boss_block_closes_where_the_cap_ball_wedges() {
    // From about 4.6 mm into the 6 mm join, the cap's R2 ball rolling on
    // the seam corner (an R2 canal turning from the seam into the shoulder)
    // reaches the shoulder before the corner ends: it touches the cap, the
    // canal and the shoulder at once. The canal band rolled on past it, its
    // centre contour folding back to the node, and poked up to 0.06 mm
    // through the shoulder. From 5.4 to 5.8 the fold broke the mesh:
    // lowered caps refused with boundary and non-manifold edges, raised
    // block tops published bodies whose display mesh had gaps. Just below
    // 4.6 the contour loops over itself by a fraction of a micron.
    let mut topo = Topology::new();
    let solid = openzcad_boss_block(&mut topo);
    let source = remus_io::arena_io::serialize_solid(&topo, solid).unwrap();
    for sense in [1.0, -1.0] {
        let mut previous = None;
        for depth in [4.5, 4.55, 4.6, 5.0, 5.4, 5.5, 5.8, 5.95] {
            let (moved, volume) = wedged_boss_block(&mut topo, solid, depth * sense);
            assert_eq!(solid_faces(&topo, moved).unwrap().len(), 27, "{depth}");
            // Material grows with the block top and shrinks with the cap.
            if let Some(last) = previous {
                assert!(
                    (volume - last) * sense > 0.0,
                    "{depth}: {last} then {volume}"
                );
            }
            previous = Some(volume);
        }
    }
    assert_eq!(
        remus_io::arena_io::serialize_solid(&topo, solid).unwrap(),
        source
    );
}

#[test]
fn openzcad_boss_block_moves_on_from_a_wedged_cap_ball() {
    // From a wedged join the moved face goes on, deeper or back, and lands
    // on the same body one move to the end depth builds; retreating past
    // contact onset separates the cap from the shoulder again.
    let permission = Some(FaceMoveApproximation { stations: 256 });
    for sense in [1.0, -1.0] {
        let mut topo = Topology::new();
        let solid = openzcad_boss_block(&mut topo);
        let (wedged, _) = wedged_boss_block(&mut topo, solid, 5.5 * sense);
        let level = if sense > 0.0 { 34.5 } else { 29.5 };
        let face = top_at(&topo, wedged, level);
        let before = remus_io::arena_io::serialize_solid(&topo, wedged).unwrap();
        for (step, faces) in [(0.3, 27), (-0.5, 27), (-3.6, 24)] {
            let moved =
                move_faces_with_quality(&mut topo, wedged, &[face], step * sense, permission)
                    .unwrap_or_else(|error| panic!("5.5 then {step} ({sense}): {error}"))
                    .result
                    .solid;
            assert!(validate_solid(&topo, moved).unwrap().is_valid());
            assert_eq!(solid_faces(&topo, moved).unwrap().len(), faces);
            closed_mesh_volume(&topo, moved, 0.0029);
            let volume = solid_volume(&topo, moved, 0.01).unwrap();
            let height = if sense > 0.0 { 29.0 } else { 35.0 };
            let source_face = top_at(&topo, solid, height);
            let direct = move_faces_with_quality(
                &mut topo,
                solid,
                &[source_face],
                (5.5 + step) * sense,
                permission,
            )
            .unwrap()
            .result
            .solid;
            let direct = solid_volume(&topo, direct, 0.01).unwrap();
            assert!(
                (volume - direct).abs() <= direct * 1e-6,
                "5.5 then {step} ({sense}): {volume} against one move's {direct}"
            );
            assert_eq!(
                remus_io::arena_io::serialize_solid(&topo, wedged).unwrap(),
                before
            );
        }
    }
}

#[test]
fn wedged_cap_bands_keep_their_station_budget() {
    // Later blend edits read a joined cap band's section count back as
    // their station budget and require the cap's bands to agree on it. A
    // wedged canal band carries extra sections past its wedged ball, so its
    // rolled stations make room for them.
    for (stations, distance) in [(256, 5.5), (256, -5.0), (2048, -5.5), (32, 4.6), (16, -5.5)] {
        let mut topo = Topology::new();
        let solid = openzcad_boss_block(&mut topo);
        let height = if distance > 0.0 { 29.0 } else { 35.0 };
        let face = top_at(&topo, solid, height);
        let moved = move_faces_with_quality(
            &mut topo,
            solid,
            &[face],
            distance,
            Some(FaceMoveApproximation { stations }),
        )
        .unwrap_or_else(|error| panic!("{stations} by {distance}: {error}"))
        .result
        .solid;
        closed_mesh_volume(&topo, moved, 0.0029);
        let cap = top_at(
            &topo,
            moved,
            if distance > 0.0 {
                35.0
            } else {
                35.0 + distance
            },
        );
        let mut bands = 0;
        for edge in face_edges(&topo, cap).unwrap() {
            for other in solid_faces(&topo, moved).unwrap() {
                if other == cap || !face_edges(&topo, other).unwrap().contains(&edge) {
                    continue;
                }
                if let remus_topology::face::FaceSurface::Nurbs(surface) =
                    topo.face(other).unwrap().surface()
                {
                    assert_eq!(
                        surface.control_points()[0].len(),
                        stations,
                        "{stations} by {distance}"
                    );
                    bands += 1;
                }
            }
        }
        assert_eq!(bands, 2, "{stations} by {distance}");
    }
}
