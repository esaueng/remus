//! Analytic oracles for solid-scoped face thickening.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::OperationsError;
use remus_operations::classify::{
    PointClassification::{Inside, Outside},
    classify_point,
};
use remus_operations::measure::{mass_properties, solid_volume};
use remus_operations::primitives::{make_box, make_cone, make_cylinder, make_sphere, make_torus};
use remus_operations::thicken::thicken_faces;
use remus_operations::transform::transform_solid;
use remus_operations::validate::{
    ValidationOptions, validate_solid, validate_solid_with_budget_probes,
};
use remus_topology::Topology;
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

fn counts(t: &Topology) -> [usize; 9] {
    [
        t.num_vertices(),
        t.num_edges(),
        t.num_wires(),
        t.num_faces(),
        t.num_shells(),
        t.num_solids(),
        t.num_coedges(),
        t.num_loops(),
        t.num_pcurves(),
    ]
}

fn check(t: &Topology, src: SolidId, result: SolidId, volume: f64) {
    assert!(validate_solid(t, result).unwrap().is_valid());
    let mass = mass_properties(t, result).unwrap().mass;
    let routed = solid_volume(t, result, 0.01).unwrap();
    assert!((mass - volume).abs() < volume * 1e-7, "{mass} vs {volume}");
    assert!(
        (routed - volume).abs() < volume * 1e-3,
        "{routed} vs {volume}"
    );
    let vertices = solid_vertices(t, src).unwrap();
    assert!(
        solid_vertices(t, result)
            .unwrap()
            .iter()
            .all(|v| !vertices.contains(v))
    );
    let edges = solid_edges(t, src).unwrap();
    assert!(
        solid_edges(t, result)
            .unwrap()
            .iter()
            .all(|e| !edges.contains(e))
    );
}

fn placement() -> Mat4 {
    Mat4::translation(-14.75, 12.5, 7.875) * Mat4::rotation_x(0.43) * Mat4::rotation_z(-0.71)
}

#[test]
fn either_hemisphere_selects_the_whole_sphere() {
    let mut t = Topology::new();
    let r = 4.25;
    let src = make_sphere(&mut t, r, 11).unwrap();
    let m = placement();
    transform_solid(&mut t, src, &m).unwrap();
    let ids = solid_faces(&t, src).unwrap();
    let ball_volume = |radius: f64| 4.0 * PI / 3.0 * radius.powi(3);
    for picks in [vec![ids[0]], vec![ids[1]], vec![ids[1], ids[0], ids[1]]] {
        for d in [0.75, -1.25] {
            let before = t.num_solids();
            let result = thicken_faces(&mut t, src, &picks, d).unwrap();
            assert_eq!(t.num_solids(), before + 1);
            let (inner, outer) = (r.min(r + d), r.max(r + d));
            check(&t, src, result, ball_volume(outer) - ball_volume(inner));
            let s = t.solid(result).unwrap();
            assert_eq!(s.inner_shells().len(), 1);
            let (_, probes) =
                validate_solid_with_budget_probes(&t, result, &ValidationOptions::default())
                    .unwrap();
            assert_eq!(probes.shells.len(), 2);
            for (i, shell, radius, sign) in [
                (0, s.outer_shell(), outer, 1.0),
                (1, s.inner_shells()[0], inner, -1.0),
            ] {
                let faces = t.shell(shell).unwrap().faces();
                assert_eq!(faces.len(), 2);
                let signed = probes.shells[i].signed_volume;
                assert!(
                    (signed - sign * ball_volume(radius)).abs() < 1e-6,
                    "{signed}"
                );
                for &id in faces {
                    let f = t.face(id).unwrap();
                    assert_eq!(f.is_reversed(), i == 1);
                    let FaceSurface::Sphere(sphere) = f.surface() else {
                        panic!("unexpected wall")
                    };
                    assert_eq!(sphere.center(), Point3::new(-14.75, 12.5, 7.875));
                    assert!((sphere.radius() - radius).abs() < 1e-12);
                }
            }
            for (z, expected) in [
                (0.0, Outside),
                (inner - 0.15, Outside),
                (r + d * 0.5, Inside),
                (-r - d * 0.5, Inside),
                (outer + 0.15, Outside),
            ] {
                let p = m.mul_point(Point3::new(0.0, 0.0, z));
                assert_eq!(
                    classify_point(&t, result, p, 0.01, 1e-7).unwrap(),
                    expected,
                    "{z}"
                );
            }
            assert_eq!(solid_faces(&t, src).unwrap(), ids);
            assert!((mass_properties(&t, src).unwrap().mass - ball_volume(r)).abs() < 1e-6);
        }
    }
}

#[test]
fn slab_and_joined_rectangles_in_a_moved_frame() {
    let mut t = Topology::new();
    let src = make_box(&mut t, 7.0, 5.0, 3.0).unwrap();
    let m = placement();
    transform_solid(&mut t, src, &m).unwrap();
    let faces = solid_faces(&t, src).unwrap();
    let (top, front) = (faces[1], faces[2]);
    for d in [0.6_f64, -0.9] {
        let slab = thicken_faces(&mut t, src, &[top, top], d).unwrap();
        check(&t, src, slab, 35.0 * d.abs());
        let joined = thicken_faces(&mut t, src, &[front, top], d).unwrap();
        check(&t, src, joined, 7.0 * d.abs() * (5.0 + 3.0 + d));
        for (y, z, expected) in [
            (-d / 2.0, 3.0 + d / 2.0, Inside),
            (2.5, 3.0 + d / 2.0, Inside),
            (-d / 2.0, 1.5, Inside),
            (2.5, 1.5, Outside),
            (-1.2, 4.2, Outside),
        ] {
            let p = m.mul_point(Point3::new(3.5, y, z));
            assert_eq!(classify_point(&t, joined, p, 0.01, 1e-7).unwrap(), expected);
        }
    }
}

#[test]
fn reentrant_rectangles_trim_outward_and_extend_inward() {
    use remus_math::tolerance::Tolerance;
    use remus_math::vec::Vec3;
    use remus_operations::extrude::extrude;
    use remus_topology::builder::make_planar_face;
    use remus_topology::explorer::face_vertices;

    let tol = Tolerance::new();
    for m in [Mat4::identity(), placement()] {
        let mut t = Topology::new();
        // A 6 by 4 notch in an 8 by 7 prism, with the reentrant edge on Z.
        let points = [
            (-2., -3.),
            (6., -3.),
            (6., 0.),
            (0., 0.),
            (0., 4.),
            (-2., 4.),
        ]
        .map(|(x, y)| Point3::new(x, y, 0.0));
        let profile = make_planar_face(&mut t, &points, tol.linear).unwrap();
        let src = extrude(&mut t, profile, Vec3::new(0.0, 0.0, 1.0), 5.0).unwrap();
        let faces = solid_faces(&t, src).unwrap();
        let picks: Vec<_> = faces
            .iter()
            .copied()
            .filter(|&face| {
                let points: Vec<_> = face_vertices(&t, face)
                    .unwrap()
                    .into_iter()
                    .map(|v| t.vertex(v).unwrap().point())
                    .collect();
                points.contains(&Point3::new(0.0, 0.0, 0.0))
                    && points.contains(&Point3::new(0.0, 0.0, 5.0))
            })
            .collect();
        let [a, b] = picks[..] else {
            panic!("expected two notch faces")
        };
        transform_solid(&mut t, src, &m).unwrap();
        let vertices = |t: &Topology| {
            solid_vertices(t, src)
                .unwrap()
                .into_iter()
                .map(|id| (id, t.vertex(id).unwrap().point()))
                .collect::<Vec<_>>()
        };
        let original = vertices(&t);
        for picks in [[a, b], [b, a]] {
            for d in [1.0_f64, -0.75] {
                let result = thicken_faces(&mut t, src, &picks, d).unwrap();
                // Two strips, subtracting the overlap or adding the mitre.
                check(&t, src, result, 5.0 * d.abs() * (6.0 + 4.0 - d));
                assert_eq!(solid_faces(&t, result).unwrap().len(), 8);
                for (x, y, expected) in [
                    (d / 2.0, d / 2.0, Inside),
                    (d / 2.0, 3.5, Inside),
                    (5.5, d / 2.0, Inside),
                    (1.5, 1.5, Outside),
                    (-1.0, -1.0, Outside),
                    (d / 2.0, 4.5, Outside),
                    (6.5, d / 2.0, Outside),
                ] {
                    let p = m.mul_point(Point3::new(x, y, 2.5));
                    assert_eq!(
                        classify_point(&t, result, p, 0.01, tol.linear).unwrap(),
                        expected
                    );
                }
            }
            for d in [4.0 - tol.linear / 2.0, 4.0, 4.5, 7.0] {
                assert!(matches!(
                    refused(&mut t, src, &picks, d),
                    OperationsError::Unsupported { .. }
                ));
            }
        }
        assert_eq!(vertices(&t), original);
        assert_eq!(solid_faces(&t, src).unwrap(), faces);
        assert!(validate_solid(&t, src).unwrap().is_valid());
        assert!((mass_properties(&t, src).unwrap().mass - 160.0).abs() < 1e-7);
    }
}

fn refused(t: &mut Topology, src: SolidId, picks: &[FaceId], d: f64) -> OperationsError {
    let before = counts(t);
    let error = thicken_faces(t, src, picks, d).unwrap_err();
    assert_eq!(counts(t), before);
    error
}

#[test]
fn rejects_invalid_picks_collapses_and_unproved_spheres_atomically() {
    let mut t = Topology::new();
    let src = make_sphere(&mut t, 3.0, 8).unwrap();
    let ids = solid_faces(&t, src).unwrap();
    let other = make_box(&mut t, 5.0, 6.0, 7.0).unwrap();
    let box_ids = solid_faces(&t, other).unwrap();
    for picks in [vec![], vec![box_ids[0]], vec![ids[0], box_ids[1]]] {
        assert!(matches!(
            refused(&mut t, src, &picks, 1.0),
            OperationsError::InvalidInput { .. }
        ));
    }
    for d in [0.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(matches!(
            refused(&mut t, src, &ids, d),
            OperationsError::InvalidInput { .. }
        ));
    }
    for d in [-3.0, -4.0] {
        assert!(matches!(
            refused(&mut t, src, &ids[..1], d),
            OperationsError::Unsupported { .. }
        ));
    }
    for (selection, d) in [
        (&box_ids[..2], 0.5),
        (&box_ids[..3], 0.5),
        (&box_ids[1..3], -6.0),
    ] {
        assert!(matches!(
            refused(&mut t, other, selection, d),
            OperationsError::Unsupported { .. }
        ));
    }

    // A real hollow sphere has the same outer equator but is not a ball.
    let hollow = thicken_faces(&mut t, src, &ids, 0.5).unwrap();
    for id in solid_faces(&t, hollow).unwrap() {
        assert!(matches!(
            refused(&mut t, hollow, &[id], 0.25),
            OperationsError::Unsupported { .. }
        ));
    }
    t.face_mut(ids[1]).unwrap().set_reversed(true);
    assert!(matches!(
        refused(&mut t, src, &ids[..1], 0.5),
        OperationsError::Unsupported { .. }
    ));
    t.face_mut(ids[1]).unwrap().set_reversed(false);
    // Keep the carriers and incidences intact but corrupt one exact arc.
    let edge = solid_edges(&t, src).unwrap()[0];
    t.edge_mut(edge).unwrap().set_trim(Some((0.0, 0.25)));
    assert!(matches!(
        refused(&mut t, src, &ids[..1], 0.5),
        OperationsError::Unsupported { .. }
    ));
}

#[test]
fn a_genuine_hemisphere_with_a_flat_base_stays_a_hemisphere() {
    let mut t = Topology::new();
    let src = make_sphere(&mut t, 3.0, 12).unwrap();
    let ids = solid_faces(&t, src).unwrap();
    t.face_mut(ids[1]).unwrap().set_surface(FaceSurface::Plane {
        normal: remus_math::vec::Vec3::new(0.0, 0.0, -1.0),
        d: 0.0,
    });
    assert!(validate_solid(&t, src).unwrap().is_valid());
    let result = thicken_faces(&mut t, src, &ids[..1], 1.0).unwrap();
    check(&t, src, result, 2.0 * PI / 3.0 * (64.0 - 27.0));
    assert!(t.solid(result).unwrap().inner_shells().is_empty());
    assert_eq!(
        classify_point(&t, result, Point3::new(0.0, 0.0, -3.5), 0.01, 1e-7).unwrap(),
        Outside
    );
}

#[test]
fn a_split_plane_is_never_swept_in_part() {
    let mut t = Topology::new();
    let src = make_box(&mut t, 6.0, 6.0, 4.0).unwrap();
    let top = solid_faces(&t, src).unwrap()[1];
    let ring =
        [(1.0, 1.0), (3.0, 1.0), (3.0, 3.0), (1.0, 3.0)].map(|(x, y)| Point3::new(x, y, 4.0));
    let split = remus_operations::imprint::imprint_planar_polygon(&mut t, src, top, &ring).unwrap();
    for face in [split.inner_face, split.surround_face] {
        assert!(matches!(
            refused(&mut t, split.solid, &[face], 1.0),
            OperationsError::Unsupported { .. }
        ));
    }
}

#[test]
fn analytic_walls_keep_their_normal_fields_and_refuse_folds() {
    let mut t = Topology::new();
    let tube = make_cylinder(&mut t, 3.0, 8.0).unwrap();
    let ring = make_torus(&mut t, 6.0, 2.0, 12).unwrap();
    let cone = make_cone(&mut t, 4.0, 1.0, 4.0).unwrap();
    for src in [tube, ring, cone] {
        transform_solid(&mut t, src, &placement()).unwrap();
        let ids = solid_faces(&t, src).unwrap();
        let wall = *ids
            .iter()
            .find(|&&id| !t.face(id).unwrap().surface().is_planar())
            .unwrap();
        for d in [0.5_f64, -0.25] {
            let result = thicken_faces(&mut t, src, &[wall], d).unwrap();
            let volume = if src == tube {
                PI * 8.0 * ((3.0 + d).powi(2) - 9.0).abs()
            } else if src == ring {
                2.0 * PI * PI * 6.0 * ((2.0 + d).powi(2) - 4.0).abs()
            } else {
                // Pappus: a 5 by |d| rectangle with radial motion 4d/5.
                2.0 * PI * (2.5 + 0.4 * d) * 5.0 * d.abs()
            };
            check(&t, src, result, volume);
        }
        let limit = if src == tube {
            -3.0
        } else if src == ring {
            -2.0
        } else {
            -1.25
        };
        for d in [limit, limit - 0.5] {
            assert!(matches!(
                refused(&mut t, src, &[wall], d),
                OperationsError::Unsupported { .. }
            ));
        }
        if src == ring {
            assert!(matches!(
                refused(&mut t, src, &[wall], 4.0),
                OperationsError::Unsupported { .. }
            ));
        } else {
            assert!(matches!(
                refused(&mut t, src, &ids, 0.25),
                OperationsError::Unsupported { .. }
            ));
        }
    }
}

#[test]
fn circular_profile_normalization_leaves_the_donor_untouched() {
    let mut t = Topology::new();
    let src = make_cylinder(&mut t, 2.0, 4.0).unwrap();
    let cap = solid_faces(&t, src).unwrap()[2];
    let rim = remus_topology::explorer::face_edges(&t, cap).unwrap()[0];
    // A legacy closed circle starts at its vertex and has no stored trim.
    let circle = remus_math::curves::Circle3D::new_with_ref(
        Point3::new(0.0, 0.0, 4.0),
        remus_math::vec::Vec3::new(0.0, 0.0, 1.0),
        2.0,
        remus_math::vec::Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    t.edge_mut(rim)
        .unwrap()
        .set_curve(remus_topology::edge::EdgeCurve::Circle(circle));
    let slab = thicken_faces(&mut t, src, &[cap], 0.5).unwrap();
    check(&t, src, slab, 2.0 * PI);
    assert_eq!(t.edge(rim).unwrap().trim(), None);
}

#[test]
fn invalid_result_rolls_back_allocated_topology() {
    let mut t = Topology::new();
    let src = make_box(&mut t, 5.0, 6.0, 4.0).unwrap();
    transform_solid(&mut t, src, &Mat4::translation(0.0, 0.0, 2.0_f64.powi(33))).unwrap();
    let ids = solid_faces(&t, src).unwrap();
    // The requested displacement exceeds linear tolerance but is smaller
    // than half a spacing of the top plane's Z coordinate. The new rails
    // collapse, so post-construction validation must veto the whole result.
    let error = refused(&mut t, src, &ids[1..2], 2.0e-7);
    assert!(
        matches!(error, OperationsError::BodyValidationFailed { .. }),
        "{error}"
    );
    assert!(validate_solid(&t, src).unwrap().is_valid());
}

#[test]
fn a_flipped_side_invalidates_even_an_intact_top_pick() {
    let mut t = Topology::new();
    let src = make_box(&mut t, 7.0, 5.0, 3.0).unwrap();
    let faces = solid_faces(&t, src).unwrap();
    t.face_mut(faces[2]).unwrap().set_reversed(true);
    assert!(t.build_adjacency(src).unwrap().is_manifold());
    assert!(!validate_solid(&t, src).unwrap().is_valid());
    for picks in [&faces[1..2], &faces[2..3], &faces[1..3]] {
        assert!(matches!(
            refused(&mut t, src, picks, 0.5),
            OperationsError::Unsupported { .. }
        ));
    }
}

#[test]
fn a_reversed_bore_wall_is_a_valid_source() {
    use remus_operations::boolean::{BooleanOp, boolean};

    let mut t = Topology::new();
    let block = make_box(&mut t, 10.0, 10.0, 4.0).unwrap();
    let tool = make_cylinder(&mut t, 2.0, 6.0).unwrap();
    transform_solid(&mut t, tool, &Mat4::translation(5.0, 5.0, -1.0)).unwrap();
    let src = boolean(&mut t, BooleanOp::Cut, block, tool).unwrap();
    let wall = solid_faces(&t, src)
        .unwrap()
        .into_iter()
        .find(|&id| matches!(t.face(id).unwrap().surface(), FaceSurface::Cylinder(_)))
        .unwrap();
    assert!(t.face(wall).unwrap().is_reversed());
    assert!(validate_solid(&t, src).unwrap().is_valid());
    for d in [0.5_f64, -0.5] {
        let result = thicken_faces(&mut t, src, &[wall], d).unwrap();
        check(&t, src, result, 4.0 * PI * ((2.0 - d).powi(2) - 4.0).abs());
    }
}

#[test]
fn a_cylinder_partition_stays_a_seam_across_an_exact_nurbs_conversion() {
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::face::Face;
    use remus_topology::shell::Shell;
    use remus_topology::solid::Solid;
    use remus_topology::wire::{OrientedEdge, Wire};

    let mut t = Topology::new();
    // Add an upper band between the two top rims. Its lower circle is
    // shared with the analytic wall below, with opposite traversal.
    let low = make_cylinder(&mut t, 2.0, 3.0).unwrap();
    let high = make_cylinder(&mut t, 2.0, 6.0).unwrap();
    let lower = solid_faces(&t, low).unwrap();
    let cap = solid_faces(&t, high).unwrap()[2];
    let rim = |id| remus_topology::explorer::face_edges(&t, id).unwrap()[0];
    let (mid, top) = (rim(lower[2]), rim(cap));
    let seam = t.add_edge(Edge::new(
        t.edge(mid).unwrap().start(),
        t.edge(top).unwrap().start(),
        EdgeCurve::Line,
    ));
    let wire = t.add_wire(
        Wire::new(
            vec![
                OrientedEdge::new(mid, true),
                OrientedEdge::new(seam, true),
                OrientedEdge::new(top, false),
                OrientedEdge::new(seam, false),
            ],
            true,
        )
        .unwrap(),
    );
    let cylinder = t.face(lower[0]).unwrap().surface().clone();
    let FaceSurface::Cylinder(c) = &cylinder else {
        panic!("expected a cylinder")
    };
    let rational = FaceSurface::Nurbs(c.to_nurbs(3.0, 6.0).unwrap());
    let upper = t.add_face(Face::new(wire, vec![], cylinder));
    let shell = t.add_shell(Shell::new(vec![lower[0], lower[1], upper, cap]).unwrap());
    let src = t.add_solid(Solid::new(shell, vec![]));
    for converted in [false, true] {
        if converted {
            t.face_mut(upper).unwrap().set_surface(rational.clone());
        }
        let report = validate_solid(&t, src).unwrap();
        assert!(report.is_valid(), "{report:?}");
        for wall in [lower[0], upper] {
            assert!(matches!(
                refused(&mut t, src, &[wall], 0.5),
                OperationsError::Unsupported { .. }
            ));
        }
    }
}
