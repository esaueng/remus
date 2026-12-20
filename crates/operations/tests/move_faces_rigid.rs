//! Material oracles for rigid support placement, in local and world coordinates.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::extrude::extrude;
use remus_operations::measure::solid_volume;
use remus_operations::multi_move::move_faces_rigid;
use remus_operations::primitives::make_box;
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::builder::{make_circle_edge, make_polygon_wire};
use remus_topology::explorer::{face_vertices, solid_faces, solid_vertices};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::wire::{OrientedEdge, Wire};

const Z: Vec3 = Vec3::new(0., 0., 1.);

fn frames() -> [Mat4; 2] {
    [
        Mat4::identity(),
        Mat4::translation(147., -27., 8.) * Mat4::rotation_z(0.78) * Mat4::rotation_x(-0.65),
    ]
}

fn planar(t: &Topology, s: SolidId, n: Vec3, p: Point3) -> FaceId {
    solid_faces(t, s)
        .unwrap()
        .into_iter()
        .find(|&id| {
            let f = t.face(id).unwrap();
            f.effective_plane_normal()
                .is_some_and(|v| v.dot(n) > 1. - 1e-12)
                && face_vertices(t, id)
                    .unwrap()
                    .into_iter()
                    .all(|v| (t.vertex(v).unwrap().point() - p).dot(n).abs() < 1e-8)
        })
        .unwrap()
}

fn material(t: &Topology, s: SolidId, p: Point3, inside: bool) {
    assert_eq!(
        classify_point(t, s, p, 0.01, 1e-7).unwrap(),
        if inside {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        },
        "{p:?}"
    );
}

fn volume(t: &Topology, s: SolidId, expected: f64) {
    assert!(validate_solid(t, s).unwrap().is_valid());
    let got = solid_volume(t, s, 0.001).unwrap();
    assert!((got - expected).abs() < 1e-6, "{got} != {expected}");
}

fn counts(t: &Topology) -> [usize; 9] {
    [
        t.num_vertices(),
        t.num_edges(),
        t.num_wires(),
        t.num_faces(),
        t.num_shells(),
        t.num_solids(),
        t.num_loops(),
        t.num_coedges(),
        t.num_pcurves(),
    ]
}

fn refused(t: &mut Topology, s: SolidId, faces: &[FaceId], m: &Mat4) {
    let before = counts(t);
    let positions = solid_vertices(t, s)
        .unwrap()
        .into_iter()
        .map(|v| (v, t.vertex(v).unwrap().point()))
        .collect::<Vec<_>>();
    move_faces_rigid(t, s, faces, m).expect_err("unsafe placement");
    assert_eq!(counts(t), before);
    for (id, p) in positions {
        assert_eq!(t.vertex(id).unwrap().point(), p);
    }
    assert!(validate_solid(t, s).unwrap().is_valid());
}

#[test]
fn tilted_side_meets_fixed_caps_at_their_original_heights() {
    for frame in frames() {
        let mut t = Topology::new();
        let s = make_box(&mut t, 10., 8., 6.).unwrap();
        let side = planar(&t, s, Vec3::new(1., 0., 0.), Point3::new(10., 0., 0.));
        transform_solid(&mut t, s, &frame).unwrap();
        for slope in [-0.4_f64, 0.3] {
            let turn = Mat4::translation(10., 0., 0.)
                * Mat4::rotation_y(slope.atan())
                * Mat4::translation(-10., 0., 0.);
            let m = frame * turn * frame.inverse().unwrap();
            let out = move_faces_rigid(&mut t, s, &[side], &m).unwrap();
            volume(&t, out, 48. * (10. + 3. * slope));
            for z in [0.25, 3., 5.75] {
                let wall = 10. + slope * z;
                for dx in [-0.01, 0.01] {
                    material(
                        &t,
                        out,
                        frame.mul_point(Point3::new(wall + dx, 3., z)),
                        dx < 0.,
                    );
                }
            }
        }
        volume(&t, s, 480.);
    }
}

fn prism(t: &mut Topology, outline: &[(f64, f64)], hole: bool) -> SolidId {
    let points = outline
        .iter()
        .map(|&(x, y)| Point3::new(x, y, 0.))
        .collect::<Vec<_>>();
    let outer = make_polygon_wire(t, &points, 1e-7).unwrap();
    let mut inner = Vec::new();
    if hole {
        let circle = make_circle_edge(t, Point3::new(4., 4., 0.), Z, 1.5, 1e-7).unwrap();
        inner.push(t.add_wire(Wire::new(vec![OrientedEdge::new(circle, false)], true).unwrap()));
    }
    let f = t.add_face(Face::new(
        outer,
        inner,
        FaceSurface::Plane { normal: Z, d: 0. },
    ));
    extrude(t, f, Z, 4.).unwrap()
}

fn notch(t: &mut Topology, second: bool) -> (SolidId, [FaceId; 3]) {
    let mut outline = vec![(0., 0.), (20., 0.), (20., 10.)];
    if second {
        outline.extend([(14., 10.), (14., 7.), (11., 7.), (11., 10.)]);
    }
    outline.extend([(6., 10.), (6., 7.), (4., 7.), (4., 10.), (0., 10.)]);
    let s = prism(t, &outline, false);
    let left = planar(t, s, Vec3::new(1., 0., 0.), Point3::new(4., 0., 0.));
    let right = planar(t, s, Vec3::new(-1., 0., 0.), Point3::new(6., 0., 0.));
    let back = solid_faces(t, s)
        .unwrap()
        .into_iter()
        .find(|&id| {
            face_vertices(t, id).unwrap().into_iter().all(|v| {
                let p = t.vertex(v).unwrap().point();
                (p.y() - 7.).abs() < 1e-8 && p.x() < 7.
            })
        })
        .unwrap();
    (s, [left, back, right])
}

#[test]
fn notch_can_travel_more_than_its_width() {
    for frame in frames() {
        let mut t = Topology::new();
        let (s, faces) = notch(&mut t, false);
        transform_solid(&mut t, s, &frame).unwrap();
        let shift =
            frame.mul_point(Point3::new(6., 0., 0.)) - frame.mul_point(Point3::new(0., 0., 0.));
        let out = move_faces_rigid(
            &mut t,
            s,
            &faces,
            &Mat4::translation(shift.x(), shift.y(), shift.z()),
        )
        .unwrap();
        for (x, in_source, in_result) in [
            (5., false, true),
            (9., true, true),
            (11., true, false),
            (13., true, true),
        ] {
            let p = frame.mul_point(Point3::new(x, 9., 2.));
            material(&t, s, p, in_source);
            material(&t, out, p, in_result);
        }
        volume(&t, out, 776.);
        volume(&t, s, 776.);
    }
}

#[test]
fn notch_cannot_touch_overlap_or_pass_a_second_notch() {
    let mut t = Topology::new();
    let (s, faces) = notch(&mut t, true);
    for dx in [5., 6., 11., -4.] {
        refused(&mut t, s, &faces, &Mat4::translation(dx, 0., 0.));
    }
    volume(&t, s, 740.);
}

#[test]
fn lateral_bore_move_fills_the_old_hole_without_moving_the_plate() {
    for frame in frames() {
        let mut t = Topology::new();
        let s = prism(&mut t, &[(0., 0.), (16., 0.), (16., 10.), (0., 10.)], true);
        let faces = solid_faces(&t, s).unwrap();
        let wall = *faces
            .iter()
            .find(|&&f| matches!(t.face(f).unwrap().surface(), FaceSurface::Cylinder(_)))
            .unwrap();
        let side = planar(&t, s, Vec3::new(1., 0., 0.), Point3::new(16., 0., 0.));
        refused(&mut t, s, &[wall], &Mat4::translation(10.5, 0., 0.));
        refused(&mut t, s, &[wall], &Mat4::translation(13., 0., 0.));
        refused(&mut t, s, &[wall], &Mat4::translation(1., 0., 1.));
        refused(&mut t, s, &[side], &Mat4::translation(-12., 0., 0.));
        transform_solid(&mut t, s, &frame).unwrap();
        let shift =
            frame.mul_point(Point3::new(6., 2., 0.)) - frame.mul_point(Point3::new(0., 0., 0.));
        let out = move_faces_rigid(
            &mut t,
            s,
            &[wall],
            &Mat4::translation(shift.x(), shift.y(), shift.z()),
        )
        .unwrap();
        for z in [0.1, 2., 3.9] {
            let old = frame.mul_point(Point3::new(4., 4., z));
            let new = frame.mul_point(Point3::new(10., 6., z));
            material(&t, s, old, false);
            material(&t, s, new, true);
            material(&t, out, old, true);
            material(&t, out, new, false);
            material(&t, out, frame.mul_point(Point3::new(11.51, 6., z)), true);
        }
        volume(&t, out, 640. - 9. * std::f64::consts::PI);
    }
}

#[test]
fn reject_nonrigid_placements_bad_selections_and_inversions_atomically() {
    let mut t = Topology::new();
    let s = make_box(&mut t, 10., 8., 6.).unwrap();
    let top = planar(&t, s, Z, Point3::new(0., 0., 6.));
    let other = make_box(&mut t, 1., 1., 1.).unwrap();
    let foreign = solid_faces(&t, other).unwrap()[0];
    for faces in [&[][..], &[top, top], &[foreign]] {
        refused(&mut t, s, faces, &Mat4::identity());
    }
    let mut projective = Mat4::identity();
    projective.0[3][2] = 0.1;
    let mut shear = Mat4::identity();
    shear.0[0][1] = 0.2;
    for m in [
        Mat4::scale(-1., 1., 1.),
        Mat4::scale(1e120, 1e120, 1e120),
        Mat4::scale(1.001, 1.001, 1.001),
        Mat4::scale(2., 0.5, 1.),
        shear,
        projective,
        Mat4::translation(0., f64::NAN, 0.),
        Mat4::translation(0., 0., -6.),
        Mat4::translation(0., 0., -7.),
        Mat4::rotation_x(std::f64::consts::PI),
    ] {
        refused(&mut t, s, &[top], &m);
    }
    for dz in [0., -5.9, 2.] {
        let out = move_faces_rigid(&mut t, s, &[top], &Mat4::translation(15., -20., dz)).unwrap();
        volume(&t, out, 80. * (6. + dz));
    }
    volume(&t, s, 480.);
    volume(&t, other, 1.);
}

#[test]
fn one_patch_moves_the_complete_split_bore_after_step_exchange() {
    use remus_topology::edge::{Edge, EdgeCurve};
    use remus_topology::vertex::Vertex;
    use std::f64::consts::{PI, TAU};
    let mut t = Topology::new();
    let outer = make_polygon_wire(
        &mut t,
        &[
            Point3::new(0., 0., 0.),
            Point3::new(16., 0., 0.),
            Point3::new(16., 10., 0.),
            Point3::new(0., 10., 0.),
        ],
        1e-7,
    )
    .unwrap();
    let ring = make_circle_edge(&mut t, Point3::new(4., 4., 0.), Z, 1.5, 1e-7).unwrap();
    let a = t.edge(ring).unwrap().start();
    let curve = t.edge(ring).unwrap().curve().clone();
    let EdgeCurve::Circle(c) = &curve else {
        unreachable!()
    };
    let b = t.add_vertex(Vertex::new(c.evaluate(PI), 1e-7));
    let arcs = [(b, a, PI, TAU), (a, b, 0., PI)].map(|(start, end, u, v)| {
        let mut e = Edge::new(start, end, curve.clone());
        e.set_trim(Some((u, v)));
        OrientedEdge::new(t.add_edge(e), false)
    });
    let hole = t.add_wire(Wire::new(arcs.to_vec(), true).unwrap());
    let f = t.add_face(Face::new(
        outer,
        vec![hole],
        FaceSurface::Plane { normal: Z, d: 0. },
    ));
    let s = extrude(&mut t, f, Z, 4.).unwrap();
    let step = remus_io::step::write_step(&t, &[s]).unwrap();
    let mut imported = Topology::new();
    let source = remus_io::step::read_step(&step, &mut imported).unwrap()[0];
    let walls = solid_faces(&imported, source)
        .unwrap()
        .into_iter()
        .filter(|&id| {
            matches!(
                imported.face(id).unwrap().surface(),
                FaceSurface::Cylinder(_)
            )
        })
        .collect::<Vec<_>>();
    assert_eq!(walls.len(), 2);
    let moved = move_faces_rigid(
        &mut imported,
        source,
        &walls[..1],
        &Mat4::translation(5., 1., 0.),
    )
    .unwrap();
    volume(&imported, moved, 640. - 9. * PI);
    material(&imported, moved, Point3::new(4., 4., 2.), true);
    material(&imported, moved, Point3::new(9., 5., 2.), false);
    material(&imported, source, Point3::new(4., 4., 2.), false);
}

#[test]
fn opposite_skew_edges_remain_separate_during_a_tetrahedron_edit() {
    use remus_topology::{
        builder::make_planar_face_from_wire,
        edge::{Edge, EdgeCurve},
        shell::Shell,
        solid::Solid,
        vertex::Vertex,
    };
    let mut t = Topology::new();
    let v = [
        Point3::new(0., 0., 0.),
        Point3::new(2., 0., 0.),
        Point3::new(0., 2., 0.),
        Point3::new(0., 0., 3.),
    ]
    .map(|p| t.add_vertex(Vertex::new(p, 1e-7)));
    let [ab, bc, ca, ad, bd, cd] = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
        .map(|(a, b)| t.add_edge(Edge::new(v[a], v[b], EdgeCurve::Line)));
    let faces = [
        [(ca, false), (bc, false), (ab, false)],
        [(ab, true), (bd, true), (ad, false)],
        [(bc, true), (cd, true), (bd, false)],
        [(ca, true), (ad, true), (cd, false)],
    ]
    .map(|edges| {
        let wire = t.add_wire(
            Wire::new(
                edges
                    .into_iter()
                    .map(|(e, f)| OrientedEdge::new(e, f))
                    .collect(),
                true,
            )
            .unwrap(),
        );
        make_planar_face_from_wire(&mut t, wire).unwrap()
    });
    let shell = t.add_shell(Shell::new(faces.to_vec()).unwrap());
    let s = t.add_solid(Solid::new(shell, vec![]));
    volume(&t, s, 2.);
    for dz in [0., -1.] {
        let placed =
            move_faces_rigid(&mut t, s, &faces[..1], &Mat4::translation(0., 0., dz)).unwrap();
        volume(&t, placed, 2. * ((3. - dz) / 3.).powi(3));
    }
}

#[test]
fn slight_uniform_scaling_is_not_a_rigid_motion() {
    let mut t = Topology::new();
    let s = make_box(&mut t, 10., 10., 1e9).unwrap();
    let top = planar(&t, s, Z, Point3::new(0., 0., 1e9));
    for k in [1. + 2e-13, 1. - 2e-13] {
        let before = counts(&t);
        assert!(matches!(
            move_faces_rigid(&mut t, s, &[top], &Mat4::scale(k, k, k)),
            Err(remus_operations::OperationsError::InvalidInput { .. })
        ));
        assert_eq!(counts(&t), before);
    }
}

#[test]
fn a_translation_expressed_in_a_rotated_frame_still_moves_a_bore() {
    let mut t = Topology::new();
    let s = prism(&mut t, &[(0., 0.), (16., 0.), (16., 10.), (0., 10.)], true);
    let wall = solid_faces(&t, s)
        .unwrap()
        .into_iter()
        .find(|&f| matches!(t.face(f).unwrap().surface(), FaceSurface::Cylinder(_)))
        .unwrap();
    let frame = Mat4::rotation_z(0.78) * Mat4::rotation_x(-0.65);
    transform_solid(&mut t, s, &frame).unwrap();
    let mut motion = Mat4::identity();
    for i in 0..3 {
        for j in 0..3 {
            motion.0[i][j] = (0..3).map(|k| frame.0[i][k] * frame.0[j][k]).sum();
        }
        motion.0[i][3] = 6. * frame.0[i][0] + 2. * frame.0[i][1];
    }
    assert_ne!(motion.0[0][..3], Mat4::identity().0[0][..3]);
    let moved = move_faces_rigid(&mut t, s, &[wall], &motion).unwrap();
    volume(&t, moved, 640. - 9. * std::f64::consts::PI);
    material(&t, moved, frame.mul_point(Point3::new(4., 4., 2.)), true);
    material(&t, moved, frame.mul_point(Point3::new(10., 6., 2.)), false);
    let conjugated = frame * Mat4::translation(6., 2., 0.) * frame.inverse().unwrap();
    let again = move_faces_rigid(&mut t, s, &[wall], &conjugated).unwrap();
    volume(&t, again, 640. - 9. * std::f64::consts::PI);
    material(&t, again, frame.mul_point(Point3::new(10., 6., 2.)), false);
    // A turn with a resolvable antisymmetric part remains a turn.
    refused(
        &mut t,
        s,
        &[wall],
        &(Mat4::rotation_z(f64::EPSILON) * motion),
    );
}

#[test]
fn a_symmetric_residual_cannot_move_a_distant_support() {
    let mut t = Topology::new();
    let s = make_box(&mut t, 10., 10., 1e12).unwrap();
    let top = planar(&t, s, Z, Point3::new(0., 0., 1e12));
    let x = planar(&t, s, Vec3::new(1., 0., 0.), Point3::new(10., 0., 0.));
    let m = Mat4::translation(1., 0., 1.) * Mat4::scale(1., 1., 1.0_f64.next_up());
    refused(&mut t, s, &[top, x], &m);
}

#[test]
fn a_translated_support_past_all_material_is_invalid() {
    use remus_operations::OperationsError;
    for frame in frames() {
        let mut t = Topology::new();
        let s = make_box(&mut t, 7., 9., 4.).unwrap();
        let top = planar(&t, s, Z, Point3::new(0., 0., 4.));
        transform_solid(&mut t, s, &frame).unwrap();
        let shift = |z| frame * Mat4::translation(0., 0., z) * frame.inverse().unwrap();
        let before = counts(&t);
        let err = move_faces_rigid(&mut t, s, &[top], &shift(-4.25)).unwrap_err();
        assert!(matches!(err, OperationsError::InvalidInput { .. }), "{err}");
        assert_eq!(counts(&t), before);
        let tiny = -4. - remus_math::tolerance::Tolerance::new().linear / 2.;
        let err = move_faces_rigid(&mut t, s, &[top], &shift(tiny)).unwrap_err();
        assert!(matches!(err, OperationsError::Unsupported { .. }), "{err}");
        assert_eq!(counts(&t), before);
        let thin = move_faces_rigid(&mut t, s, &[top], &shift(-3.75)).unwrap();
        volume(&t, thin, 7. * 9. * 0.25);
        volume(&t, s, 252.);
    }
}
