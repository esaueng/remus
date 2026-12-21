//! Feature model unit tests on natively built parts.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_topology::Topology;
use remus_topology::face::{FaceId, FaceSurface};
use remus_topology::solid::SolidId;

use super::*;
use crate::boolean::{BooleanOp, boolean};
use crate::primitives::{make_box, make_cylinder};
use crate::transform::transform_solid;

fn bx(t: &mut Topology, lo: [f64; 3], hi: [f64; 3]) -> SolidId {
    let s = make_box(t, hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]).unwrap();
    transform_solid(t, s, &Mat4::translation(lo[0], lo[1], lo[2])).unwrap();
    s
}

fn cyl(t: &mut Topology, x: f64, y: f64, z0: f64, z1: f64, r: f64) -> SolidId {
    let s = make_cylinder(t, r, z1 - z0).unwrap();
    transform_solid(t, s, &Mat4::translation(x, y, z0)).unwrap();
    s
}

fn block(t: &mut Topology) -> SolidId {
    bx(t, [0.0, 0.0, 0.0], [100.0, 60.0, 20.0])
}

fn cut(t: &mut Topology, a: SolidId, b: SolidId) -> SolidId {
    boolean(t, BooleanOp::Cut, a, b).unwrap()
}

fn fuse(t: &mut Topology, a: SolidId, b: SolidId) -> SolidId {
    boolean(t, BooleanOp::Fuse, a, b).unwrap()
}

/// The cylinder face of radius `r`.
fn cylinder_face(t: &Topology, s: SolidId, r: f64) -> FaceId {
    remus_topology::explorer::solid_faces(t, s)
        .unwrap()
        .into_iter()
        .find(|&f| {
            matches!(t.face(f).unwrap().surface(),
                FaceSurface::Cylinder(c) if (c.radius() - r).abs() < 1e-9)
        })
        .expect("cylinder face")
}

/// The planar face with outward normal `n` at level `level` along it.
fn plane_face(t: &Topology, s: SolidId, n: Vec3, level: f64) -> FaceId {
    remus_topology::explorer::solid_faces(t, s)
        .unwrap()
        .into_iter()
        .find(|&f| {
            let face = t.face(f).unwrap();
            let Some(normal) = face.effective_plane_normal() else {
                return false;
            };
            let vertex = remus_topology::explorer::face_vertices(t, f).unwrap()[0];
            let p = t.vertex(vertex).unwrap().point() - Point3::new(0.0, 0.0, 0.0);
            normal.dot(n) > 1.0 - 1e-9 && (normal.dot(p) - level).abs() < 1e-7
        })
        .expect("plane face")
}

fn value(reading: &FeatureReading, name: Parameter) -> f64 {
    reading.parameter(name).expect("parameter").value
}

fn volume(t: &Topology, s: SolidId) -> f64 {
    crate::measure::solid_volume(t, s, 0.01).unwrap()
}

fn holed(t: &mut Topology, x: f64, y: f64, z0: f64, r: f64) -> SolidId {
    let b = block(t);
    let c = cyl(t, x, y, z0, 21.0, r);
    cut(t, b, c)
}

#[test]
fn feature_model_reads_through_and_blind_holes() {
    let mut t = Topology::new();
    let s = holed(&mut t, 30.0, 30.0, -1.0, 5.0);
    let reading = feature_at(&t, s, cylinder_face(&t, s, 5.0)).unwrap();
    assert_eq!(reading.kind, FeatureKind::ThroughHole);
    assert!((value(&reading, Parameter::Radius) - 5.0).abs() < 1e-9);
    assert!(reading.parameter(Parameter::Depth).is_none());
    let Feature::Axial(axial) = &reading.feature else {
        panic!("axial");
    };
    assert!(axial.through);
    assert_eq!(axial.sense, MaterialSense::Remove);
    assert!((axial.stages[0].depths[1] - 20.0).abs() < 1e-9);
    assert!(reading.deletable.is_editable());
    assert_eq!(reading.quality, FeatureQuality::Exact);
    assert!((reading.volume.unwrap() - std::f64::consts::PI * 25.0 * 20.0).abs() < 1e-6);

    let mut t = Topology::new();
    let s = holed(&mut t, 30.0, 30.0, 12.0, 5.0);
    let floor = plane_face(&t, s, Vec3::new(0.0, 0.0, 1.0), 12.0);
    let reading = feature_at(&t, s, floor).unwrap();
    assert_eq!(reading.kind, FeatureKind::BlindHole);
    assert!((value(&reading, Parameter::Depth) - 8.0).abs() < 1e-9);
    let Feature::Axial(axial) = &reading.feature else {
        panic!("axial");
    };
    assert!((axial.origin - Point3::new(30.0, 30.0, 20.0)).length() < 1e-9);
    assert!((axial.direction - Vec3::new(0.0, 0.0, -1.0)).length() < 1e-12);
    assert_eq!(axial.end_face, Some(floor));
}

#[test]
fn feature_model_reads_counterbore_boss_pocket_pad_and_slot() {
    let mut t = Topology::new();
    let s = holed(&mut t, 30.0, 30.0, -1.0, 4.0);
    let c = cyl(&mut t, 30.0, 30.0, 15.0, 21.0, 7.0);
    let s = cut(&mut t, s, c);
    let reading = feature_at(&t, s, cylinder_face(&t, s, 4.0)).unwrap();
    assert_eq!(reading.kind, FeatureKind::Counterbore);
    assert!((value(&reading, Parameter::StageRadius(0)) - 7.0).abs() < 1e-9);
    assert!((value(&reading, Parameter::StageRadius(1)) - 4.0).abs() < 1e-9);
    assert!((value(&reading, Parameter::StageDepth(0)) - 5.0).abs() < 1e-9);

    let mut t = Topology::new();
    let b = block(&mut t);
    let c = cyl(&mut t, 70.0, 30.0, 20.0, 30.0, 8.0);
    let s = fuse(&mut t, b, c);
    let reading = feature_at(&t, s, cylinder_face(&t, s, 8.0)).unwrap();
    assert_eq!(reading.kind, FeatureKind::Boss);
    assert!((value(&reading, Parameter::Radius) - 8.0).abs() < 1e-9);
    assert!((value(&reading, Parameter::Height) - 10.0).abs() < 1e-9);

    let mut t = Topology::new();
    let b = block(&mut t);
    let p = bx(&mut t, [35.0, 20.0, 14.0], [65.0, 40.0, 21.0]);
    let s = cut(&mut t, b, p);
    let floor = plane_face(&t, s, Vec3::new(0.0, 0.0, 1.0), 14.0);
    let reading = feature_at(&t, s, floor).unwrap();
    assert_eq!(reading.kind, FeatureKind::Pocket);
    assert!((value(&reading, Parameter::Depth) - 6.0).abs() < 1e-9);
    assert!((value(&reading, Parameter::Length) - 30.0).abs() < 1e-9);
    assert!((value(&reading, Parameter::Width) - 20.0).abs() < 1e-9);
    assert_eq!(reading.faces.len(), 5);
    // A wall reads the same pocket.
    let wall = plane_face(&t, s, Vec3::new(-1.0, 0.0, 0.0), -65.0);
    assert_eq!(feature_at(&t, s, wall).unwrap().faces, reading.faces);

    let mut t = Topology::new();
    let b = block(&mut t);
    let p = bx(&mut t, [40.0, 20.0, 20.0], [60.0, 40.0, 28.0]);
    let s = fuse(&mut t, b, p);
    let cap = plane_face(&t, s, Vec3::new(0.0, 0.0, 1.0), 28.0);
    let reading = feature_at(&t, s, cap).unwrap();
    assert_eq!(reading.kind, FeatureKind::Pad);
    assert!((value(&reading, Parameter::Height) - 8.0).abs() < 1e-9);

    let mut t = Topology::new();
    let b = block(&mut t);
    let p = bx(&mut t, [-1.0, 25.0, 10.0], [101.0, 35.0, 21.0]);
    let s = cut(&mut t, b, p);
    let floor = plane_face(&t, s, Vec3::new(0.0, 0.0, 1.0), 10.0);
    let reading = feature_at(&t, s, floor).unwrap();
    assert_eq!(reading.kind, FeatureKind::ThroughSlot);
    assert!((value(&reading, Parameter::Width) - 10.0).abs() < 1e-9);
    assert!((value(&reading, Parameter::Depth) - 10.0).abs() < 1e-9);
    assert!(reading.parameter(Parameter::Length).is_none());
}

#[test]
fn feature_model_falls_back_to_faces_with_reasons() {
    let mut t = Topology::new();
    let s = block(&mut t);
    let top = plane_face(&t, s, Vec3::new(0.0, 0.0, 1.0), 20.0);
    let reading = feature_at(&t, s, top).unwrap();
    assert_eq!(reading.kind, FeatureKind::Faces);
    let Feature::Faces(faces) = &reading.feature else {
        panic!("faces");
    };
    assert_eq!(faces.declined.len(), 3);
    assert!(reading.parameters.is_empty());
}

#[test]
fn feature_model_edits_a_through_hole() {
    let mut t = Topology::new();
    let s = holed(&mut t, 30.0, 30.0, -1.0, 5.0);
    let face = cylinder_face(&t, s, 5.0);
    let reading = feature_at(&t, s, face).unwrap();
    let expect = FeatureExpectation::of(&reading);
    let v0 = volume(&t, s);

    // Radius.
    let edited = edit_feature(
        &mut t,
        s,
        &FeatureEditSpec {
            face,
            expect: expect.clone(),
            edit: FeatureEdit::SetParameter {
                parameter: Parameter::Radius,
                value: 7.0,
            },
        },
    )
    .unwrap();
    assert_eq!(edited.route, FeatureEditRoute::ResizeCylindricalFace);
    let expected = v0 - std::f64::consts::PI * (49.0 - 25.0) * 20.0;
    assert!((volume(&t, edited.solid) - expected).abs() < 1e-6 * v0);

    // Move.
    let moved = edit_feature(
        &mut t,
        s,
        &FeatureEditSpec {
            face,
            expect: expect.clone(),
            edit: FeatureEdit::Move {
                translation: Vec3::new(20.0, 0.0, 0.0),
            },
        },
    )
    .unwrap();
    assert_eq!(moved.route, FeatureEditRoute::Boolean);
    assert!((volume(&t, moved.solid) - v0).abs() < 1e-6 * v0);
    let classes = crate::classify::classify_points(
        &t,
        moved.solid,
        &[Point3::new(30.0, 30.0, 10.0), Point3::new(50.0, 30.0, 10.0)],
        0.01,
        1e-7,
    )
    .unwrap();
    assert_eq!(
        classes,
        vec![
            crate::classify::PointClassification::Inside,
            crate::classify::PointClassification::Outside
        ]
    );

    // Pattern.
    let patterned = edit_feature(
        &mut t,
        s,
        &FeatureEditSpec {
            face,
            expect,
            edit: FeatureEdit::Pattern {
                translations: vec![Vec3::new(15.0, 0.0, 0.0), Vec3::new(30.0, 0.0, 0.0)],
            },
        },
    )
    .unwrap();
    let hole = std::f64::consts::PI * 25.0 * 20.0;
    assert!((volume(&t, patterned.solid) - (v0 - 2.0 * hole)).abs() < 1e-6 * v0);
}

#[test]
fn feature_model_refuses_with_the_arena_unchanged() {
    let mut t = Topology::new();
    let s = holed(&mut t, 30.0, 30.0, -1.0, 5.0);
    let face = cylinder_face(&t, s, 5.0);
    let reading = feature_at(&t, s, face).unwrap();
    let slots = t.allocated_slot_count();
    let refuse = |t: &mut Topology, spec: FeatureEditSpec| {
        let error = edit_feature(t, s, &spec).unwrap_err();
        assert_eq!(t.allocated_slot_count(), slots, "{error}");
        error
    };

    // Stale radius.
    let mut stale = FeatureExpectation::of(&reading);
    stale.parameters[0].1 = 6.0;
    let error = refuse(
        &mut t,
        FeatureEditSpec {
            face,
            expect: stale,
            edit: FeatureEdit::Delete,
        },
    );
    assert!(matches!(
        error,
        OperationsError::FeatureEdit(FeatureEditError::Stale { .. })
    ));

    // A foreign face.
    let other = block(&mut t);
    let slots = t.allocated_slot_count();
    let foreign = plane_face(&t, other, Vec3::new(0.0, 0.0, 1.0), 20.0);
    let error = edit_feature(
        &mut t,
        s,
        &FeatureEditSpec {
            face: foreign,
            expect: FeatureExpectation::of(&reading),
            edit: FeatureEdit::Delete,
        },
    )
    .unwrap_err();
    assert_eq!(t.allocated_slot_count(), slots);
    assert!(matches!(
        error,
        OperationsError::FeatureEdit(FeatureEditError::ForeignFace { .. })
    ));

    // A pattern instance off the block collides.
    let refuse = |t: &mut Topology, spec: FeatureEditSpec| {
        let error = edit_feature(t, s, &spec).unwrap_err();
        assert_eq!(t.allocated_slot_count(), slots, "{error}");
        error
    };
    let error = refuse(
        &mut t,
        FeatureEditSpec {
            face,
            expect: FeatureExpectation::of(&reading),
            edit: FeatureEdit::Pattern {
                translations: vec![Vec3::new(20.0, 0.0, 0.0), Vec3::new(75.0, 0.0, 0.0)],
            },
        },
    );
    assert!(
        matches!(
            error,
            OperationsError::FeatureEdit(FeatureEditError::Collision { instance: 2, .. })
        ),
        "{error}"
    );

    // A move along the axis.
    let error = refuse(
        &mut t,
        FeatureEditSpec {
            face,
            expect: FeatureExpectation::of(&reading),
            edit: FeatureEdit::Move {
                translation: Vec3::new(0.0, 0.0, 3.0),
            },
        },
    );
    assert!(matches!(
        error,
        OperationsError::FeatureEdit(FeatureEditError::UnsupportedEdit { .. })
    ));

    // An unknown parameter.
    let error = refuse(
        &mut t,
        FeatureEditSpec {
            face,
            expect: FeatureExpectation::of(&reading),
            edit: FeatureEdit::SetParameter {
                parameter: Parameter::Depth,
                value: 4.0,
            },
        },
    );
    assert!(matches!(
        error,
        OperationsError::FeatureEdit(FeatureEditError::UnknownParameter { .. })
    ));
}

#[test]
fn large_part_refuses_hidden_cavity_copy_and_slight_overlap_pattern() {
    // Counterexample 1: small blind hole (R=1, D=10) on a large stepped plate
    // (1000x1000x100 with a raised x>=500 deck up to z=110). Copying by
    // (+500, 0, 0) puts the opening inside material and would cut a sealed
    // internal cavity if volume tolerance scaled only with the whole part.
    let mut t = Topology::new();
    let base = bx(&mut t, [0.0, 0.0, 0.0], [1000.0, 1000.0, 100.0]);
    let deck = bx(&mut t, [500.0, 0.0, 99.0], [1000.0, 1000.0, 110.0]);
    let stepped = boolean(&mut t, BooleanOp::Fuse, base, deck).unwrap();
    let hole = cyl(&mut t, 250.0, 500.0, 90.0, 101.0, 1.0);
    let solid = boolean(&mut t, BooleanOp::Cut, stepped, hole).unwrap();
    let wall = solid_faces(&t, solid)
        .unwrap()
        .into_iter()
        .find(|&f| matches!(t.face(f).unwrap().surface(), FaceSurface::Cylinder(_)))
        .unwrap();
    let reading = feature_at(&t, solid, wall).unwrap();
    assert_eq!(reading.kind, FeatureKind::BlindHole);
    let slots = t.allocated_slot_count();
    let err = edit_feature(
        &mut t,
        solid,
        &FeatureEditSpec {
            face: wall,
            expect: FeatureExpectation::of(&reading),
            edit: FeatureEdit::Copy {
                translation: Vec3::new(500.0, 0.0, 0.0),
            },
        },
    )
    .unwrap_err();
    assert!(
        matches!(
            err,
            OperationsError::FeatureEdit(FeatureEditError::Collision { instance: 1, .. })
        ),
        "{err}"
    );
    assert_eq!(t.allocated_slot_count(), slots);

    // Counterexample 2: small through hole (R=3) on a 200x200x50 block
    // patterned at 5.95 spacing (slight overlap into a figure-8 opening).
    let mut t = Topology::new();
    let b = bx(&mut t, [0.0, 0.0, 0.0], [200.0, 200.0, 50.0]);
    let c = cyl(&mut t, 100.0, 100.0, -1.0, 51.0, 3.0);
    let solid = boolean(&mut t, BooleanOp::Cut, b, c).unwrap();
    let wall = solid_faces(&t, solid)
        .unwrap()
        .into_iter()
        .find(|&f| matches!(t.face(f).unwrap().surface(), FaceSurface::Cylinder(_)))
        .unwrap();
    let reading = feature_at(&t, solid, wall).unwrap();
    assert_eq!(reading.kind, FeatureKind::ThroughHole);
    let slots = t.allocated_slot_count();
    let err = edit_feature(
        &mut t,
        solid,
        &FeatureEditSpec {
            face: wall,
            expect: FeatureExpectation::of(&reading),
            edit: FeatureEdit::Pattern {
                translations: vec![Vec3::new(5.95, 0.0, 0.0)],
            },
        },
    )
    .unwrap_err();
    assert!(
        matches!(
            err,
            OperationsError::FeatureEdit(FeatureEditError::Collision { instance: 1, .. })
        ),
        "{err}"
    );
    assert_eq!(t.allocated_slot_count(), slots);
}

#[test]
fn ordinary_box_faces_read_as_faces_and_pocket_wall_keeps_seed() {
    let mut t = Topology::new();
    let b = bx(&mut t, [0.0, 0.0, 0.0], [40.0, 30.0, 20.0]);
    for face in solid_faces(&t, b).unwrap() {
        let reading = feature_at(&t, b, face).unwrap();
        assert_eq!(reading.kind, FeatureKind::Faces, "face {}", face.index());
        assert_eq!(reading.seed, face);
    }

    // Pocket read from one of its walls preserves the caller's seed face.
    let mut t = Topology::new();
    let b = bx(&mut t, [0.0, 0.0, 0.0], [100.0, 60.0, 20.0]);
    let p = bx(&mut t, [35.0, 20.0, 14.0], [65.0, 40.0, 21.0]);
    let s = boolean(&mut t, BooleanOp::Cut, b, p).unwrap();
    let wall = solid_faces(&t, s)
        .unwrap()
        .into_iter()
        .find(|&f| {
            matches!(t.face(f).unwrap().surface(),
                FaceSurface::Plane { normal, d } if normal.x().abs() > 0.9 && (d.abs() - 35.0).abs() < 1e-6)
        })
        .unwrap();
    let reading = feature_at(&t, s, wall).unwrap();
    assert_eq!(reading.kind, FeatureKind::Pocket);
    assert_eq!(reading.seed, wall);
}
