//! Unit tests for the face-set delete's routing and checks.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::collections::BTreeSet;

use remus_topology::Topology;
use remus_topology::explorer::{face_vertices, solid_faces};
use remus_topology::face::FaceId;

use super::checks::{Expected, expected_change, sure_box};
use super::{DeleteFacesError, DeleteRoute, delete_faces};
use crate::OperationsError;
use crate::primitives::make_box;

fn top_face(topo: &Topology, solid: remus_topology::solid::SolidId, z: f64) -> FaceId {
    solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .find(|&face| {
            face_vertices(topo, face)
                .unwrap()
                .into_iter()
                .all(|v| (topo.vertex(v).unwrap().point().z() - z).abs() < 1e-9)
        })
        .unwrap()
}

#[test]
fn route_names_are_stable() {
    assert_eq!(DeleteRoute::Closure.as_str(), "closure");
    assert_eq!(DeleteRoute::BlendCluster.as_str(), "blend_cluster");
    assert_eq!(DeleteRoute::RemoveBlends.as_str(), "remove_blends");
    assert_eq!(DeleteRoute::Defeature.as_str(), "defeature");
}

#[test]
fn a_box_face_bounds_a_growth() {
    // Every edge of a box's top is convex: deleting it would add material
    // (were there anything to close it with).
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();
    let top = top_face(&topo, solid, 4.0);
    let selected: BTreeSet<FaceId> = std::iter::once(top).collect();
    assert_eq!(expected_change(&topo, solid, &selected), Expected::Grows);
}

#[test]
fn a_box_top_is_refused_unchanged() {
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, 2.0, 3.0, 4.0).unwrap();
    let top = top_face(&topo, solid, 4.0);
    let slots = topo.allocated_slot_count();
    let error = delete_faces(&mut topo, solid, &[top]).err().unwrap();
    assert!(
        matches!(
            error,
            OperationsError::DeleteFaces(DeleteFacesError::AmbiguousClosure { .. })
        ),
        "{error}"
    );
    assert_eq!(topo.allocated_slot_count(), slots);
}

#[test]
fn error_codes_and_kinds() {
    let cases = [
        (
            DeleteFacesError::InvalidSelection {
                reason: String::new(),
            },
            "delete_faces:invalid_selection",
        ),
        (
            DeleteFacesError::AmbiguousClosure {
                closures: 2,
                reason: String::new(),
            },
            "delete_faces:ambiguous_closure",
        ),
        (
            DeleteFacesError::UnsupportedNeighbour {
                face: 0,
                surface: "cylinder",
                detail: String::new(),
            },
            "delete_faces:unsupported_neighbour",
        ),
        (
            DeleteFacesError::BlendConsumedFace {
                faces: vec![1],
                reason: String::new(),
            },
            "delete_faces:blend_consumed_face",
        ),
        (
            DeleteFacesError::CheckFailed {
                route: "closure",
                reason: String::new(),
            },
            "delete_faces:check_failed",
        ),
        (
            DeleteFacesError::WitnessDisagrees {
                reason: String::new(),
            },
            "delete_faces:witness_disagrees",
        ),
    ];
    for (error, code) in cases {
        assert_eq!(error.code(), code);
        let wrapped: OperationsError = error.into();
        assert!(wrapped.to_string().starts_with("delete faces: "));
    }
}

#[test]
fn a_trimmed_sphere_face_is_bounded_by_its_whole_carrier() {
    // A radius-2 ball with a side cap cut off at x = -1.7, turned so the cut
    // faces down and the polar axis lies along x, then moved out. Every point
    // of the ball above the cut plane lies on its sphere face and must lie in
    // that face's box, the top of the ball included; a box read from the
    // face's sampled trim need not hold them.
    use remus_math::mat::Mat4;
    use remus_math::vec::{Point3, Vec3};
    use remus_topology::face::FaceSurface;

    let mut topo = Topology::new();
    let ball = crate::primitives::make_sphere(&mut topo, 2.0, 8).unwrap();
    let keep = make_box(&mut topo, 6.7, 10.0, 10.0).unwrap();
    crate::transform::transform_solid(&mut topo, keep, &Mat4::translation(-1.7, -5.0, -5.0))
        .unwrap();
    let capped =
        crate::boolean::boolean(&mut topo, crate::boolean::BooleanOp::Intersect, ball, keep)
            .unwrap();
    let place =
        Mat4::translation(50.0, 30.0, 20.3) * Mat4::rotation_y(-std::f64::consts::FRAC_PI_2);
    crate::transform::transform_solid(&mut topo, capped, &place).unwrap();
    let centre = Point3::new(50.0, 30.0, 20.3);
    let cut = 20.3 - 1.7;
    let mut union: Option<remus_math::aabb::Aabb3> = None;
    for face in solid_faces(&topo, capped).unwrap() {
        let bounds = sure_box(&topo, face).unwrap().expect("bounded");
        union = Some(union.map_or(bounds, |u| u.union(bounds)));
    }
    let union = union.unwrap().expanded(1e-9);
    for i in 0..=32 {
        for j in 0..64 {
            let theta = std::f64::consts::PI * f64::from(i) / 32.0;
            let phi = std::f64::consts::TAU * f64::from(j) / 64.0;
            let p = centre
                + Vec3::new(
                    theta.sin() * phi.cos(),
                    theta.sin() * phi.sin(),
                    theta.cos(),
                ) * 2.0;
            if p.z() >= cut + 1e-6 {
                assert!(union.contains_point(p), "{p:?} outside the faces' boxes");
            }
        }
    }
    // Each sphere face alone holds the top of the ball: the whole carrier is
    // in its box.
    let mut spheres = 0;
    for face in solid_faces(&topo, capped).unwrap() {
        if let FaceSurface::Sphere(_) = topo.face(face).unwrap().surface() {
            spheres += 1;
            let bounds = sure_box(&topo, face)
                .unwrap()
                .expect("bounded")
                .expanded(1e-9);
            assert!(bounds.contains_point(Point3::new(50.0, 30.0, 22.3)));
        }
    }
    assert!(spheres > 0, "the ball keeps a sphere face");
}

/// A straight edge whose ends both lie outside a unit cylinder but whose line
/// passes through it (the chord `y = 0.25` across `x² + y² = 1`) crosses its
/// carrier twice, at `x = ±√15 / 4`, and both crossings are found: the edge's
/// two points alone show no change of side. A line along the cylinder, a
/// line clear of it and one tangent to it cross nothing.
#[test]
fn a_straight_edge_through_a_cylinder_crosses_it_twice() {
    use remus_math::surfaces::CylindricalSurface;
    use remus_math::vec::{Point3, Vec3};

    use super::carrier::{Carrier, Curved};
    use super::checks::crossings;

    let carrier = Carrier::Curved {
        surface: Curved::Cylinder(
            CylindricalSurface::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 1.0)
                .unwrap(),
        ),
        reversed: false,
    };
    let side = |p: Point3| match &carrier {
        Carrier::Curved { surface, .. } => surface.implicit(p),
        Carrier::Plane(plane) => plane.offset(p),
    };
    let margin = 1e-4;
    let chord = [Point3::new(-2.0, 0.25, 0.0), Point3::new(2.0, 0.25, 0.0)];
    let mut xs: Vec<f64> = crossings(&carrier, &chord, margin, &side)
        .into_iter()
        .map(Point3::x)
        .collect();
    xs.sort_by(f64::total_cmp);
    let root = 15.0_f64.sqrt() / 4.0;
    assert_eq!(xs.len(), 2, "{xs:?}");
    assert!(
        (xs[0] + root).abs() < 1e-12 && (xs[1] - root).abs() < 1e-12,
        "{xs:?}"
    );
    // Shallow chords at `y = 0.99`, crossing at `x = ±√0.0199` where the
    // cylinder's reading changes by only `1.4e-5` over four margins: one
    // from outside to inside, and one through and back out.
    let shallow = 0.0199_f64.sqrt();
    let half = [Point3::new(-2.0, 0.99, 0.0), Point3::new(0.0, 0.99, 0.0)];
    let found = crossings(&carrier, &half, margin, &side);
    assert_eq!(found.len(), 1, "{found:?}");
    assert!((found[0].x() + shallow).abs() < 1e-12, "{found:?}");
    let through = [Point3::new(-2.0, 0.99, 0.0), Point3::new(2.0, 0.99, 0.0)];
    let mut xs: Vec<f64> = crossings(&carrier, &through, margin, &side)
        .into_iter()
        .map(Point3::x)
        .collect();
    xs.sort_by(f64::total_cmp);
    assert_eq!(xs.len(), 2, "{xs:?}");
    assert!(
        (xs[0] + shallow).abs() < 1e-12 && (xs[1] - shallow).abs() < 1e-12,
        "{xs:?}"
    );
    // A chord dipping into the cylinder by less than the margin is contact.
    let graze = [
        Point3::new(-2.0, 0.99995, 0.0),
        Point3::new(2.0, 0.99995, 0.0),
    ];
    assert!(crossings(&carrier, &graze, margin, &side).is_empty());
    for line in [
        [Point3::new(1.0, 0.0, -2.0), Point3::new(1.0, 0.0, 2.0)],
        [Point3::new(-2.0, 1.5, 0.0), Point3::new(2.0, 1.5, 0.0)],
        [Point3::new(-2.0, 1.0, 0.0), Point3::new(2.0, 1.0, 0.0)],
    ] {
        assert!(
            crossings(&carrier, &line, margin, &side).is_empty(),
            "{line:?}"
        );
    }
}

/// A chord across a torus (centre at the origin, axis `z`, radii 2 and 0.5)
/// along `y = 1.49` passes through the tube twice, each time reaching
/// 0.5 deep where it is farthest from the hole, far from the middle of its
/// stretch between the hits (where it reads only 0.35 deep), and between
/// the tubes crosses the hole 0.01 clear of the tube. Read with a margin
/// of 0.4, the outer hits at `x = ±√4.0299` are crossings and the inner
/// ones, which bound only the 0.01 sliver, are contact. With a margin of
/// 0.005 all four are crossings.
#[test]
fn a_straight_edge_through_a_torus_tube_crosses_it_where_it_runs_deep() {
    use remus_math::surfaces::ToroidalSurface;
    use remus_math::vec::{Point3, Vec3};

    use super::carrier::{Carrier, Curved};
    use super::checks::crossings;

    let carrier = Carrier::Curved {
        surface: Curved::Torus(
            ToroidalSurface::with_axis(
                Point3::new(0.0, 0.0, 0.0),
                2.0,
                0.5,
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap(),
        ),
        reversed: false,
    };
    let side = |p: Point3| match &carrier {
        Carrier::Curved { surface, .. } => surface.implicit(p),
        Carrier::Plane(plane) => plane.offset(p),
    };
    let chord = [Point3::new(-4.0, 1.49, 0.0), Point3::new(4.0, 1.49, 0.0)];
    let read = |margin: f64| {
        let mut xs: Vec<f64> = crossings(&carrier, &chord, margin, &side)
            .into_iter()
            .map(Point3::x)
            .collect();
        xs.sort_by(f64::total_cmp);
        xs
    };
    let (outer, inner) = (4.0299_f64.sqrt(), 0.0299_f64.sqrt());
    let xs = read(0.4);
    assert_eq!(xs.len(), 2, "{xs:?}");
    assert!(
        (xs[0] + outer).abs() < 1e-9 && (xs[1] - outer).abs() < 1e-9,
        "{xs:?}"
    );
    let xs = read(0.005);
    assert_eq!(xs.len(), 4, "{xs:?}");
    for (x, want) in xs.iter().zip([-outer, -inner, inner, outer]) {
        assert!((x - want).abs() < 1e-9, "{xs:?}");
    }
    // Starting at `x = −2.3`, where the chord and the point a unit along it
    // both read within a margin of 0.49 of the tube, the chord is not taken
    // to lie on the torus: it runs 0.5 deep through the right tube and ends
    // 1.77 outside, so it crosses outward at `x = √4.0299`, and only there.
    let from_inside = [Point3::new(-2.3, 1.49, 0.0), Point3::new(4.0, 1.49, 0.0)];
    let found = crossings(&carrier, &from_inside, 0.49, &side);
    assert_eq!(found.len(), 1, "{found:?}");
    assert!((found[0].x() - outer).abs() < 1e-9, "{found:?}");
    // A chord rising at 0.15 from `x = −4` (1.9 outside the tube) through
    // the left tube, which it enters less than the margin, to the core
    // circle of the right one (0.5 inside) crosses the torus three times
    // between its last stretch past the margin outside and its first past
    // it inside, and every one of the three is a crossing.
    let q = (4.0_f64 - 1.49 * 1.49).sqrt();
    let rising = [
        Point3::new(-4.0, 1.49, 0.15 * (-4.0 - q)),
        Point3::new(q, 1.49, 0.0),
    ];
    let found = crossings(&carrier, &rising, 0.49, &side);
    assert_eq!(found.len(), 3, "{found:?}");
    for p in &found {
        assert!(side(*p).abs() < 1e-9, "{p:?} off the torus");
    }
}
