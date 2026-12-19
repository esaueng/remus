#![allow(clippy::unwrap_used)]

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_topology::builder::make_planar_face;
use remus_topology::explorer::solid_edges;

use super::*;
use crate::measure::solid_volume;
use crate::primitives::make_box;
use crate::tessellate::{boundary_edge_count, non_manifold_edge_count, tessellate_solid};

const X: Vec3 = Vec3::new(1., 0., 0.);
const Y: Vec3 = Vec3::new(0., 1., 0.);
const Z: Vec3 = Vec3::new(0., 0., 1.);

fn wall(t: &Topology, solid: SolidId, outward: Vec3) -> FaceId {
    solid_faces(t, solid)
        .unwrap()
        .into_iter()
        .find(|&id| (normal(t, id).unwrap() - outward).length() < TOL.angular)
        .unwrap()
}

fn prism(t: &mut Topology, points: &[(f64, f64)]) -> SolidId {
    let points: Vec<_> = points.iter().map(|&(x, y)| Point3::new(x, y, 0.)).collect();
    let face = make_planar_face(t, &points, TOL.linear).unwrap();
    crate::extrude::extrude(t, face, Z, 5.).unwrap()
}

fn check(t: &Topology, solid: SolidId, radius: f64, volume: f64) {
    let report = validate_solid(t, solid).unwrap();
    assert!(report.issues.is_empty(), "{:?}", report.issues);
    assert!(AdjacencyIndex::build(t, solid).unwrap().is_manifold());
    let mut cylinders = 0;
    for id in solid_faces(t, solid).unwrap() {
        let surface = t.face(id).unwrap().surface();
        if let FaceSurface::Cylinder(c) = surface {
            assert!((c.radius() - radius).abs() < 1e-10);
            cylinders += 1;
        } else {
            assert!(matches!(surface, FaceSurface::Plane { .. }));
        }
    }
    assert_eq!(cylinders, 1);
    let mut arcs = 0;
    for id in solid_edges(t, solid).unwrap() {
        let edge = t.edge(id).unwrap();
        if let EdgeCurve::Circle(c) = edge.curve() {
            assert!((c.radius() - radius).abs() < 1e-10);
            let (u, v) = edge.strict_domain().unwrap();
            assert!((c.evaluate(u) - t.vertex(edge.start()).unwrap().point()).length() < 1e-10);
            assert!((c.evaluate(v) - t.vertex(edge.end()).unwrap().point()).length() < 1e-10);
            arcs += 1;
        } else {
            assert!(matches!(edge.curve(), EdgeCurve::Line));
        }
    }
    assert_eq!(arcs, 2);
    let actual = solid_volume(t, solid, 1e-5).unwrap();
    assert!((actual / volume - 1.).abs() < 1e-6, "{actual} vs {volume}");
    let mesh = tessellate_solid(t, solid, 1e-3).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0);
    assert_eq!(non_manifold_edge_count(&mesh), 0);
}

#[test]
fn sharp_and_beveled_corners_give_the_same_quarter_cylinder() {
    for cuts in [
        vec![(0., 0.)],
        vec![(0., 1.), (1., 0.)],
        vec![(0., 1.), (0.3, 0.3), (1., 0.)],
    ] {
        let mut t = Topology::new();
        let mut points = cuts;
        points.extend([(10., 0.), (10., 8.), (0., 8.)]);
        let s = prism(&mut t, &points);
        let a = wall(&t, s, -X);
        let b = wall(&t, s, -Y);
        for (first, last) in [(a, b), (b, a)] {
            let result = fillet_faces(&mut t, s, first, last, 2.).unwrap();
            check(&t, result, 2., 5. * (80. - 4. + PI));
            for (d, expected) in [
                (0.5, PointClassification::Outside),
                (0.7, PointClassification::Inside),
            ] {
                let point = Point3::new(d, d, 2.);
                assert_eq!(
                    classify_point(&t, result, point, &ClassifyOptions::default()).unwrap(),
                    expected
                );
            }
        }
    }
}

#[test]
fn parallel_rib_and_box_edge_across_an_alternate_axis() {
    let mut t = Topology::new();
    let s = make_box(&mut t, 10., 20., 30.).unwrap();
    let a = wall(&t, s, -X);
    let b = wall(&t, s, X);
    let m = wall(&t, s, -Y);
    let bottom = wall(&t, s, -Z);
    for (first, last) in [(a, b), (b, a)] {
        let result = full_round(&mut t, s, first, m, last).unwrap();
        check(&t, result, 5., 30. * (150. + 12.5 * PI));
    }
    let result = fillet_faces(&mut t, s, bottom, a, 2.).unwrap();
    check(&t, result, 2., 20. * (300. - 4. + PI));
}

#[test]
fn tapered_rib_in_a_tilted_frame() {
    let mut t = Topology::new();
    let x = Vec3::new(0.6, 0.8, 0.);
    let y = Vec3::new(-0.64, 0.48, 0.6);
    let axis = x.cross(y);
    let origin = Point3::new(124., -31., 7.);
    let points = [(-4., 0.), (4., 0.), (1., 4.), (-1., 4.)].map(|(u, v)| origin + x * u + y * v);
    let face = make_planar_face(&mut t, &points, TOL.linear).unwrap();
    let s = crate::extrude::extrude(&mut t, face, axis, 9.).unwrap();
    let a = wall(&t, s, x * 0.8 + y * 0.6);
    let m = wall(&t, s, y);
    let b = wall(&t, s, -x * 0.8 + y * 0.6);
    // The 3-4-5 sides touch r=2 at (±1.6, 3.2). Add the circular
    // segment above that chord to the remaining trapezoid.
    let area = 5.6 * 3.2 + 4. * (0.6_f64.acos() - 0.48);
    for (first, last) in [(a, b), (b, a)] {
        let result = full_round(&mut t, s, first, m, last).unwrap();
        check(&t, result, 2., 9. * area);
    }
}

fn counts(t: &Topology) -> [usize; 6] {
    [
        t.num_vertices(),
        t.num_edges(),
        t.num_wires(),
        t.num_faces(),
        t.num_shells(),
        t.num_solids(),
    ]
}

#[test]
fn reject_bad_picks_radii_and_consumed_walls() {
    let mut t = Topology::new();
    let s = make_box(&mut t, 10., 3., 8.).unwrap();
    let other = make_box(&mut t, 10., 3., 8.).unwrap();
    let a = wall(&t, s, -X);
    let b = wall(&t, s, X);
    let m = wall(&t, s, Y);
    let foreign = wall(&t, other, Y);
    let initial = counts(&t);
    for r in [-1., 0., f64::NAN, f64::INFINITY, 3., 3.5] {
        assert!(fillet_faces(&mut t, s, a, m, r).is_err());
    }
    for wrong in [a, b, foreign] {
        assert!(fillet_faces(&mut t, s, a, wrong, 1.).is_err());
        assert!(full_round(&mut t, s, a, wrong, b).is_err());
    }
    assert!(full_round(&mut t, s, a, m, a).is_err());
    assert!(full_round(&mut t, s, m, a, b).is_err());
    assert!(full_round(&mut t, s, a, m, b).is_err());
    assert_eq!(counts(&t), initial);
}

#[test]
fn reject_a_deep_bevel_even_with_both_contacts_on_the_sides() {
    let mut t = Topology::new();
    let s = prism(
        &mut t,
        &[(0., 1.5), (1.5, 0.), (6., 0.), (6., 6.), (0., 6.)],
    );
    let a = wall(&t, s, -X);
    let b = wall(&t, s, -Y);
    assert!(fillet_faces(&mut t, s, a, b, 2.).is_err());
    let rounded = fillet_faces(&mut t, s, a, b, 3.).unwrap();
    let other = solid_faces(&t, rounded).unwrap();
    assert!(fillet_faces(&mut t, rounded, other[0], other[1], 1.).is_err());
}

#[test]
fn crossing_or_touching_a_remote_notch_rolls_back_the_new_profile() {
    // The bottom-left vertex of the notch at (1, 4-√7) lies exactly on
    // the radius-four arc, with no transverse intersection.
    for depth in [0.5, 4. - 7_f64.sqrt()] {
        let mut t = Topology::new();
        let s = prism(
            &mut t,
            &[
                (0., 0.),
                (10., 0.),
                (10., 10.),
                (2., 10.),
                (2., depth),
                (1., depth),
                (1., 10.),
                (0., 10.),
            ],
        );
        // The notch also has a -X wall. Pick the outer one at x=0.
        let a = solid_faces(&t, s)
            .unwrap()
            .into_iter()
            .find(|&id| {
                let surface = t.face(id).unwrap().surface();
                matches!(surface, FaceSurface::Plane { d, .. } if d.abs() < TOL.linear)
                    && (normal(&t, id).unwrap() + X).length() < TOL.angular
            })
            .unwrap();
        let b = wall(&t, s, -Y);
        let initial = counts(&t);
        let error = fillet_faces(&mut t, s, a, b, 4.).unwrap_err();
        assert!(error.to_string().contains("crossing"), "{error}");
        assert_eq!(counts(&t), initial);
        assert!(validate_solid(&t, s).unwrap().is_valid());
        assert!(fillet_faces(&mut t, s, a, b, 1.).is_ok());
    }
}

#[test]
fn shallow_turn_uses_the_prism_caps_in_a_tilted_frame() {
    let mut t = Topology::new();
    let x = Vec3::new(0.6, 0.8, 0.);
    let y = Vec3::new(-0.64, 0.48, 0.6);
    let axis = x.cross(y);
    let p = Point3::new(0., 0., 0.);
    let points = [p - x, p, p + x + y * 1e-6, p + x + y, p - x + y];
    let face = make_planar_face(&mut t, &points, TOL.linear).unwrap();
    let s = crate::extrude::extrude(&mut t, face, axis, 2.).unwrap();
    let a = wall(&t, s, -y);
    let b = wall(&t, s, (x * 1e-6 - y).normalize().unwrap());
    for (first, last) in [(a, b), (b, a)] {
        let parsed = section(&t, s, first, last, Round::Radius(100.)).unwrap();
        assert!(parsed.axis.cross(axis).length() <= TOL.angular);
        assert!((parsed.height - 2.).abs() < TOL.linear);
        let rounded = fillet_faces(&mut t, s, first, last, 100.).unwrap();
        assert!(validate_solid(&t, rounded).unwrap().is_valid());
    }
}

#[test]
fn near_parallel_picks_do_not_promote_perpendicular_walls_to_caps() {
    let mut t = Topology::new();
    let a = 0.75 * TOL.angular;
    let s = prism(&mut t, &[(-1., a), (0., 0.), (1., a), (1., 1.), (-1., 1.)]);
    let first = wall(&t, s, -Y - X * a);
    let second = wall(&t, s, -Y + X * a);
    assert_ne!(first, second);
    let shape = section(&t, s, first, second, Round::Radius(1e6)).unwrap();
    assert!(shape.axis.cross(Z).length() < TOL.angular);
    assert_eq!(shape.walls.len(), 5);
}

#[test]
fn shallow_prism_does_not_derive_its_axis_from_rounded_wall_normals() {
    let mut t = Topology::new();
    let a = 0.525 * TOL.angular;
    let s = prism(
        &mut t,
        &[(-1., a), (0., 0.), (1., a), (0.8, 1.), (-0.8, 1.)],
    );
    let first = wall(&t, s, -Y - X * a);
    let second = wall(&t, s, -Y + X * a);
    assert_ne!(first, second);
    for (id, sign) in [(first, 1.), (second, -1.)] {
        let face = t.face_mut(id).unwrap();
        let FaceSurface::Plane { normal, d } = *face.surface() else {
            unreachable!()
        };
        face.set_surface(FaceSurface::Plane {
            normal: normal + Z * (sign * 0.95 * TOL.angular),
            d,
        });
    }
    let shape = section(&t, s, first, second, Round::Radius(1e6)).unwrap();
    assert!(shape.axis.cross(Z).length() < TOL.angular);
    assert_eq!(shape.walls.len(), 5);
}
