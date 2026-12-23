#![allow(clippy::unwrap_used)]

use super::*;
use crate::{extrude::extrude, measure::mass_properties, primitives::make_box};
use remus_topology::{builder::make_polygon_wire, topology::live_state};
use std::f64::consts::{FRAC_PI_4, SQRT_2};

const Z: Vec3 = Vec3::new(0., 0., 1.);

fn generators(t: &Topology, s: SolidId, axis: Vec3) -> Vec<EdgeId> {
    solid_edges(t, s)
        .unwrap()
        .into_iter()
        .filter(|&id| {
            let e = t.edge(id).unwrap();
            let delta = t.vertex(e.end()).unwrap().point() - t.vertex(e.start()).unwrap().point();
            delta.cross(axis).length() < 1e-12
        })
        .collect()
}

fn polygon(t: &mut Topology, points: &[Point3], axis: Vec3, height: f64) -> SolidId {
    let wire = make_polygon_wire(t, points, TOL.linear).unwrap();
    let f = t.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane {
            normal: axis,
            d: dot_normal_point(axis, points[0]),
        },
    ));
    extrude(t, f, axis, height).unwrap()
}

#[test]
fn four_parallel_edges_remove_four_exact_chips() {
    let mut t = Topology::new();
    let s = make_box(&mut t, 8., 6., 3.).unwrap();
    let ids = generators(&t, s, Z);
    assert_eq!(ids.len(), 4);
    // For the parabola x = (1-t)^2, y = t^2, integral y |dx| = 1/6.
    for (rho, chip) in [(0.5, 1. / 6.), (SQRT_2 - 1., 1. - FRAC_PI_4)] {
        let result = fillet_conic(&mut t, s, &ids, 2., rho).unwrap();
        let mass = mass_properties(&t, result).unwrap().mass;
        let expected = 3. * (48. - 4. * 4. * chip);
        assert!((mass - expected).abs() < 1e-7, "{mass} vs {expected}");
        assert_eq!(solid_faces(&t, result).unwrap().len(), 10);
        assert_eq!(generators(&t, result, Z).len(), 8);
        crate::test_utils::assert_euler_genus0(&t, result);
    }
    assert!((mass_properties(&t, s).unwrap().mass - 144.).abs() < 1e-10);
}

#[test]
fn oblique_prism_keeps_contacts_tangents_shoulder_and_full_trims() {
    let mut t = Topology::new();
    let axis = Vec3::new(0., 0.6, 0.8);
    let x = Vec3::new(1., 0., 0.);
    let y = Vec3::new(0., 0.8, -0.6);
    let p = Point3::new(5., -7., 11.);
    let leg = x * 0.6 + y * 0.8;
    let s = polygon(&mut t, &[p, p + x * 7., p + leg * 5.], axis, 4.);
    let id = generators(&t, s, axis)
        .into_iter()
        .find(|&id| {
            let e = t.edge(id).unwrap();
            [e.start(), e.end()]
                .iter()
                .any(|&v| t.vertex(v).unwrap().point() == p)
        })
        .unwrap();
    for rho in [0.3, 0.5, 0.7] {
        let result = fillet_conic(&mut t, s, &[id], 1.5, rho).unwrap();
        let mut bands = 0;
        for fid in solid_faces(&t, result).unwrap() {
            let FaceSurface::Nurbs(wall) = t.face(fid).unwrap().surface() else {
                continue;
            };
            bands += 1;
            assert_eq!((wall.degree_u(), wall.degree_v()), (1, 2));
            for u in [0., 0.27, 1.] {
                let apex = p + axis * (4. * u);
                let shoulder = apex + (x + leg) * (0.75 * (1. - rho));
                assert!((wall.evaluate(u, 0.5) - shoulder).length() < 1e-11);
                let mut contacts = [x, leg];
                if (wall.evaluate(u, 0.) - (apex + x * 1.5)).length() > 1e-10 {
                    contacts.reverse();
                }
                for (v, dir) in [0., 1.].into_iter().zip(contacts) {
                    assert!((wall.evaluate(u, v) - (apex + dir * 1.5)).length() < 1e-11);
                    let n = wall.normal(u, v).unwrap();
                    assert!(n.dot(dir).abs() < 1e-11 && n.dot(axis).abs() < 1e-11);
                }
            }
        }
        assert_eq!(bands, 1);
        let mut rims = 0;
        for eid in solid_edges(&t, result).unwrap() {
            let e = t.edge(eid).unwrap();
            let (lo, hi) = e.strict_domain().unwrap();
            if let EdgeCurve::NurbsCurve(c) = e.curve() {
                rims += 1;
                assert_eq!((lo, hi), (0., 1.));
                assert!((c.evaluate(lo) - t.vertex(e.start()).unwrap().point()).length() < 1e-11);
                assert!((c.evaluate(hi) - t.vertex(e.end()).unwrap().point()).length() < 1e-11);
            }
        }
        assert_eq!(rims, 2);
    }
}

#[test]
fn refusal_keeps_input_and_unrelated_entities() {
    let mut t = Topology::new();
    let s = make_box(&mut t, 4., 4., 3.).unwrap();
    let foreign = make_box(&mut t, 4., 4., 3.).unwrap();
    let ids = generators(&t, s, Z);
    let sideways = generators(&t, s, Vec3::new(1., 0., 0.))[0];
    let other = generators(&t, foreign, Z)[0];
    let before = live_state(&t);
    for (selection, setback, rho) in [
        (&[][..], 1., 0.5),
        (&ids, 2., 0.5),
        (&ids[..1], 5., 0.5),
        (&ids, 0., 0.5),
        (&ids, f64::INFINITY, 0.5),
        (&ids, 1., 0.),
        (&ids, 1., 1.),
        (&ids, 1., f64::NAN),
        (&[ids[0], sideways], 1., 0.5),
        (&[ids[0], other], 1., 0.5),
    ] {
        assert!(fillet_conic(&mut t, s, selection, setback, rho).is_err());
        assert_eq!(live_state(&t), before);
    }
}

fn vertical_at(t: &Topology, solid: SolidId, x: f64, y: f64) -> EdgeId {
    generators(t, solid, Z)
        .into_iter()
        .find(|&id| {
            let p = t.vertex(t.edge(id).unwrap().start()).unwrap().point();
            (p.x() - x).abs() < 1e-12 && (p.y() - y).abs() < 1e-12
        })
        .unwrap()
}

#[test]
fn reentrant_corner_adds_the_parabolic_chip_and_refuses_a_remote_wall() {
    // U profile with two tall uprights and a two-unit gap.
    let points = [
        (0., 0.),
        (8., 0.),
        (8., 7.),
        (5., 7.),
        (5., 2.),
        (3., 2.),
        (3., 7.),
        (0., 7.),
    ]
    .map(|(x, y)| Point3::new(x, y, 0.));
    let mut t = Topology::new();
    let s = polygon(&mut t, &points, Z, 3.);
    let inner = vertical_at(&t, s, 3., 2.);
    let result = fillet_conic(&mut t, s, &[inner], 1., 0.5).unwrap();
    assert!((mass_properties(&t, result).unwrap().mass - (46. * 3. + 0.5)).abs() < 1e-7);

    // Both adjacent sides are long enough but the notch lies inside
    // the control triangle at the bottom left.
    let outer = vertical_at(&t, s, 0., 0.);
    let before = live_state(&t);
    assert!(fillet_conic(&mut t, s, &[outer], 6., 0.25).is_err());
    assert_eq!(live_state(&t), before);
}

#[test]
fn unresolved_winding_rolls_back_the_allocated_profile() {
    let mut t = Topology::new();
    let s = make_box(&mut t, 4., 4., 2.).unwrap();
    let id = vertical_at(&t, s, 0., 0.);
    let before = live_state(&t);
    let slots = t.allocated_slot_count();
    // The endpoint derivative is too small to resolve in double precision.
    assert!(fillet_conic(&mut t, s, &[id], 1., 1e-300).is_err());
    assert!(t.allocated_slot_count() > slots);
    assert_eq!(live_state(&t), before);
}

#[test]
fn adjacent_hyperbolic_sections_keep_both_caps_on_curve_integrals() {
    let mut t = Topology::new();
    let points = [(0., 0.), (8., 0.), (8., 8.), (0., 8.)].map(|(x, y)| Point3::new(x, y, 0.));
    let s = polygon(&mut t, &points, Z, 3.);
    let edges = [vertical_at(&t, s, 8., 0.), vertical_at(&t, s, 8., 8.)];
    let result = fillet_conic(&mut t, s, &edges, 1.25, 2. / 3.).unwrap();
    // Integrate t(1-t) / [1+2(w-1)t(1-t)]² for w = 2.
    let unit_chip = (2. * 2_f64.acosh() / 3_f64.sqrt() - 1.) / 6.;
    let expected = 3. * (64. - 2. * 1.25 * 1.25 * unit_chip);
    assert!((mass_properties(&t, result).unwrap().mass - expected).abs() < 1e-8);
    remus_topology::validation::validate_boundary_authority(&t).unwrap();
}

#[test]
fn stored_contacts_must_remain_on_the_support_lines() {
    let origin = Point3::new(2_f64.powi(52), 2_f64.powi(52), 0.);
    let arm = Vec3::new(7., 8., 0.);
    let other = Vec3::new(-8., 7., 0.);
    let points = [origin, origin + arm, origin + arm + other, origin + other];
    let corners: Vec<_> = points
        .into_iter()
        .enumerate()
        .map(|(i, point)| Corner {
            point,
            selected: i == 0,
        })
        .collect();
    // At this placement (7,8) at length five becomes (3,4).
    let stored = (origin + arm.normalize().unwrap() * 5.) - origin;
    assert!((stored.length() - 5.).abs() < 1e-15);
    assert!(stored.cross(arm).length() > 1.);
    assert!(matches!(
        trim(
            &corners,
            Z,
            Blend::Conic {
                setback: 5.,
                rho: 0.5
            }
        ),
        Err(OperationsError::InvalidInput { .. })
    ));
}

#[test]
fn g2_jets_and_points_match_the_parametric_section() {
    let p = Point3::new(1., 2., 3.);
    let a = p + Vec3::new(2., 0., 0.);
    let b = p + Vec3::new(0., 2., 0.);
    for (center, u) in [
        (2. * SQRT_2 * 0.5 * 6.5 * 6.5 / (16. * 1.5 * 2.5), 0.5),
        (2. * SQRT_2 * 2. * 11. * 11. / (16. * 3. * 4.), 2.),
    ] {
        let arc = g2_section([a, p, b], center).unwrap();
        for i in 0..=40 {
            let t = f64::from(i) / 40.;
            let s = 1. - t;
            let f = s.powi(3) / (s.powi(3) + t.powi(3));
            let expected = p
                + (a - p) * (f * (1. - t / (u * s + t)))
                + (b - p) * ((1. - f) * t * u / (s + u * t));
            assert!((arc.evaluate(t) - expected).length() < 1e-13);
        }
        assert!((arc.curvature(0.5).unwrap().recip() - center).abs() < 1e-12);
        for end in [0., 1.] {
            assert!(arc.curvature(end).unwrap().abs() < 1e-12);
        }
    }
}

#[test]
fn g2_equal_area_round_removes_the_ball_chip_and_keeps_the_source() {
    let mut t = Topology::new();
    let s = make_box(&mut t, 10., 8., 3.).unwrap();
    let edges = generators(&t, s, Z);
    // Midpoint radius obtained by independently integrating the planar
    // order-two section for a removed area of 1 - pi/4 per unit corner.
    let r = 1.5;
    let result = fillet_g2(&mut t, s, &edges, r, r * 1.388_601_109_572_55).unwrap();
    let expected = 3. * (80. - 4. * r * r * (1. - FRAC_PI_4));
    let actual = mass_properties(&t, result).unwrap().mass;
    assert!((actual - expected).abs() < 1e-7, "{actual} vs {expected}");
    crate::test_utils::assert_euler_genus0(&t, result);
    assert!((mass_properties(&t, s).unwrap().mass - 240.).abs() < 1e-9);
    let before = live_state(&t);
    for (offset, center) in [(5., 1.), (1., 0.), (1., f64::NAN), (f64::INFINITY, 2.)] {
        assert!(fillet_g2(&mut t, s, &edges, offset, center).is_err());
        assert_eq!(live_state(&t), before);
    }
}

#[test]
fn g2_contact_on_an_oblique_wedge_uses_the_ball_offset() {
    let mut t = Topology::new();
    let p = Point3::new(0., 0., 0.);
    let s = polygon(
        &mut t,
        &[p, Point3::new(8., 0., 0.), Point3::new(6., 8., 0.)],
        Z,
        4.,
    );
    let edge = vertical_at(&t, s, 0., 0.);
    let body = fillet_g2(&mut t, s, &[edge], 1., 0.75).unwrap();
    let mut sections = 0;
    for id in solid_edges(&t, body).unwrap() {
        if let EdgeCurve::NurbsCurve(curve) = t.edge(id).unwrap().curve() {
            let start = curve.evaluate(0.);
            let corner = Point3::new(0., 0., start.z());
            for u in [0., 1.] {
                assert!(((curve.evaluate(u) - corner).length() - 2.).abs() < 1e-10);
                assert!(curve.curvature(u).unwrap() < 1e-10);
            }
            assert!((curve.curvature(0.5).unwrap().recip() - 0.75).abs() < 1e-10);
            sections += 1;
        }
    }
    assert_eq!(sections, 2);
}
