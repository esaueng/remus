//! Section integrals and material witnesses for sharp rectangular ridges.
#![allow(clippy::unwrap_used)]

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use remus_check::validate::{ValidateOptions, validate_solid};
use remus_math::vec::{Point3, Vec3};
use remus_topology::builder::make_polygon_wire;
use remus_topology::explorer::solid_edges;
use remus_topology::face::Face;
use remus_topology::topology::live_state;

use super::*;
use crate::classify::{
    PointClassification::{Inside, Outside},
    classify_points,
};
use crate::compound_ops::fuse_solids;
use crate::extrude::extrude;
use crate::measure::{mass_properties, solid_area_with_ruled_walls};
use crate::primitives::make_box;

fn prism(t: &mut Topology, profile: &[(f64, f64)], z: f64, height: f64) -> SolidId {
    let points: Vec<_> = profile.iter().map(|&(x, y)| Point3::new(x, y, z)).collect();
    let wire = make_polygon_wire(t, &points, 1e-7).unwrap();
    let normal = Vec3::new(0., 0., 1.);
    let face = t.add_face(Face::new(wire, vec![], FaceSurface::Plane { normal, d: z }));
    extrude(t, face, normal, height).unwrap()
}

fn rim(t: &Topology, body: SolidId, z: f64, keep: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    solid_edges(t, body)
        .unwrap()
        .into_iter()
        .filter(|&id| {
            let edge = t.edge(id).unwrap();
            [edge.start(), edge.end()].into_iter().all(|v| {
                let p = t.vertex(v).unwrap().point();
                (p.z() - z).abs() < 1e-8 && keep(p)
            })
        })
        .collect()
}

fn check(t: &Topology, body: SolidId, rounded: SolidId, creases: usize, volume: f64, area: f64) {
    let report = validate_solid(t, rounded, &ValidateOptions::default()).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    let ellipses = solid_edges(t, rounded)
        .unwrap()
        .into_iter()
        .filter(|&id| matches!(t.edge(id).unwrap().curve(), EdgeCurve::Ellipse(_)))
        .count();
    assert_eq!(ellipses, creases);
    let mass = |s| mass_properties(t, s).unwrap().mass;
    let surface = |s| solid_area_with_ruled_walls(t, s, 1e-4).unwrap();
    let dv = mass(rounded) - mass(body);
    let da = surface(rounded) - surface(body);
    assert!((dv - volume).abs() < 1e-8, "{dv} vs {volume}");
    assert!((da - area).abs() < 1e-8, "{da} vs {area}");
}

// At height z above wall contact, the strip width is r - sqrt(r²-z²).
// Integrate that width for one run, its square for one overlap or extension.
fn run(r: f64) -> f64 {
    (1. - FRAC_PI_4) * r * r
}
fn square(r: f64) -> f64 {
    (5. / 3. - FRAC_PI_2) * r.powi(3)
}

#[test]
fn closed_rims_trim_at_both_outside_and_reflex_turns() {
    let mut t = Topology::new();
    let bx = make_box(&mut t, 20., 12., 8.).unwrap();
    let l = prism(
        &mut t,
        &[
            (0., 0.),
            (20., 0.),
            (20., 6.),
            (6., 6.),
            (6., 18.),
            (0., 18.),
        ],
        0.,
        8.,
    );
    for (body, count, length) in [(bx, 4, 64.), (l, 6, 76.)] {
        let mut edges = rim(&t, body, 8., |_| true);
        assert_eq!(edges.len(), count);
        for r in [0.75, 2.] {
            edges.reverse();
            let result = fillet_mitered(&mut t, body, &edges, r).unwrap();
            assert_eq!(result.succeeded, edges);
            assert!(!result.is_partial && result.face_origins.is_some());
            // Both outlines have four more inset turns than extensions.
            // Each shortened cylinder loses r² ∫(1-cos θ)dθ at that end.
            check(
                &t,
                body,
                result.solid,
                count,
                4. * square(r) - length * run(r),
                (FRAC_PI_2 - 2.) * length * r + 4. * (3. - PI) * r * r,
            );
            let p = |d| Point3::new(d * r, d * r, 8. - 0.5 * r);
            let points = [p(0.11), p(0.2)];
            assert_eq!(
                classify_points(&t, result.solid, &points, 1e-4, 1e-7).unwrap(),
                [Outside, Inside]
            );
            let routed = fillet_cascade_mitered(&mut t, body, &edges, r).unwrap();
            check(
                &t,
                body,
                routed.solid,
                count,
                4. * square(r) - length * run(r),
                (FRAC_PI_2 - 2.) * length * r + 4. * (3. - PI) * r * r,
            );
            let default = fillet_cascade(&mut t, body, &edges, r).unwrap();
            assert_eq!(
                classify_points(&t, default.solid, &points, 1e-4, 1e-7).unwrap(),
                [Outside, Outside]
            );
        }
    }
}

#[test]
fn adjacent_post_feet_extend_past_the_sharp_edge() {
    let mut t = Topology::new();
    let plate = make_box(&mut t, 20., 20., 10.).unwrap();
    let post = prism(
        &mut t,
        &[(5., 5.), (15., 5.), (15., 15.), (5., 15.)],
        10.,
        5.,
    );
    let body = fuse_solids(&mut t, &[plate, post]).unwrap();
    let edges = rim(&t, body, 10., |p| {
        (p.y() - 5.).abs() < 1e-8 || (p.x() - 15.).abs() < 1e-8
    });
    assert_eq!(edges.len(), 2);
    for r in [0.8, 2.] {
        assert!(rectangular_turns(&t, body, &edges).unwrap());
        let result = fillet_mitered(&mut t, body, &edges, r).unwrap();
        // One extra square, two extended bands, and two flush end facets.
        check(
            &t,
            body,
            result.solid,
            1,
            20. * run(r) + square(r),
            (FRAC_PI_2 - 2.) * 20. * r + (PI - 3.) * r * r + 2. * run(r),
        );
        let p = |d| Point3::new(15. + d * r, 5. - d * r, 10. + 0.5 * r);
        let points = [p(0.11), p(0.16)];
        assert_eq!(
            classify_points(&t, result.solid, &points, 1e-4, 1e-7).unwrap(),
            [Inside, Outside]
        );
        let default = fillet_cascade(&mut t, body, &edges, r).unwrap();
        assert_eq!(
            classify_points(&t, default.solid, &points, 1e-4, 1e-7).unwrap(),
            [Outside, Outside]
        );
    }
}

#[test]
fn radii_at_or_below_the_linear_tolerance_are_invalid() {
    let mut t = Topology::new();
    let bx = make_box(&mut t, 12., 6., 8.).unwrap();
    let edges = rim(&t, bx, 8., |_| true);
    let limit = remus_math::tolerance::Tolerance::new().linear;
    let before = live_state(&t);
    for radius in [limit, limit * 0.5, f64::NAN, f64::INFINITY] {
        assert!(matches!(fillet_mitered(&mut t, bx, &edges, radius),
            Err(crate::OperationsError::InvalidInput { reason }) if reason.contains("linear tolerance")));
        assert_eq!(live_state(&t), before);
    }
}

#[test]
fn unsupported_or_overlapping_corners_refuse_atomically() {
    let mut t = Topology::new();
    let bx = make_box(&mut t, 12., 6., 8.).unwrap();
    let triangle = prism(&mut t, &[(0., 0.), (12., 0.), (6., 8.)], 0., 8.);
    for (body, edges, r) in [
        (bx, solid_edges(&t, bx).unwrap(), 1.),
        (bx, rim(&t, bx, 8., |_| true), 3.),
        (triangle, rim(&t, triangle, 8., |_| true), 1.),
    ] {
        let before = live_state(&t);
        assert!(fillet_mitered(&mut t, body, &edges, r).is_err());
        assert_eq!(live_state(&t), before);
    }
}

#[test]
fn two_outer_edges_end_in_one_ellipse_and_two_circular_caps() {
    let mut t = Topology::new();
    let bx = make_box(&mut t, 12., 6., 8.).unwrap();
    let edges = rim(&t, bx, 8., |p| p.x().abs() < 1e-8 || p.y().abs() < 1e-8);
    assert_eq!(edges.len(), 2);
    let r = 1.25;
    let result = fillet_mitered(&mut t, bx, &edges, r).unwrap();
    check(
        &t,
        bx,
        result.solid,
        1,
        square(r) - 18. * run(r),
        (FRAC_PI_2 - 2.) * 18. * r + (3. - PI) * r * r - 2. * run(r),
    );
}

#[test]
fn post_foot_needs_room_for_the_diagonal_of_the_fill() {
    let mut t = Topology::new();
    let plate = make_box(&mut t, 20., 20., 10.).unwrap();
    // The clipped corner clears a radius-2 disk but cuts the 2 by 2 square.
    let cutter = prism(&mut t, &[(12., -1.), (21., -1.), (21., 8.)], -1., 12.);
    let plate =
        crate::boolean::boolean(&mut t, crate::boolean::BooleanOp::Cut, plate, cutter).unwrap();
    let post = prism(
        &mut t,
        &[(5., 5.), (15., 5.), (15., 15.), (5., 15.)],
        10.,
        5.,
    );
    let body = fuse_solids(&mut t, &[plate, post]).unwrap();
    let edges = rim(&t, body, 10., |p| {
        (p.y() - 5.).abs() < 1e-8 || (p.x() - 15.).abs() < 1e-8
    });
    assert_eq!(edges.len(), 2);
    let before = live_state(&t);
    let result = fillet_mitered(&mut t, body, &edges, 2.);
    assert!(matches!(result,
        Err(OperationsError::Unsupported { ref reason, .. }) if reason.contains("clearance")
    ));
    assert_eq!(live_state(&t), before);
}

#[test]
fn pocket_opening_extends_and_floor_trims_back() {
    let mut t = Topology::new();
    let block = make_box(&mut t, 20., 20., 10.).unwrap();
    let tool = prism(
        &mut t,
        &[(5., 5.), (15., 5.), (15., 15.), (5., 15.)],
        4.,
        8.,
    );
    let body =
        crate::boolean::boolean(&mut t, crate::boolean::BooleanOp::Cut, block, tool).unwrap();
    let r = 1.5;
    for (z, sign) in [(10., -1.), (4., 1.)] {
        let edges = rim(&t, body, z, |p| p.x() > 1. && p.x() < 19.);
        assert_eq!(edges.len(), 4);
        let result = fillet_mitered(&mut t, body, &edges, r).unwrap();
        check(
            &t,
            body,
            result.solid,
            4,
            sign * 40. * run(r) - 4. * square(r),
            (FRAC_PI_2 - 2.) * 40. * r + sign * 4. * (3. - PI) * r * r,
        );
    }
}

#[test]
fn combined_cascade_selects_mitres_before_construction() {
    let mut t = Topology::new();
    let body = make_box(&mut t, 12., 6., 8.).unwrap();
    let mut pair = rim(&t, body, 8., |p| p.x().abs() < 1e-8 || p.y().abs() < 1e-8);
    assert_eq!(pair.len(), 2);
    let r = 1.25;
    for _ in 0..2 {
        let result = fillet_cascade_mitered(&mut t, body, &[pair[0], pair[1], pair[0]], r).unwrap();
        check(
            &t,
            body,
            result.solid,
            1,
            square(r) - 18. * run(r),
            (FRAC_PI_2 - 2.) * 18. * r + (3. - PI) * r * r - 2. * run(r),
        );
        pair.reverse();
    }
    let contour = rim(&t, body, 8., |_| true);
    assert!(rectangular_turns(&t, body, &contour).unwrap());
    let before = live_state(&t);
    assert!(fillet_cascade_mitered(&mut t, body, &contour, 3.).is_err());
    assert_eq!(live_state(&t), before);
}

#[test]
fn combined_cascade_preserves_single_higher_order_and_oblique_rounds() {
    let mut t = Topology::new();
    let bx = make_box(&mut t, 12., 6., 8.).unwrap();
    let all = solid_edges(&t, bx).unwrap();
    let triangle = prism(&mut t, &[(0., 0.), (12., 0.), (6., 8.)], 0., 8.);
    let oblique = rim(&t, triangle, 8., |_| true);
    for (body, edges) in [(bx, &all[..1]), (bx, &all[..]), (triangle, &oblique[..])] {
        assert!(!rectangular_turns(&t, body, edges).unwrap());
        let mut control = t.clone();
        let original = fillet_cascade(&mut control, body, edges, 1.);
        let routed = fillet_cascade_mitered(&mut t, body, edges, 1.);
        if let Err(error) = original {
            assert_eq!(body, triangle);
            assert_eq!(routed.err().map(|e| e.to_string()), Some(error.to_string()));
        } else {
            let a = original.unwrap();
            let b = routed.unwrap();
            assert_eq!(a.engine, b.engine);
            assert_eq!(
                mass_properties(&control, a.solid).unwrap().mass.to_bits(),
                mass_properties(&t, b.solid).unwrap().mass.to_bits()
            );
        }
    }
}

#[test]
fn isolated_oblique_ridge_does_not_change_a_rectangular_turn() {
    let mut t = Topology::new();
    let body = prism(
        &mut t,
        &[(0., 0.), (15., 0.), (15., 12.), (12., 15.), (0., 15.)],
        0.,
        8.,
    );
    let mut edges = rim(&t, body, 8., |p| p.x().abs() < 1e-8 || p.y().abs() < 1e-8);
    assert_eq!(edges.len(), 2);
    let oblique = solid_edges(&t, body)
        .unwrap()
        .into_iter()
        .find(|&id| {
            let e = t.edge(id).unwrap();
            [e.start(), e.end()].into_iter().all(|v| {
                let p = t.vertex(v).unwrap().point();
                (p.x() - 15.).abs() < 1e-8 && (p.y() - 12.).abs() < 1e-8
            })
        })
        .unwrap();
    edges.push(oblique);
    for _ in 0..2 {
        let rounded = fillet_cascade_mitered(&mut t, body, &edges, 1.).unwrap();
        assert!(!rounded.is_partial);
        assert_eq!(rounded.succeeded.len(), 3);
        let creases = solid_edges(&t, rounded.solid)
            .unwrap()
            .into_iter()
            .filter(|&e| matches!(t.edge(e).unwrap().curve(), EdgeCurve::Ellipse(_)))
            .count();
        assert_eq!(creases, 1);
        assert!(
            validate_solid(&t, rounded.solid, &ValidateOptions::default())
                .unwrap()
                .is_valid()
        );
        edges.reverse();
    }
}
