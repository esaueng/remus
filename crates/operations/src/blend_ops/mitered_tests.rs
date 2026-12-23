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
        assert!(rectangular_turns(&t, body, &edges).unwrap() == Turns::Rectangular);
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
    assert!(rectangular_turns(&t, body, &contour).unwrap() == Turns::Rectangular);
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
        assert!(rectangular_turns(&t, body, edges).unwrap() == Turns::None);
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

/// A 20 × 20 × 10 box whose top edges at the origin corner are rounded R2
/// with a mitred crease, or the room around it (floor and walls meeting at
/// the origin corner) with its floor edges rounded so, and the upright edge
/// down that corner.
fn crease(t: &mut Topology, room: bool) -> (SolidId, Vec<EdgeId>) {
    let (body, z) = if room {
        let block = make_box(t, 24., 24., 14.).unwrap();
        crate::transform::transform_solid(
            t,
            block,
            &remus_math::mat::Mat4::translation(-4., -4., -4.),
        )
        .unwrap();
        let space = make_box(t, 24., 24., 14.).unwrap();
        let room =
            crate::boolean::boolean(t, crate::boolean::BooleanOp::Cut, block, space).unwrap();
        (room, 0.)
    } else {
        (make_box(t, 20., 20., 10.).unwrap(), 10.)
    };
    let edges = rim(t, body, z, |p| {
        (p.x().abs() < 1e-8 && p.y() > -1e-8) || (p.y().abs() < 1e-8 && p.x() > -1e-8)
    });
    assert_eq!(edges.len(), 2);
    let first = fillet_cascade_mitered(t, body, &edges, 2.).unwrap();
    assert!(!first.is_partial);
    let upright = solid_edges(t, first.solid)
        .unwrap()
        .into_iter()
        .filter(|&id| {
            let edge = t.edge(id).unwrap();
            [edge.start(), edge.end()].into_iter().all(|v| {
                let p = t.vertex(v).unwrap().point();
                p.x().abs() < 1e-8 && p.y().abs() < 1e-8 && p.z() > -1e-8
            })
        })
        .collect::<Vec<_>>();
    assert_eq!(upright.len(), 1);
    (first.solid, upright)
}

/// What the balls of radius `rr` rolled down the upright leave of the
/// box with its crease (`rr ≥ 2`): the block less each earlier round's
/// spandrel along its `20 − rr` past the corner column, less in the column
/// all but the upright's quarter disc up to `10 − rr` and the last ball's
/// octant above it.
fn crease_kept_volume(rr: f64) -> f64 {
    4000. - 2. * (20. - rr) * run(2.) - 10. * run(rr) - PI * rr.powi(3) / 12.
}

#[test]
fn upright_round_at_the_crease_radius_closes_in_an_octant() {
    let mut t = Topology::new();
    let (body, upright) = crease(&mut t, false);
    let result = fillet_cascade(&mut t, body, &upright, 2.).unwrap();
    assert!(!result.is_partial);
    let report = validate_solid(&t, result.solid, &ValidateOptions::default()).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    // The ball touching the upright's faces and both earlier rounds stands
    // still at (2, 2, 8): the upright's round runs up to it, and the corner
    // is its octant.
    let volume = mass_properties(&t, result.solid).unwrap().mass;
    assert!(
        (volume - crease_kept_volume(2.)).abs() < 1e-8,
        "{volume} vs {}",
        crease_kept_volume(2.)
    );
    let centre = Point3::new(2., 2., 8.);
    let corner = Vec3::new(-1., -1., 1.).normalize().unwrap();
    let points = [
        centre + corner * 1.9,
        centre + corner * 2.1,
        Point3::new(1., 1., 5.),
        Point3::new(0.5, 0.5, 5.),
    ];
    assert_eq!(
        classify_points(&t, result.solid, &points, 1e-4, 1e-7).unwrap(),
        [Inside, Outside, Inside, Outside]
    );
}

/// What balls of radius `rr < 2` rolled down the upright and up the crease
/// keep of the box, independently of the walk. A ball touching both earlier
/// rounds from inside has its centre on their crease scaled about the point
/// where their axes cross, `(2, 2, 8)`, by `d / 2` (`d = 2 − rr`), on
/// `γ(φ) = (2 − d cos φ, 2 − d cos φ, 8 + d sin φ)`. Below `z = 8` the
/// upright's quarter disc takes `run(rr)` along its 8; in the corner cell
/// `[0, 2]² × [8, 10]`, whose material the mitred rounds leave as an eighth
/// of a bicylinder (`16 / 3`), the kept material is the cell's material
/// eroded by `rr` and grown by `rr` again: by Steiner's formula over the
/// eroded set's normal bundle, its volume `2d³/3`, the prism over its two
/// flat sides `d (4 − d²)`, the ball's octant at its apex `π rr³ / 6` (two
/// quarter caps) and the tube about its crease `rr² d J / 2`, where `J`
/// integrates the crease's speed times its turning angle,
/// `J = ∫₀^{π/2} √(1 + sin²φ) arccos(sin²φ) dφ`. A slice integral of the
/// rolled balls checked it to 1e-5 at 1, 1.9 and 2.
fn crease_rolled_volume(rr: f64) -> f64 {
    let d = 2. - rr;
    let n = 20_000;
    let h = FRAC_PI_2 / f64::from(n);
    let speed_turn = |phi: f64| {
        let s = phi.sin().powi(2);
        (1. + s).sqrt() * s.min(1.).acos()
    };
    let j = (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.
            } else if i % 2 == 1 {
                4.
            } else {
                2.
            };
            w * speed_turn(h * f64::from(i))
        })
        .sum::<f64>()
        * h
        / 3.;
    let mitred = 4000. - 40. * run(2.) + square(2.);
    let cell = 2. * d.powi(3) / 3. + d * (4. - d * d) + PI * rr.powi(3) / 6. + rr * rr * d * j / 2.;
    mitred - 8. * run(rr) - (16. / 3. - cell)
}

/// How far the sampled points of every NURBS face of `solid` lie from the
/// surface balls of radius `rr < 2` sweep along the crease (and, with
/// `upright`, from the upright's round below it), read in the box's frame
/// (`room` mirrors the room's air onto the box by `z → 10 − z`).
fn crease_band_deviation(t: &Topology, solid: SolidId, rr: f64, room: bool) -> f64 {
    let d = 2. - rr;
    let centres: Vec<Point3> = (0..=4000)
        .map(|i| {
            let phi = FRAC_PI_2 * f64::from(i) / 4000.;
            Point3::new(2. - d * phi.cos(), 2. - d * phi.cos(), 8. + d * phi.sin())
        })
        .collect();
    let mut worst = 0f64;
    let mut faces = 0;
    for f in remus_topology::explorer::solid_faces(t, solid).unwrap() {
        let FaceSurface::Nurbs(s) = t.face(f).unwrap().surface() else {
            continue;
        };
        faces += 1;
        let (u0, u1) = s.domain_u();
        let (v0, v1) = s.domain_v();
        let m = 24;
        for i in 0..=m {
            for j in 0..=m {
                let q = s.evaluate(
                    u0 + (u1 - u0) * f64::from(i) / f64::from(m),
                    v0 + (v1 - v0) * f64::from(j) / f64::from(m),
                );
                let p = if room {
                    Point3::new(q.x(), q.y(), 10. - q.z())
                } else {
                    q
                };
                let swept = centres
                    .iter()
                    .map(|&c| ((p - c).length() - rr).abs())
                    .fold(f64::INFINITY, f64::min);
                let upright = if room && p.z() <= 8. {
                    ((p.x() - rr).hypot(p.y() - rr) - rr).abs()
                } else {
                    f64::INFINITY
                };
                worst = worst.max(swept.min(upright));
            }
        }
    }
    assert_eq!(faces, 1);
    worst
}

/// The radii under the earlier rounds' that the crease regressions roll.
const UNDER_THE_CREASE: [f64; 3] = [1., 1.9, 2. * (1. - 1e-6)];

/// How far the volume rolled up the crease may fall short of
/// [`crease_rolled_volume`]. The band is linear between its stations, so its
/// contacts' chords lie inside the earlier rounds and its arcs inside the
/// balls, and every span takes a little more than the balls do: spaced at
/// the walker's sag the band took 2.1e-3 more (a ball just under the rounds'
/// radius), past 1e-6 of the part's area (1.55e-3); laid down closer it
/// takes at most 6.6e-4 more, in the box or the room, up the crease either
/// way.
const ROLLED_SHORTFALL: f64 = 8e-4;

/// `kept`, the volume a crease fillet left of the box (or the air it left
/// in the room), is the closed form's less at most [`ROLLED_SHORTFALL`].
fn assert_rolled(kept: f64, rr: f64, case: &str) {
    let rolled = crease_rolled_volume(rr);
    assert!(
        kept <= rolled + 1e-6 && rolled - kept < ROLLED_SHORTFALL,
        "{case} {rr}: {kept} vs {rolled}"
    );
}

#[test]
fn upright_round_under_the_crease_radius_rolls_up_the_crease() {
    // The closed forms meet where the ball fills the crease.
    assert!((crease_rolled_volume(2.) - crease_kept_volume(2.)).abs() < 1e-9);
    for rr in UNDER_THE_CREASE {
        let mut t = Topology::new();
        let (body, upright) = crease(&mut t, false);
        let result = fillet_cascade(&mut t, body, &upright, rr).unwrap();
        assert!(!result.is_partial);
        assert_eq!(result.engine, BlendEngine::Walking, "{rr}");
        let report = validate_solid(&t, result.solid, &ValidateOptions::default()).unwrap();
        assert!(report.is_valid(), "{rr}: {:?}", report.issues);
        // The band is laid down within a quarter of the walker's sag of the
        // swept balls, 2.5e-5 of the radius between stations at its contacts
        // and across its arcs: it lies within 3.6e-5 of them (sampled), and
        // holds at most `ROLLED_SHORTFALL` less than they keep. Sections
        // square to the upright, cut through the crease, held 0.16 to 0.23
        // less, the ball standing under the crease 0.11 less.
        let deviation = crease_band_deviation(&t, result.solid, rr, false);
        assert!(deviation < 1e-4, "{rr}: {deviation}");
        let volume = mass_properties(&t, result.solid).unwrap().mass;
        assert_rolled(volume, rr, "box");
    }
}

#[test]
fn upright_round_under_the_crease_radius_rolls_either_way_up_it() {
    // At the other corners the upright runs the other way up the crease
    // where its start lies at the box's floor.
    for (cx, cy) in [(20., 0.), (20., 20.)] {
        for rr in [1.9, 2. * (1. - 1e-6)] {
            let mut t = Topology::new();
            let body = make_box(&mut t, 20., 20., 10.).unwrap();
            let edges = rim(&t, body, 10., |p| {
                (p.x() - cx).abs() < 1e-8 || (p.y() - cy).abs() < 1e-8
            });
            assert_eq!(edges.len(), 2);
            let first = fillet_cascade_mitered(&mut t, body, &edges, 2.).unwrap();
            let upright: Vec<_> = solid_edges(&t, first.solid)
                .unwrap()
                .into_iter()
                .filter(|&id| {
                    let edge = t.edge(id).unwrap();
                    [edge.start(), edge.end()].into_iter().all(|v| {
                        let p = t.vertex(v).unwrap().point();
                        (p.x() - cx).abs() < 1e-8 && (p.y() - cy).abs() < 1e-8
                    })
                })
                .collect();
            assert_eq!(upright.len(), 1);
            let result = fillet_cascade(&mut t, first.solid, &upright, rr).unwrap();
            assert_eq!(result.engine, BlendEngine::Walking, "{cx} {cy} {rr}");
            let report = validate_solid(&t, result.solid, &ValidateOptions::default()).unwrap();
            assert!(report.is_valid(), "{rr}: {:?}", report.issues);
            let volume = mass_properties(&t, result.solid).unwrap().mass;
            assert_rolled(volume, rr, &format!("box corner ({cx}, {cy})"));
        }
    }
}

/// The box with its crease once the upright is rounded at `rr > 2` and the
/// earlier rounds are rebuilt after it: the upright's round runs up to the
/// earlier rounds' axes, and above them balls of R2 roll round its rim on a
/// quarter torus about the upright's axis, its tube's centre `rr − 2` from
/// that axis. `swept` is `∫ tube²` over the rim's height in closed form
/// (`z = 8 + 2 sin t`).
fn crease_rim_torus_volume(rr: f64) -> f64 {
    let k = rr - 2.;
    let swept = 2. * k * k + 2. * PI * k + 16. / 3.;
    4000. - 2. * (20. - rr) * run(2.) - 8. * run(rr) - (2. * rr * rr - FRAC_PI_4 * swept)
}

#[test]
fn upright_round_just_over_the_crease_radius_rounds_its_rim_on_a_torus() {
    // Just over the earlier radius no ball touches both rounds from inside;
    // the earlier rounds are rebuilt after the upright's and roll round its
    // rim on a torus whose ring, `rr − 2`, is within the walker's contact
    // allowance but not the modelling tolerance (once read as the sphere of
    // a zero ring, which put both plane contacts on one pole and refused).
    for rr in [2. * (1. + 5e-7), 2. * (1. + 1e-6)] {
        let mut t = Topology::new();
        let (body, upright) = crease(&mut t, false);
        let result = fillet_cascade(&mut t, body, &upright, rr).unwrap();
        assert!(!result.is_partial);
        let report = validate_solid(&t, result.solid, &ValidateOptions::default()).unwrap();
        assert!(report.is_valid(), "{rr}: {:?}", report.issues);
        let tori: Vec<_> = remus_topology::explorer::solid_faces(&t, result.solid)
            .unwrap()
            .into_iter()
            .filter_map(|f| match t.face(f).unwrap().surface() {
                FaceSurface::Torus(torus) => Some((torus.major_radius(), torus.minor_radius())),
                FaceSurface::Plane { .. }
                | FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Nurbs(_) => None,
            })
            .collect();
        assert_eq!(tori.len(), 1, "{rr}");
        assert!((tori[0].0 - (rr - 2.)).abs() < 1e-12, "{rr}");
        assert!((tori[0].1 - 2.).abs() < 1e-12, "{rr}");
        let volume = mass_properties(&t, result.solid).unwrap().mass;
        let closed = crease_rim_torus_volume(rr);
        assert!((volume - closed).abs() < 1e-8, "{rr}: {volume} vs {closed}");
    }
}

#[test]
fn upright_round_whose_ring_is_neither_point_nor_torus_refuses() {
    // A ring of two to four tenths of a nanometre is past the modelling
    // tolerance, so the corner is no sphere, yet the earlier rounds are not
    // rebuilt round the upright's rim on a torus either: the round is
    // refused and the box is left as it was.
    for rr in [2. * (1. + 1e-7), 2. * (1. + 2e-7)] {
        let mut t = Topology::new();
        let (body, upright) = crease(&mut t, false);
        let before = live_state(&t);
        assert!(fillet_cascade(&mut t, body, &upright, rr).is_err(), "{rr}");
        assert_eq!(live_state(&t), before, "{rr}");
    }
}

#[test]
fn upright_round_wider_than_the_crease_stays_within_its_limits() {
    let rr = 2.231_55;
    let mut t = Topology::new();
    let (body, upright) = crease(&mut t, false);
    let result = fillet_cascade(&mut t, body, &upright, rr).unwrap();
    assert!(!result.is_partial);
    let report = validate_solid(&t, result.solid, &ValidateOptions::default()).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    // No ball of `rr` touches both earlier rounds, so the path of centres
    // ends at the last ball that fits, centred at P = (rr, rr, 10 − rr).
    // Within rr(1 + √2) of P the result lies between what the balls leave
    // and the box as the first call left it.
    let tip = Point3::new(rr, rr, 10. - rr);
    let reach = rr * (1. + std::f64::consts::SQRT_2);
    let first = |p: Point3| {
        let spandrel = |a: f64| a < 2. && p.z() > 8. && (a - 2.).hypot(p.z() - 8.) > 2.;
        !spandrel(p.x()) && !spandrel(p.y())
    };
    let kept = |p: Point3| {
        let up = (p.x() - rr).hypot(p.y() - rr) < rr && p.z() < tip.z();
        let column = p.x() < rr && p.y() < rr;
        first(p) && !(column && !up && (p - tip).length() >= rr)
    };
    let more = |p: Point3| kept(p) || (first(p) && (p - tip).length() < reach);
    // The upright's round runs up to the earlier rounds' axes, and above
    // them balls of R2 roll round its rim on a quarter spindle torus about
    // the upright's axis, its tube's centre `rr − 2` from that axis.
    let tube = |z: f64| rr - 2. + (4. - (z - 8.) * (z - 8.)).sqrt();
    let held = |p: Point3| {
        if p.x() >= rr || p.y() >= rr {
            return first(p);
        }
        let r = (p.x() - rr).hypot(p.y() - rr);
        if p.z() <= 8. {
            r <= rr
        } else {
            r <= tube(p.z())
        }
    };
    let closed = crease_rim_torus_volume(rr);
    let volume = mass_properties(&t, result.solid).unwrap().mass;
    assert!((volume - closed).abs() < 1e-8, "{volume} vs {closed}");
    // The suite's section integral of `more` bounds it, independently.
    assert!(volume > crease_kept_volume(rr) && volume < 3_963.215_111);
    let n = 9;
    let at = |i: usize, lo: f64, hi: f64| lo + (hi - lo) * (i as f64 + 0.5) / n as f64;
    let points: Vec<_> = (0..n * n * n)
        .map(|k| {
            Point3::new(
                at(k % n, 0., 5.),
                at(k / n % n, 0., 5.),
                at(k / (n * n), 4.5, 10.),
            )
        })
        .collect();
    let mut decided = 0;
    for &p in &points {
        // The batch ray classifier misreads points under the spindle torus;
        // the robust one reads them.
        let class =
            crate::classify::classify_point_robust(&t, result.solid, p, 1e-3, 1e-7).unwrap();
        assert_eq!(class == Inside, held(p), "{p:?}");
        if kept(p) {
            assert_ne!(class, Outside, "{p:?} must be held");
            decided += 1;
        } else if !more(p) {
            assert_ne!(class, Inside, "{p:?} must not be held");
            decided += 1;
        }
    }
    assert!(decided > n * n * n / 2, "{decided}");
}

#[test]
fn room_twin_of_the_crease_rolls_up_its_crease() {
    // The room's air is the box mirrored by `z → 10 − z`: rounding its floor
    // edges and upright adds to the room what the box loses. Under the
    // earlier radius its band, upright and crease, is walked as the box's.
    for rr in UNDER_THE_CREASE {
        let mut t = Topology::new();
        let (body, upright) = crease(&mut t, true);
        let result = fillet_cascade(&mut t, body, &upright, rr).unwrap();
        assert!(!result.is_partial);
        assert_eq!(result.engine, BlendEngine::Walking, "{rr}");
        let report = validate_solid(&t, result.solid, &ValidateOptions::default()).unwrap();
        assert!(report.is_valid(), "{rr}: {:?}", report.issues);
        let deviation = crease_band_deviation(&t, result.solid, rr, true);
        assert!(deviation < 1e-4, "{rr}: {deviation}");
        let air = 24. * 24. * 14. - mass_properties(&t, result.solid).unwrap().mass;
        assert_rolled(air, rr, "room");
    }
    // At the earlier radius the floor rounds are rebuilt after the upright's,
    // their walked ends 1.7e-4 from the octant the box closes in.
    let mut t = Topology::new();
    let (body, upright) = crease(&mut t, true);
    let result = fillet_cascade(&mut t, body, &upright, 2.).unwrap();
    assert!(!result.is_partial);
    let report = validate_solid(&t, result.solid, &ValidateOptions::default()).unwrap();
    assert!(report.is_valid(), "{:?}", report.issues);
    let air = 24. * 24. * 14. - mass_properties(&t, result.solid).unwrap().mass;
    assert!((air - crease_kept_volume(2.)).abs() < 1e-3, "{air}");
}

/// Placement must preserve the ball path and both contact curves. Bring
/// the result back to model coordinates to compare with the same oracle.
#[test]
fn crossed_crease_survives_placement_and_scale() {
    use crate::transform::transform_solid;
    use remus_math::mat::Mat4;

    for room in [false, true] {
        for (scale, shift) in [(1., 1e6), (0.01, 0.), (100., 0.)] {
            let mut t = Topology::new();
            let (body, upright) = crease(&mut t, room);
            let frame = Mat4::translation(shift, -shift, shift) * Mat4::scale(scale, scale, scale);
            transform_solid(&mut t, body, &frame).unwrap();
            let case = format!("room={room} scale={scale} shift={shift}");
            let result = fillet_cascade(&mut t, body, &upright, scale).unwrap();
            assert!(!result.is_partial, "{case}");
            assert_eq!(result.engine, BlendEngine::Walking, "{case}");
            transform_solid(&mut t, result.solid, &frame.inverse().unwrap()).unwrap();
            let report = validate_solid(&t, result.solid, &ValidateOptions::default()).unwrap();
            assert!(report.is_valid(), "{case}: {:?}", report.issues);
            let deviation = crease_band_deviation(&t, result.solid, 1., room);
            assert!(deviation < 4e-4, "{case}: {deviation}");
        }
    }
}

/// A room whose end wall leans 6° (`s = 1`: its top toward the room's air,
/// `s = −1`: away from it): a block less a wedge, the floor `z = 0`, the
/// side wall `y = 0`, the end wall `nl · p = 0` square to the side wall, and
/// the upright between the walls through the origin. Without `room`, the
/// wedge itself, whose material is the room's air about that corner.
fn leaning_room(t: &mut Topology, s: f64, room: bool) -> SolidId {
    let (nl, up) = leaning_frame(s);
    let placed = |t: &mut Topology, lo: [f64; 3], hi: [f64; 3]| {
        let b = make_box(t, hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]).unwrap();
        let shift = remus_math::mat::Mat4::translation(lo[0], lo[1], lo[2]);
        crate::transform::transform_solid(t, b, &shift).unwrap();
        b
    };
    let wedge = make_box(t, 60., 60., 60.).unwrap();
    let o = up * -10.;
    let frame = remus_math::mat::Mat4([
        [nl.x(), 0., up.x(), o.x()],
        [nl.y(), 1., up.y(), o.y()],
        [nl.z(), 0., up.z(), o.z()],
        [0., 0., 0., 1.],
    ]);
    crate::transform::transform_solid(t, wedge, &frame).unwrap();
    let clip = placed(t, [-10., 0., 0.], [24., 24., 14.]);
    let wedge =
        crate::boolean::boolean(t, crate::boolean::BooleanOp::Intersect, wedge, clip).unwrap();
    if !room {
        return wedge;
    }
    let block = placed(t, [-4., -4., -4.], [20., 20., 10.]);
    crate::boolean::boolean(t, crate::boolean::BooleanOp::Cut, block, wedge).unwrap()
}

/// The leaning end wall's unit normal into the air and the upright's
/// direction.
fn leaning_frame(s: f64) -> (Vec3, Vec3) {
    let (sin, cos) = (6f64 * s).to_radians().sin_cos();
    (Vec3::new(cos, 0., -sin), Vec3::new(sin, 0., cos))
}

fn nearest_edge(t: &Topology, solid: SolidId, p: Point3) -> EdgeId {
    solid_edges(t, solid)
        .unwrap()
        .into_iter()
        .map(|e| (crate::distance::point_to_edge(t, p, e).unwrap().distance, e))
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// Whether `q` near the leaning room's corner lies in its air once both
/// floor edges are rounded at R2 and the rounds' fills meet as a union, and
/// its distance from the material when it does, in closed form. A fill
/// lies under its round's axis, between the contact lines' normal planes.
fn leaning_air(s: f64, q: Point3) -> Option<f64> {
    leaning_air_at(s, 2., q)
}

/// [`leaning_air`] with the floor edges rounded at `R`.
#[allow(non_snake_case)]
fn leaning_air_at(s: f64, R: f64, q: Point3) -> Option<f64> {
    let (nl, _) = leaning_frame(s);
    let v = Vec3::new(q.x(), q.y(), q.z());
    let mut distance = q.y().min(q.z()).min(nl.dot(v));
    // The side wall's round: its axis along x at y = z = R.
    if q.y() <= R && q.z() <= R {
        distance = distance.min(R - (q.y() - R).hypot(q.z() - R));
    }
    // The end wall's round: its axis along y where z = R and nl · p = R,
    // its contacts toward −z and −nl.
    let (wx, wz) = (q.x() - R * (1. - nl.z()) / nl.x(), q.z() - R);
    let beta = -wx / nl.x();
    if -wz - beta * nl.z() >= 0. && beta >= 0. {
        distance = distance.min(R - wx.hypot(wz));
    }
    (distance > 0.).then_some(distance)
}

/// The leaning room's volume after both floor edges are rounded at R2, in
/// closed form (`s = 1`, `s = −1`).
const LEANING_FLOOR_ROUNDED: [f64; 2] = [4_207.143_876_193_992, 3_988.857_198_262_888_7];

/// The volume and area of the leaning room once its upright is rounded
/// after the floor edges, at `rr` 1 and 1.5 (`s = 1`, then `s = −1`): the
/// exact solid the rolled balls leave, computed outside this kernel.
const LEANING_UPRIGHT_ROUNDED: [(f64, f64, f64, f64); 4] = [
    (1., 1., 4_209.148_272_674_289, 2_476.530_330_548_887),
    (1., 1.5, 4_211.662_636_120_795_5, 2_474.605_085_414_329),
    (-1., 1., 3_990.861_792_288_017_6, 2_442.565_555_109_337),
    (-1., 1.5, 3_993.376_468_550_806_3, 2_440.639_864_514_525),
];

/// Round the leaning room's (or wedge's) floor edges at R2 with the
/// oblique mitre.
fn leaning_floor_rounded(t: &mut Topology, s: f64, room: bool) -> BlendResult {
    let room = leaning_room(t, s, room);
    let edges =
        [Point3::new(10., 0., 0.), Point3::new(0., 10., 0.)].map(|p| nearest_edge(t, room, p));
    fillet_cascade_mitered(t, room, &edges, 2.).unwrap()
}

#[test]
fn leaning_floor_rounds_meet_in_an_oblique_mitre() {
    // The room's floor edges are concave, the wedge's convex; about the
    // corner both rounds' fills meet as one union, which the room gains and
    // the wedge loses.
    for (k, s) in [1., -1.].into_iter().enumerate() {
        for room in [true, false] {
            let case = format!("s={s} room={room}");
            let mut t = Topology::new();
            let first = leaning_floor_rounded(&mut t, s, room);
            assert!(!first.is_partial, "{case}");
            let report = validate_solid(&t, first.solid, &ValidateOptions::default()).unwrap();
            assert!(report.is_valid(), "{case}: {:?}", report.issues);
            let volume = mass_properties(&t, first.solid).unwrap().mass;
            if room {
                let closed = LEANING_FLOOR_ROUNDED[k];
                assert!(
                    (volume - closed).abs() < 1e-8,
                    "{case}: {volume} vs {closed}"
                );
            }
            for deflection in [0.05, 0.01] {
                let audit = crate::tessellate::mesh_audit::audit_display_mesh(
                    &t,
                    first.solid,
                    deflection,
                    0.5,
                );
                assert!(
                    audit.sound(deflection, volume),
                    "{case} {deflection}: {audit:?}"
                );
            }
            // About the corner, read away from the boundary.
            let n = 12;
            let at = |i: usize| 0.05 + 3.9 * (i as f64 + 0.5) / n as f64;
            let steps = [
                Vec3::new(0., 0., 0.),
                Vec3::new(1e-2, 0., 0.),
                Vec3::new(-1e-2, 0., 0.),
                Vec3::new(0., 1e-2, 0.),
                Vec3::new(0., -1e-2, 0.),
                Vec3::new(0., 0., 1e-2),
                Vec3::new(0., 0., -1e-2),
            ];
            let mut points = Vec::new();
            let mut truth = Vec::new();
            for i in 0..n * n * n {
                let p = Point3::new(at(i % n) - 0.4, at(i / n % n), at(i / (n * n)));
                let air = steps.map(|step| leaning_air(s, p + step).is_some());
                if air.iter().all(|&a| a == air[0]) {
                    points.push(p);
                    truth.push(if air[0] == room { Outside } else { Inside });
                }
            }
            assert!(points.len() > n * n * n / 2, "{case}");
            let classes = classify_points(&t, first.solid, &points, 1e-4, 1e-7).unwrap();
            for ((p, class), want) in points.iter().zip(classes).zip(truth) {
                assert_eq!(class, want, "{case}: {p:?}");
            }
        }
    }
}

#[test]
fn leaning_upright_rounds_down_the_crease() {
    for (s, rr, closed_volume, closed_area) in LEANING_UPRIGHT_ROUNDED {
        let case = format!("s={s} rr={rr}");
        let mut t = Topology::new();
        let first = leaning_floor_rounded(&mut t, s, true);
        let (nl, up) = leaning_frame(s);
        let upright = nearest_edge(&t, first.solid, Point3::new(0., 0., 0.) + up * 6.);
        let result = fillet_cascade_mitered(&mut t, first.solid, &[upright], rr).unwrap();
        assert!(!result.is_partial, "{case}");
        assert_eq!(result.engine, BlendEngine::Walking, "{case}");
        let report = validate_solid(&t, result.solid, &ValidateOptions::default()).unwrap();
        assert!(report.is_valid(), "{case}: {:?}", report.issues);
        // The band is walked within the walker's sag of the rolled balls
        // where it leaves the upright's round, as in the upright room.
        let volume = mass_properties(&t, result.solid).unwrap().mass;
        let area = solid_area_with_ruled_walls(&t, result.solid, 1e-4).unwrap();
        assert!((volume - closed_volume).abs() < 2.5e-3, "{case}: {volume}");
        assert!((area - closed_area).abs() < 1e-3, "{case}: {area}");
        for deflection in [0.05, 0.01] {
            let audit = crate::tessellate::mesh_audit::audit_display_mesh(
                &t,
                result.solid,
                deflection,
                0.5,
            );
            assert!(
                audit.sound(deflection, closed_volume),
                "{case} {deflection}: {audit:?}"
            );
        }
        // Every point of the band is a contact of a ball of `rr` the first
        // call's material touches without entering: its centre, `rr` along
        // the outward normal, lies `rr` from that material. The upright's
        // round is its exact cylinder; the rest is walked.
        let (mesh, offsets) =
            crate::tessellate::tessellate_solid_grouped_with_tolerance(&t, result.solid, 0.01, 0.1)
                .unwrap();
        let faces = remus_topology::explorer::solid_faces(&t, result.solid).unwrap();
        let (mut cylinders, mut walked) = (0, 0);
        let mut probes = Vec::new();
        for (index, &f) in faces.iter().enumerate() {
            let face = t.face(f).unwrap();
            let exact = match face.surface() {
                FaceSurface::Cylinder(c) if (c.radius() - rr).abs() < 1e-12 => true,
                FaceSurface::Nurbs(_) => false,
                FaceSurface::Plane { .. }
                | FaceSurface::Cylinder(_)
                | FaceSurface::Cone(_)
                | FaceSurface::Sphere(_)
                | FaceSurface::Torus(_) => continue,
            };
            let mut worst = 0f64;
            let (start, end) = (offsets[index] as usize / 3, offsets[index + 1] as usize / 3);
            for tri in start..end {
                let o = Point3::new(0., 0., 0.);
                let c = [0, 1, 2].map(|k| mesh.positions[mesh.indices[3 * tri + k] as usize] - o);
                let centroid = o + (c[0] + c[1] + c[2]) * (1. / 3.);
                let (u, v) = face.surface().project_point(centroid).unwrap();
                let p = face.surface().evaluate(u, v).unwrap();
                let n = crate::query::effective_face_normal(&t, f, p).unwrap();
                let reach = leaning_air(s, p + n * rr).unwrap_or(0.);
                worst = worst.max((reach - rr).abs());
                if tri % 16 == 0 && p.z() < 9.9 {
                    probes.push((p + n * 2e-2, Outside));
                    probes.push((p - n * 2e-2, Inside));
                }
            }
            if exact {
                cylinders += 1;
                assert!(worst < 1e-9, "{case}: cylinder {worst}");
            } else {
                walked += 1;
                assert!(worst < 7e-4, "{case}: walked band {worst}");
            }
        }
        assert_eq!((cylinders, walked), (1, 1), "{case}");
        // Across the upright, its quarter disc in closed form: the walls are
        // square, so the round crosses their bisector rr (√2 − 1) out.
        let across = (nl + Vec3::new(0., 1., 0.)).normalize().unwrap();
        let fill = rr * (std::f64::consts::SQRT_2 - 1.);
        for z in [3., 5., 7., 9.] {
            let foot = Point3::new(0., 0., 0.) + up * (z / up.z());
            probes.push((foot + across * (0.9 * fill), Inside));
            probes.push((foot + across * (1.1 * fill), Outside));
        }
        let points: Vec<_> = probes.iter().map(|&(p, _)| p).collect();
        let classes = classify_points(&t, result.solid, &points, 1e-4, 1e-7).unwrap();
        for ((p, want), class) in probes.iter().zip(classes) {
            assert_eq!(class, *want, "{case}: {p:?}");
        }
    }
}

#[test]
fn leaning_floor_turns_fall_back_to_the_cascade_unchanged() {
    // At R9.5 the oblique mitre of the room leaning one way finds no room
    // under its upright: the mitre refuses with the live topology as it
    // was, and the combined cascade then builds exactly what the ordinary
    // cascade builds.
    let mut t = Topology::new();
    let room = leaning_room(&mut t, 1., true);
    let edges =
        [Point3::new(10., 0., 0.), Point3::new(0., 10., 0.)].map(|p| nearest_edge(&t, room, p));
    assert!(rectangular_turns(&t, room, &edges).unwrap() == Turns::Oblique);
    let before = live_state(&t);
    assert!(fillet_mitered(&mut t, room, &edges, 9.5).is_err());
    assert_eq!(live_state(&t), before);
    let mut control = t.clone();
    let original = fillet_cascade(&mut control, room, &edges, 9.5);
    let routed = fillet_cascade_mitered(&mut t, room, &edges, 9.5);
    match (original, routed) {
        (Err(a), Err(b)) => {
            assert_eq!(a.to_string(), b.to_string());
            assert_eq!(live_state(&t), before);
        }
        (Ok(a), Ok(b)) => {
            assert_eq!(a.engine, b.engine);
            assert_eq!(a.is_partial, b.is_partial);
            assert_eq!(
                mass_properties(&control, a.solid).unwrap().mass.to_bits(),
                mass_properties(&t, b.solid).unwrap().mass.to_bits()
            );
        }
        (a, b) => assert_eq!(a.map(|r| r.engine).ok(), b.map(|r| r.engine).ok()),
    }
}

#[test]
fn walls_that_are_not_square_take_no_oblique_mitre() {
    // A box sheared so its walls lean along the diagonal: the floor's two
    // edges at the corner still turn square, but the walls are not square
    // to each other. No mitre is defined there; the direct call refuses
    // atomically and the cascade never routes it to one.
    let mut t = Topology::new();
    let b = make_box(&mut t, 10., 10., 10.).unwrap();
    let shear = remus_math::mat::Mat4([
        [1., 0., 0.1, 0.],
        [0., 1., 0.1, 0.],
        [0., 0., 1., 0.],
        [0., 0., 0., 1.],
    ]);
    crate::transform::transform_solid(&mut t, b, &shear).unwrap();
    let edges = [Point3::new(5., 0., 0.), Point3::new(0., 5., 0.)].map(|p| nearest_edge(&t, b, p));
    assert!(rectangular_turns(&t, b, &edges).unwrap() == Turns::None);
    for r in [1., 2.] {
        let before = live_state(&t);
        assert!(fillet_mitered(&mut t, b, &edges, r).is_err(), "{r}");
        assert_eq!(live_state(&t), before, "{r}");
    }
}

#[test]
fn square_room_upright_stays_walked() {
    // Only a leaning upright starts on an exact cylinder its cap cuts; the
    // square room's upright keeps its walked band.
    for rr in UNDER_THE_CREASE {
        let mut t = Topology::new();
        let (body, upright) = crease(&mut t, true);
        let result = fillet_cascade(&mut t, body, &upright, rr).unwrap();
        let exact = remus_topology::explorer::solid_faces(&t, result.solid)
            .unwrap()
            .into_iter()
            .filter(|&f| {
                matches!(t.face(f).unwrap().surface(),
                    FaceSurface::Cylinder(c) if (c.radius() - rr).abs() < 1e-9)
            })
            .count();
        assert_eq!(exact, 0, "{rr}");
    }
}

#[test]
fn leaning_upright_refuses_where_its_contact_would_cross_a_notch() {
    // A notch in the side wall's top, `x0` along from the room's corner
    // (s = −1: the upright's top stands at x ≈ −1.05). At R1.5 the band's
    // contact on that wall runs from the top edge 1.48 from the corner
    // down its ruling, which drifts 0.105 along x per unit of drop: a notch
    // from x = 0.5 down to z = 9 lies across it, one from x = 0.8 clear of
    // it. Across, the band is refused with the topology unchanged (it was
    // built through the notch); clear, it is built as without the notch.
    let (s, rr) = (-1., 1.5);
    let closed = LEANING_UPRIGHT_ROUNDED[3];
    assert_eq!((closed.0, closed.1), (s, rr));
    let rounded = closed.2 - LEANING_FLOOR_ROUNDED[1];
    for x0 in [0.5, 0.8] {
        let mut t = Topology::new();
        let first = leaning_floor_rounded(&mut t, s, true);
        let tool = make_box(&mut t, 2.2, 3., 2.).unwrap();
        let place = remus_math::mat::Mat4::translation(x0, -2., 9.);
        crate::transform::transform_solid(&mut t, tool, &place).unwrap();
        let body =
            crate::boolean::boolean(&mut t, crate::boolean::BooleanOp::Cut, first.solid, tool)
                .unwrap();
        let (_, up) = leaning_frame(s);
        let upright = nearest_edge(&t, body, Point3::new(0., 0., 0.) + up * 6.);
        let before = live_state(&t);
        let volume = mass_properties(&t, body).unwrap().mass;
        let result = fillet_cascade_mitered(&mut t, body, &[upright], rr);
        if x0 < 0.8 {
            assert!(result.is_err(), "{x0}");
            assert_eq!(live_state(&t), before, "{x0}");
            continue;
        }
        let result = result.unwrap();
        assert!(!result.is_partial);
        let report = validate_solid(&t, result.solid, &ValidateOptions::default()).unwrap();
        assert!(report.is_valid(), "{x0}: {:?}", report.issues);
        let after = mass_properties(&t, result.solid).unwrap().mass;
        assert!(
            (after - volume - rounded).abs() < 2.5e-3,
            "{x0}: {}",
            after - volume
        );
        let audit = crate::tessellate::mesh_audit::audit_display_mesh(&t, result.solid, 0.01, 0.5);
        assert!(audit.sound(0.01, after), "{x0}: {audit:?}");
    }
}
