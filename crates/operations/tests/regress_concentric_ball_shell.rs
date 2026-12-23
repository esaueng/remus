//! Regression: a ball cut from a concentric ball (the AI CAD demo's turned
//! bowl, `turned-bowl-0`), then opened by a box.
//!
//! The cut leaves the inner sphere as a cavity, and the result's outer
//! shell is the outer sphere's two hemispheres. The boolean's lenient
//! validation reads the outer shell and admitted a two-face shell only as a
//! curved face closed by a planar one (a spherical cap and its disc), so the
//! exact cut was refused. Two analytic faces closing on each other, edge for
//! edge in opposite senses, not folded back onto each other and not inside
//! out, now pass.
//!
//! The box's bottom plane then crosses the cavity. Phase FF bounds a sphere
//! face by the hemisphere its loops wind round, and read that hemisphere
//! against the effective normal, which for the cavity's reversed faces is
//! the opposite one: the plane was never sectioned against the cavity, and
//! the classifier read the cavity's faces inside out too (a point in a ball
//! cut out of a box read as material). Both now read a face's side against
//! its stored normal, reversed or not, as `remus-check` does since #2305.
//!
//! Every result is held to its closed form (sphere and spherical-cap
//! volumes), validation, a closed manifold mesh, the face census, the cavity
//! shell and ray-cast probes, at three scales and two placements, off-centre
//! cavities included.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::mass_properties;
use remus_operations::primitives::{make_box, make_sphere};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::solid::SolidId;

fn place(topo: &mut Topology, solid: SolidId, scale: f64, at: Vec3) {
    transform_solid(topo, solid, &Mat4::scale(scale, scale, scale)).unwrap();
    transform_solid(topo, solid, &Mat4::translation(at.x(), at.y(), at.z())).unwrap();
}

/// Volume of the part of a ball of radius `r` below the plane `z = h`
/// (`|h| ≤ r`), from its centre.
fn ball_below(r: f64, h: f64) -> f64 {
    PI * (2.0 * r.powi(3) / 3.0 + r * r * h - h.powi(3) / 3.0)
}

fn check(
    what: &str,
    topo: &Topology,
    body: SolidId,
    census: (usize, usize),
    cavities: usize,
    volume: f64,
    probes: &[(Point3, bool)],
) {
    let (mut planes, mut spheres) = (0, 0);
    for f in solid_faces(topo, body).unwrap() {
        match topo.face(f).unwrap().surface().type_tag() {
            "plane" => planes += 1,
            "sphere" => spheres += 1,
            other => panic!("{what}: unexpected {other} face"),
        }
    }
    assert_eq!((planes, spheres), census, "{what}: face census");
    assert_eq!(
        topo.solid(body).unwrap().inner_shells().len(),
        cavities,
        "{what}: cavity shells"
    );
    let report = validate_solid(topo, body).unwrap();
    assert!(report.is_valid(), "{what}: {:#?}", report.issues);
    let mesh = tessellate_solid(topo, body, 0.002 * volume.cbrt()).unwrap();
    assert_eq!(boundary_edge_count(&mesh), 0, "{what}: open mesh");
    assert_eq!(
        non_manifold_edge_count(&mesh),
        0,
        "{what}: non-manifold mesh"
    );
    let mass = mass_properties(topo, body).unwrap().mass;
    assert!(
        (mass - volume).abs() <= 1e-9 * volume,
        "{what}: volume {mass} vs {volume}"
    );
    for &(p, inside) in probes {
        let got = classify_point(topo, body, p, &ClassifyOptions::default()).unwrap();
        let want = if inside {
            PointClassification::Inside
        } else {
            PointClassification::Outside
        };
        assert_eq!(got, want, "{what}: probe {p:?}");
    }
}

/// A ball of radius 50 hollowed by one of radius 47.
#[test]
fn hollow_ball() {
    for scale in [0.01, 1.0, 100.0] {
        for at in [Vec3::new(0.0, 0.0, 0.0), Vec3::new(700.0, -300.0, 45.0)] {
            let at = at * scale;
            let what = format!("hollow ball scale {scale} at {at:?}");
            let p = |x: f64, y: f64, z: f64| {
                Point3::new(
                    x.mul_add(scale, at.x()),
                    y.mul_add(scale, at.y()),
                    z.mul_add(scale, at.z()),
                )
            };
            for tool_first in [false, true] {
                let mut topo = Topology::new();
                let (outer, inner) = if tool_first {
                    let inner = make_sphere(&mut topo, 47.0, 16).unwrap();
                    (make_sphere(&mut topo, 50.0, 16).unwrap(), inner)
                } else {
                    let outer = make_sphere(&mut topo, 50.0, 16).unwrap();
                    (outer, make_sphere(&mut topo, 47.0, 16).unwrap())
                };
                place(&mut topo, outer, scale, at);
                place(&mut topo, inner, scale, at);
                let shell = boolean(&mut topo, BooleanOp::Cut, outer, inner)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                check(
                    &what,
                    &topo,
                    shell,
                    (0, 4),
                    1,
                    (4.0 / 3.0) * PI * (50f64.powi(3) - 47f64.powi(3)) * scale.powi(3),
                    &[
                        (p(48.5, 0.0, 0.0), true),
                        (p(0.0, 0.0, -48.5), true),
                        (p(0.0, 30.0, 38.0), true),
                        (p(0.0, 0.0, 0.0), false),
                        (p(0.0, 0.0, 45.0), false),
                        (p(0.0, 0.0, 51.0), false),
                    ],
                );
            }
        }
    }
}

/// The bowl: the hollow ball with the part above `z = 10` cut away by a
/// box, whose bottom plane crosses the cavity.
#[test]
fn bowl() {
    for scale in [0.01, 1.0, 100.0] {
        for at in [Vec3::new(0.0, 0.0, 0.0), Vec3::new(700.0, -300.0, 45.0)] {
            let at = at * scale;
            let what = format!("bowl scale {scale} at {at:?}");
            let p = |x: f64, y: f64, z: f64| {
                Point3::new(
                    x.mul_add(scale, at.x()),
                    y.mul_add(scale, at.y()),
                    z.mul_add(scale, at.z()),
                )
            };
            let mut topo = Topology::new();
            let outer = make_sphere(&mut topo, 50.0, 16).unwrap();
            let inner = make_sphere(&mut topo, 47.0, 16).unwrap();
            place(&mut topo, outer, scale, at);
            place(&mut topo, inner, scale, at);
            let shell = boolean(&mut topo, BooleanOp::Cut, outer, inner)
                .unwrap_or_else(|e| panic!("{what}: shell: {e}"));
            let lid = make_box(&mut topo, 120.0, 120.0, 70.0).unwrap();
            place(&mut topo, lid, scale, at);
            transform_solid(
                &mut topo,
                lid,
                &Mat4::translation(-60.0 * scale, -60.0 * scale, 10.0 * scale),
            )
            .unwrap();
            let bowl = boolean(&mut topo, BooleanOp::Cut, shell, lid)
                .unwrap_or_else(|e| panic!("{what}: bowl: {e}"));
            check(
                &what,
                &topo,
                bowl,
                (1, 4),
                0,
                (ball_below(50.0, 10.0) - ball_below(47.0, 10.0)) * scale.powi(3),
                &[
                    (p(48.5, 0.0, 0.0), true),
                    (p(0.0, 0.0, -48.5), true),
                    (p(0.0, 30.0, 38.0), false),
                    (p(0.0, 0.0, 0.0), false),
                    (p(0.0, 48.0, 9.0), true),
                    (p(0.0, 48.0, 11.0), false),
                ],
            );
            // The ball's complement: the box less the solid hollow ball's
            // cavity reads its void through the reversed sphere faces.
            let block = make_box(&mut topo, 120.0, 120.0, 120.0).unwrap();
            place(&mut topo, block, scale, at);
            transform_solid(
                &mut topo,
                block,
                &Mat4::translation(-60.0 * scale, -60.0 * scale, -60.0 * scale),
            )
            .unwrap();
            let ball = make_sphere(&mut topo, 47.0, 16).unwrap();
            place(&mut topo, ball, scale, at);
            let hollow = boolean(&mut topo, BooleanOp::Cut, block, ball)
                .unwrap_or_else(|e| panic!("{what}: hollow block: {e}"));
            let slab = make_box(&mut topo, 130.0, 130.0, 70.0).unwrap();
            place(&mut topo, slab, scale, at);
            transform_solid(
                &mut topo,
                slab,
                &Mat4::translation(-65.0 * scale, -65.0 * scale, 10.0 * scale),
            )
            .unwrap();
            let cup = boolean(&mut topo, BooleanOp::Cut, hollow, slab)
                .unwrap_or_else(|e| panic!("{what}: cup: {e}"));
            check(
                &format!("{what}: cup"),
                &topo,
                cup,
                (6, 2),
                0,
                (120.0 * 120.0 * 70.0 - ball_below(47.0, 10.0)) * scale.powi(3),
                &[
                    (p(55.0, 0.0, 0.0), true),
                    (p(0.0, 0.0, 0.0), false),
                    (p(0.0, 0.0, -46.0), false),
                    (p(0.0, 0.0, -48.0), true),
                    (p(0.0, 0.0, 11.0), false),
                ],
            );
        }
    }
}

/// An off-centre cavity: the inner sphere's hemispheres are no longer
/// concentric with the outer's, so its shell is closed by its own seam
/// alone.
#[test]
fn off_centre_cavity() {
    for (dx, dz) in [(5.0, 0.0), (0.0, -9.0), (3.0, 4.0)] {
        let what = format!("cavity moved ({dx}, 0, {dz})");
        let mut topo = Topology::new();
        let outer = make_sphere(&mut topo, 50.0, 16).unwrap();
        let inner = make_sphere(&mut topo, 40.0, 16).unwrap();
        transform_solid(&mut topo, inner, &Mat4::translation(dx, 0.0, dz)).unwrap();
        let shell = boolean(&mut topo, BooleanOp::Cut, outer, inner)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        check(
            &what,
            &topo,
            shell,
            (0, 4),
            1,
            (4.0 / 3.0) * PI * (50f64.powi(3) - 40f64.powi(3)),
            &[
                (Point3::new(dx, 0.0, dz), false),
                // Midway between the cavity and the outer sphere along +x.
                (
                    Point3::new(0.5 * (dx + 40.0 + dz.mul_add(-dz, 2500.0).sqrt()), 0.0, dz),
                    true,
                ),
                (Point3::new(-49.0, 0.0, 0.0), true),
                (Point3::new(0.0, 0.0, 51.0), false),
            ],
        );
    }
}

/// A solid with two shells holding sphere faces, read shell by shell: the
/// box–sphere octant (three planes and a sphere patch, built by the
/// boolean's shortcut) with a ball cut out of it, then a pocket whose bottom
/// plane crosses the cavity, then balls in the cavity's air and across its
/// wall. The classifier and phase FF read each shell's winding from its own
/// planar loops (the cavity of two hemispheres has none), never one verdict
/// for the whole solid.
#[test]
fn cavity_in_octant() {
    for scale in [0.01, 1.0, 100.0] {
        for at in [Vec3::new(0.0, 0.0, 0.0), Vec3::new(700.0, -300.0, 45.0)] {
            let at = at * scale;
            let what = format!("octant cavity scale {scale} at {at:?}");
            let p = |x: f64, y: f64, z: f64| {
                Point3::new(
                    x.mul_add(scale, at.x()),
                    y.mul_add(scale, at.y()),
                    z.mul_add(scale, at.z()),
                )
            };
            let mut topo = Topology::new();
            let block = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
            let ball = make_sphere(&mut topo, 8.0, 16).unwrap();
            place(&mut topo, block, scale, at);
            place(&mut topo, ball, scale, at);
            let octant = boolean(&mut topo, BooleanOp::Intersect, block, ball)
                .unwrap_or_else(|e| panic!("{what}: octant: {e}"));
            check(
                &format!("{what}: octant"),
                &topo,
                octant,
                (3, 1),
                0,
                PI * 512.0 / 6.0 * scale.powi(3),
                &[(p(3.0, 3.0, 3.0), true), (p(6.0, 6.0, 6.0), false)],
            );
            let small = make_sphere(&mut topo, 1.0, 16).unwrap();
            place(&mut topo, small, scale, at);
            transform_solid(
                &mut topo,
                small,
                &Mat4::translation(3.0 * scale, 3.0 * scale, 3.0 * scale),
            )
            .unwrap();
            let hollow = boolean(&mut topo, BooleanOp::Cut, octant, small)
                .unwrap_or_else(|e| panic!("{what}: hollow: {e}"));
            check(
                &format!("{what}: hollow"),
                &topo,
                hollow,
                (3, 3),
                1,
                (PI * 512.0 / 6.0 - 4.0 / 3.0 * PI) * scale.powi(3),
                &[
                    (p(3.0, 3.0, 3.0), false),
                    (p(3.0, 3.0, 3.8), false),
                    (p(3.0, 3.0, 4.2), true),
                    (p(1.0, 1.0, 1.0), true),
                    (p(5.0, 1.0, 1.0), true),
                    (p(6.0, 6.0, 6.0), false),
                ],
            );
            // A box inside the material whose bottom plane `z = 3.4` crosses
            // the cavity: phase FF must section that plane against the
            // cavity's upper hemisphere, which is reversed in a solid whose
            // outer shell winds right.
            let pocket = make_box(&mut topo, 2.4, 2.4, 1.2).unwrap();
            place(&mut topo, pocket, scale, at);
            transform_solid(
                &mut topo,
                pocket,
                &Mat4::translation(1.8 * scale, 1.8 * scale, 3.4 * scale),
            )
            .unwrap();
            let grown = boolean(&mut topo, BooleanOp::Cut, hollow, pocket)
                .unwrap_or_else(|e| panic!("{what}: grown: {e}"));
            check(
                &format!("{what}: grown"),
                &topo,
                grown,
                (9, 3),
                1,
                (PI * 512.0 / 6.0 - 2.4 * 2.4 * 1.2 - ball_below(1.0, 0.4)) * scale.powi(3),
                &[
                    (p(3.0, 3.0, 3.0), false),
                    (p(3.0, 3.0, 2.2), false),
                    (p(3.0, 3.0, 4.5), false),
                    (p(2.0, 2.0, 3.6), false),
                    (p(2.0, 2.0, 3.2), true),
                    (p(3.0, 3.0, 4.8), true),
                    (p(3.0, 3.0, 1.8), true),
                    (p(1.0, 1.0, 1.0), true),
                    (p(6.0, 6.0, 6.0), false),
                ],
            );
            // Balls against the grown cavity, whose winding the classifier
            // measures from its planar faces while the outer shell's reads
            // the other way: one in the cavity's air is cut away to nothing,
            // one across its spherical wall dents the wall.
            let air = make_sphere(&mut topo, 0.3, 16).unwrap();
            place(&mut topo, air, scale, at);
            transform_solid(
                &mut topo,
                air,
                &Mat4::translation(3.0 * scale, 3.0 * scale, 2.6 * scale),
            )
            .unwrap();
            let same = boolean(&mut topo, BooleanOp::Cut, grown, air)
                .unwrap_or_else(|e| panic!("{what}: air: {e}"));
            check(
                &format!("{what}: air"),
                &topo,
                same,
                (9, 3),
                1,
                (PI * 512.0 / 6.0 - 2.4 * 2.4 * 1.2 - ball_below(1.0, 0.4)) * scale.powi(3),
                &[(p(3.0, 3.0, 2.6), false), (p(3.0, 3.0, 1.8), true)],
            );
            let dent = make_sphere(&mut topo, 0.3, 16).unwrap();
            place(&mut topo, dent, scale, at);
            transform_solid(
                &mut topo,
                dent,
                &Mat4::translation(3.0 * scale, 3.0 * scale, 2.0 * scale),
            )
            .unwrap();
            let dented = boolean(&mut topo, BooleanOp::Cut, grown, dent)
                .unwrap_or_else(|e| panic!("{what}: dent: {e}"));
            // The two balls' common lens, from the cap volumes either side
            // of their radical plane.
            let (big, little, d) = (1.0f64, 0.3f64, 1.0f64);
            let lens = PI
                * (big + little - d).powi(2)
                * (d * d + 2.0 * d * little - 3.0 * little * little
                    + 2.0 * d * big
                    + 6.0 * little * big
                    - 3.0 * big * big)
                / (12.0 * d);
            check(
                &format!("{what}: dent"),
                &topo,
                dented,
                (9, 5),
                1,
                (PI * 512.0 / 6.0
                    - 2.4 * 2.4 * 1.2
                    - ball_below(1.0, 0.4)
                    - (4.0 / 3.0 * PI * little.powi(3) - lens))
                    * scale.powi(3),
                &[
                    (p(3.0, 3.0, 1.9), false),
                    (p(3.0, 3.0, 1.75), false),
                    (p(3.0, 3.0, 1.6), true),
                    (p(3.0, 3.0, 2.6), false),
                ],
            );
        }
    }
}

/// A lens (two balls' intersection) holds no planar face, and its two caps
/// lie on different spheres: its shell's winding cannot be measured and is
/// read on the left, every producer's. The boolean classifier reads its
/// interior as material (the polygon fallback flattened its caps into the
/// rim's disc and read points off it as air), and a box over its top half
/// cuts it across both caps, the box's floor classified inside the lens.
#[test]
fn lens_interior() {
    for scale in [0.01, 1.0, 100.0] {
        for at in [Vec3::new(0.0, 0.0, 0.0), Vec3::new(700.0, -300.0, 45.0)] {
            let at = at * scale;
            let what = format!("lens scale {scale} at {at:?}");
            let p = |x: f64, y: f64, z: f64| {
                Point3::new(
                    x.mul_add(scale, at.x()),
                    y.mul_add(scale, at.y()),
                    z.mul_add(scale, at.z()),
                )
            };
            let mut topo = Topology::new();
            let a = make_sphere(&mut topo, 10.0, 16).unwrap();
            let b = make_sphere(&mut topo, 10.0, 16).unwrap();
            transform_solid(&mut topo, b, &Mat4::translation(10.0, 0.0, 0.0)).unwrap();
            place(&mut topo, a, scale, at);
            place(&mut topo, b, scale, at);
            let lens = boolean(&mut topo, BooleanOp::Intersect, a, b)
                .unwrap_or_else(|e| panic!("{what}: lens: {e}"));
            // Two balls of radius R a distance d apart share
            // π (4R + d)(2R − d)² / 12.
            let lens_volume = PI * 50.0 * 100.0 / 12.0;
            let spheres = solid_faces(&topo, lens).unwrap().len();
            let probes = [
                (p(5.0, 0.0, 0.0), true),
                (p(1.0, 0.0, 0.0), true),
                (p(9.0, 0.0, 0.0), true),
                (p(5.0, 0.0, 8.0), true),
                (p(5.0, 3.0, -7.0), true),
                (p(-1.0, 0.0, 0.0), false),
                (p(11.0, 0.0, 0.0), false),
                (p(5.0, 0.0, 9.0), false),
            ];
            check(
                &format!("{what}: lens"),
                &topo,
                lens,
                (0, spheres),
                0,
                lens_volume * scale.powi(3),
                &probes,
            );
            let tolerance = remus_math::tolerance::Tolerance::default();
            for (point, inside) in probes {
                let class = remus_algo::classifier::classify_point_with_tolerance(
                    &topo, lens, point, tolerance,
                )
                .unwrap();
                let want = if inside {
                    remus_algo::FaceClass::Inside
                } else {
                    remus_algo::FaceClass::Outside
                };
                assert_eq!(class, want, "{what}: GFA probe {point:?}");
            }
            let lid = make_box(&mut topo, 30.0, 30.0, 15.0).unwrap();
            transform_solid(&mut topo, lid, &Mat4::translation(-10.0, -15.0, 0.0)).unwrap();
            place(&mut topo, lid, scale, at);
            let half = boolean(&mut topo, BooleanOp::Cut, lens, lid)
                .unwrap_or_else(|e| panic!("{what}: half: {e}"));
            let caps = solid_faces(&topo, half).unwrap().len() - 1;
            check(
                &format!("{what}: half"),
                &topo,
                half,
                (1, caps),
                0,
                lens_volume / 2.0 * scale.powi(3),
                &[
                    (p(5.0, 0.0, -1.0), true),
                    (p(1.0, 0.0, -0.5), true),
                    (p(5.0, 3.0, -7.0), true),
                    (p(5.0, 0.0, 1.0), false),
                    (p(5.0, 0.0, 8.0), false),
                    (p(-1.0, 0.0, -1.0), false),
                ],
            );
        }
    }
}
