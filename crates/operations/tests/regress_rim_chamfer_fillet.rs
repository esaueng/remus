//! Successive bevels and rounds on adjoining edges of a pocket mouth
//! and the dual boss foot. The common upright has the opposite convexity.
#![cfg(not(target_arch = "wasm32"))]
#![allow(clippy::unwrap_used, clippy::expect_used)]

use remus_math::{mat::Mat4, vec::Point3};
use remus_operations::{
    blend_ops::{chamfer_angle_chain, fillet_cascade},
    boolean::{BooleanOp, boolean},
    measure::{face_content_digest, solid_surface_area, solid_volume},
    primitives::make_box,
    transform::transform_solid,
    validate::validate_solid,
};
use remus_topology::{
    Topology,
    edge::{EdgeCurve, EdgeId},
    explorer::{solid_edges, solid_faces},
    solid::SolidId,
};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, SQRT_2};

const WIDTH: f64 = 14.;
const LENGTH: f64 = 10.;

fn part(t: &mut Topology, boss: bool, pose: Mat4) -> SolidId {
    let plate = make_box(t, 32., 28., 11.).unwrap();
    let tool = make_box(t, WIDTH, LENGTH, if boss { 5. } else { 6. }).unwrap();
    transform_solid(
        t,
        tool,
        &Mat4::translation(7., 6., if boss { 11. } else { 6. }),
    )
    .unwrap();
    let solid = boolean(
        t,
        if boss {
            BooleanOp::Fuse
        } else {
            BooleanOp::Cut
        },
        plate,
        tool,
    )
    .unwrap();
    transform_solid(t, solid, &pose).unwrap();
    solid
}

fn at(t: &Topology, s: SolidId, p: Point3) -> EdgeId {
    solid_edges(t, s)
        .unwrap()
        .into_iter()
        .find(|&id| {
            let e = t.edge(id).unwrap();
            let a = t.vertex(e.start()).unwrap().point();
            let b = t.vertex(e.end()).unwrap().point();
            matches!(e.curve(), EdgeCurve::Line)
                && ((p - a).length() + (b - p).length() - (b - a).length()).abs() < 1e-9
        })
        .unwrap()
}

fn fingerprint(t: &Topology, s: SolidId) -> Vec<String> {
    solid_faces(t, s)
        .unwrap()
        .into_iter()
        .map(|face| face_content_digest(t, face).unwrap().to_hex())
        .collect()
}

/// Slice perpendicular to the depth z. Beyond the common upright the
/// widths of the two cuts multiply. For the round that width is
/// r - sqrt(2rz-z²), for the bevel it is d-z. For area, remove the cap
/// rectangle and opened end, then add the two extended carrier patches.
fn expected(boss: bool, round_first: bool, r: f64, d: f64) -> (f64, f64) {
    let triangle = d * d / 2.;
    let spandrel = (1. - FRAC_PI_4) * r * r;
    let (round_len, bevel_len, ends, extra_volume, extra_area) = if round_first {
        let chord = (d * (2. * r - d)).sqrt();
        let angle = ((r - d) / r).acos();
        let segment = (r * r * angle - (r - d) * chord) / 2.;
        let opened = r * d - segment;
        let volume = triangle * r + (r - d) * segment - chord.powi(3) / 3.;
        let cylinder = r * (chord - (r - d) * angle);
        (
            WIDTH,
            LENGTH,
            2. * spandrel + triangle,
            volume,
            (SQRT_2 - 1.) * opened + cylinder - r * d,
        )
    } else {
        let moment = (5. / 6. - FRAC_PI_4) * r.powi(3);
        let opened = d * r - r * r / 2.;
        let cylinder = r * (FRAC_PI_2 * (d - r) + r);
        (
            LENGTH,
            WIDTH,
            2. * triangle + spandrel,
            d * spandrel - moment,
            SQRT_2 * spandrel + cylinder - r * d - opened,
        )
    };
    let change = WIDTH * LENGTH * 5. + round_len * spandrel + bevel_len * triangle + extra_volume;
    let volume = 32. * 28. * 11. + if boss { change } else { -change };
    let area = 2. * (32. * 28. + 60. * 11. + (WIDTH + LENGTH) * 5.)
        + (FRAC_PI_2 - 2.) * r * round_len
        + (SQRT_2 - 2.) * d * bevel_len
        + ends
        + extra_area;
    (volume, area)
}

fn check(boss: bool, round_first: bool, pose: Mat4) {
    let (r, d) = if round_first {
        (2.25, 1.25)
    } else {
        (1.375, 2.)
    };
    let mut t = Topology::new();
    let mut s = part(&mut t, boss, pose);
    for (round, p) in [
        (round_first, Point3::new(14., 6., 11.)),
        (!round_first, Point3::new(21., 11., 11.)),
    ] {
        let id = at(&t, s, pose.mul_point(p));
        let before = fingerprint(&t, s);
        let out = if round {
            fillet_cascade(&mut t, s, &[id], r)
        } else {
            chamfer_angle_chain(&mut t, s, &[id], d, 5_f64.to_radians())
        }
        .unwrap();
        assert_eq!(before, fingerprint(&t, s));
        assert_eq!(out.succeeded, [id]);
        assert!(!out.is_partial);
        s = out.solid;
        assert!(validate_solid(&t, s).unwrap().is_valid());
    }
    let (v, a) = expected(boss, round_first, r, d);
    let actual = solid_volume(&t, s, 0.001).unwrap();
    let area = solid_surface_area(&t, s, 0.001).unwrap();
    assert!((actual - v).abs() < 1e-7, "volume {actual} vs {v}");
    assert!((area - a).abs() < 1e-7, "area {area} vs {a}");
    assert!(
        solid_edges(&t, s)
            .unwrap()
            .into_iter()
            .any(|e| matches!(t.edge(e).unwrap().curve(), EdgeCurve::Ellipse(_)))
    );
}

#[test]
fn bevel_ends_on_the_round() {
    for boss in [false, true] {
        check(boss, true, Mat4::identity());
    }
}

#[test]
fn round_ends_on_the_bevel() {
    for boss in [false, true] {
        check(boss, false, Mat4::identity());
    }
}

#[test]
fn rotated_boundaries() {
    let pose = Mat4::translation(8., -6., 5.) * Mat4::rotation_z(0.45) * Mat4::rotation_x(-0.3);
    for boss in [false, true] {
        for first in [false, true] {
            check(boss, first, pose);
        }
    }
}

#[test]
fn consuming_the_end_arc_is_refused_without_moving_the_input() {
    let mut t = Topology::new();
    let s = part(&mut t, false, Mat4::identity());
    let a = at(&t, s, Point3::new(14., 6., 11.));
    let s = fillet_cascade(&mut t, s, &[a], 1.5).unwrap().solid;
    let b = at(&t, s, Point3::new(21., 11., 11.));
    let before = fingerprint(&t, s);
    assert!(chamfer_angle_chain(&mut t, s, &[b], 2., 5_f64.to_radians()).is_err());
    assert_eq!(before, fingerprint(&t, s));
}

// One contact lies exactly at the end station. In this placement the
// world plane equation rounds its projection just past the endpoint.
#[test]
fn a_contact_at_the_endpoint_keeps_the_other_rail_on_the_bevel() {
    let pose = Mat4::translation(43., -3., 2.) * Mat4::rotation_z(FRAC_PI_2);
    check(false, false, pose);
}
