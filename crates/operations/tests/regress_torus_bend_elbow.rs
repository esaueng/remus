//! Regression: the AI CAD demo's torus-bend pipe elbow (`pipe-elbow-1`),
//! built with exact booleans.
//!
//! A quarter torus with straight legs on its two end discs. A meridian
//! plane of a torus cuts it in two circles, which phase FF fitted as
//! splines (exact only for planes across the axis of a complete torus),
//! and the spline weaving round the leg's exact rim crossed it 64 times. A
//! meridian plane's circles are now exact, and a leg standing on the
//! bend's end disc, which touches the bend's tube only along that disc's
//! rim, is no longer marched (its tangent section did not converge).
//!
//! Each result is held to an independent volume (Pappus' theorem and the
//! legs' cylinders), validation, a closed manifold mesh, an analytic face
//! census and ray-cast material probes, at three scales, two placements
//! and both operand orders. The demo's own bore, whose legs reach 1 into
//! the bend and graze its tube, stays a typed refusal.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, PointClassification, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::compound_ops::fuse_solids;
use remus_operations::measure::mass_properties;
use remus_operations::primitives::{make_box, make_cylinder, make_torus};
use remus_operations::tessellate::{
    boundary_edge_count, non_manifold_edge_count, tessellate_solid,
};
use remus_operations::transform::{rotation_degrees, transform_solid};
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::explorer::solid_faces;
use remus_topology::solid::SolidId;

fn turn(topo: &mut Topology, solid: SolidId, axis: Vec3, degrees: f64) {
    let m = rotation_degrees(axis, degrees, Point3::new(0.0, 0.0, 0.0)).unwrap();
    transform_solid(topo, solid, &m).unwrap();
}

fn shift(topo: &mut Topology, solid: SolidId, by: Vec3) {
    transform_solid(topo, solid, &Mat4::translation(by.x(), by.y(), by.z())).unwrap();
}

/// Scale about the origin, then move by `offset` (in scaled units).
fn place(topo: &mut Topology, solid: SolidId, scale: f64, offset: Vec3) {
    transform_solid(topo, solid, &Mat4::scale(scale, scale, scale)).unwrap();
    shift(topo, solid, offset);
}

/// Census (planes, cylinders, spheres, tori), validation, a closed
/// manifold mesh, the volume and the probes.
fn check(
    what: &str,
    topo: &Topology,
    body: SolidId,
    census: [usize; 4],
    volume: f64,
    probes: &[(Point3, bool)],
) {
    let mut seen = [0; 4];
    for f in solid_faces(topo, body).unwrap() {
        match topo.face(f).unwrap().surface().type_tag() {
            "plane" => seen[0] += 1,
            "cylinder" => seen[1] += 1,
            "sphere" => seen[2] += 1,
            "torus" => seen[3] += 1,
            other => panic!("{what}: unexpected {other} face"),
        }
    }
    assert_eq!(seen, census, "{what}: face census");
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

/// The bend of [`torus_elbow`]: the quarter (`x ≥ 0`, `y ≥ 0`) of a torus
/// of major radius 40 about `z`.
fn quarter_torus(topo: &mut Topology, r: f64) -> SolidId {
    let torus = make_torus(topo, 40.0, r, 16).unwrap();
    let quarter = make_box(topo, 60.0, 60.0, 40.0).unwrap();
    shift(topo, quarter, Vec3::new(0.0, 0.0, -20.0));
    boolean(topo, BooleanOp::Intersect, torus, quarter).unwrap()
}

/// A quarter-torus bend (major radius 40, tube `r`) with straight legs of
/// radius `r` and length `leg` standing on its end discs and reaching
/// `into` past them into the bend, fused in one call as the demo does, the
/// bend first or last.
fn torus_elbow(topo: &mut Topology, r: f64, leg: f64, into: f64, bend_last: bool) -> SolidId {
    let bend = quarter_torus(topo, r);
    let first = make_cylinder(topo, r, leg).unwrap();
    turn(topo, first, Vec3::new(1.0, 0.0, 0.0), -90.0);
    shift(topo, first, Vec3::new(40.0, into - leg, 0.0));
    let second = make_cylinder(topo, r, leg).unwrap();
    turn(topo, second, Vec3::new(0.0, 1.0, 0.0), 90.0);
    shift(topo, second, Vec3::new(into - leg, 40.0, 0.0));
    let order = if bend_last {
        [second, first, bend]
    } else {
        [bend, first, second]
    };
    fuse_solids(topo, &order).unwrap()
}

#[test]
fn torus_bend_takes_its_legs_and_is_bored() {
    let (outer_r, bore_r) = (12.5, 10.5);
    let quarter = |r: f64| PI * PI * 40.0 * r * r / 2.0;
    let outer_volume = quarter(outer_r) + 2.0 * PI * outer_r * outer_r * 20.0;
    // The bore's legs reach 1 past the pipe's ends, so 20 of each is inside.
    let bore_inside = quarter(bore_r) + 2.0 * PI * bore_r * bore_r * 20.0;
    for scale in [0.1, 1.0, 10.0] {
        for (offset, bend_last) in [
            (Vec3::new(0.0, 0.0, 0.0), false),
            (Vec3::new(130.0, -70.0, 500.0), false),
            (Vec3::new(0.0, 0.0, 0.0), true),
        ] {
            let what = format!("torus elbow scale {scale} at {offset:?} bend last {bend_last}");
            let mut topo = Topology::new();
            let outer = torus_elbow(&mut topo, outer_r, 20.0, 0.0, bend_last);
            let bore = torus_elbow(&mut topo, bore_r, 21.0, 0.0, bend_last);
            let offset = offset * scale;
            place(&mut topo, outer, scale, offset);
            place(&mut topo, bore, scale, offset);
            let at = |x: f64, y: f64, z: f64| {
                Point3::new(
                    x.mul_add(scale, offset.x()),
                    y.mul_add(scale, offset.y()),
                    z.mul_add(scale, offset.z()),
                )
            };
            let s = std::f64::consts::FRAC_1_SQRT_2;
            let probes = [
                (at(40.0 * s, 40.0 * s, 11.5), true), // the bend's wall
                (at(40.0 * s, 40.0 * s, 0.0), false), // its bore
                (at(51.5 * s, 51.5 * s, 0.0), true),  // its outer wall
                (at(40.0, -10.0, -11.5), true),       // the first leg's wall
                (at(40.0, -10.0, 0.0), false),        // its bore
                (at(-10.0, 40.0, 11.5), true),        // the second leg's wall
                (at(-10.0, 40.0, 0.0), false),        // its bore
                (at(40.0, 0.5, 11.5), true),          // the bend beside the first leg
                (at(40.0, -0.5, 11.5), true),         // the leg beside the bend
                (at(15.0, 15.0, 0.0), false),         // the elbow's inside corner
            ];
            check(
                &format!("{what}: pipe"),
                &topo,
                outer,
                [2, 2, 0, 1],
                outer_volume * scale.powi(3),
                // Before the bore every probe but the inside corner is
                // material.
                &probes
                    .iter()
                    .enumerate()
                    .map(|(k, &(p, _))| (p, k + 1 < probes.len()))
                    .collect::<Vec<_>>(),
            );
            let body = boolean(&mut topo, BooleanOp::Cut, outer, bore)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            check(
                &format!("{what}: bored"),
                &topo,
                body,
                [2, 4, 0, 2],
                (outer_volume - bore_inside) * scale.powi(3),
                &probes,
            );
        }
    }
}

/// The demo's bore legs reach 1 into the bend: such a leg touches the
/// bend's tube along the whole end circle and crosses it at a vanishing
/// angle beyond (on the curve `x = 40 − y² / 160` of the leg), which the
/// section marcher cannot follow. The fuse stays a typed refusal that
/// leaves both operands as they were.
#[test]
fn bore_leg_reaching_into_the_bend_is_refused_atomically() {
    let mut topo = Topology::new();
    let bend = quarter_torus(&mut topo, 10.5);
    let leg = make_cylinder(&mut topo, 10.5, 22.0).unwrap();
    turn(&mut topo, leg, Vec3::new(1.0, 0.0, 0.0), -90.0);
    shift(&mut topo, leg, Vec3::new(40.0, -21.0, 0.0));
    let before = (
        mass_properties(&topo, bend).unwrap().mass,
        mass_properties(&topo, leg).unwrap().mass,
    );
    let err = boolean(&mut topo, BooleanOp::Fuse, bend, leg).unwrap_err();
    assert!(
        err.to_string().contains("exact-only"),
        "a typed exact-only refusal: {err}"
    );
    check(
        "bend after refusal",
        &topo,
        bend,
        [2, 0, 0, 1],
        before.0,
        &[],
    );
    check("leg after refusal", &topo, leg, [2, 1, 0, 0], before.1, &[]);
}
