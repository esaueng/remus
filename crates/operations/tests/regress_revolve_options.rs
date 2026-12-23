//! A partial revolve in either layout of its corners on the axis: one per ring,
//! which it builds unless asked otherwise, and one for all rings
//! (`AxisCorners::Shared`). Both bound one solid.
//!
//! What each layout is made of is pinned in `regress_revolve_corner_layout.rs`
//! and `regress_revolve_axis_corner.rs`. Here are what the layouts have in
//! common, what fixes first made for the shared one do for the other, and the
//! one that stays with the shared layout, as it reorders a face's vertices.
//!
//! Oracles: Pappus for volume and area, also of the part of a body on one side
//! of a plane square to the axis. What a drill takes from a cone's wall is
//! integrated over the hole's section.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::{FRAC_PI_2, TAU};

use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::{mass_properties, solid_surface_area, solid_volume};
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::revolve::{AxisCorners, RevolveOptions, revolve, revolve_with_options};
use remus_operations::transform::transform_solid;
use remus_operations::validate::validate_solid;
use remus_topology::Topology;
use remus_topology::builder::make_polygon_wire;
use remus_topology::explorer::{solid_edges, solid_faces, solid_vertices};
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::solid::SolidId;

type Profile = &'static [(f64, f64)];

// Closed profiles `(r, z)`, counter-clockwise, about the `z` axis.
const CONE: Profile = &[(0.0, 0.0), (6.0, 0.0), (0.0, 8.0)];
const FUNNEL: Profile = &[(2.0, 0.0), (6.0, 0.0), (0.0, 8.0)];
/// A corner off the axis by less than half the tolerance.
const NEAR: Profile = &[(4e-8, 0.0), (6.0, 0.0), (0.0, 8.0)];
const STEPPED: Profile = &[
    (0.0, 0.0),
    (6.0, 0.0),
    (6.0, 3.0),
    (3.0, 3.0),
    (3.0, 8.0),
    (0.0, 8.0),
];
/// A cup: its outer wall starts on the axis.
const CUP: Profile = &[(0.0, 0.0), (6.0, 8.0), (2.0, 8.0)];
/// A drum with a cavity on its axis, a cylinder pointed at both ends. The upper
/// point's wall starts on the axis.
const DRUM: Profile = &[
    (0.0, 0.0),
    (6.0, 0.0),
    (6.0, 8.0),
    (0.0, 8.0),
    (0.0, 6.0),
    (2.0, 5.0),
    (2.0, 3.0),
    (0.0, 2.0),
];

fn profile_face(topo: &mut Topology, profile: Profile, turn: f64) -> FaceId {
    let place = Mat4::rotation_z(turn);
    let points: Vec<_> = profile
        .iter()
        .map(|&(r, z)| place.mul_point(Point3::new(r, 0.0, z)))
        .collect();
    let wire = make_polygon_wire(topo, &points, 1e-7).unwrap();
    let origin = Point3::new(0.0, 0.0, 0.0);
    let normal = place.mul_point(Point3::new(0.0, -1.0, 0.0)) - origin;
    topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane { normal, d: 0.0 },
    ))
}

/// The profile, turned about the axis by `turn`, revolved by `sweep`.
fn revolved(
    topo: &mut Topology,
    profile: Profile,
    turn: f64,
    sweep: f64,
    corners: AxisCorners,
) -> SolidId {
    let face = profile_face(topo, profile, turn);
    let options = RevolveOptions::new().with_axis_corners(corners);
    let (origin, up) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    revolve_with_options(topo, face, origin, up, sweep, options).unwrap()
}

/// Volume and boundary area of the swept profile.
fn pappus(profile: Profile, sweep: f64) -> (f64, f64) {
    let (mut area, mut moment, mut walls) = (0.0, 0.0, 0.0);
    for (i, &(r0, z0)) in profile.iter().enumerate() {
        let (r1, z1) = profile[(i + 1) % profile.len()];
        let cross = r0.mul_add(z1, -(r1 * z0));
        area += cross / 2.0;
        moment += (r0 + r1) * cross / 6.0;
        walls += f64::midpoint(r0, r1) * (r1 - r0).hypot(z1 - z0);
    }
    (sweep * moment, 2.0f64.mul_add(area, sweep * walls))
}

fn assert_close(label: &str, got: f64, want: f64, relative: f64) {
    assert!(
        (got - want).abs() <= relative * want,
        "{label}: {got}, not {want}"
    );
}

/// Validity, volume and mass of a body.
fn check(label: &str, topo: &Topology, solid: SolidId, volume: f64, relative: f64) {
    let report = validate_solid(topo, solid).unwrap();
    assert!(report.is_valid(), "{label}: {:?}", report.issues);
    let got = solid_volume(topo, solid, 0.05).unwrap();
    assert_close(&format!("{label}: volume"), got, volume, relative);
    let got = mass_properties(topo, solid).unwrap().mass;
    assert_close(&format!("{label}: mass"), got, volume, relative);
}

#[test]
fn both_layouts_measure_alike() {
    for (name, profile) in [
        ("cone", CONE),
        ("funnel", FUNNEL),
        ("near", NEAR),
        ("stepped", STEPPED),
        ("cup", CUP),
        ("drum", DRUM),
    ] {
        for sweep in [60.0_f64, 137.0, 180.0, 300.0, 350.0] {
            for corners in [AxisCorners::PerRing, AxisCorners::Shared] {
                // Their walls that start on the axis: see below.
                if corners == AxisCorners::PerRing && matches!(name, "cup" | "drum") {
                    continue;
                }
                let label = format!("{name}, {sweep} deg, {corners:?}");
                let sweep = sweep.to_radians();
                let mut topo = Topology::new();
                let solid = revolved(&mut topo, profile, 0.0, sweep, corners);
                let (volume, area) = pappus(profile, sweep);
                // A corner 4e-8 off the axis leaves as much open to choice.
                let relative = if name == "near" { 2e-8 } else { 1e-9 };
                check(&label, &topo, solid, volume, relative);
                let got = solid_surface_area(&topo, solid, 0.05).unwrap();
                assert_close(&format!("{label}: area"), got, area, relative);
            }
        }
    }
}

/// `revolve` and the default options are one contract, a full turn has no
/// corner to lay out, and only the shared layout has one vertex per corner.
#[test]
fn the_caller_asks_for_shared_corners() {
    let (origin, up) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let counts = |sweep: f64, options: Option<RevolveOptions>| {
        let mut topo = Topology::new();
        let face = profile_face(&mut topo, STEPPED, 0.0);
        let solid = match options {
            None => revolve(&mut topo, face, origin, up, sweep),
            Some(options) => revolve_with_options(&mut topo, face, origin, up, sweep, options),
        };
        let solid = solid.unwrap();
        [
            solid_faces(&topo, solid).unwrap().len(),
            solid_edges(&topo, solid).unwrap().len(),
            solid_vertices(&topo, solid).unwrap().len(),
        ]
    };
    let shared = RevolveOptions::new().with_axis_corners(AxisCorners::Shared);
    assert_eq!(counts(FRAC_PI_2, None), [8, 18, 12]);
    for options in [RevolveOptions::new(), RevolveOptions::default()] {
        assert_eq!(counts(FRAC_PI_2, Some(options)), [8, 18, 12]);
    }
    // The edge on the axis sweeps no face, and its two ends no arc.
    assert_eq!(counts(FRAC_PI_2, Some(shared)), [7, 15, 10]);
    assert_eq!(counts(TAU, Some(shared)), counts(TAU, None));

    for corners in [AxisCorners::PerRing, AxisCorners::Shared] {
        assert_eq!(AxisCorners::from_code(corners.code()), Some(corners));
    }
    assert_eq!(AxisCorners::from_code("Shared"), None);
}

/// A corner a hair off the axis stays put, yet the disc about it is still a
/// plane in every segment. It was a spline patch in all but the first, which
/// `mass_properties` read a tenth short.
#[test]
fn a_shared_corner_off_the_axis_keeps_its_bands_exact() {
    let mut topo = Topology::new();
    let solid = revolved(
        &mut topo,
        NEAR,
        0.0,
        300.0_f64.to_radians(),
        AxisCorners::Shared,
    );
    for face in solid_faces(&topo, solid).unwrap() {
        let surface = topo.face(face).unwrap().surface();
        let tag = surface.type_tag();
        assert!(surface.is_planar() || surface.is_analytic(), "{tag}");
    }
}

/// The volume a drill of radius 0.6, square to the axis at height 2.4 and
/// ending 2.5 from it, takes from the wall of the cone.
fn drilled() -> f64 {
    let mut removed = 0.0;
    for ring in remus_math::quadrature::gauss_legendre_points(16) {
        let from = 0.3 * (1.0 + ring.x);
        for step in 0..64 {
            let (sin, cos) = (f64::from(step) * TAU / 64.0).sin_cos();
            let wall = 6.0 * (1.0 - from.mul_add(sin, 2.4) / 8.0);
            let depth = wall.mul_add(wall, -(from * cos).powi(2)).sqrt() - 2.5;
            removed += ring.w * 0.3 * from * TAU / 64.0 * depth;
        }
    }
    removed
}

/// Holes in pointed walls with a corner per ring. The first two of each list
/// were refused, as the apex counted among the angles the wall covers; the
/// others were cut then, too.
#[test]
fn a_wall_with_a_corner_per_ring_is_drilled() {
    for (name, profile) in [("cone", CONE), ("funnel", FUNNEL)] {
        for (sweep, turn, at) in [
            (137.0_f64, 1.0, 1.6),
            (350.0, 0.0, 3.6),
            (300.0, 0.0, 0.5),
            (300.0, 1.0, 3.5),
            (350.0, 0.0, 0.4),
        ] {
            // `at` counts walls of at most a quarter turn.
            let label = format!("{name}, {sweep} deg from {turn}, at {at}");
            let at = (at * sweep / (sweep / 90.0).ceil()).to_radians();
            let sweep = sweep.to_radians();
            let mut topo = Topology::new();
            let solid = revolved(&mut topo, profile, turn, sweep, AxisCorners::PerRing);
            let drill = make_cylinder(&mut topo, 0.6, 6.0).unwrap();
            let place = Mat4::rotation_z(turn + at)
                * Mat4::translation(2.5, 0.0, 2.4)
                * Mat4::rotation_y(FRAC_PI_2);
            transform_solid(&mut topo, drill, &place).unwrap();
            let cut = boolean(&mut topo, BooleanOp::Cut, solid, drill)
                .unwrap_or_else(|error| panic!("{label}: {error}"));
            let want = pappus(profile, sweep).0 - drilled();
            check(&label, &topo, cut, want, 1e-7);
        }
    }
}

/// A wall that starts on the axis faces out with shared corners. With a corner
/// per ring it can be turned inside out, so that the body measures wrong and
/// the engine refuses to cut or fuse it. A lid takes the top off the drum,
/// through the cylinder of its cavity.
#[test]
fn a_body_whose_wall_starts_on_the_axis_is_cut_and_fused() {
    // Below the lid the drum is `z < 3.3`.
    const BELOW: Profile = &[
        (0.0, 0.0),
        (6.0, 0.0),
        (6.0, 3.3),
        (2.0, 3.3),
        (2.0, 3.0),
        (0.0, 2.0),
    ];
    for sweep in [60.0_f64, 137.0, 180.0, 350.0] {
        let below = pappus(BELOW, sweep.to_radians()).0;
        for (op, want) in [
            (BooleanOp::Cut, below),
            (BooleanOp::Fuse, below + 9000.0),
            (
                BooleanOp::Intersect,
                pappus(DRUM, sweep.to_radians()).0 - below,
            ),
        ] {
            let mut topo = Topology::new();
            let turned = sweep.to_radians();
            let drum = revolved(&mut topo, DRUM, 0.3, turned, AxisCorners::Shared);
            let lid = make_box(&mut topo, 30.0, 30.0, 10.0).unwrap();
            transform_solid(&mut topo, lid, &Mat4::translation(-15.0, -15.0, 3.3)).unwrap();
            let label = format!("drum, {sweep} deg, {op:?}");
            let result = boolean(&mut topo, op, drum, lid)
                .unwrap_or_else(|error| panic!("{label}: {error}"));
            check(&label, &topo, result, want, 1e-7);
        }
    }
}
