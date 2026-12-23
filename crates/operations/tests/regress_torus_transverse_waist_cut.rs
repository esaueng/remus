//! Regression: a ring torus cut by a box whose face, parallel to the torus
//! axis, passes just outside the inner equator.
//!
//! The section of the plane `x = c` with a torus of major radius `R` and
//! minor radius `r` is one closed loop. As `c` falls toward `R − r` the loop
//! pinches to a waist about `√(c − R + r)` tall, and in the torus's `(u, v)`
//! chart it runs out to two sharp tips facing each other across the `v`
//! seam. The face integrator read that loop through 128 even chords, which
//! cut the tips short, and read it on its smooth span limits as the outline
//! of one torus face but on its chords as the hole of the other (the window
//! image of the hole dropped the sampler's corner marks). The two torus faces
//! then did not add up to the torus: at `c = 4.001` on a `6 / 2` torus the
//! intersection's volume read `1.5e-3` high, the cut's `1.7e-2` and the
//! fuse's `2.1e-2`, with first moments off by up to `0.24`. A closed spline
//! loop of a torus face is now sampled by its spans, and the hole keeps its
//! corner marks.
//!
//! The extra samples fit the face's 4096-point trim budget or the face
//! reads at a coarser level: every refined loop with half as many samples,
//! down to the default reading. A face with two waists fits that budget
//! only at 512 samples a waist, so its readings of the waists differ from
//! the discs' (read at 1024) by that level's error; the face-level
//! closures below hold it to that. Turned sections cross the torus's seams
//! elsewhere; at two azimuths the boolean splits the section at its waist,
//! kept as an ignored repro.
//!
//! Such a face is now read on its own boundary, which leaves the bodies
//! within `1e-7` of the closed forms; the sampled reading is its region check.
//!
//! Every reading is held to an independent closed form: the tube beyond the
//! plane `x = c` is sliced across the axis, each slice an annulus between
//! the radii `R ± √(r² − z²)` cut by the line `x = c`, whose area and first
//! moment have closed forms; the slices are summed by Simpson's rule on the
//! substitution `z = r sin t`. Two tilted placements are checked against
//! the same oracle, together with their union and
//! difference identities.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::unreadable_literal
)]

use std::f64::consts::PI;

use remus_check::properties::PropertiesOptions;
use remus_check::properties::face_integrator::integrate_face_about;
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::mass_properties;
use remus_operations::primitives::{make_box, make_torus};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::face::{Face, FaceId, FaceSurface};

const MAJOR: f64 = 6.0;
const MINOR: f64 = 2.0;

/// Before the fix the volume readings were off by `1.5e-3` to `2.1e-2`, and
/// by up to `5e-4` while the faces were read on their samples.
const VOLUME_TOLERANCE: f64 = 1e-7;

/// The first moments must agree within this (before the fix: up to `0.24`).
const MOMENT_TOLERANCE: f64 = 1e-6;

/// Area and `x` first moment of the part of the disc of radius `rho` about
/// the origin with `x > c`.
fn disc_beyond(rho: f64, c: f64) -> (f64, f64) {
    if c >= rho {
        (0.0, 0.0)
    } else if c <= -rho {
        (PI * rho * rho, 0.0)
    } else {
        let h = rho.mul_add(rho, -c * c).sqrt();
        (rho * rho * (c / rho).acos() - c * h, 2.0 / 3.0 * h * h * h)
    }
}

/// Volume and `x` first moment of the torus (axis `z`, centre the origin)
/// beyond the plane `x = c`.
fn torus_beyond(c: f64) -> (f64, f64) {
    let slice = |z: f64| {
        let h = MINOR.mul_add(MINOR, -z * z).max(0.0).sqrt();
        let (a_out, m_out) = disc_beyond(MAJOR + h, c);
        let (a_in, m_in) = disc_beyond(MAJOR - h, c);
        (a_out - a_in, m_out - m_in)
    };
    let n = 20_000_u32;
    let step = PI / f64::from(n);
    let (mut volume, mut moment) = (0.0, 0.0);
    for i in 0..=n {
        let t = f64::from(i).mul_add(step, -PI / 2.0);
        let weight = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        let (area, first) = slice(MINOR * t.sin());
        let jacobian = MINOR * t.cos();
        volume += weight * area * jacobian;
        moment += weight * first * jacobian;
    }
    (volume * step / 3.0, moment * step / 3.0)
}

/// The affine frame with origin `o` and axes `x`, `y`, `z`.
fn frame(o: [f64; 3], x: [f64; 3], y: [f64; 3], z: [f64; 3]) -> Mat4 {
    Mat4([
        [x[0], y[0], z[0], o[0]],
        [x[1], y[1], z[1], o[1]],
        [x[2], y[2], z[2], o[2]],
        [0.0, 0.0, 0.0, 1.0],
    ])
}

/// A torus placement and a box whose face is the plane `x_t = c` of the
/// torus frame, the box covering the tube beyond it.
struct Case {
    name: &'static str,
    torus: Mat4,
    box_frame: Mat4,
    size: [f64; 3],
    /// The box's axis normal to its face through its corner, the plane the
    /// torus is cut by; it lies in the torus's equatorial plane.
    along: usize,
}

/// Mass and first moment (mass times centroid).
fn reading(topo: &Topology, solid: remus_topology::solid::SolidId) -> (f64, Vec3) {
    let props = mass_properties(topo, solid).expect("mass properties");
    let c = props.center;
    (props.mass, Vec3::new(c.x(), c.y(), c.z()) * props.mass)
}

fn run(case: &Case, op: Option<(BooleanOp, bool)>) -> (f64, Vec3) {
    let mut topo = Topology::new();
    let torus = make_torus(&mut topo, MAJOR, MINOR, 32).unwrap();
    transform_solid(&mut topo, torus, &case.torus).unwrap();
    let block = make_box(&mut topo, case.size[0], case.size[1], case.size[2]).unwrap();
    transform_solid(&mut topo, block, &case.box_frame).unwrap();
    let solid = match op {
        None => torus,
        Some((op, false)) => boolean(&mut topo, op, torus, block)
            .unwrap_or_else(|e| panic!("{} {op:?}: {e}", case.name)),
        Some((op, true)) => boolean(&mut topo, op, block, torus)
            .unwrap_or_else(|e| panic!("{} {op:?} reversed: {e}", case.name)),
    };
    reading(&topo, solid)
}

fn check(case: &Case) {
    let origin = case.torus.mul_point(Point3::new(0.0, 0.0, 0.0));
    let corner = case.box_frame.mul_point(Point3::new(0.0, 0.0, 0.0));
    // The box's face through its corner, square to the torus's equatorial
    // plane: its normal is the box's axis `along`, and the tube beyond it is
    // the same at every azimuth about the torus's axis.
    let normal = case.box_frame.mul_point(Point3::new(
        f64::from(u8::from(case.along == 0)),
        f64::from(u8::from(case.along == 1)),
        f64::from(u8::from(case.along == 2)),
    )) - corner;
    let c = (corner - origin).dot(normal);

    // The torus beyond the plane, placed.
    let (beyond, beyond_x) = torus_beyond(c);
    let beyond_moment = normal * beyond_x + Vec3::new(origin.x(), origin.y(), origin.z()) * beyond;
    let whole = 2.0 * PI * PI * MAJOR * MINOR * MINOR;
    let whole_moment = Vec3::new(origin.x(), origin.y(), origin.z()) * whole;
    let box_volume = case.size[0] * case.size[1] * case.size[2];
    let centre = case.box_frame.mul_point(Point3::new(
        case.size[0] / 2.0,
        case.size[1] / 2.0,
        case.size[2] / 2.0,
    ));
    let box_moment = Vec3::new(centre.x(), centre.y(), centre.z()) * box_volume;
    assert!(
        (case.size[case.along] + c - (MAJOR + MINOR)) > 0.0,
        "the box covers the tube"
    );

    let torus = run(case, None);
    let common = run(case, Some((BooleanOp::Intersect, false)));
    let torus_less_box = run(case, Some((BooleanOp::Cut, false)));
    let box_less_torus = run(case, Some((BooleanOp::Cut, true)));
    let union = run(case, Some((BooleanOp::Fuse, false)));

    let expect = [
        ("torus", torus, whole, whole_moment),
        ("intersection", common, beyond, beyond_moment),
        (
            "torus less box",
            torus_less_box,
            whole - beyond,
            whole_moment - beyond_moment,
        ),
        (
            "box less torus",
            box_less_torus,
            box_volume - beyond,
            box_moment - beyond_moment,
        ),
        (
            "union",
            union,
            whole + box_volume - beyond,
            whole_moment + box_moment - beyond_moment,
        ),
    ];
    for (what, (volume, moment), want, want_moment) in expect {
        let err = volume - want;
        let moment_err = (moment - want_moment).length();
        assert!(
            err.abs() <= VOLUME_TOLERANCE,
            "{} at c = {c}: {what} volume {volume} against {want} ({err:.3e})",
            case.name,
        );
        assert!(
            moment_err <= MOMENT_TOLERANCE,
            "{} at c = {c}: {what} first moment off by {moment_err:.3e}",
            case.name,
        );
    }

    // Volume and first moment identities independent of the slicing oracle.
    let sums = [
        (
            "union + intersection",
            union.0 + common.0 - torus.0 - box_volume,
        ),
        (
            "torus less box + intersection",
            torus_less_box.0 + common.0 - torus.0,
        ),
        (
            "box less torus + intersection",
            box_less_torus.0 + common.0 - box_volume,
        ),
    ];
    for (what, sum) in sums {
        assert!(
            sum.abs() <= VOLUME_TOLERANCE,
            "{} at c = {c}: {what} misses by {sum:.3e}",
            case.name,
        );
    }
}

fn identity_case(name: &'static str, c: f64) -> Case {
    Case {
        name,
        torus: Mat4::identity(),
        box_frame: Mat4::translation(c, -10.0, -10.0),
        size: [10.0 - c, 20.0, 20.0],
        along: 0,
    }
}

/// The identity case's box turned by `turn` about the torus's axis, so the
/// section crosses the torus's own seams elsewhere.
fn turned_case(name: &'static str, c: f64, turn: f64) -> Case {
    Case {
        name,
        torus: Mat4::identity(),
        box_frame: Mat4::rotation_z(turn) * Mat4::translation(c, -10.0, -10.0),
        size: [10.0 - c, 20.0, 20.0],
        along: 0,
    }
}

#[test]
fn plane_just_outside_inner_equator() {
    check(&identity_case("identity 4.001", 4.001));
}

#[test]
fn planes_near_the_inner_equator() {
    check(&identity_case("identity 4.01", 4.01));
    check(&identity_case("identity 4.1", 4.1));
}

#[test]
fn first_tilted_placement() {
    check(&Case {
        name: "first tilted placement",
        torus: frame(
            [1.4847576565457912, -2.3749157458020553, -2.641256191384848],
            [
                -0.20212961732402124,
                0.3796404356882756,
                -0.9027827852760937,
            ],
            [
                -0.6076845525502658,
                -0.7715130239314676,
                -0.18838030283420445,
            ],
            [-0.7680254568646983, 0.5105299143973245, 0.38664726057898335],
        ),
        box_frame: frame(
            [-9.117550731326496, 7.578587384216308, -0.5136205813313799],
            [
                0.9793587788958878,
                0.07835389607974651,
                -0.18632511684869424,
            ],
            [
                1.3877787807814457e-17,
                -0.9218100707627038,
                -0.3876418365456177,
            ],
            [
                -0.20212961732402124,
                0.3796404356882756,
                -0.9027827852760937,
            ],
        ),
        size: [20.0, 20.0, 5.999],
        along: 2,
    });
}

#[test]
fn second_tilted_placement() {
    check(&Case {
        name: "second tilted placement",
        torus: frame(
            [4.855300879564874, 1.1916513536837412, 2.5223335671350524],
            [
                -0.7519914672866861,
                0.6582276284964184,
                0.035287706244501865,
            ],
            [0.5864991973998026, 0.6436900119730203, 0.49161149288392375],
            [0.3008779230475451, 0.3903838592592603, -0.870099372400901],
        ),
        box_frame: frame(
            [-4.745145382068246, -4.2192446360490115, 12.246614371687578],
            [0.6591728401019089, 0.7509131597186748, 0.04025659490442901],
            [0.0, 0.05353331341601746, -0.9985660640912561],
            [
                -0.7519914672866861,
                0.6582276284964184,
                0.035287706244501865,
            ],
        ),
        size: [20.0, 20.0, 5.999],
        along: 2,
    });
}

/// The section at azimuths away from the torus's `x` axis, where it crosses
/// the torus's own seams at other places.
#[test]
fn turned_sections() {
    check(&turned_case("turned -2.5", 4.001, -2.5));
    check(&turned_case(
        "turned pi/2",
        4.001,
        std::f64::consts::FRAC_PI_2,
    ));
}

/// Ready repro, a boolean defect rather than a sampling one: at these
/// azimuths the cut and the intersection each bound their torus face by two
/// closed loops of 166 and 168 spans, the one 334-span section split at its
/// waist, and each solid reads about `8.7e-3` off its closed form (the two
/// readings still add up to the torus).
#[test]
#[ignore = "the section is split at its waist into two closed loops"]
fn turned_section_split_at_the_waist() {
    check(&turned_case("turned 2", 4.001, 2.0));
    check(&turned_case("turned 2.5", 4.001, 2.5));
}

/// The torus face of `solid`, which has one.
fn torus_face(topo: &Topology, solid: remus_topology::solid::SolidId) -> FaceId {
    let faces: Vec<_> = remus_topology::explorer::solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Torus(_)))
        .collect();
    assert_eq!(faces.len(), 1);
    faces[0]
}

/// A face's area, volume term and `x` volume moment about the origin.
fn face_reading(topo: &Topology, face: FaceId) -> [f64; 3] {
    let options = PropertiesOptions {
        gauss_order: 8,
        ..Default::default()
    };
    let r = integrate_face_about(topo, face, &options, Point3::new(0.0, 0.0, 0.0))
        .unwrap_or_else(|e| panic!("face reading: {e}"));
    [r.area, r.volume, r.volume_moment_x]
}

/// How far the torus face less the patches beyond `cuts` (plane offset,
/// azimuth), read as one face with a hole for each, and the patches read
/// as the discs the intersections leave, fall short of adding up to the
/// whole torus face: the readings of each shared section as a hole and as
/// an outline, set against each other.
///
/// The holed face is assembled from real sections: the outer wire of the
/// first cut's remainder, whose sixteen seam circles take 2048 of the
/// 4096-point budget, with every cut's section as a hole. Each cut's single
/// section closes the same way within the solids' tolerances. Even read
/// at one level a section does not close exactly: where it crosses the
/// chart's `v` seam as a hole, its two clipped images end their smooth
/// limits at the seam, and the outline's run on across it (`1.9e-4` of
/// volume and `9.8e-4` of `x` moment at azimuth 0.3).
fn closure_with_holes(cuts: &[(f64, f64)]) -> [f64; 3] {
    let mut topo = Topology::new();
    let torus = make_torus(&mut topo, MAJOR, MINOR, 32).unwrap();
    let whole = face_reading(&topo, torus_face(&topo, torus));
    let mut remainders = Vec::new();
    let mut discs = [0.0; 3];
    for &(c, turn) in cuts {
        let block = make_box(&mut topo, 10.0 - c, 20.0, 20.0).unwrap();
        let place = Mat4::rotation_z(turn) * Mat4::translation(c, -10.0, -10.0);
        transform_solid(&mut topo, block, &place).unwrap();
        let cut = boolean(&mut topo, BooleanOp::Cut, torus, block).unwrap();
        let common = boolean(&mut topo, BooleanOp::Intersect, torus, block).unwrap();
        let (remainder, disc) = (torus_face(&topo, cut), torus_face(&topo, common));
        assert_eq!(topo.face(remainder).unwrap().inner_wires().len(), 1);
        let (rest, patch) = (face_reading(&topo, remainder), face_reading(&topo, disc));
        for i in 0..3 {
            let tolerance = [VOLUME_TOLERANCE, VOLUME_TOLERANCE, MOMENT_TOLERANCE][i];
            assert!(
                (rest[i] + patch[i] - whole[i]).abs() <= tolerance,
                "section ({c}, {turn}) closes by {:.3e} in term {i}",
                rest[i] + patch[i] - whole[i],
            );
            discs[i] += patch[i];
        }
        remainders.push(remainder);
    }
    let first = topo.face(remainders[0]).unwrap().clone();
    let holes = remainders
        .iter()
        .map(|&f| topo.face(f).unwrap().inner_wires()[0])
        .collect();
    let holed = topo.add_face(Face::new(
        first.outer_wire(),
        holes,
        first.surface().clone(),
    ));
    let rest = face_reading(&topo, holed);
    std::array::from_fn(|i| rest[i] + discs[i] - whole[i])
}

/// Each section's waist is read with 1024 samples where its face can take
/// them. Read with 512, a waist moves its face's volume by about `1e-3`;
/// with the default 128 by `1.6e-2`. A face with two waists reads both at
/// 512: their extra points fit the allowance left after the default
/// outlines exactly, so the face takes them, but its holes cross the
/// chart's window and clipping them adds points, passing the budget. The
/// face was refused there; it now reads at the finest level that fits, and
/// its readings of the waists differ from the discs' by that level.
const WAIST_PAIR_TOLERANCE: f64 = 3e-3;

/// [`WAIST_PAIR_TOLERANCE`] for the `x` volume moment: a waist read with 512
/// samples moves it by about `6e-3`, with 128 by `0.1`.
const WAIST_PAIR_MOMENT_TOLERANCE: f64 = 1.5e-2;

fn assert_waist_closure(closure: [f64; 3]) {
    let tolerances = [
        WAIST_PAIR_TOLERANCE,
        WAIST_PAIR_TOLERANCE,
        WAIST_PAIR_MOMENT_TOLERANCE,
    ];
    for (i, (gap, tolerance)) in closure.iter().zip(tolerances).enumerate() {
        assert!(gap.abs() <= tolerance, "term {i} closes by {gap:.3e}");
    }
}

#[test]
fn two_waists_fill_the_point_budget() {
    assert_waist_closure(closure_with_holes(&[(4.001, 0.3), (4.001, -2.5)]));
}

/// Two waists and a small section near the outer equator (86 spans, read
/// with 256 samples): the extra points of 1024-sample waists pass the
/// allowance before any clipping, and the face reads every loop at 512 or
/// its own finest, whichever is fewer.
#[test]
fn waists_past_the_point_budget() {
    assert_waist_closure(closure_with_holes(&[
        (4.001, 0.3),
        (4.001, -2.5),
        (7.5, 2.04),
    ]));
}
