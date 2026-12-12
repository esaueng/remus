//! Sphere faces trimmed along meridians read their closed forms (#2303).
//!
//! A ball cut by a plane through its centre that holds its pole axis leaves
//! sphere faces bounded by meridians that meet at a pole. The pole projects to
//! an arbitrary `u`, so the sampled trim cut a corner off each face there,
//! about `1e-4` of its area. Two faces sharing the pole lost and gained the
//! same corner on chords, so the solid read right. Since the curved trim
//! limits of #2253 they read it on different cubics, and the sunk ball read
//! `8.6e-6` off 18π. A face with no partner at its pole (the `x ≥ 0` half,
//! the quarter ball) read off on chords too.
//!
//! Each body is built from primitives and a boolean, so its volume has a
//! closed form; both `solid_volume` and `mass_properties` must read it within
//! `1e-9` relative, at the origin and after rigid motions. Before the fix the
//! readings were (relative error): sunk ball 8.6e-6, tilted 2.5e-5, `y ≥ 0`
//! half 8.6e-6, `x ≥ 0` half −4.9e-5, quarter ball 1.3e-5, ball out of a cube
//! 3.4e-7, quarter cap −3.6e-8. The ball whose pole axis is normal to the cut
//! read exactly before and must still.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_math::mat::Mat4;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::{mass_properties, solid_volume};
use remus_operations::primitives::{make_box, make_sphere};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

/// Relative tolerance: the trim is exact, so only the Gauss rule's error on
/// a smooth integrand remains (measured below `1e-11`).
const REL: f64 = 1e-9;

/// `op` of the box `size` at `corner` and a sphere of `radius` placed by
/// `sphere_at` (24 segments, its pole axis `z` before placement).
fn body(
    op: BooleanOp,
    (size, corner): ([f64; 3], [f64; 3]),
    radius: f64,
    sphere_at: &Mat4,
) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let block = make_box(&mut topo, size[0], size[1], size[2]).unwrap();
    transform_solid(
        &mut topo,
        block,
        &Mat4::translation(corner[0], corner[1], corner[2]),
    )
    .unwrap();
    let sphere = make_sphere(&mut topo, radius, 24).unwrap();
    transform_solid(&mut topo, sphere, sphere_at).unwrap();
    let out = boolean(&mut topo, op, block, sphere).unwrap();
    (topo, out)
}

/// Both readings within [`REL`] of `expected`, as built and moved.
fn assert_reads(topo: &Topology, solid: SolidId, expected: f64, what: &str) {
    let spheres = remus_topology::explorer::solid_faces(topo, solid)
        .unwrap()
        .into_iter()
        .filter(|&f| matches!(topo.face(f).unwrap().surface(), FaceSurface::Sphere(_)))
        .count();
    assert!(spheres > 0, "{what}: premise: the body keeps a sphere face");
    for (i, place) in [
        Mat4::identity(),
        Mat4::translation(7.0, -3.0, 11.0),
        Mat4::translation(-40.0, 25.0, 3.0) * Mat4::rotation_x(0.6) * Mat4::rotation_z(1.1),
    ]
    .into_iter()
    .enumerate()
    {
        let mut moved = topo.clone();
        transform_solid(&mut moved, solid, &place).unwrap();
        let volume = solid_volume(&moved, solid, 0.08).unwrap();
        let mass = mass_properties(&moved, solid).unwrap().mass;
        for (route, v) in [("solid_volume", volume), ("mass_properties", mass)] {
            let rel = (v - expected) / expected;
            assert!(
                rel.abs() <= REL,
                "{what} (placement {i}): {route} {v:.15} vs {expected:.15} (relative {rel:+.2e})"
            );
        }
    }
}

const CUBE: ([f64; 3], [f64; 3]) = ([10.0, 10.0, 10.0], [0.0, 0.0, 0.0]);

/// A radius-3 ball half sunk into a cube's `x = 10` face, which runs through
/// its centre and holds its pole axis: two quarter faces share each pole.
#[test]
fn a_ball_half_sunk_through_its_pole_axis_reads_18_pi() {
    let (topo, solid) = body(
        BooleanOp::Intersect,
        CUBE,
        3.0,
        &Mat4::translation(10.0, 5.0, 5.0),
    );
    assert_reads(&topo, solid, 18.0 * PI, "sunk ball");
}

/// The cube less that ball: the same sphere faces, reversed.
#[test]
fn a_cube_less_a_ball_through_its_pole_axis_reads_its_closed_form() {
    let (topo, solid) = body(
        BooleanOp::Cut,
        CUBE,
        3.0,
        &Mat4::translation(10.0, 5.0, 5.0),
    );
    assert_reads(&topo, solid, 1000.0 - 18.0 * PI, "cube less ball");
}

/// The ball sunk into the `z = 10` face, normal to its pole axis: the rim is
/// a latitude, which read exactly before #2303 and must still.
#[test]
fn a_ball_half_sunk_normal_to_its_pole_axis_reads_18_pi() {
    let (topo, solid) = body(
        BooleanOp::Intersect,
        CUBE,
        3.0,
        &Mat4::translation(5.0, 5.0, 10.0),
    );
    assert_reads(
        &topo,
        solid,
        18.0 * PI,
        "sunk ball, axis normal to the face",
    );
}

/// The ball tilted about `y` before sinking it into the `x = 10` face: the
/// cut and the equator are great circles at an angle, meridians only of the
/// frame whose poles are where they meet.
#[test]
fn a_ball_half_sunk_through_a_tilted_plane_reads_18_pi() {
    for tilt in [0.4, 1.0, -0.15] {
        let (topo, solid) = body(
            BooleanOp::Intersect,
            CUBE,
            3.0,
            &(Mat4::translation(10.0, 5.0, 5.0) * Mat4::rotation_y(tilt)),
        );
        assert_reads(&topo, solid, 18.0 * PI, &format!("sunk ball tilted {tilt}"));
    }
}

/// The halves of a unit ball on either side of a plane through its pole
/// axis: `y ≥ 0` (the trim on the meridians at 0 and π) and `x ≥ 0` (at
/// ±π/2, which read `−4.9e-5` off before #2253 as well).
#[test]
fn meridian_halves_of_a_ball_read_two_thirds_pi() {
    for (what, size, corner) in [
        ("y ≥ 0", [4.0, 2.0, 4.0], [-2.0, 0.0, -2.0]),
        ("x ≥ 0", [2.0, 4.0, 4.0], [0.0, -2.0, -2.0]),
    ] {
        let (topo, solid) = body(BooleanOp::Intersect, (size, corner), 1.0, &Mat4::identity());
        assert_reads(&topo, solid, 2.0 * PI / 3.0, &format!("{what} half"));
    }
}

/// The northern hemisphere cut by the meridian plane `y = 0`: one sphere
/// face, a quarter of the sphere, whose pole lies on its rim with no other
/// sphere face to share it.
#[test]
fn a_hemisphere_cut_by_a_meridian_plane_reads_a_third_pi() {
    let (topo, solid) = body(
        BooleanOp::Intersect,
        ([4.0, 2.0, 2.0], [-2.0, 0.0, 0.0]),
        1.0,
        &Mat4::identity(),
    );
    assert_reads(&topo, solid, PI / 3.0, "quarter ball");
}

/// The #2253 quarter cap: a radius-10 ball meet the box `[0, 10]² × [5, 15]`,
/// a cap of height 5 quartered by two meridian planes meeting at its pole.
#[test]
fn the_quarter_cap_reads_625_pi_over_12() {
    let (topo, solid) = body(
        BooleanOp::Intersect,
        ([10.0, 10.0, 10.0], [0.0, 0.0, 5.0]),
        10.0,
        &Mat4::identity(),
    );
    assert_reads(&topo, solid, 625.0 * PI / 12.0, "quarter cap");
}
