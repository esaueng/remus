//! The fold detector read sound faces as folded (#2280), and once it no
//! longer did, it passed a fold it cannot see (#2291 review).
//!
//! `remove_folded_uniform_l_prism_region` calls a planar face folded when its
//! boundary encloses no area along its normal. It measured that area on one
//! vertex per edge, so a disc bounded by one closed circle (a cylinder's cap)
//! enclosed nothing, and a closed cylinder refused as an unqualified fold.
//! Its area threshold also became an absolute 1e-7 below one unit, so every
//! face of a 1e-4 cube read as folded. Neither body folds: the remover must
//! hand each back unchanged.
//!
//! With the caps measured, `offset_solid` of an r10 h10 cylinder inward past
//! half its height (d = -5.5, -6, -9) with detection on returned the swapped
//! caps as a valid solid (63.617, 100.531, 25.133) where `main` had refused.
//! The rebuilt loops wind each face to its own normal, so no face inverts:
//! the general entry now refuses a component that joins planar and curved
//! faces as unjudged.

#![allow(clippy::unwrap_used, clippy::expect_used, missing_docs)]

use remus_offset::remove_folded_uniform_l_prism_region;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_topology::Topology;
use remus_topology::solid::SolidId;

fn assert_unchanged(topo: &mut Topology, solid: SolidId, what: &str) {
    let removal = remove_folded_uniform_l_prism_region(topo, solid, 1e-7, &[]).expect(what);
    assert_eq!(removal.solid, solid, "{what}");
    assert!(removal.removed_faces.is_empty(), "{what}");
}

#[test]
fn a_cylinder_with_circle_caps_is_not_folded() {
    for s in [1e-3, 1.0, 1e3] {
        let mut topo = Topology::new();
        let c = make_cylinder(&mut topo, 5.0 * s, 10.0 * s).unwrap();
        assert_unchanged(&mut topo, c, &format!("cylinder at {s}"));
    }
}

#[test]
fn a_small_cube_is_not_folded() {
    for s in [1e-4, 1e-3, 1.0] {
        let mut topo = Topology::new();
        let b = make_box(&mut topo, s, s, s).unwrap();
        assert_unchanged(&mut topo, b, &format!("cube at {s}"));
    }
}

/// A rigid placement at scale `s`: identity, or moved and turned off-axis.
fn rigid(s: f64, turned: bool) -> remus_math::mat::Mat4 {
    use remus_math::mat::Mat4;
    if turned {
        Mat4::translation(3e2 * s, 1e2 * s, -4e2 * s)
            * Mat4::rotation_x(0.7)
            * Mat4::rotation_z(-1.1)
    } else {
        Mat4::identity()
    }
}

fn detecting() -> remus_offset::OffsetOptions {
    remus_offset::OffsetOptions {
        remove_self_intersections: true,
        ..Default::default()
    }
}

fn arena(topo: &Topology) -> [usize; 6] {
    [
        topo.num_vertices(),
        topo.num_edges(),
        topo.num_wires(),
        topo.num_faces(),
        topo.num_shells(),
        topo.num_solids(),
    ]
}

fn placed_cylinder(r: f64, h: f64, s: f64, turned: bool) -> (Topology, SolidId) {
    let mut topo = Topology::new();
    let c = make_cylinder(&mut topo, r * s, h * s).unwrap();
    remus_operations::transform::transform_solid(&mut topo, c, &rigid(s, turned)).unwrap();
    (topo, c)
}

/// Review of #2291: once the caps measured their true area, a cylinder whose
/// inward offset passes half its height (its two caps swapped sides) came
/// back from `offset_solid` with detection on as a closed, valid, wrong
/// solid; `main` had refused it only because the caps read as zero area. The
/// detector must judge the side wall, which is what inverts.
#[test]
fn a_cylinder_offset_past_half_its_height_refuses_with_detection_on() {
    for s in [1e-3, 1.0, 1e3] {
        for turned in [false, true] {
            for d in [-5.5, -6.0, -9.0] {
                let what = format!("r10 h10 d{d} at {s} turned {turned}");
                let (mut topo, c) = placed_cylinder(10.0, 10.0, s, turned);
                let before = arena(&topo);
                let err =
                    remus_offset::offset_solid(&mut topo, c, d * s, detecting()).expect_err(&what);
                assert!(
                    matches!(err, remus_offset::OffsetError::SelfIntersection { .. }),
                    "{what}: {err}"
                );
                assert_eq!(
                    arena(&topo),
                    before,
                    "{what}: the refusal changed the arena"
                );
            }
        }
    }
}

/// The detector judges planar faces only, so with detection on any body
/// joining planar and curved faces refuses as unjudged, as `main` refused a
/// cylinder at every distance (there by the zero-area caps). An all-curved
/// sphere and an all-planar box build exactly as on `main`; a radial collapse
/// keeps its own radius guard.
#[test]
fn detection_on_refuses_unjudged_mixed_bodies_and_keeps_the_rest() {
    for d in [-1.0, -4.0] {
        let (mut topo, c) = placed_cylinder(10.0, 10.0, 1.0, false);
        let before = arena(&topo);
        let err = remus_offset::offset_solid(&mut topo, c, d, detecting()).unwrap_err();
        assert!(
            matches!(err, remus_offset::OffsetError::SelfIntersection { .. }),
            "d{d}: {err}"
        );
        assert_eq!(arena(&topo), before, "d{d}");
    }
    for d in [-2.5, -3.0] {
        let (mut topo, c) = placed_cylinder(2.0, 20.0, 1.0, false);
        let before = arena(&topo);
        let err = remus_offset::offset_solid(&mut topo, c, d, detecting()).unwrap_err();
        assert!(
            matches!(err, remus_offset::OffsetError::InvalidInput { .. }),
            "radial d{d}: {err}"
        );
        assert_eq!(arena(&topo), before, "radial d{d}");
    }
    let mut topo = Topology::new();
    let sphere = remus_operations::primitives::make_sphere(&mut topo, 5.0, 32).unwrap();
    let r = remus_offset::offset_solid(&mut topo, sphere, -2.0, detecting()).unwrap();
    let v = remus_operations::measure::solid_volume(&topo, r, 1e-4).unwrap();
    let expected = 4.0 / 3.0 * std::f64::consts::PI * 27.0;
    assert!((v - expected).abs() < 1e-9 * expected, "sphere {v}");
    let mut topo = Topology::new();
    let b = make_box(&mut topo, 10.0, 10.0, 10.0).unwrap();
    let r = remus_offset::offset_solid(&mut topo, b, -1.0, detecting()).unwrap();
    let v = remus_operations::measure::solid_volume(&topo, r, 1e-4).unwrap();
    assert!((v - 512.0).abs() < 1e-9 * 512.0, "box {v}");
}

/// Summed about the world origin, an r5 cap's area cancelled away at 1e9.
#[test]
fn a_cylinder_far_from_the_origin_is_not_folded() {
    for far in [1e6, 1e9] {
        let mut topo = Topology::new();
        let c = make_cylinder(&mut topo, 5.0, 10.0).unwrap();
        let m = remus_math::mat::Mat4::translation(far, -far, far / 2.0);
        remus_operations::transform::transform_solid(&mut topo, c, &m).unwrap();
        assert_unchanged(&mut topo, c, &format!("cylinder at {far}"));
    }
}
