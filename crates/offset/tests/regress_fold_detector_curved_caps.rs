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
//! The general `remove_self_intersections` entry (`offset_solid` with
//! detection on) must not take that measure: the offset's rebuilt loops wind
//! every face to its own normal, so a body offset inward until it collapses
//! shows no folded face at any scale. With the caps measured, an r10 h10
//! cylinder past half its height returned its swapped caps as a valid solid
//! (63.617 at -5.5, 100.531 at -6, 25.133 at -9), and with the unit floor
//! gone a 0.01 x 0.01 x 0.03 box at -0.0051 returned 7.92e-10, all of which
//! `main` refused. At scales 1 and 1e3 `main` itself returned those boxes
//! (7.92e-4 s^3; the cube inside out). The entry keeps `main`'s measure, and
//! `thick_solid` with detection on refuses a certified collapse (the slab
//! width along a planar normal at most twice the distance) before it builds.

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

/// A cylinder offset inward past half its height swaps its caps; with
/// detection on it refuses before construction, at every scale and placement.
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

/// The general entry keeps `main`'s measure: a cylinder refuses at every
/// distance with detection on, as it always has (its caps read as zero
/// area). A sphere and a box build exactly as on `main`; a radial collapse
/// keeps its own radius guard.
#[test]
fn detection_on_keeps_mains_verdicts_short_of_a_collapse() {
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

/// A box offset inward until one, two or all three of its widths close
/// (1 x 3 x 3, 1 x 1 x 3, 1 x 1 x 1 at -0.51 s) refuses with detection on,
/// typed and with the arena unchanged, at scales 1e-2, 1 and 1e3, in place
/// and turned. `main` refused only the 1e-2 ones (through the unit floor) and
/// returned the rest: 1 x 1 x 3 as a valid 7.92e-4 s^3, the cube inside out.
#[test]
fn a_box_that_collapses_refuses_with_detection_on_at_every_scale() {
    for s in [1e-2, 1.0, 1e3] {
        for turned in [false, true] {
            for dims in [[1.0, 3.0, 3.0], [1.0, 1.0, 3.0], [1.0, 1.0, 1.0]] {
                for d in [-0.5, -0.51, -0.9] {
                    let what = format!("{dims:?} d{d} at {s} turned {turned}");
                    let mut topo = Topology::new();
                    let b = make_box(&mut topo, dims[0] * s, dims[1] * s, dims[2] * s).unwrap();
                    remus_operations::transform::transform_solid(&mut topo, b, &rigid(s, turned))
                        .unwrap();
                    let before = arena(&topo);
                    let err = remus_offset::offset_solid(&mut topo, b, d * s, detecting())
                        .expect_err(&what);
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
}

/// Just short of the collapse (slab 1 against 2 |d| = 0.998) the box still
/// builds, exactly. Below one unit `main`'s area floor refuses these thin
/// results, and the entry keeps that.
#[test]
fn a_box_just_short_of_collapse_still_builds_with_detection_on() {
    for s in [1.0, 1e3] {
        for turned in [false, true] {
            for (dims, d) in [([1.0, 1.0, 3.0], -0.499), ([1.0, 3.0, 3.0], -0.49)] {
                let what = format!("{dims:?} d{d} at {s} turned {turned}");
                let mut topo = Topology::new();
                let b = make_box(&mut topo, dims[0] * s, dims[1] * s, dims[2] * s).unwrap();
                remus_operations::transform::transform_solid(&mut topo, b, &rigid(s, turned))
                    .unwrap();
                let r = remus_offset::offset_solid(&mut topo, b, d * s, detecting()).expect(&what);
                let expected: f64 = dims.iter().map(|w| (w + 2.0 * d) * s).product();
                let v = remus_operations::measure::solid_volume(&topo, r, 1e-4 * s).unwrap();
                assert!(
                    (v - expected).abs() < 1e-9 * expected,
                    "{what}: volume {v} vs {expected}"
                );
            }
        }
    }
}

/// The collapse check refuses only a collapse: a legal inward offset that
/// leaves a slab far above the linear tolerance builds as on `main`. A
/// 2^26 x (2^26 + 1) x (2^26 + 1) box centred at the origin, offset by
/// -(2^25 - 2^-16), keeps 2^-15 (3.05e-5, over 300 tolerances) along its thin
/// axis; a margin scaled to the slab (6.71e-5 here) refused it (#2291 re-check).
#[test]
fn a_huge_box_offset_to_a_thin_but_legal_slab_still_builds_with_detection_on() {
    let a = 67_108_864.0_f64;
    let b = a + 1.0;
    let mut topo = Topology::new();
    let solid = make_box(&mut topo, a, b, b).unwrap();
    let centre = remus_math::mat::Mat4::translation(-a / 2.0, -b / 2.0, -b / 2.0);
    remus_operations::transform::transform_solid(&mut topo, solid, &centre).unwrap();
    // -(2^25 - 2^-16) = -33554431.9999847412109375, exact in binary.
    let d = -(2f64.powi(25) - 2f64.powi(-16));
    let r = remus_offset::offset_solid(&mut topo, solid, d, detecting()).expect("thin slab");
    let report = remus_operations::validate::validate_solid(&topo, r).unwrap();
    assert!(report.is_valid(), "{report:?}");
    let bbox = remus_operations::measure::solid_bounding_box(&topo, r).unwrap();
    let thin = 2f64.powi(-15);
    let wide = 1.0 + thin;
    for (got, want) in [
        (bbox.max.x() - bbox.min.x(), thin),
        (bbox.max.y() - bbox.min.y(), wide),
        (bbox.max.z() - bbox.min.z(), wide),
    ] {
        assert!((got - want).abs() < 1e-9, "extent {got} vs {want}");
    }
}
