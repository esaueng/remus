//! Regression: the booleans the partial boss-wall resize's witness runs
//! (`push_pull/wall_witness.rs`), on a block with a boss standing over one
//! of its side faces, through the public boolean API.
//!
//! The witness strips the boss with a cutter, the cylinder just outside the
//! boss less the prism behind the wall's side planes, whose flat faces lie
//! on the block's sides, and fuses the boss back at a new radius. Two engine
//! defects refused those cuts:
//!
//! - The planar face splitter left the block's bottom whole. The section
//!   there is the chord along the side plane, joining the two corners where
//!   the bottom's straight edges meet the boss foot's arc, and it continues
//!   those edges straight on at both ends. The wire walker ranks a straight
//!   continuation last, so it ran the arc and left the chord out and back as
//!   a loop of its own. The DCEL trace that repairs a spur did not count a
//!   two-edge slit as one, and was admitted for one section only. It now
//!   runs on a retry whenever the established partition fails.
//! - The analytic classifier read the block with its boss as a convex
//!   intersection of half-planes and the boss cylinder, because the vertex
//!   centroid lay inside them, and voted the boss's interior Outside of the
//!   block face's half-plane. It now proves the solid inside every
//!   constraint on its edges first.
//!
//! Each result is checked against its closed-form volume, the face census,
//! strict validation, a watertight mesh and ray-cast probes, at three
//! scales.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_check::classify::{ClassifyOptions, classify_point};
use remus_math::mat::Mat4;
use remus_math::vec::Point3;
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::explorer;
use remus_topology::solid::SolidId;

const SCALES: [f64; 3] = [0.01, 1.0, 100.0];

fn placed_box(topo: &mut Topology, min: [f64; 3], size: [f64; 3]) -> SolidId {
    let solid = make_box(topo, size[0], size[1], size[2]).unwrap();
    transform_solid(topo, solid, &Mat4::translation(min[0], min[1], min[2])).unwrap();
    solid
}

fn placed_cylinder(topo: &mut Topology, base: [f64; 3], radius: f64, height: f64) -> SolidId {
    let solid = make_cylinder(topo, radius, height).unwrap();
    transform_solid(topo, solid, &Mat4::translation(base[0], base[1], base[2])).unwrap();
    solid
}

/// A block from the origin with a boss standing on its bottom plane, fused
/// and unified the way a fresh part is built.
fn block_with_boss(
    topo: &mut Topology,
    block: [f64; 3],
    centre: [f64; 2],
    radius: f64,
    height: f64,
) -> SolidId {
    block_at_with_boss(topo, [0.0; 2], block, centre, radius, height)
}

/// [`block_with_boss`] with the block's corner at `min`.
fn block_at_with_boss(
    topo: &mut Topology,
    min: [f64; 2],
    block: [f64; 3],
    centre: [f64; 2],
    radius: f64,
    height: f64,
) -> SolidId {
    let block = placed_box(topo, [min[0], min[1], 0.0], block);
    let boss = placed_cylinder(topo, [centre[0], centre[1], 0.0], radius, height);
    let body = remus_operations::compound_ops::fuse_solids(topo, &[block, boss]).unwrap();
    remus_operations::heal::unify_faces_checked(topo, body).unwrap();
    body
}

/// The witness's cutter: the cylinder of `radius` about `centre` over
/// `[bottom, top]`, less the box `prism` (min, max) behind the wall's sides.
fn cutter(
    topo: &mut Topology,
    centre: [f64; 2],
    radius: f64,
    [bottom, top]: [f64; 2],
    prism: ([f64; 3], [f64; 3]),
) -> SolidId {
    let cylinder = placed_cylinder(topo, [centre[0], centre[1], bottom], radius, top - bottom);
    let (lo, hi) = prism;
    let prism = placed_box(topo, lo, [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]]);
    boolean(topo, BooleanOp::Cut, cylinder, prism).unwrap()
}

/// `solid` is exact (a handful of plane and cylinder faces), strictly valid,
/// meshes watertight, has `volume`, and classifies `probes` as given.
fn assert_solid(
    topo: &Topology,
    solid: SolidId,
    volume: f64,
    probes: &[(Point3, &str)],
    label: &str,
) {
    let faces = explorer::solid_faces(topo, solid).unwrap();
    assert!(
        faces.len() < 30
            && faces.iter().all(|&face| {
                matches!(
                    topo.face(face).unwrap().surface().type_tag(),
                    "plane" | "cylinder"
                )
            }),
        "{label}: {} faces, not an exact plane and cylinder result",
        faces.len()
    );
    let report = remus_operations::validate::validate_solid(topo, solid).unwrap();
    assert!(
        report.issues.is_empty(),
        "{label}: strict validation: {:?}",
        report.issues
    );
    let measured = remus_operations::measure::solid_volume(topo, solid, 1e-4).unwrap();
    assert!(
        (measured - volume).abs() <= 1e-9 * volume,
        "{label}: volume {measured}, expected {volume}"
    );
    let bounds = remus_operations::measure::solid_bounding_box(topo, solid).unwrap();
    let deflection = 1e-3 * (bounds.max - bounds.min).length();
    let mesh = remus_operations::tessellate::tessellate_solid(topo, solid, deflection).unwrap();
    assert!(
        remus_operations::tessellate::welded_mesh_quality(&mesh).is_watertight(),
        "{label}: mesh is not watertight"
    );
    let options = ClassifyOptions::default();
    for &(point, want) in probes {
        let got = format!(
            "{:?}",
            classify_point(topo, solid, point, &options).unwrap()
        );
        assert_eq!(got, want, "{label}: classify {point:?}");
    }
}

fn at(s: f64, x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(s * x, s * y, s * z)
}

/// A 20 × 20 × 10 block with an r5 boss of height 5 centred on its `x = 20`
/// face. The cutter's flat face lies on that face; cutting leaves the block,
/// and fusing an r4 wall back adds its outer half.
#[test]
fn boss_centred_on_a_side_face_strips_and_regrows() {
    for s in SCALES {
        let mut topo = Topology::new();
        let body = block_with_boss(
            &mut topo,
            [20.0 * s, 20.0 * s, 10.0 * s],
            [20.0 * s, 10.0 * s],
            5.0 * s,
            5.0 * s,
        );
        let tool = cutter(
            &mut topo,
            [20.0 * s, 10.0 * s],
            5.1 * s,
            [-0.25 * s, 5.25 * s],
            (
                [-0.4 * s, -0.2 * s, -0.5 * s],
                [20.0 * s, 20.2 * s, 5.5 * s],
            ),
        );
        let label = format!("strip at scale {s}");
        let stripped = boolean(&mut topo, BooleanOp::Cut, body, tool)
            .unwrap_or_else(|error| panic!("{label}: {error}"));
        assert_solid(
            &topo,
            stripped,
            4000.0 * s.powi(3),
            &[
                (at(s, 10.0, 10.0, 5.0), "Inside"),
                (at(s, 19.0, 10.0, 2.5), "Inside"),
                (at(s, 22.0, 10.0, 2.5), "Outside"),
                (at(s, 24.0, 12.0, 1.0), "Outside"),
            ],
            &label,
        );

        let wall = placed_cylinder(&mut topo, [20.0 * s, 10.0 * s, 0.0], 4.0 * s, 5.0 * s);
        let label = format!("regrow at scale {s}");
        let regrown = boolean(&mut topo, BooleanOp::Fuse, stripped, wall)
            .unwrap_or_else(|error| panic!("{label}: {error}"));
        assert_solid(
            &topo,
            regrown,
            (4000.0 + PI * 16.0 * 5.0 / 2.0) * s.powi(3),
            &[
                (at(s, 22.0, 10.0, 2.5), "Inside"),
                (at(s, 23.5, 10.0, 4.5), "Inside"),
                (at(s, 24.5, 10.0, 2.5), "Outside"),
                (at(s, 21.0, 10.0, 6.0), "Outside"),
            ],
            &label,
        );
    }
}

/// A 64 × 58 × 24.5 block from `(-31.5, 18.5)` with an r15.5 boss of height
/// 9 standing on its `x = 32.5` face and overhanging its `y = 76.5` face too
/// (the direct-edit generator's seed 161, where it stands). The cutter's
/// flat faces lie on both sides, and the chords they leave on the block's
/// bottom meet at the block corner inside the boss foot: cutting leaves the
/// block. Where the block stands matters to the walker: from the origin the
/// same cut built before.
#[test]
fn boss_over_a_block_corner_strips_on_both_side_planes() {
    for s in SCALES {
        let mut topo = Topology::new();
        let (radius, height) = (15.5 * s, 9.0 * s);
        let (x1, y1) = (32.5 * s, 76.5 * s);
        let centre = [x1, 68.0 * s];
        let body = block_at_with_boss(
            &mut topo,
            [-31.5 * s, 18.5 * s],
            [64.0 * s, 58.0 * s, 24.5 * s],
            centre,
            radius,
            height,
        );
        let reach = 1.02 * radius;
        let over = 0.05 * height;
        let tool = cutter(
            &mut topo,
            centre,
            reach,
            [-over, height + over],
            (
                [
                    centre[0] - 2.0 * reach,
                    centre[1] - 2.0 * reach,
                    -2.0 * over,
                ],
                [x1, y1, height + 2.0 * over],
            ),
        );
        let label = format!("two-sided strip at scale {s}");
        let stripped = boolean(&mut topo, BooleanOp::Cut, body, tool)
            .unwrap_or_else(|error| panic!("{label}: {error}"));
        assert_solid(
            &topo,
            stripped,
            64.0 * 58.0 * 24.5 * s.powi(3),
            &[
                (at(s, 28.5, 72.5, 4.5), "Inside"),
                (at(s, 0.5, 47.5, 12.0), "Inside"),
                (at(s, 34.5, 68.0, 4.5), "Outside"),
                (at(s, 28.5, 78.5, 4.5), "Outside"),
            ],
            &label,
        );
    }
}

/// The 20 × 20 × 10 block and r5 boss, the cutter's flat face 0.1 outside
/// the block's face: the cut leaves the block and the boss's sliver within
/// 0.1 of it. The tool's flat face lies inside the boss; it was voted out
/// of the block by the classifier's half-plane of the block face.
#[test]
fn boss_sliver_beside_a_side_face_is_kept() {
    for s in SCALES {
        let mut topo = Topology::new();
        let body = block_with_boss(
            &mut topo,
            [20.0 * s, 20.0 * s, 10.0 * s],
            [20.0 * s, 10.0 * s],
            5.0 * s,
            5.0 * s,
        );
        for point in [at(s, 20.1, 10.0, 2.5), at(s, 22.0, 12.0, 1.0)] {
            assert_eq!(
                remus_algo::classifier::classify_point(&topo, body, point).unwrap(),
                remus_algo::FaceClass::Inside,
                "scale {s}: {point:?} lies in the boss"
            );
        }
        let tool = cutter(
            &mut topo,
            [20.0 * s, 10.0 * s],
            5.1 * s,
            [-0.25 * s, 5.25 * s],
            (
                [-0.4 * s, -0.2 * s, -0.5 * s],
                [20.1 * s, 20.2 * s, 5.5 * s],
            ),
        );
        let label = format!("sliver at scale {s}");
        let cut = boolean(&mut topo, BooleanOp::Cut, body, tool)
            .unwrap_or_else(|error| panic!("{label}: {error}"));
        // The sliver: 5 high over the disc strip 0 ≤ t ≤ 0.1 from the axis,
        // ∫ 2√(25 − t²) dt = [t√(25 − t²) + 25 asin(t/5)].
        let strip = 0.1 * (25.0_f64 - 0.01).sqrt() + 25.0 * (0.1_f64 / 5.0).asin();
        assert_solid(
            &topo,
            cut,
            (4000.0 + 5.0 * strip) * s.powi(3),
            &[
                (at(s, 20.05, 10.0, 2.5), "Inside"),
                (at(s, 10.0, 10.0, 5.0), "Inside"),
                (at(s, 20.2, 10.0, 2.5), "Outside"),
            ],
            &label,
        );
    }
}

/// A block with a boss on its face is not convex, so it has no analytic
/// classifier: the ray caster decides its points.
#[test]
fn block_with_a_boss_has_no_analytic_classifier() {
    let mut topo = Topology::new();
    let body = block_with_boss(&mut topo, [20.0, 20.0, 10.0], [20.0, 10.0], 5.0, 5.0);
    assert!(remus_algo::classifier::try_build_analytic_classifier(&topo, body).is_none());
}
