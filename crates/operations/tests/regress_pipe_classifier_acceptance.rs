//! Regression (#2056): the analytic classifier's single-carrier pipe models
//! accept only the solids they model.
//!
//! The `Cylinder` model is an infinite pipe of the carrier's radius clipped
//! to the axial range of the planes normal to its axis; the `Cone` model is
//! the frustum between two such planes. Both used to be built for any solid
//! whose faces were one cylinder (or one cone) carrier and planes, provided
//! every vertex lay within the radius, and so read as Inside points the solid
//! does not hold:
//!
//! - a cylinder chamfered by a coaxial cone: the gap between the cone and the
//!   cylinder's radius,
//! - a plane parallel to the axis (a D-flat shaft, or a half-round bar whose
//!   flat runs through the axis): the cut-off segment,
//! - an oblique cap: its height read where it crosses the axis, wrong off it.
//!
//! The plane split cannot cut a cone along its axis or obliquely yet; the
//! frustum model's cases (a half frustum, oblique caps) are covered from
//! exact topology in `remus-algo` (`classifier/analytic.rs`,
//! `oblique_cone_tests`).
//!
//! Those solids now fall through to the proved convex model (or ray casting),
//! and every probe here is a closed-form point checked through the analytic
//! classifier and the full point classifier, at three scales and translated
//! off the origin. Plain capped cylinders and cones, upright and tilted, keep
//! their pipe models.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use remus_algo::FaceClass;
use remus_algo::classifier::{
    AnalyticClassifier, classify_analytic, classify_point, try_build_analytic_classifier,
};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::boolean::{BooleanOp, boolean};
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cone, make_cylinder};
use remus_operations::split::split;
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::solid::SolidId;

const SCALES: [f64; 3] = [1e-3, 1.0, 1e3];

/// The placements every case is checked at: at the origin, and translated
/// off it by a few body sizes.
const OFFSETS: [[f64; 3]; 2] = [[0.0; 3], [7.0, -3.0, 11.0]];

const IN: FaceClass = FaceClass::Inside;
const OUT: FaceClass = FaceClass::Outside;

fn model_name(model: Option<&AnalyticClassifier>) -> &'static str {
    match model {
        None => "none",
        Some(AnalyticClassifier::Sphere { .. }) => "sphere",
        Some(AnalyticClassifier::Cylinder { .. }) => "cylinder",
        Some(AnalyticClassifier::Cone { .. }) => "cone",
        Some(AnalyticClassifier::Torus { .. }) => "torus",
        Some(AnalyticClassifier::Box { .. }) => "box",
        Some(AnalyticClassifier::ConvexPolyhedron { .. }) => "convex polyhedron",
        Some(AnalyticClassifier::ConvexAnalytic { .. }) => "convex analytic",
        Some(AnalyticClassifier::Composite { .. }) => "composite",
    }
}

fn translate(topo: &mut Topology, solid: SolidId, by: [f64; 3]) {
    transform_solid(topo, solid, &Mat4::translation(by[0], by[1], by[2])).unwrap();
}

/// Checks `probes` (in body units, scaled by `s` and moved by `offset`)
/// through the analytic classifier, which may decline but never answer
/// wrongly, and through the full point classifier, which must answer.
/// Returns the model the analytic classifier built.
fn check(
    topo: &Topology,
    solid: SolidId,
    s: f64,
    offset: [f64; 3],
    probes: &[([f64; 3], FaceClass)],
    label: &str,
) -> &'static str {
    let model = try_build_analytic_classifier(topo, solid);
    let name = model_name(model.as_ref());
    for &(p, want) in probes {
        let point = Point3::new(
            p[0].mul_add(s, offset[0] * s),
            p[1].mul_add(s, offset[1] * s),
            p[2].mul_add(s, offset[2] * s),
        );
        if let Some(got) = classify_analytic(topo, solid, point) {
            assert_eq!(
                got, want,
                "{label} at scale {s}, offset {offset:?}: the {name} model reads {p:?}"
            );
        }
        assert_eq!(
            classify_point(topo, solid, point).unwrap(),
            want,
            "{label} at scale {s}, offset {offset:?}: {p:?}"
        );
    }
    name
}

/// A cylinder of radius 5 and height 10 fused with the coaxial cone from
/// radius 5 at `z = 10` to radius 3 at `z = 12` (the issue's reproducer).
fn chamfered_cylinder(topo: &mut Topology, s: f64) -> SolidId {
    let cylinder = make_cylinder(topo, 5.0 * s, 10.0 * s).unwrap();
    let cone = make_cone(topo, 5.0 * s, 3.0 * s, 2.0 * s).unwrap();
    translate(topo, cone, [0.0, 0.0, 10.0 * s]);
    remus_operations::compound_ops::fuse_solids(topo, &[cylinder, cone]).unwrap()
}

/// The cone's radius at height `z` is `5 − (z − 10)`, so `(4.9, 0, 11.5)`
/// (radius 3.5 there) is outside the chamfer.
#[test]
fn chamfered_cylinder_reads_the_chamfer() {
    for s in SCALES {
        for offset in OFFSETS {
            let mut topo = Topology::new();
            let solid = chamfered_cylinder(&mut topo, s);
            translate(&mut topo, solid, offset.map(|c| c * s));
            let name = check(
                &topo,
                solid,
                s,
                offset,
                &[
                    ([4.9, 0.0, 11.5], OUT),
                    ([0.0, -3.8, 11.5], OUT),
                    ([3.0, 0.0, 11.5], IN),
                    ([0.0, 3.8, 11.0], IN),
                    ([0.0, 4.2, 11.0], OUT),
                    ([4.9, 0.0, 9.5], IN),
                    ([0.0, 0.0, 11.9], IN),
                    ([0.0, 0.0, 12.5], OUT),
                    ([5.5, 0.0, 5.0], OUT),
                ],
                "chamfered cylinder",
            );
            assert_ne!(name, "cylinder", "scale {s}: the pipe model was built");
        }
    }
}

/// A cylinder of radius 5 and height 10 cut by the plane `x = 3`, keeping
/// `x < 3`: every vertex lies within the radius, but `(4, 0, 5)` is cut off.
#[test]
fn d_flat_shaft_reads_its_flat() {
    for s in SCALES {
        for offset in OFFSETS {
            let mut topo = Topology::new();
            let cylinder = make_cylinder(&mut topo, 5.0 * s, 10.0 * s).unwrap();
            let solid = split(
                &mut topo,
                cylinder,
                Point3::new(3.0 * s, 0.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap()
            .negative;
            translate(&mut topo, solid, offset.map(|c| c * s));
            let name = check(
                &topo,
                solid,
                s,
                offset,
                &[
                    ([4.0, 0.0, 5.0], OUT),
                    ([3.5, 0.5, 2.0], OUT),
                    ([2.5, 0.0, 5.0], IN),
                    ([-4.5, 0.0, 5.0], IN),
                    ([0.0, 4.5, 8.0], IN),
                    ([0.0, 0.0, 10.5], OUT),
                ],
                "D-flat shaft",
            );
            assert_ne!(name, "cylinder", "scale {s}: the pipe model was built");
        }
    }
}

/// A half-round bar: a cylinder of radius 5 and height 10 cut through its
/// axis by `x = 0`, keeping `x < 0`.
#[test]
fn half_round_bar_reads_its_missing_half() {
    for s in SCALES {
        for offset in OFFSETS {
            let mut topo = Topology::new();
            let cylinder = make_cylinder(&mut topo, 5.0 * s, 10.0 * s).unwrap();
            let solid = split(
                &mut topo,
                cylinder,
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap()
            .negative;
            translate(&mut topo, solid, offset.map(|c| c * s));
            let name = check(
                &topo,
                solid,
                s,
                offset,
                &[
                    ([2.0, 0.0, 5.0], OUT),
                    ([0.5, 3.0, 5.0], OUT),
                    ([-2.0, 0.0, 5.0], IN),
                    ([-4.5, 0.0, 5.0], IN),
                    ([-0.5, -4.0, 1.0], IN),
                ],
                "half-round bar",
            );
            assert_ne!(name, "cylinder", "scale {s}: the pipe model was built");
        }
    }
}

/// A cylinder of radius 2 and height 20 under the oblique cap
/// `z − x/2 = 10`, shallow enough (`|n·z| ≈ 0.89`) that the pipe model read
/// it as a cap at `z = 10`: at `x = 1.5` the cap is at `z = 10.75`, at
/// `x = −1.5` at `z = 9.25`.
#[test]
fn cylinder_under_a_shallow_oblique_cap() {
    for s in SCALES {
        for offset in OFFSETS {
            let mut topo = Topology::new();
            let cylinder = make_cylinder(&mut topo, 2.0 * s, 20.0 * s).unwrap();
            let solid = split(
                &mut topo,
                cylinder,
                Point3::new(0.0, 0.0, 10.0 * s),
                Vec3::new(-0.5, 0.0, 1.0),
            )
            .unwrap()
            .negative;
            translate(&mut topo, solid, offset.map(|c| c * s));
            let name = check(
                &topo,
                solid,
                s,
                offset,
                &[
                    ([1.5, 0.0, 10.5], IN),
                    ([-1.5, 0.0, 9.5], OUT),
                    ([-1.5, 0.0, 9.0], IN),
                    ([1.5, 0.0, 11.0], OUT),
                    ([0.0, 0.0, 5.0], IN),
                ],
                "oblique cap",
            );
            assert_ne!(name, "cylinder", "scale {s}: the pipe model was built");
        }
    }
}

/// A cylinder of radius 2 and height 20 under the cap `z = 10 + 10⁻⁶ x`,
/// tilted too little for `1 − |n·z|` (`5e-13`) to fail an angular
/// tolerance, but rising `2·10⁻⁶` across the cap: the pipe model read it at
/// `z = 10` and so read `(1.5, 0, 10.00000075)`, below the cap, Outside and
/// `(−1.5, 0, 9.99999925)`, above it, Inside (review of #2062). Its rise
/// grows with the radius, so it is checked at scales 1 and above (at
/// `1e-3` it is below the linear tolerance).
#[test]
fn cylinder_under_a_barely_tilted_cap() {
    for s in [1.0, 10.0, 1e3] {
        for offset in OFFSETS {
            let mut topo = Topology::new();
            let cylinder = make_cylinder(&mut topo, 2.0 * s, 20.0 * s).unwrap();
            let solid = split(
                &mut topo,
                cylinder,
                Point3::new(0.0, 0.0, 10.0 * s),
                Vec3::new(-1e-6, 0.0, 1.0),
            )
            .unwrap()
            .negative;
            translate(&mut topo, solid, offset.map(|c| c * s));
            let name = check(
                &topo,
                solid,
                s,
                offset,
                &[
                    ([1.5, 0.0, 10.000_000_75], IN),
                    ([-1.5, 0.0, 9.999_999_25], OUT),
                    ([0.0, 0.0, 5.0], IN),
                    ([0.0, 0.0, 10.5], OUT),
                ],
                "barely tilted cap",
            );
            assert_ne!(name, "cylinder", "scale {s}: the pipe model was built");
        }
    }
}

/// A cylinder of radius 2 standing at `x = 100` under the cap
/// `z = 10 + 4·10⁻⁸ (x − 100)`. Its tilt rises only `8·10⁻⁸` across the
/// cap, but the cap's height was read as `d / (n·axis)` less the axial part
/// of the origin, which puts the cap where the plane crosses the line
/// through the coordinate origin, at `z = 9.999996`: `(100, 0, 9.999998)`,
/// below the cap, read Outside (re-check of #2062). A tilted cap no longer
/// takes the pipe model at all, and the height is read where the plane
/// crosses the cylinder's own axis.
#[test]
fn cylinder_far_off_the_origin_under_a_barely_tilted_cap() {
    let mut topo = Topology::new();
    let cylinder = make_cylinder(&mut topo, 2.0, 20.0).unwrap();
    translate(&mut topo, cylinder, [100.0, 0.0, 0.0]);
    let solid = split(
        &mut topo,
        cylinder,
        Point3::new(100.0, 0.0, 10.0),
        Vec3::new(-4e-8, 0.0, 1.0),
    )
    .unwrap()
    .negative;
    let name = check(
        &topo,
        solid,
        1.0,
        [0.0; 3],
        &[
            ([100.0, 0.0, 9.999_998], IN),
            ([100.0, 0.0, 10.000_002], OUT),
            ([101.5, 0.0, 5.0], IN),
            ([100.0, 0.0, 10.5], OUT),
        ],
        "far tilted cap",
    );
    assert_ne!(name, "cylinder", "the pipe model was built");
}

/// Plain capped cylinders and frustums, upright and tilted, at three scales
/// and off the origin, still take their pipe models: their caps' normals are
/// the axis exactly, or within the few ulps a rigid transform leaves. The
/// one exception is a solid both tilted and moved far off the origin (scale
/// 1e3 here): the transform turns its stored axis by about 2500 ε against
/// the caps' normals, past what the pipe models accept, and it takes the
/// convex model instead (#2056).
#[test]
fn plain_cylinders_and_frustums_keep_their_pipe_models() {
    let tilt = Mat4::rotation_x(0.3) * Mat4::rotation_y(-0.7);
    for s in SCALES {
        for offset in OFFSETS {
            for tilted in [false, true] {
                let mut topo = Topology::new();
                let cylinder = make_cylinder(&mut topo, 5.0 * s, 10.0 * s).unwrap();
                let cone = make_cone(&mut topo, 5.0 * s, 3.0 * s, 10.0 * s).unwrap();
                for solid in [cylinder, cone] {
                    if tilted {
                        transform_solid(&mut topo, solid, &tilt).unwrap();
                    }
                    translate(&mut topo, solid, offset.map(|c| c * s));
                }
                let label = format!("scale {s}, offset {offset:?}, tilted {tilted}");
                let declined = tilted && s > 1.0 && offset.iter().any(|c| c.abs() > 0.0);
                assert_eq!(
                    model_name(try_build_analytic_classifier(&topo, cylinder).as_ref()),
                    if declined {
                        "convex analytic"
                    } else {
                        "cylinder"
                    },
                    "{label}"
                );
                assert_eq!(
                    model_name(try_build_analytic_classifier(&topo, cone).as_ref()),
                    if declined { "convex analytic" } else { "cone" },
                    "{label}"
                );
                if !tilted {
                    check(
                        &topo,
                        cylinder,
                        s,
                        offset,
                        &[([4.9, 0.0, 5.0], IN), ([5.1, 0.0, 5.0], OUT)],
                        "cylinder",
                    );
                    check(
                        &topo,
                        cone,
                        s,
                        offset,
                        &[([3.9, 0.0, 5.0], IN), ([4.1, 0.0, 5.0], OUT)],
                        "frustum",
                    );
                }
            }
        }
    }
}

/// A box in the chamfer's gap, `[4.2, 4.6] × [−0.2, 0.2] × [11, 11.6]`, lies
/// outside the chamfered cylinder: the cone's radius is at most 4 there, the
/// box's least radius 4.2. The pipe model read the whole box Inside the body,
/// so the fuse dropped it; the fused volume is the sum of the two.
#[test]
fn fusing_a_box_in_the_chamfer_gap_keeps_it() {
    let body_volume = 250.0 * PI + 98.0 * PI / 3.0;
    for s in SCALES {
        let mut topo = Topology::new();
        let solid = chamfered_cylinder(&mut topo, s);
        let tool = make_box(&mut topo, 0.4 * s, 0.4 * s, 0.6 * s).unwrap();
        translate(&mut topo, tool, [4.2 * s, -0.2 * s, 11.0 * s]);
        let fused = boolean(&mut topo, BooleanOp::Fuse, solid, tool).unwrap();
        let volume = solid_volume(&topo, fused, 1e-3 * s).unwrap() / s.powi(3);
        let want = body_volume + 0.4 * 0.4 * 0.6;
        assert!(
            (volume - want).abs() < 1e-6 * want,
            "scale {s}: fused volume {volume}, expected {want}"
        );
    }
}
