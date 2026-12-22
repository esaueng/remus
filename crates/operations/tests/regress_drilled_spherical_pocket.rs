//! A drill starting inside a ball and below the stock must not add a
//! spherical cap where the drill's base plane cuts the untrimmed ball.
#![allow(clippy::unwrap_used)]

use remus_math::{
    context::{FallbackPolicy, OperationContext},
    mat::Mat4,
    quadrature::gauss_legendre_points,
};
use remus_operations::{
    boolean::{BooleanOp, BooleanQuality, boolean_with_context},
    measure::{mass_properties, solid_volume},
    primitives::{make_box, make_cylinder, make_sphere},
    transform::transform_solid,
    validate::validate_solid,
};
use remus_topology::{Topology, explorer::solid_vertices, solid::SolidId};
use std::f64::consts::PI;

const BALL: f64 = 2.0;
const HEIGHT: f64 = 0.7;
const LENGTH: f64 = 4.5;

// Integrate columns parallel to the drill. Its entire lower disc is inside
// the ball and the other end clears it. Only the lengths beyond the upper
// sphere root remove material in addition to the spherical pocket.
fn drilled_volume(radius: f64, cosine: f64) -> f64 {
    let along = (1.0 + HEIGHT) * cosine;
    let offset = (1.0 + HEIGHT) * (1.0 - cosine * cosine).sqrt();
    assert!(along.hypot(offset + radius) < BALL && along + BALL < LENGTH);
    let mut drill = 0.0;
    for angle in gauss_legendre_points(20) {
        let cos = (PI * (1.0 + angle.x)).cos();
        for radial in gauss_legendre_points(20) {
            let rho = radius * (1.0 + radial.x) / 2.0;
            let d2 = offset * offset + rho * rho - 2.0 * offset * rho * cos;
            let length = LENGTH - along - (BALL * BALL - d2).sqrt();
            drill += angle.w * radial.w * rho * length;
        }
    }
    let pocket = PI * (BALL + HEIGHT).powi(2) * (2.0 * BALL - HEIGHT) / 3.0;
    pocket + drill * PI * radius / 2.0
}

fn cut(topo: &mut Topology, stock: SolidId, tool: SolidId) -> SolidId {
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let result = boolean_with_context(topo, BooleanOp::Cut, stock, tool, &context).unwrap();
    assert!(matches!(result.quality, BooleanQuality::Exact));
    assert!(validate_solid(topo, result.solid).unwrap().is_valid());
    result.solid
}

#[test]
fn blind_drill_exits_through_the_pocket_wall() {
    for (radius, ax, ay) in [(0.9, -0.01, -0.04), (0.95, 0.03, 0.04), (0.85, 0.0, 0.0)] {
        let mut topo = Topology::new();
        let stock = make_box(&mut topo, 12.0, 12.0, 12.0).unwrap();
        let ball = make_sphere(&mut topo, BALL, 32).unwrap();
        transform_solid(&mut topo, ball, &Mat4::translation(6.0, 6.0, HEIGHT)).unwrap();
        let pocket = cut(&mut topo, stock, ball);
        let drill = make_cylinder(&mut topo, radius, LENGTH).unwrap();
        let pose = Mat4::translation(6.0, 6.0, -1.0) * Mat4::rotation_x(ax) * Mat4::rotation_y(ay);
        transform_solid(&mut topo, drill, &pose).unwrap();
        let result = cut(&mut topo, pocket, drill);
        let removed = drilled_volume(radius, ax.cos() * ay.cos());
        for volume in [
            solid_volume(&topo, result, 0.05).unwrap(),
            mass_properties(&topo, result).unwrap().mass,
        ] {
            let got = 12_f64.powi(3) - volume;
            assert!(
                (got - removed).abs() < 1e-7 * removed,
                "{radius} {ax} {ay}: {got} vs {removed}"
            );
        }
        for vertex in solid_vertices(&topo, result).unwrap() {
            assert!(topo.vertex(vertex).unwrap().point().z() >= -1e-7);
        }
    }
}

// The lower root is just beyond the finite side wall, inside the box
// padding used by the broad phase. Only the upper root cuts the stock.
fn check_rim(gap: f64, scale: f64, placement: Mat4, tilt: f64) {
    use remus_check::classify::{
        ClassifyOptions,
        PointClassification::{Inside, Outside},
        classify_point,
    };
    use remus_math::vec::Point3;

    // Set the farthest point of the starting rim exactly gap inside
    // the ball. Gaps are model lengths, independent of part scale.
    let along = (1.0 + HEIGHT) * tilt.cos();
    let offset = (1.0 + HEIGHT) * tilt.sin().abs();
    let radius = ((BALL - gap / scale).powi(2) - along * along).sqrt() - offset;
    let mut topo = Topology::new();
    let stock = make_box(&mut topo, 12.0 * scale, 12.0 * scale, 12.0 * scale).unwrap();
    let ball = make_sphere(&mut topo, BALL * scale, 32).unwrap();
    let at = |z| placement * Mat4::translation(6.0 * scale, 6.0 * scale, z * scale);
    transform_solid(&mut topo, stock, &placement).unwrap();
    transform_solid(&mut topo, ball, &at(HEIGHT)).unwrap();
    let pocket = cut(&mut topo, stock, ball);
    let drill = make_cylinder(&mut topo, radius * scale, LENGTH * scale).unwrap();
    transform_solid(&mut topo, drill, &(at(-1.0) * Mat4::rotation_x(tilt))).unwrap();

    let remaining = 12_f64.powi(3) - drilled_volume(radius, tilt.cos());
    let union = remaining + PI * radius.powi(2) * LENGTH;
    for fallback in [
        FallbackPolicy::ExactOnly,
        FallbackPolicy::AllowApproximate {
            budget: 0.01 * scale,
        },
    ] {
        let context = OperationContext::new().with_fallback(fallback);
        for (op, a, b, expected, in_drill) in [
            (BooleanOp::Cut, pocket, drill, remaining, Outside),
            (BooleanOp::Fuse, pocket, drill, union, Inside),
            (BooleanOp::Fuse, drill, pocket, union, Inside),
        ] {
            let mut t = topo.clone();
            let result = boolean_with_context(&mut t, op, a, b, &context).unwrap();
            let solid = result.solid;
            assert!(matches!(result.quality, BooleanQuality::Exact));
            assert!(validate_solid(&t, solid).unwrap().is_valid());
            for volume in [
                solid_volume(&t, solid, 0.05 * scale).unwrap(),
                mass_properties(&t, solid).unwrap().mass,
            ] {
                let actual = volume / scale.powi(3);
                assert!(
                    (actual - expected).abs() < 1e-6,
                    "{op:?} gap {gap} scale {scale} tilt {tilt}: {actual} vs {expected}"
                );
            }
            for (x, z, material) in [
                (6.0, -0.5, in_drill),
                (6.0, 3.0, in_drill),
                (7.5, 0.7, Outside),
                (6.0, 4.0, Inside),
            ] {
                let point = placement.mul_point(Point3::new(x * scale, 6.0 * scale, z * scale));
                assert_eq!(
                    classify_point(&t, solid, point, &ClassifyOptions::default()).unwrap(),
                    material,
                    "{op:?} gap {gap} scale {scale} x {x} z {z}"
                );
            }
        }
    }
}

#[test]
fn near_rim_clearance_keeps_only_the_upper_section() {
    for gap in [
        2.01e-7, 2.1e-7, 2.5e-7, 3e-7, 4e-7, 6e-7, 8e-7, 9e-7, 1e-6, 1.1e-6,
    ] {
        check_rim(gap, 1.0, Mat4::identity(), 0.0);
    }
}

#[test]
fn near_rim_clearance_in_other_frames() {
    // Both hemisphere boxes contain the upper parallel in this frame.
    let placement = Mat4::rotation_x(0.7) * Mat4::rotation_z(1.1);
    for scale in [0.01, 1.0, 100.0] {
        for gap in [3e-7, 1e-3] {
            check_rim(gap, scale, placement, 0.0);
        }
    }
    check_rim(
        3e-7,
        1.0,
        Mat4::rotation_y(0.7) * Mat4::rotation_x(1.1),
        0.0,
    );
    for scale in [0.01, 100.0] {
        check_rim(3e-7, scale, Mat4::rotation_x(PI / 2.0), 0.0);
    }
    for tilt in [1e-8, 1e-7, 1e-3] {
        check_rim(3e-7, 1.0, Mat4::identity(), tilt);
    }
}

#[derive(Clone, Copy)]
enum PocketTrim {
    Rewound { pocket: bool, tool: bool },
    AcrossEquator,
    AnnularCap,
}

fn check_trimmed_fuse(trim: PocketTrim) {
    use remus_io::arena_io::serialize_solids;
    use remus_topology::explorer::solid_faces;

    let root = |gap: f64| ((BALL - gap).powi(2) - (HEIGHT + 1.0).powi(2)).sqrt();
    // Heights relative to the ball centre. The base is just above the
    // lower intersection and the far end clears the ball.
    let (radius, base, equator) = match trim {
        PocketTrim::Rewound { .. } => (root(1e-3), -1.7, 0.0),
        PocketTrim::AcrossEquator => (
            1.9,
            -(BALL * BALL - 1.9_f64.powi(2)).sqrt() + 1e-4,
            PI / 2.0,
        ),
        PocketTrim::AnnularCap => (root(3e-7), -1.7, 0.0),
    };
    let tube = matches!(trim, PocketTrim::AnnularCap);
    let frame = if tube {
        Mat4::identity()
    } else {
        Mat4::rotation_x(0.7) * Mat4::rotation_z(1.1)
    };
    let mut topo = Topology::new();
    let stock = make_box(&mut topo, 12.0, 12.0, 12.0).unwrap();
    let ball = make_sphere(&mut topo, BALL, 32).unwrap();
    let at = |z| Mat4::translation(6.0, 6.0, z);
    transform_solid(&mut topo, ball, &(at(HEIGHT) * Mat4::rotation_y(equator))).unwrap();
    let length = 2.8 - base;
    let outer = 2.5_f64;
    let tool = make_cylinder(&mut topo, if tube { outer } else { radius }, length).unwrap();
    transform_solid(&mut topo, tool, &at(HEIGHT + base)).unwrap();
    let tool = if tube {
        let bore = make_cylinder(&mut topo, radius, length + 2.0).unwrap();
        transform_solid(&mut topo, bore, &at(HEIGHT + base - 1.0)).unwrap();
        cut(&mut topo, tool, bore)
    } else {
        tool
    };
    for solid in [stock, ball, tool] {
        transform_solid(&mut topo, solid, &frame).unwrap();
    }
    let pocket = cut(&mut topo, stock, ball);
    if let PocketTrim::Rewound {
        pocket: first,
        tool: second,
    } = trim
    {
        for (solid, rewind) in [(pocket, first), (tool, second)] {
            if rewind {
                let faces = solid_faces(&topo, solid).unwrap();
                topo.reverse_face_boundaries(&faces).unwrap();
            }
        }
    }
    assert!(validate_solid(&topo, pocket).unwrap().is_valid());
    assert!(validate_solid(&topo, tool).unwrap().is_valid());

    // In units of pi, integrate the pocket slices filled by the tool.
    // Up to the upper root a drill fills its disc, above it the entire
    // slice. A tube fills the complement inside the pocket.
    let primitive = |z: f64| BALL * BALL * z - z.powi(3) / 3.0;
    let void = primitive(BALL) - primitive(-HEIGHT);
    let height = (BALL * BALL - radius * radius).sqrt();
    let fill = radius * radius * (height - base.max(-HEIGHT)) + primitive(BALL) - primitive(height);
    let below = (-HEIGHT - base).max(0.0);
    let missing = if tube {
        fill - below * (outer * outer - radius * radius)
    } else {
        void - fill - below * radius * radius
    };
    if tube {
        // On the intact ball the annulus actually cuts the sphere.
        // Below its base the whole slice survives, then just the bore
        // up to the upper root, then the entire top cap.
        let mut t = topo.clone();
        let remainder = cut(&mut t, ball, tool);
        let volume = PI
            * (primitive(base) - primitive(-BALL)
                + radius * radius * (height - base)
                + primitive(BALL)
                - primitive(height));
        assert!((mass_properties(&t, remainder).unwrap().mass - volume).abs() < 2e-6);
    }
    let expected = 12_f64.powi(3) - PI * missing;
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let before = serialize_solids(&topo, &[pocket, tool]).unwrap();
    for (a, b) in [(pocket, tool), (tool, pocket)] {
        let mut t = topo.clone();
        match boolean_with_context(&mut t, BooleanOp::Fuse, a, b, &context) {
            Err(remus_operations::OperationsError::ExactOnlyUnattainable { .. }) => {
                assert_eq!(serialize_solids(&t, &[pocket, tool]).unwrap(), before);
            }
            result => {
                let result = result.unwrap();
                assert!(matches!(result.quality, BooleanQuality::Exact));
                let actual = mass_properties(&t, result.solid).unwrap().mass;
                assert!((actual - expected).abs() < 2e-6, "{actual} vs {expected}");
                assert!(validate_solid(&t, result.solid).unwrap().is_valid());
            }
        }
    }
}

#[test]
fn fuse_rewound_pocket_or_drill() {
    for (pocket, tool) in [(true, false), (false, true), (true, true)] {
        check_trimmed_fuse(PocketTrim::Rewound { pocket, tool });
    }
}

#[test]
fn fuse_section_across_equator() {
    check_trimmed_fuse(PocketTrim::AcrossEquator);
}

#[test]
fn fuse_annular_cap() {
    check_trimmed_fuse(PocketTrim::AnnularCap);
}

// End offsets are positive past the corresponding spherical parallel.
// The lower one is below the stock. The upper one can remove a thin
// annulus with area pi * (z² - h²) at height z above the ball centre.
fn finite_drill(scale: f64, frame: Mat4, lower: f64, upper: f64) {
    use remus_io::arena_io::serialize_solids;

    let radius = 1.5_f64;
    let h = (BALL.powi(2) - radius.powi(2)).sqrt();
    let side = 12.0 * scale;
    let mut topo = Topology::new();
    let stock = make_box(&mut topo, side, side, side).unwrap();
    let ball = make_sphere(&mut topo, BALL * scale, 32).unwrap();
    let length = (h + lower) + (h + upper);
    let drill = make_cylinder(&mut topo, radius * scale, length * scale).unwrap();
    let at = |z| frame * Mat4::translation(6.0 * scale, 6.0 * scale, z * scale);
    transform_solid(&mut topo, stock, &frame).unwrap();
    transform_solid(&mut topo, ball, &at(HEIGHT)).unwrap();
    transform_solid(&mut topo, drill, &at(HEIGHT - (h + lower))).unwrap();
    let pocket = cut(&mut topo, stock, ball);
    let stock_volume = 12_f64.powi(3) - PI * (BALL + HEIGHT).powi(2) * (2.0 * BALL - HEIGHT) / 3.0;
    let drill_volume = PI * radius.powi(2) * length;
    let excess = upper.max(0.0);
    let common = PI * excess.powi(2) * (h + excess / 3.0);
    let union = stock_volume + drill_volume - common;
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let before = serialize_solids(&topo, &[pocket, drill]).unwrap();
    for (op, a, b, expected) in [
        (BooleanOp::Cut, pocket, drill, stock_volume - common),
        (BooleanOp::Cut, drill, pocket, drill_volume - common),
        (BooleanOp::Fuse, pocket, drill, union),
        (BooleanOp::Fuse, drill, pocket, union),
    ] {
        let mut t = topo.clone();
        let result = boolean_with_context(&mut t, op, a, b, &context);
        if let Err(remus_operations::OperationsError::ExactOnlyUnattainable { .. }) = result {
            assert!(
                !matches!(op, BooleanOp::Cut) || lower > 0.0 || upper > 0.0,
                "contained cut refused at scale {scale}"
            );
            assert_eq!(serialize_solids(&t, &[pocket, drill]).unwrap(), before);
            continue;
        }
        let result = result.unwrap();
        assert!(matches!(result.quality, BooleanQuality::Exact));
        let actual = mass_properties(&t, result.solid).unwrap().mass / scale.powi(3);
        assert!(
            (actual - expected).abs() < 2e-6,
            "{op:?} at {scale}, ends {lower}, {upper}: {actual} vs {expected}"
        );
        assert!(validate_solid(&t, result.solid).unwrap().is_valid());
        if matches!(op, BooleanOp::Cut) && lower < 0.0 && upper < 0.0 {
            assert_eq!(
                remus_topology::explorer::solid_entity_counts(&t, result.solid).unwrap(),
                remus_topology::explorer::solid_entity_counts(&topo, a).unwrap()
            );
            if a == pocket {
                assert!(
                    serialize_solids(&t, &[result.solid]).unwrap()
                        == serialize_solids(&topo, &[pocket]).unwrap(),
                    "contained drill changed the pocket at scale {scale}"
                );
            }
        }
    }
}

#[test]
fn finite_drill_across_both_spherical_parallels() {
    let rotated = Mat4::rotation_x(0.7) * Mat4::rotation_z(1.1);
    for (scale, frame) in [
        (1.0, Mat4::identity()),
        (1.0, rotated),
        (10.0, Mat4::translation(-23.0, -12.0, 13.0)),
    ] {
        for lower in [-1e-6, 0.0, 1e-6] {
            for upper in [-1e-6, 0.0, 1e-6] {
                finite_drill(scale, frame, lower, upper);
            }
        }
    }
}

fn exact_volume(topo: &Topology, op: BooleanOp, a: SolidId, b: SolidId, expected: f64) {
    let mut t = topo.clone();
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    let result = boolean_with_context(&mut t, op, a, b, &context).unwrap();
    assert!(matches!(result.quality, BooleanQuality::Exact));
    assert!(validate_solid(&t, result.solid).unwrap().is_valid());
    let actual = mass_properties(&t, result.solid).unwrap().mass;
    assert!(
        (actual - expected).abs() < 2e-6,
        "{op:?} {actual} vs {expected}"
    );
}

#[test]
fn parallel_crossing_a_seam_or_exiting_an_opening() {
    let r = 1.5_f64;
    let h = (BALL.powi(2) - r.powi(2)).sqrt();
    for (tilt, two_openings, lo, hi) in [
        (1.1, false, -1.2, 2.5),
        (0.0, false, -h, 2.5),
        (0.0, true, -1.2, 2.5),
        (0.0, true, -2.5, 1.2),
        (0.7, false, -1.5, 1.2),
        (1.1, true, -1.2, 2.5),
    ] {
        let mut topo = Topology::new();
        let at = |z| Mat4::translation(6.0, 6.0, z);
        let height = if two_openings { 2.0 } else { 12.0 };
        let stock = make_box(&mut topo, 12.0, 12.0, height).unwrap();
        transform_solid(&mut topo, stock, &Mat4::translation(0.0, 0.0, -HEIGHT)).unwrap();
        let ball = make_sphere(&mut topo, BALL, 32).unwrap();
        transform_solid(&mut topo, ball, &(at(0.0) * Mat4::rotation_y(tilt))).unwrap();
        let pocket = cut(&mut topo, stock, ball);
        let drill = make_cylinder(&mut topo, r, hi - lo).unwrap();
        transform_solid(&mut topo, drill, &at(lo)).unwrap();
        let volume = PI * r * r * (hi - lo);
        // Only the tall stock reaches the upper parallel. Above it
        // the drill removes its full disc less the spherical cap.
        let cap = |s: f64| PI * s * s * (BALL - s / 3.0);
        let common = if !two_openings && hi > h {
            PI * r * r * (hi - h) - cap(BALL - h)
        } else {
            0.0
        };
        exact_volume(&topo, BooleanOp::Cut, drill, pocket, volume - common);
        let pocket_volume =
            144.0 * height - cap(BALL + HEIGHT) + cap((BALL + HEIGHT - height).max(0.0));
        if two_openings || tilt == 0.0 || common == 0.0 {
            exact_volume(&topo, BooleanOp::Cut, pocket, drill, pocket_volume - common);
        }
        for (a, b) in [(pocket, drill), (drill, pocket)] {
            if common > 0.0 {
                exact_volume(&topo, BooleanOp::Intersect, a, b, common);
            }
            if two_openings || tilt == 0.0 || common == 0.0 {
                exact_volume(
                    &topo,
                    BooleanOp::Fuse,
                    a,
                    b,
                    pocket_volume + volume - common,
                );
            }
        }
    }
}

#[test]
fn wide_cylinder_inside_an_intact_ball() {
    check_inside_ball(1.999, 0.001);
}

#[test]
fn narrow_cylinder_just_inside_both_poles() {
    check_inside_ball(0.4, 3e-7);
}

fn check_inside_ball(r: f64, clearance: f64) {
    let mut topo = Topology::new();
    let half = (BALL.powi(2) - r.powi(2)).sqrt() - clearance;
    let sphere = make_sphere(&mut topo, BALL, 32).unwrap();
    let drill = make_cylinder(&mut topo, r, 2.0 * half).unwrap();
    for (id, z) in [(sphere, 0.0), (drill, -half)] {
        transform_solid(&mut topo, id, &Mat4::translation(6.0, 6.0, z)).unwrap();
    }
    let ball = 4.0 * PI * BALL.powi(3) / 3.0;
    let cylinder = 2.0 * PI * r * r * half;
    exact_volume(&topo, BooleanOp::Cut, sphere, drill, ball - cylinder);
    for (a, b) in [(sphere, drill), (drill, sphere)] {
        exact_volume(&topo, BooleanOp::Fuse, a, b, ball);
        exact_volume(&topo, BooleanOp::Intersect, a, b, cylinder);
    }
}

#[test]
fn annular_drill_inside_a_through_pocket() {
    let mut topo = Topology::new();
    let stock = make_box(&mut topo, 12.0, 12.0, 2.0).unwrap();
    transform_solid(&mut topo, stock, &Mat4::translation(0.0, 0.0, -HEIGHT)).unwrap();
    let ball = make_sphere(&mut topo, BALL, 32).unwrap();
    let outer = make_cylinder(&mut topo, 1.5, 2.4).unwrap();
    let inner = make_cylinder(&mut topo, 0.825, 4.4).unwrap();
    for (id, z) in [(ball, 0.0), (outer, -1.2), (inner, -2.2)] {
        transform_solid(&mut topo, id, &Mat4::translation(6.0, 6.0, z)).unwrap();
    }
    let pocket = cut(&mut topo, stock, ball);
    let tube = cut(&mut topo, outer, inner);
    let slice = |z: f64| PI * z * (BALL * BALL - z * z / 3.0);
    let volume = 288.0 - slice(2.0 - HEIGHT) + slice(-HEIGHT);
    exact_volume(&topo, BooleanOp::Cut, pocket, tube, volume);
    let union = volume + PI * (1.5_f64.powi(2) - 0.825_f64.powi(2)) * 2.4;
    for (a, b) in [(pocket, tube), (tube, pocket)] {
        exact_volume(&topo, BooleanOp::Fuse, a, b, union);
    }
}

#[test]
fn contacting_rim_on_a_rotated_pocket() {
    check_pocket_rim(0.3, 1.999, 0.);
}

#[test]
fn nested_rims_on_one_hemisphere() {
    check_pocket_rim(0., 1.99, 0.);
    check_pocket_rim(0., 1.99, 1e-6);
}

fn check_pocket_rim(angle: f64, radius: f64, clearance: f64) {
    use remus_check::classify::{
        PointClassification::{Inside, Outside},
        classify_point,
    };
    use remus_math::vec::Point3;

    let mut topo = Topology::new();
    let h = (BALL.powi(2) - radius.powi(2)).sqrt();
    let at = |z| Mat4::translation(6.0, 6.0, z);
    let stock = make_box(&mut topo, 12., 12., 12. + HEIGHT).unwrap();
    transform_solid(&mut topo, stock, &Mat4::translation(0., 0., -HEIGHT)).unwrap();
    let sphere = make_sphere(&mut topo, BALL, 32).unwrap();
    transform_solid(&mut topo, sphere, &(at(0.) * Mat4::rotation_y(angle))).unwrap();
    let pocket = cut(&mut topo, stock, sphere);
    let drill = make_cylinder(&mut topo, radius, 2.5 + h - clearance).unwrap();
    transform_solid(&mut topo, drill, &at(-h + clearance)).unwrap();
    let cap = |s: f64| PI * s * s * (BALL - s / 3.);
    let stock_volume = 144. * (12. + HEIGHT) - cap(BALL + HEIGHT);
    let removed = PI * radius.powi(2) * (2.5 - h) - cap(BALL - h);
    let union = stock_volume - removed + PI * radius.powi(2) * (2.5 + h - clearance);
    let context = OperationContext::new().with_fallback(FallbackPolicy::ExactOnly);
    for (op, expected, material) in [
        (BooleanOp::Cut, stock_volume - removed, Outside),
        (BooleanOp::Fuse, union, Inside),
    ] {
        let mut t = topo.clone();
        let result = boolean_with_context(&mut t, op, pocket, drill, &context);
        if let Err(remus_operations::OperationsError::ExactOnlyUnattainable { .. }) = result {
            continue;
        }
        let result = result.unwrap();
        assert!(matches!(result.quality, BooleanQuality::Exact));
        assert!(validate_solid(&t, result.solid).unwrap().is_valid());
        let point = Point3::new(7.9, 6., 1.);
        assert_eq!(
            classify_point(
                &t,
                result.solid,
                point,
                &remus_check::classify::ClassifyOptions::default()
            )
            .unwrap(),
            material
        );
        let mass = mass_properties(&t, result.solid).unwrap().mass;
        assert!(
            (mass - expected).abs() < 2e-6,
            "{op:?} {mass} vs {expected}"
        );
    }
}
