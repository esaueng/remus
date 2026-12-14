//! Booleans on a cylinder stretched into an elliptic wall (#2091).
//!
//! A cylinder converted to B-splines (`convert_to_bspline`, the route the
//! transform's own refusal of skewed circle images names) and carried
//! through a non-uniform scale keeps the converted cylinder wall's NURBS
//! fingerprint: the matrix maps its exact rational net pole for pole. Stretched along the bisector of the
//! cylinder frame's x and y axes, the four cardinal poles stay at one
//! distance from the centre, and the boolean engine used to recognise the
//! ellipse as a circular cylinder of radius `√((1 + s²) / 2)`: a tool
//! outside the ellipse but inside that circle was taken for material, so an
//! exact-only fuse dropped it and an exact-only intersection returned it
//! whole. Under the exact-only policy every boolean must now be right or
//! refuse, never wrong, at three scales and two placements.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::FRAC_1_SQRT_2;

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, boolean_with_context};
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::heal::convert_to_bspline;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::face::FaceSurface;
use remus_topology::solid::SolidId;

const STRETCH: f64 = 2.0;
const HEIGHT: f64 = 3.0;

/// A scale of `s` along the unit vector `d` (`I + (s − 1) d dᵀ`).
fn stretch_along(d: Vec3, s: f64) -> Mat4 {
    let k = s - 1.0;
    let (x, y, z) = (d.x(), d.y(), d.z());
    Mat4([
        [1.0 + k * x * x, k * x * y, k * x * z, 0.0],
        [k * y * x, 1.0 + k * y * y, k * y * z, 0.0],
        [k * z * x, k * z * y, 1.0 + k * z * z, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ])
}

/// The cylinder wall's frame directions (stored on its carrier).
fn wall_frame(topo: &Topology, solid: SolidId) -> (Vec3, Vec3) {
    for fid in remus_topology::explorer::solid_faces(topo, solid).unwrap() {
        if let FaceSurface::Cylinder(cyl) = topo.face(fid).unwrap().surface() {
            return (cyl.x_axis(), cyl.y_axis());
        }
    }
    panic!("make_cylinder has a cylindrical wall");
}

struct Case {
    topo: Topology,
    blank: SolidId,
    /// Unit direction of the ellipse's long semi-axis (`STRETCH`).
    long: Vec3,
    /// Unit direction of its short semi-axis (1).
    short: Vec3,
    placement: Mat4,
}

/// A unit cylinder of height `HEIGHT` stretched by `STRETCH` along the
/// bisector of its frame's x and y axes, then scaled by `scale` and placed.
fn elliptic_blank(scale: f64, placed: bool) -> Case {
    let mut topo = Topology::new();
    let blank = make_cylinder(&mut topo, 1.0, HEIGHT).unwrap();
    let (x, y) = wall_frame(&topo, blank);
    let long = (x + y) * FRAC_1_SQRT_2;
    let short = Vec3::new(0.0, 0.0, 1.0).cross(long);
    convert_to_bspline(&mut topo, blank).unwrap();
    transform_solid(&mut topo, blank, &stretch_along(long, STRETCH)).unwrap();
    let placement = if placed {
        Mat4::translation(1e3, -2e3, 500.0) * Mat4::rotation_x(0.6) * Mat4::rotation_z(-0.3)
    } else {
        Mat4::identity()
    } * Mat4::scale(scale, scale, scale);
    transform_solid(&mut topo, blank, &placement).unwrap();
    Case {
        topo,
        blank,
        long,
        short,
        placement,
    }
}

impl Case {
    /// The point `a·long + b·short + z·axis` of the unplaced body, placed.
    fn at(&self, a: f64, b: f64, z: f64) -> Point3 {
        let p = Point3::new(0.0, 0.0, z) + self.long * a + self.short * b;
        self.placement.mul_point(p)
    }

    /// A `0.2 × 0.2 × 1` box centred at `(a, b, 1.5)`, square to the axes.
    fn tool(&mut self, a: f64, b: f64) -> SolidId {
        let tool = make_box(&mut self.topo, 0.2, 0.2, 1.0).unwrap();
        let angle = self.long.y().atan2(self.long.x());
        let centre = Point3::new(0.0, 0.0, 0.0) + self.long * a + self.short * b;
        let frame = Mat4::translation(centre.x(), centre.y(), 1.0)
            * Mat4::rotation_z(angle)
            * Mat4::translation(-0.1, -0.1, 0.0);
        transform_solid(&mut self.topo, tool, &(self.placement * frame)).unwrap();
        tool
    }
}

fn exact() -> OperationContext {
    OperationContext::new().with_fallback(FallbackPolicy::ExactOnly)
}

/// Scale and placement of each case. A tool inside the ellipse is refused
/// by the exact engine everywhere today (on `main` too); the cases hold it
/// to never being answered wrong. Scale `1e-2` placed far from the
/// origin is left out: there even a tool nowhere near the wall loses two
/// thirds of the blank, on `main` too, which is not this recognition.
const CASES: [(f64, bool); 5] = [
    (1e-2, false),
    (1.0, false),
    (1.0, true),
    (1e2, false),
    (1e2, true),
];

const TOOL_VOLUME: f64 = 0.2 * 0.2 * 1.0;

/// Run `op` on the stretched blank and a tool centred at `(a, b)` (in the
/// blank's material when `tool_in_material`), and hold an accepted result
/// to `expected` of the blank's measured volume (in units of the unscaled
/// body, `None` for no material), or accept a typed exact-only refusal.
/// At least `min_exact` of the cases must be answered exactly.
fn exact_or_refused(
    op: BooleanOp,
    (a, b): (f64, f64),
    tool_in_material: bool,
    min_exact: usize,
    expected: impl Fn(f64) -> Option<f64>,
) {
    let mut exact_answers = 0;
    for (scale, placed) in CASES {
        let mut case = elliptic_blank(scale, placed);
        let cube = scale.powi(3);
        let blank = solid_volume(&case.topo, case.blank, 1e-3 * scale).unwrap() / cube;
        let tool = case.tool(a, b);
        let label = format!("{op:?} tool ({a}, {b}) scale {scale} placed {placed}");
        let result = boolean_with_context(&mut case.topo, op, case.blank, tool, &exact());
        let solid = match result {
            Ok(result) => result.solid,
            Err(OperationsError::ExactOnlyUnattainable) => continue,
            Err(e) => panic!("{label}: {e:?}"),
        };
        // The blank's own measured volume carries the measurement's bias
        // (a few 1e-5 of it); the tool is 2e-3 of it.
        let slack = 1e-4 * blank;
        let volume = solid_volume(&case.topo, solid, 1e-3 * scale).unwrap_or(0.0) / cube;
        match expected(blank) {
            Some(expected) => assert!(
                (volume - expected).abs() <= slack,
                "{label}: volume {volume}, expected {expected}"
            ),
            None => assert!(
                volume.abs() <= slack,
                "{label}: no material expected, volume {volume}"
            ),
        }
        let probe = case.at(a, b, 1.5);
        let class = classify_point(&case.topo, solid, probe, 1e-3 * scale, 1e-7 * scale).unwrap();
        let inside = match op {
            BooleanOp::Cut => false,
            BooleanOp::Fuse => true,
            BooleanOp::Intersect => tool_in_material,
        };
        assert_eq!(
            class == PointClassification::Inside,
            inside,
            "{label}: tool centre classified {class:?}"
        );
        exact_answers += 1;
    }
    assert!(
        exact_answers >= min_exact,
        "{op:?} tool ({a}, {b}): {exact_answers} exact answers, expected at least {min_exact}"
    );
}

/// A box at 1.2..1.4 along the short semi-axis lies outside the ellipse
/// (which ends at 1) and inside the false circle of radius 1.58: air.
const AIR: (f64, f64) = (0.0, 1.3);

/// A box at 1.7..1.9 along the long semi-axis lies inside the ellipse
/// (which reaches 1.99 at its far corners) and outside the false circle.
const MATERIAL: (f64, f64) = (1.8, 0.0);

#[test]
fn cut_by_a_tool_outside_the_ellipse_keeps_the_blank() {
    exact_or_refused(BooleanOp::Cut, AIR, false, 4, Some);
}

#[test]
fn fuse_with_a_tool_outside_the_ellipse_keeps_the_tool() {
    exact_or_refused(BooleanOp::Fuse, AIR, false, 3, |blank| {
        Some(blank + TOOL_VOLUME)
    });
}

#[test]
fn intersection_with_a_tool_outside_the_ellipse_is_empty() {
    exact_or_refused(BooleanOp::Intersect, AIR, false, 0, |_| None);
}

#[test]
fn cut_by_a_tool_inside_the_ellipse_removes_it() {
    exact_or_refused(BooleanOp::Cut, MATERIAL, true, 0, |blank| {
        Some(blank - TOOL_VOLUME)
    });
}

#[test]
fn fuse_with_a_tool_inside_the_ellipse_keeps_the_blank() {
    exact_or_refused(BooleanOp::Fuse, MATERIAL, true, 0, Some);
}

#[test]
fn intersection_with_a_tool_inside_the_ellipse_is_the_tool() {
    exact_or_refused(BooleanOp::Intersect, MATERIAL, true, 0, |_| {
        Some(TOOL_VOLUME)
    });
}
