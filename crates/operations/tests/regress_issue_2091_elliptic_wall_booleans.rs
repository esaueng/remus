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
//!
//! The review of #2366 added a true wall the certificate must keep: a
//! converted cylinder far wider than tall, placed far from the origin,
//! halved by a slab across its axis.
//!
//! `solid_volume` declines a NURBS face closed in `u` on a range other than
//! `2π` with an edge crossing the parameter seam (the slab's halved wall);
//! the re-check of #2366 added the faces it must keep reading exactly: a
//! sheared sweep and a spring whose closed direction is rescaled to a unit
//! range, both whole bands whose seam lies on the carrier's own.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::FRAC_1_SQRT_2;

use remus_math::context::{FallbackPolicy, OperationContext};
use remus_math::mat::Mat4;
use remus_math::nurbs::surface::NurbsSurface;
use remus_math::vec::{Point3, Vec3};
use remus_operations::OperationsError;
use remus_operations::boolean::{BooleanOp, BooleanQuality, boolean_with_context};
use remus_operations::classify::{PointClassification, classify_point};
use remus_operations::exact_sweep::sweep_exact;
use remus_operations::heal::convert_to_bspline;
use remus_operations::helix::helical_sweep_in_place;
use remus_operations::measure::solid_volume;
use remus_operations::primitives::{make_box, make_cylinder};
use remus_operations::tessellate::{is_watertight, tessellate_solid};
use remus_operations::transform::transform_solid;
use remus_topology::Topology;
use remus_topology::builder::{make_circle_edge, make_line_edge};
use remus_topology::explorer::solid_faces;
use remus_topology::face::{Face, FaceId, FaceSurface};
use remus_topology::solid::SolidId;
use remus_topology::wire::{OrientedEdge, Wire};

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
    /// The volume of `solid` carried back to the unplaced, unscaled body:
    /// a second reading, independent of where the case is placed.
    fn unplaced_volume(&mut self, solid: SolidId) -> f64 {
        let back = self.placement.inverse().unwrap();
        transform_solid(&mut self.topo, solid, &back).unwrap();
        solid_volume(&self.topo, solid, 1e-3).unwrap_or(0.0)
    }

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
/// to never being answered wrong.
const CASES: [(f64, bool); 6] = [
    (1e-2, false),
    (1e-2, true),
    (1.0, false),
    (1.0, true),
    (1e2, false),
    (1e2, true),
];

const TOOL_VOLUME: f64 = 0.2 * 0.2 * 1.0;

/// The stretched blank's volume in closed form: an elliptic cylinder of
/// semi-axes `STRETCH` and 1, `HEIGHT` tall.
const BLANK_VOLUME: f64 = std::f64::consts::PI * STRETCH * HEIGHT;

/// Run `op` on the stretched blank and a tool centred at `(a, b)` (in the
/// blank's material when `tool_in_material`), and hold an accepted result
/// to `expected` (in units of the unscaled body, `None` for no material),
/// measured by `solid_volume` where the result stands and again carried
/// back to the unscaled body, or accept a typed exact-only refusal. At
/// least `min_exact` of the cases must be answered exactly.
fn exact_or_refused(
    op: BooleanOp,
    (a, b): (f64, f64),
    tool_in_material: bool,
    min_exact: usize,
    expected: Option<f64>,
) {
    // The measurement of the converted wall carries a bias of a few 1e-5 of
    // the blank; the tool is 2e-3 of it.
    let slack = 1e-4 * BLANK_VOLUME;
    let mut exact_answers = 0;
    for (scale, placed) in CASES {
        let mut case = elliptic_blank(scale, placed);
        let cube = scale.powi(3);
        let label = format!("{op:?} tool ({a}, {b}) scale {scale} placed {placed}");
        let blank = solid_volume(&case.topo, case.blank, 1e-3 * scale).unwrap() / cube;
        assert!(
            (blank - BLANK_VOLUME).abs() <= slack,
            "{label}: blank volume {blank}, expected {BLANK_VOLUME}"
        );
        let tool = case.tool(a, b);
        let result = boolean_with_context(&mut case.topo, op, case.blank, tool, &exact());
        let solid = match result {
            Ok(result) => result.solid,
            Err(OperationsError::ExactOnlyUnattainable) => continue,
            Err(e) => panic!("{label}: {e:?}"),
        };
        let probe = case.at(a, b, 1.5);
        let class = classify_point(&case.topo, solid, probe, 1e-3 * scale, 1e-7 * scale).unwrap();
        let in_place = solid_volume(&case.topo, solid, 1e-3 * scale).unwrap_or(0.0) / cube;
        let unplaced = case.unplaced_volume(solid);
        let expected = expected.unwrap_or(0.0);
        for (reading, volume) in [("in place", in_place), ("unplaced", unplaced)] {
            assert!(
                (volume - expected).abs() <= slack,
                "{label}: volume {volume} {reading}, expected {expected}"
            );
        }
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
    exact_or_refused(BooleanOp::Cut, AIR, false, 6, Some(BLANK_VOLUME));
}

#[test]
fn fuse_with_a_tool_outside_the_ellipse_keeps_the_tool() {
    exact_or_refused(
        BooleanOp::Fuse,
        AIR,
        false,
        3,
        Some(BLANK_VOLUME + TOOL_VOLUME),
    );
}

#[test]
fn intersection_with_a_tool_outside_the_ellipse_is_empty() {
    exact_or_refused(BooleanOp::Intersect, AIR, false, 0, None);
}

#[test]
fn cut_by_a_tool_inside_the_ellipse_removes_it() {
    exact_or_refused(
        BooleanOp::Cut,
        MATERIAL,
        true,
        0,
        Some(BLANK_VOLUME - TOOL_VOLUME),
    );
}

#[test]
fn fuse_with_a_tool_inside_the_ellipse_keeps_the_blank() {
    exact_or_refused(BooleanOp::Fuse, MATERIAL, true, 0, Some(BLANK_VOLUME));
}

#[test]
fn intersection_with_a_tool_inside_the_ellipse_is_the_tool() {
    exact_or_refused(BooleanOp::Intersect, MATERIAL, true, 0, Some(TOOL_VOLUME));
}

/// A true cylinder converted to B-splines, radius 1000 and 0.03 tall, cut
/// by a slab across its axis through half its height (review of #2366),
/// placed where the review found it (turned and 1e6 out) and elsewhere.
///
/// Far out, the rounded ends of its short columns tilt them by about 1e-9;
/// an axis read from them put the rim 1.8e-6 off the wall's own ideal net,
/// the wall went unrecognised and the cut was refused
/// (`ExactOnlyUnattainable`, `NonManifoldResult` under the default policy).
/// Read from the rings' diameters, the axis certifies the wall and the cut
/// keeps the lower half exactly, under either policy.
///
/// The halved wall keeps the seam ruling `convert_to_bspline` put a quarter
/// turn round its carrier's parameter seam, and the face integrator, which
/// unwraps `u` by `2π`, read its full-turn trim as cancelling: `solid_volume`
/// read a third of the half (on `main` too, wherever the cut is placed but
/// the review's own placement, where the cut left an edge 80 off the wall).
/// It now declines such a face to the closed mesh.
#[test]
fn slab_across_a_short_wall_keeps_its_lower_half() {
    const RADIUS: f64 = 1000.0;
    const TALL: f64 = 0.03;
    let turn = Mat4::rotation_x(0.6) * Mat4::rotation_z(-0.3);
    let placements = [
        ("far, turned", Mat4::translation(1e6, -1e6, 5e5) * turn),
        ("near, turned", Mat4::translation(1e3, -1e3, 5e2) * turn),
        ("far", Mat4::translation(1e6, -1e6, 5e5)),
        ("turned", turn),
        ("unplaced", Mat4::identity()),
    ];
    let half = std::f64::consts::PI * RADIUS * RADIUS * 0.5 * TALL;
    for (place_label, place) in placements {
        for context in [exact(), OperationContext::new()] {
            let mut topo = Topology::new();
            let blank = make_cylinder(&mut topo, RADIUS, TALL).unwrap();
            convert_to_bspline(&mut topo, blank).unwrap();
            transform_solid(&mut topo, blank, &place).unwrap();
            let slab = make_box(&mut topo, 3.0 * RADIUS, 3.0 * RADIUS, 1.0).unwrap();
            let slab_frame = Mat4::translation(-1.5 * RADIUS, -1.5 * RADIUS, 0.5 * TALL);
            transform_solid(&mut topo, slab, &(place * slab_frame)).unwrap();
            let label = format!("{place_label}, {:?}", context.fallback);
            let result = boolean_with_context(&mut topo, BooleanOp::Cut, blank, slab, &context)
                .unwrap_or_else(|e| panic!("{label}: the slab cut was refused: {e:?}"));
            assert!(
                matches!(result.quality, BooleanQuality::Exact),
                "{label}: {:?}",
                result.quality
            );
            // The volume where the result stands, against the closed form.
            let volume = solid_volume(&topo, result.solid, 1e-3).unwrap();
            assert!(
                (volume - half).abs() <= 1e-5 * half,
                "{label}: solid_volume {volume}, expected {half}"
            );
            // A closed display mesh holds the same half: chords of
            // deflection 0.5 on a rim of radius 1000 cut 1e-3 of it.
            let mesh = tessellate_solid(&topo, result.solid, 0.5).unwrap();
            assert!(is_watertight(&mesh), "{label}: open result mesh");
            let base = mesh.positions[0];
            let mesh_volume: f64 = mesh
                .indices
                .chunks(3)
                .map(|t| {
                    let a = mesh.positions[t[0] as usize] - base;
                    let b = mesh.positions[t[1] as usize] - base;
                    let c = mesh.positions[t[2] as usize] - base;
                    a.dot(b.cross(c)) / 6.0
                })
                .sum();
            assert!(
                (mesh_volume - half).abs() <= 1e-3 * half,
                "{label}: mesh volume {mesh_volume}, expected {half}"
            );
            for k in 0..8 {
                let angle = f64::from(k) * std::f64::consts::FRAC_PI_4;
                let (s, c) = angle.sin_cos();
                for (radial, height, inside) in [
                    (0.5, 0.25, true),
                    (0.99, 0.25, true),
                    (0.5, 0.75, false),
                    (1.01, 0.25, false),
                ] {
                    let local =
                        Point3::new(radial * RADIUS * c, radial * RADIUS * s, height * TALL);
                    let class =
                        classify_point(&topo, result.solid, place.mul_point(local), 0.5, 1e-7)
                            .unwrap();
                    assert_eq!(
                        class == PointClassification::Inside,
                        inside,
                        "{label}: {local:?} classified {class:?}"
                    );
                }
            }
        }
    }
}

/// A tool straddling the ellipse: the box at `(0, 1.0)` reaches from 0.9 to
/// 1.1 along the short semi-axis, across the wall.
const STRADDLE: (f64, f64) = (0.0, 1.0);

/// A tool about the blank's own axis, deep in its material.
const CENTRE: (f64, f64) = (0.0, 0.0);

/// The part of the straddling tool inside the ellipse, by the midpoint
/// rule over the tool's width (its depth is `1 − a²/4` under the root).
fn straddle_inside() -> f64 {
    const STEPS: usize = 20_000;
    let step = 0.2 / STEPS as f64;
    (0..STEPS)
        .map(|i| {
            let a = -0.1 + (i as f64 + 0.5) * step;
            let reach = (1.0 - a * a / (STRETCH * STRETCH)).sqrt().min(1.1);
            (reach - 0.9).max(0.0) * step
        })
        .sum::<f64>()
}

/// The result's volume in units of the unscaled body, `None` for no
/// material.
fn expected_volume(op: BooleanOp, tool: (f64, f64)) -> Option<f64> {
    let inside = if tool == AIR {
        0.0
    } else if tool == STRADDLE {
        straddle_inside()
    } else {
        TOOL_VOLUME
    };
    let volume = match op {
        BooleanOp::Fuse => BLANK_VOLUME + TOOL_VOLUME - inside,
        BooleanOp::Cut => BLANK_VOLUME - inside,
        BooleanOp::Intersect => inside,
    };
    (volume > 0.0).then_some(volume)
}

/// Area vector, area, directed-edge imbalance and volume (about the mesh's
/// first vertex) of a triangle mesh.
fn mesh_census(mesh: &remus_operations::tessellate::TriangleMesh) -> (Vec3, f64, usize, f64) {
    let origin = mesh.positions[0];
    let mut area_vector = Vec3::new(0.0, 0.0, 0.0);
    let mut area = 0.0;
    let mut volume = 0.0;
    let mut directed = std::collections::BTreeMap::<(u32, u32), i32>::new();
    for t in mesh.indices.chunks_exact(3) {
        let [a, b, c] = [0, 1, 2].map(|k| mesh.positions[t[k] as usize] - origin);
        let n = (b - a).cross(c - a) * 0.5;
        area_vector += n;
        area += n.length();
        volume += a.dot(b.cross(c)) / 6.0;
        for k in 0..3 {
            let (from, to) = (t[k], t[(k + 1) % 3]);
            *directed.entry((from.min(to), from.max(to))).or_default() +=
                if from < to { 1 } else { -1 };
        }
    }
    let imbalance = directed.values().filter(|&&count| count != 0).count();
    (area_vector, area, imbalance, volume)
}

/// Review of #2366 (finding 3): under the default policy, the booleans the
/// exact engine refuses on the stretched blank go to the mesh fallback.
/// There a thin planar face 2e3 from the origin, its long sides sampled at
/// collinear points, was wound backwards by the planar tessellator, which
/// read the winding of a whole face from its first triangle (a sliver whose
/// sign is rounding): the fuse with the tool in the air measured 664 where
/// it holds 18.89, its display mesh 14 directed edges out of balance, and
/// every fallback result at that placement read wrong (on `main` too, for
/// the tool in the material, which `main` already sent there).
///
/// Every result, at the review's placements (scales 1 and 1e-2, turned and
/// 1e3 out) and unplaced, in both operand orders, must be a closed,
/// consistently wound solid that `solid_volume` measures where it stands
/// within the disclosed approximation of the closed form, classifying
/// material where it is certain; or be refused with the arena unchanged.
/// The fallback meshes the operands at its absolute deflection (0.1), so
/// the disclosed approximation is that deflection times the result's area:
/// at scale 1e-2 the deflection is wider than the body (a 1e-2 ellipse
/// becomes a coarse inscribed polygon about a tenth short of it), and only
/// what that polygon cannot move is held there. Under the exact-only
/// policy the same booleans stay exact or refused.
#[test]
fn approximate_results_are_closed_and_measured_where_they_stand() {
    let mut air_fuses = 0;
    for (scale, placed) in [(1.0, true), (1e-2, true), (1.0, false)] {
        for tool_at in [AIR, MATERIAL, STRADDLE, CENTRE] {
            for op in [BooleanOp::Fuse, BooleanOp::Cut, BooleanOp::Intersect] {
                for swap in [false, true] {
                    if swap && op == BooleanOp::Cut {
                        continue;
                    }
                    let mut case = elliptic_blank(scale, placed);
                    let tool = case.tool(tool_at.0, tool_at.1);
                    let (a, b) = if swap {
                        (tool, case.blank)
                    } else {
                        (case.blank, tool)
                    };
                    let label = format!(
                        "{op:?} tool {tool_at:?} swap {swap} scale {scale} placed {placed}"
                    );
                    let before = format!("{:?}", case.topo.to_image());
                    match boolean_with_context(&mut case.topo, op, a, b, &exact()) {
                        Ok(result) => assert_eq!(result.quality, BooleanQuality::Exact, "{label}"),
                        Err(OperationsError::ExactOnlyUnattainable) => assert_eq!(
                            format!("{:?}", case.topo.to_image()),
                            before,
                            "{label}: exact-only refusal changed the arena"
                        ),
                        Err(e) => panic!("{label}: exact-only {e:?}"),
                    }
                    let mut case = elliptic_blank(scale, placed);
                    let tool = case.tool(tool_at.0, tool_at.1);
                    let (a, b) = if swap {
                        (tool, case.blank)
                    } else {
                        (case.blank, tool)
                    };
                    let before = format!("{:?}", case.topo.to_image());
                    let result = match boolean_with_context(
                        &mut case.topo,
                        op,
                        a,
                        b,
                        &OperationContext::new(),
                    ) {
                        Ok(result) => result,
                        Err(e) => {
                            assert_eq!(
                                format!("{:?}", case.topo.to_image()),
                                before,
                                "{label}: refusal {e:?} changed the arena"
                            );
                            continue;
                        }
                    };
                    if tool_at == AIR && op == BooleanOp::Fuse {
                        air_fuses += 1;
                    }
                    let deflection = match result.quality {
                        BooleanQuality::Exact => 0.0,
                        BooleanQuality::Approximate { deflection } => deflection,
                    };
                    let cube = scale.powi(3);
                    let in_place = solid_volume(&case.topo, result.solid, 1e-3 * scale).unwrap();
                    let Some(expected) = expected_volume(op, tool_at) else {
                        assert!(in_place.abs() <= 1e-9 * cube, "{label}: volume {in_place}");
                        continue;
                    };
                    let mesh = tessellate_solid(&case.topo, result.solid, 1e-3 * scale).unwrap();
                    assert!(is_watertight(&mesh), "{label}: open mesh");
                    let (area_vector, area, imbalance, mesh_volume) = mesh_census(&mesh);
                    assert_eq!(imbalance, 0, "{label}: directed edges out of balance");
                    assert!(
                        area_vector.length() <= 1e-9 * area,
                        "{label}: area vector {} of area {area}",
                        area_vector.length()
                    );
                    let bound = deflection * area / cube + 1e-4 * BLANK_VOLUME;
                    let volume = in_place / cube;
                    assert!(
                        (volume - expected).abs() <= bound,
                        "{label}: volume {volume} where it stands, expected {expected} ± {bound}"
                    );
                    if deflection > 0.0 {
                        // Planar faces only: the display mesh is the solid.
                        assert!(
                            (mesh_volume - in_place).abs() <= 1e-9 * in_place,
                            "{label}: mesh {mesh_volume}, solid_volume {in_place}"
                        );
                    }
                    // Material probes, each with its clearance from both
                    // operands' boundaries in the unscaled body: held where
                    // the clearance exceeds the deflection. The air tool's
                    // centre lies outside the convex blank, which no
                    // inscribed polygon can reach, so it is always held.
                    let tool_inside =
                        op != BooleanOp::Cut && (op == BooleanOp::Fuse || tool_at != AIR);
                    let probes = [
                        ((-1.0, 0.0, 0.5), 0.4, op != BooleanOp::Intersect),
                        ((0.0, -1.5, 1.5), 0.5, false),
                        (
                            (tool_at.0, tool_at.1, 1.5),
                            if tool_at == AIR { f64::INFINITY } else { 0.0 },
                            tool_inside,
                        ),
                    ];
                    for ((pa, pb, pz), clearance, inside) in probes {
                        if clearance * scale <= deflection {
                            continue;
                        }
                        let class = classify_point(
                            &case.topo,
                            result.solid,
                            case.at(pa, pb, pz),
                            1e-3 * scale,
                            1e-7 * scale,
                        )
                        .unwrap();
                        assert_eq!(
                            class == PointClassification::Inside,
                            inside,
                            "{label}: ({pa}, {pb}, {pz}) classified {class:?}"
                        );
                    }
                }
            }
        }
    }
    assert_eq!(air_fuses, 6, "the air-tool fuses must all be answered");
}

/// A planar disc of `radius` about `center`, square to `normal`, bounded by
/// one whole circle edge.
fn circle_face(topo: &mut Topology, center: Point3, normal: Vec3, radius: f64) -> FaceId {
    let edge = make_circle_edge(topo, center, normal, radius, 1e-7).unwrap();
    let wire = topo.add_wire(Wire::new(vec![OrientedEdge::new(edge, true)], true).unwrap());
    let normal = normal.normalize().unwrap();
    topo.add_face(Face::new(
        wire,
        vec![],
        FaceSurface::Plane {
            normal,
            d: normal.dot(Vec3::new(center.x(), center.y(), center.z())),
        },
    ))
}

/// Divides the `u` knots of every NURBS face of `solid` closed in `u` over
/// `[0, 2π]` by `2π`, keeping its poles, weights and edges: the same surface
/// on a unit range, as a translator writing normalised knots leaves it.
/// Returns how many faces it rescaled.
fn rescale_closed_u_to_unit_range(topo: &mut Topology, solid: SolidId) -> usize {
    let tau = std::f64::consts::TAU;
    let mut rescaled = 0;
    for face in solid_faces(topo, solid).unwrap() {
        let FaceSurface::Nurbs(s) = topo.face(face).unwrap().surface() else {
            continue;
        };
        let (u0, u1) = s.domain_u();
        if !s.is_periodic_u() || u0.abs() > 1e-12 || (u1 - tau).abs() > 1e-12 {
            continue;
        }
        let unit = NurbsSurface::new(
            s.degree_u(),
            s.degree_v(),
            s.knots_u().iter().map(|k| k / tau).collect(),
            s.knots_v().to_vec(),
            s.control_points().to_vec(),
            s.weights().to_vec(),
        )
        .unwrap();
        assert!(
            unit.is_periodic_u(),
            "the rescaled carrier stays closed in u"
        );
        topo.face_mut(face)
            .unwrap()
            .set_surface(FaceSurface::Nurbs(unit));
        rescaled += 1;
    }
    rescaled
}

fn relative(measured: f64, exact: f64) -> f64 {
    (measured - exact).abs() / exact.abs()
}

/// A radius-2 circle square to x swept along `(0, 0, 0) → (10, 5, 0)`: one
/// sheared NURBS side, a whole band whose seam lies on its carrier's own,
/// rescaled to a unit `u` range. The face integrals read it at every
/// deflection as `40π` (the disc times the run along its normal); the seam
/// gate once sent it to the mesh, 5e-6 short at deflection 0.05 (re-check
/// of #2366).
#[test]
fn a_unit_range_sheared_sweep_reads_its_closed_form() {
    let mut topo = Topology::new();
    let profile = circle_face(
        &mut topo,
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        2.0,
    );
    let path = make_line_edge(
        &mut topo,
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(10.0, 5.0, 0.0),
        1e-7,
    )
    .unwrap();
    let solid = sweep_exact(&mut topo, profile, &[path]).unwrap();
    assert_eq!(rescale_closed_u_to_unit_range(&mut topo, solid), 1);
    let exact = 40.0 * std::f64::consts::PI;
    for deflection in [0.05, 0.01, 1e-3] {
        let volume = solid_volume(&topo, solid, deflection).unwrap();
        assert!(
            relative(volume, exact) < 1e-12,
            "deflection {deflection}: {volume} vs {exact}"
        );
    }
}

/// The spring of the in-place helical sweep's own tests (a radius-1.5 wire
/// 12 from the axis, pitch 5, three turns), its closed direction rescaled
/// to a unit range: `162π²` (the wire's section times its centre's three
/// turns) at every deflection, where the seam gate once read 1598.4961.
#[test]
fn a_unit_range_spring_reads_its_closed_form() {
    let mut topo = Topology::new();
    let profile = circle_face(
        &mut topo,
        Point3::new(12.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        1.5,
    );
    let solid = helical_sweep_in_place(
        &mut topo,
        profile,
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        5.0,
        3.0,
    )
    .unwrap();
    let before = solid_volume(&topo, solid, 0.05).unwrap();
    assert_eq!(rescale_closed_u_to_unit_range(&mut topo, solid), 1);
    let exact = 162.0 * std::f64::consts::PI * std::f64::consts::PI;
    assert!(relative(before, exact) < 1e-9, "{before} vs {exact}");
    for deflection in [0.05, 0.01] {
        let volume = solid_volume(&topo, solid, deflection).unwrap();
        assert!(
            relative(volume, exact) < 1e-9,
            "deflection {deflection}: {volume} vs {exact}"
        );
    }
}

/// Ready repro, not yet fixed: `mass_properties` reads the slab's halved
/// wall through the check face integrator with no seam gate, and that
/// integrator unwraps the wall's unit `u` range by `2π`, so the rims crossing
/// the parameter seam mid-edge are never lifted. Placed, it reads a third of
/// the half (15707.96 for 47123.89); unplaced, 46905.89. `main` reads the
/// same (its recognition leaves the cut wall NURBS too); `solid_volume`
/// declines the face and reads the half to 1.1e-6. The fix belongs in the
/// integrator: lift a periodic `u` by the carrier's own period.
#[test]
#[ignore = "ready repro: check's face integrator unwraps a unit-range periodic NURBS trim by 2π"]
fn mass_properties_of_a_halved_unit_range_wall() {
    const RADIUS: f64 = 1000.0;
    const TALL: f64 = 0.03;
    let half = std::f64::consts::PI * RADIUS * RADIUS * 0.5 * TALL;
    let turn = Mat4::rotation_x(0.6) * Mat4::rotation_z(-0.3);
    for place in [Mat4::translation(1e6, -1e6, 5e5) * turn, Mat4::identity()] {
        let mut topo = Topology::new();
        let blank = make_cylinder(&mut topo, RADIUS, TALL).unwrap();
        convert_to_bspline(&mut topo, blank).unwrap();
        transform_solid(&mut topo, blank, &place).unwrap();
        let slab = make_box(&mut topo, 3.0 * RADIUS, 3.0 * RADIUS, 1.0).unwrap();
        let slab_frame = Mat4::translation(-1.5 * RADIUS, -1.5 * RADIUS, 0.5 * TALL);
        transform_solid(&mut topo, slab, &(place * slab_frame)).unwrap();
        let result = boolean_with_context(
            &mut topo,
            BooleanOp::Cut,
            blank,
            slab,
            &OperationContext::new(),
        )
        .unwrap();
        let mass = remus_operations::measure::mass_properties(&topo, result.solid)
            .unwrap()
            .mass;
        assert!(
            (mass - half).abs() <= 1e-5 * half,
            "mass_properties {mass}, expected {half}"
        );
    }
}
